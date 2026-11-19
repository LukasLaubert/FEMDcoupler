# create_part_mesh_abaqus.py generates exact conformal and meshes using Abaqus

from __future__ import print_function, division
from abaqus import *
from abaqusConstants import *
import displayGroupMdbToolset as dgm
import part as part_module
import material
import assembly
import step as abaqus_step_module
import interaction
import load
import mesh
import job
import sketch
import visualization
import xyPlot
import displayGroupOdbToolset as dgo
import connectorBehavior
import datum
import os
import time
import shutil
import glob
import math
import traceback
import sys
import json
import re

if sys.version_info[0] < 3:
    range = xrange
    

# ==============================================================================
# Logger Class
# ==============================================================================
class Tee(object):
    def __init__(self, name, mode, use_nogui=False):
        self.file = open(name, mode)
        self.stdout = sys.__stdout__ if use_nogui else sys.stdout
        sys.stdout = self
    def __del__(self):
        sys.stdout = self.stdout
        self.file.close()
    def write(self, data):
        # Skip logging intermediate terminal-only status updates (using \r) but keep them if they represent a final state ending in \n
        if '\r' in data and '\n' not in data:
            pass
        else:
            self.file.write(data)
        self.stdout.write(data)
    def flush(self):
        self.file.flush()
        self.stdout.flush()

# ==============================================================================
# Parameter passing
# ==============================================================================
config_filename = None
# Search for the .json file in the command-line arguments,
# as Abaqus may pass its own arguments (e.g., '-cae') first.
if len(sys.argv) > 1:
    for arg in sys.argv[1:]:
        if '.json' in arg:
            config_filename = arg
            break

# If no .json file was found in the arguments, fall back to searching the directory
if config_filename is None:
    json_files = glob.glob('*.json')
    if json_files:
        config_filename = json_files[0]

if config_filename:
    with open(config_filename, 'r') as f:
        params_log = json.load(f)
    
    output_file_val = params_log.get('output_file')
    if output_file_val and params_log.get('generate_logs', False):
        if sys.version_info[0] < 3:
            log_filename = output_file_val.encode('utf-8') + "_genFE.log"
        else:
            log_filename = output_file_val + "_genFE.log"
        sys.stdout = Tee(log_filename, "w", params_log.get('mesher', 'gmsh') == 'abaqus_nogui')

# Log the header so it's captured in the file
print("======================================================================")
print("  FE Mesh Creation for {}".format(os.path.basename(config_filename)))
print("======================================================================")

# Re-read or use existing params for the rest of the script
if config_filename is None:
    print("INFO: No .json config file found in arguments.")
    print("      Searching for a .json file in the current directory...")
    json_files = glob.glob('*.json')
    if not json_files:
        raise IOError("No .json configuration file found in the current directory.")
    config_filename = json_files[0]
    print("      Using found file: {}".format(config_filename))

with open(config_filename, 'r') as f:
    params = json.load(f)
if params.get('md_domains') and not params.get('md_domain_bounds'):
    group_file = os.path.abspath(params.get('output_file', '')) + '_domains.json'
    if os.path.exists(group_file):
        with open(group_file, 'r') as gf:
            geom = json.load(gf)
        params['md_domain_bounds'] = geom.get('md_domain_bounds', [])
        params['md_fracture_domains'] = geom.get('md_domains', [])
    else:
        raise RuntimeError('Multi-domain meshing requires domain bounds. Run via FEMDcoupler_run.py or provide md_domain_bounds.')

# --- FE file-mode extent resolver (CAD file replaces numerics) ---
try:
    _string_types = basestring  # py2 kernel: JSON strings are unicode
except NameError:
    _string_types = str
def _to_native_str(s):  # Abaqus kernel API rejects unicode kwargs
    try:
        if isinstance(s, unicode):
            try:
                return str(s)
            except UnicodeEncodeError:
                return s.encode(sys.getfilesystemencoding() or 'utf-8')
    except NameError:
        pass
    return s
def _resolve_fe_extents(params):
    dim = str(params.get('fe_dimensionality', 'auto')).lower()
    if dim not in ('auto', '2d', '3d'):
        raise ValueError("Invalid fe_dimensionality {!r}. Use 'auto', '2d' or '3d'.".format(params.get('fe_dimensionality')))
    f_val = params.get('fe_model_file')
    files = [f_val] if isinstance(f_val, _string_types) else (list(f_val) if f_val else [])
    if not files:
        umn = [None if v is False else v for v in params.get('fe_min_coords', [None, None, None])]
        umx = [None if v is False else v for v in params.get('fe_max_coords', [None, None, None])]
        if dim == 'auto':
            if params.get('circular_burrito_radius') is not None:
                params['fe_dimensionality'] = '2d'
            else:
                params['fe_dimensionality'] = '2d' if sum(1 for i in range(3) if umn[i] is None or umx[i] is None) == 1 else '3d'
        return None, False
    for f in files:
        ext = os.path.splitext(f)[1].lower()
        if ext in ('.msh', '.inp', '.obj', '.stl'):
            raise ValueError('FE model file {!r} is a mesh, not CAD geometry. Provide the CAD model (.step/.stp, .iges/.igs).'.format(f))
        if ext not in ('.step', '.stp', '.iges', '.igs'):
            raise ValueError('FE model file {!r} has unsupported extension. Use CAD geometry (.step/.stp, .iges/.igs).'.format(f))
        if not os.path.exists(f):
            raise ValueError('FE model file not found: {!r}.'.format(f))
    box = params.get('fe_model_bbox')
    if box is None:
        raise RuntimeError('fe_model_bbox missing: generate the config via FEMDcoupler_run.py or add the model bounding box [xlo,ylo,zlo,xhi,yhi,zhi].')
    lo, hi = list(box[:3]), list(box[3:])
    t = max(float(params.get('tol', 1e-6)), 1e-9)
    thin = [i for i in range(3) if hi[i] - lo[i] <= t]
    if len(thin) > 1:
        raise ValueError('FE model is degenerate in multiple axes; provide a planar or volumetric CAD model.')
    thin_axis = thin[0] if thin else None
    if params.get('circular_burrito_radius') is not None:
        print('INFO: fe_model_file replaces numeric/burrito geometry; ignoring circular_burrito_radius.')
        params['circular_burrito_radius'] = None
    if thin_axis is not None:
        if dim == '3d':
            lo[thin_axis] = None
            hi[thin_axis] = None
            params['fe_dimensionality'] = '3d'
        else:
            lo[thin_axis] = False
            hi[thin_axis] = False
            params['fe_dimensionality'] = '2d'
    elif dim == '2d':
        raise ValueError('FE model is volumetric but fe_dimensionality is 2d; use 3d or auto.')
    else:
        params['fe_dimensionality'] = '3d'
    _ex = params.get('fe_model_extrude_axis')
    if _ex is not None:
        if _ex not in (0, 1, 2):
            raise ValueError('Invalid fe_model_extrude_axis {!r}. Must be 0, 1 or 2.'.format(_ex))
        lo[_ex] = None
        hi[_ex] = None
        params['fe_dimensionality'] = '3d'
    params['fe_min_coords'] = lo
    params['fe_max_coords'] = hi
    return (_ex if _ex is not None else thin_axis), True

_thin_axis, _file_mode = _resolve_fe_extents(params)

fe_min_coords = params['fe_min_coords']
fe_max_coords = params['fe_max_coords']

falses = [i for i, v in enumerate(fe_min_coords) if v is False] + [i for i, v in enumerate(fe_max_coords) if v is False]
falses = list(set(falses))

fe_min_coords = [None if v is False else v for v in fe_min_coords]
fe_max_coords = [None if v is False else v for v in fe_max_coords]
circular_burrito_radius = params['circular_burrito_radius']
pbc_direction = params['pbc_direction']

fe_dimensionality = str(params.get('fe_dimensionality', '3d')).lower()
fe_element_shape = str(params.get('fe_element_shape', 'hex')).lower()
if fe_element_shape == 'tri': fe_element_shape = 'tet'
if fe_element_shape == 'quad': fe_element_shape = 'hex'

dropped_axis = None
kept_axes = [0, 1, 2] # x, y, z indices
if fe_dimensionality == '2d':
    if circular_burrito_radius is not None:
        dropped_axis = pbc_direction - 1
    else:
        if len(falses) == 1:
            dropped_axis = falses[0]
        elif len(falses) > 1:
            raise ValueError("For 2D rectangular meshes, exactly ONE axis can be False in fe_min_coords/fe_max_coords. Found False at indices: {}".format(falses))
        else:
            nones = [i for i, v in enumerate(fe_min_coords) if v is None]
            if len(nones) != 1:
                raise ValueError("For 2D rectangular meshes, exactly ONE fe_min_coords axis must be None or False. Found Nones: {}".format(nones))
            dropped_axis = nones[0]
    kept_axes.remove(dropped_axis)

def map_3d_to_2d(coords_3d):
    """Maps a 3D coordinate list/tuple to a 2D Abaqus coordinate tuple based on the dropped axis."""
    return (coords_3d[kept_axes[0]], coords_3d[kept_axes[1]])

def map_2d_to_3d(coords_2d, dropped_axis_val=0.0):
    """Maps a 2D Abaqus coordinate tuple back to a 3D coordinate list."""
    coords_3d = [0.0, 0.0, 0.0]
    coords_3d[kept_axes[0]] = coords_2d[0]
    coords_3d[kept_axes[1]] = coords_2d[1]
    coords_3d[dropped_axis] = dropped_axis_val
    return coords_3d

bridge_thickness = params['bridge_thickness']
default_mesh_size = params['default_mesh_size']
mesh_coarsening_factor = params.get('mesh_coarsening_factor', None)
tol = params['tol']

generate_logs = params.get('generate_logs', False)

full_elem_bridge = params['full_elem_bridge']
bridge_cellset = params['bridge_cellset']
mesh_md_region = params['mesh_md_region']
mesh_cutout_region = params['mesh_cutout_region']
have_iface = params['have_iface']
have_padding = params['have_padding']

anchor_placement_probability = params['anchor_placement_probability']
ANCHOR_ATOM_MASS_VAL = params['ANCHOR_ATOM_MASS_VAL']
truncate_chains = params['truncate_chains']

md_remove_shape = params['md_remove_shape']

cut_width = params['cut_width']
cut_shift = params['cut_shift']

notch_width = params['notch_width']
notch_normal = params['notch_normal']
notch_plane = params['notch_plane']
notch_shift = params['notch_shift']
notch_depth = params['notch_depth']

if fe_dimensionality == '2d' and notch_width is not None and (notch_normal - 1) == dropped_axis:
    raise ValueError("Cannot place a notch along the dropped 2D axis (notch_normal = {}).".format(notch_normal))

# --- Implement ACIS Engine Auto-Scaling ---
# Abaqus ACIS engine fails (Extrude/getByBoundingBox) for coordinates > ~100,000.
# We scale all geometry down if needed, generate the mesh, and scale the .inp nodes back up.
scale_factor = 1.0
max_abs_coord = 0.0
for c in fe_min_coords + fe_max_coords:
    if c is not None and c is not False:
        max_abs_coord = max(max_abs_coord, abs(c))

if _file_mode and params.get('fe_model_bbox'):
    max_abs_coord = max(max_abs_coord, max(abs(v) for v in params['fe_model_bbox']))
    if max_abs_coord > 50000.0:
        print("WARNING: FE model coordinates exceed the ACIS engine limit (~100000); Abaqus geometry operations may fail. Auto-scaling is not applied to imported CAD.")
if max_abs_coord > 50000.0 and not _file_mode:
    scale_factor = 10000.0 / max_abs_coord

if scale_factor != 1.0:
    print("INFO: ACIS engine limit detected (max coord {}). Internally scaling geometry by {:.6e} to prevent failures.".format(max_abs_coord, scale_factor))
    for i in range(3):
        if fe_min_coords[i] is not None and fe_min_coords[i] is not False: fe_min_coords[i] *= scale_factor
        if fe_max_coords[i] is not None and fe_max_coords[i] is not False: fe_max_coords[i] *= scale_factor
    
    if circular_burrito_radius is not None: circular_burrito_radius *= scale_factor
    bridge_thickness *= scale_factor
    default_mesh_size *= scale_factor
    tol = max(tol * scale_factor, 1e-6)
    
    if cut_width is not None: cut_width = [c * scale_factor if c is not None else None for c in cut_width]
    if cut_shift is not None: cut_shift = [c * scale_factor if c is not None else None for c in cut_shift]
    if notch_width is not None: notch_width *= scale_factor
    if notch_shift is not None: notch_shift *= scale_factor
    if notch_depth is not None: notch_depth *= scale_factor

# Convert unicode from JSON to standard strings for Abaqus API
output_file = params['output_file'].encode('utf-8') if sys.version_info[0] < 3 else params['output_file']

# --- Flexible LAMMPS File Selection (Minimized vs. Equilibrated vs. Original) ---
min_param = params.get('lammps_minimization', False)
do_pre = min_param in (True, 'pre', 'dual')
do_post = min_param in ('post', 'dual')
do_equil = bool(params.get('lammps_equilibration', False))

if params.get('md_domain_bounds'):
    lammps_file = None
elif do_pre or do_post or do_equil:
    # Determine the expected processed file path
    output_file_base = output_file
    
    if do_post:
        target_data_path = output_file_base + "_3bounTrunPostMin.data"
    elif do_equil:
        target_data_path = output_file_base + "_2bounTrunEquil.data"
    elif do_pre:
        target_data_path = output_file_base + "_1bounTrunPreMin.data"
    
    print("Waiting for preprocessed MD system results...")
    wait_start = time.time()
    while not os.path.exists(target_data_path):
        elapsed = int(time.time() - wait_start)
        dots = "." * ((elapsed % 3) + 1)
        sys.stdout.write("\r  [Elapsed: {}s] Waiting for {} {:<3}".format(elapsed, os.path.basename(target_data_path), dots))
        sys.stdout.flush()
        time.sleep(1)
    
    total_wait = int(time.time() - wait_start)
    sys.stdout.write("\r  [Elapsed: {}s] Found preprocessed MD system! Proceeding.                                 \n".format(total_wait))
    sys.stdout.flush()
    lammps_file = target_data_path
else:
    if params.get('lammps_file'):
        lammps_file = params['lammps_file'].encode('utf-8') if sys.version_info[0] < 3 else params['lammps_file']
    else:
        lammps_file = None


# ==============================================================================
# find_lammps_data_file
# ==============================================================================
def find_lammps_data_file(script_dir, specific_name=None):
    file_path = None
    if specific_name:
        # If an absolute path is provided, os.path.join will correctly use it
        potential_path = os.path.join(script_dir, specific_name)
        if os.path.exists(potential_path): file_path = potential_path
        else: raise IOError("Specified LAMMPS file not found: {}".format(potential_path))
    else:
        data_files = sorted(glob.glob(os.path.join(script_dir, '*.data')))
        if not data_files: raise IOError("No '.data' file found in directory: {}".format(script_dir))
        if len(data_files) > 1: print("WARNING: Multiple '.data' files found.")
        file_path = data_files[0]
    base_name = os.path.splitext(os.path.basename(file_path))[0].replace(' ', '_').replace('-', '_')
    if not base_name: base_name = "DefaultModel"
    if base_name and base_name[0].isdigit(): base_name = "_" + base_name
    print("Using LAMMPS file: {}".format(file_path))
    return file_path, base_name


# ==============================================================================
# ==============================================================================
# Mesh creation part
# ==============================================================================
# ==============================================================================

def parse_lammps_data(file_path):
    box_bounds = {}
    xlo, xhi, ylo, yhi, zlo, zhi = None, None, None, None, None, None
    found_bounds_flags = {'x': False, 'y': False, 'z': False}
    print("Reading LAMMPS file for box boundaries: {}".format(file_path))
    with open(file_path, 'r') as f:
        for line_content in f:
            line_content = line_content.strip()
            if not line_content or line_content.startswith('#'): continue
            parts_bounds = line_content.split()
            if len(parts_bounds) >= 4 and parts_bounds[2] == 'xlo' and parts_bounds[3] == 'xhi':
                try: xlo, xhi = float(parts_bounds[0]), float(parts_bounds[1]); found_bounds_flags['x'] = True
                except ValueError: print("WARNING: Could not parse xlo xhi line: '{}'".format(line_content))
            elif len(parts_bounds) >= 4 and parts_bounds[2] == 'ylo' and parts_bounds[3] == 'yhi':
                try: ylo, yhi = float(parts_bounds[0]), float(parts_bounds[1]); found_bounds_flags['y'] = True
                except ValueError: print("WARNING: Could not parse ylo yhi line: '{}'".format(line_content))
            elif len(parts_bounds) >= 4 and parts_bounds[2] == 'zlo' and parts_bounds[3] == 'zhi':
                try: zlo, zhi = float(parts_bounds[0]), float(parts_bounds[1]); found_bounds_flags['z'] = True
                except ValueError: print("WARNING: Could not parse zlo zhi line: '{}'".format(line_content))
            if all(found_bounds_flags.values()): break
    if not all(found_bounds_flags.values()) or any(b is None for b in [xlo, xhi, ylo, yhi, zlo, zhi]):
        raise ValueError("Could not parse all xlo/xhi, ylo/yhi, zlo/zhi lines.")
    box_bounds = {'xlo': xlo, 'xhi': xhi, 'ylo': ylo, 'yhi': yhi, 'zlo': zlo, 'zhi': zhi}
    print("Original LAMMPS Box Bounds: X:[{:.4f},{:.4f}], Y:[{:.4f},{:.4f}], Z:[{:.4f},{:.4f}]".format(
        box_bounds['xlo'], box_bounds['xhi'], box_bounds['ylo'], box_bounds['yhi'], box_bounds['zlo'], box_bounds['zhi']))
    return box_bounds

def calculate_dimensions(lammps_original_box_bounds, domain_min_user, domain_max_user, buffer_val, tol_calc, full_elem_bridge_flag,
                         in_cut_width, in_cut_shift,
                         in_notch_width, in_notch_normal, in_notch_plane, in_notch_shift, in_notch_depth,
                         padding_flag, padding_thickness, sectioning_param):
    print("\nCalculating Part Dimensions and Partitions (full_elem_bridge={}, have_padding={})...".format(full_elem_bridge_flag, padding_flag))
    overall_part_bounds = {}
    md_interface_bounds = {}
    boun_set_bounds = {}

    user_min_map = {'x': domain_min_user[0], 'y': domain_min_user[1], 'z': domain_min_user[2]}
    user_max_map = {'x': domain_max_user[0], 'y': domain_max_user[1], 'z': domain_max_user[2]}

    if circular_burrito_radius is not None:
        print("  Cylindrical 'burrito' mode activated (radius={}). Overriding all domain settings.".format(circular_burrito_radius))
        if pbc_direction not in [1, 2, 3]: raise ValueError("pbc_direction must be 1 (x), 2 (y), or 3 (z).")
        axes = ['x', 'y', 'z']
        pbc_axis = axes[pbc_direction - 1]
        non_pbc_axes = [axis for axis in axes if axis != pbc_axis]

        user_min_map[pbc_axis], user_max_map[pbc_axis] = None, None
        center = {}
        for axis in non_pbc_axes:
            center[axis] = mean_center[axis] if 'mean_center' in globals() else (lammps_original_box_bounds[axis+'lo'] + lammps_original_box_bounds[axis+'hi']) / 2.0
            user_min_map[axis] = center[axis] - circular_burrito_radius
            user_max_map[axis] = center[axis] + circular_burrito_radius

        worst_r, worst_idx = 0.0, 0
        boxes_for_check = md_boxes if ('md_boxes' in globals() and md_boxes) else [lammps_original_box_bounds]
        for index, b in enumerate(boxes_for_check):
            corners = [()]
            for axis in non_pbc_axes:
                corners = [c + (v,) for c in corners for v in (b[axis+'lo'], b[axis+'hi'])]
            for corner in corners:
                sum_sq = 0.0
                for k, ax in enumerate(non_pbc_axes):
                    delta = corner[k] - center[ax]
                    sum_sq += delta * delta
                r = math.sqrt(sum_sq)
                if r > worst_r:
                    worst_r, worst_idx = r, index + 1
        if worst_r > circular_burrito_radius + tol_calc:
            print("CRITICAL WARNING: circular FE radius {:g} does not enclose MD domain {} (needs at least {:.3f} about the FE center); part of that domain and its bridge falls outside the FE part.".format(circular_burrito_radius, worst_idx, worst_r))


    physical_partition_coords = {'x': [], 'y': [], 'z': []}

    for i, axis in enumerate(['x', 'y', 'z']):
        l_box_min, l_box_max = lammps_original_box_bounds[axis+'lo'], lammps_original_box_bounds[axis+'hi']

        if circular_burrito_radius is None:
            if user_min_map[axis] is not None and user_min_map[axis] > l_box_min - tol_calc:
                raise ValueError("{}-Dir: domain_min_coord ({:.4f}) is INSIDE or EQUAL to LAMMPS box min ({:.4f}). Must be strictly outside or None.".format(axis.upper(), user_min_map[axis], l_box_min))
            if user_max_map[axis] is not None and user_max_map[axis] < l_box_max + tol_calc:
                raise ValueError("{}-Dir: domain_max_coord ({:.4f}) is INSIDE or EQUAL to LAMMPS box max ({:.4f}). Must be strictly outside or None.".format(axis.upper(), user_max_map[axis], l_box_max))

        part_min_coord = user_min_map[axis] if user_min_map[axis] is not None else l_box_min
        part_max_coord = user_max_map[axis] if user_max_map[axis] is not None else l_box_max

        boun_set_bounds[axis + '_min'] = part_min_coord
        boun_set_bounds[axis + '_max'] = part_max_coord

        if padding_flag:
            if user_min_map[axis] is None:
                part_min_coord -= padding_thickness
                physical_partition_coords[axis].append(l_box_min)
            if user_max_map[axis] is None:
                part_max_coord += padding_thickness
                physical_partition_coords[axis].append(l_box_max)

        if part_min_coord > part_max_coord - tol_calc:
             raise ValueError("{}-Dir Final Part Min ({:.4f}) >= Max ({:.4f}). Check logic.".format(axis.upper(), part_min_coord, part_max_coord))

        overall_part_bounds[axis + '_min'] = part_min_coord
        overall_part_bounds[axis + '_max'] = part_max_coord

        md_iface_min = l_box_min
        md_iface_max = l_box_max

        if user_min_map[axis] is not None:
            md_iface_min = l_box_min + buffer_val
        if user_max_map[axis] is not None:
            md_iface_max = l_box_max - buffer_val

        if md_iface_min >= md_iface_max - tol_calc:
            print("WARNING: {}-Dir: Buffer ({:.2f}) made effective MD region invalid (min {:.4f} >= max {:.4f}). MD region zero or negative.".format(
                axis.upper(), buffer_val, md_iface_min, md_iface_max))

        md_interface_bounds[axis+'lo'] = md_iface_min
        md_interface_bounds[axis+'hi'] = md_iface_max

        current_phys_partitions = [part_min_coord, part_max_coord]

        if sectioning_param != 'csg' or _file_mode:  # imports always use datum sectioning: need MD/lammps planes to split the CAD solid into MD/FE cells
            if md_iface_min > part_min_coord + tol_calc and md_iface_min < part_max_coord - tol_calc:
                current_phys_partitions.append(md_iface_min)
            if md_iface_max < part_max_coord - tol_calc and md_iface_max > part_min_coord + tol_calc:
                if not (abs(md_iface_max - md_iface_min) < tol_calc and md_iface_min in current_phys_partitions):
                    current_phys_partitions.append(md_iface_max)

            if full_elem_bridge_flag:
                if user_min_map[axis] is not None:
                    if l_box_min > part_min_coord + tol_calc and l_box_min < part_max_coord - tol_calc:
                        is_new_coord = True
                        for existing_coord in current_phys_partitions:
                            if abs(l_box_min - existing_coord) < tol_calc: is_new_coord = False; break
                        if is_new_coord: current_phys_partitions.append(l_box_min)

                if user_max_map[axis] is not None:
                    if l_box_max < part_max_coord - tol_calc and l_box_max > part_min_coord + tol_calc:
                        is_new_coord = True
                        for existing_coord in current_phys_partitions:
                            if abs(l_box_max - existing_coord) < tol_calc: is_new_coord = False; break
                        if is_new_coord: current_phys_partitions.append(l_box_max)
        physical_partition_coords[axis].extend(current_phys_partitions)

    is_cut_active = any(ct is not None for ct in in_cut_width)
    is_notch_active = in_notch_width is not None

    fracture_domains = params.get('md_fracture_domains') or ([params] if (is_cut_active or is_notch_active) else [])
    for dom_idx, f_domain in enumerate(fracture_domains):
        f_cut_w = f_domain.get('cut_width')
        f_cut_s = f_domain.get('cut_shift')
        if f_cut_w and any(ct is not None for ct in f_cut_w):
            print("  Adding cut partitions to physical_partition_coords (domain {})...".format(dom_idx + 1))
            for i_axis, axis_char_loop in enumerate(['x', 'y', 'z']):
                if i_axis < len(f_cut_w) and f_cut_w[i_axis] is not None:
                    ct_val = abs(f_cut_w[i_axis])
                    if ct_val < tol_calc: ct_val = tol_calc

                    cs_val = f_cut_s[i_axis] if (f_cut_s and i_axis < len(f_cut_s) and f_cut_s[i_axis] is not None) else 0.0

                    part_min = overall_part_bounds[axis_char_loop + '_min']
                    part_max = overall_part_bounds[axis_char_loop + '_max']
                    center = (part_min + part_max) / 2.0

                    p1 = center + cs_val - ct_val / 2.0
                    p2 = center + cs_val + ct_val / 2.0

                    is_csg_rectangular = (sectioning_param == 'csg' and circular_burrito_radius is None)
                    if p1 > part_min + tol_calc and p1 < part_max - tol_calc:
                        if not is_csg_rectangular: physical_partition_coords[axis_char_loop].append(p1)
                    if p2 > part_min + tol_calc and p2 < part_max - tol_calc:
                        if not is_csg_rectangular: physical_partition_coords[axis_char_loop].append(p2)

        f_nw = f_domain.get('notch_width')
        if f_nw is not None:
            print("  Adding notch partitions to physical_partition_coords (domain {})...".format(dom_idx + 1))
            n_thick_val = abs(f_nw)
            if n_thick_val < tol_calc: n_thick_val = tol_calc
            n_normal_idx = f_domain['notch_normal'] - 1
            n_plane_param = f_domain['notch_plane']
            n_shift_val = f_domain.get('notch_shift') or 0.0
            n_depth_user = f_domain.get('notch_depth')
            axes_chars = ['x', 'y', 'z']
            normal_ax_char = axes_chars[n_normal_idx]
            plane_ax_idx = abs(n_plane_param) - 1
            plane_ax_char = axes_chars[plane_ax_idx]
            is_plane_pos_side = n_plane_param > 0

            if normal_ax_char == plane_ax_char:
                raise ValueError("Notch normal ({}) and plane ({}) axes cannot be the same.".format(normal_ax_char, plane_ax_char))

            part_min_n = overall_part_bounds[normal_ax_char + '_min']
            part_max_n = overall_part_bounds[normal_ax_char + '_max']
            center_n = (part_min_n + part_max_n) / 2.0
            t_p1 = center_n + n_shift_val - n_thick_val / 2.0
            t_p2 = center_n + n_shift_val + n_thick_val / 2.0
            is_csg_rectangular = (sectioning_param == 'csg' and circular_burrito_radius is None)
            if t_p1 > part_min_n + tol_calc and t_p1 < part_max_n - tol_calc:
                if not is_csg_rectangular: physical_partition_coords[normal_ax_char].append(t_p1)
            if t_p2 > part_min_n + tol_calc and t_p2 < part_max_n - tol_calc:
                if not is_csg_rectangular: physical_partition_coords[normal_ax_char].append(t_p2)

            part_min_p = overall_part_bounds[plane_ax_char + '_min']
            part_max_p = overall_part_bounds[plane_ax_char + '_max']
            surface_coord = part_max_p if is_plane_pos_side else part_min_p
            
            if n_depth_user is None:
                ref_box = md_boxes[dom_idx] if ('md_boxes' in globals() and dom_idx < len(md_boxes)) else lammps_original_box_bounds
                md_center_p = (ref_box[plane_ax_char + 'lo'] + ref_box[plane_ax_char + 'hi']) / 2.0
                actual_depth = abs(surface_coord - md_center_p)
            else:
                actual_depth = abs(n_depth_user)

            if actual_depth > abs(part_max_p - part_min_p) - tol_calc : actual_depth = abs(part_max_p - part_min_p)

            depth_coord = surface_coord - actual_depth if is_plane_pos_side else surface_coord + actual_depth

            valid_depth_partition = False
            if is_plane_pos_side and depth_coord < surface_coord - tol_calc and depth_coord > part_min_p + tol_calc:
                valid_depth_partition = True
            elif not is_plane_pos_side and depth_coord > surface_coord + tol_calc and depth_coord < part_max_p - tol_calc:
                valid_depth_partition = True

            if valid_depth_partition:
                if not is_csg_rectangular: physical_partition_coords[plane_ax_char].append(depth_coord)
            else:
                print("    WARNING: Notch depth partition for {}-axis results in non-internal or zero-depth partition. Skipping this depth coord.".format(plane_ax_char.upper()))

    # --- Inject Generic Boundary Constraints Partitions ---
    boundary_features = params.get('boundary_features',[])
    if fe_element_shape != 'tet':
        for bf in boundary_features:
            b_type = bf.get('type', '')
            boun_name = bf['boundary'].lower()
            if b_type == 'point':
                c = bf['coords']
                for i, ax_char in enumerate(['x', 'y', 'z']):
                    if ax_char not in boun_name:
                        physical_partition_coords[ax_char].append(c[i])
            elif b_type == 'line':
                ax_perp = bf['perpendicular_to'].lower()
                if ax_perp in ['x', 'y', 'z']:
                    physical_partition_coords[ax_perp].append(bf['coord'])
            elif b_type == 'strip':
                ax_par = bf['parallel_to'].lower()
                boun_name = bf['boundary'].lower()
                _cands = [ax for ax in ['x','y','z'] if ax != ax_par and ax not in boun_name]
                _ip = [ax for ax in [['x','y','z'][i] for i in kept_axes] if ax not in boun_name] if len(kept_axes) == 2 else []
                ax_perp = _ip[0] if _ip else (_cands or [ax_par])[0]
                physical_partition_coords[ax_perp].append(bf['bounds'][0])
                physical_partition_coords[ax_perp].append(bf['bounds'][1])
            elif b_type == 'patch':
                c_coords = bf['center']
                ax_dict = {'x': 0, 'y': 1, 'z': 2}
                
                if 'size' in bf:
                    s = bf['size']
                    for ax_char, ax_idx in ax_dict.items():
                        if ax_char not in boun_name and ax_idx < len(s) and s[ax_idx] > 0:
                            physical_partition_coords[ax_char].append(c_coords[ax_idx] - s[ax_idx]/2.0)
                            physical_partition_coords[ax_char].append(c_coords[ax_idx] + s[ax_idx]/2.0)
                else:
                    for ax in ['x', 'y', 'z']:
                        width_key = 'width_' + ax
                        if width_key in bf:
                            w = bf[width_key]
                            c_val = c_coords[ax_dict[ax]]
                            physical_partition_coords[ax].append(c_val - w/2.0)
                            physical_partition_coords[ax].append(c_val + w/2.0)

    plane_merge = max(10.0 * tol_calc, 0.005 * default_mesh_size)  # merge nearly coincident planes of neighbouring boxes to avoid sliver cells
    for axis in ['x', 'y', 'z']:
        coords_list = physical_partition_coords[axis]
        coords_list.sort()
        unique_coords_axis = [coords_list[0]] if coords_list else []
        for j_coord in range(1, len(coords_list)):
            if abs(coords_list[j_coord] - unique_coords_axis[-1]) > tol_calc:
                unique_coords_axis.append(coords_list[j_coord])
        if len(unique_coords_axis) > 2:
            merged, group = [unique_coords_axis[0]], []
            for coord in unique_coords_axis[1:-1]:
                if group and coord - group[-1] > plane_merge:
                    merged.append(sum(group) / len(group))
                    group = []
                group.append(coord)
            if group: merged.append(sum(group) / len(group))
            merged.append(unique_coords_axis[-1])
            if len(merged) < len(unique_coords_axis):
                print('  Snapped nearly coincident section planes on axis {} (tolerance {}).'.format(axis.upper(), plane_merge))
            unique_coords_axis = merged
        physical_partition_coords[axis] = unique_coords_axis
        print("  {}-Dir Physical Partitions (incl. cut/notch/pad): {}".format(axis.upper(), ["{:.4f}".format(c) for c in unique_coords_axis]))

    print("MD Interface Bounds (for classification, after buffer): X:[{:.4f},{:.4f}], Y:[{:.4f},{:.4f}], Z:[{:.4f},{:.4f}]".format(
        md_interface_bounds['xlo'], md_interface_bounds['xhi'],
        md_interface_bounds['ylo'], md_interface_bounds['yhi'],
        md_interface_bounds['zlo'], md_interface_bounds['zhi']))
    print("Logical BOUN Set Bounding Box: X:[{:.4f},{:.4f}], Y:[{:.4f},{:.4f}], Z:[{:.4f},{:.4f}]".format(
        boun_set_bounds['x_min'], boun_set_bounds['x_max'],
        boun_set_bounds['y_min'], boun_set_bounds['y_max'],
        boun_set_bounds['z_min'], boun_set_bounds['z_max']))
    print("Overall Part Bounding Box: X:[{:.4f},{:.4f}], Y:[{:.4f},{:.4f}], Z:[{:.4f},{:.4f}]".format(
        overall_part_bounds['x_min'], overall_part_bounds['x_max'],
        overall_part_bounds['y_min'], overall_part_bounds['y_max'],
        overall_part_bounds['z_min'], overall_part_bounds['z_max']))
    return overall_part_bounds, physical_partition_coords, md_interface_bounds, boun_set_bounds

def apply_partitions_to_part(part_obj, physical_partition_coords_dict, overall_bounds_dict, tol_geom):
    print("  Applying partitions to part '{}'...".format(part_obj.name))
    all_datum_ids = []
    z_min_part_solid = overall_bounds_dict['z_min']
    z_max_part_solid = overall_bounds_dict['z_max']

    for axis, principal_plane in [('x', YZPLANE), ('y', XZPLANE), ('z', XYPLANE)]:
        for coord in physical_partition_coords_dict[axis][1:-1]:
            if axis == 'z':
                if not (z_min_part_solid + tol_geom < coord < z_max_part_solid - tol_geom):
                    continue
            try:
                d = part_obj.DatumPlaneByPrincipalPlane(principalPlane=principal_plane, offset=coord)
                all_datum_ids.append(d.id)
            except Exception as e_datum: print("    WARNING: Could not create {} Datum Plane at {:.4f}. Err: {}".format(axis.upper(), coord, e_datum))

    if all_datum_ids:
        print("  Partitioning cells using {} Datum Planes...".format(len(all_datum_ids)))
        if not part_obj.cells:
            print("    WARNING: Part has no cells to partition, but datum planes were created. Skipping partitioning.")
        else:
            for dp_id in all_datum_ids:
                try:
                    part_obj.PartitionCellByDatumPlane(datumPlane=part_obj.datums[dp_id], cells=part_obj.cells)
                except AbaqusException as e_part: print("    INFO: Partition message for Datum ID {}: {}".format(dp_id, e_part))
                except Exception as e_part_gen: print("    ERROR: Unexpected partition error Datum ID {}. Err: {}".format(dp_id, e_part_gen))
    else: print("  No internal datum planes needed for partitioning based on physical_partition_coords.")

    print("  Part '{}' has {} cells after partitioning.".format(part_obj.name, len(part_obj.cells)))
    if not part_obj.cells and all_datum_ids : raise RuntimeError("Partitioning resulted in zero cells for part '{}'.".format(part_obj.name))

def _create_imported_part(model_obj, part_name_str, overall_bounds_dict, physical_partition_coords_dict, tol_geom):
    if str(params.get('fe_dimensionality', '3d')).lower() == '2d':
        raise ValueError('Planar CAD import with 2d is only supported by the Gmsh mesher; use mesher=gmsh or a volumetric CAD model.')
    print("  Importing CAD FE model(s); skipping generated geometry.")
    print("  Forcing 'datum' sectioning for imported CAD geometry.")
    _model_files = [params['fe_model_file']] if isinstance(params['fe_model_file'], _string_types) else list(params['fe_model_file'])
    _importer = getattr(model_obj, 'PartFromGeometryFile', None)
    if _importer is None:
        raise RuntimeError('This Abaqus version has no PartFromGeometryFile; use the Gmsh mesher for CAD files or a newer Abaqus.')
    try:
        import caeModules  # registers mdb.openStep/openIges on kernels where they are lazy
    except Exception:
        pass
    _openers = {'.step': 'openStep', '.stp': 'openStep', '.iges': 'openIges', '.igs': 'openIges'}
    _imported = []
    part_name_str = _to_native_str(part_name_str)
    for _f in _model_files:
        _pname = '{}_cad{}'.format(part_name_str, len(_imported))
        if _pname in model_obj.parts:
            del model_obj.parts[_pname]
        try:
            _ext = os.path.splitext(_f)[1].lower()
            _acis = getattr(mdb, _openers[_ext])(_to_native_str(os.path.abspath(_f)))
            _importer(name=_pname, geometryFile=_acis, combine=False, dimensionality=THREE_D, type=DEFORMABLE_BODY)
        except Exception as _e:
            raise RuntimeError('Could not import CAD file {!r} into Abaqus (need STEP/IGES solid): {}'.format(_f, _e))
        _imported.append(_pname)
    if len(_imported) > 1:
        _merged = part_name_str + '_merged'
        if _merged in model_obj.parts:
            del model_obj.parts[_merged]
        a = model_obj.rootAssembly
        _insts = []
        for _pn in _imported:
            _in = _pn + '_inst'
            if _in in a.instances:
                del a.instances[_in]
            _insts.append(a.Instance(name=_in, part=model_obj.parts[_pn], dependent=ON))
        a.InstanceFromBooleanMerge(name=_merged, instances=tuple(_insts), keepIntersections=True, originalInstances=SUPPRESS, domain=GEOMETRY)
        part_obj = model_obj.parts[_merged]
    else:
        part_obj = model_obj.parts[_imported[0]]
        if part_obj.name != part_name_str:
            model_obj.parts.changeKey(fromName=part_obj.name, toName=part_name_str)
            part_obj = model_obj.parts[part_name_str]
    apply_partitions_to_part(part_obj, physical_partition_coords_dict, overall_bounds_dict, tol_geom)
    return part_obj

def create_partitioned_part(model_obj, part_name_str, overall_bounds_dict, physical_partition_coords_dict, tol_geom, lammps_box_orig, md_interface_bounds):
    print("\nCreating Abaqus part '{}'...".format(part_name_str))
    
    sectioning = str(params.get('sectioning', 'auto')).lower()
    if sectioning == 'auto':
        sectioning = 'csg' if fe_element_shape == 'tet' else 'datum'
        print("  Sectioning set to 'auto': resolved to '{}' based on element shape '{}'".format(sectioning, fe_element_shape))

    if sectioning == 'csg' and fe_element_shape == 'hex':
        raise ValueError("Abaqus Hex (Sweep) meshing requires 'datum' sectioning. 'CSG' sectioning creates non-sweepable hollow volumes and is only compatible with 'tet' elements.")

    if _file_mode:
        return _create_imported_part(model_obj, part_name_str, overall_bounds_dict, physical_partition_coords_dict, tol_geom)

    base_name = part_name_str
    if sectioning == 'csg':
        base_name = part_name_str + '_base'

    if fe_dimensionality == '2d':
        part_obj = model_obj.Part(name=base_name, dimensionality=TWO_D_PLANAR, type=DEFORMABLE_BODY)
        
        axes_chars = ['x', 'y', 'z']
        ax1_idx, ax2_idx = kept_axes[0], kept_axes[1]
        ax1_char, ax2_char = axes_chars[ax1_idx], axes_chars[ax2_idx]
        
        min1, max1 = overall_bounds_dict[ax1_char+'_min'], overall_bounds_dict[ax1_char+'_max']
        min2, max2 = overall_bounds_dict[ax2_char+'_min'], overall_bounds_dict[ax2_char+'_max']
        
        sketch_name = '{}_profile'.format(part_name_str)
        if sketch_name in model_obj.sketches: del model_obj.sketches[sketch_name]
        
        max_dim = max(abs(max1-min1), abs(max2-min2), 1.0) * 1.5
        s = model_obj.ConstrainedSketch(name=sketch_name, sheetSize=max_dim)
        
        if circular_burrito_radius is not None:
            print("  Creating 2D circular planar part (radius={:.4f}).".format(circular_burrito_radius))
            cx = (min1 + max1) / 2.0
            cy = (min2 + max2) / 2.0
            s.CircleByCenterPerimeter(center=(cx, cy), point1=(cx + circular_burrito_radius, cy))
        else:
            print("  Creating 2D rectangular planar part.")
            s.rectangle(point1=(min1, min2), point2=(max1, max2))
            
        part_obj.BaseShell(sketch=s)
        del model_obj.sketches[sketch_name]
        print("  Base 2D part created.")
        
        if part_obj.faces:
            if sectioning == 'csg':
                print("  Using Localized CSG Sectioning via Assembly Boolean Merge (2D)...")
                a = model_obj.rootAssembly
                instances_to_merge = []
                
                # Instantiate base FE/PAD
                inst_base = a.Instance(name=base_name + '_inst', part=part_obj, dependent=ON)
                instances_to_merge.append(inst_base)
                
                def add_2d_box_inst(name_suffix, b_min1, b_max1, b_min2, b_max2):
                    sub_part_name = part_name_str + name_suffix
                    if sub_part_name in model_obj.parts: del model_obj.parts[sub_part_name]
                    sub_part = model_obj.Part(name=sub_part_name, dimensionality=TWO_D_PLANAR, type=DEFORMABLE_BODY)
                    s_sub = model_obj.ConstrainedSketch(name=sub_part_name+'_sk', sheetSize=max_dim)
                    s_sub.rectangle(point1=(b_min1, b_min2), point2=(b_max1, b_max2))
                    sub_part.BaseShell(sketch=s_sub)
                    inst_sub = a.Instance(name=sub_part_name + '_inst', part=sub_part, dependent=ON)
                    instances_to_merge.append(inst_sub)

                for index, (box, core) in enumerate(zip(md_boxes, md_cores)):
                    if params.get('full_elem_bridge', True):
                        add_2d_box_inst('_bd{}'.format(index), box[ax1_char+'lo'], box[ax1_char+'hi'], box[ax2_char+'lo'], box[ax2_char+'hi'])
                    add_2d_box_inst('_md{}'.format(index), core[ax1_char+'lo'], core[ax1_char+'hi'], core[ax2_char+'lo'], core[ax2_char+'hi'])

                # CUT and NOTCH (only if rectangular 2D - no circular burrito)
                if circular_burrito_radius is None:
                    fracture_domains = params.get('md_fracture_domains') or ([params] if (cut_width is not None or notch_width is not None) else [])
                    axes_3d = ['x', 'y', 'z']
                    for dom_idx, f_domain in enumerate(fracture_domains):
                        f_cut_w = f_domain.get('cut_width')
                        f_cut_s = f_domain.get('cut_shift')
                        if f_cut_w and any(w is not None for w in f_cut_w):
                            for i_axis in range(3):
                                if i_axis == dropped_axis or i_axis >= len(f_cut_w) or f_cut_w[i_axis] is None: continue
                                ct_val = max(abs(f_cut_w[i_axis]), tol_geom)
                                cs_val = f_cut_s[i_axis] if (f_cut_s and i_axis < len(f_cut_s) and f_cut_s[i_axis] is not None) else 0.0
                                ax_char = axes_3d[i_axis]
                                part_min_ax = overall_bounds_dict[ax_char + '_min']
                                part_max_ax = overall_bounds_dict[ax_char + '_max']
                                center_ax = (part_min_ax + part_max_ax) / 2.0
                                cp1 = center_ax + cs_val - ct_val / 2.0
                                cp2 = center_ax + cs_val + ct_val / 2.0
                                c2d_min1, c2d_max1 = min1, max1
                                c2d_min2, c2d_max2 = min2, max2
                                if i_axis == kept_axes[0]:
                                    c2d_min1, c2d_max1 = max(cp1, min1), min(cp2, max1)
                                else:
                                    c2d_min2, c2d_max2 = max(cp1, min2), min(cp2, max2)
                                if c2d_max1 > c2d_min1 + tol_geom and c2d_max2 > c2d_min2 + tol_geom:
                                    add_2d_box_inst('_cut_{}_{}'.format(ax_char, dom_idx), c2d_min1, c2d_max1, c2d_min2, c2d_max2)

                        f_nw = f_domain.get('notch_width')
                        if f_nw is not None:
                            n_thick_val = max(abs(f_nw), tol_geom)
                            n_normal_idx = f_domain['notch_normal'] - 1
                            n_plane_param = f_domain['notch_plane']
                            n_shift_val = f_domain.get('notch_shift') or 0.0
                            n_depth_user = f_domain.get('notch_depth')
                            normal_ax_char = axes_3d[n_normal_idx]
                            plane_ax_idx = abs(n_plane_param) - 1
                            plane_ax_char = axes_3d[plane_ax_idx]
                            is_plane_pos_side = n_plane_param > 0

                            if n_normal_idx != dropped_axis and plane_ax_idx != dropped_axis:
                                part_min_n = overall_bounds_dict[normal_ax_char + '_min']
                                part_max_n = overall_bounds_dict[normal_ax_char + '_max']
                                center_n = (part_min_n + part_max_n) / 2.0
                                t_p1 = center_n + n_shift_val - n_thick_val / 2.0
                                t_p2 = center_n + n_shift_val + n_thick_val / 2.0

                                part_min_p = overall_bounds_dict[plane_ax_char + '_min']
                                part_max_p = overall_bounds_dict[plane_ax_char + '_max']
                                surface_coord = part_max_p if is_plane_pos_side else part_min_p
                                
                                if n_depth_user is None:
                                    ref_box = md_boxes[dom_idx] if ('md_boxes' in globals() and dom_idx < len(md_boxes)) else lammps_box_orig
                                    md_center_p = (ref_box[plane_ax_char + 'lo'] + ref_box[plane_ax_char + 'hi']) / 2.0
                                    actual_depth = abs(surface_coord - md_center_p)
                                else:
                                    actual_depth = abs(n_depth_user)

                                if actual_depth > abs(part_max_p - part_min_p) - tol_geom: actual_depth = abs(part_max_p - part_min_p)
                                depth_coord = surface_coord - actual_depth if is_plane_pos_side else surface_coord + actual_depth

                                c2d_min1, c2d_max1 = min1, max1
                                c2d_min2, c2d_max2 = min2, max2
                                for target_idx, (src_idx, lo, hi) in enumerate([(kept_axes[0], min1, max1), (kept_axes[1], min2, max2)]):
                                    if src_idx == n_normal_idx:
                                        if target_idx == 0:
                                            c2d_min1, c2d_max1 = max(t_p1, lo), min(t_p2, hi)
                                        else:
                                            c2d_min2, c2d_max2 = max(t_p1, lo), min(t_p2, hi)
                                    elif src_idx == plane_ax_idx:
                                        if is_plane_pos_side:
                                            d_lo, d_hi = max(depth_coord, lo), hi
                                        else:
                                            d_lo, d_hi = lo, min(depth_coord, hi)
                                        if target_idx == 0:
                                            c2d_min1, c2d_max1 = d_lo, d_hi
                                        else:
                                            c2d_min2, c2d_max2 = d_lo, d_hi

                                if c2d_max1 > c2d_min1 + tol_geom and c2d_max2 > c2d_min2 + tol_geom:
                                    add_2d_box_inst('_notch_{}'.format(dom_idx), c2d_min1, c2d_max1, c2d_min2, c2d_max2)

                # Merge
                merged_part_name = part_name_str + '_merged'
                if merged_part_name in model_obj.parts: del model_obj.parts[merged_part_name]
                a.InstanceFromBooleanMerge(name=merged_part_name, instances=tuple(instances_to_merge), keepIntersections=True, originalInstances=SUPPRESS, domain=GEOMETRY)
                
                # Clean up instances and parts
                for inst in instances_to_merge:
                    p_name = inst.part.name
                    if inst.name in a.instances: del a.instances[inst.name]
                    if p_name in model_obj.parts: del model_obj.parts[p_name]
                
                # Rename to final CSG name
                final_csg_name = part_name_str + '_CSG'
                if final_csg_name in model_obj.parts: del model_obj.parts[final_csg_name]
                model_obj.parts.changeKey(fromName=merged_part_name, toName=final_csg_name)
                part_obj = model_obj.parts[final_csg_name]
                print("  CSG merge completed. Part '{}' has {} faces.".format(part_obj.name, len(part_obj.faces)))

                # Apply remaining sketch-based partitions (PAD boundaries, etc.) after CSG merge
                sketch_part_name = '{}_post_csg_partitions'.format(part_name_str)
                s_part = model_obj.ConstrainedSketch(name=sketch_part_name, sheetSize=max_dim)
                lines_drawn = 0
                for coord in physical_partition_coords_dict[ax1_char][1:-1]:
                    s_part.Line(point1=(coord, min2 - max_dim), point2=(coord, max2 + max_dim))
                    lines_drawn += 1
                for coord in physical_partition_coords_dict[ax2_char][1:-1]:
                    s_part.Line(point1=(min1 - max_dim, coord), point2=(max1 + max_dim, coord))
                    lines_drawn += 1
                if lines_drawn > 0:
                    print("  Applying {} post-CSG sketch partitions...".format(lines_drawn))
                    try:
                        part_obj.PartitionFaceBySketch(faces=part_obj.faces, sketch=s_part)
                    except Exception as e:
                        print("    WARNING: Post-CSG PartitionFaceBySketch failed. Err: {}".format(e))
                if sketch_part_name in model_obj.sketches: del model_obj.sketches[sketch_part_name]
                print("  Part '{}' has {} faces after post-CSG partitioning.".format(part_obj.name, len(part_obj.faces)))

            else:
                print("  Applying partitions to 2D part using sketched lines (datum)...")
                sketch_part_name = '{}_partitions'.format(part_name_str)
                s_part = model_obj.ConstrainedSketch(name=sketch_part_name, sheetSize=max_dim)
                
                lines_drawn = 0
                for coord in physical_partition_coords_dict[ax1_char][1:-1]:
                    s_part.Line(point1=(coord, min2 - max_dim), point2=(coord, max2 + max_dim))
                    lines_drawn += 1
                for coord in physical_partition_coords_dict[ax2_char][1:-1]:
                    s_part.Line(point1=(min1 - max_dim, coord), point2=(max1 + max_dim, coord))
                    lines_drawn += 1
                    
                if lines_drawn > 0:
                    print("  Partitioning face with {} sketched lines...".format(lines_drawn))
                    try:
                        part_obj.PartitionFaceBySketch(faces=part_obj.faces, sketch=s_part)
                    except Exception as e:
                        print("    ERROR: PartitionFaceBySketch failed. Err: {}".format(e))
                else:
                    print("  No internal 2D partitions needed.")
                if sketch_part_name in model_obj.sketches: del model_obj.sketches[sketch_part_name]
                print("  Part '{}' has {} faces after partitioning.".format(part_obj.name, len(part_obj.faces)))
        else:
            print("  WARNING: Base 2D part resulted in no faces. Skipping partitioning.")
            raise RuntimeError("Base 2D part creation resulted in zero faces.")
            
        return part_obj

    # --- 3D GEOMETRY ---
    part_obj = model_obj.Part(name=base_name, dimensionality=THREE_D, type=DEFORMABLE_BODY)

    if circular_burrito_radius is not None:
        print("  Creating cylindrical part base (radius={:.4f}).".format(circular_burrito_radius))
        axes_map = {1: ('x', YZPLANE, YAXIS), 2: ('y', XZPLANE, ZAXIS), 3: ('z', XYPLANE, YAXIS)}
        pbc_ax_char, sketch_plane, sketch_up_axis = axes_map[pbc_direction]
        
        pbc_ax_min = overall_bounds_dict[pbc_ax_char + '_min']
        extrusion_depth = overall_bounds_dict[pbc_ax_char + '_max'] - pbc_ax_min
        if extrusion_depth < tol_geom: raise ValueError("Cylindrical extrusion depth ({:.4f}) too small.".format(extrusion_depth))

        # Calculate explicit global center coordinates
        cx = (overall_bounds_dict['x_min'] + overall_bounds_dict['x_max']) / 2.0
        cy = (overall_bounds_dict['y_min'] + overall_bounds_dict['y_max']) / 2.0
        cz = (overall_bounds_dict['z_min'] + overall_bounds_dict['z_max']) / 2.0

        # Determine sketch origin and center based on PBC direction mapping
        origin = (0, 0, 0)
        sketch_center = (0, 0)

        if pbc_direction == 1: # X-axis cylinder (Plane YZ, Up Y)
            origin = (pbc_ax_min, 0, 0)
            sketch_center = (-cz, cy) 
        elif pbc_direction == 2: # Y-axis cylinder (Plane XZ, Up Z)
            origin = (0, pbc_ax_min, 0)
            sketch_center = (-cx, cz)
        elif pbc_direction == 3: # Z-axis cylinder (Plane XY, Up Y)
            origin = (0, 0, pbc_ax_min)
            sketch_center = (cx, cy)

        temp_plane = part_obj.DatumPlaneByPrincipalPlane(principalPlane=sketch_plane, offset=pbc_ax_min)
        temp_axis = part_obj.DatumAxisByPrincipalAxis(principalAxis=sketch_up_axis)
        
        transform = part_obj.MakeSketchTransform(sketchPlane=part_obj.datums[temp_plane.id], sketchUpEdge=part_obj.datums[temp_axis.id],
                                                 sketchPlaneSide=SIDE1, sketchOrientation=RIGHT, origin=origin)
                                                 
        sketch_name = '{}_profile'.format(part_name_str)
        if sketch_name in model_obj.sketches: del model_obj.sketches[sketch_name]
        s = model_obj.ConstrainedSketch(name=sketch_name, sheetSize=max(extrusion_depth, circular_burrito_radius*2.5), transform=transform)
        s.CircleByCenterPerimeter(center=sketch_center, point1=(sketch_center[0] + circular_burrito_radius, sketch_center[1]))
        part_obj.BaseSolidExtrude(sketch=s, depth=extrusion_depth)
        del model_obj.sketches[sketch_name]
    else:
        z_min_part = overall_bounds_dict['z_min']
        extrusion_depth = overall_bounds_dict['z_max'] - z_min_part
        if extrusion_depth < tol_geom: raise ValueError("Extrusion depth ({:.4f}) too small.".format(extrusion_depth))

        max_dim_overall = max(abs(overall_bounds_dict['x_max']-overall_bounds_dict['x_min']),
                               abs(overall_bounds_dict['y_max']-overall_bounds_dict['y_min']),
                               extrusion_depth, 1.0) * 1.2
        sheet_size_to_use = max_dim_overall if max_dim_overall > tol_geom else 200.0

        temp_sketch_plane_datum = part_obj.DatumPlaneByPrincipalPlane(principalPlane=XYPLANE, offset=z_min_part)
        temp_sketch_axis_datum = part_obj.DatumAxisByPrincipalAxis(principalAxis=YAXIS)

        transform_to_use = part_obj.MakeSketchTransform(
            sketchPlane=part_obj.datums[temp_sketch_plane_datum.id],
            sketchUpEdge=part_obj.datums[temp_sketch_axis_datum.id],
            sketchPlaneSide=SIDE1,
            sketchOrientation=RIGHT,
            origin=(0.0, 0.0, z_min_part)
        )
        sketch_name = '{}_profile'.format(part_name_str)
        if sketch_name in model_obj.sketches:
            del model_obj.sketches[sketch_name]

        s_profile_transformed = model_obj.ConstrainedSketch(name=sketch_name,
                                                            sheetSize=sheet_size_to_use,
                                                            transform=transform_to_use)

        s_profile_transformed.rectangle(point1=(overall_bounds_dict['x_min'], overall_bounds_dict['y_min']),
                                        point2=(overall_bounds_dict['x_max'], overall_bounds_dict['y_max']))
        part_obj.BaseSolidExtrude(sketch=s_profile_transformed, depth=extrusion_depth)
        del model_obj.sketches[sketch_name]
        print("  Base part created. Actual Z range of solid: [{:.4f},{:.4f}]".format(z_min_part, z_min_part + extrusion_depth))

    if part_obj.cells:
        if sectioning == 'csg':
            print("  Using Localized CSG Sectioning via Assembly Boolean Merge (3D)...")
            a = model_obj.rootAssembly
            instances_to_merge = []
            
            # Base PAD/FE
            inst_base = a.Instance(name=base_name + '_inst', part=part_obj, dependent=ON)
            instances_to_merge.append(inst_base)
            
            def add_3d_box_inst(name_suffix, bmin, bmax):
                sub_part_name = part_name_str + name_suffix
                if sub_part_name in model_obj.parts: del model_obj.parts[sub_part_name]
                sub_part = model_obj.Part(name=sub_part_name, dimensionality=THREE_D, type=DEFORMABLE_BODY)
                
                s_sub = model_obj.ConstrainedSketch(name=sub_part_name+'_sk', sheetSize=max(abs(bmax[0]-bmin[0]), abs(bmax[1]-bmin[1]))*1.5)
                s_sub.rectangle(point1=(bmin[0], bmin[1]), point2=(bmax[0], bmax[1]))
                sub_part.BaseSolidExtrude(sketch=s_sub, depth=bmax[2]-bmin[2])
                
                inst_sub = a.Instance(name=sub_part_name + '_inst', part=sub_part, dependent=ON)
                if abs(bmin[2]) > tol_geom:
                    a.translate(instanceList=(inst_sub.name, ), vector=(0.0, 0.0, bmin[2]))
                instances_to_merge.append(inst_sub)

            for index, (box, core) in enumerate(zip(md_boxes, md_cores)):
                if params.get('full_elem_bridge', True):
                    add_3d_box_inst('_bd{}'.format(index), [box[axis+'lo'] for axis in 'xyz'], [box[axis+'hi'] for axis in 'xyz'])
                add_3d_box_inst('_md{}'.format(index), [core[axis+'lo'] for axis in 'xyz'], [core[axis+'hi'] for axis in 'xyz'])
            
            # CUT and NOTCH (only if rectangular)
            if circular_burrito_radius is None:
                fracture_domains = params.get('md_fracture_domains') or ([params] if (cut_width is not None or notch_width is not None) else [])
                for dom_idx, f_domain in enumerate(fracture_domains):
                    f_cut_w = f_domain.get('cut_width')
                    f_cut_s = f_domain.get('cut_shift')
                    if f_cut_w and any(w is not None for w in f_cut_w):
                        for i_axis, axis_char in enumerate(['x', 'y', 'z']):
                            if i_axis >= len(f_cut_w) or f_cut_w[i_axis] is None: continue
                            ct_val = max(abs(f_cut_w[i_axis]), tol_geom)
                            cs_val = f_cut_s[i_axis] if (f_cut_s and i_axis < len(f_cut_s) and f_cut_s[i_axis] is not None) else 0.0
                            part_min = overall_bounds_dict[axis_char + '_min']
                            part_max = overall_bounds_dict[axis_char + '_max']
                            center = (part_min + part_max) / 2.0
                            p1 = center + cs_val - ct_val / 2.0
                            p2 = center + cs_val + ct_val / 2.0
                            cmin = [overall_bounds_dict['x_min'], overall_bounds_dict['y_min'], overall_bounds_dict['z_min']]
                            cmax = [overall_bounds_dict['x_max'], overall_bounds_dict['y_max'], overall_bounds_dict['z_max']]
                            cmin[i_axis] = max(p1, part_min)
                            cmax[i_axis] = min(p2, part_max)
                            if cmax[i_axis] > cmin[i_axis] + tol_geom:
                                add_3d_box_inst('_cut_{}_{}'.format(axis_char, dom_idx), cmin, cmax)
                    
                    f_nw = f_domain.get('notch_width')
                    if f_nw is not None:
                        n_thick_val = max(abs(f_nw), tol_geom)
                        n_normal_idx = f_domain['notch_normal'] - 1
                        n_plane_param = f_domain['notch_plane']
                        n_shift_val = f_domain.get('notch_shift') or 0.0
                        n_depth_user = f_domain.get('notch_depth')
                        normal_ax_char = ['x', 'y', 'z'][n_normal_idx]
                        plane_ax_idx = abs(n_plane_param) - 1
                        plane_ax_char = ['x', 'y', 'z'][plane_ax_idx]
                        is_plane_pos_side = n_plane_param > 0
                        
                        part_min_n = overall_bounds_dict[normal_ax_char + '_min']
                        part_max_n = overall_bounds_dict[normal_ax_char + '_max']
                        center_n = (part_min_n + part_max_n) / 2.0
                        t_p1 = center_n + n_shift_val - n_thick_val / 2.0
                        t_p2 = center_n + n_shift_val + n_thick_val / 2.0
                        
                        part_min_p = overall_bounds_dict[plane_ax_char + '_min']
                        part_max_p = overall_bounds_dict[plane_ax_char + '_max']
                        surface_coord = part_max_p if is_plane_pos_side else part_min_p
                        
                        if n_depth_user is None:
                            ref_box = md_boxes[dom_idx] if ('md_boxes' in globals() and dom_idx < len(md_boxes)) else lammps_box_orig
                            md_center_p = (ref_box[plane_ax_char + 'lo'] + ref_box[plane_ax_char + 'hi']) / 2.0
                            actual_depth = abs(surface_coord - md_center_p)
                        else:
                            actual_depth = abs(n_depth_user)

                        if actual_depth > abs(part_max_p - part_min_p) - tol_geom: actual_depth = abs(part_max_p - part_min_p)
                        
                        depth_coord = surface_coord - actual_depth if is_plane_pos_side else surface_coord + actual_depth
                        
                        cmin = [overall_bounds_dict['x_min'], overall_bounds_dict['y_min'], overall_bounds_dict['z_min']]
                        cmax = [overall_bounds_dict['x_max'], overall_bounds_dict['y_max'], overall_bounds_dict['z_max']]
                        cmin[n_normal_idx] = max(t_p1, part_min_n)
                        cmax[n_normal_idx] = min(t_p2, part_max_n)
                        if is_plane_pos_side:
                            cmin[plane_ax_idx] = max(depth_coord, part_min_p)
                            cmax[plane_ax_idx] = part_max_p
                        else:
                            cmin[plane_ax_idx] = part_min_p
                            cmax[plane_ax_idx] = min(depth_coord, part_max_p)
                            
                        if cmax[n_normal_idx] > cmin[n_normal_idx] + tol_geom and cmax[plane_ax_idx] > cmin[plane_ax_idx] + tol_geom:
                            add_3d_box_inst('_notch_{}'.format(dom_idx), cmin, cmax)

            # Merge
            merged_part_name = part_name_str + '_merged'
            if merged_part_name in model_obj.parts: del model_obj.parts[merged_part_name]
            a.InstanceFromBooleanMerge(name=merged_part_name, instances=tuple(instances_to_merge), keepIntersections=True, originalInstances=SUPPRESS, domain=GEOMETRY)
            
            # Clean up instances and parts
            for inst in instances_to_merge:
                p_name = inst.part.name
                if inst.name in a.instances: del a.instances[inst.name]
                if p_name in model_obj.parts: del model_obj.parts[p_name]

            # Rename to final CSG name
            final_csg_name = part_name_str + '_CSG'
            if final_csg_name in model_obj.parts: del model_obj.parts[final_csg_name]
            model_obj.parts.changeKey(fromName=merged_part_name, toName=final_csg_name)
            part_obj = model_obj.parts[final_csg_name]
            print("  CSG merge completed. Part '{}' has {} cells.".format(part_obj.name, len(part_obj.cells)))
            
        apply_partitions_to_part(part_obj, physical_partition_coords_dict, overall_bounds_dict, tol_geom)
    else:
        print("  WARNING: Base part extrusion resulted in no cells. Skipping partitioning.")
        has_internal_partitions = False
        for axis in ['x', 'y', 'z']:
            if len(physical_partition_coords_dict[axis]) > 2:
                has_internal_partitions = True; break
        if has_internal_partitions:
             raise RuntimeError("Base part extrusion resulted in zero cells, but internal partitions were expected for part '{}'.".format(part_obj.name))

    return part_obj

# --- HELPER FUNCTIONS FOR CELL CLASSIFICATION (CUT/NOTCH) ---
def is_centroid_in_cut_region(cx, cy, cz, overall_bounds, cut_thick_list, cut_shift_list, tol_c):
    is_within_all_defined_cuts = True
    at_least_one_cut_dim_defined = False
    for i_ax, ax_char in enumerate(['x', 'y', 'z']):
        if cut_thick_list[i_ax] is not None:
            at_least_one_cut_dim_defined = True
            thk = abs(cut_thick_list[i_ax])
            if thk < tol_c: thk = tol_c
            shf = cut_shift_list[i_ax] if cut_shift_list[i_ax] is not None else 0.0
            c_coord_val = [cx, cy, cz][i_ax]

            center_ax = (overall_bounds[ax_char + '_min'] + overall_bounds[ax_char + '_max']) / 2.0
            p1_cut = center_ax + shf - thk / 2.0
            p2_cut = center_ax + shf + thk / 2.0

            if not (p1_cut - tol_c <= c_coord_val <= p2_cut + tol_c):
                is_within_all_defined_cuts = False
                break
    return at_least_one_cut_dim_defined and is_within_all_defined_cuts

def is_centroid_in_notch_region(cx, cy, cz, overall_bounds, lammps_bounds, n_thick_val, n_normal_idx, n_plane_param, n_shift_val, n_depth_user_val, tol_c):
    if n_thick_val is None: return False

    eff_n_thick = abs(n_thick_val)
    if eff_n_thick < tol_c: eff_n_thick = tol_c

    eff_n_shift = n_shift_val if n_shift_val is not None else 0.0

    axes_chars = ['x', 'y', 'z']
    normal_ax_char = axes_chars[n_normal_idx]
    c_normal = [cx, cy, cz][n_normal_idx]

    plane_ax_idx = abs(n_plane_param) - 1
    plane_ax_char = axes_chars[plane_ax_idx]
    c_plane = [cx, cy, cz][plane_ax_idx]
    is_plane_pos_side = n_plane_param > 0

    if normal_ax_char == plane_ax_char: return False

    part_min_n, part_max_n = overall_bounds[normal_ax_char+'_min'], overall_bounds[normal_ax_char+'_max']
    center_n = (part_min_n + part_max_n) / 2.0
    t_p1 = center_n + eff_n_shift - eff_n_thick / 2.0
    t_p2 = center_n + eff_n_shift + eff_n_thick / 2.0
    if not (t_p1 - tol_c <= c_normal <= t_p2 + tol_c):
        return False

    part_min_p, part_max_p = overall_bounds[plane_ax_char+'_min'], overall_bounds[plane_ax_char+'_max']
    surface_coord = part_max_p if is_plane_pos_side else part_min_p

    if n_depth_user_val is None:
        md_center_p = (lammps_bounds[plane_ax_char + 'lo'] + lammps_bounds[plane_ax_char + 'hi']) / 2.0
        actual_depth = abs(surface_coord - md_center_p)
    else:
        actual_depth = abs(n_depth_user_val)

    if actual_depth > abs(part_max_p - part_min_p) - tol_c : actual_depth = abs(part_max_p - part_min_p)

    depth_limit_coord = surface_coord - actual_depth if is_plane_pos_side else surface_coord + actual_depth

    if is_plane_pos_side:
        if not (depth_limit_coord - tol_c <= c_plane <= surface_coord + tol_c): return False
    else:
        if not (surface_coord - tol_c <= c_plane <= depth_limit_coord + tol_c): return False

    return True

def _domain_set_name(base, idx):
    if len(globals().get('md_boxes', [None])) > 1:
        return '{}{}'.format(base, idx + 1)
    return base

def _numbered_set_names(part_obj, base):
    names = [s for s in part_obj.sets.keys() if s == base or (s.startswith(base) and s[len(base):].isdigit())]
    names.sort(key=lambda s: int(s[len(base):]) if len(s) > len(base) else 0)
    return names

def create_part_geometry_sets(part_obj, md_iface_bounds, physical_partition_coords_dict, tol_set, bridge_cellset_flag, lammps_original_box_bounds_for_sets, overall_part_bounds_for_empty_check,in_cut_width, in_cut_shift, in_notch_width, in_notch_normal, in_notch_plane, in_notch_shift, in_notch_depth, padding_flag, boun_set_bounds):
    print("\nCreating Part Cell Sets (EMPTY, MD, FE, PAD if applicable) for '{}'...".format(part_obj.name))
    md_xlo, md_xhi = md_iface_bounds['xlo'], md_iface_bounds['xhi']
    md_ylo, md_yhi = md_iface_bounds['ylo'], md_iface_bounds['yhi']
    md_zlo, md_zhi = md_iface_bounds['zlo'], md_iface_bounds['zhi']

    empty_items, fe_items, pad_items = [], [], []
    md_by_dom = {}
    
    is_2d = fe_dimensionality == '2d'
    items_to_classify = part_obj.faces if is_2d else part_obj.cells

    if not items_to_classify:
        print("  ERROR: Part '{}' has no {} for set creation.".format(part_obj.name, 'faces' if is_2d else 'cells'))
        return

    is_cut_globally_active = any(ct is not None for ct in in_cut_width)
    is_notch_globally_active = in_notch_width is not None
    user_min_map = {'x': fe_min_coords[0], 'y': fe_min_coords[1], 'z': fe_min_coords[2]}
    user_max_map = {'x': fe_max_coords[0], 'y': fe_max_coords[1], 'z': fe_max_coords[2]}

    if circular_burrito_radius is not None:
        axes = ['x', 'y', 'z']
        pbc_axis = axes[pbc_direction - 1]
        user_min_map[pbc_axis], user_max_map[pbc_axis] = None, None

    # --- ROBUST CLASSIFICATION LOOP ---
    for item_to_classify in items_to_classify:
        point_inside = item_to_classify.pointOn[0]
        if _file_mode:  # imported solids are fat cells; pointOn sits on the surface, so use the vertex centroid
            try:
                _vpts = [part_obj.vertices[_vi].pointOn[0] for _vi in item_to_classify.getVertices()]
                if _vpts:
                    _cx = _cy = _cz = 0.0
                    for _vp in _vpts:
                        _cx += _vp[0]
                        _cy += _vp[1]
                        _cz += _vp[2]
                    point_inside = (_cx / len(_vpts), _cy / len(_vpts), _cz / len(_vpts))
            except Exception:
                pass
        
        if is_2d:
            ax_chars = ['x', 'y', 'z']
            dropped_center = (lammps_original_box_bounds_for_sets[ax_chars[dropped_axis]+'lo'] + lammps_original_box_bounds_for_sets[ax_chars[dropped_axis]+'hi']) / 2.0
            coords_3d = map_2d_to_3d((point_inside[0], point_inside[1]), dropped_axis_val=dropped_center)
            cx, cy, cz = coords_3d
        else:
            cx, cy, cz = point_inside[0], point_inside[1], point_inside[2]

        # 1. Check for EMPTY cells (cuts/notches) first.
        is_empty = False
        fracture_domains = params.get('md_fracture_domains') or ([params] if (is_cut_globally_active or is_notch_globally_active) else [])
        for dom_idx, f_domain in enumerate(fracture_domains):
            f_cut_w = f_domain.get('cut_width')
            if f_cut_w and any(w is not None for w in f_cut_w):
                if is_centroid_in_cut_region(cx, cy, cz, overall_part_bounds_for_empty_check, f_cut_w, f_domain.get('cut_shift'), tol_set):
                    is_empty = True
                    break
            f_nw = f_domain.get('notch_width')
            if f_nw is not None:
                ref_box = md_boxes[dom_idx] if ('md_boxes' in globals() and dom_idx < len(md_boxes)) else lammps_original_box_bounds_for_sets
                if is_centroid_in_notch_region(cx, cy, cz, overall_part_bounds_for_empty_check, ref_box, f_nw, f_domain['notch_normal']-1, f_domain['notch_plane'], f_domain.get('notch_shift'), f_domain.get('notch_depth'), tol_set):
                    is_empty = True
                    break
        if is_empty:
            empty_items.append(item_to_classify)
            continue

        # 2. Check for MD cells; numbering follows the domain (input-file) order.
        coords = [cx, cy, cz]
        md_cores_here = globals().get('md_cores', [])
        md_hit = next((i for i, box in enumerate(md_cores_here) if all(box[axis+'lo'] - tol_set <= coords[i] <= box[axis+'hi'] + tol_set for i, axis in enumerate('xyz') if not is_2d or i != dropped_axis)), None)
        if md_hit is not None:
            md_by_dom.setdefault(md_hit, []).append(item_to_classify)
            continue

        # 3. Classify remaining cells as PAD or FE. The bridge region is initially part of FE.
        is_pad = False
        if padding_flag:
            l_orig_xlo, l_orig_xhi = lammps_original_box_bounds_for_sets['xlo'], lammps_original_box_bounds_for_sets['xhi']
            l_orig_ylo, l_orig_yhi = lammps_original_box_bounds_for_sets['ylo'], lammps_original_box_bounds_for_sets['yhi']
            l_orig_zlo, l_orig_zhi = lammps_original_box_bounds_for_sets['zlo'], lammps_original_box_bounds_for_sets['zhi']
            if circular_burrito_radius is not None:
                coords = [cx, cy, cz]
                l_mins = [l_orig_xlo, l_orig_ylo, l_orig_zlo]
                l_maxs = [l_orig_xhi, l_orig_yhi, l_orig_zhi]
                pbc_idx = pbc_direction - 1
                if (coords[pbc_idx] < l_mins[pbc_idx] - tol_set or coords[pbc_idx] > l_maxs[pbc_idx] + tol_set):
                    is_pad = True
            else:
                coords = [cx, cy, cz]
                for ax_idx, ax_char in enumerate(['x', 'y', 'z']):
                    if is_2d and ax_idx == dropped_axis: continue
                    if user_min_map[ax_char] is None and coords[ax_idx] < boun_set_bounds[ax_char+'_min'] - tol_set: is_pad = True; break
                    if user_max_map[ax_char] is None and coords[ax_idx] > boun_set_bounds[ax_char+'_max'] + tol_set: is_pad = True; break
        
        if is_pad:
            pad_items.append(item_to_classify)
        else:
            fe_items.append(item_to_classify)

    # Create the sets from the classified lists.
    if 'EMPTY' in part_obj.sets: del part_obj.sets['EMPTY']
    if 'FE' in part_obj.sets: del part_obj.sets['FE']
    if 'PAD' in part_obj.sets: del part_obj.sets['PAD']
    for _s in list(part_obj.sets.keys()):
        if _s == 'MD' or _s == 'BD' or (_s.startswith('MD') and _s[2:].isdigit()) or (_s.startswith('BD') and _s[2:].isdigit()):
            del part_obj.sets[_s]

    def _create_set(items, name_str):
        if items:
            if is_2d: part_obj.Set(faces=part_module.FaceArray(faces=items), name=name_str)
            else: part_obj.Set(cells=part_module.CellArray(cells=items), name=name_str)
            print("  Created Part set '{}' ({} {})".format(name_str, len(items), 'faces' if is_2d else 'cells'))
        else:
            print("  No {} classified as {}.".format('faces' if is_2d else 'cells', name_str))

    _create_set(empty_items, 'EMPTY')
    for _i in sorted(md_by_dom):
        _create_set(md_by_dom[_i], _domain_set_name('MD', _i))
    _create_set(fe_items, 'FE')
    _create_set(pad_items, 'PAD')

def create_bd_geometry_set(part_obj, lammps_original_box_bounds, tol_set):
    """Creates a BD cell/face geometry set by finding all cells (or faces in 2D) fully inside the LAMMPS box."""
    print("\nCreating 'BD' set based on 'fully covered' items...")
    is_2d = fe_dimensionality == '2d'
    if 'FE' not in part_obj.sets or (not is_2d and not part_obj.sets['FE'].cells) or (is_2d and not part_obj.sets['FE'].faces):
        print("  'FE' set has no items. Cannot create 'BD' set.")
        return
    
    l_xlo, l_xhi = lammps_original_box_bounds['xlo'], lammps_original_box_bounds['xhi']
    l_ylo, l_yhi = lammps_original_box_bounds['ylo'], lammps_original_box_bounds['yhi']
    l_zlo, l_zhi = lammps_original_box_bounds['zlo'], lammps_original_box_bounds['zhi']
    
    bd_by_dom = {}
    fe_items = []
    
    all_fe_items = part_obj.sets['FE'].faces if is_2d else part_obj.sets['FE'].cells
    
    for item in all_fe_items:
        p = item.pointOn[0]
        nx, ny, nz = p[0], p[1], p[2]
        if is_2d:
            dropped_center = (lammps_original_box_bounds[['x', 'y', 'z'][dropped_axis]+'lo'] + lammps_original_box_bounds[['x', 'y', 'z'][dropped_axis]+'hi']) / 2.0
            nx, ny, nz = map_2d_to_3d((nx, ny), dropped_axis_val=dropped_center)
            
        coords = [nx, ny, nz]
        hit = next((i for i, box in enumerate(md_boxes) if all(box[axis+'lo'] - tol_set <= coords[i] <= box[axis+'hi'] + tol_set for i, axis in enumerate('xyz') if not is_2d or i != dropped_axis)), None)
        if hit is not None:
            bd_by_dom.setdefault(hit, []).append(item)
        else:
            fe_items.append(item)
            
    # Create new BD sets, one per MD system.
    if bd_by_dom:
        for _i in sorted(bd_by_dom):
            _name = _domain_set_name('BD', _i)
            if is_2d: part_obj.Set(faces=part_module.FaceArray(faces=bd_by_dom[_i]), name=_name)
            else: part_obj.Set(cells=part_module.CellArray(cells=bd_by_dom[_i]), name=_name)
            print("  Created '{}' set with {} items.".format(_name, len(bd_by_dom[_i])))
    else:
        print("  No fully covered items found to create 'BD' set.")

    # Overwrite the old FE set with new FE set
    if 'FE' in part_obj.sets:
        del part_obj.sets['FE']

        
    if fe_items:
        if is_2d: part_obj.Set(faces=part_module.FaceArray(faces=fe_items), name='FE')
        else: part_obj.Set(cells=part_module.CellArray(cells=fe_items), name='FE')
        print("  Recreated 'FE' set with remaining {} items.".format(len(fe_items)))
    else:
        print("  No remaining items for the 'FE' set.")


def split_bridge_sets_from_mesh(part_obj, tol_bd):
    # Derive MD(core)/BD(ring)/FE(outer) sets from mesh centroids for fat CSG cells without BD
    print("\nDeriving core/bridge element sets from the mesh...")
    if not params.get('bridge_cellset', True):
        print("  bridge_cellset is off; BD stays merged into FE.")
        return
    _boxes = list(globals().get('md_boxes', []))
    _cores = list(globals().get('md_cores', []))
    if not _boxes:
        print("  No MD domain boxes known; skipping.")
        return
    _is2d = fe_dimensionality == '2d'
    _axes = [i for i in range(3) if not _is2d or i != dropped_axis]
    def _set_labels(_bs):
        _out = set()
        for _kind in ('elements', 'cells', 'faces'):
            try:
                _its = list(getattr(_bs, _kind))
            except Exception:
                continue
            for _it in _its:
                try:
                    _els = [_it] if _kind == 'elements' else list(_it.getElements())
                except Exception:
                    continue
                for _e in _els:
                    try:
                        _out.add(_e.label)
                    except Exception:
                        pass
        return _out
    def _inside(_pt, _b):
        for _k in _axes:
            _ax = 'xyz'[_k]
            if not (_b[_ax + 'lo'] - tol_bd <= _pt[_k] <= _b[_ax + 'hi'] + tol_bd):
                return False
        return True
    def _elb_centroid(_e):
        try:
            _nds = _e.getNodes()
            if not _nds:
                return None
            _sx = _sy = _sz = 0.0
            for _nd in _nds:
                _co = _nd.coordinates
                _sx += _co[0]
                _sy += _co[1]
                _sz += _co[2]
            return ((_sx / len(_nds)), (_sy / len(_nds)), (_sz / len(_nds)))
        except Exception:
            return None
    _freed = set()
    def _bd_is_broken(_set_name, _box):
        _lbs = _set_labels(part_obj.sets[_set_name])
        if not _lbs:
            return True
        _n = _n_in = 0
        for _lb in _lbs:
            _e = _all.get(_lb)
            _c = _elb_centroid(_e) if _e is not None else None
            if _c is None:
                continue
            _n += 1
            _pt = (_c[0], _c[1], _c[2])
            if _inside(_pt, _box):
                _n_in += 1
            _deep = True
            for _k in _axes:
                _ax = 'xyz'[_k]
                if not (_box[_ax + 'lo'] + bridge_thickness < _c[_k] < _box[_ax + 'hi'] - bridge_thickness):
                    _deep = False
                    break
            if _deep:
                return True
        if not _n:
            return True
        return (_n_in / float(_n)) < 0.5
    _all = {}
    _check_bd = not params.get('md_remove_shape')
    if _check_bd:
        try:
            _all = dict((_e.label, _e) for _e in part_obj.elements)
        except Exception:
            _all = {}
    _md_missing = set()
    for _i, _box in enumerate(_boxes):
        _mn = _domain_set_name('MD', _i)
        if _mn in part_obj.sets:
            _s = part_obj.sets[_mn]
            if _s.elements or _s.cells or _s.faces:
                continue
        _md_missing.add(_i)
    _todo = []
    for _i, _box in enumerate(_boxes):
        _nm = _domain_set_name('BD', _i)
        if _nm in part_obj.sets:
            if _i not in _md_missing:
                _s = part_obj.sets[_nm]
                if _s.elements or _s.cells or _s.faces:
                    if _check_bd and _bd_is_broken(_nm, _box):
                        _freed |= _set_labels(_s)
                        del part_obj.sets[_nm]
                    else:
                        continue
                else:
                    del part_obj.sets[_nm]
            else:
                _freed |= _set_labels(part_obj.sets[_nm])
                del part_obj.sets[_nm]
        _todo.append((_i, _nm, _box))
    _md_todo = []
    for _i, _box in enumerate(_boxes):
        if _i not in _md_missing:
            continue
        _mn = _domain_set_name('MD', _i)
        if _mn in part_obj.sets:
            del part_obj.sets[_mn]
        _md_todo.append((_i, _mn, _cores[_i] if _i < len(_cores) else _box))
    if not _todo and not _md_todo:
        print("  All BD and MD sets already present.")
        return
    _cent, _md_labels, _md_init, _fe_labels = {}, {}, {}, set()
    for _i, _box in enumerate(_boxes):
        _mn = _domain_set_name('MD', _i)
        _md_labels[_mn] = set()
        if _mn not in part_obj.sets:
            continue
        for _e in part_obj.sets[_mn].elements:
            try:
                _nds = _e.getNodes()
                if not _nds:
                    continue
                _sx = _sy = _sz = 0.0
                for _nd in _nds:
                    _co = _nd.coordinates
                    _sx += _co[0]
                    _sy += _co[1]
                    _sz += _co[2]
                _n = len(_nds)
                _cent[_e.label] = ((_sx / _n), (_sy / _n), (_sz / _n), _mn)
                _md_labels[_mn].add(_e.label)
                _md_init[_mn] = _md_init.get(_mn, 0) + 1
            except Exception:
                continue
    if 'FE' in part_obj.sets:
        for _e in part_obj.sets['FE'].elements:
            try:
                _nds = _e.getNodes()
                if not _nds:
                    continue
                _sx = _sy = _sz = 0.0
                for _nd in _nds:
                    _co = _nd.coordinates
                    _sx += _co[0]
                    _sy += _co[1]
                    _sz += _co[2]
                _n = len(_nds)
                _cent[_e.label] = ((_sx / _n), (_sy / _n), (_sz / _n), 'FE')
                _fe_labels.add(_e.label)
            except Exception:
                continue
    if _freed:
        try:
            _all = dict((_e.label, _e) for _e in part_obj.elements)
        except Exception:
            _all = {}
        for _lb in sorted(_freed):
            if _lb in _cent:
                continue
            _c = _elb_centroid(_all.get(_lb)) if _lb in _all else None
            if _c is None:
                continue
            _cent[_lb] = (_c[0], _c[1], _c[2], 'FE')
            _fe_labels.add(_lb)
    if not _cent:
        print("  Could not read element centroids; skipping.")
        return
    _bd_pick = dict((_nm, []) for (_i, _nm, _box) in _todo)
    for _lb, (_cx, _cy, _cz, _src) in _cent.items():
        _pt = (_cx, _cy, _cz)
        if any(_inside(_pt, _c) for _c in _cores):
            continue
        for (_i, _nm, _box) in _todo:
            if _inside(_pt, _box):
                _bd_pick[_nm].append(_lb)
                break
    _made = False
    _claimed = set(_lb for _ls in _bd_pick.values() for _lb in _ls)
    for _sn in list(part_obj.sets.keys()):
        if _sn == 'BD' or (_sn.startswith('BD') and _sn[2:].isdigit()):
            _claimed |= _set_labels(part_obj.sets[_sn])
    for (_i, _mn, _cb) in _md_todo:
        _pick = sorted(_lb for _lb, (_cx, _cy, _cz, _src) in _cent.items() if _src == 'FE' and _lb not in _claimed and _inside((_cx, _cy, _cz), _cb))
        if not _pick:
            print("  No core elements inside domain box; skipping MD set '{}'.".format(_mn))
            continue
        part_obj.Set(elements=part_obj.elements.sequenceFromLabels(labels=tuple(_pick)), name=_mn)
        print("  Created element set '{}' ({} elements).".format(_mn, len(_pick)))
        _claimed.update(_pick)
        for _lb in _pick:
            _fe_labels.discard(_lb)
        _md_labels[_mn] = set(_pick)
        _md_init[_mn] = len(_pick)
        _made = True
    for (_i, _nm, _box) in _todo:
        if not _bd_pick[_nm]:
            print("  No bridge elements inside domain box; skipping BD set '{}'.".format(_nm))
            continue
        part_obj.Set(elements=part_obj.elements.sequenceFromLabels(labels=tuple(_bd_pick[_nm])), name=_nm)
        print("  Created element set '{}' ({} elements).".format(_nm, len(_bd_pick[_nm])))
        for _lb in _bd_pick[_nm]:
            _fe_labels.discard(_lb)
            for _s in _md_labels:
                _md_labels[_s].discard(_lb)
        _made = True
    if _made:
        if 'FE' in part_obj.sets:
            del part_obj.sets['FE']
        if _fe_labels:
            part_obj.Set(elements=part_obj.elements.sequenceFromLabels(labels=tuple(sorted(_fe_labels))), name='FE')
            print("  Recreated element set 'FE' ({} elements).".format(len(_fe_labels)))
        for _mn, _lbs in _md_labels.items():
            if _lbs and len(_lbs) < _md_init.get(_mn, 0) and _mn in part_obj.sets:
                del part_obj.sets[_mn]
                part_obj.Set(elements=part_obj.elements.sequenceFromLabels(labels=tuple(sorted(_lbs))), name=_mn)
                print("  Recreated element set '{}' ({} elements).".format(_mn, len(_lbs)))


def _split_connected(items, _adj):
    _items = list(items)
    if len(_items) < 2:
        return [_items] if _items else []
    _adjmap = {}
    for _it in _items:
        try:
            _adjmap[_it.index] = set(_adj(_it))
        except Exception:
            _adjmap[_it.index] = set()
    _parent = dict((_it.index, _it.index) for _it in _items)
    def _find(a):
        while _parent[a] != a:
            _parent[a] = _parent[_parent[a]]
            a = _parent[a]
        return a
    for _i, _fa in enumerate(_items):
        for _fb in _items[_i + 1:]:
            if _adjmap[_fa.index] & _adjmap[_fb.index]:
                _ra, _rb = _find(_fa.index), _find(_fb.index)
                if _ra != _rb:
                    _parent[_ra] = _rb
    _groups = {}
    for _it in _items:
        _groups.setdefault(_find(_it.index), []).append(_it)
    return [sorted(_g, key=lambda _x: _x.index) for _g in sorted(_groups.values(), key=lambda _g: min(_x.index for _x in _g))]

def create_part_outer_boundary_sets(part_obj, overall_bounds_part, boun_set_bounds, tol_boun):
    if fe_dimensionality == '2d':
        print("\nCreating Part Outer Boundary Edge Sets (BOUN_...) for 2D '{}'...".format(part_obj.name))
        if not part_obj.edges: print("  ERROR: Part '{}' has no edges.".format(part_obj.name)); return

        axes_chars = ['x', 'y', 'z']
        ax1_idx, ax2_idx = kept_axes[0], kept_axes[1]
        ax1_char, ax2_char = axes_chars[ax1_idx], axes_chars[ax2_idx]

        boun_min1, boun_max1 = boun_set_bounds[ax1_char+'_min'], boun_set_bounds[ax1_char+'_max']
        boun_min2, boun_max2 = boun_set_bounds[ax2_char+'_min'], boun_set_bounds[ax2_char+'_max']

        boundary_defs = {
            'BOUN_{}lo'.format(ax1_char): ('xMin', boun_min1, 'xMax', boun_min1),
            'BOUN_{}hi'.format(ax1_char): ('xMin', boun_max1, 'xMax', boun_max1),
            'BOUN_{}lo'.format(ax2_char): ('yMin', boun_min2, 'yMax', boun_min2),
            'BOUN_{}hi'.format(ax2_char): ('yMin', boun_max2, 'yMax', boun_max2)
        }

        pad_face_indices = set()
        if 'PAD' in part_obj.sets:
            for f in part_obj.sets['PAD'].faces: pad_face_indices.add(f.index)
        has_pad = len(pad_face_indices) > 0

        def get_filtered_edges(edges_sequence):
            if not has_pad or not edges_sequence: return edges_sequence
            filtered_list = []
            for edge in edges_sequence:
                owners = edge.getFaces()
                if not owners: continue
                all_owners_are_pad = True
                for face_idx in owners:
                    if face_idx not in pad_face_indices:
                        all_owners_are_pad = False; break
                if not all_owners_are_pad:
                    filtered_list.append(edge)
            if len(filtered_list) == len(edges_sequence): return edges_sequence
            return part_module.EdgeArray(edges=filtered_list)

        _boun_groups_2d = {}
        for set_name, (key_min, val_min, key_max, val_max) in boundary_defs.items():
            if set_name in part_obj.sets: del part_obj.sets[set_name]
            kwargs = {'xMin': overall_bounds_part[ax1_char+'_min'] - tol_boun, 'xMax': overall_bounds_part[ax1_char+'_max'] + tol_boun,
                      'yMin': overall_bounds_part[ax2_char+'_min'] - tol_boun, 'yMax': overall_bounds_part[ax2_char+'_max'] + tol_boun,
                      'zMin': -tol_boun, 'zMax': tol_boun}
            kwargs[key_min] = val_min - tol_boun
            kwargs[key_max] = val_max + tol_boun
            edges_found = part_obj.edges.getByBoundingBox(**kwargs)
            edges_found = get_filtered_edges(edges_found)
            
            if edges_found and len(edges_found) > 0:
                _groups = _split_connected(list(edges_found), lambda _e: _e.getVertices())
                _ax = set_name[5]
                _side = set_name[6:]
                _names = [set_name] if len(_groups) == 1 else ['BOUN_{}{}{}'.format(_ax, _side, _k) for _k in range(1, len(_groups) + 1)]
                for _nm, _ge in zip(_names, _groups):
                    if _nm in part_obj.sets: del part_obj.sets[_nm]
                    part_obj.Set(edges=part_module.EdgeArray(edges=list(_ge)), name=_nm)
                    print("  Created Part set '{}' ({} edges)".format(_nm, len(_ge)))
                    _eal = _nm.replace('BOUN_', 'EDGE_')
                    if _eal in part_obj.sets: del part_obj.sets[_eal]
                    part_obj.Set(edges=part_module.EdgeArray(edges=list(_ge)), name=_eal)
                    print("  Created Part set '{}' ({} edges, alias of {})".format(_eal, len(_ge), _nm))
                    _boun_groups_2d.setdefault((_ax, _side), []).append((_nm, _ge))
                if len(_groups) > 1:
                    _uname = 'BOUN_{}{}'.format(_ax, _side)
                    if _uname in part_obj.sets: del part_obj.sets[_uname]
                    _alle = [_e for _nm, _ge in _boun_groups_2d[(_ax, _side)] for _e in _ge]
                    part_obj.Set(edges=part_module.EdgeArray(edges=list(_alle)), name=_uname)
                    print("  Created Part set '{}' ({} edges, union)".format(_uname, len(_alle)))
                    _ueal = _uname.replace('BOUN_', 'EDGE_')
                    if _ueal in part_obj.sets: del part_obj.sets[_ueal]
                    part_obj.Set(edges=part_module.EdgeArray(edges=list(_alle)), name=_ueal)
                    print("  Created Part set '{}' ({} edges, alias of {})".format(_ueal, len(_alle), _uname))
            else:
                print("  WARNING: No edges for Part set '{}' (possibly due to PAD exclusion). Skipping creation.".format(set_name))
        allowed_vert_indices = set()
        for _bn in list(part_obj.sets.keys()):
            if _bn.startswith('EDGE_'):
                try:
                    for _e in part_obj.sets[_bn].edges:
                        try:
                            for _vi in _e.getVertices(): allowed_vert_indices.add(_vi)
                        except Exception: pass
                except Exception: pass
        for _s1, _v1 in (('lo', boun_min1), ('hi', boun_max1)):
            for _s2, _v2 in (('lo', boun_min2), ('hi', boun_max2)):
                _e1 = _boun_groups_2d.get((ax1_char, _s1), [])
                _e2 = _boun_groups_2d.get((ax2_char, _s2), [])
                if not _e1 or not _e2:
                    continue
                for _n1, _g1 in _e1:
                    _s1v = set()
                    for _e in _g1:
                        try:
                            for _vi in _e.getVertices(): _s1v.add(_vi)
                        except Exception: pass
                    for _n2, _g2 in _e2:
                        _s2v = set()
                        for _e in _g2:
                            try:
                                for _vi in _e.getVertices(): _s2v.add(_vi)
                            except Exception: pass
                        _verts_found = part_obj.vertices.getByBoundingBox(xMin=_v1 - tol_boun, xMax=_v1 + tol_boun,
                                                                          yMin=_v2 - tol_boun, yMax=_v2 + tol_boun,
                                                                          zMin=-tol_boun, zMax=tol_boun)
                        _final = []
                        if _verts_found:
                            for _v in _verts_found:
                                if (not allowed_vert_indices or _v.index in allowed_vert_indices) and _v.index in _s1v and _v.index in _s2v:
                                    _final.append(_v)
                        _vname = 'VERT_{}_{}'.format(_n1.replace('BOUN_', ''), _n2.replace('BOUN_', ''))
                        if _vname in part_obj.sets: del part_obj.sets[_vname]
                        if _final:
                            part_obj.Set(vertices=part_module.VertexArray(vertices=_final), name=_vname)
                            print("  Created Part set '{}' ({} vertices)".format(_vname, len(_final)))
                        else:
                            print("  WARNING: No vertices for Part set '{}' (possibly due to PAD exclusion). Skipping creation.".format(_vname))
        return

    # --- 3D IMPLEMENTATION ---
    # Pre-compute PAD cell indices for fast filtering
    pad_cell_indices = set()
    if 'PAD' in part_obj.sets:
        for c in part_obj.sets['PAD'].cells:
            pad_cell_indices.add(c.index)
    
    has_pad = len(pad_cell_indices) > 0

    # Helper function to filter out faces belonging ONLY to PAD cells
    def get_filtered_faces(faces_sequence):
        if not has_pad or not faces_sequence:
            return faces_sequence
        
        filtered_list = []
        for face in faces_sequence:
            # getCells() returns a tuple of INTEGER indices, not Cell objects
            owners = face.getCells()
            if not owners: continue
            
            # Check if ALL owners are PAD cells.
            # If at least one owner is NOT a PAD cell (e.g. FE or MD), we keep the face.
            all_owners_are_pad = True
            for cell_idx in owners:
                if cell_idx not in pad_cell_indices:
                    all_owners_are_pad = False
                    break
            
            # Only keep the face if it interacts with a non-PAD cell
            if not all_owners_are_pad:
                filtered_list.append(face)
        
        # Return a FaceArray if we filtered, otherwise the original sequence
        if len(filtered_list) == len(faces_sequence):
            return faces_sequence
        return part_module.FaceArray(faces=filtered_list)

    if circular_burrito_radius is not None:
        print("\nCreating Part Outer Boundary Face Sets (Cylindrical) for '{}'...".format(part_obj.name))
        if not part_obj.faces: print("  ERROR: Part '{}' has no faces.".format(part_obj.name)); return

        for set_name in list(part_obj.sets.keys()):
            if 'BOUN_' in set_name or 'EDGE_' in set_name or 'VERT_' in set_name or 'SURF_' in set_name: del part_obj.sets[set_name]

        axes = ['x', 'y', 'z']
        pbc_axis_char = axes[pbc_direction - 1]

        pbc_ax_min_boun, pbc_ax_max_boun = boun_set_bounds[pbc_axis_char + '_min'], boun_set_bounds[pbc_axis_char + '_max']
        min_faces = part_obj.faces.getByBoundingBox(**{pbc_axis_char+'Min': pbc_ax_min_boun - tol_boun, pbc_axis_char+'Max': pbc_ax_min_boun + tol_boun})
        max_faces = part_obj.faces.getByBoundingBox(**{pbc_axis_char+'Min': pbc_ax_max_boun - tol_boun, pbc_axis_char+'Max': pbc_ax_max_boun + tol_boun})
        
        min_faces = get_filtered_faces(min_faces)
        max_faces = get_filtered_faces(max_faces)

        min_set_name, max_set_name = 'BOUN_' + pbc_axis_char + 'lo', 'BOUN_' + pbc_axis_char + 'hi'

        if len(min_faces) > 0:
            part_obj.Set(faces=min_faces, name=min_set_name)
            print("  Created Part set '{}' ({} faces)".format(min_set_name, len(min_faces)))
        else:
            print("  WARNING: No faces for Part set '{}' (possibly due to PAD exclusion). Skipping creation.".format(min_set_name))
        
        if len(max_faces) > 0:
            part_obj.Set(faces=max_faces, name=max_set_name)
            print("  Created Part set '{}' ({} faces)".format(max_set_name, len(max_faces)))
        else:
            print("  WARNING: No faces for Part set '{}' (possibly due to PAD exclusion). Skipping creation.".format(max_set_name))
        for _bname in (min_set_name, max_set_name):
            if _bname in part_obj.sets:
                _sname = _bname.replace('BOUN_', 'SURF_')
                if _sname in part_obj.sets: del part_obj.sets[_sname]
                part_obj.Set(faces=part_obj.sets[_bname].faces, name=_sname)
                print("  Created Part set '{}' (alias of {})".format(_sname, _bname))
        print("  Skipping EDGE_/VERT_ creation for circular burrito (only BOUN_/SURF_ caps kept).")
    else:
        print("\nCreating Part Outer Boundary Face Sets (BOUN_...) for '{}'...".format(part_obj.name))
        if not part_obj.faces: print("  ERROR: Part '{}' has no faces.".format(part_obj.name)); return

        x_min_boun, x_max_boun = boun_set_bounds['x_min'], boun_set_bounds['x_max']
        y_min_boun, y_max_boun = boun_set_bounds['y_min'], boun_set_bounds['y_max']
        z_min_boun, z_max_boun = boun_set_bounds['z_min'], boun_set_bounds['z_max']

        x_min_search, x_max_search = overall_bounds_part['x_min'], overall_bounds_part['x_max']
        y_min_search, y_max_search = overall_bounds_part['y_min'], overall_bounds_part['y_max']
        z_min_search, z_max_search = overall_bounds_part['z_min'], overall_bounds_part['z_max']

        _boun_groups = {}
        boundary_defs = {'BOUN_xlo': ('xMin', x_min_boun), 'BOUN_xhi': ('xMax', x_max_boun),
                         'BOUN_ylo': ('yMin', y_min_boun), 'BOUN_yhi': ('yMax', y_max_boun),
                         'BOUN_zlo': ('zMin', z_min_boun), 'BOUN_zhi': ('zMax', z_max_boun)}

        for set_name, (key, val) in boundary_defs.items():
            if set_name in part_obj.sets: del part_obj.sets[set_name]
            faces_found = None
            if key == 'xMin' or key == 'xMax':
                faces_found = part_obj.faces.getByBoundingBox(xMin=val-tol_boun, xMax=val+tol_boun,
                                                              yMin=y_min_search-tol_boun, yMax=y_max_search+tol_boun,
                                                              zMin=z_min_search-tol_boun, zMax=z_max_search+tol_boun)
            elif key == 'yMin' or key == 'yMax':
                faces_found = part_obj.faces.getByBoundingBox(yMin=val-tol_boun, yMax=val+tol_boun,
                                                              xMin=x_min_search-tol_boun, xMax=x_max_search+tol_boun,
                                                              zMin=z_min_search-tol_boun, zMax=z_max_search+tol_boun)
            elif key == 'zMin' or key == 'zMax':
                faces_found = part_obj.faces.getByBoundingBox(zMin=val-tol_boun, zMax=val+tol_boun,
                                                              xMin=x_min_search-tol_boun, xMax=x_max_search+tol_boun,
                                                              yMin=y_min_search-tol_boun, yMax=y_max_search+tol_boun)

            faces_found = get_filtered_faces(faces_found)
            _groups = _split_connected(list(faces_found) if faces_found else [], lambda _f: _f.getEdges())
            if not _groups:
                print("  WARNING: No faces for Part set '{}' (possibly due to PAD exclusion). Skipping creation.".format(set_name))
                continue
            _ax = set_name[5]
            _side = set_name[6:]
            _names = [set_name] if len(_groups) == 1 else ['BOUN_{}{}{}'.format(_ax, _side, _k) for _k in range(1, len(_groups) + 1)]
            for _nm, _gf in zip(_names, _groups):
                if _nm in part_obj.sets: del part_obj.sets[_nm]
                part_obj.Set(faces=part_module.FaceArray(faces=list(_gf)), name=_nm)
                print("  Created Part set '{}' ({} faces)".format(_nm, len(_gf)))
                _boun_groups.setdefault((_ax, _side), []).append((_nm, _gf))
        for (_ax, _side), _gl in sorted(_boun_groups.items()):
            for _nm, _gf in _gl:
                _sname = _nm.replace('BOUN_', 'SURF_')
                if _sname in part_obj.sets: del part_obj.sets[_sname]
                try:
                    part_obj.Set(faces=part_module.FaceArray(faces=list(_gf)), name=_sname)
                    print("  Created Part set '{}' (alias of {})".format(_sname, _nm))
                except Exception as _e:
                    print("  WARNING: Could not create SURF alias '{}': {}".format(_sname, _e))
            if len(_gl) > 1:
                _uname = 'BOUN_{}{}'.format(_ax, _side)
                if _uname in part_obj.sets: del part_obj.sets[_uname]
                _allf = [_f for _nm, _gf in _gl for _f in _gf]
                part_obj.Set(faces=part_module.FaceArray(faces=list(_allf)), name=_uname)
                print("  Created Part set '{}' ({} faces, union)".format(_uname, len(_allf)))
                _usname = _uname.replace('BOUN_', 'SURF_')
                if _usname in part_obj.sets: del part_obj.sets[_usname]
                part_obj.Set(faces=part_module.FaceArray(faces=list(_allf)), name=_usname)
                print("  Created Part set '{}' (alias of {})".format(_usname, _uname))
        _allowed_edge_indices = set()
        for _bn in list(part_obj.sets.keys()):
            if _bn.startswith('BOUN_') or _bn.startswith('SURF_'):
                try:
                    for _f in part_obj.sets[_bn].faces:
                        try:
                            for _ei in _f.getEdges(): _allowed_edge_indices.add(_ei)
                        except Exception: pass
                except Exception: pass
        _edge_defs = []
        for _ai, _a in enumerate(['x', 'y', 'z']):
            for _bi in range(_ai + 1, 3):
                _b = ['x', 'y', 'z'][_bi]
                for _sa in ('lo', 'hi'):
                    for _sb in ('lo', 'hi'):
                        _edge_defs.append((_a, _sa, _b, _sb))
        _bvals = {'xlo': x_min_boun, 'xhi': x_max_boun, 'ylo': y_min_boun, 'yhi': y_max_boun, 'zlo': z_min_boun, 'zhi': z_max_boun}
        _svals = {'x_min': x_min_search, 'x_max': x_max_search, 'y_min': y_min_search, 'y_max': y_max_search, 'z_min': z_min_search, 'z_max': z_max_search}
        _kept_edge_vert_indices = set()
        for (_a, _sa, _b, _sb) in _edge_defs:
            _ea = _boun_groups.get((_a, _sa), [])
            _eb = _boun_groups.get((_b, _sb), [])
            if not _ea or not _eb:
                continue
            for _na, _ga in _ea:
                _edges_a = set()
                for _f in _ga:
                    try:
                        _edges_a.update(_f.getEdges())
                    except Exception: pass
                for _nb, _gb in _eb:
                    _edges_b = set()
                    for _f in _gb:
                        try:
                            _edges_b.update(_f.getEdges())
                        except Exception: pass
                    _ename = 'EDGE_{}_{}'.format(_na.replace('BOUN_', ''), _nb.replace('BOUN_', ''))
                    if _ename in part_obj.sets: del part_obj.sets[_ename]
                    _kwargs = {'xMin': _svals['x_min'] - tol_boun, 'xMax': _svals['x_max'] + tol_boun,
                               'yMin': _svals['y_min'] - tol_boun, 'yMax': _svals['y_max'] + tol_boun,
                               'zMin': _svals['z_min'] - tol_boun, 'zMax': _svals['z_max'] + tol_boun}
                    _kwargs[_a + 'Min'] = _bvals[_a + _sa] - tol_boun
                    _kwargs[_a + 'Max'] = _bvals[_a + _sa] + tol_boun
                    _kwargs[_b + 'Min'] = _bvals[_b + _sb] - tol_boun
                    _kwargs[_b + 'Max'] = _bvals[_b + _sb] + tol_boun
                    try:
                        _edges_found = part_obj.edges.getByBoundingBox(**_kwargs)
                    except Exception as _e:
                        print("  WARNING: getByBoundingBox failed for '{}': {}".format(_ename, _e))
                        continue
                    _shared = _edges_a & _edges_b
                    _final = []
                    if _edges_found:
                        for _e in _edges_found:
                            if _e.index in _shared and (not _allowed_edge_indices or _e.index in _allowed_edge_indices):
                                _final.append(_e)
                    if _final:
                        try:
                            part_obj.Set(edges=part_module.EdgeArray(edges=_final), name=_ename)
                        except Exception:
                            part_obj.Set(edges=_final, name=_ename)
                        print("  Created Part set '{}' ({} edges)".format(_ename, len(_final)))
                        try:
                            for _e in _final:
                                try:
                                    for _vi in _e.getVertices(): _kept_edge_vert_indices.add(_vi)
                                except Exception: pass
                        except Exception: pass
                    else:
                        print("  WARNING: No edges for Part set '{}' (possibly due to PAD exclusion). Skipping creation.".format(_ename))
        for _sx in ('lo', 'hi'):
            for _sy in ('lo', 'hi'):
                for _sz in ('lo', 'hi'):
                    try:
                        _verts_found = part_obj.vertices.getByBoundingBox(xMin=_bvals['x' + _sx] - tol_boun, xMax=_bvals['x' + _sx] + tol_boun,
                                                                          yMin=_bvals['y' + _sy] - tol_boun, yMax=_bvals['y' + _sy] + tol_boun,
                                                                          zMin=_bvals['z' + _sz] - tol_boun, zMax=_bvals['z' + _sz] + tol_boun)
                    except Exception as _e:
                        print("  WARNING: getByBoundingBox failed for corner '{}{}{}': {}".format(_sx, _sy, _sz, _e))
                        continue
                    _vfinal = []
                    if _verts_found:
                        for _v in _verts_found:
                            if not _kept_edge_vert_indices or _v.index in _kept_edge_vert_indices:
                                _vfinal.append(_v)
                    if not _vfinal:
                        print("  WARNING: No vertices for corner '{}{}{}' (possibly due to PAD exclusion). Skipping creation.".format(_sx, _sy, _sz))
                        continue
                    _parts = []
                    for _a, _s in (('x', _sx), ('y', _sy), ('z', _sz)):
                        _groups = _boun_groups.get((_a, _s), [])
                        if len(_groups) <= 1:
                            _parts.append('{}{}'.format(_a, _s))
                            continue
                        _hit = None
                        for _gn, _gf in _groups:
                            _gverts = set()
                            for _f in _gf:
                                try:
                                    for _vi in _f.getVertices(): _gverts.add(_vi)
                                except Exception: pass
                            if any(_v.index in _gverts for _v in _vfinal):
                                _hit = _gn
                                break
                        _parts.append(_hit.replace('BOUN_', '') if _hit else '{}{}'.format(_a, _s))
                    _vname = 'VERT_' + '_'.join(_parts)
                    if _vname in part_obj.sets: del part_obj.sets[_vname]
                    try:
                        part_obj.Set(vertices=part_module.VertexArray(vertices=_vfinal), name=_vname)
                    except Exception:
                        part_obj.Set(vertices=_vfinal, name=_vname)
                    print("  Created Part set '{}' ({} vertices)".format(_vname, len(_vfinal)))


def create_custom_boundary_sets(part_obj, boundary_features, overall_part_bounds, boun_set_bounds, tol_boun):
    print("\nCreating Custom Boundary Feature Sets...")
    is_2d = fe_dimensionality == '2d'
    axes_chars = ['x', 'y', 'z']
    
    for bf in boundary_features:
        set_name = bf['name']
        if sys.version_info[0] < 3: set_name = set_name.encode('utf-8')
        b_type = bf['type']
        
        boun_name_key = bf['boundary']
        if sys.version_info[0] < 3: boun_name_key = boun_name_key.encode('utf-8')
        
        # Must be a subset of an existing BOUN_*/SURF_*/EDGE_*/VERT_* set
        if boun_name_key not in part_obj.sets:
            _children = sorted([n for n in part_obj.sets.keys() if n.startswith(boun_name_key) and str(n[len(boun_name_key):]).isdigit()])
            if not _children:
                print("  WARNING: Parent set '{}' not found. Cannot create custom set '{}'.".format(boun_name_key, set_name))
                continue
            _uf, _ue, _uv = [], [], []
            for _cn in _children:
                try:
                    for _f in part_obj.sets[_cn].faces: _uf.append(_f)
                except Exception: pass
                try:
                    for _e in part_obj.sets[_cn].edges: _ue.append(_e)
                except Exception: pass
                try:
                    for _v in part_obj.sets[_cn].vertices: _uv.append(_v)
                except Exception: pass
            try:
                if _uf: part_obj.Set(faces=part_module.FaceArray(faces=list(_uf)), name=boun_name_key)
                elif _ue: part_obj.Set(edges=part_module.EdgeArray(edges=list(_ue)), name=boun_name_key)
                elif _uv: part_obj.Set(vertices=part_module.VertexArray(vertices=list(_uv)), name=boun_name_key)
                else:
                    print("  WARNING: Parent set '{}' not found. Cannot create custom set '{}'.".format(boun_name_key, set_name))
                    continue
            except Exception:
                print("  WARNING: Parent set '{}' not found. Cannot create custom set '{}'.".format(boun_name_key, set_name))
                continue

        # Partition boundary geometry for tet mode (face-local, no bulk slicing)
        if fe_element_shape == 'tet' or is_2d:
            coords_to_partition = {'x': [], 'y': [], 'z': []}
            if b_type == 'point':
                c = bf['coords']
                for i, ax_char in enumerate(axes_chars):
                    if ax_char not in boun_name_key and c[i] is not None:
                        coords_to_partition[ax_char].append(c[i])
            elif b_type == 'line':
                ax_idx = axes_chars.index(bf['perpendicular_to'].lower())
                coords_to_partition[axes_chars[ax_idx]].append(bf['coord'])
            elif b_type == 'strip':
                ax_par = bf['parallel_to'].lower()
                _baxes = [ax for ax in axes_chars if ax in boun_name_key.lower()]
                if is_2d and dropped_axis is not None:
                    _ip = [axes_chars[i] for i in kept_axes if axes_chars[i] not in _baxes]
                    _ax_part = _ip[0] if _ip else ax_par
                else:
                    _sfree = [ax for ax in axes_chars if ax != ax_par and ax not in _baxes]
                    _ax_part = _sfree[0] if _sfree else ax_par
                coords_to_partition[_ax_part].extend(bf['bounds'])
            elif b_type == 'patch':
                c = bf['center']
                if 'size' in bf:
                    s = bf['size']
                    for ax_idx, ax_char in enumerate(axes_chars):
                        if ax_char not in boun_name_key and ax_idx < len(s) and s[ax_idx] > 0:
                            coords_to_partition[ax_char].extend([c[ax_idx] - s[ax_idx]/2.0, c[ax_idx] + s[ax_idx]/2.0])
                else:
                    for ax_char in axes_chars:
                        if 'width_' + ax_char in bf:
                            w = bf['width_' + ax_char]
                            ax_idx = axes_chars.index(ax_char)
                            coords_to_partition[ax_char].extend([c[ax_idx] - w/2.0, c[ax_idx] + w/2.0])

            _parent_for_part = part_obj.sets[boun_name_key]
            _parent_has_faces = False
            _parent_has_edges = False
            try:
                _parent_has_faces = len(_parent_for_part.faces) > 0
            except Exception: pass
            try:
                _parent_has_edges = len(_parent_for_part.edges) > 0
            except Exception: pass
            if is_2d and dropped_axis is not None:
                # 2D: partition edges without partitioning the face, using Datum Planes
                boun_normal_ax = next(ax for ax in axes_chars if ax in boun_name_key.lower())
                boun_normal_idx_3d = axes_chars.index(boun_normal_ax)
                
                for axis in axes_chars:
                    ax_idx_3d = axes_chars.index(axis)
                    if ax_idx_3d == dropped_axis or ax_idx_3d == boun_normal_idx_3d: continue
                    for coord in coords_to_partition[axis]:
                        try:
                            if ax_idx_3d == kept_axes[0]:
                                d = part_obj.DatumPlaneByPrincipalPlane(principalPlane=part_module.YZPLANE, offset=coord)
                            elif ax_idx_3d == kept_axes[1]:
                                d = part_obj.DatumPlaneByPrincipalPlane(principalPlane=part_module.XZPLANE, offset=coord)
                            
                            if _parent_has_edges:
                                part_obj.PartitionEdgeByDatumPlane(edges=_parent_for_part.edges, datumPlane=part_obj.datums[d.id])
                        except Exception as e:
                            pass
            elif fe_element_shape == 'tet':
                # 3D: partition faces by datum planes (edges if parent is EDGE_*)
                for axis, principal_plane in [('x', part_module.YZPLANE), ('y', part_module.XZPLANE), ('z', part_module.XYPLANE)]:
                    for coord in coords_to_partition[axis]:
                        try:
                            d = part_obj.DatumPlaneByPrincipalPlane(principalPlane=principal_plane, offset=coord)
                            if _parent_has_faces:
                                part_obj.PartitionFaceByDatumPlane(faces=_parent_for_part.faces, datumPlane=part_obj.datums[d.id])
                            elif _parent_has_edges:
                                part_obj.PartitionEdgeByDatumPlane(edges=_parent_for_part.edges, datumPlane=part_obj.datums[d.id])
                        except Exception as e:
                            pass

        parent_set = part_obj.sets[boun_name_key]
        _bkey = boun_name_key.lower() if isinstance(boun_name_key, str) else boun_name_key
        _boun_axes = [ax for ax in axes_chars if ax in _bkey]
        try:
            _pdim_faces = len(parent_set.faces) > 0
        except Exception:
            _pdim_faces = False
        try:
            _pdim_edges = len(parent_set.edges) > 0
        except Exception:
            _pdim_edges = False
        parent_dim = 2 if _pdim_faces else (1 if _pdim_edges else 0)

        # Calculate bounding box bounds for extraction based on feature type
        bb_min = [overall_part_bounds['x_min']-tol_boun, overall_part_bounds['y_min']-tol_boun, overall_part_bounds['z_min']-tol_boun]
        bb_max = [overall_part_bounds['x_max']+tol_boun, overall_part_bounds['y_max']+tol_boun, overall_part_bounds['z_max']+tol_boun]
        
        # Restrict tangential axes based on feature type
        if b_type == 'point':
            c = bf['coords']
            for i, ax_char in enumerate(axes_chars):
                if ax_char not in boun_name_key:
                    bb_min[i] = max(bb_min[i], c[i] - tol_boun)
                    bb_max[i] = min(bb_max[i], c[i] + tol_boun)
        elif b_type == 'line':
            ax_idx = axes_chars.index(bf['perpendicular_to'].lower())
            val = bf['coord']
            bb_min[ax_idx] = max(bb_min[ax_idx], val - tol_boun)
            bb_max[ax_idx] = min(bb_max[ax_idx], val + tol_boun)
        elif b_type == 'strip':
            ax_par = bf['parallel_to'].lower()
            _free = [ax for ax in axes_chars if ax != ax_par and ax not in _boun_axes]
            _ip = [ax for ax in [axes_chars[i] for i in kept_axes] if ax not in _boun_axes] if is_2d else []
            ax_perp = _ip[0] if _ip else (_free or [ax_par])[0]
            ax_idx = axes_chars.index(ax_perp)
            bb_min[ax_idx] = max(bb_min[ax_idx], bf['bounds'][0] - tol_boun)
            bb_max[ax_idx] = min(bb_max[ax_idx], bf['bounds'][1] + tol_boun)
        elif b_type == 'patch':
            c = bf['center']
            if 'size' in bf:
                s = bf['size']
                for ax_idx, ax_char in enumerate(axes_chars):
                    if (ax_char not in _boun_axes or parent_dim == 0) and ax_idx < len(s) and s[ax_idx] > 0:
                        bb_min[ax_idx] = max(bb_min[ax_idx], c[ax_idx] - s[ax_idx]/2.0 - tol_boun)
                        bb_max[ax_idx] = min(bb_max[ax_idx], c[ax_idx] + s[ax_idx]/2.0 + tol_boun)
            else:
                for ax in axes_chars:
                    if 'width_' + ax in bf:
                        w = bf['width_' + ax]
                        ax_idx = axes_chars.index(ax)
                        bb_min[ax_idx] = max(bb_min[ax_idx], c[ax_idx] - w/2.0 - tol_boun)
                        bb_max[ax_idx] = min(bb_max[ax_idx], c[ax_idx] + w/2.0 + tol_boun)

        # In 2D, remap bounding box from 3D indices to Abaqus 2D coordinate system
        # Abaqus 2D: X = 3D kept_axes[0], Y = 3D kept_axes[1], Z = 0
        if is_2d and dropped_axis is not None:
            bb_min = [bb_min[kept_axes[0]], bb_min[kept_axes[1]], -tol_boun]
            bb_max = [bb_max[kept_axes[0]], bb_max[kept_axes[1]], tol_boun]

        # Pre-calculate valid parent indices with lookup dim clamped to parent dim
        valid_indices = set()
        if parent_dim >= 2:
            target_is_face = b_type in ['strip', 'patch'] and not is_2d
            target_is_edge = (b_type == 'line' and not is_2d) or (b_type in ['strip', 'patch'] and is_2d)
            target_is_vertex = b_type == 'point' or (b_type == 'line' and is_2d)
        elif parent_dim == 1:
            target_is_face = False
            if is_2d:
                target_is_edge = b_type in ['strip', 'patch']
                target_is_vertex = b_type in ['point', 'line']
            else:
                _perp_free = (b_type == 'line' and bf['perpendicular_to'].lower() not in boun_name_key.lower())
                target_is_edge = b_type in ['strip', 'patch'] or (b_type == 'line' and not _perp_free)
                target_is_vertex = b_type == 'point' or (b_type == 'line' and _perp_free)
        else:
            target_is_face = False
            target_is_edge = False
            target_is_vertex = True
        _valid_faces, _valid_edges, _valid_verts = set(), set(), set()
        try:
            for p_item in parent_set.faces:
                _valid_faces.add(p_item.index)
                try:
                    for edge_idx in p_item.getEdges(): _valid_edges.add(edge_idx)
                except Exception: pass
                try:
                    for vert_idx in p_item.getVertices(): _valid_verts.add(vert_idx)
                except Exception: pass
        except Exception: pass
        try:
            for p_item in parent_set.edges:
                _valid_edges.add(p_item.index)
                try:
                    for vert_idx in p_item.getVertices(): _valid_verts.add(vert_idx)
                except Exception: pass
        except Exception: pass
        try:
            for p_item in parent_set.vertices:
                _valid_verts.add(p_item.index)
        except Exception: pass
        if target_is_face:
            valid_indices = _valid_faces
        elif target_is_edge:
            valid_indices = _valid_edges
        elif target_is_vertex:
            valid_indices = _valid_verts

        # Extract items
        if target_is_face: target_entity = part_obj.faces
        elif target_is_edge: target_entity = part_obj.edges
        else: target_entity = part_obj.vertices

        candidates = target_entity.getByBoundingBox(
            xMin=bb_min[0], yMin=bb_min[1], zMin=bb_min[2],
            xMax=bb_max[0], yMax=bb_max[1], zMax=bb_max[2]
        )
        
        final_items = []
        if candidates:
            for cand in candidates:
                if cand.index in valid_indices:
                    final_items.append(cand)

        if set_name in part_obj.sets: del part_obj.sets[set_name]
        
        if final_items:
            if target_is_face:
                part_obj.Set(faces=part_module.FaceArray(faces=final_items), name=set_name)
            elif target_is_edge:
                part_obj.Set(edges=part_module.EdgeArray(edges=final_items), name=set_name)
            else:
                part_obj.Set(vertices=part_module.VertexArray(vertices=final_items), name=set_name)
            print("  Created Custom Set '{}' ({} items) from parent '{}'".format(set_name, len(final_items), boun_name_key))
        else:
            print("  WARNING: No valid entities found for custom set '{}' within parent '{}'.".format(set_name, boun_name_key))


def assign_mesh_controls_and_generate(part_obj, mesh_size_global, bridge_cellset_flag, mesh_md_region_flag, mesh_cutout_region_flag,
                                      coarsening_factor, md_iface_bounds, bridge_thick, tol_geom, lammps_box):
    print("\nAssigning mesh controls and generating mesh for '{}'...".format(part_obj.name))
    is_2d = fe_dimensionality == '2d'
    if is_2d and not part_obj.faces: raise ValueError("Part '{}' has no faces to mesh.".format(part_obj.name))
    if not is_2d and not part_obj.cells: raise ValueError("Part '{}' has no cells to mesh.".format(part_obj.name))

    meshed_region_items_list =[]
    def extract_items(set_obj):
        return set_obj.faces if is_2d else set_obj.cells

    if 'FE' in part_obj.sets and extract_items(part_obj.sets['FE']):
        meshed_region_items_list.extend(extract_items(part_obj.sets['FE']))
        print("  FE region ({} items) marked for meshing.".format(len(extract_items(part_obj.sets['FE']))))

    for _bn in _numbered_set_names(part_obj, 'BD'):
        if extract_items(part_obj.sets[_bn]):
            meshed_region_items_list.extend(extract_items(part_obj.sets[_bn]))
            print("  {} region ({} items) marked for meshing.".format(_bn, len(extract_items(part_obj.sets[_bn]))))

    if 'PAD' in part_obj.sets and extract_items(part_obj.sets['PAD']):
        meshed_region_items_list.extend(extract_items(part_obj.sets['PAD']))
        print("  PAD region ({} items) marked for meshing.".format(len(extract_items(part_obj.sets['PAD']))))

    if mesh_md_region_flag:
        for _mn in _numbered_set_names(part_obj, 'MD'):
            if extract_items(part_obj.sets[_mn]):
                meshed_region_items_list.extend(extract_items(part_obj.sets[_mn]))
                print("  {} region ({} items) marked for meshing.".format(_mn, len(extract_items(part_obj.sets[_mn]))))

    if mesh_cutout_region_flag:
        if 'EMPTY' in part_obj.sets and extract_items(part_obj.sets['EMPTY']):
            meshed_region_items_list.extend(extract_items(part_obj.sets['EMPTY']))
            print("  EMPTY region ({} items) marked for meshing.".format(len(extract_items(part_obj.sets['EMPTY']))))

    if not meshed_region_items_list:
        print("  WARNING: No items found in designated regions to mesh. Skipping mesh generation.")
        return

    unique_items_to_mesh =[]
    seen_indices = set()
    for item in meshed_region_items_list:
        if item.index not in seen_indices:
            unique_items_to_mesh.append(item)
            seen_indices.add(item.index)

    if not unique_items_to_mesh:
        print("  WARNING: No unique items found to mesh. Skipping mesh generation.")
        return

    all_meshed_region = part_module.FaceArray(faces=unique_items_to_mesh) if is_2d else part_module.CellArray(cells=unique_items_to_mesh)

    if fe_element_shape == 'tet':
        if is_2d:
            elemTypeTri = mesh.ElemType(elemCode=CPE3, elemLibrary=STANDARD)
            part_obj.setElementType(regions=(all_meshed_region,), elemTypes=(elemTypeTri,))
            part_obj.setMeshControls(regions=all_meshed_region, elemShape=TRI, technique=FREE)
            print("  Assigned TRI/FREE (CPE3) to meshed 2D regions.")
        else:
            elemTypeTet = mesh.ElemType(elemCode=C3D4, elemLibrary=STANDARD)
            part_obj.setElementType(regions=(all_meshed_region,), elemTypes=(elemTypeTet,))
            part_obj.setMeshControls(regions=all_meshed_region, elemShape=TET, technique=FREE)
            print("  Assigned TET/FREE (C3D4) to meshed 3D regions.")
    else:
        if is_2d:
            elemType1 = mesh.ElemType(elemCode=CPE4, elemLibrary=STANDARD)
            elemType2 = mesh.ElemType(elemCode=CPE3, elemLibrary=STANDARD)
            part_obj.setElementType(regions=(all_meshed_region,), elemTypes=(elemType1, elemType2))
            part_obj.setMeshControls(regions=all_meshed_region, elemShape=QUAD_DOMINATED, technique=FREE)
            print("  Assigned QUAD_DOMINATED/FREE (CPE4/CPE3) to meshed 2D regions.")
        else:
            elemType1 = mesh.ElemType(elemCode=C3D8, elemLibrary=STANDARD)
            elemType2 = mesh.ElemType(elemCode=C3D6, elemLibrary=STANDARD)
            elemType3 = mesh.ElemType(elemCode=C3D4, elemLibrary=STANDARD)
            part_obj.setElementType(regions=(all_meshed_region,), elemTypes=(elemType1, elemType2, elemType3))
            try:
                part_obj.setMeshControls(regions=all_meshed_region, technique=SWEEP)
                print("  Assigned SWEEP (C3D8/C3D6/C3D4) to meshed 3D regions.")
            except AbaqusException as e_meshc: 
                print("  WARNING: Failed to apply SWEEP control: {}. Using default.".format(e_meshc))

    # Evaluate coarsening/refinement
    eff_coarsening = coarsening_factor if (coarsening_factor is not None and coarsening_factor > 0) else 1.0
    outer_mesh_size = mesh_size_global * eff_coarsening

    # Seed the whole part globally with the outer size first
    part_obj.seedPart(size=outer_mesh_size, deviationFactor=0.1, minSizeFactor=0.1)
    print("  Seeded entire part globally with size={:.3f}".format(outer_mesh_size))

    if eff_coarsening != 1.0:
        print("  Applying local inner mesh size={:.3f} for coarsening factor={}".format(mesh_size_global, eff_coarsening))
        
        # Pure MD bounds (Core block)
        md_x_min = md_iface_bounds['xlo'] - tol_geom
        md_x_max = md_iface_bounds['xhi'] + tol_geom
        md_y_min = md_iface_bounds['ylo'] - tol_geom
        md_y_max = md_iface_bounds['yhi'] + tol_geom
        md_z_min = md_iface_bounds['zlo'] - tol_geom
        md_z_max = md_iface_bounds['zhi'] + tol_geom

        # Full BD bounds (Core block + bridge extensions)
        bd_x_min = md_iface_bounds['xlo'] - bridge_thick - tol_geom
        bd_x_max = md_iface_bounds['xhi'] + bridge_thick + tol_geom
        bd_y_min = md_iface_bounds['ylo'] - bridge_thick - tol_geom
        bd_y_max = md_iface_bounds['yhi'] + bridge_thick + tol_geom
        bd_z_min = md_iface_bounds['zlo'] - bridge_thick - tol_geom
        bd_z_max = md_iface_bounds['zhi'] + bridge_thick + tol_geom
        
        dropped_center = 0.0
        if is_2d:
            ax_chars = ['x', 'y', 'z']
            dropped_center = (lammps_box[ax_chars[dropped_axis]+'lo'] + lammps_box[ax_chars[dropped_axis]+'hi']) / 2.0
            
        fine_edges = []
        coarse_edges = []
        
        for edge in part_obj.edges:

            v_indices = edge.getVertices()
            v1_coords = part_obj.vertices[v_indices[0]].pointOn[0]
            if len(v_indices) > 1:
                v2_coords = part_obj.vertices[v_indices[1]].pointOn[0]
            else:
                v2_coords = v1_coords 
                
            x1, y1, z1 = v1_coords[0], v1_coords[1], v1_coords[2] if not is_2d else 0.0
            x2, y2, z2 = v2_coords[0], v2_coords[1], v2_coords[2] if not is_2d else 0.0
            
            if is_2d:
                x1, y1, z1 = map_2d_to_3d((x1, y1), dropped_axis_val=dropped_center)
                x2, y2, z2 = map_2d_to_3d((x2, y2), dropped_axis_val=dropped_center)
                
            if fe_element_shape == 'tet':
                # --- UNSTRUCTURED 3D BOUNDING BOX CLASSIFICATION (TET) ---
                c_min_x, c_max_x = min(x1, x2), max(x1, x2)
                c_min_y, c_max_y = min(y1, y2), max(y1, y2)
                c_min_z, c_max_z = min(z1, z2), max(z1, z2)
                
                edge_min = [c_min_x, c_min_y, c_min_z]
                edge_max = [c_max_x, c_max_y, c_max_z]
                active_axes = [i for i in range(3) if not is_2d or i != dropped_axis]
                is_fully_inside = any(all(edge_min[i] >= box[axis+'lo'] - tol_geom and edge_max[i] <= box[axis+'hi'] + tol_geom for i, axis in enumerate('xyz') if i in active_axes) for box in md_boxes)
                is_fully_outside = all(any(edge_max[i] < box[axis+'lo'] - tol_geom or edge_min[i] > box[axis+'hi'] + tol_geom for i, axis in enumerate('xyz') if i in active_axes) for box in md_boxes)
                
                if is_fully_inside:
                    fine_edges.append(edge)
                elif is_fully_outside:
                    edge_len = math.sqrt((x2-x1)**2 + (y2-y1)**2 + (z2-z1)**2)
                    if edge_len >= outer_mesh_size * 0.1:
                        coarse_edges.append(edge)
                else:
                    # Transition edges (radial lines spanning from BD to PAD boundary) are left unseeded
                    # so Abaqus Free Mesher can naturally and smoothly grade the elements along them!
                    pass

            else:
                # --- ORIGINAL MIDPOINT/AXIAL CLASSIFICATION (HEX/SWEEP) ---
                mx = (x1 + x2) / 2.0
                my = (y1 + y2) / 2.0
                mz = (z1 + z2) / 2.0
                
                # Single large bounding box (Pure MD + bridge in all directions simultaneously)
                midpoint = [mx, my, mz]
                if any(all(box[axis+'lo'] - tol_geom <= midpoint[i] <= box[axis+'hi'] + tol_geom for i, axis in enumerate('xyz') if not is_2d or i != dropped_axis) for box in md_boxes):
                    fine_edges.append(edge)
                
        if fine_edges:
            part_obj.seedEdgeBySize(edges=part_module.EdgeArray(edges=fine_edges), size=mesh_size_global, deviationFactor=0.1, minSizeFactor=0.1)
            print("  Seeded {} inner edges with explicit FINE mesh size={:.3f}".format(len(fine_edges), mesh_size_global))
            
        if coarse_edges:
            part_obj.seedEdgeBySize(edges=part_module.EdgeArray(edges=coarse_edges), size=outer_mesh_size, deviationFactor=0.1, minSizeFactor=0.1)
            print("  Seeded {} topological outer edges with explicit COARSE mesh size={:.3f}".format(len(coarse_edges), outer_mesh_size))

    print("  Generating mesh for designated regions...")
    try:
        part_obj.generateMesh(regions=(all_meshed_region,))
    except AbaqusException as e:
        if eff_coarsening != 1.0 and not is_2d:
            print("  WARNING: SWEEP meshing failed to resolve unstructured transition. Falling back to FREE/TET meshing (Error: {})...".format(e))
            elemTypeTet = mesh.ElemType(elemCode=C3D4, elemLibrary=STANDARD)
            part_obj.setElementType(regions=(all_meshed_region,), elemTypes=(elemTypeTet,))
            part_obj.setMeshControls(regions=all_meshed_region, elemShape=TET, technique=FREE)
            part_obj.generateMesh(regions=(all_meshed_region,))
        else:
            raise

    if not part_obj.elements: print("  WARNING: Mesh generation resulted in 0 elements for '{}'.".format(part_obj.name))
    else: print("  Mesh generated for designated regions: {} nodes, {} elements.".format(len(part_obj.nodes), len(part_obj.elements)))


def create_iface_nodes(part_obj):
    print("\nCreating 'iface' node set for '{}'...".format(part_obj.name))
    if 'iface' in part_obj.sets: del part_obj.sets['iface']

    if not part_obj.elements:
        print("  Part '{}' has no meshed elements at all. Cannot create 'iface' set.".format(part_obj.name))
        part_obj.Set(name='iface', nodes=part_module.NodeArray([])); return

    is_2d = fe_dimensionality == '2d'
    md_set_names = [s for s in _numbered_set_names(part_obj, 'MD') if (not is_2d and part_obj.sets[s].cells) or (is_2d and part_obj.sets[s].faces)]
    if not md_set_names:
        print("  'MD' region set not found or empty for part '{}'. Cannot find 'iface' nodes.".format(part_obj.name))
        part_obj.Set(name='iface', nodes=part_module.NodeArray([])); return

    fe_bd_node_labels = set()
    sets_to_check = ['FE']
    if bridge_cellset: sets_to_check.extend(_numbered_set_names(part_obj, 'BD'))

    for set_name in sets_to_check:
        if set_name in part_obj.sets:
            # Handle elements directly if it is an element set
            if part_obj.sets[set_name].elements:
                for elem in part_obj.sets[set_name].elements:
                    for node_obj in elem.getNodes(): fe_bd_node_labels.add(node_obj.label)
            # Handle 3D cells
            elif not is_2d and part_obj.sets[set_name].cells:
                for cell in part_obj.sets[set_name].cells:
                    for elem in cell.getElements():
                        for node_obj in elem.getNodes(): fe_bd_node_labels.add(node_obj.label)
            # Handle 2D faces
            elif is_2d and part_obj.sets[set_name].faces:
                for face in part_obj.sets[set_name].faces:
                    for elem in face.getElements():
                        for node_obj in elem.getNodes(): fe_bd_node_labels.add(node_obj.label)

    if not fe_bd_node_labels:
        print("  No nodes found in meshed FE or BD regions. 'iface' will be empty.")
        part_obj.Set(name='iface', nodes=part_module.NodeArray([])); return

    md_boundary_node_labels = set()
    if is_2d:
        for _ms in md_set_names:
            md_face_array = part_obj.sets[_ms].faces
            for face_idx in range(len(md_face_array)):
                current_md_face = md_face_array[face_idx]
                edges_indices = current_md_face.getEdges()
                for edge_idx in edges_indices:
                    nodes_on_edge = part_obj.edges[edge_idx].getNodes()
                    if nodes_on_edge: md_boundary_node_labels.update([n.label for n in nodes_on_edge])
    else:
        for _ms in md_set_names:
            md_cell_array = part_obj.sets[_ms].cells
            for md_cell_index in range(len(md_cell_array)):
                current_md_cell = md_cell_array[md_cell_index]

                md_cell_vertices_indices = current_md_cell.getVertices()
                for vert_idx in md_cell_vertices_indices:
                    nodes_on_vert = part_obj.vertices[vert_idx].getNodes()
                    if nodes_on_vert: md_boundary_node_labels.update([n.label for n in nodes_on_vert])

                md_cell_edges_indices = current_md_cell.getEdges()
                for edge_idx in md_cell_edges_indices:
                    nodes_on_edge = part_obj.edges[edge_idx].getNodes()
                    if nodes_on_edge: md_boundary_node_labels.update([n.label for n in nodes_on_edge])

                md_cell_faces_indices = current_md_cell.getFaces()
                for face_idx in md_cell_faces_indices:
                    nodes_on_face = part_obj.faces[face_idx].getNodes()
                    if nodes_on_face: md_boundary_node_labels.update([n.label for n in nodes_on_face])

    if not md_boundary_node_labels:
        print("  No geometric boundary nodes found for MD region. 'iface' will be empty.")
        part_obj.Set(name='iface', nodes=part_module.NodeArray([])); return

    iface_labels = list(fe_bd_node_labels.intersection(md_boundary_node_labels))

    if iface_labels:
        print("  Identified {} candidate interface node labels from intersection.".format(len(iface_labels)))
        try:
            iface_nodes_seq = part_obj.nodes.sequenceFromLabels(labels=iface_labels)
            if not iface_nodes_seq:
                print("  Resulting node sequence for 'iface' is empty. Creating an empty set.")
                part_obj.Set(name='iface', nodes=part_module.NodeArray([]))
                return

            part_obj.Set(name='iface', nodes=iface_nodes_seq)
            print("  Successfully created 'iface' node set with {} nodes.".format(len(iface_nodes_seq)))
        except AbaqusException as e_iface:
            print("  Error creating 'iface' set from labels: {}. Creating an empty set.".format(e_iface))
            part_obj.Set(name='iface', nodes=part_module.NodeArray([]))
    else:
        print("  No common interface nodes found between (FE/BD element nodes) and (MD cell boundary nodes). Empty 'iface' set.")
        part_obj.Set(name='iface', nodes=part_module.NodeArray([]))


def del_empty_models():
    print("\nCleaning up Abaqus session...")
    models_to_delete = [m for m in mdb.models.keys() if not mdb.models[m].parts]
    for model_key in models_to_delete: del mdb.models[model_key]; print("  Deleted empty model '{}'.".format(model_key))
    if not models_to_delete: print("  No empty models found.")

# ==============================================================================
# Main mesh generation execution logic
# ==============================================================================
def run_meshing_process():
    myModel = None; myPart = None

    script_dir = os.getcwd()
    try:
        output_file_abs = os.path.abspath(output_file)
        output_dir = os.path.dirname(output_file_abs)
        base_name_for_objects = os.path.basename(output_file_abs)

        if output_dir and not os.path.exists(output_dir):
            print("Creating output directory: {}".format(output_dir))
            os.makedirs(output_dir)
        
        if output_dir:
            print("Changing Abaqus working directory to: {}".format(output_dir))
            os.chdir(output_dir)

        # Sanitize internal object names (Model, Part, Step) according to Abaqus rules:
        # 1. Replace all non-alphanumeric/non-underscore characters with underscores
        # 2. Truncate to 38 characters
        # 3. Forbidden starts/ends: cannot start or end with a digit, space, or underscore
        clean_name = re.sub(r'[^a-zA-Z0-9_]', '_', base_name_for_objects)[:38]
        safe_name = clean_name.strip('0123456789_ ')
        
        # Fallback if the name becomes empty or invalid
        if not safe_name: safe_name = "Model"
        
        model_name = part_name = abq_step_name = _to_native_str(safe_name)
        job_name = _to_native_str(base_name_for_objects)
        cae_file_name = _to_native_str(base_name_for_objects + ".cae")
        
        if model_name not in mdb.models: myModel = mdb.Model(name=model_name)
        else:
            myModel = mdb.models[model_name]
            if part_name in myModel.parts: del myModel.parts[part_name]
            if job_name in mdb.jobs: del mdb.jobs[job_name]

        global md_boxes, md_cores, mean_center
        if params.get('md_domain_bounds'):
            md_boxes = [{key: value * scale_factor for key, value in box.items()} for box in params['md_domain_bounds']]
            lammps_box_orig = {axis + side: (min if side == 'lo' else max)([box[axis+side] for box in md_boxes]) for axis in 'xyz' for side in ('lo', 'hi')}
        else:
            data_file, _ = find_lammps_data_file(script_dir, lammps_file)
            data_file = os.path.abspath(data_file)
            lammps_box_orig = parse_lammps_data(data_file)
            if scale_factor != 1.0:
                for key in lammps_box_orig:
                    lammps_box_orig[key] *= scale_factor

            # Apply md_center_coords shift to box bounds if reading original (non-preprocessed) file
            if not (do_pre or do_post or do_equil):
                md_center = params.get('md_center_coords')
                if md_center and any(v is not None and str(v).lower() != 'none' for v in md_center):
                    axes = ['x', 'y', 'z']
                    for i, ax in enumerate(axes):
                        val = md_center[i] if i < len(md_center) else None
                        if val is None or (isinstance(val, str) and val.lower() == 'none'):
                            continue
                        curr_c = (lammps_box_orig[ax + 'lo'] + lammps_box_orig[ax + 'hi']) / 2.0
                        tgt_c = None
                        if isinstance(val, (int, float)):
                            tgt_c = float(val) * scale_factor
                        elif isinstance(val, str) and val.lower() in ('fe_center', 'fe', 'center'):
                            is_bur = circular_burrito_radius is not None
                            has_min = fe_min_coords and fe_min_coords[i] is not None and fe_min_coords[i] is not False
                            has_max = fe_max_coords and fe_max_coords[i] is not None and fe_max_coords[i] is not False
                            tgt_c = (float(fe_min_coords[i]) + float(fe_max_coords[i])) / 2.0 if (not is_bur and has_min and has_max) else 0.0
                        else:
                            try: tgt_c = float(val) * scale_factor
                            except ValueError: pass
                        if tgt_c is not None:
                            d_shift = tgt_c - curr_c
                            lammps_box_orig[ax + 'lo'] += d_shift
                            lammps_box_orig[ax + 'hi'] += d_shift
            md_boxes = [lammps_box_orig]

        mean_center = {axis: sum([(box[axis+'lo'] + box[axis+'hi']) / 2.0 for box in md_boxes]) / float(len(md_boxes)) for axis in 'xyz'}
        md_cores = []
        for box in md_boxes:
            core = dict(box)
            for i, axis in enumerate('xyz'):
                active_lo = fe_min_coords[i] is not None if circular_burrito_radius is None else i != pbc_direction - 1
                active_hi = fe_max_coords[i] is not None if circular_burrito_radius is None else i != pbc_direction - 1
                if active_lo: core[axis+'lo'] += bridge_thickness
                if active_hi: core[axis+'hi'] -= bridge_thickness
            md_cores.append(core)

        axes = ['x', 'y', 'z']
        active_axes = kept_axes if fe_dimensionality == '2d' else [0, 1, 2]
        for i, first in enumerate(md_boxes):
            for j, second in enumerate(md_boxes[i+1:], i+2):
                if all([min(first[axes[k]+'hi'], second[axes[k]+'hi']) > max(first[axes[k]+'lo'], second[axes[k]+'lo']) + tol for k in active_axes]):
                    print('CRITICAL WARNING: MD domains {} and {} overlap, including their bridge regions.'.format(i+1, j))
        for i, axis in enumerate(axes):
            u_lo = fe_min_coords[i] if circular_burrito_radius is None else (None if i == pbc_direction - 1 else 0)
            u_hi = fe_max_coords[i] if circular_burrito_radius is None else (None if i == pbc_direction - 1 else 0)
            if u_lo is None or u_hi is None:
                for side in ('lo', 'hi'):
                    values = [box[axis+side] for box in md_boxes]
                    if max(values) - min(values) > tol:
                        print('WARNING: MD domain {}{} periodic bounds differ: {}. Shared FE bounds may not match every MD period.'.format(axis, side, values))

        if _file_mode:
            _mb = params['fe_model_bbox']
            for _di, _box in enumerate(md_boxes):
                for _a, _ax in enumerate('xyz'):
                    if _a == _thin_axis:
                        continue
                    if _box[_ax + 'lo'] < _mb[_a] - tol or _box[_ax + 'hi'] > _mb[_a + 3] + tol:
                        print('CRITICAL WARNING: MD domain {} extends outside the FE model in {} (model spans {:.3f}..{:.3f}); part of that domain and its bridge falls outside the FE part.'.format(_di + 1, _ax, _mb[_a], _mb[_a + 3]))
                        break
        sectioning_param = str(params.get('sectioning', 'auto')).lower()
        if sectioning_param == 'auto':
            sectioning_param = 'csg' if fe_element_shape == 'tet' else 'datum'

        overall_part_bounds, physical_partition_coords, md_interface_bounds, boun_set_bounds = calculate_dimensions(
            lammps_box_orig, fe_min_coords, fe_max_coords, bridge_thickness, tol, full_elem_bridge,
            cut_width, cut_shift, notch_width, notch_normal, notch_plane, notch_shift, notch_depth,
            have_padding, default_mesh_size, sectioning_param
        )
        if len(md_boxes) > 1 and sectioning_param != 'csg':
            plane_merge = max(10.0 * tol, 0.005 * default_mesh_size)  # merge nearly coincident box faces of neighbouring domains to avoid sliver cells
            for axis in 'xyz':
                extra = [box[axis+side] for box in md_cores + (md_boxes if full_elem_bridge else []) for side in ('lo', 'hi')]
                coords = sorted(set(physical_partition_coords[axis] + [v for v in extra if overall_part_bounds[axis+'_min'] + tol < v < overall_part_bounds[axis+'_max'] - tol]))
                merged, group = [], []
                for coord in coords:
                    if group and coord - group[-1] > plane_merge:
                        merged.append(sum(group) / len(group))
                        group = []
                    group.append(coord)
                if group: merged.append(sum(group) / len(group))
                if len(merged) < len(coords):
                    print('  Snapped nearly coincident section planes on axis {} (tolerance {}).'.format(axis.upper(), plane_merge))
                physical_partition_coords[axis] = merged
        print("  Final partition coordinates: " + "; ".join("{}: {}".format(axis.upper(), ["{:.4f}".format(c) for c in physical_partition_coords[axis]]) for axis in 'xyz'))
        myPart = create_partitioned_part(myModel, part_name, overall_part_bounds, physical_partition_coords, tol, lammps_box_orig, md_interface_bounds)

        set_tol = max(tol, 10.0 * tol, 0.005 * default_mesh_size)  # merged section planes may sit just outside a box
        if myPart:
            create_part_geometry_sets(myPart, md_interface_bounds, physical_partition_coords, set_tol, bridge_cellset, lammps_box_orig, overall_part_bounds, cut_width, cut_shift, notch_width, notch_normal, notch_plane, notch_shift, notch_depth, have_padding, boun_set_bounds)
            create_part_outer_boundary_sets(myPart, overall_part_bounds, boun_set_bounds, set_tol)
            if params.get('boundary_features'):
                create_custom_boundary_sets(myPart, params['boundary_features'], overall_part_bounds, boun_set_bounds, set_tol)

            if bridge_cellset:
                create_bd_geometry_set(myPart, lammps_box_orig, set_tol)

            assign_mesh_controls_and_generate(myPart, default_mesh_size, bridge_cellset, mesh_md_region, mesh_cutout_region, mesh_coarsening_factor, md_interface_bounds, bridge_thickness, tol, lammps_box_orig)

            if have_iface:
                create_iface_nodes(myPart)
            else:
                print("\nSkipping 'iface' node set creation as per 'have_iface = False'.")

            if bridge_cellset:
                split_bridge_sets_from_mesh(myPart, set_tol)

            if myPart.elements :
                myAssembly = myModel.rootAssembly
                instance_name = (part_name + '-1')[:38]
                if instance_name in myAssembly.instances: del myAssembly.instances[instance_name]
                myAssembly.regenerate()
                inst = myAssembly.Instance(name=instance_name, part=myPart, dependent=ON)
                myAssembly.regenerate(); print("\nAssembly instance '{}' created.".format(instance_name))

                print("\nCreating Step: '{}'...".format(abq_step_name))
                if abq_step_name in myModel.steps: del myModel.steps[abq_step_name]
                myModel.StaticStep(name=abq_step_name, previous='Initial'); print("  Step '{}' created.".format(abq_step_name))

                print("\nCreating Job: '{}'...".format(job_name))
                mdb.Job(name=job_name, model=model_name, type=ANALYSIS, nodalOutputPrecision=FULL, numCpus=1)
                print("  Job '{}' created.".format(job_name))
                mdb.jobs[job_name].writeInput(consistencyChecking=OFF)
                print("  Input file '{}.inp' written to {}.".format(job_name, os.getcwd()))

                if scale_factor != 1.0:
                    inp_path = os.path.join(os.getcwd(), job_name + ".inp")
                    print("  Restoring original massive coordinates in {}.inp...".format(job_name))
                    with open(inp_path, 'r') as f:
                        inp_lines = f.readlines()
                    with open(inp_path, 'w') as f:
                        in_node_section = False
                        for line in inp_lines:
                            stripped = line.strip()
                            if stripped.startswith('*'):
                                in_node_section = stripped.lower().startswith('*node')
                                f.write(line)
                                continue
                            if in_node_section and stripped and not stripped.startswith('**'):
                                parts = line.split(',')
                                if len(parts) >= 3:
                                    try:
                                        node_id = parts[0]
                                        coords = ["{:.15g}".format(float(p.strip()) / scale_factor) for p in parts[1:]]
                                        f.write(node_id + ", " + ", ".join(coords) + "\n")
                                        continue
                                    except ValueError:
                                        pass
                            f.write(line)

                if myModel:
                    mdb.saveAs(pathName=cae_file_name)
                    print("  CAE file saved as '{}' in {}.".format(cae_file_name, os.getcwd()))

                print("\nUpdating viewport...")
                if session.viewports:
                    vp_keys = session.viewports.keys()
                    if vp_keys:
                        vp = session.viewports[vp_keys[0]]
                        vp.setValues(displayedObject=myAssembly); vp.assemblyDisplay.setValues(mesh=ON, loads=ON, bcs=ON)
                        if 'Iso' in session.views: vp.view.setValues(session.views['Iso'])
                        vp.view.fitView(); print("  Viewport updated.")
                    else: print("  No active viewport found to update.")
            else: print("\nSkipping Assembly/Step/BCs/Job: No elements were generated or part is invalid.")
        else:
            print("\nERROR: Part creation failed. Skipping subsequent steps.")

        del_empty_models()

    except IOError as e:
        print("IOError during mesh creation: {}".format(e))
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
    except ValueError as e_val:
        print("ValueError during setup: {}".format(e_val))
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
    except AbaqusException as e_abq:
        print("AbaqusException: {}".format(e_abq))
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
    except Exception as e_unexp:
        print("Unexpected error during mesh creation: {}".format(e_unexp))
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
    print("\n")


# ==============================================================================
# ==============================================================================
# Main execution
# ==============================================================================
# ==============================================================================
if __name__ == "__main__":
    run_meshing_process()

#    # Clean up folder
#    print("\nCleaning up temporary files...")
#    for f in os.listdir('.'):
#        if f.endswith(('.pyc', '.jnl', '.exception', 'abaqus_acis.log', 'fort.7')) or 'abaqus.rpy' in f:
#            try: os.remove(f)
#            except OSError: pass