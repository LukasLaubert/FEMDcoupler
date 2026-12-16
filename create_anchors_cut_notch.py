import os
import glob
import random
import traceback
import math
import bisect
import sys
import json
import time


# ==============================================================================
# Parameter passing
# ==============================================================================
if len(sys.argv) < 2:
    raise ValueError("Usage: python create_anchors_cut_notch.py <config_filename.json>")

config_filename = sys.argv[1]
if not config_filename.endswith('.json'):
    config_filename += '.json'

with open(config_filename, 'r') as f:
    _outer_params = json.load(f)
params = _outer_params

# A multi-domain run keeps one config per system. The runner passes the domain
# index as a second argument; select that domain without writing a per-domain JSON.
domain_index = None
_extra_flags = set()
if len(sys.argv) > 2:
    if sys.argv[2].startswith('--'):
        _extra_flags.update(sys.argv[2:])
    else:
        try:
            domain_index = int(sys.argv[2])
        except ValueError:
            raise ValueError("Domain index must be an integer, got {!r}.".format(sys.argv[2]))
        _extra_flags.update(sys.argv[3:])
_bounds_only = '--bounds_only' in _extra_flags
_skip_preprocess = '--skip_preprocess' in _extra_flags
_cluster_prepare_only = '--cluster_prepare_only' in _extra_flags
_any_fracture = False
if params.get('md_domains'):
    if domain_index is None:
        raise RuntimeError('A multi-domain config needs a domain index: python create_anchors_cut_notch.py <config.json> <index>')
    domains = params['md_domains']
    if not 1 <= domain_index <= len(domains):
        raise ValueError('Domain index {} out of range (1..{}).'.format(domain_index, len(domains)))
    _any_fracture = any(
        any(c is not None for c in d.get('cut_width', [None] * 3)) or d.get('notch_width') is not None
        for d in domains
    )
    base = os.path.abspath(params['output_file'])
    params = dict(domains[domain_index - 1])
    params['output_file'] = '{}{}'.format(base, domain_index)
    params['extra_setup_folder'] = False
    params['md_group_file'] = base + '_domains.json'
    # Shared cluster folder handed down by the runner
    if _outer_params.get('lammps_cluster_dir'):
        params['lammps_cluster_dir'] = _outer_params['lammps_cluster_dir']
    params.pop('md_domains', None)

random_seed = params.get('random_seed')
if random_seed is not None and (isinstance(random_seed, bool) or not isinstance(random_seed, int) or random_seed <= 0):
    raise ValueError('random_seed must be a positive integer or None, got {!r}.'.format(random_seed))
_effective_seed = random_seed if random_seed is not None else random.SystemRandom().randint(1, 900000000)
random.seed(_effective_seed)
params['_resolved_random_seed'] = _effective_seed

# --- FE file-mode extent resolver (CAD file replaces numerics) ---
try:
    _string_types = basestring  # py2 kernel: JSON strings are unicode
except NameError:
    _string_types = str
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
        try:
            import gmsh
        except ImportError:
            raise RuntimeError('fe_model_bbox missing: generate the config via FEMDcoupler_run.py or add the model bounding box [xlo,ylo,zlo,xhi,yhi,zhi].')
        gmsh.initialize()
        try:
            gmsh.model.add('fe_bbox_probe')
            boxes = []
            for f in files:
                for e in gmsh.model.occ.importShapes(os.path.abspath(f)):
                    gmsh.model.occ.synchronize()
                    boxes.append(gmsh.model.getBoundingBox(e[0], e[1]))
            if not boxes:
                raise ValueError('No importable geometry in FE model files.')
            box = [min(b[0] for b in boxes), min(b[1] for b in boxes), min(b[2] for b in boxes), max(b[3] for b in boxes), max(b[4] for b in boxes), max(b[5] for b in boxes)]
        finally:
            gmsh.finalize()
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

fe_min_raw = params.get('fe_min_coords', params.get('domain_min_coords', [None, None, None]))
fe_max_raw = params.get('fe_max_coords', params.get('domain_max_coords', [None, None, None]))
fe_min_coords = [None if v is False else v for v in fe_min_raw]
fe_max_coords = [None if v is False else v for v in fe_max_raw]
circular_burrito_radius = params.get('circular_burrito_radius')
pbc_direction = params.get('pbc_direction')
bridge_thickness = params['bridge_thickness']
default_mesh_size = params['default_mesh_size']

generate_logs = params.get('generate_logs', False)

mesh_md_region = params['mesh_md_region']
mesh_cutout_region = params['mesh_cutout_region']
have_iface = params['have_iface']
have_padding = params['have_padding']
tol = params['tol']

dpd_thickness = params['dpd_thickness']
anchor_eligible_types = params.get('anchor_eligible_types')
anchor_placement_probability = params.get('anchor_placement_probability')
if anchor_placement_probability is None:
    anchor_placement_probability = 0.0
anchor_symmetric_correction = params['anchor_symmetric_correction']
ANCHOR_ATOM_MASS_VAL = params['ANCHOR_ATOM_MASS_VAL']
truncate_chains = params['truncate_chains']
remove_bridge_interactions = params['remove_bridge_interactions']
md_center_coords = params.get('md_center_coords')

md_remove_shape = params['md_remove_shape']
remove_molecules_threshold = params.get('remove_molecules_threshold')

cut_width = params['cut_width']
cut_shift = params['cut_shift']

notch_width = params['notch_width']
notch_normal = params['notch_normal']
notch_plane = params['notch_plane']
notch_shift = params['notch_shift']
notch_depth = params['notch_depth']

# LAMMPS preprocessing parameters (all optional, defaults ensure backward compatibility)
lammps_minimization = params.get('lammps_minimization', False)
lammps_local_command = params.get('lammps_local_command', 'lmp')
lammps_potential_file = params.get('lammps_potential_file')
lammps_units = params.get('lammps_units', 'lj')
lammps_min_style = params.get('lammps_min_style', 'fire')
lammps_min_criteria = params.get('lammps_min_criteria', '0.0 1e-6 10000 20000')
lammps_min_thickness = params.get('lammps_min_thickness', 'bridge')
lammps_pressure_target = params.get('lammps_pressure_target', None)
lammps_fixed_boun_extension = params.get('lammps_fixed_boun_extension', None)
lammps_equilibration = params.get('lammps_equilibration', False)
lammps_equil_steps = params.get('lammps_equil_steps')
lammps_equil_timestep = params.get('lammps_equil_timestep')
lammps_equil_temp = params.get('lammps_equil_temp')
lammps_equil_damp = params.get('lammps_equil_damp', 100)
lammps_equil_thickness = params.get('lammps_equil_thickness', None)
lammps_export_fixed_boundary = params.get('lammps_export_fixed_boundary', False)
lammps_neutralize_dipole = params.get('lammps_neutralize_dipole', False)
lammps_kill_stray_distance = params.get('lammps_kill_stray_distance', None)
lammps_thermo_output = params.get('lammps_thermo_output', None)
lammps_execution_mode = params.get('lammps_execution_mode', 'local')
lammps_cluster_srun_cmd = params.get('lammps_cluster_srun_cmd', 'srun')
lammps_cluster_lammps_cmd = params.get('lammps_cluster_lammps_cmd', 'lmp')
lammps_cluster_header = params.get('lammps_cluster_header')

lammps_file = params['lammps_file']
output_file = params['output_file']

# ==============================================================================
# Logger Class
# ==============================================================================
class Tee(object):
    def __init__(self, name, mode):
        self.file = open(name, mode)
        self.stdout = sys.stdout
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
            self.file.flush()
        self.stdout.write(data)
        self.stdout.flush()
    def flush(self):
        self.file.flush()
        self.stdout.flush()

if generate_logs:
    log_filename = output_file + "_genMD.log"
    # Ensure directory exists if output_file has a path
    log_dir = os.path.dirname(log_filename)
    if log_dir and not os.path.exists(log_dir):
        os.makedirs(log_dir)
    sys.stdout = Tee(log_filename, "a" if _skip_preprocess else "w")

# Log the header so it's captured in the file
print("======================================================================")
print("  MD Data Modification for {}".format(os.path.basename(config_filename)))
print("======================================================================")

# ==============================================================================
# find_lammps_data_file
# ==============================================================================
def find_lammps_data_file(script_dir, specific_name=None):
    file_path = None
    if specific_name:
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
# Atom style and line parsing
# ==============================================================================
def _determine_atom_style_info(atom_section_header_line):
    style_comment_parts = atom_section_header_line.split('#', 1)
    raw_style = style_comment_parts[1].strip().lower() if len(style_comment_parts) > 1 else "atomic"
    style_token = raw_style.split()[0] if raw_style else "atomic"
    info = {'style_name': style_token, 'id_idx': 0, 'first_extra_col_idx': 0}
    if style_token in ('molecular', 'full', 'bond', 'angle'):
        info['mol_id_idx'] = 1; info['type_idx'] = 2; current_idx = 3
    else:
        info['mol_id_idx'] = None; info['type_idx'] = 1; current_idx = 2
    if style_token in ('charge', 'full'):
        info['q_idx'] = current_idx; current_idx += 1
    else:
        info['q_idx'] = None
    info['x_idx'] = current_idx; info['y_idx'] = current_idx + 1; info['z_idx'] = current_idx + 2
    info['first_extra_col_idx'] = info['z_idx'] + 1
    return info

def _parse_atom_line(line_str, style_info):
    parts = line_str.split()
    try:
        atom_type = int(parts[style_info['type_idx']])
        atom = {'id': int(parts[style_info['id_idx']]), 'type': atom_type, 'initial_type': atom_type,
                'x': float(parts[style_info['x_idx']]), 'y': float(parts[style_info['y_idx']]),
                'z': float(parts[style_info['z_idx']]), 'original_parts': parts}
        if style_info['mol_id_idx'] is not None: atom['mol_id'] = int(parts[style_info['mol_id_idx']])
        if style_info['q_idx'] is not None: atom['q'] = float(parts[style_info['q_idx']])
        return atom
    except: return None

# ==============================================================================
# _create_anchor_atom_parts
# ==============================================================================
def _create_anchor_atom_parts(original_atom_data, new_id, anchor_type_id_val, style_info):
    num_original_cols = len(original_atom_data['original_parts'])
    parts = ['0'] * num_original_cols
    parts[style_info['id_idx']] = str(new_id)
    parts[style_info['type_idx']] = str(anchor_type_id_val)
    parts[style_info['x_idx']] = "{:.15g}".format(original_atom_data['x'])
    parts[style_info['y_idx']] = "{:.15g}".format(original_atom_data['y'])
    parts[style_info['z_idx']] = "{:.15g}".format(original_atom_data['z'])
    if style_info['mol_id_idx'] is not None: parts[style_info['mol_id_idx']] = str(original_atom_data.get('mol_id', 0))
    if style_info['q_idx'] is not None: parts[style_info['q_idx']] = '0.0'
    first_extra_idx = style_info['first_extra_col_idx']
    if num_original_cols > first_extra_idx:
        for i in range(first_extra_idx, num_original_cols):
            parts[i] = original_atom_data['original_parts'][i]
    return parts

# ==============================================================================
# Main data parser
# ==============================================================================
def _lammps_section_name(line_str):
    cand = line_str.split('#', 1)[0].strip()
    words = cand.split()
    if words and cand[0].isalpha() and all(w.replace('_', '').isalnum() for w in words):
        return cand
    return None


def _lammps_header_count(line_str):
    clean = line_str.split('#', 1)[0].strip()
    words = clean.split()
    if len(words) >= 2 and words[0].isdigit() and all(w.replace('_', '').isalpha() for w in words[1:]):
        return " ".join(words[1:]), int(words[0])
    return None, None


def _parse_lammps_data_simplified(filepath):
    data = {
        'initial_comment': "", 'ordered_header_count_keys': [],
        'header_counts': {}, 'header_count_lines_map': {},
        'box_bounds_lines': [], 'box_dims': {},
        'section_headers': {}, 'sections_data_lines': {}
    }
    main_data_sections = ("Masses", "Atoms", "Velocities", "Bonds", "Angles", "Dihedrals", "Impropers")

    current_section_name = None
    lines = []
    with open(filepath, 'r') as f: lines = [line.strip() for line in f.readlines()]

    line_iter = iter(lines)
    try: data['initial_comment'] = next(line_iter)
    except StopIteration: return data

    for line in line_iter:
        if not line: continue
        words = line.split()
        if not words: continue

        if current_section_name is None:
            potential_kw, count_val = _lammps_header_count(line)
            if potential_kw is not None:
                if potential_kw not in data['header_counts']:
                    data['ordered_header_count_keys'].append(potential_kw)
                data['header_counts'][potential_kw] = count_val
                data['header_count_lines_map'][potential_kw] = line
                continue

            if len(words) >= 3 and any(val in line for val in ["xlo xhi", "ylo yhi", "zlo zhi"]):
                try:
                    lo, hi = float(words[0]), float(words[1])
                    if "xlo xhi" in line: data['box_dims']['x'] = [lo, hi]
                    elif "ylo yhi" in line: data['box_dims']['y'] = [lo, hi]
                    elif "zlo zhi" in line: data['box_dims']['z'] = [lo, hi]
                    data['box_bounds_lines'].append(line)
                    continue
                except ValueError: pass

        section_header_candidate = _lammps_section_name(line)
        if section_header_candidate:
            current_section_name = section_header_candidate
            if current_section_name in main_data_sections:
                data['section_headers'][current_section_name] = line
                data['sections_data_lines'][current_section_name] = []
            continue

        if current_section_name and current_section_name in main_data_sections:
            data['sections_data_lines'][current_section_name].append(line)

    data['atom_style_info'] = None; data['atoms'] = []
    if 'Atoms' in data['section_headers'] and 'Atoms' in data['sections_data_lines']:
        data['atom_style_info'] = _determine_atom_style_info(data['section_headers']['Atoms'])
        for atom_line_str in data['sections_data_lines']['Atoms']:
            atom_obj = _parse_atom_line(atom_line_str, data['atom_style_info'])
            if atom_obj: data['atoms'].append(atom_obj)
        data['atoms'].sort(key=lambda x: x['id']) 

    for section_key, num_int_fields in [('Velocities', 1), ('Bonds', 4), ('Angles', 5), ('Dihedrals', 6), ('Impropers', 6)]:
        data[section_key.lower()] = [] 
        if section_key in data['section_headers'] and section_key in data['sections_data_lines']:
            for line_str in data['sections_data_lines'][section_key]:
                parts = line_str.split()
                try:
                    if section_key == 'Velocities': 
                         data[section_key.lower()].append([int(parts[0])] + [float(p) for p in parts[1:4]])
                    else: 
                         data[section_key.lower()].append([int(p) for p in parts[:num_int_fields]])
                except (IndexError, ValueError):
                    print("WARNING: Could not parse line in {}: {}".format(section_key, line_str))
    return data


# ==============================================================================
# MD System Positioning (Centering / Shifting)
# ==============================================================================
def _apply_md_system_positioning(parsed_data, md_center_coords, fe_min_coords, fe_max_coords, circular_burrito_radius):
    """
    Shifts MD system atom coordinates and simulation box bounds according to md_center_coords:
      - None (or missing): no shift in that direction.
      - "fe_center" (or "fe", "center"): centers according to FE boundaries (average of fe_min & fe_max),
        or 0.0 if FE has no boundary (is None/False/burrito) in that direction.
      - number: shifts center of MD box to this exact coordinate.
    Strictly preserves box size and relative atom positions.
    """
    if md_center_coords is not None and not isinstance(md_center_coords, (list, tuple, bool)):
        md_center_coords = [md_center_coords] * 3
    if not md_center_coords or not any(v is not None and str(v).lower() != 'none' for v in md_center_coords):
        return [0.0, 0.0, 0.0]

    axes = ['x', 'y', 'z']
    deltas = [0.0, 0.0, 0.0]

    for i, axis in enumerate(axes):
        val = md_center_coords[i] if i < len(md_center_coords) else None
        if val is None or (isinstance(val, str) and val.lower() == 'none'):
            continue

        b_lo, b_hi = parsed_data['box_dims'][axis]
        curr_center = (b_lo + b_hi) / 2.0

        target_center = None
        if isinstance(val, (int, float)):
            target_center = float(val)
        elif isinstance(val, str) and val.lower() in ('fe_center', 'fe', 'center'):
            is_burrito = circular_burrito_radius is not None
            has_fe_min = fe_min_coords and fe_min_coords[i] is not None and fe_min_coords[i] is not False
            has_fe_max = fe_max_coords and fe_max_coords[i] is not None and fe_max_coords[i] is not False

            if not is_burrito and has_fe_min and has_fe_max:
                target_center = (float(fe_min_coords[i]) + float(fe_max_coords[i])) / 2.0
            else:
                target_center = 0.0
        else:
            try:
                target_center = float(val)
            except ValueError:
                target_center = None

        if target_center is not None:
            deltas[i] = target_center - curr_center

    dx, dy, dz = deltas
    if dx == 0.0 and dy == 0.0 and dz == 0.0:
        return deltas

    # 1. Shift box dimensions
    parsed_data['box_dims']['x'][0] += dx
    parsed_data['box_dims']['x'][1] += dx
    parsed_data['box_dims']['y'][0] += dy
    parsed_data['box_dims']['y'][1] += dy
    parsed_data['box_dims']['z'][0] += dz
    parsed_data['box_dims']['z'][1] += dz

    # 2. Update box_bounds_lines
    new_box_lines = []
    for line in parsed_data.get('box_bounds_lines', []):
        if "xlo xhi" in line:
            new_box_lines.append("{:.15g} {:.15g} xlo xhi".format(parsed_data['box_dims']['x'][0], parsed_data['box_dims']['x'][1]))
        elif "ylo yhi" in line:
            new_box_lines.append("{:.15g} {:.15g} ylo yhi".format(parsed_data['box_dims']['y'][0], parsed_data['box_dims']['y'][1]))
        elif "zlo zhi" in line:
            new_box_lines.append("{:.15g} {:.15g} zlo zhi".format(parsed_data['box_dims']['z'][0], parsed_data['box_dims']['z'][1]))
        else:
            new_box_lines.append(line)
    parsed_data['box_bounds_lines'] = new_box_lines

    # 3. Shift atom coordinates
    atom_style_info = parsed_data.get('atom_style_info')
    x_idx = atom_style_info['x_idx'] if atom_style_info else 3
    y_idx = atom_style_info['y_idx'] if atom_style_info else 4
    z_idx = atom_style_info['z_idx'] if atom_style_info else 5

    for atom in parsed_data['atoms']:
        atom['x'] += dx
        atom['y'] += dy
        atom['z'] += dz
        if 'original_parts' in atom and len(atom['original_parts']) > z_idx:
            atom['original_parts'][x_idx] = "{:.15g}".format(atom['x'])
            atom['original_parts'][y_idx] = "{:.15g}".format(atom['y'])
            atom['original_parts'][z_idx] = "{:.15g}".format(atom['z'])

    print("\nMD System Positioning: applied translation dx={:.4f}, dy={:.4f}, dz={:.4f}".format(dx, dy, dz))
    print("  Shifted box bounds: x=[{:.4f}, {:.4f}], y=[{:.4f}, {:.4f}], z=[{:.4f}, {:.4f}]".format(
        parsed_data['box_dims']['x'][0], parsed_data['box_dims']['x'][1],
        parsed_data['box_dims']['y'][0], parsed_data['box_dims']['y'][1],
        parsed_data['box_dims']['z'][0], parsed_data['box_dims']['z'][1]))

    return deltas

# ==============================================================================
# Overall MD Bounds Calculation
# ==============================================================================
def _calculate_overall_md_bounds(lammps_box_dims, user_domain_min, user_domain_max, tol_val):
    overall_bounds = {}
    axes = ['x', 'y', 'z']
    for i, axis in enumerate(axes):
        l_min, l_max = lammps_box_dims[axis][0], lammps_box_dims[axis][1]
        overall_bounds[axis + '_min'] = user_domain_min[i] if user_domain_min[i] is not None else l_min
        overall_bounds[axis + '_max'] = user_domain_max[i] if user_domain_max[i] is not None else l_max
        if overall_bounds[axis + '_min'] > overall_bounds[axis + '_max'] - tol_val:
            raise ValueError("Overall MD bound {}_min ({}) >= {}_max ({}). Check domain_min/max_coords.".format(
                axis, overall_bounds[axis + '_min'], axis, overall_bounds[axis + '_max']))
    return overall_bounds

# ==============================================================================
# Atom Deletion Logic for Cut/Notch
# ==============================================================================
def _is_close_custom(a, b, rel_tol=1e-9, abs_tol=0.0): # Custom isclose for Python 2.7
    return abs(a-b) <= max(rel_tol * max(abs(a), abs(b)), abs_tol)

def _identify_atoms_for_removal(atoms_list, overall_md_bounds, lammps_data_box_dims,
                                in_cut_width, in_cut_shift,
                                in_notch_width, in_notch_normal, in_notch_plane,
                                in_notch_shift, in_notch_depth,
                                remove_shape, tol_val, notch_source_box=None, drop_axis=None):
    if remove_shape is None:
        remove_shape = 'ellipse'
    remove_shape = str(remove_shape).lower()
    if remove_shape not in ('cube', 'ellipse'):
        raise ValueError("Invalid md_remove_shape {!r}; use 'cube' or 'ellipse'.".format(remove_shape))
    atom_ids_to_delete = set()
    axes_map = {0: 'x', 1: 'y', 2: 'z'}
    npg = {} # notch_params_geom dictionary

    is_cut_active_for_md = False
    num_active_cut_dims = 0
    cut_params_by_dim = {}

    if any(ct is not None for ct in in_cut_width):
        for i_ax in range(3):
            if in_cut_width[i_ax] is not None:
                num_active_cut_dims += 1
                ct_val = abs(in_cut_width[i_ax])
                if ct_val < tol_val: ct_val = tol_val
                cs_val = in_cut_shift[i_ax] if in_cut_shift[i_ax] is not None else 0.0
                axis_char = axes_map[i_ax]
                center_overall_cut = (overall_md_bounds[axis_char + '_min'] + overall_md_bounds[axis_char + '_max']) / 2.0
                min_coord_cut = center_overall_cut + cs_val - ct_val / 2.0
                max_coord_cut = center_overall_cut + cs_val + ct_val / 2.0
                cut_params_by_dim[axis_char] = {'min': min_coord_cut, 'max': max_coord_cut, 'thick': ct_val, 'center': center_overall_cut + cs_val}
        cut_test_dims = [axes_map[i] for i in range(3) if axes_map[i] in cut_params_by_dim and i != drop_axis]
        if len(cut_test_dims) >= 1:
            is_cut_active_for_md = True
            # A cut with one modeled width is a through slab in MD too
            if num_active_cut_dims == 1:
                print("INFO: Cut has one modeled axis. MD removes the matching through slab.")
        elif num_active_cut_dims == 1:
            print("INFO: Cut is only on the dropped 2D axis. MD atoms will not be removed for this cut.")

    is_notch_active_for_md = False
    if in_notch_width is not None:
        nt_val = abs(in_notch_width)
        if nt_val < tol_val: nt_val = tol_val
        
        nn_idx = in_notch_normal - 1
        np_param = in_notch_plane
        ns_val = in_notch_shift if in_notch_shift is not None else 0.0
        nd_user = in_notch_depth

        normal_ax_char = axes_map[nn_idx]
        plane_param_ax_char = axes_map[abs(np_param) - 1]
        is_plane_pos_side = np_param > 0
        
        if normal_ax_char == plane_param_ax_char:
            raise ValueError("Notch normal and plane axes cannot be the same for MD removal.")

        all_axes_chars = ['x', 'y', 'z']
        third_axis_char = [ax for ax in all_axes_chars if ax not in [normal_ax_char, plane_param_ax_char]][0]

        npg['normal_axis'] = normal_ax_char
        npg['plane_axis'] = plane_param_ax_char
        npg['third_axis'] = third_axis_char
        npg['is_plane_pos_side'] = is_plane_pos_side
        
        center_N_overall_box = (overall_md_bounds[normal_ax_char + '_min'] + overall_md_bounds[normal_ax_char + '_max']) / 2.0
        npg['shifted_center_N'] = center_N_overall_box + ns_val
        npg['half_thick_N'] = nt_val / 2.0

        d_lo, d_hi = lammps_data_box_dims[plane_param_ax_char][0], lammps_data_box_dims[plane_param_ax_char][1]
        surface_P_overall = overall_md_bounds[plane_param_ax_char + ('_max' if is_plane_pos_side else '_min')]
        dim_P_overall = overall_md_bounds[plane_param_ax_char + '_max'] - overall_md_bounds[plane_param_ax_char + '_min']

        if nd_user is None:
            notch_box = notch_source_box or lammps_data_box_dims
            notch_tip = (notch_box[plane_param_ax_char][0] + notch_box[plane_param_ax_char][1]) / 2.0
        else:
            d_clamped = min(abs(nd_user), dim_P_overall)
            notch_tip = (surface_P_overall - d_clamped) if is_plane_pos_side else (surface_P_overall + d_clamped)

        d_entry = d_hi if is_plane_pos_side else d_lo
        penetration = (d_entry - notch_tip) if is_plane_pos_side else (notch_tip - d_entry)

        if penetration > 0.0:
            is_notch_active_for_md = True
            npg['use_rect_lead_in'] = False
            npg['use_ellipse_tip'] = False
            if remove_shape == 'ellipse':
                if penetration >= (d_hi - d_lo) - tol_val:
                    # Notch passes completely through this MD domain (e.g., spanning multiple domains)
                    npg['use_rect_lead_in'] = True
                    npg['rect_lead_in_min_P'] = d_lo if is_plane_pos_side else surface_P_overall
                    npg['rect_lead_in_max_P'] = surface_P_overall if is_plane_pos_side else d_hi
                else:
                    lead_in = min(bridge_thickness, penetration) if bridge_thickness > 0 else 0.0
                    if lead_in > 0.0:
                        npg['use_rect_lead_in'] = True
                        if is_plane_pos_side:
                            npg['rect_lead_in_min_P'] = d_entry - lead_in
                            npg['rect_lead_in_max_P'] = surface_P_overall
                        else:
                            npg['rect_lead_in_min_P'] = surface_P_overall
                            npg['rect_lead_in_max_P'] = d_entry + lead_in
                    ellipse_base = (d_entry - lead_in) if is_plane_pos_side else (d_entry + lead_in)
                    ellipse_depth = max(0.0, penetration - lead_in)
                    if ellipse_depth > tol_val:
                        npg['use_ellipse_tip'] = True
                        npg['ellipse_semi_axis_P'] = ellipse_depth
                        npg['ellipse_center_P_on_surface'] = ellipse_base
                    elif not npg['use_rect_lead_in']:
                        npg['use_ellipse_tip'] = True
                        npg['ellipse_semi_axis_P'] = max(penetration, tol_val * 1e-2)
                        npg['ellipse_center_P_on_surface'] = d_entry

            if is_plane_pos_side:
                npg['cube_plane_min'] = max(notch_tip, d_lo)
                npg['cube_plane_max'] = surface_P_overall
            else:
                npg['cube_plane_min'] = surface_P_overall
                npg['cube_plane_max'] = min(notch_tip, d_hi)

            npg['cube_normal_min'] = npg['shifted_center_N'] - npg['half_thick_N']
            npg['cube_normal_max'] = npg['shifted_center_N'] + npg['half_thick_N']
            npg['third_axis_min_extrude'] = lammps_data_box_dims[third_axis_char][0]
            npg['third_axis_max_extrude'] = lammps_data_box_dims[third_axis_char][1]


    for atom in atoms_list:
        ax, ay, az = atom['x'], atom['y'], atom['z']
        atom_coords_map = {'x': ax, 'y': ay, 'z': az}
        delete_this_atom = False

        if is_cut_active_for_md:
            in_cut_region_current_atom = True 
            if remove_shape == 'cube':
                for dim_char in cut_test_dims:
                    params = cut_params_by_dim[dim_char]
                    if not (params['min'] - tol_val <= atom_coords_map[dim_char] <= params['max'] + tol_val):
                        in_cut_region_current_atom = False; break
            elif remove_shape == 'ellipse':
                ellipse_sum = 0.0
                active_ellipse_dims = [d for d in cut_test_dims if d in cut_params_by_dim]
                valid_ellipse_cut = True
                for dim_char_check in active_ellipse_dims:
                    if cut_params_by_dim[dim_char_check]['thick'] / 2.0 < tol_val:
                        valid_ellipse_cut = False; break
                if not valid_ellipse_cut: 
                    in_cut_region_current_atom = False
                elif len(active_ellipse_dims) >= 1:
                    # An infinite-sided ellipse collapses to the modeled slab interval
                    for dim_char in active_ellipse_dims:
                        ellipse_sum += math.pow((atom_coords_map[dim_char] - cut_params_by_dim[dim_char]['center']) / (cut_params_by_dim[dim_char]['thick'] / 2.0), 2)
                    if ellipse_sum > 1.0 + tol_val: in_cut_region_current_atom = False
                else: 
                    in_cut_region_current_atom = False
            if in_cut_region_current_atom: delete_this_atom = True

        if not delete_this_atom and is_notch_active_for_md:
            in_notch_region_current_atom = False
            coord_N = atom_coords_map[npg['normal_axis']]
            coord_P = atom_coords_map[npg['plane_axis']]
            coord_T = atom_coords_map[npg['third_axis']]

            in_third_axis_bounds = (npg['third_axis_min_extrude'] - tol_val <= coord_T <= npg['third_axis_max_extrude'] + tol_val)

            if in_third_axis_bounds:
                if remove_shape == 'cube':
                    in_N_bounds_cube = (npg['cube_normal_min'] - tol_val <= coord_N <= npg['cube_normal_max'] + tol_val)
                    in_P_bounds_cube = (npg['cube_plane_min'] - tol_val <= coord_P <= npg['cube_plane_max'] + tol_val)
                    if in_N_bounds_cube and in_P_bounds_cube:
                        in_notch_region_current_atom = True

                elif remove_shape == 'ellipse':
                    if npg.get('use_rect_lead_in', False):
                        in_rect_N = (npg['cube_normal_min'] - tol_val <= coord_N <= npg['cube_normal_max'] + tol_val)
                        in_rect_P = (npg['rect_lead_in_min_P'] - tol_val <= coord_P <= npg['rect_lead_in_max_P'] + tol_val)
                        if in_rect_N and in_rect_P:
                            in_notch_region_current_atom = True
                    
                    if not in_notch_region_current_atom and npg.get('use_ellipse_tip', False):
                        surface_P_md_local = npg['ellipse_center_P_on_surface']
                        semi_axis_P_depth_local = npg['ellipse_semi_axis_P']
                        in_depth_region = False
                        if npg['is_plane_pos_side']:
                            if coord_P <= surface_P_md_local + tol_val: in_depth_region = True
                        else:
                            if coord_P >= surface_P_md_local - tol_val: in_depth_region = True
                        
                        if in_depth_region:
                            semi_N_val = npg['half_thick_N']
                            center_N_val = npg['shifted_center_N']
                            
                            is_degenerate_N = semi_N_val < tol_val
                            is_degenerate_P = semi_axis_P_depth_local < tol_val

                            if is_degenerate_N and is_degenerate_P: 
                                if _is_close_custom(coord_N, center_N_val, abs_tol=tol_val) and \
                                   _is_close_custom(coord_P, surface_P_md_local, abs_tol=tol_val):
                                    in_notch_region_current_atom = True
                            elif is_degenerate_N: 
                                if _is_close_custom(coord_N, center_N_val, abs_tol=tol_val) and \
                                   (math.pow((coord_P - surface_P_md_local) / semi_axis_P_depth_local, 2) <= 1.0 + tol_val):
                                    in_notch_region_current_atom = True
                            elif is_degenerate_P: 
                                if _is_close_custom(coord_P, surface_P_md_local, abs_tol=tol_val) and \
                                   (math.pow((coord_N - center_N_val) / semi_N_val, 2) <= 1.0 + tol_val):
                                    in_notch_region_current_atom = True
                            else: 
                                term_N_sq = math.pow((coord_N - center_N_val) / semi_N_val, 2)
                                term_P_sq = math.pow((coord_P - surface_P_md_local) / semi_axis_P_depth_local, 2)
                                if (term_N_sq + term_P_sq) <= 1.0 + tol_val:
                                    in_notch_region_current_atom = True

            if in_notch_region_current_atom: delete_this_atom = True
            
        if delete_this_atom:
            atom_ids_to_delete.add(atom['id'])
            
    return atom_ids_to_delete

# ==============================================================================
# Interaction Filtering and Re-sequencing
# ==============================================================================
def _filter_interactions(interaction_data_list, atom_ids_to_delete_set, atom_id_indices_in_entry):
    kept_interactions = []
    if not interaction_data_list: return kept_interactions
    for entry in interaction_data_list:
        delete_interaction = False
        for atom_idx_pos in atom_id_indices_in_entry:
            if entry[atom_idx_pos] in atom_ids_to_delete_set:
                delete_interaction = True; break
        if not delete_interaction:
            kept_interactions.append(list(entry)) 
    return kept_interactions

def _resequence_atom_ids_and_update_parts(kept_atoms_list, atom_style_info):
    old_to_new_id_map = {}
    for new_id_minus_1, atom_obj in enumerate(kept_atoms_list):
        new_id = new_id_minus_1 + 1
        old_to_new_id_map[atom_obj['id']] = new_id
        atom_obj['id'] = new_id
        atom_obj['original_parts'][atom_style_info['id_idx']] = str(new_id) 
    return old_to_new_id_map

def _update_interaction_atom_ids(interaction_list, old_to_new_atom_id_map, atom_id_indices_in_entry):
    if not interaction_list: return
    for entry in interaction_list:
        for atom_idx_pos in atom_id_indices_in_entry:
            if entry[atom_idx_pos] in old_to_new_atom_id_map:
                 entry[atom_idx_pos] = old_to_new_atom_id_map[entry[atom_idx_pos]]

def _resequence_interaction_ids(interaction_list):
    if not interaction_list: return
    for new_id_minus_1, entry in enumerate(interaction_list):
        entry[0] = new_id_minus_1 + 1 

def _filter_and_resequence_velocities(velocities_list, atom_ids_to_delete_set, old_to_new_atom_id_map):
    kept_velocities = []
    if not velocities_list: return kept_velocities
    for vel_entry in velocities_list:
        atom_id = vel_entry[0]
        if atom_id not in atom_ids_to_delete_set:
            if atom_id in old_to_new_atom_id_map:
                new_vel_entry = [old_to_new_atom_id_map[atom_id]] + vel_entry[1:]
                kept_velocities.append(new_vel_entry)
    kept_velocities.sort(key=lambda x: x[0]) 
    return kept_velocities


# ==============================================================================
# Bond Cutting Logic
# ==============================================================================
def _cut_long_bonds_in_non_periodic_dims(parsed_data, fe_min_coords_in, fe_max_coords_in):
    atom_id_to_obj_map = {atom['id']: atom for atom in parsed_data['atoms']}
    
    non_periodic_dims_for_cutting = []
    if fe_min_coords_in[0] is not None or fe_max_coords_in[0] is not None: non_periodic_dims_for_cutting.append(0)
    if fe_min_coords_in[1] is not None or fe_max_coords_in[1] is not None: non_periodic_dims_for_cutting.append(1)
    if fe_min_coords_in[2] is not None or fe_max_coords_in[2] is not None: non_periodic_dims_for_cutting.append(2)

    if not non_periodic_dims_for_cutting: return

    box_dims = parsed_data['box_dims']
    if not all(k in box_dims for k in ['x', 'y', 'z']): return

    box_lengths = [
        box_dims['x'][1] - box_dims['x'][0],
        box_dims['y'][1] - box_dims['y'][0],
        box_dims['z'][1] - box_dims['z'][0]
    ]

    def is_pair_long(atom1, atom2):
        if not atom1 or not atom2: return False
        coords1, coords2 = [atom1['x'], atom1['y'], atom1['z']], [atom2['x'], atom2['y'], atom2['z']]
        for dim_idx in non_periodic_dims_for_cutting:
            if abs(coords1[dim_idx] - coords2[dim_idx]) > (box_lengths[dim_idx] / 2.0): return True
        return False

    interaction_specs_for_cutting = [
        {'key': 'bonds', 'indices': [2, 3]},
        {'key': 'angles', 'indices': [2, 3, 4]},
        {'key': 'dihedrals', 'indices': [2, 3, 4, 5]},
        {'key': 'impropers', 'indices': [2, 3, 4, 5]}
    ]

    for spec in interaction_specs_for_cutting:
        key, indices = spec['key'], spec['indices']
        if not parsed_data.get(key): continue

        original_count = len(parsed_data[key])
        kept_interactions = []
        for interaction in parsed_data[key]:
            atom_ids = [interaction[i] for i in indices]
            cut_this = False
            for i in range(len(atom_ids) - 1):
                atom1 = atom_id_to_obj_map.get(atom_ids[i])
                atom2 = atom_id_to_obj_map.get(atom_ids[i+1])
                if is_pair_long(atom1, atom2):
                    cut_this = True
                    break
            if not cut_this:
                kept_interactions.append(interaction)
        
        num_cut = original_count - len(kept_interactions)
        if num_cut > 0:
            print("Interaction cutting ({}): {} entries cut.".format(key.capitalize(), num_cut))
            parsed_data[key] = kept_interactions


# ==============================================================================
# Anchor region logic
# ==============================================================================
def _anchor_inner_margin(buff_thick, tol_val):
    return max(tol_val, min(1e-3, 1e-3 * buff_thick))


def _determine_anchor_regions(box_dims, d_min_coords, d_max_coords, buff_thick, tol_val, round_spec=None):
    margin = _anchor_inner_margin(buff_thick, tol_val)
    if round_spec is not None:
        return [{'round': True, 'spec': round_spec, 'thickness': buff_thick, 'margin': margin}]
    regions = []
    if not box_dims or not all(k in box_dims for k in ['x', 'y', 'z']): return regions
    if d_min_coords[0] is not None: regions.append({'dim': 0, 'type': 'min', 'range': [box_dims['x'][0] - tol_val, box_dims['x'][0] + buff_thick - margin]})
    if d_max_coords[0] is not None: regions.append({'dim': 0, 'type': 'max', 'range': [box_dims['x'][1] - buff_thick + margin, box_dims['x'][1] + tol_val]})
    if d_min_coords[1] is not None: regions.append({'dim': 1, 'type': 'min', 'range': [box_dims['y'][0] - tol_val, box_dims['y'][0] + buff_thick - margin]})
    if d_max_coords[1] is not None: regions.append({'dim': 1, 'type': 'max', 'range': [box_dims['y'][1] - buff_thick + margin, box_dims['y'][1] + tol_val]})
    if d_min_coords[2] is not None: regions.append({'dim': 2, 'type': 'min', 'range': [box_dims['z'][0] - tol_val, box_dims['z'][0] + buff_thick - margin]})
    if d_max_coords[2] is not None: regions.append({'dim': 2, 'type': 'max', 'range': [box_dims['z'][1] - buff_thick + margin, box_dims['z'][1] + tol_val]})
    return regions

def _is_atom_in_anchor_regions(atom_data, anchor_regions, tol_val):
    coords = [atom_data['x'], atom_data['y'], atom_data['z']]
    for region in anchor_regions:
        if region.get('round'):
            margin = region.get('margin', _anchor_inner_margin(region['thickness'], tol_val))
            if _round_radius_of(coords, region['spec']) >= region['spec']['radius'] - region['thickness'] + margin:
                return True
            continue
        dim_coord = coords[region['dim']]
        if dim_coord >= region['range'][0] and dim_coord <= region['range'][1]: 
            return True
    return False

# ==============================================================================
# Round MD region helpers (md_region_shape = "round")
# ==============================================================================
def _round_radius_of(coords, spec):
    c = spec['center']
    if spec['kind'] == 'cylinder':
        return math.sqrt(sum((coords[i] - c[i]) ** 2 for i in spec['cross']))
    return math.sqrt(sum((coords[i] - c[i]) ** 2 for i in range(3)))

def _round_region_spec(params, box_dims, bridge_thick, tol_val):
    """Inscribed circle/sphere from the MD box dimensions; None for box regions."""
    if str(params.get('md_region_shape', 'box')).lower() != 'round':
        return None
    axes = ['x', 'y', 'z']
    is_2d = str(params.get('fe_dimensionality', '3d')).lower() == '2d'
    fe_min = [None if v is False else v for v in params.get('fe_min_coords', [None, None, None])]
    fe_max = [None if v is False else v for v in params.get('fe_max_coords', [None, None, None])]
    if params.get('circular_burrito_radius') is not None:
        open_axes = [int(params.get('pbc_direction', 3)) - 1]
    else:
        open_axes = [i for i in range(3) if fe_min[i] is None or fe_max[i] is None]
    if is_2d:
        if params.get('circular_burrito_radius') is not None:
            axis = int(params.get('pbc_direction', 3)) - 1
        elif len(open_axes) > 1:
            raise ValueError("md_region_shape = 'round' does not support sandwich setups (open directions {}); bound all but at most one direction or use 'box'.".format(['xyz'[i] for i in open_axes]))
        else:
            falses = [i for i, v in enumerate(fe_min_raw) if v is False] + [i for i, v in enumerate(fe_max_raw) if v is False]
            falses = sorted(set(falses))
            if len(falses) == 1:
                axis = falses[0]
            elif len(open_axes) == 1:
                axis = open_axes[0]
            else:
                raise ValueError("2D FE with md_region_shape = 'round' needs one dropped axis (False or None bounds).")
        kind, cross = 'cylinder', [i for i in range(3) if i != axis]
    elif not open_axes:
        axis, kind, cross = None, 'sphere', [0, 1, 2]
    elif len(open_axes) == 1:
        axis, kind, cross = open_axes[0], 'cylinder', [i for i in range(3) if i != open_axes[0]]
    else:
        raise ValueError("md_region_shape = 'round' does not support sandwich setups (open directions {}); bound all but at most one direction or use 'box'.".format(['xyz'[i] for i in open_axes]))
    center = [(box_dims[axes[i]][0] + box_dims[axes[i]][1]) / 2.0 for i in range(3)]
    radius = min((box_dims[axes[i]][1] - box_dims[axes[i]][0]) / 2.0 for i in cross)
    if radius <= bridge_thick + float(tol_val):
        raise ValueError('Round MD region radius ({:.4f}) must exceed bridge_thickness ({}).'.format(radius, bridge_thick))
    spec = {'kind': kind, 'center': center, 'radius': radius, 'axis': axis, 'cross': cross, 'is_2d': is_2d}
    for i in cross:
        box_dims[axes[i]] = [center[i] - radius, center[i] + radius]
    print("Round MD region: {} centered at ({:.4f}, {:.4f}, {:.4f}) with radius {:.4f}".format(kind, center[0], center[1], center[2], radius))
    if axis is not None:
        print("  cylinder axis: {} (box extent kept at [{:.4f}, {:.4f}])".format(axes[axis].upper(), box_dims[axes[axis]][0], box_dims[axes[axis]][1]))
    return spec

def _refresh_box_bounds_lines(parsed_data):
    new_lines = []
    for line in parsed_data.get('box_bounds_lines', []):
        if 'xlo xhi' in line:
            new_lines.append('{:.15g} {:.15g} xlo xhi'.format(parsed_data['box_dims']['x'][0], parsed_data['box_dims']['x'][1]))
        elif 'ylo yhi' in line:
            new_lines.append('{:.15g} {:.15g} ylo yhi'.format(parsed_data['box_dims']['y'][0], parsed_data['box_dims']['y'][1]))
        elif 'zlo zhi' in line:
            new_lines.append('{:.15g} {:.15g} zlo zhi'.format(parsed_data['box_dims']['z'][0], parsed_data['box_dims']['z'][1]))
        else:
            new_lines.append(line)
    parsed_data['box_bounds_lines'] = new_lines

def _round_divisor_pair(n):
    best = (n, 1)
    for n1 in range(1, n + 1):
        if n % n1 or n1 < n // n1:
            continue
        n2 = n // n1
        if (n1 - n2) < (best[0] - best[1]):
            best = (n1, n2)
    return best

def _round_patch_grid(spec, count, thickness, box_dims):
    count = int(count)
    if spec['kind'] == 'cylinder':
        if spec.get('is_2d'):
            n_sec, n_ax = count, 1
        else:
            n_sec, n_ax = _round_divisor_pair(count)
        axis = spec['axis']
        z0, z1 = box_dims['xyz'[axis]]
        z_edges = [z0 + (z1 - z0) * k / float(n_ax) for k in range(n_ax)] + [z1]
        return {'kind': 'cylinder', 'n_sec': n_sec, 'n_ax': n_ax, 'z_edges': z_edges, 'axis': axis, 'count': n_sec * n_ax}
    n1, n2 = _round_divisor_pair(count)
    cos_edges = [-1.0 + 2.0 * k / float(n2) for k in range(n2)] + [1.0]
    return {'kind': 'sphere', 'n_sec': n1, 'n_ring': n2, 'cos_edges': cos_edges, 'count': n1 * n2}

def _round_patch_keys(grid):
    keys = []
    if grid['kind'] == 'cylinder':
        for i_s in range(grid['n_sec']):
            a0 = 360.0 * i_s / float(grid['n_sec'])
            a1 = 360.0 * (i_s + 1) / float(grid['n_sec'])
            for i_z in range(grid['n_ax']):
                keys.append(('S{}Z{}'.format(i_s + 1, i_z + 1),
                             'ang {:.0f}..{:.0f}deg ax {:.3f}..{:.3f}'.format(a0, a1, grid['z_edges'][i_z], grid['z_edges'][i_z + 1])))
    else:
        for i_b in range(grid['n_ring']):
            for i_s in range(grid['n_sec']):
                keys.append(('B{}S{}'.format(i_b + 1, i_s + 1),
                             'cos {:.3f}..{:.3f} sector {}/{}'.format(grid['cos_edges'][i_b], grid['cos_edges'][i_b + 1], i_s + 1, grid['n_sec'])))
    return keys

def _round_patch_of(coords, spec, grid):
    c = spec['center']
    if grid['kind'] == 'cylinder':
        c0, c1 = spec['cross']
        ang = math.atan2(coords[c1] - c[c1], coords[c0] - c[c0])
        if ang < 0:
            ang += 2.0 * math.pi
        i_s = min(int(ang / (2.0 * math.pi) * grid['n_sec']), grid['n_sec'] - 1)
        if grid['n_ax'] == 1:
            return 'S{}Z1'.format(i_s + 1)
        i_z = min(max(bisect.bisect_right(grid['z_edges'], coords[grid['axis']]) - 1, 0), grid['n_ax'] - 1)
        return 'S{}Z{}'.format(i_s + 1, i_z + 1)
    dx, dy, dz = coords[0] - c[0], coords[1] - c[1], coords[2] - c[2]
    dist = math.sqrt(dx * dx + dy * dy + dz * dz)
    u = dz / dist if dist > 1e-30 else 1.0
    i_b = min(max(bisect.bisect_right(grid['cos_edges'], u) - 1, 0), grid['n_ring'] - 1)
    ang = math.atan2(dy, dx)
    if ang < 0:
        ang += 2.0 * math.pi
    i_s = min(int(ang / (2.0 * math.pi) * grid['n_sec']), grid['n_sec'] - 1)
    return 'B{}S{}'.format(i_b + 1, i_s + 1)

def _perform_round_anchor_correction(new_anchors_list, spec, grid):
    buckets = {}
    for idx, anchor in enumerate(new_anchors_list):
        key = _round_patch_of([anchor['x'], anchor['y'], anchor['z']], spec, grid)
        buckets.setdefault(key, []).append(idx)
    entries = _round_patch_keys(grid)
    target = min([len(buckets.get(_k, [])) for _k, _ in entries] or [0])
    indices_to_remove = set()
    if grid['kind'] == 'cylinder':
        lines = ['  Cylinder bridge ring split into {} angular x {} axial = {} equal-volume patches:'.format(grid['n_sec'], grid['n_ax'], grid['count'])]
    else:
        lines = ['  Sphere bridge shell split into {} equal-solid-angle rings x {} sectors = {} equal-volume patches:'.format(grid['n_ring'], grid['n_sec'], grid['count'])]
    for key, desc in entries:
        holders = buckets.get(key, [])
        victims = random.sample(holders, len(holders) - target) if len(holders) > target else []
        indices_to_remove.update(victims)
        lines.append('    Patch {:>6} ({}): {} anchors{}'.format(key, desc, len(holders) - len(victims),
                                                               ' [-{} pruned]'.format(len(victims)) if victims else ''))
    lines.append('  Summary: {} anchors in {} patches, target {}, {} pruned to restore symmetry.'.format(len(new_anchors_list), len(entries), target, len(indices_to_remove)))
    return indices_to_remove, '\n'.join(lines)

# ==============================================================================
# File writer
# ==============================================================================
def _write_section_if_present(f, section_name_key, parsed_data_view, data_lines_override=None):
    header = parsed_data_view['section_headers'].get(section_name_key)
    data_to_write = []
    if data_lines_override is not None:
        data_to_write = data_lines_override
    elif section_name_key.lower() in parsed_data_view: 
        for entry in parsed_data_view[section_name_key.lower()]:
            data_to_write.append(" ".join(map(str, entry)))
            
    if not header and not data_to_write: return 

    f.write((header if header else section_name_key) + "\n\n") 
    if data_to_write:
        for line in data_to_write: f.write(line + "\n")
    f.write("\n")


def _write_modified_lammps_file(output_filepath, parsed_data,
                                final_atom_lines, final_bond_lines,
                                final_velocity_lines, 
                                final_header_counts, anchor_atom_type_id_for_mass_sec):
    with open(output_filepath, 'w') as f:
        f.write(parsed_data['initial_comment'] + "\n\n")

        for kw in parsed_data['ordered_header_count_keys']: 
            count_val = final_header_counts.get(kw)
            if count_val is not None: f.write("{} {}\n".format(count_val, kw))
        
        original_header_keys_set = set(parsed_data['ordered_header_count_keys'])
        for kw, count_val in final_header_counts.items():
            if kw not in original_header_keys_set and count_val is not None:
                 f.write("{} {}\n".format(count_val, kw))
        f.write("\n")

        for line in parsed_data['box_bounds_lines']: f.write(line + "\n")
        f.write("\n")

        masses_header = parsed_data['section_headers'].get('Masses')
        original_mass_data_lines = parsed_data['sections_data_lines'].get('Masses', [])
        if masses_header or anchor_atom_type_id_for_mass_sec is not None:
            f.write((masses_header if masses_header else "Masses") + "\n\n")
            for mass_line in original_mass_data_lines: f.write(mass_line + "\n")
            if anchor_atom_type_id_for_mass_sec is not None:
                f.write("{} {}\n".format(anchor_atom_type_id_for_mass_sec, str(ANCHOR_ATOM_MASS_VAL)))
            f.write("\n")

        _write_section_if_present(f, "Atoms", parsed_data, data_lines_override=final_atom_lines)
        _write_section_if_present(f, "Velocities", parsed_data, data_lines_override=final_velocity_lines)
        _write_section_if_present(f, "Bonds", parsed_data, data_lines_override=final_bond_lines)

        topology_section_names = ["Angles", "Dihedrals", "Impropers"]
        for sec_name in topology_section_names:
            _write_section_if_present(f, sec_name, parsed_data)

# ==============================================================================
# Anchor Symmetry Balancing Logic
# ==============================================================================
def _get_atom_region_signature(atom_coords, box_dims, bridge_thick, tol_val, active_sides_map):
    """
    Returns a tuple (sig_x, sig_y, sig_z) representing the region.
    -1: Lower Bridge, 0: Bulk/Middle, 1: Upper Bridge.
    
    Evaluates each axis INDEPENDENTLY. 
    - If a side is active (FE boundary) and atom is in range, sig is +/-1.
    - If a side is inactive (PBC), sig is forced to 0.
    
    Result:
    - 1 non-zero: Face (e.g. (-1, 0, 0))
    - 2 non-zeros: Edge (e.g. (-1, 0, -1))
    - 3 non-zeros: Corner (e.g. (-1, -1, -1))
    """
    sig = [0, 0, 0]
    axes_keys = ['x', 'y', 'z']
    margin = _anchor_inner_margin(bridge_thick, tol_val)
    
    for i, axis in enumerate(axes_keys):
        lo, hi = box_dims[axis][0], box_dims[axis][1]
        val = atom_coords[i]
        
        # Check Lower Bridge (only if this specific side has a bridge)
        if active_sides_map[i]['min'] and val <= lo + bridge_thick - margin:
            sig[i] = -1
        # Check Upper Bridge (only if this specific side has a bridge)
        elif active_sides_map[i]['max'] and val >= hi - bridge_thick + margin:
            sig[i] = 1
        # Else remains 0 (Middle or Inactive/PBC boundary)
        
    return tuple(sig)

def _perform_symmetric_anchor_correction(new_anchors_list, box_dims, bridge_thick, 
                                         d_min_coords, d_max_coords, tol_val):
    """
    Balances anchors across symmetric regions (Corners, Edges, Faces).
    Returns: (set_of_indices_to_remove, report_string)
    """
    import collections
    
    # 1. Determine Active Sides based on user domain config
    active_sides_map = {}
    for i in range(3):
        active_sides_map[i] = {
            'min': d_min_coords[i] is not None,
            'max': d_max_coords[i] is not None
        }

    # 2. Bin Anchors
    anchors_by_sig = collections.defaultdict(list)
    total_anchors_classified = 0
    
    for idx, anchor in enumerate(new_anchors_list):
        coords = [anchor['x'], anchor['y'], anchor['z']]
        # Pass active_sides_map to ensure signatures reflect configuration (PBC vs Bridge)
        sig = _get_atom_region_signature(coords, box_dims, bridge_thick, tol_val, active_sides_map)
        anchors_by_sig[sig].append(idx)
        total_anchors_classified += 1
        
    # 3. Calculate Volumes (theoretical volumes for reporting)
    vol_map = _calculate_region_volumes(box_dims, bridge_thick, active_sides_map)
    
    # 4. Group by Symmetry
    indices_to_remove = set()
    symmetry_groups = collections.defaultdict(set)
    
    # Generate all theoretical signatures (-1, 0, 1) and group them
    for sx in [-1, 0, 1]:
        for sy in [-1, 0, 1]:
            for sz in [-1, 0, 1]:
                # Validate if this signature is possible given the active bridges
                is_active = True
                if sx == -1 and not active_sides_map[0]['min']: is_active = False
                if sx == 1 and not active_sides_map[0]['max']: is_active = False
                if sy == -1 and not active_sides_map[1]['min']: is_active = False
                if sy == 1 and not active_sides_map[1]['max']: is_active = False
                if sz == -1 and not active_sides_map[2]['min']: is_active = False
                if sz == 1 and not active_sides_map[2]['max']: is_active = False
                
                # Exclude pure bulk (0,0,0) from symmetry balancing
                if is_active and (sx != 0 or sy != 0 or sz != 0):
                    abs_key = (abs(sx), abs(sy), abs(sz))
                    symmetry_groups[abs_key].add((sx, sy, sz))

    # 5. Prune and Report
    report_lines = [] # Header handled by calling function
    anchors_in_groups = 0
    
    for abs_key, sigs_in_group in symmetry_groups.items():
        if not sigs_in_group: continue
        
        # Collect counts
        counts = {}
        for sig in sigs_in_group:
            counts[sig] = len(anchors_by_sig[sig])
            anchors_in_groups += counts[sig]
            
        # The target is the minimum count found in any of the symmetric regions
        target_count = min(counts.values())
        
        # Header for the group
        group_type = "Face"
        non_zeros = sum(1 for k in abs_key if k != 0)
        if non_zeros == 2: group_type = "Edge"
        if non_zeros == 3: group_type = "Corner"
        
        report_lines.append("  Group {} {}: Target Count = {}".format(group_type, abs_key, target_count))
        
        # Process each region in the group
        for sig in sorted(sigs_in_group):
            current_count = counts[sig]
            num_pruned = 0
            
            if current_count > target_count:
                num_pruned = current_count - target_count
                candidates = anchors_by_sig[sig]
                # Randomly select victims to prune
                selected_indices = random.sample(candidates, num_pruned)
                indices_to_remove.update(selected_indices)
            
            final_count = current_count - num_pruned
            vol_str = "{:.1f}".format(vol_map.get(sig, 0.0))
            
            if num_pruned > 0:
                report_lines.append("    Region {:12}: {} anchors [-{} pruned] (Vol: {})".format(
                    str(sig), final_count, num_pruned, vol_str))
            else:
                report_lines.append("    Region {:12}: {} anchors (Vol: {})".format(
                    str(sig), final_count, vol_str))

    unclassified = total_anchors_classified - anchors_in_groups
    total_pruned = len(indices_to_remove)
    report_lines.append("  Summary: {} total anchors processed. {} in symmetry groups. {} unclassified/bulk. {} pruned to restore symmetry.".format(
        total_anchors_classified, anchors_in_groups, unclassified, total_pruned))

    return indices_to_remove, "\n".join(report_lines)

def _calculate_region_volumes(box_dims, bridge_thick, active_sides_map):
    """
    Calculates theoretical volumes for region signatures based on active bridges.
    active_sides_map: {0: {'min': bool, 'max': bool}, 1: ..., 2: ...}
    Returns dict: { (sx, sy, sz): volume }
    """
    volumes = {}
    
    # Iterate all possible signatures (-1, 0, 1) for 3 dimensions
    for sx in [-1, 0, 1]:
        for sy in [-1, 0, 1]:
            for sz in [-1, 0, 1]:
                signature = (sx, sy, sz)
                vol = 1.0
                
                # Check if this signature is theoretically possible/active
                is_valid_sig = True
                dims_lengths = []
                
                for i, s_comp in enumerate([sx, sy, sz]):
                    axis_char = ['x', 'y', 'z'][i]
                    box_len = box_dims[axis_char][1] - box_dims[axis_char][0]
                    
                    if s_comp == -1:
                        if not active_sides_map[i]['min']: is_valid_sig = False
                        dims_lengths.append(bridge_thick)
                    elif s_comp == 1:
                        if not active_sides_map[i]['max']: is_valid_sig = False
                        dims_lengths.append(bridge_thick)
                    else: # s_comp == 0
                        # Middle length = Total - (Active Bridges)
                        mid_len = box_len
                        if active_sides_map[i]['min']: mid_len -= bridge_thick
                        if active_sides_map[i]['max']: mid_len -= bridge_thick
                        dims_lengths.append(max(0, mid_len))
                
                if is_valid_sig:
                    vol = dims_lengths[0] * dims_lengths[1] * dims_lengths[2]
                    volumes[signature] = vol
                    
    return volumes

# ==============================================================================
# Main data modification logic
# ==============================================================================
def _read_lammps_box_dims_only(filepath):
    """Read only box bounds from a LAMMPS data header without parsing atom lines."""
    box_dims = {}
    with open(filepath, 'r') as f:
        next(f, None)
        for line in f:
            ln = line.strip()
            if not ln:
                continue
            words = ln.split()
            if len(words) >= 4:
                if "xlo xhi" in ln:
                    box_dims['x'] = [float(words[0]), float(words[1])]
                elif "ylo yhi" in ln:
                    box_dims['y'] = [float(words[0]), float(words[1])]
                elif "zlo zhi" in ln:
                    box_dims['z'] = [float(words[0]), float(words[1])]
            if _lammps_section_name(ln):
                break
    return box_dims


def run_anchor_cut_process():
    global fe_min_coords, fe_max_coords # Allow modification of globals
    script_dir = os.getcwd()
    
    # Early LAMMPS validation
    if not _skip_preprocess and (lammps_minimization or lammps_equilibration) and params.get('lammps_execution_mode', 'local').lower() != 'slurm':
        from create_lammps_preprocess import validate_lammps
        validate_lammps(lammps_local_command)
        sys.stdout.flush()
    try:
        _domain_log = " [domain {}]".format(domain_index) if domain_index is not None else ""
        input_file, _ = find_lammps_data_file(script_dir, lammps_file)
        _needs_preprocess = bool(lammps_minimization or lammps_equilibration)
        if _bounds_only and (_skip_preprocess or not _needs_preprocess):
            if _skip_preprocess and _needs_preprocess:
                from create_lammps_preprocess import _preprocess_result_path
                box_dims = _read_lammps_box_dims_only(_preprocess_result_path(params, os.path.join(script_dir, output_file)))
                if not all(k in box_dims for k in ('x', 'y', 'z')):
                    raise ValueError("Incomplete box dimensions in LAMMPS data.")
                _hdr_data = {'box_dims': box_dims}
            else:
                box_dims = _read_lammps_box_dims_only(input_file)
                if not all(k in box_dims for k in ('x', 'y', 'z')):
                    raise ValueError("Incomplete box dimensions in LAMMPS data.")
                _hdr_data = {'box_dims': box_dims, 'box_bounds_lines': [], 'atoms': []}
                _apply_md_system_positioning(_hdr_data, md_center_coords, fe_min_coords, fe_max_coords, circular_burrito_radius)
                if circular_burrito_radius is not None:
                    if pbc_direction not in [1, 2, 3]:
                        raise ValueError("pbc_direction must be 1 (x), 2 (y), or 3 (z).")
                    axes = ['x', 'y', 'z']
                    pbc_idx = pbc_direction - 1
                    fe_min_coords[pbc_idx] = None
                    fe_max_coords[pbc_idx] = None
                    for axis in [a for a in axes if a != axes[pbc_idx]]:
                        ax_idx = {'x': 0, 'y': 1, 'z': 2}[axis]
                        center = (_hdr_data['box_dims'][axis][0] + _hdr_data['box_dims'][axis][1]) / 2.0
                        fe_min_coords[ax_idx] = center - circular_burrito_radius
                        fe_max_coords[ax_idx] = center + circular_burrito_radius
                _round_region_spec(params, _hdr_data['box_dims'], bridge_thickness, tol)
            bounds_file = output_file + '_bounds.json'
            with open(bounds_file + '.tmp', 'w') as f:
                json.dump(_hdr_data['box_dims'], f)
            os.replace(bounds_file + '.tmp', bounds_file)
            return

        parsed_data = _parse_lammps_data_simplified(input_file)

        if not parsed_data['box_dims'] or not all(k in parsed_data['box_dims'] for k in ['x', 'y', 'z']):
            raise ValueError("Incomplete box dimensions in LAMMPS data.")
        if not parsed_data['atoms']:
            raise ValueError("No atom data parsed from LAMMPS file.")
        
        # Apply MD System Positioning (centering / shifting)
        _apply_md_system_positioning(parsed_data, md_center_coords, fe_min_coords, fe_max_coords, circular_burrito_radius)
        
        if circular_burrito_radius is not None:
            print("INFO: Cylindrical 'burrito' mode detected. Recalculating domain center based on LAMMPS box.")
            if pbc_direction not in [1, 2, 3]: 
                raise ValueError("pbc_direction must be 1 (x), 2 (y), or 3 (z).")
            axes = ['x', 'y', 'z']
            pbc_axis = axes[pbc_direction - 1]
            non_pbc_axes = [axis for axis in axes if axis != pbc_axis]

            # In burrito mode, PBC axis bounds are None (periodic)
            # Non-PBC axes are centered on the MD box
            
            # Update the global coordinate lists (mutable lists)
            # Index map: x=0, y=1, z=2
            pbc_idx = pbc_direction - 1
            fe_min_coords[pbc_idx] = None
            fe_max_coords[pbc_idx] = None
            
            for axis in non_pbc_axes:
                ax_idx = {'x':0, 'y':1, 'z':2}[axis]
                l_min = parsed_data['box_dims'][axis][0]
                l_max = parsed_data['box_dims'][axis][1]
                center = (l_min + l_max) / 2.0
                
                fe_min_coords[ax_idx] = center - circular_burrito_radius
                fe_max_coords[ax_idx] = center + circular_burrito_radius
                
            print("  Updated fe_min_coords: {}".format(fe_min_coords))
            print("  Updated fe_max_coords: {}".format(fe_max_coords))

        md_round_spec = _round_region_spec(params, parsed_data['box_dims'], bridge_thickness, tol)
        if md_round_spec is not None:
            _refresh_box_bounds_lines(parsed_data)

        print("Initial atoms: {}, bonds: {}, angles: {}, dihedrals: {}, impropers: {}".format(
            len(parsed_data['atoms']), len(parsed_data['bonds']), len(parsed_data.get('angles',[])),
            len(parsed_data.get('dihedrals',[])), len(parsed_data.get('impropers',[]))
        ))

        overall_md_bounds = _calculate_overall_md_bounds(parsed_data['box_dims'], fe_min_coords, fe_max_coords, tol)

        interaction_specs = [
            {'key': 'bonds', 'atom_indices': [2, 3]},
            {'key': 'angles', 'atom_indices': [2, 3, 4]},
            {'key': 'dihedrals', 'atom_indices': [2, 3, 4, 5]},
            {'key': 'impropers', 'atom_indices': [2, 3, 4, 5]} 
        ]

        # ==================================================================
        # PHASE 1: Boundary-only atom removal (no notch/cut yet)
        # ==================================================================
        atom_ids_to_delete = _identify_atoms_for_removal(
            parsed_data['atoms'], overall_md_bounds, parsed_data['box_dims'],
            [None, None, None], [None, None, None],  # no cut
            None, notch_normal, notch_plane, notch_shift, notch_depth,  # no notch (notch_width=None)
            md_remove_shape, tol
        )
        if md_round_spec is not None:
            _limit = md_round_spec['radius'] + max(tol, 1e-9)
            _outside = set(atom['id'] for atom in parsed_data['atoms'] if _round_radius_of([atom['x'], atom['y'], atom['z']], md_round_spec) > _limit)
            if _outside:
                print("Round MD region: {} atoms fall outside the inscribed {} (radius {:.4f}).".format(len(_outside), md_round_spec['kind'], md_round_spec['radius']))
            atom_ids_to_delete = set(atom_ids_to_delete) | _outside
        if atom_ids_to_delete:
            print("Marked {} atoms for deletion (boundary removal).{}".format(len(atom_ids_to_delete), _domain_log))

        current_atoms = [atom for atom in parsed_data['atoms'] if atom['id'] not in atom_ids_to_delete]
        parsed_data['atoms'] = current_atoms

        for spec in interaction_specs:
            if parsed_data.get(spec['key']):
                parsed_data[spec['key']] = _filter_interactions(
                    parsed_data[spec['key']], atom_ids_to_delete, spec['atom_indices']
                )

        if parsed_data.get('velocities'):
            parsed_data['velocities'] = [v for v in parsed_data['velocities'] if v[0] not in atom_ids_to_delete]

        print("After boundary removal: atoms: {}, bonds: {}, angles: {}, dihedrals: {}, impropers: {}{}".format(
            len(parsed_data['atoms']), len(parsed_data['bonds']), len(parsed_data.get('angles',[])),
            len(parsed_data.get('dihedrals',[])), len(parsed_data.get('impropers',[])), _domain_log
        ))

        if truncate_chains:
            print("truncate_chains is True. Proceeding with interaction cutting across non-periodic boundaries.")
            _cut_long_bonds_in_non_periodic_dims(parsed_data, fe_min_coords, fe_max_coords)
        else:
            print("truncate_chains is False. Skipping interaction cutting.")

        if remove_bridge_interactions:
            print("remove_bridge_interactions is True. Removing interactions within bridge region.")
            bridge_regions_def = _determine_anchor_regions(parsed_data['box_dims'], fe_min_coords, fe_max_coords, bridge_thickness, tol, md_round_spec)
            
            bridge_atom_ids = set()
            for atom in parsed_data['atoms']:
                if _is_atom_in_anchor_regions(atom, bridge_regions_def, tol):
                    bridge_atom_ids.add(atom['id'])
            
            if bridge_atom_ids:
                print("Identified {} atoms in bridge region. Checking interactions...".format(len(bridge_atom_ids)))
                for spec in interaction_specs:
                    key = spec['key']
                    if not parsed_data.get(key): continue
                    
                    original_count = len(parsed_data[key])
                    atom_id_indices = spec['atom_indices']
                    kept_interactions = [
                        interaction for interaction in parsed_data[key]
                        if not all(interaction[i] in bridge_atom_ids for i in atom_id_indices)
                    ]

                    if len(kept_interactions) < original_count:
                        print("  - {}: Removed {} of {} entries.".format(
                            key.capitalize(), original_count - len(kept_interactions), original_count))
                        parsed_data[key] = kept_interactions
            else:
                print("No atoms found in bridge region. No interactions removed.")
        else:
            print("remove_bridge_interactions is False. Skipping bridge interaction removal.")

        # Topology-based small molecule/fragment cleanup
        if remove_molecules_threshold is not None and remove_molecules_threshold > 0:
            print("Running topology-based small molecule cleanup (threshold: {} atoms)...".format(remove_molecules_threshold))
            
            # 0. Preparation for Bridge Protection: If bridge interactions were removed, atoms there are artificially isolated. We must NOT delete them.
            atom_id_map = {a['id']: a for a in parsed_data['atoms']}
            bridge_regions_cleanup = []
            if remove_bridge_interactions:
                bridge_regions_cleanup = _determine_anchor_regions(parsed_data['box_dims'], fe_min_coords, fe_max_coords, bridge_thickness, tol, md_round_spec)

            # 1. Build Adjacency Graph from currently surviving bonds
            adj = {atom['id']: set() for atom in parsed_data['atoms']}
            if 'bonds' in parsed_data:
                for b in parsed_data['bonds']:
                    a1, a2 = b[2], b[3]
                    if a1 in adj and a2 in adj:
                        adj[a1].add(a2); adj[a2].add(a1)
            
            # 2. Find Connected Components (Fragments) via BFS
            visited = set()
            atoms_to_delete_topo = set()
            stats_pruned_topo = {} 
            
            sorted_atom_ids = sorted(adj.keys())
            
            for aid in sorted_atom_ids:
                if aid not in visited:
                    component = []
                    q = [aid]; visited.add(aid)
                    # Breadth-First Search
                    idx = 0
                    while idx < len(q):
                        curr = q[idx]; idx += 1
                        component.append(curr)
                        for nbr in adj[curr]:
                            if nbr not in visited:
                                visited.add(nbr); q.append(nbr)
                    
                    # 3. Check Size and Determine Deletion
                    size = len(component)
                    if size <= remove_molecules_threshold:
                        delete_component = True
                        
                        # PROTECTION CHECK: If remove_bridge_interactions is ON, do not delete fragments located in the bridge.
                        if remove_bridge_interactions:
                            for comp_atom_id in component:
                                atom_obj = atom_id_map.get(comp_atom_id)
                                if atom_obj and _is_atom_in_anchor_regions(atom_obj, bridge_regions_cleanup, tol):
                                    delete_component = False
                                    break 
                        
                        if delete_component:
                            for comp_atom_id in component: atoms_to_delete_topo.add(comp_atom_id)
                            stats_pruned_topo[size] = stats_pruned_topo.get(size, 0) + 1

            # 4. Remove Atoms and Interactions if needed
            if atoms_to_delete_topo:
                # Update atoms list
                parsed_data['atoms'] = [atom for atom in parsed_data['atoms'] if atom['id'] not in atoms_to_delete_topo]
                
                # Update Velocities
                if parsed_data.get('velocities'):
                    parsed_data['velocities'] = [v for v in parsed_data['velocities'] if v[0] not in atoms_to_delete_topo]

                # Update Interactions
                for spec in interaction_specs:
                    key = spec['key']
                    if parsed_data.get(key):
                        parsed_data[key] = _filter_interactions(parsed_data[key], atoms_to_delete_topo, spec['atom_indices'])

                # Summary Output
                details_parts = ["{} molecules of size {}".format(count, size) for size, count in sorted(stats_pruned_topo.items())]
                print("  Deleted: {}. Total atoms removed: {}.".format(", ".join(details_parts), len(atoms_to_delete_topo)))
            else:
                print("  No molecules or fragments found below threshold.")

        # ==================================================================
        # LAMMPS PREPROCESSING (optional energy minimization and/or equilibration)
        # ==================================================================
        if lammps_minimization or lammps_equilibration:
            if _cluster_prepare_only and str(lammps_execution_mode).lower() not in ('slurm', 'cluster'):
                return
            from create_lammps_preprocess import run_lammps_preprocess

            print("\n" + "="*50)
            print("  LAMMPS PREPROCESSING")
            print("="*50)

            # Define the path for the _0bounTrunOnly file
            intermediate_path = os.path.join(script_dir, output_file + "_0bounTrunOnly.data")
            
            # Build params dict for the preprocessing module
            lammps_params = {
                'lammps_local_command': lammps_local_command,
                'lammps_execution_mode': lammps_execution_mode,
                'lammps_units': lammps_units,
                'lammps_minimization': lammps_minimization,
                'lammps_min_style': lammps_min_style,
                'lammps_min_criteria': lammps_min_criteria,
                'lammps_min_thickness': lammps_min_thickness,
                'lammps_equilibration': lammps_equilibration,
                'lammps_equil_steps': lammps_equil_steps,
                'lammps_equil_timestep': lammps_equil_timestep,
                'lammps_equil_temp': lammps_equil_temp,
                'lammps_equil_damp': lammps_equil_damp,
                'lammps_equil_thickness': lammps_equil_thickness,
                'lammps_potential_file': lammps_potential_file,
                'lammps_pressure_bridge': lammps_pressure_target is not None,
                'lammps_pressure_target': lammps_pressure_target,
                'lammps_fixed_boun_extension': lammps_fixed_boun_extension,
                'lammps_export_fixed_boundary': lammps_export_fixed_boundary,
                'lammps_neutralize_dipole': lammps_neutralize_dipole,
                'lammps_kill_stray_distance': lammps_kill_stray_distance,
                'lammps_thermo_output': lammps_thermo_output,
                'fe_min_coords': fe_min_coords,
                'fe_max_coords': fe_max_coords,
                'bridge_thickness': bridge_thickness,
                'md_region_shape': params.get('md_region_shape', 'box'),
                'md_round_spec': md_round_spec,
                'lammps_cluster_dir': params.get('lammps_cluster_dir'),
                'lammps_cluster_srun_cmd': params.get('lammps_cluster_srun_cmd', 'srun'),
                'lammps_cluster_lammps_cmd': params.get('lammps_cluster_lammps_cmd', 'lmp'),
                'lammps_cluster_header': params.get('lammps_cluster_header'),
                'lammps_cluster_prepare_only': _cluster_prepare_only
            }

            # Run LAMMPS preprocessing (or reuse already preprocessed file when resuming Phase 2)
            output_file_base = os.path.join(script_dir, output_file)
            if _skip_preprocess:
                from create_lammps_preprocess import _preprocess_result_path
                processed_path = _preprocess_result_path(lammps_params, output_file_base)
            else:
                intermediate_header_counts = parsed_data['header_counts'].copy()
                intermediate_header_counts['atoms'] = len(parsed_data['atoms'])
                intermediate_header_counts['bonds'] = len(parsed_data['bonds'])
                for spec in interaction_specs[1:]:
                    intermediate_header_counts[spec['key']] = len(parsed_data.get(spec['key'], []))

                intermediate_atom_lines = [" ".join(atom['original_parts']) for atom in sorted(parsed_data['atoms'], key=lambda x: x['id'])]
                intermediate_bond_lines = [" ".join(map(str, bond)) for bond in sorted(parsed_data['bonds'], key=lambda x: x[0])] if parsed_data['bonds'] else []
                intermediate_velocity_lines = []
                if parsed_data.get('velocities'):
                    intermediate_velocity_lines = [
                        "{} 0 0 0".format(v[0]) if isinstance(v[1], int) else "{} {:.8e} {:.8e} {:.8e}".format(v[0], v[1], v[2], v[3])
                        for v in sorted(parsed_data['velocities'], key=lambda x: x[0])
                    ]

                _write_modified_lammps_file(intermediate_path, parsed_data,
                                            intermediate_atom_lines, intermediate_bond_lines,
                                            intermediate_velocity_lines,
                                            intermediate_header_counts, None)
                print("Intermediate .data written to: {}".format(intermediate_path))
                processed_path = run_lammps_preprocess(lammps_params, intermediate_path, output_file_base)
            if _cluster_prepare_only:
                return

            # Re-parse the processed .data file (updated coords + box dims)
            processed_parsed = _parse_lammps_data_simplified(processed_path)
            
            # Update current parsed_data with processed results to avoid losing header info or other sections
            parsed_data['atoms'] = processed_parsed['atoms']
            parsed_data['box_dims'] = processed_parsed['box_dims']
            parsed_data['box_bounds_lines'] = processed_parsed['box_bounds_lines']
            parsed_data['atom_style_info'] = processed_parsed['atom_style_info']
            # Header counts for atoms might change if we added/removed, but here it matches the intermediate
            parsed_data['header_counts']['atoms'] = processed_parsed['header_counts'].get('atoms', len(parsed_data['atoms']))
            # Sync topology and velocities in case stray atoms were removed inside LAMMPS
            for spec in interaction_specs:
                _k = spec['key']
                if _k in processed_parsed['section_headers']:
                    parsed_data[_k] = processed_parsed[_k]
                    parsed_data['header_counts'][_k] = processed_parsed['header_counts'].get(_k, len(parsed_data[_k]))
            if 'Velocities' in processed_parsed['section_headers']:
                parsed_data['velocities'] = processed_parsed['velocities']
            if md_round_spec is not None:
                md_round_spec = _round_region_spec(params, parsed_data['box_dims'], bridge_thickness, tol)
                _refresh_box_bounds_lines(parsed_data)

            overall_md_bounds = _calculate_overall_md_bounds(
                parsed_data['box_dims'], fe_min_coords, fe_max_coords, tol)

            print("Box dimensions and atom coordinates updated from: {}".format(os.path.basename(processed_path)))
            print("-"*50 + "\n")
        elif _cluster_prepare_only:
            return

        # Share the final preprocessed bounds before any domain applies cracks.
        group_file = params.get('md_group_file')
        if group_file:
            if not os.path.isfile(group_file):
                bounds_file = output_file + '_bounds.json'
                with open(bounds_file + '.tmp', 'w') as f:
                    json.dump(parsed_data['box_dims'], f)
                os.replace(bounds_file + '.tmp', bounds_file)
            if _bounds_only:
                return
            if _any_fracture or not _outer_params.get('md_domains'):
                print('Waiting for all MD domain bounds...', flush=True)
                while not os.path.isfile(group_file):
                    time.sleep(1)
                with open(group_file, 'r') as f:
                    group_geometry = json.load(f)
            else:
                group_geometry = None
        elif _bounds_only:
            return

        # ==================================================================
        # PHASE 2: Notch/Cut atom removal (uses post-minimization box dims)
        # ==================================================================
        fracture_domains = group_geometry['md_domains'] if (group_file and group_geometry) else [params]
        any_cut = any(any(c is not None for c in domain.get('cut_width', [None]*3)) for domain in fracture_domains)
        any_notch = any(domain.get('notch_width') is not None for domain in fracture_domains)
        if any_cut or any_notch:
            atom_ids_to_delete_2 = set()
            if group_file:
                shared_boxes = group_geometry['md_domain_bounds']
                axes = ['x', 'y', 'z']
                lo = [fe_min_coords[i] if fe_min_coords[i] is not None else min(b[axis+'lo'] for b in shared_boxes) for i, axis in enumerate(axes)]
                hi = [fe_max_coords[i] if fe_max_coords[i] is not None else max(b[axis+'hi'] for b in shared_boxes) for i, axis in enumerate(axes)]
                if circular_burrito_radius is not None:
                    for i, axis in enumerate(axes):
                        if i != pbc_direction - 1:
                            center = sum((b[axis+'lo'] + b[axis+'hi']) / 2.0 for b in shared_boxes) / len(shared_boxes)
                            lo[i], hi[i] = center - circular_burrito_radius, center + circular_burrito_radius
                shared_bounds = {axis + side: (lo[i] if side == '_min' else hi[i]) for i, axis in enumerate(axes) for side in ('_min', '_max')}
            else:
                shared_bounds = overall_md_bounds
            _drop_axis_2d = None
            if str(params.get('fe_dimensionality', '3d')).lower() == '2d':
                if circular_burrito_radius is not None:
                    _drop_axis_2d = int(pbc_direction) - 1
                else:
                    _nones_2d = [i for i in range(3) if fe_min_coords[i] is None or fe_max_coords[i] is None]
                    _drop_axis_2d = _nones_2d[0] if len(_nones_2d) == 1 else None
            for index, domain in enumerate(fracture_domains):
                cw = domain.get('cut_width', [None]*3)
                nw = domain.get('notch_width')
                if not any(c is not None for c in cw) and nw is None:
                    continue
                nd = domain.get('notch_depth')
                if group_file and nw is not None and nd is None:
                    axis = axes[abs(domain['notch_plane']) - 1]
                    center = (shared_boxes[index][axis+'lo'] + shared_boxes[index][axis+'hi']) / 2.0
                    surface = shared_bounds[axis + ('_max' if domain['notch_plane'] > 0 else '_min')]
                    nd = abs(surface - center)
                source_box = {axis: [shared_boxes[index][axis+'lo'], shared_boxes[index][axis+'hi']] for axis in axes} if group_file else None
                atom_ids_to_delete_2.update(_identify_atoms_for_removal(
                    parsed_data['atoms'], shared_bounds, parsed_data['box_dims'], cw, domain.get('cut_shift', [None]*3),
                    nw, domain.get('notch_normal'), domain.get('notch_plane'), domain.get('notch_shift'), nd,
                    domain.get('md_remove_shape'), tol, source_box, _drop_axis_2d
                ))
            if atom_ids_to_delete_2:
                print("Marked {} atoms for deletion (notch/cut).{}".format(len(atom_ids_to_delete_2), _domain_log))

                parsed_data['atoms'] = [atom for atom in parsed_data['atoms'] if atom['id'] not in atom_ids_to_delete_2]

                for spec in interaction_specs:
                    if parsed_data.get(spec['key']):
                        parsed_data[spec['key']] = _filter_interactions(
                            parsed_data[spec['key']], atom_ids_to_delete_2, spec['atom_indices']
                        )

                if parsed_data.get('velocities'):
                    parsed_data['velocities'] = [v for v in parsed_data['velocities'] if v[0] not in atom_ids_to_delete_2]

                print("After notch/cut: atoms: {}, bonds: {}, angles: {}, dihedrals: {}, impropers: {}{}".format(
                    len(parsed_data['atoms']), len(parsed_data['bonds']), len(parsed_data.get('angles',[])),
                    len(parsed_data.get('dihedrals',[])), len(parsed_data.get('impropers',[])), _domain_log
                ))

            # Small molecule cleanup (2nd pass) — notch/cut may create new orphan fragments
            if atom_ids_to_delete_2 and remove_molecules_threshold is not None and remove_molecules_threshold > 0:
                print("Running topology-based small molecule cleanup (2nd pass, threshold: {} atoms)...".format(remove_molecules_threshold))

                atom_id_map_2 = {a['id']: a for a in parsed_data['atoms']}
                bridge_regions_cleanup_2 = []
                if remove_bridge_interactions:
                    bridge_regions_cleanup_2 = _determine_anchor_regions(parsed_data['box_dims'], fe_min_coords, fe_max_coords, bridge_thickness, tol, md_round_spec)

                adj_2 = {atom['id']: set() for atom in parsed_data['atoms']}
                if 'bonds' in parsed_data:
                    for b in parsed_data['bonds']:
                        a1, a2 = b[2], b[3]
                        if a1 in adj_2 and a2 in adj_2:
                            adj_2[a1].add(a2); adj_2[a2].add(a1)

                visited_2 = set()
                atoms_to_delete_topo_2 = set()
                stats_pruned_topo_2 = {}

                for aid in sorted(adj_2.keys()):
                    if aid not in visited_2:
                        component = []
                        q = [aid]; visited_2.add(aid)
                        idx = 0
                        while idx < len(q):
                            curr = q[idx]; idx += 1
                            component.append(curr)
                            for nbr in adj_2[curr]:
                                if nbr not in visited_2:
                                    visited_2.add(nbr); q.append(nbr)

                        size = len(component)
                        if size <= remove_molecules_threshold:
                            delete_component = True
                            if remove_bridge_interactions:
                                for comp_atom_id in component:
                                    atom_obj = atom_id_map_2.get(comp_atom_id)
                                    if atom_obj and _is_atom_in_anchor_regions(atom_obj, bridge_regions_cleanup_2, tol):
                                        delete_component = False
                                        break
                            if delete_component:
                                for comp_atom_id in component: atoms_to_delete_topo_2.add(comp_atom_id)
                                stats_pruned_topo_2[size] = stats_pruned_topo_2.get(size, 0) + 1

                if atoms_to_delete_topo_2:
                    parsed_data['atoms'] = [atom for atom in parsed_data['atoms'] if atom['id'] not in atoms_to_delete_topo_2]
                    if parsed_data.get('velocities'):
                        parsed_data['velocities'] = [v for v in parsed_data['velocities'] if v[0] not in atoms_to_delete_topo_2]
                    for spec in interaction_specs:
                        key = spec['key']
                        if parsed_data.get(key):
                            parsed_data[key] = _filter_interactions(parsed_data[key], atoms_to_delete_topo_2, spec['atom_indices'])
                    details_parts = ["{} molecules of size {}".format(count, size) for size, count in sorted(stats_pruned_topo_2.items())]
                    print("  Deleted: {}. Total atoms removed: {}.".format(", ".join(details_parts), len(atoms_to_delete_topo_2)))
                else:
                    print("  No molecules or fragments found below threshold (2nd pass).")

        if dpd_thickness is not None and dpd_thickness > 0:
            print("dpd_thickness is active. Re-typing atoms in boundary regions.")
            dpd_regions = _determine_anchor_regions(parsed_data['box_dims'], fe_min_coords, fe_max_coords, dpd_thickness, tol, md_round_spec)
            
            atoms_in_dpd_region = []
            original_types_in_dpd = set()
            for atom in parsed_data['atoms']:
                if _is_atom_in_anchor_regions(atom, dpd_regions, tol):
                    atoms_in_dpd_region.append(atom)
                    original_types_in_dpd.add(atom['type'])
            
            if original_types_in_dpd:
                max_existing_type = max(atom['type'] for atom in parsed_data['atoms'])
                
                old_to_new_type_map = {}
                next_new_type = max_existing_type + 1
                for old_type in sorted(list(original_types_in_dpd)):
                    old_to_new_type_map[old_type] = next_new_type
                    next_new_type += 1

                mass_map = {}
                for mass_line in parsed_data['sections_data_lines'].get('Masses', []):
                    parts = mass_line.split()
                    if len(parts) >= 2 and parts[0].isdigit():
                        mass_map[int(parts[0])] = parts[1]
                
                for old_type, new_type in old_to_new_type_map.items():
                    if old_type in mass_map:
                        parsed_data['sections_data_lines']['Masses'].append("{} {}".format(new_type, mass_map[old_type]))
                
                type_idx = parsed_data['atom_style_info']['type_idx']
                for atom in atoms_in_dpd_region:
                    new_type = old_to_new_type_map[atom['type']]
                    atom['type'] = new_type
                    atom['original_parts'][type_idx] = str(new_type)
                
                print("Re-typed {} atoms into {} new types. Mapping: {}".format(
                    len(atoms_in_dpd_region), len(old_to_new_type_map), old_to_new_type_map))
            else:
                print("No atoms found in DPD regions. No types changed.")
        
        if anchor_placement_probability > 0:
            original_style_info = parsed_data['atom_style_info']
            style_name = original_style_info['style_name']
            new_style_name = None
            if style_name not in ('bond', 'angle', 'molecular', 'full'):
                if 'charge' in style_name: new_style_name = 'full'
                else: new_style_name = 'bond'
            
            if new_style_name:
                print("INFO: Atom style changed from '{}' to '{}' to support anchor bonds.".format(style_name, new_style_name))
                new_atom_header_line = "Atoms # {}".format(new_style_name)
                parsed_data['section_headers']['Atoms'] = new_atom_header_line
                new_style_info = _determine_atom_style_info(new_atom_header_line)
                parsed_data['atom_style_info'] = new_style_info
                for atom in parsed_data['atoms']:
                    old_parts = list(atom['original_parts'])
                    num_old_extra = len(old_parts) - original_style_info['first_extra_col_idx']
                    if num_old_extra < 0: num_old_extra = 0
                    num_new_cols = new_style_info['first_extra_col_idx'] + num_old_extra
                    new_parts = ['0'] * num_new_cols
                    new_parts[new_style_info['id_idx']] = old_parts[original_style_info['id_idx']]
                    new_parts[new_style_info['type_idx']] = old_parts[original_style_info['type_idx']]
                    new_parts[new_style_info['x_idx']] = old_parts[original_style_info['x_idx']]
                    new_parts[new_style_info['y_idx']] = old_parts[original_style_info['y_idx']]
                    new_parts[new_style_info['z_idx']] = old_parts[original_style_info['z_idx']]
                    if new_style_info['mol_id_idx'] is not None:
                        if original_style_info['mol_id_idx'] is not None:
                            new_parts[new_style_info['mol_id_idx']] = old_parts[original_style_info['mol_id_idx']]
                        else:
                            new_mol_id = atom['id']
                            atom['mol_id'] = new_mol_id
                            new_parts[new_style_info['mol_id_idx']] = str(new_mol_id)
                    if new_style_info['q_idx'] is not None:
                        new_parts[new_style_info['q_idx']] = old_parts[original_style_info['q_idx']] if original_style_info['q_idx'] is not None else '0.0'
                    if num_old_extra > 0:
                        for i in range(num_old_extra):
                            new_parts[new_style_info['first_extra_col_idx'] + i] = old_parts[original_style_info['first_extra_col_idx'] + i]
                    atom['original_parts'] = new_parts

        anchor_regions = _determine_anchor_regions(parsed_data['box_dims'], fe_min_coords, fe_max_coords, bridge_thickness, tol, md_round_spec)
        new_anchor_atom_objects_for_struct = []
        new_anchor_bonds_data_temp = [] 

        max_atom_id = max(atom['id'] for atom in parsed_data['atoms']) if parsed_data['atoms'] else 0
        current_anchor_atom_id_counter = max_atom_id + 1
        
        max_type_from_atoms_section = max(atom['type'] for atom in parsed_data['atoms']) if parsed_data['atoms'] else 0
        max_type_from_masses_section = 0
        original_mass_lines = parsed_data['sections_data_lines'].get('Masses', [])
        for mass_line in original_mass_lines:
            parts = mass_line.split()
            if parts and parts[0].isdigit():
                try: max_type_from_masses_section = max(max_type_from_masses_section, int(parts[0]))
                except ValueError: pass
        dynamic_anchor_atom_type_id = max(max_type_from_atoms_section, max_type_from_masses_section) + 1
        
        original_declared_bond_types_count = parsed_data['header_counts'].get('bond types', 0)
        dynamic_new_bond_type_id_for_anchors = 1 

        num_anchors_placed = 0
        newly_placed_anchor_data_for_vel = [] 
        
        anchor_stats = {}
        anchor_stats['All'] = {'total': 0, 'eligible': 0, 'placed': 0}
        
        active_sides_map = {}
        for i in range(3):
            active_sides_map[i] = {
                'min': fe_min_coords[i] is not None,
                'max': fe_max_coords[i] is not None
            }

        round_grid = None
        if md_round_spec is None:
            for sx in [-1, 0, 1]:
                for sy in [-1, 0, 1]:
                    for sz in [-1, 0, 1]:
                        if sx == 0 and sy == 0 and sz == 0: continue
                        anchor_stats[(sx, sy, sz)] = {'total': 0, 'eligible': 0, 'placed': 0}
        else:
            if anchor_symmetric_correction is True or (anchor_symmetric_correction not in (False, None, 0) and (isinstance(anchor_symmetric_correction, bool) or not isinstance(anchor_symmetric_correction, int) or anchor_symmetric_correction < 0)):
                raise ValueError("anchor_symmetric_correction=True is only defined for box MD regions; for md_region_shape = 'round' set a positive integer NUMBER of equal-volume bridge patches (see the comment in FEMDcoupler_params.py).")
            if anchor_symmetric_correction not in (False, None, 0):
                round_grid = _round_patch_grid(md_round_spec, anchor_symmetric_correction, bridge_thickness, parsed_data['box_dims'])
                for _label, _desc in _round_patch_keys(round_grid):
                    anchor_stats[_label] = {'total': 0, 'eligible': 0, 'placed': 0}
            else:
                anchor_stats['ring'] = {'total': 0, 'eligible': 0, 'placed': 0}
        
        eligible_set = set(anchor_eligible_types) if anchor_eligible_types is not None else None
        
        anchor_signature_map = [] 

        for atom_obj in parsed_data['atoms']: 
            coords = [atom_obj['x'], atom_obj['y'], atom_obj['z']]
            if md_round_spec is None:
                sig = _get_atom_region_signature(coords, parsed_data['box_dims'], bridge_thickness, tol, active_sides_map)
                in_region = sig != (0, 0, 0)
            else:
                in_region = _is_atom_in_anchor_regions(atom_obj, anchor_regions, tol)
                sig = _round_patch_of(coords, md_round_spec, round_grid) if round_grid is not None else 'ring'
            
            if in_region:
                anchor_stats['All']['total'] += 1
                anchor_stats[sig]['total'] += 1
                
                is_eligible = True
                if eligible_set is not None:
                    if atom_obj['initial_type'] not in eligible_set:
                        is_eligible = False
                
                if is_eligible:
                    anchor_stats['All']['eligible'] += 1
                    anchor_stats[sig]['eligible'] += 1

                    if random.random() < anchor_placement_probability:
                        if num_anchors_placed == 0: 
                            if original_declared_bond_types_count == 0:
                                dynamic_new_bond_type_id_for_anchors = 1
                            else:
                                existing_bond_types = set()
                                if parsed_data['bonds']: 
                                    for b_entry in parsed_data['bonds']: existing_bond_types.add(b_entry[1])
                                
                                dynamic_new_bond_type_id_for_anchors = original_declared_bond_types_count + 1
                                while dynamic_new_bond_type_id_for_anchors in existing_bond_types:
                                    dynamic_new_bond_type_id_for_anchors +=1
                        
                        anchor_parts_list = _create_anchor_atom_parts(atom_obj, current_anchor_atom_id_counter, dynamic_anchor_atom_type_id, parsed_data['atom_style_info'])
                        new_anchor_data = {
                            'id': current_anchor_atom_id_counter, 'type': dynamic_anchor_atom_type_id,
                            'x': atom_obj['x'], 'y': atom_obj['y'], 'z': atom_obj['z'],
                            'original_parts': anchor_parts_list
                        }
                        if parsed_data['atom_style_info']['mol_id_idx'] is not None:
                            new_anchor_data['mol_id'] = atom_obj.get('mol_id', 0)
                        new_anchor_atom_objects_for_struct.append(new_anchor_data)

                        new_anchor_bonds_data_temp.append([dynamic_new_bond_type_id_for_anchors,
                                                           atom_obj['id'], current_anchor_atom_id_counter])
                        newly_placed_anchor_data_for_vel.append([current_anchor_atom_id_counter, 0, 0, 0])
                        
                        anchor_signature_map.append(sig)

                        anchor_stats['All']['placed'] += 1
                        anchor_stats[sig]['placed'] += 1
                            
                        current_anchor_atom_id_counter += 1; num_anchors_placed += 1
        
        # ======================================================================
        # SYMMETRIC ANCHOR CORRECTION
        # ======================================================================
        if anchor_symmetric_correction and num_anchors_placed > 0:
            print("Applying symmetric anchor correction...")
            if md_round_spec is None:
                indices_to_discard, correction_report = _perform_symmetric_anchor_correction(
                    new_anchor_atom_objects_for_struct,
                    parsed_data['box_dims'],
                    bridge_thickness,
                    fe_min_coords, 
                    fe_max_coords,
                    tol
                )
            elif round_grid is not None:
                indices_to_discard, correction_report = _perform_round_anchor_correction(
                    new_anchor_atom_objects_for_struct, md_round_spec, round_grid
                )
            else:
                indices_to_discard, correction_report = set(), "  No patch grid requested; bridge anchors stay unbalanced."
            
            if indices_to_discard:
                # Update stats by removing counts for discarded anchors
                for idx in indices_to_discard:
                    # Decrement All
                    anchor_stats['All']['placed'] -= 1
                    
                    # Decrement specific region this anchor belonged to
                    if idx < len(anchor_signature_map):
                        sig_key = anchor_signature_map[idx]
                        anchor_stats[sig_key]['placed'] -= 1

                # Filter the lists based on indices
                final_anchors = []
                final_bonds = []
                final_vels = []
                
                for i in range(len(new_anchor_atom_objects_for_struct)):
                    if i not in indices_to_discard:
                        final_anchors.append(new_anchor_atom_objects_for_struct[i])
                        final_bonds.append(new_anchor_bonds_data_temp[i])
                        final_vels.append(newly_placed_anchor_data_for_vel[i])
                        
                new_anchor_atom_objects_for_struct = final_anchors
                new_anchor_bonds_data_temp = final_bonds
                newly_placed_anchor_data_for_vel = final_vels
                num_anchors_placed = len(new_anchor_atom_objects_for_struct)
            
            print(correction_report)
        # ======================================================================
        
        parsed_data['atoms'].extend(new_anchor_atom_objects_for_struct)

        # Add the new anchor bonds (still using original/pre-resequence IDs)
        current_max_bond_id = max(b[0] for b in parsed_data['bonds']) if parsed_data['bonds'] else 0
        for anchor_bond_type_atoms in new_anchor_bonds_data_temp:
            current_max_bond_id += 1
            parsed_data['bonds'].append([current_max_bond_id] + anchor_bond_type_atoms)
        
        # Merge velocities ONLY if original data had velocities
        if parsed_data.get('velocities'):
             parsed_data['velocities'].extend(newly_placed_anchor_data_for_vel)

        # FINAL GLOBAL RESEQUENCING: Wipes all gaps and ensures consecutive IDs for atoms, interactions, and velocities.
        final_id_map = _resequence_atom_ids_and_update_parts(parsed_data['atoms'], parsed_data['atom_style_info'])
        
        for spec in interaction_specs:
            key = spec['key']
            if parsed_data.get(key):
                _update_interaction_atom_ids(parsed_data[key], final_id_map, spec['atom_indices'])
                _resequence_interaction_ids(parsed_data[key])

        if parsed_data.get('velocities'):
            parsed_data['velocities'] = _filter_and_resequence_velocities(
                parsed_data['velocities'], set(), final_id_map
            )

        final_header_counts = parsed_data['header_counts'].copy()
        final_header_counts['atoms'] = len(parsed_data['atoms'])
        final_header_counts['bonds'] = len(parsed_data['bonds'])
        for spec in interaction_specs[1:]: 
            final_header_counts[spec['key']] = len(parsed_data.get(spec['key'],[])) 
        
        max_final_atom_type = max(atom['type'] for atom in parsed_data['atoms']) if parsed_data['atoms'] else 0
        current_atom_types_count = final_header_counts.get('atom types', 0)
        final_header_counts['atom types'] = max(current_atom_types_count, max_final_atom_type)

        anchor_atom_type_for_mass_section = None
        if num_anchors_placed > 0:
            anchor_atom_type_for_mass_section = dynamic_anchor_atom_type_id
            
            max_bond_type_used = 0
            if parsed_data['bonds']:
                 max_bond_type_used = max(b[1] for b in parsed_data['bonds']) if parsed_data['bonds'] else 0 
            
            current_bond_types_count = final_header_counts.get('bond types', 0)
            final_header_counts['bond types'] = max(current_bond_types_count, max_bond_type_used)
        
        final_atom_lines = [" ".join(atom['original_parts']) for atom in sorted(parsed_data['atoms'], key=lambda x: x['id'])]
        final_bond_lines = [" ".join(map(str, bond)) for bond in sorted(parsed_data['bonds'], key=lambda x: x[0])] if parsed_data['bonds'] else []
        final_velocity_lines = []
        if parsed_data.get('velocities'):
            final_velocity_lines = [
                "{} 0 0 0".format(v[0]) if isinstance(v[1], int) else "{} {:.8e} {:.8e} {:.8e}".format(v[0], v[1], v[2], v[3])
                for v in sorted(parsed_data['velocities'], key=lambda x: x[0])
            ]

        output_path = os.path.join(script_dir, output_file + ".data")
        _write_modified_lammps_file(output_path, parsed_data,
                                    final_atom_lines, final_bond_lines,
                                    final_velocity_lines,
                                    final_header_counts, anchor_atom_type_for_mass_section)

        # --- Anchor Statistics Reporting ---
        print("\n" + "="*50)
        if anchor_placement_probability > 0:
            print(" ANCHOR DENSITY STATISTICS".center(50))
        else:
            print(" BRIDGE ATOM STATISTICS".center(50))
        print("="*50)
        
        sorted_keys = sorted([k for k in anchor_stats.keys() if k != 'All'])
        report_keys = sorted_keys + ['All']
        
        if anchor_placement_probability > 0:
            headers = ["Bridge", "Total", "Eligible", "Placed", "%tot", "%elig"]
        else:
            headers = ["Bridge", "#atoms"]
            
        table_rows = []
        
        for r_name in report_keys:
            s = anchor_stats[r_name]
            tot = s['total']
            
            if tot == 0 and r_name != 'All':
                continue
                
            display_name = str(r_name)
            
            if anchor_placement_probability > 0:
                elig = s['eligible']
                plac = s['placed']
                perc_tot = "{:.2f}".format((float(plac) / tot * 100.0)) if tot > 0 else "0.00"
                perc_elig = "{:.2f}".format((float(plac) / elig * 100.0)) if elig > 0 else "0.00"
                table_rows.append([display_name, str(tot), str(elig), str(plac), perc_tot, perc_elig])
            else:
                table_rows.append([display_name, str(tot)])
            
        col_widths = [len(h) for h in headers]
        for row in table_rows:
            for i, val in enumerate(row):
                if len(val) > col_widths[i]:
                    col_widths[i] = len(val)
        
        fmt_str = " | ".join(["{:<" + str(w) + "}" for w in col_widths])
        
        print(fmt_str.format(*headers))
        print("-" * (sum(col_widths) + 3 * (len(headers) - 1)))
        
        for row in table_rows:
            print(fmt_str.format(*row))
            
        print("="*50 + "\n")

        if num_anchors_placed > 0:
            print("Placed {} anchor atoms (type {}) and {} anchor bonds (type {}).".format(
                num_anchors_placed, dynamic_anchor_atom_type_id,
                len(new_anchor_bonds_data_temp), dynamic_new_bond_type_id_for_anchors))
        elif anchor_placement_probability > 0:
            print("No anchor atoms were placed (possibly due to probability or no atoms in region).")
        else:
            print("No anchor atoms were placed (anchor_placement_probability was 0).")

        print("Final atoms: {}, bonds: {}, angles: {}, dihedrals: {}, impropers: {}".format(
            len(parsed_data['atoms']), len(parsed_data['bonds']), len(parsed_data.get('angles',[])),
            len(parsed_data.get('dihedrals',[])), len(parsed_data.get('impropers',[]))
        ))
        print("Output written to: {}{}".format(output_path, _domain_log))

    except Exception as e:
        print("Error during MD data modification: {}".format(e))
        traceback.print_exc()
        sys.exit(1)
    finally:
        print("="*70)
        # Restore original stdout to stop logging the input prompt
        if hasattr(sys.stdout, 'file'): # Check if it is a Tee object
             tee_obj = sys.stdout
             sys.stdout = tee_obj.stdout
             tee_obj.file.close()
        
        if sys.exc_info()[0] is not None and sys.stdin is not None and sys.stdin.isatty():
            try:
                if sys.version_info[0] < 3:
                    raw_input("Process ended with errors. Press Enter to close this window...")
                else:
                    input("Process ended with errors. Press Enter to close this window...")
            except (EOFError, KeyboardInterrupt):
                pass
        else:
            # On success, close automatically without waiting
            sys.exit(0)

if __name__ == "__main__":
    run_anchor_cut_process()