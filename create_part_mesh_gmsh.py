# create_part_mesh_gmsh.py generates exact conformal and meshes using Gmsh (OpenCASCADE)

import gmsh
import json
import sys
import os
import glob
import time
import math
import re

class Tee(object):
    def __init__(self, name, mode):
        self.file = open(name, mode)
        self.stdout = sys.stdout
        sys.stdout = self
    def __del__(self):
        sys.stdout = self.stdout
        self.file.close()
    def write(self, data):
        if '\r' in data and '\n' not in data: pass
        else: self.file.write(data)
        self.stdout.write(data)
    def flush(self):
        self.file.flush()
        self.stdout.flush()

# ==============================================================================
# Setup & LAMMPS Parsing
# ==============================================================================
config_filename = sys.argv[-1] if len(sys.argv) > 1 and '.json' in sys.argv[-1] else (glob.glob('*.json')[0] if glob.glob('*.json') else None)
if not config_filename: raise IOError("No .json configuration file found.")

with open(config_filename, 'r') as f: params = json.load(f)
if params.get('md_domains') and not params.get('md_domain_bounds'):
    group_file = os.path.abspath(params.get('output_file', '')) + '_domains.json'
    if os.path.exists(group_file):
        with open(group_file, 'r') as gf: geom = json.load(gf)
        params['md_domain_bounds'] = geom.get('md_domain_bounds', [])
        params['md_fracture_domains'] = geom.get('md_domains', [])
    else:
        raise RuntimeError('Multi-domain meshing requires domain bounds. Run via FEMDcoupler_run.py or provide md_domain_bounds.')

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

output_file = params.get('output_file', 'default_output')
if params.get('generate_logs', False): sys.stdout = Tee(output_file + "_genFE.log", "w")

print("======================================================================")
print(f"  Gmsh FE Mesh Creation for {os.path.basename(config_filename)}")
print("======================================================================")

if params.get('md_domain_bounds'):
    domain_bounds = params['md_domain_bounds']
    bounds = dict(domain_bounds[0])
else:
    # Wait for MD Preprocessing if necessary
    min_param = params.get('lammps_minimization', False)
    do_pre = min_param in (True, 'pre', 'dual')
    do_post = min_param in ('post', 'dual')
    do_equil = bool(params.get('lammps_equilibration', False))

    if (do_pre or do_post or do_equil) and str(params.get('md_region_shape', 'box')).lower() != 'round':
        target_data = output_file + ("_3bounTrunPostMin.data" if do_post else "_2bounTrunEquil.data" if do_equil else "_1bounTrunPreMin.data")
        print("Waiting for preprocessed MD system results...")
        wait_start = time.time()
        while not os.path.exists(target_data):
            elapsed = int(time.time() - wait_start)
            dots = "." * ((elapsed % 3) + 1)
            sys.stdout.write("\r[Elapsed: {}s] Waiting for {} {:<3}".format(elapsed, os.path.basename(target_data), dots))
            sys.stdout.flush()
            time.sleep(1)
        total_wait = int(time.time() - wait_start)
        sys.stdout.write("\r[Elapsed: {}s] Found preprocessed MD system! Proceeding.                                 \n".format(total_wait))
        sys.stdout.flush()
        lammps_file = target_data
    else:
        lammps_file = params.get('lammps_file') or glob.glob('*.data')[0]

    bounds = {'xlo':0, 'xhi':0, 'ylo':0, 'yhi':0, 'zlo':0, 'zhi':0}
    with open(lammps_file, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 4 and parts[2] in bounds:
                bounds[parts[2]], bounds[parts[2].replace('lo','hi')] = float(parts[0]), float(parts[1])

    # Apply md_center_coords shift to bounds if reading original (non-preprocessed) file
    if not (do_pre or do_post or do_equil):
        md_center = params.get('md_center_coords')
        if md_center and any(v is not None and str(v).lower() != 'none' for v in md_center):
            axes = ['x', 'y', 'z']
            for i, ax in enumerate(axes):
                val = md_center[i] if i < len(md_center) else None
                if val is None or (isinstance(val, str) and val.lower() == 'none'):
                    continue
                curr_c = (bounds[ax + 'lo'] + bounds[ax + 'hi']) / 2.0
                tgt_c = None
                if isinstance(val, (int, float)):
                    tgt_c = float(val)
                elif isinstance(val, str) and val.lower() in ('fe_center', 'fe', 'center'):
                    is_bur = params.get('circular_burrito_radius') is not None
                    fe_min_c = params.get('fe_min_coords', params.get('domain_min_coords'))
                    fe_max_c = params.get('fe_max_coords', params.get('domain_max_coords'))
                    has_min = fe_min_c and fe_min_c[i] is not None and fe_min_c[i] is not False
                    has_max = fe_max_c and fe_max_c[i] is not None and fe_max_c[i] is not False
                    tgt_c = (float(fe_min_c[i]) + float(fe_max_c[i])) / 2.0 if (not is_bur and has_min and has_max) else 0.0
                else:
                    try: tgt_c = float(val)
                    except ValueError: pass
                if tgt_c is not None:
                    d_shift = tgt_c - curr_c
                    bounds[ax + 'lo'] += d_shift
                    bounds[ax + 'hi'] += d_shift
    domain_bounds = [bounds]

# ==============================================================================
# Geometric Math & Bounding Boxes
# ==============================================================================
dim_str = str(params.get('fe_dimensionality', '3d')).lower()
is_2d = (dim_str == '2d')
burrito_radius = params.get('circular_burrito_radius')
pbc_dir = params.get('pbc_direction', 3)
bt = params['bridge_thickness']
tol = params.get('tol', 1e-6)
fe_element_shape = str(params.get('fe_element_shape', 'hex')).lower()
if fe_element_shape == 'tri': fe_element_shape = 'tet'
if fe_element_shape == 'quad': fe_element_shape = 'hex'

falses = [i for i, v in enumerate(params['fe_min_coords']) if v is False] + [i for i, v in enumerate(params['fe_max_coords']) if v is False]
falses = list(set(falses))

u_min = [None if v is False else v for v in params['fe_min_coords']]
u_max = [None if v is False else v for v in params['fe_max_coords']]

if is_2d and not params.get('circular_burrito_radius'):
    if len(falses) == 1:
        dropped_axis_candidate = falses[0]
    elif len(falses) > 1:
        raise ValueError("For 2D rectangular meshes, exactly ONE axis can be False in fe_min_coords/fe_max_coords. Found False at indices: {}".format(falses))
    else:
        nones = [i for i, v in enumerate(u_min) if v is None]
        if len(nones) != 1:
            raise ValueError("For 2D rectangular meshes, exactly ONE fe_min_coords axis must be None or False. Found Nones: {}".format(nones))
        dropped_axis_candidate = nones[0]

axes =['x', 'y', 'z']
domain_bounds = params.get('md_domain_bounds') or [bounds]
if len(domain_bounds) > 1:
    bounds = {ax + side: (min if side == 'lo' else max)(b[ax + side] for b in domain_bounds) for ax in axes for side in ('lo', 'hi')}
mean_center = [sum((b[ax+'lo'] + b[ax+'hi']) / 2.0 for b in domain_bounds) / len(domain_bounds) for ax in axes]

if burrito_radius is not None:
    u_min, u_max = [None]*3,[None]*3
    for i in range(3):
        if i != pbc_dir - 1:
            center = mean_center[i]
            u_min[i], u_max[i] = center - burrito_radius, center + burrito_radius

pad_t = params['default_mesh_size'] if params.get('have_padding') else 0.0

l_min = [bounds['xlo'], bounds['ylo'], bounds['zlo']]
l_max =[bounds['xhi'], bounds['yhi'], bounds['zhi']]

part_min, part_max =[0]*3, [0]*3
pad_min, pad_max = [0]*3,[0]*3
md_min, md_max = [0]*3, [0]*3

for i in range(3):
    part_min[i] = u_min[i] if u_min[i] is not None else l_min[i]
    part_max[i] = u_max[i] if u_max[i] is not None else l_max[i]
    
    pad_min[i] = part_min[i] - pad_t if u_min[i] is None else part_min[i]
    pad_max[i] = part_max[i] + pad_t if u_max[i] is None else part_max[i]
    
    md_min[i] = l_min[i] + bt if u_min[i] is not None else l_min[i]
    md_max[i] = l_max[i] - bt if u_max[i] is not None else l_max[i]

kept_axes, dropped_axis =[0, 1, 2], None
if is_2d:
    dropped_axis = pbc_dir - 1 if burrito_radius else dropped_axis_candidate
    kept_axes.remove(dropped_axis)

for i, first in enumerate(domain_bounds):
    for j, second in enumerate(domain_bounds[i+1:], i+2):
        if all(min(first[axes[k]+'hi'], second[axes[k]+'hi']) > max(first[axes[k]+'lo'], second[axes[k]+'lo']) + tol for k in (kept_axes if is_2d else range(3))):
            print('CRITICAL WARNING: MD domains {} and {} overlap, including their bridge regions.'.format(i+1, j))
for i, axis in enumerate(axes):
    if u_min[i] is None or u_max[i] is None:
        for side in ('lo', 'hi'):
            values = [box[axis+side] for box in domain_bounds]
            if max(values) - min(values) > tol:
                print('WARNING: MD domain {}{} periodic bounds differ: {}. Shared FE bounds may not match every MD period.'.format(axis, side, values))

domain_boxes = []
for box in domain_bounds:
    box_min = [box[ax+'lo'] for ax in axes]
    box_max = [box[ax+'hi'] for ax in axes]
    core_min = [box_min[i] + bt if u_min[i] is not None else box_min[i] for i in range(3)]
    core_max = [box_max[i] - bt if u_max[i] is not None else box_max[i] for i in range(3)]
    domain_boxes.append((box_min, box_max, core_min, core_max))

face_merge = max(10.0 * tol, 0.005 * params['default_mesh_size'])  # align nearly equal domain faces outward so CSG does not cut sliver slabs
for i in range(3):
    for side in ('lo', 'hi'):
        vals = sorted({box[1 if side == 'hi' else 0][i] for box in domain_boxes})
        groups, group = [], []
        for v in vals:
            if group and v - group[-1] > face_merge:
                groups.append(group)
                group = []
            group.append(v)
        if group: groups.append(group)
        remap = {}
        for g in groups:
            for v in g: remap[v] = g[-1] if side == 'hi' else g[0]
        for box in domain_boxes:
            face = box[1 if side == 'hi' else 0]
            face[i] = remap[face[i]]
for k, (box_min, box_max, _, _) in enumerate(domain_boxes):
    domain_boxes[k] = (box_min, box_max,
                       [box_min[i] + bt if u_min[i] is not None else box_min[i] for i in range(3)],
                       [box_max[i] - bt if u_max[i] is not None else box_max[i] for i in range(3)])

# Numbered MD/BD set names (MD1/BD1, MD2/BD2, ...) when several MD systems share one setup
numbered_sets = len(domain_boxes) > 1
def _md_label(i): return 'MD{}'.format(i + 1) if numbered_sets else 'MD'
def _bd_label(i): return 'BD{}'.format(i + 1) if numbered_sets else 'BD'
def _md_keys(): return ['MD{}'.format(i + 1) for i in range(len(domain_boxes))] if numbered_sets else ['MD']
def _bd_keys(): return ['BD{}'.format(i + 1) for i in range(len(domain_boxes))] if numbered_sets else ['BD']
def _is_md_group(name): return name == 'MD' or (name.startswith('MD') and name[2:].isdigit())

def map_2d(c3): return c3[kept_axes[0]], c3[kept_axes[1]], 0.0
def map_3d(cx, cy):
    c = [0]*3; c[kept_axes[0]] = cx; c[kept_axes[1]] = cy
    c[dropped_axis] = mean_center[dropped_axis]
    return c

# --- Round MD regions (md_region_shape = "round") ---
def _resolve_round_specs(params, boxes, is_2d_mode, drop_ax, bridge_t, tol_v):
    """Per-domain round descriptors in model space; None for box domains."""
    doms = params.get('md_fracture_domains') or params.get('md_domains') or []
    global_shape = str(params.get('md_region_shape', 'box')).lower()
    shapes = []
    for index in range(len(boxes)):
        shape = str((doms[index] if index < len(doms) else {}).get('md_region_shape', global_shape)).lower()
        if shape not in ('box', 'round'):
            raise ValueError("Invalid md_region_shape {!r}; use 'box' or 'round'.".format(shape))
        shapes.append(shape)
    if 'round' not in shapes:
        return [None] * len(boxes)
    fe_lo = [None if v is False else v for v in params.get('fe_min_coords', [None, None, None])]
    fe_hi = [None if v is False else v for v in params.get('fe_max_coords', [None, None, None])]
    if params.get('circular_burrito_radius') is not None:
        open_axes = [int(params.get('pbc_direction', 3)) - 1]
    else:
        open_axes = [i for i in range(3) if fe_lo[i] is None or fe_hi[i] is None]
    if len(open_axes) > 1:
        raise ValueError("md_region_shape = 'round' does not support sandwich setups (open directions {}); bound all but at most one FE direction or use 'box'.".format(['xyz'[i] for i in open_axes]))
    if is_2d_mode:
        axis, kind = drop_ax, 'cylinder'
    elif not open_axes:
        axis, kind = None, 'sphere'
    else:
        axis, kind = open_axes[0], 'cylinder'
    specs = []
    for index, box in enumerate(boxes):
        if shapes[index] != 'round':
            specs.append(None)
            continue
        center = [(box['xyz'[i] + 'lo'] + box['xyz'[i] + 'hi']) / 2.0 for i in range(3)]
        cross = [i for i in range(3) if i != axis] if axis is not None else [0, 1, 2]
        radius = min((box['xyz'[i] + 'hi'] - box['xyz'[i] + 'lo']) / 2.0 for i in cross)
        if radius <= bridge_t + tol_v:
            raise ValueError('Round MD region radius ({:.4f}) of domain {} must exceed bridge_thickness ({}).'.format(radius, index + 1, bridge_t))
        if is_2d_mode:
            specs.append({'kind': 'cylinder', 'center': list(map_2d(center)), 'radius': radius, 'axis': 2, 'cross': [0, 1], 'axial_bounds': None})
        else:
            axb = (box['xyz'[axis] + 'lo'], box['xyz'[axis] + 'hi']) if axis is not None else None
            specs.append({'kind': kind, 'center': center, 'radius': radius, 'axis': axis, 'cross': cross, 'axial_bounds': axb})
    for index, spec in enumerate(specs):
        if spec is not None:
            print("Round MD region {}: {} centered at ({:.4f}, {:.4f}, {:.4f}) radius {:.4f}".format(index + 1, spec['kind'], spec['center'][0], spec['center'][1], spec['center'][2], spec['radius']))
    return specs

def _round_point_radius(point, spec):
    c = spec['center']
    if spec['kind'] == 'cylinder':
        return math.sqrt(sum((point[i] - c[i]) ** 2 for i in spec['cross']))
    return math.sqrt(sum((point[i] - c[i]) ** 2 for i in range(3)))

def _round_entity_sample_points(dim_e, tag):
    pts = []
    for _d, _t in gmsh.model.getBoundary([(dim_e, tag)], combined=False, recursive=True, oriented=False):
        if _d == 0:
            pts.append(gmsh.model.getValue(0, abs(_t), []))
    if dim_e == 2:
        curves = gmsh.model.getBoundary([(2, tag)], combined=False, recursive=False, oriented=False)
        faces = [(2, tag)]
    elif dim_e == 3:
        faces = gmsh.model.getBoundary([(3, tag)], combined=False, recursive=False, oriented=False)
        curves = gmsh.model.getBoundary(faces, combined=False, recursive=False, oriented=False) if faces else []
    else:
        faces, curves = [], []
    for _d, _t in curves:
        if _d == 1:
            try:
                u0, u1 = gmsh.model.getParametrizationBounds(1, abs(_t))
                pts.append(gmsh.model.getValue(1, abs(_t), [(u0[0] + u1[0]) / 2.0]))
            except Exception:
                pass
    if dim_e == 3:
        for _d, _t in faces:
            if _d == 2:
                try:
                    u0, u1 = gmsh.model.getParametrizationBounds(2, abs(_t))
                    pts.append(gmsh.model.getValue(2, abs(_t), [(u0[0] + u1[0]) / 2.0, (u0[1] + u1[1]) / 2.0]))
                except Exception:
                    pass
    return pts

def _round_entity_in_radius(dim_e, tag, spec, max_r, tol_v):
    if spec.get('axial_bounds') is not None:
        bb = gmsh.model.getBoundingBox(dim_e, tag)
        ax = spec['axis']
        ax_lo, ax_hi = spec['axial_bounds']
        if bb[ax] < ax_lo - tol_v or bb[ax + 3] > ax_hi + tol_v:
            return False
    pts = _round_entity_sample_points(dim_e, tag)
    if not pts:
        return False
    return all(_round_point_radius(p, spec) <= max_r + tol_v for p in pts)

round_specs = _resolve_round_specs(params, domain_bounds, is_2d, dropped_axis, bt, tol)
for _i, _spec in enumerate(round_specs):
    if _spec is not None and _spec['kind'] == 'cylinder' and not is_2d and _spec['axis'] is not None:
        _spec['axial_bounds'] = (domain_boxes[_i][0][_spec['axis']], domain_boxes[_i][1][_spec['axis']])
any_round = any(spec is not None for spec in round_specs)
for _i, _spec in enumerate(round_specs):
    if _spec is None:
        continue
    _pmin = map_2d(part_min) if is_2d else part_min
    _pmax = map_2d(part_max) if is_2d else part_max
    _out = [_k for _k in _spec['cross'] if _spec['center'][_k] - _spec['radius'] < _pmin[_k] - tol or _spec['center'][_k] + _spec['radius'] > _pmax[_k] + tol]
    if _out:
        print('CRITICAL WARNING: round MD region {} exceeds the FE part along {}; the bridge partly falls outside the FE domain.'.format(_i + 1, ['xyz'[_k] for _k in _out]))

def burrito_cross_axes():
    axial_axis = pbc_dir - 1
    return axial_axis, [i for i in range(3) if i != axial_axis]

def burrito_cross_to_global(u, v, axial):
    axial_axis, cross_axes = burrito_cross_axes()
    c = [0.0, 0.0, 0.0]
    c[cross_axes[0]] = u
    c[cross_axes[1]] = v
    c[axial_axis] = axial
    return c

def global_to_burrito_cross(c):
    _, cross_axes = burrito_cross_axes()
    return c[cross_axes[0]], c[cross_axes[1]]

def burrito_local_from_global(c):
    axial_axis = pbc_dir - 1
    if axial_axis == 2:
        return [c[0], c[1], c[2]]
    if axial_axis == 1:
        return [c[0], -c[2], c[1]]
    return [-c[2], c[1], c[0]]

def rotate_burrito_local_geometry():
    if not burrito_structured_3d:
        return
    axial_axis = pbc_dir - 1
    if axial_axis == 2:
        return
    all_entities = gmsh.model.getEntities()
    if axial_axis == 1:
        occ.rotate(all_entities, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, -math.pi / 2.0)
    else:
        occ.rotate(all_entities, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, math.pi / 2.0)
    occ.synchronize()

if burrito_radius:
    _, cross_axes = burrito_cross_axes()
    center_cross = [mean_center[a] for a in cross_axes]
    worst, worst_dom = 0.0, 0
    for index, (box_min, box_max, _, _) in enumerate(domain_boxes):
        corners = [()]
        for a in cross_axes:
            corners = [c + (v,) for c in corners for v in (box_min[a], box_max[a])]
        for corner in corners:
            r = math.sqrt(sum((corner[k] - center_cross[k]) ** 2 for k in range(len(cross_axes))))
            if r > worst:
                worst, worst_dom = r, index + 1
    if worst > burrito_radius + tol:
        print('CRITICAL WARNING: circular FE radius {:g} does not enclose MD domain {} (needs at least {:.3f} about the FE center); part of that domain and its bridge falls outside the FE part.'.format(burrito_radius, worst_dom, worst))
if _file_mode:
    _mb = params['fe_model_bbox']
    for _di, (_bmin, _bmax, _, _) in enumerate(domain_boxes):
        for _a in range(3):
            if _a == _thin_axis:
                continue
            if _bmin[_a] < _mb[_a] - tol or _bmax[_a] > _mb[_a + 3] + tol:
                print('CRITICAL WARNING: MD domain {} extends outside the FE model in {} (model spans {:.3f}..{:.3f}); part of that domain and its bridge falls outside the FE part.'.format(_di + 1, 'xyz'[_a], _mb[_a], _mb[_a + 3]))
                break

# ==============================================================================
# OpenCASCADE Geometry
# ==============================================================================
def _split_connected_groups(dim_e, tags):
    tags = list(dict.fromkeys(tags))
    if len(tags) < 2:
        return [tags] if tags else []
    bnd = {}
    for _t in tags:
        try:
            bnd[_t] = set(c[1] for c in gmsh.model.getBoundary([(dim_e, _t)], combined=False, oriented=False))
        except Exception:
            bnd[_t] = set()
    _parent = {t: t for t in tags}
    def _find(a):
        while _parent[a] != a:
            _parent[a] = _parent[_parent[a]]
            a = _parent[a]
        return a
    for _i, _a in enumerate(tags):
        for _b in tags[_i + 1:]:
            if bnd[_a] & bnd[_b]:
                _ra, _rb = _find(_a), _find(_b)
                if _ra != _rb:
                    _parent[_ra] = _rb
    _groups = {}
    for _t in tags:
        _groups.setdefault(_find(_t), []).append(_t)
    return [sorted(_g) for _g in sorted(_groups.values(), key=lambda _g: gmsh.model.getBoundingBox(dim_e, _g[0])[:3])]
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
dim = 2 if is_2d else 3
burrito_structured_3d = bool(burrito_radius and not is_2d)

def make_box(cmin, cmax):
    if is_2d:
        m_min, m_max = map_2d(cmin), map_2d(cmax)
        return occ.addRectangle(m_min[0], m_min[1], 0, m_max[0]-m_min[0], m_max[1]-m_min[1])
    return occ.addBox(cmin[0], cmin[1], cmin[2], cmax[0]-cmin[0], cmax[1]-cmin[1], cmax[2]-cmin[2])

print("\nBuilding OpenCASCADE Constructive Solid Geometry...")
fracture_regions = []
def _add_fracture_box(lo, hi):
    if not any(all(abs(a - b) <= tol for a, b in zip(lo + hi, elo + ehi)) for elo, ehi in fracture_regions):
        fracture_regions.append((lo, hi))
fracture_domains = params.get('md_fracture_domains') or ([params] if (any(w is not None for w in params.get('cut_width', [None]*3)) or params.get('notch_width') is not None) else [])
for index, fracture in enumerate(fracture_domains):
    margin = params['default_mesh_size'] * 10
    cuts = [(i, w, (fracture.get('cut_shift', [None]*3)[i] or 0))
            for i, w in enumerate(fracture.get('cut_width', [None]*3))
            if w is not None and not (is_2d and i == dropped_axis)]
    if cuts:
        lower = [part_min[k]-margin for k in range(3)]
        upper = [part_max[k]+margin for k in range(3)]
        for i, width, shift in cuts:
            center = (part_min[i]+part_max[i])/2 + shift
            lower[i], upper[i] = center-max(abs(width), tol)/2, center+max(abs(width), tol)/2
        _add_fracture_box(lower, upper)
    width = fracture.get('notch_width')
    if width is not None:
        normal, plane = fracture['notch_normal']-1, abs(fracture['notch_plane'])-1
        if normal == plane: raise ValueError('Notch normal and plane axes must differ.')
        if is_2d and (normal == dropped_axis or plane == dropped_axis): continue
        lower = [part_min[k]-margin for k in range(3)]
        upper = [part_max[k]+margin for k in range(3)]
        center = (part_min[normal]+part_max[normal])/2 + (fracture.get('notch_shift') or 0)
        lower[normal], upper[normal] = center-max(abs(width), tol)/2, center+max(abs(width), tol)/2
        positive = fracture['notch_plane'] > 0
        surface = part_max[plane] if positive else part_min[plane]
        depth = fracture.get('notch_depth')
        if depth is None:
            box = domain_bounds[index] if index < len(domain_bounds) else bounds
            depth = abs(surface - (box[axes[plane]+'lo']+box[axes[plane]+'hi'])/2)
        if positive: lower[plane] = surface-abs(depth)
        else: upper[plane] = surface+abs(depth)
        _add_fracture_box(lower, upper)
sectioning = str(params.get('sectioning', 'auto')).lower()
if sectioning == 'auto':
    sectioning = 'csg' if fe_element_shape == 'tet' else 'datum'
    print("  Sectioning set to 'auto': resolved to '{}' based on element shape '{}'".format(sectioning, fe_element_shape))
if any_round and sectioning != 'csg':
    print("  INFO: round MD regions need localized CSG sectioning; overriding sectioning='{}'.".format(sectioning))
    sectioning = 'csg'

if _file_mode:
    print("  Importing CAD FE model(s); skipping generated geometry.")
    _model_files = [params['fe_model_file']] if isinstance(params['fe_model_file'], _string_types) else list(params['fe_model_file'])
    v_fe_list = []
    for _f in _model_files:
        v_fe_list.extend(occ.importShapes(os.path.abspath(_f)))
    if not v_fe_list:
        raise ValueError('FE model file(s) contain no importable geometry.')
    occ.synchronize()
    _idims = set(d for d, t in v_fe_list)
    _box = params['fe_model_bbox']
    _bt = max(float(params.get('tol', 1e-6)), 1e-9)
    _box_thin = next((k for k in range(3) if _box[k + 3] - _box[k] <= _bt), None)
    if is_2d:
        if _idims != set([2]) or _box_thin is None:
            raise ValueError('Planar FE model must contain 2D faces; found entity dimensions {}.'.format(sorted(_idims)))
    elif _box_thin is not None and params.get('fe_model_extrude_axis') is None:
        if _idims != set([2]):
            raise ValueError('Planar FE model must contain 2D faces for extrusion; found entity dimensions {}.'.format(sorted(_idims)))
    elif _idims != set([3]):
        raise ValueError('Volumetric FE model must contain 3D solids; found entity dimensions {}. Provide a solid CAD model.'.format(sorted(_idims)))
    if _thin_axis is not None and not is_2d and params.get('fe_model_extrude_axis') is None:
        _tfaces = [t for d, t in v_fe_list]
        _planes = [(gmsh.model.getBoundingBox(2, t)[_thin_axis] + gmsh.model.getBoundingBox(2, t)[_thin_axis + 3]) / 2.0 for t in _tfaces]
        if max(_planes) - min(_planes) > tol:
            raise ValueError('Planar FE model faces must lie in one plane for extrusion.')
        _delta = [0.0, 0.0, 0.0]
        _delta[_thin_axis] = pad_min[_thin_axis] - _planes[0]
        if abs(_delta[_thin_axis]) > 0:
            occ.translate([(2, t) for t in _tfaces], _delta[0], _delta[1], _delta[2])
            occ.synchronize()
        _evec = [0.0, 0.0, 0.0]
        _evec[_thin_axis] = pad_max[_thin_axis] - pad_min[_thin_axis]
        v_fe_list = []
        for _t in _tfaces:
            v_fe_list.extend([e for e in occ.extrude([(2, _t)], _evec[0], _evec[1], _evec[2]) if e[0] == 3])
        if not v_fe_list:
            raise ValueError('FE model extrusion produced no 3D volumes.')
elif burrito_radius and not is_2d:
    ax_c = pbc_dir - 1
    start_pt = list(mean_center)
    start_pt[ax_c] = pad_min[ax_c]
    v_fe = occ.addCylinder(start_pt[0], start_pt[1], start_pt[2],
                           pad_max[ax_c]-pad_min[ax_c] if ax_c==0 else 0,
                           pad_max[ax_c]-pad_min[ax_c] if ax_c==1 else 0,
                           pad_max[ax_c]-pad_min[ax_c] if ax_c==2 else 0,
                           burrito_radius)
    v_fe_list = [(3, v_fe)]
else:
    if is_2d and burrito_radius:
        v_fe = occ.addDisk(map_2d(mean_center)[0], map_2d(mean_center)[1], 0, burrito_radius, burrito_radius)
    else:
        v_fe = make_box(pad_min, pad_max)
    v_fe_list = [(dim, v_fe)]

plane_merge = tol
if sectioning == 'csg':
    print("  Using Localized CSG Sectioning (no infinite datum planes).")
    cut_w, cut_s = params.get('cut_width', [None]*3), params.get('cut_shift', [None]*3)
    notch_width = params.get('notch_width')
    m = params['default_mesh_size'] * 10
    
    vols_to_fragment = list(v_fe_list)
    
    def add_intersected_box(bmin, bmax):
        copies = occ.copy(v_fe_list)
        box = make_box(bmin, bmax)
        out, _ = occ.intersect(copies, [(dim, box)])
        if out: vols_to_fragment.extend(out)
        
    def _round_tool(spec, radius, box_min, box_max):
        c = spec['center']
        if spec['kind'] == 'sphere':
            return occ.addSphere(c[0], c[1], c[2], radius)
        if is_2d:
            return occ.addDisk(c[0], c[1], 0.0, radius, radius)
        axis = spec['axis']
        start = list(c)
        start[axis] = box_min[axis]
        vec = [0.0, 0.0, 0.0]
        vec[axis] = box_max[axis] - box_min[axis]
        return occ.addCylinder(start[0], start[1], start[2], vec[0], vec[1], vec[2], radius)

    def add_intersected_tool(tool_tag):
        copies = occ.copy(v_fe_list)
        out, _ = occ.intersect(copies, [(dim, tool_tag)])
        if out: vols_to_fragment.extend(out)

    _pad_is_part = all(abs(pad_min[i] - part_min[i]) <= tol and abs(pad_max[i] - part_max[i]) <= tol for i in (kept_axes if is_2d else range(3)))
    if not (any_round and _pad_is_part):  # avoid duplicating the part volume; round tools need exact faces
        add_intersected_box(part_min, part_max)
    for _idx, (box_min, box_max, core_min, core_max) in enumerate(domain_boxes):
        _spec = round_specs[_idx]
        if _spec is not None:
            if params.get('full_elem_bridge', True):
                add_intersected_tool(_round_tool(_spec, _spec['radius'], box_min, box_max))
            add_intersected_tool(_round_tool(_spec, _spec['radius'] - bt, box_min, box_max))
            continue
        if params.get('full_elem_bridge', True): add_intersected_box(box_min, box_max)
        add_intersected_box(core_min, core_max)
    occ.synchronize()
    cut_vols = [(dim, make_box(lower, upper)) for lower, upper in fracture_regions]
    fracture_tools = []
    for cv in cut_vols:
        copies = occ.copy(v_fe_list)
        out, _ = occ.intersect(copies, [cv])
        if out: fracture_tools.extend(out)

    occ.fragment(v_fe_list, vols_to_fragment[len(v_fe_list):])
    occ.synchronize()
    if fracture_tools:
        # Fragment the void region separately so thin boxes overlapping round shells stay intact
        _ft_set = set(fracture_tools)
        _base_ents = [e for e in gmsh.model.getEntities(dim) if e not in _ft_set]
        occ.fragment(_base_ents, fracture_tools)
        occ.synchronize()
    
    # --- Inject Generic Boundary Constraints Partitions for CSG ---
    boundary_features = params.get('boundary_features', [])
    local_boundary_entities = []
    
    if fe_element_shape == 'tet':
        for bf in boundary_features:
            b_type = bf.get('type', '')
            boun_name = bf['boundary'].lower()
            ax_dict = {'x': 0, 'y': 1, 'z': 2}
            boun_ax_char = next((ax for ax in ['x', 'y', 'z'] if ax in boun_name), None)
            if not boun_ax_char: continue
            
            boun_ax_idx = ax_dict[boun_ax_char]
            # Per-axis parent side (mixed names like EDGE_xlo_yhi need each axis separately)
            _side = lambda _ax: part_max[ax_dict[_ax]] if '{}hi'.format(_ax) in boun_name else part_min[ax_dict[_ax]]
            boun_coord = _side(boun_ax_char)
            parent_fixed = dict((_ax, _side(_ax)) for _ax in ['x', 'y', 'z'] if _ax in boun_name)
            parent_is_edge_vert = boun_name.startswith('edge_') or boun_name.startswith('vert_')
            
            if is_2d:
                ax_perp_idx = next(idx for idx in kept_axes if idx != boun_ax_idx)
                if b_type == 'point':
                    c = list(bf['coords'])
                    for _ax, _v in parent_fixed.items(): c[ax_dict[_ax]] = _v
                    p = occ.addPoint(*(map_2d(c)))
                    local_boundary_entities.append((0, p))
                elif b_type == 'line':
                    ax_perp = bf['perpendicular_to'].lower()
                    val = bf['coord']
                    if ax_perp not in parent_fixed:
                        c = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                        c[ax_dict[ax_perp]] = val
                        p = occ.addPoint(*(map_2d(c)))
                        local_boundary_entities.append((0, p))
                elif b_type == 'strip':
                    if axes[ax_perp_idx] not in parent_fixed:
                        for val in bf['bounds']:
                            c = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                            c[ax_perp_idx] = val
                            p = occ.addPoint(*(map_2d(c)))
                            local_boundary_entities.append((0, p))
                elif b_type == 'patch':
                    if axes[ax_perp_idx] not in parent_fixed:
                        c_coords = bf['center']
                        ax_perp = axes[ax_perp_idx]
                        if 'size' in bf:
                            w = bf['size'][ax_perp_idx]
                        else:
                            w = bf['width_' + ax_perp]
                        c_val = c_coords[ax_perp_idx]
                        for val in [c_val - w/2.0, c_val + w/2.0]:
                            c = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                            c[ax_perp_idx] = val
                            p = occ.addPoint(*(map_2d(c)))
                            local_boundary_entities.append((0, p))
            else:
                if b_type == 'point':
                    c = list(bf['coords'])
                    for _ax, _v in parent_fixed.items(): c[ax_dict[_ax]] = _v
                    p = occ.addPoint(c[0], c[1], c[2])
                    local_boundary_entities.append((0, p))
                elif b_type == 'line':
                    ax_perp = bf['perpendicular_to'].lower()
                    val = bf['coord']
                    ax_perp_idx = ax_dict[ax_perp]
                    if parent_is_edge_vert:
                        if ax_perp not in parent_fixed:
                            pt = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                            pt[ax_perp_idx] = val
                            local_boundary_entities.append((0, occ.addPoint(*pt)))
                    else:
                        ax_par_idx = next(i for i in range(3) if i != boun_ax_idx and i != ax_perp_idx)
                        
                        pt1 = [0.0, 0.0, 0.0]; pt2 = [0.0, 0.0, 0.0]
                        pt1[boun_ax_idx] = boun_coord; pt2[boun_ax_idx] = boun_coord
                        pt1[ax_perp_idx] = val; pt2[ax_perp_idx] = val
                        pt1[ax_par_idx] = part_min[ax_par_idx] - 100.0; pt2[ax_par_idx] = part_max[ax_par_idx] + 100.0
                        
                        p1 = occ.addPoint(*pt1); p2 = occ.addPoint(*pt2)
                        l = occ.addLine(p1, p2)
                        local_boundary_entities.append((1, l))
                elif b_type == 'strip':
                    ax_par = bf['parallel_to'].lower()
                    ax_par_idx = ax_dict[ax_par]
                    _perp_cands = [ax for ax in ['x', 'y', 'z'] if ax != ax_par and ax not in boun_name]
                    if parent_is_edge_vert:
                        if _perp_cands and _perp_cands[0] not in parent_fixed:
                            for val in bf['bounds']:
                                pt = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                                pt[ax_dict[_perp_cands[0]]] = val
                                local_boundary_entities.append((0, occ.addPoint(*pt)))
                        elif not _perp_cands and ax_par not in parent_fixed:
                            for val in bf['bounds']:
                                pt = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                                pt[ax_par_idx] = val
                                local_boundary_entities.append((0, occ.addPoint(*pt)))
                    elif _perp_cands:
                        ax_perp = _perp_cands[0]
                        ax_perp_idx = ax_dict[ax_perp]
                        
                        for val in bf['bounds']:
                            pt1 = [0.0, 0.0, 0.0]; pt2 = [0.0, 0.0, 0.0]
                            pt1[boun_ax_idx] = boun_coord; pt2[boun_ax_idx] = boun_coord
                            pt1[ax_perp_idx] = val; pt2[ax_perp_idx] = val
                            pt1[ax_par_idx] = part_min[ax_par_idx] - 100.0; pt2[ax_par_idx] = part_max[ax_par_idx] + 100.0
                            p1 = occ.addPoint(*pt1); p2 = occ.addPoint(*pt2)
                            l = occ.addLine(p1, p2)
                            local_boundary_entities.append((1, l))
                elif b_type == 'patch':
                    c_coords = bf['center']
                    s = bf.get('size')
                    if parent_is_edge_vert:
                        _free = [ax for ax in ['x', 'y', 'z'] if ax not in boun_name]
                        if len(_free) == 1:
                            _fi = ax_dict[_free[0]]
                            _w = s[_fi] if s is not None and _fi < len(s) else bf.get('width_' + _free[0], 0.0)
                            if _w and _w > 0:
                                for val in [c_coords[_fi] - _w/2.0, c_coords[_fi] + _w/2.0]:
                                    pt = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                                    pt[_fi] = val
                                    local_boundary_entities.append((0, occ.addPoint(*pt)))
                        pts_plane = []
                        s = None
                    else:
                        pts_plane = []
                        for ax_char in ['x', 'y', 'z']:
                            if ax_char not in boun_name:
                                ax_idx = ax_dict[ax_char]
                                c_val = c_coords[ax_idx]
                                if s is not None and ax_idx < len(s):
                                    w = s[ax_idx]
                                else:
                                    w = bf['width_' + ax_char]
                                pts_plane.append([c_val - w/2.0, c_val + w/2.0])
                    
                    if pts_plane:
                        ax_non_boun = [ax for ax in ['x', 'y', 'z'] if ax not in boun_name]
                        idx1, idx2 = ax_dict[ax_non_boun[0]], ax_dict[ax_non_boun[1]]
                        
                        pts = []
                        for val1 in pts_plane[0]:
                            for val2 in pts_plane[1]:
                                pt = [0.0, 0.0, 0.0]
                                pt[boun_ax_idx] = boun_coord
                                pt[idx1] = val1
                                pt[idx2] = val2
                                pts.append(occ.addPoint(*pt))
                        
                        pts[2], pts[3] = pts[3], pts[2]
                        for j in range(4):
                            l = occ.addLine(pts[j], pts[(j+1)%4])
                            local_boundary_entities.append((1, l))
        
        print(f"  Partitioning CSG with {len(local_boundary_entities)} local boundary entities...")
        if local_boundary_entities:
            occ.synchronize()
            all_vols = gmsh.model.getEntities(dim)
            if dim > 1:
                all_vols += gmsh.model.getEntities(dim - 1)
                if dim > 2:
                    all_vols += gmsh.model.getEntities(dim - 2)
            occ.fragment(all_vols, local_boundary_entities)
            occ.synchronize()


else:
    print("  Using Global Datum Plane Sectioning (grid slicing).")
    cut_w, cut_s = params.get('cut_width', [None]*3), params.get('cut_shift', [None]*3)
    notch_width = params.get('notch_width')
    n_thick = n_norm = n_plane = n_shift = n_depth = 0
    pc = [set(), set(), set()]
    for box_min, box_max, core_min, core_max in domain_boxes:
        for i in range(3):
            if core_min[i] > pad_min[i] + tol: pc[i].add(core_min[i])
            if core_max[i] < pad_max[i] - tol: pc[i].add(core_max[i])
            if params.get('full_elem_bridge', True):
                if box_min[i] > pad_min[i] + tol: pc[i].add(box_min[i])
                if box_max[i] < pad_max[i] - tol: pc[i].add(box_max[i])
    for i in range(3):
        if part_min[i] > pad_min[i] + tol: pc[i].add(part_min[i])
        if part_max[i] < pad_max[i] - tol: pc[i].add(part_max[i])
    for lower, upper in fracture_regions:
        for i in range(3):
            for coord in (lower[i], upper[i]):
                if pad_min[i] + tol < coord < pad_max[i] - tol: pc[i].add(coord)

    plane_merge = max(tol * 10.0, 0.05 * params['default_mesh_size'])  # merge nearly coincident planes of neighbouring boxes to avoid slivers
    for i in range(3):
        fixed = {c for lower, upper in fracture_regions for c in (lower[i], upper[i])}
        coords = sorted(pc[i] - fixed)
        merged, group = [], []
        for c in coords:
            if group and c - group[-1] > plane_merge:
                merged.append(sum(group) / len(group))
                group = []
            group.append(c)
        if group: merged.append(sum(group) / len(group))
        pc[i] = set(merged) | (pc[i] & fixed)
        if len(pc[i]) < len(coords) + len(pc[i] & fixed):
            print('  Snapped nearly coincident section planes on axis {} (tolerance {}).'.format('xyz'[i], plane_merge))

    # --- Inject Generic Boundary Constraints Partitions ---
    boundary_features = params.get('boundary_features',[])
    local_boundary_entities = []
    
    for bf in boundary_features:
        b_type = bf.get('type', '')
        boun_name = bf['boundary'].lower()
        
        if fe_element_shape == 'tet':
            # Face-local (3D) or edge-local (2D) partitioning using 0D/1D OCC entities exactly ON the boundary
            ax_dict = {'x': 0, 'y': 1, 'z': 2}
            boun_name = bf['boundary'].lower()
            boun_ax_char = next((ax for ax in ['x', 'y', 'z'] if ax in boun_name), None)
            if not boun_ax_char: continue
            
            boun_ax_idx = ax_dict[boun_ax_char]
            # Per-axis parent side (mixed names like EDGE_xlo_yhi need each axis separately)
            _side = lambda _ax: part_max[ax_dict[_ax]] if '{}hi'.format(_ax) in boun_name else part_min[ax_dict[_ax]]
            boun_coord = _side(boun_ax_char)
            parent_fixed = dict((_ax, _side(_ax)) for _ax in ['x', 'y', 'z'] if _ax in boun_name)
            parent_is_edge_vert = boun_name.startswith('edge_') or boun_name.startswith('vert_')
            
            if is_2d:
                ax_perp_idx = next(idx for idx in kept_axes if idx != boun_ax_idx)
                if b_type == 'point':
                    c = list(bf['coords'])
                    for _ax, _v in parent_fixed.items(): c[ax_dict[_ax]] = _v
                    p = occ.addPoint(*(map_2d(c)))
                    local_boundary_entities.append((0, p))
                elif b_type == 'line':
                    ax_perp = bf['perpendicular_to'].lower()
                    val = bf['coord']
                    if ax_perp not in parent_fixed:
                        c = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                        c[ax_dict[ax_perp]] = val
                        p = occ.addPoint(*(map_2d(c)))
                        local_boundary_entities.append((0, p))
                elif b_type == 'strip':
                    if axes[ax_perp_idx] not in parent_fixed:
                        for val in bf['bounds']:
                            c = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                            c[ax_perp_idx] = val
                            p = occ.addPoint(*(map_2d(c)))
                            local_boundary_entities.append((0, p))
                elif b_type == 'patch':
                    if axes[ax_perp_idx] not in parent_fixed:
                        c_coords = bf['center']
                        ax_perp = axes[ax_perp_idx]
                        if 'size' in bf:
                            w = bf['size'][ax_perp_idx]
                        else:
                            w = bf['width_' + ax_perp]
                        c_val = c_coords[ax_perp_idx]
                        for val in [c_val - w/2.0, c_val + w/2.0]:
                            c = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                            c[ax_perp_idx] = val
                            p = occ.addPoint(*(map_2d(c)))
                            local_boundary_entities.append((0, p))
            else:
                if b_type == 'point':
                    c = list(bf['coords'])
                    for _ax, _v in parent_fixed.items(): c[ax_dict[_ax]] = _v
                    p = occ.addPoint(c[0], c[1], c[2])
                    local_boundary_entities.append((0, p))
                elif b_type == 'line':
                    ax_perp = bf['perpendicular_to'].lower()
                    val = bf['coord']
                    ax_perp_idx = ax_dict[ax_perp]
                    if parent_is_edge_vert:
                        if ax_perp not in parent_fixed:
                            pt = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                            pt[ax_perp_idx] = val
                            local_boundary_entities.append((0, occ.addPoint(*pt)))
                    else:
                        ax_par_idx = next(i for i in range(3) if i != boun_ax_idx and i != ax_perp_idx)
                        
                        pt1 = [0.0, 0.0, 0.0]; pt2 = [0.0, 0.0, 0.0]
                        pt1[boun_ax_idx] = boun_coord; pt2[boun_ax_idx] = boun_coord
                        pt1[ax_perp_idx] = val; pt2[ax_perp_idx] = val
                        pt1[ax_par_idx] = part_min[ax_par_idx] - 100.0; pt2[ax_par_idx] = part_max[ax_par_idx] + 100.0
                        
                        p1 = occ.addPoint(*pt1); p2 = occ.addPoint(*pt2)
                        l = occ.addLine(p1, p2)
                        local_boundary_entities.append((1, l))
                elif b_type == 'strip':
                    ax_par = bf['parallel_to'].lower()
                    ax_par_idx = ax_dict[ax_par]
                    _perp_cands = [ax for ax in ['x', 'y', 'z'] if ax != ax_par and ax not in boun_name]
                    if parent_is_edge_vert:
                        if _perp_cands and _perp_cands[0] not in parent_fixed:
                            for val in bf['bounds']:
                                pt = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                                pt[ax_dict[_perp_cands[0]]] = val
                                local_boundary_entities.append((0, occ.addPoint(*pt)))
                        elif not _perp_cands and ax_par not in parent_fixed:
                            for val in bf['bounds']:
                                pt = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                                pt[ax_par_idx] = val
                                local_boundary_entities.append((0, occ.addPoint(*pt)))
                    elif _perp_cands:
                        ax_perp_idx = ax_dict[_perp_cands[0]]
                        
                        for val in bf['bounds']:
                            pt1 = [0.0, 0.0, 0.0]; pt2 = [0.0, 0.0, 0.0]
                            pt1[boun_ax_idx] = boun_coord; pt2[boun_ax_idx] = boun_coord
                            pt1[ax_perp_idx] = val; pt2[ax_perp_idx] = val
                            pt1[ax_par_idx] = part_min[ax_par_idx] - 100.0; pt2[ax_par_idx] = part_max[ax_par_idx] + 100.0
                            p1 = occ.addPoint(*pt1); p2 = occ.addPoint(*pt2)
                            l = occ.addLine(p1, p2)
                            local_boundary_entities.append((1, l))
                elif b_type == 'patch':
                    c = bf['center']
                    s = list(bf.get('size', [0.0, 0.0, 0.0]))
                    if 'size' not in bf:
                        for ax in ['x', 'y', 'z']:
                            if 'width_' + ax in bf: s[ax_dict[ax]] = bf['width_' + ax]
                    if parent_is_edge_vert:
                        _free = [ax for ax in ['x', 'y', 'z'] if ax not in boun_name]
                        if len(_free) == 1:
                            _fi = ax_dict[_free[0]]
                            if _fi < len(s) and s[_fi] and s[_fi] > 0:
                                for val in [c[_fi] - s[_fi]/2.0, c[_fi] + s[_fi]/2.0]:
                                    pt = [parent_fixed.get(_ax, 0.0) for _ax in ['x', 'y', 'z']]
                                    pt[_fi] = val
                                    local_boundary_entities.append((0, occ.addPoint(*pt)))
                        s = [0.0, 0.0, 0.0]
                    
                    if not parent_is_edge_vert:
                        ax_par1, ax_par2 = [i for i in range(3) if i != boun_ax_idx]
                        min1, max1 = c[ax_par1] - s[ax_par1]/2.0, c[ax_par1] + s[ax_par1]/2.0
                        min2, max2 = c[ax_par2] - s[ax_par2]/2.0, c[ax_par2] + s[ax_par2]/2.0
                        
                        def make_pt(v1, v2):
                            pt = [0.0, 0.0, 0.0]; pt[boun_ax_idx] = boun_coord
                            pt[ax_par1] = v1; pt[ax_par2] = v2
                            return occ.addPoint(*pt)
                        
                        pts = [make_pt(min1, min2), make_pt(max1, min2), make_pt(max1, max2), make_pt(min1, max2)]
                        for j in range(4):
                            l = occ.addLine(pts[j], pts[(j+1)%4])
                            local_boundary_entities.append((1, l))
        else:
            if b_type == 'point':
                c = bf['coords']
                for i, ax_char in enumerate(['x', 'y', 'z']):
                    if ax_char not in boun_name: pc[i].add(c[i])
            elif b_type == 'line':
                ax_perp = bf['perpendicular_to'].lower()
                if ax_perp in ['x', 'y', 'z']: pc[['x', 'y', 'z'].index(ax_perp)].add(bf['coord'])
            elif b_type == 'strip':
                ax_par = bf['parallel_to'].lower()
                boun_name = bf['boundary'].lower()
                _perp_cands = [ax for ax in ['x', 'y', 'z'] if ax != ax_par and ax not in boun_name]
                _ip = [ax for ax in [['x', 'y', 'z'][i] for i in kept_axes] if ax not in boun_name] if is_2d else []
                ax_use = _ip[0] if _ip else (_perp_cands or [ax_par])[0]
                pc[['x', 'y', 'z'].index(ax_use)].update(bf['bounds'])
            elif b_type == 'patch':
                c_coords = bf['center']
                if 'size' in bf:
                    s = bf['size']
                    for ax_idx, ax_char in enumerate(['x', 'y', 'z']):
                        if ax_char not in boun_name and ax_idx < len(s) and s[ax_idx] > 0:
                            pc[ax_idx].update([c_coords[ax_idx] - s[ax_idx]/2.0, c_coords[ax_idx] + s[ax_idx]/2.0])
                else:
                    for ax in ['x', 'y', 'z']:
                        width_key = 'width_' + ax
                        if width_key in bf:
                            w = bf[width_key]
                            c_val = c_coords[['x', 'y', 'z'].index(ax)]
                            pc[['x', 'y', 'z'].index(ax)].update([c_val - w/2.0, c_val + w/2.0])

    m = params['default_mesh_size'] * 10  # large margin ensures cutters fully span geometry
    plane_entities = []
    for axis in range(3):
        if is_2d and axis == dropped_axis: continue
        for coord in sorted(pc[axis]):
            if is_2d:
                coords_2d = [[0.0, 0.0], [0.0, 0.0]]
                ref_axis = kept_axes.index(axis)  # 0 or 1 in 2D space
                other_ref = 1 - ref_axis
                coords_2d[0][ref_axis] = coord; coords_2d[0][other_ref] = pad_min[kept_axes[other_ref]] - m
                coords_2d[1][ref_axis] = coord; coords_2d[1][other_ref] = pad_max[kept_axes[other_ref]] + m
                p1 = occ.addPoint(coords_2d[0][0], coords_2d[0][1], 0)
                p2 = occ.addPoint(coords_2d[1][0], coords_2d[1][1], 0)
                plane_entities.append((1, occ.addLine(p1, p2)))
            else:
                if axis == 0:
                    pts = [occ.addPoint(coord, pad_min[1]-m, pad_min[2]-m), occ.addPoint(coord, pad_max[1]+m, pad_min[2]-m),
                           occ.addPoint(coord, pad_max[1]+m, pad_max[2]+m), occ.addPoint(coord, pad_min[1]-m, pad_max[2]+m)]
                elif axis == 1:
                    pts = [occ.addPoint(pad_min[0]-m, coord, pad_min[2]-m), occ.addPoint(pad_max[0]+m, coord, pad_min[2]-m),
                           occ.addPoint(pad_max[0]+m, coord, pad_max[2]+m), occ.addPoint(pad_min[0]-m, coord, pad_max[2]+m)]
                else:
                    pts = [occ.addPoint(pad_min[0]-m, pad_min[1]-m, coord), occ.addPoint(pad_max[0]+m, pad_min[1]-m, coord),
                           occ.addPoint(pad_max[0]+m, pad_max[1]+m, coord), occ.addPoint(pad_min[0]-m, pad_max[1]+m, coord)]
                lines = [occ.addLine(pts[j], pts[(j+1)%4]) for j in range(4)]
                wire = occ.addCurveLoop(lines)
                plane_entities.append((2, occ.addPlaneSurface([wire])))

    print(f"  Partitioning with {len(plane_entities)} datum planes and {len(local_boundary_entities)} local entities...")
    if plane_entities or local_boundary_entities:
        occ.synchronize()
        all_vols = gmsh.model.getEntities(dim)
        if dim > 1 and fe_element_shape == 'tet':
            all_vols += gmsh.model.getEntities(dim - 1)
            if dim > 2:
                all_vols += gmsh.model.getEntities(dim - 2)
        occ.fragment(all_vols, plane_entities + local_boundary_entities)
    occ.synchronize()

# ==============================================================================
# Set Classification & Void Removal
# ==============================================================================
print("Classifying resulting volumes into Physical Groups...")
groups = {'FE': [], 'BD': [], 'MD':[], 'PAD':[], 'EMPTY':[]}
cls_tol = max(tol, plane_merge)  # merged section planes may sit just outside a box
# Exact void test by mass for fragments whose loose OCCT bbox overlaps a void box
_empty_mass_tags = set()
if fracture_regions:
    _void_tools = [(dim, make_box(lower, upper)) for lower, upper in fracture_regions]
    occ.synchronize()
    if len(_void_tools) > 1:
        _fused, _ = occ.fuse([_void_tools[0]], _void_tools[1:])
        occ.synchronize()
        _void_tools = list(_fused)
    _kept_i = kept_axes if is_2d else range(3)
    for _ent in gmsh.model.getEntities(dim):
        _bb = gmsh.model.getBoundingBox(_ent[0], _ent[1])
        _ebmin = list(map_3d(_bb[0], _bb[1])) if is_2d else list(_bb[:3])
        _ebmax = list(map_3d(_bb[3], _bb[4])) if is_2d else list(_bb[3:])
        if any(all(_ebmin[k] >= lo[k] - tol and _ebmax[k] <= hi[k] + tol for k in _kept_i) for lo, hi in fracture_regions):
            _empty_mass_tags.add(_ent[1])
            continue
        if not any(all(_ebmax[k] >= lo[k] - tol and _ebmin[k] <= hi[k] + tol for k in _kept_i) for lo, hi in fracture_regions):
            continue
        _m = occ.getMass(_ent[0], _ent[1])
        if _m <= 0:
            continue
        _cp = occ.copy([_ent])
        _inter, _ = occ.intersect(_cp, _void_tools, removeTool=False)
        occ.synchronize()
        _mi = sum(occ.getMass(e[0], e[1]) for e in _inter)
        if _inter:
            occ.remove(_inter, recursive=True)
        occ.synchronize()
        if abs(_mi - _m) <= max(1e-5 * abs(_m), 1e-9):
            _empty_mass_tags.add(_ent[1])
    occ.remove(_void_tools, recursive=True)
    occ.synchronize()

for entity in gmsh.model.getEntities(dim):
    tag = entity[1]
    # Use bounding box for robust classification of CSG fragments
    bb = gmsh.model.getBoundingBox(dim, tag)
    bmin_raw, bmax_raw = [bb[0], bb[1], bb[2]], [bb[3], bb[4], bb[5]]

    def is_contained(rmin, rmax, pad=None):
        """Check if entity bounding box is fully within [rmin, rmax] (with tolerance)."""
        pad = tol if pad is None else pad
        ebmin = list(map_3d(bmin_raw[0], bmin_raw[1])) if is_2d else bmin_raw
        ebmax = list(map_3d(bmax_raw[0], bmax_raw[1])) if is_2d else bmax_raw
        return all(ebmin[i] >= rmin[i] - pad and ebmax[i] <= rmax[i] + pad for i in (kept_axes if is_2d else range(3)))

    is_empty = (tag in _empty_mass_tags) or any(is_contained(lower, upper) for lower, upper in fracture_regions)

    if is_empty: groups['EMPTY'].append(tag)
    else:
        md_hit = None
        for _i, _spec in enumerate(round_specs):
            if _spec is not None:
                if _round_entity_in_radius(dim, tag, _spec, _spec['radius'] - bt, cls_tol):
                    md_hit = _i
                    break
            elif is_contained(domain_boxes[_i][2], domain_boxes[_i][3], cls_tol):
                md_hit = _i
                break
        if md_hit is not None:
            groups.setdefault(_md_label(md_hit), []).append(tag)
        elif params.get('full_elem_bridge', True):
            bd_hit = None
            for _i, _spec in enumerate(round_specs):
                if _spec is None:
                    if is_contained(domain_boxes[_i][0], domain_boxes[_i][1], cls_tol):
                        bd_hit = _i
                        break
                elif _round_entity_in_radius(dim, tag, _spec, _spec['radius'], cls_tol):
                    bd_hit = _i
                    break
            if bd_hit is not None:
                groups.setdefault(_bd_label(bd_hit), []).append(tag)
            elif is_contained(part_min, part_max): groups['FE'].append(tag)
            elif is_contained(pad_min, pad_max): groups['PAD'].append(tag)
            else: groups['EMPTY'].append(tag)
        elif is_contained(part_min, part_max): groups['FE'].append(tag)
        elif is_contained(pad_min, pad_max): groups['PAD'].append(tag)
        else: groups['EMPTY'].append(tag)
# Merge BD into FE if bridge_cellset is not requested (must happen before PhysicalGroup creation)
if not params.get('bridge_cellset'):
    for _bk in _bd_keys():
        if groups.get(_bk):
            groups['FE'].extend(groups[_bk])
            groups[_bk] = []

for name, tags in groups.items():
    if not tags: continue
    if name == 'EMPTY' and not params.get('mesh_cutout_region'):
        print(f"  Removing EMPTY regions ({len(tags)} entities)")
        occ.remove([(dim, t) for t in tags], recursive=False)
    elif _is_md_group(name) and not params.get('mesh_md_region'):
        print(f"  Removing MD regions ({len(tags)} entities)")
        occ.remove([(dim, t) for t in tags], recursive=False)
    else:
        gmsh.model.addPhysicalGroup(dim, tags, name=name)
        print(f"Created Physical Group '{name}' ({len(tags)} entities)")
occ.synchronize()

if params.get('have_iface'):
    iface_tags = []
    _md_all = [t for _k in _md_keys() for t in groups.get(_k, [])]
    _bd_all = [t for _k in _bd_keys() for t in groups.get(_k, [])]
    for surf in gmsh.model.getEntities(dim-1):
        upward = gmsh.model.getAdjacencies(surf[0], surf[1])[0]
        if any(v in _md_all for v in upward) and any(v in groups['FE'] + _bd_all for v in upward):
            iface_tags.append(surf[1])
    if iface_tags:
        gmsh.model.addPhysicalGroup(dim-1, iface_tags, name="iface")  # pure nodeset
        print(f"Created Physical Group 'iface' ({len(iface_tags)} entities)")

# ==============================================================================
# Boundary Node Sets (exclude surfaces that belong ONLY to PAD elements — like old script)
# ==============================================================================
boun_dim = dim - 1

# Build set of PAD boundary entities (surfaces/edges on the outer pad boundary)
pad_vol_set = set(groups.get('PAD', []))

def is_boun_entity_non_pad(ent_tag):
    """Return True if this boun entity is adjacent to at least one non-PAD volume."""
    if not pad_vol_set: return True
    adj_vols = gmsh.model.getAdjacencies(boun_dim, ent_tag)[0]
    return any(v not in pad_vol_set for v in adj_vols)

def is_entity_non_pad(ent_dim, ent_tag):
    """Return True if this lower-dim boundary entity touches at least one non-PAD volume."""
    if not pad_vol_set: return True
    try:
        if ent_dim == boun_dim:
            adj_vols = gmsh.model.getAdjacencies(ent_dim, ent_tag)[0]
            return any(v not in pad_vol_set for v in adj_vols)
        if ent_dim == 1:
            up_surfs = gmsh.model.getAdjacencies(1, ent_tag)[0]
            if not up_surfs: return True
            for s in up_surfs:
                adj_vols = gmsh.model.getAdjacencies(2, abs(s))[0]
                if any(v not in pad_vol_set for v in adj_vols): return True
            return False
        if ent_dim == 0:
            up_edges = gmsh.model.getAdjacencies(0, ent_tag)[0]
            if not up_edges: return True
            for e in up_edges:
                up_surfs = gmsh.model.getAdjacencies(1, abs(e))[0]
                for s in up_surfs:
                    adj_vols = gmsh.model.getAdjacencies(2, abs(s))[0]
                    if any(v not in pad_vol_set for v in adj_vols): return True
            return False
    except Exception:
        return True
    return True

# Compute geometry-derived search bounds (must cover the entire domain for arbitrarily large models)
if is_2d:
    _sb_min = list(map_2d(pad_min))
    _sb_max = list(map_2d(pad_max))
else:
    _sb_min = list(pad_min)
    _sb_max = list(pad_max)
_sb_margin = max(abs(_sb_max[k] - _sb_min[k]) for k in range(3)) * 0.1 + 1.0
for k in range(3):
    _sb_min[k] -= _sb_margin
    _sb_max[k] += _sb_margin

def _emit_side_groups(i, ax, side, tags):
    groups = _split_connected_groups(boun_dim, tags)
    if not groups:
        return
    _boun_surf_tags[(i, side)] = [t for g in groups for t in g]
    names = ['BOUN_{}{}'.format(ax, side)] if len(groups) == 1 else ['BOUN_{}{}{}'.format(ax, side, k) for k in range(1, len(groups) + 1)]
    for _name, _gtags in zip(names, groups):
        _boun_enum_tags.setdefault((i, side), []).append((_name, _gtags))
        gmsh.model.addPhysicalGroup(boun_dim, _gtags, name=_name)
        print(f"Created Physical Group '{_name}' ({len(_gtags)} entities)")
        _aname = _name.replace('BOUN_', 'EDGE_' if is_2d else 'SURF_')
        gmsh.model.addPhysicalGroup(boun_dim, _gtags, name=_aname)
        print(f"Created Physical Group '{_aname}' ({len(_gtags)} entities)")
    if len(groups) > 1:
        _all = [t for g in groups for t in g]
        _uname = 'BOUN_{}{}'.format(ax, side)
        gmsh.model.addPhysicalGroup(boun_dim, _all, name=_uname)
        print(f"Created Physical Group '{_uname}' ({len(_all)} entities, union)")
        _uaname = _uname.replace('BOUN_', 'EDGE_' if is_2d else 'SURF_')
        gmsh.model.addPhysicalGroup(boun_dim, _all, name=_uaname)
        print(f"Created Physical Group '{_uaname}' ({len(_all)} entities, union)")
_boun_surf_tags = {}
_boun_enum_tags = {}
for i, ax in enumerate(axes):
    if is_2d and i == dropped_axis: continue
    if burrito_radius and i != pbc_dir - 1: continue

    if is_2d:
        ref = kept_axes.index(i)
        lo_b_min, lo_b_max = list(_sb_min), list(_sb_max)
        hi_b_min, hi_b_max = list(_sb_min), list(_sb_max)
        lo_b_min[ref] = part_min[i] - tol
        lo_b_max[ref] = part_min[i] + tol
        hi_b_min[ref] = part_max[i] - tol
        hi_b_max[ref] = part_max[i] + tol
        # Z in 2D mapped space is always 0
        lo_b_min[2] = -tol; lo_b_max[2] = tol
        hi_b_min[2] = -tol; hi_b_max[2] = tol
        lo_b = gmsh.model.getEntitiesInBoundingBox(*(lo_b_min + lo_b_max), dim=boun_dim)
        hi_b = gmsh.model.getEntitiesInBoundingBox(*(hi_b_min + hi_b_max), dim=boun_dim)
    else:
        lo_b_min, lo_b_max = list(_sb_min), list(_sb_max)
        hi_b_min, hi_b_max = list(_sb_min), list(_sb_max)
        lo_b_min[i] = part_min[i] - tol
        lo_b_max[i] = part_min[i] + tol
        hi_b_min[i] = part_max[i] - tol
        hi_b_max[i] = part_max[i] + tol
        lo_b = gmsh.model.getEntitiesInBoundingBox(*(lo_b_min + lo_b_max), dim=boun_dim)
        hi_b = gmsh.model.getEntitiesInBoundingBox(*(hi_b_min + hi_b_max), dim=boun_dim)

    lo_tags = [e[1] for e in lo_b if is_boun_entity_non_pad(e[1])]
    hi_tags = [e[1] for e in hi_b if is_boun_entity_non_pad(e[1])]
    _emit_side_groups(i, ax, 'lo', lo_tags)
    _emit_side_groups(i, ax, 'hi', hi_tags)

# ==============================================================================
# Boundary Edge (EDGE_*) and Vertex (VERT_*) Node Sets (always auto-created)
# 3D: EDGE_<sideA>_<sideB> per side pair (enumerated when a side has several surfaces) + VERT corners
# 2D rectangular: 4x VERT_<ax><side>_<ax><side> corners (EDGE_* already aliased above)
# Circular burrito: EDGE/VERT skipped (rim would need curve-specific logic)
# ==============================================================================
if burrito_radius is not None:
    print("Skipping EDGE_/VERT_ creation for circular burrito (only BOUN_/SURF_ caps kept).")
elif is_2d:
    if len(kept_axes) == 2:
        _k1, _k2 = kept_axes[0], kept_axes[1]
        for _s1 in ('lo', 'hi'):
            for _s2 in ('lo', 'hi'):
                _e1 = _boun_enum_tags.get((_k1, _s1), [])
                _e2 = _boun_enum_tags.get((_k2, _s2), [])
                if not _e1 or not _e2:
                    continue
                _v1 = part_min[_k1] if _s1 == 'lo' else part_max[_k1]
                _v2 = part_min[_k2] if _s2 == 'lo' else part_max[_k2]
                for _n1, _g1 in _e1:
                    for _n2, _g2 in _e2:
                        _b_min, _b_max = list(_sb_min), list(_sb_max)
                        _r1, _r2 = kept_axes.index(_k1), kept_axes.index(_k2)
                        _b_min[_r1] = _v1 - tol; _b_max[_r1] = _v1 + tol
                        _b_min[_r2] = _v2 - tol; _b_max[_r2] = _v2 + tol
                        _b_min[2] = -tol; _b_max[2] = tol
                        _ents = gmsh.model.getEntitiesInBoundingBox(*(_b_min + _b_max), dim=0)
                        _pts = [e[1] for e in _ents if is_entity_non_pad(0, e[1])]
                        _s1set, _s2set = set(_g1), set(_g2)
                        _tags = [_p for _p in _pts if (_s1set & set(abs(_u) for _u in gmsh.model.getAdjacencies(0, _p)[0])) and (_s2set & set(abs(_u) for _u in gmsh.model.getAdjacencies(0, _p)[0]))]
                        _vname = 'VERT_{}_{}'.format(_n1.replace('BOUN_', ''), _n2.replace('BOUN_', ''))
                        if _tags:
                            gmsh.model.addPhysicalGroup(0, _tags, name=_vname)
                            print(f"Created Physical Group '{_vname}' ({len(_tags)} entities)")
else:
    _pairs = [(0, 1), (0, 2), (1, 2)]
    for _a, _b in _pairs:
        for _sa in ('lo', 'hi'):
            for _sb in ('lo', 'hi'):
                _ea = _boun_enum_tags.get((_a, _sa), [])
                _eb = _boun_enum_tags.get((_b, _sb), [])
                if not _ea or not _eb:
                    continue
                for _na, _ga in _ea:
                    _curves_a = {c[1] for c in gmsh.model.getBoundary([(2, t) for t in _ga], oriented=False)}
                    for _nb, _gb in _eb:
                        _curves_b = {c[1] for c in gmsh.model.getBoundary([(2, t) for t in _gb], oriented=False)}
                        _ax_free = 3 - _a - _b
                        _va = part_max[_a] if _sa == 'hi' else part_min[_a]
                        _vb = part_max[_b] if _sb == 'hi' else part_min[_b]
                        _tags = []
                        for _t in sorted(_curves_a & _curves_b):
                            _bb = gmsh.model.getBoundingBox(1, _t)
                            if abs(_bb[_a] - _va) > tol or abs(_bb[_a + 3] - _va) > tol:
                                continue
                            if abs(_bb[_b] - _vb) > tol or abs(_bb[_b + 3] - _vb) > tol:
                                continue
                            if _bb[_ax_free] < part_min[_ax_free] - tol or _bb[_ax_free + 3] > part_max[_ax_free] + tol:
                                continue
                            _tags.append(_t)
                        _ename = 'EDGE_{}_{}'.format(_na.replace('BOUN_', ''), _nb.replace('BOUN_', ''))
                        if _tags:
                            gmsh.model.addPhysicalGroup(1, _tags, name=_ename)
                            print(f"Created Physical Group '{_ename}' ({len(_tags)} entities)")
    for _sx, _vx in (('lo', part_min[0]), ('hi', part_max[0])):
        for _sy, _vy in (('lo', part_min[1]), ('hi', part_max[1])):
            for _sz, _vz in (('lo', part_min[2]), ('hi', part_max[2])):
                _b_min, _b_max = list(_sb_min), list(_sb_max)
                _b_min[0] = _vx - tol; _b_max[0] = _vx + tol
                _b_min[1] = _vy - tol; _b_max[1] = _vy + tol
                _b_min[2] = _vz - tol; _b_max[2] = _vz + tol
                _ents = gmsh.model.getEntitiesInBoundingBox(*(_b_min + _b_max), dim=0)
                _tags = [e[1] for e in _ents if is_entity_non_pad(0, e[1])]
                if not _tags:
                    continue
                _parts = []
                for _a, _s in ((0, _sx), (1, _sy), (2, _sz)):
                    _groups = _boun_enum_tags.get((_a, _s), [])
                    if len(_groups) <= 1:
                        _parts.append('{}{}'.format(axes[_a], _s))
                        continue
                    _hit = None
                    for _gn, _gt in _groups:
                        _gset = set(_gt)
                        for _p in _tags:
                            _touches = False
                            for _e in gmsh.model.getAdjacencies(0, _p)[0]:
                                for _s2 in gmsh.model.getAdjacencies(1, abs(_e))[0]:
                                    if abs(_s2) in _gset:
                                        _touches = True
                                        break
                                if _touches:
                                    break
                            if _touches:
                                _hit = _gn
                                break
                        if _hit:
                            break
                    _parts.append(_hit.replace('BOUN_', '') if _hit else '{}{}'.format(axes[_a], _s))
                _vname = 'VERT_' + '_'.join(_parts)
                gmsh.model.addPhysicalGroup(0, _tags, name=_vname)
                print(f"Created Physical Group '{_vname}' ({len(_tags)} entities)")

# ==============================================================================
# Custom Boundary Feature Sets
# ==============================================================================
boundary_features = params.get('boundary_features', [])
for bf in boundary_features:
    set_name = bf['name']
    b_type = bf['type']
    
    # Calculate bounding box bounds
    bb_min = [part_min[0]-tol, part_min[1]-tol, part_min[2]-tol]
    bb_max = [part_max[0]+tol, part_max[1]+tol, part_max[2]+tol]
    
    boun_name = bf['boundary'].lower()
    for i, ax in enumerate(axes):
        if ax in boun_name:
            # Per-axis side check (names like EDGE_xlo_yhi mix lo and hi)
            val = part_max[i] if f'{ax}hi' in boun_name else part_min[i]
            bb_min[i] = val - tol
            bb_max[i] = val + tol
            
    # Restrict tangential axes
    ent_dim = -1
    if b_type == 'point':
        c = bf['coords']
        for i, ax in enumerate(['x', 'y', 'z']):
            if ax not in boun_name:
                bb_min[i] = c[i] - tol
                bb_max[i] = c[i] + tol
        ent_dim = 0
    elif b_type == 'line':
        ax_idx = ['x', 'y', 'z'].index(bf['perpendicular_to'].lower())
        bb_min[ax_idx] = bf['coord'] - tol
        bb_max[ax_idx] = bf['coord'] + tol
        ent_dim = 1 if not is_2d else 0
    elif b_type == 'strip':
        ax_par = bf['parallel_to'].lower()
        _perp_cands = [ax for ax in ['x', 'y', 'z'] if ax != ax_par and ax not in boun_name]
        _ip = [ax for ax in [['x', 'y', 'z'][i] for i in kept_axes] if ax not in boun_name] if is_2d else []
        ax_perp = _ip[0] if _ip else (_perp_cands or [ax_par])[0]
        ax_idx = ['x', 'y', 'z'].index(ax_perp)
        bb_min[ax_idx] = bf['bounds'][0] - tol
        bb_max[ax_idx] = bf['bounds'][1] + tol
        ent_dim = 2 if not is_2d else 1
    elif b_type == 'patch':
        c = bf['center']
        _is_vert_parent = boun_name.startswith('vert_')
        if 'size' in bf:
            s = bf['size']
            for ax_idx, ax_char in enumerate(['x', 'y', 'z']):
                if (ax_char not in boun_name or _is_vert_parent) and ax_idx < len(s) and s[ax_idx] > 0:
                    bb_min[ax_idx] = max(bb_min[ax_idx], c[ax_idx] - s[ax_idx]/2.0 - tol)
                    bb_max[ax_idx] = min(bb_max[ax_idx], c[ax_idx] + s[ax_idx]/2.0 + tol)
        else:
            for ax in ['x', 'y', 'z']:
                if 'width_' + ax in bf:
                    w = bf['width_' + ax]
                    ax_idx = ['x', 'y', 'z'].index(ax)
                    bb_min[ax_idx] = max(bb_min[ax_idx], c[ax_idx] - w/2.0 - tol)
                    bb_max[ax_idx] = min(bb_max[ax_idx], c[ax_idx] + w/2.0 + tol)
        ent_dim = 2 if not is_2d else 1

    # Map for 2D correctly
    if is_2d:
        m_min = list(map_2d(bb_min))
        m_max = list(map_2d(bb_max))
        bb_min, bb_max = m_min, m_max
        bb_min[2], bb_max[2] = -tol, tol

    # Find parent boundary physical group with lookup dim clamped to parent dim
    boun_name_key = bf['boundary'].lower()
    boun_dim_search = 1 if is_2d else 2
    parent_tags = []
    parent_dim = boun_dim_search

    for pg_dim, pg_tag in gmsh.model.getPhysicalGroups():
        if gmsh.model.getPhysicalName(pg_dim, pg_tag).lower() == boun_name_key:
            parent_tags = gmsh.model.getEntitiesForPhysicalGroup(pg_dim, pg_tag)
            parent_dim = pg_dim
            break

    if len(parent_tags) == 0:
        for _d, _t in gmsh.model.getPhysicalGroups():
            _nm = gmsh.model.getPhysicalName(_d, _t)
            if _nm.lower().startswith(boun_name_key) and _nm[len(boun_name_key):].isdigit() and _d == parent_dim:
                parent_tags.extend(gmsh.model.getEntitiesForPhysicalGroup(_d, _t))
    if len(parent_tags) == 0:
        print(f"  WARNING: Parent set '{boun_name_key}' not found. Cannot create custom set '{set_name}'.")
        continue

    eff_dim = min(ent_dim, parent_dim)
    if b_type == 'line' and parent_dim > 0:
        _perp_ax = bf['perpendicular_to'].lower()
        _kept = ['x', 'y', 'z'] if not is_2d else [axes[i] for i in kept_axes]
        if _perp_ax in [ax for ax in _kept if ax not in boun_name]:
            eff_dim = min(eff_dim, parent_dim - 1)
    boun_ents = gmsh.model.getEntitiesInBoundingBox(*(bb_min + bb_max), dim=eff_dim)

    # Pre-calculate valid tags from the parent set
    valid_tags = set()
    if eff_dim == parent_dim:
        valid_tags.update(abs(t) for t in parent_tags)
    elif eff_dim == parent_dim - 1:
        for p_tag in parent_tags:
            _, down = gmsh.model.getAdjacencies(parent_dim, abs(p_tag))
            valid_tags.update(abs(t) for t in down)
    elif eff_dim == parent_dim - 2:
        if fe_element_shape == 'tet':
            for p_tag in parent_tags:
                p_bb = gmsh.model.getBoundingBox(parent_dim, abs(p_tag))
                p_bb_expanded = [
                    p_bb[0] - tol, p_bb[1] - tol, p_bb[2] - tol,
                    p_bb[3] + tol, p_bb[4] + tol, p_bb[5] + tol
                ]
                surf_nodes = gmsh.model.getEntitiesInBoundingBox(*p_bb_expanded, dim=0)
                valid_tags.update(abs(node[1]) for node in surf_nodes)
        else:
            for p_tag in parent_tags:
                _, down_edges = gmsh.model.getAdjacencies(parent_dim, abs(p_tag))
                for e_tag in down_edges:
                    _, down_nodes = gmsh.model.getAdjacencies(parent_dim - 1, abs(e_tag))
                    valid_tags.update(abs(t) for t in down_nodes)

    tags = [e[1] for e in boun_ents if e[1] in valid_tags]
            
    if tags:
        gmsh.model.addPhysicalGroup(eff_dim, tags, name=set_name)
        print(f"Created Custom Boundary Physical Group '{set_name}' ({len(tags)} entities) from parent '{boun_name_key}'")
    else:
        print(f"WARNING: No valid entities found for Custom Set '{set_name}' within parent '{boun_name_key}'")

# ==============================================================================
# Meshing Fields & Generation
# ==============================================================================
print("\nConfiguring Mesh Sizing and Fields...")
mesh_size = params['default_mesh_size']
_raw_coarsening = params.get('mesh_coarsening_factor')
coarsening = float(_raw_coarsening) if (_raw_coarsening is not None and float(_raw_coarsening) > 0) else 1.0
coarsen_thick = params.get('mesh_coarsening_thickness')
is_hex = (fe_element_shape == 'hex')
if coarsening != 1.0 and is_hex and not is_2d and not burrito_structured_3d:
    print('  NOTE: mesh_coarsening_factor={} does not change mapped 3D hex blocks (uniform size {}); only unstructured parts of the mesh use the coarser size.'.format(coarsening, mesh_size))

gmsh.option.setNumber("Mesh.SaveGroupsOfNodes", 1)

if is_hex and not burrito_structured_3d and not (burrito_radius and is_2d):
    # === STRUCTURED TRANSFINITE MESHING (like Abaqus structured hex) ===
    print(f"  Structured hex mesh (size={mesh_size})")

    n_transfinite, n_curved = 0, 0  # transfinite only STRAIGHT curves: bbox diagonal == arc length, curved edges are skipped
    curve_div = {}
    for curve in gmsh.model.getEntities(1):
        tag = curve[1]
        try:
            bb = gmsh.model.getBoundingBox(1, tag)
            bbox_len = math.sqrt((bb[3]-bb[0])**2 + (bb[4]-bb[1])**2 + (bb[5]-bb[2])**2)
            try:
                arc_len = gmsh.model.occ.getMass(1, tag)
            except:
                arc_len = bbox_len  # fallback: assume straight
            _curved = arc_len > bbox_len * 1.001 + 1e-8  # curved edge
            if _curved:
                n_curved += 1
                continue
            length = bbox_len
            if coarsening != 1.0 and is_2d:
                _mid = [(bb[0] + bb[3]) / 2.0, (bb[1] + bb[4]) / 2.0, (bb[2] + bb[5]) / 2.0]
                _near = False
                for _bmin, _bmax, _cmin, _cmax in domain_boxes:
                    _amin = map_2d(_bmin)
                    _amax = map_2d(_bmax)
                    _pad = (float(coarsen_thick) if (coarsen_thick is not None and float(coarsen_thick) > 0) else bt * 2.0) + tol
                    if all(min(_amin[_a], _amax[_a]) - _pad <= _mid[_a] <= max(_amin[_a], _amax[_a]) + _pad for _a in range(3)):
                        _near = True
                        break
                _size = mesh_size if _near else mesh_size * coarsening
            else:
                _size = mesh_size
            n_div = max(1, round(length / _size))
            curve_div[tag] = n_div
            n_transfinite += 1
        except: pass
    if coarsening != 1.0 and is_2d:
        for _pass in range(3):  # equal divisions on opposite patch sides keep transition cells parallelogram-like
            changed = False
            for surf in gmsh.model.getEntities(2):
                edges = [abs(e[1]) for e in gmsh.model.getBoundary([(2, surf[1])], combined=False, oriented=False)]
                if len(edges) != 4 or any(e not in curve_div for e in edges):
                    continue
                for a, b in ((0, 2), (1, 3)):
                    n_max = max(curve_div[edges[a]], curve_div[edges[b]])
                    if curve_div[edges[a]] != n_max or curve_div[edges[b]] != n_max:
                        curve_div[edges[a]] = curve_div[edges[b]] = n_max
                        changed = True
            if not changed:
                break
    for tag, n_div in curve_div.items():
        gmsh.model.mesh.setTransfiniteCurve(tag, n_div + 1)
    print(f"    Transfinite curves: {n_transfinite} (skipped {n_curved} curved)")

    # Set transfinite on surfaces with exactly 3 or 4 edges
    transfinite_surfs = set()
    n_tsurf, n_skip = 0, 0
    for surf in gmsh.model.getEntities(2):
        edges = gmsh.model.getBoundary([(2, surf[1])], combined=False, oriented=False)
        if len(edges) in (3, 4):
            try:
                gmsh.model.mesh.setTransfiniteSurface(surf[1])
                gmsh.model.mesh.setRecombine(2, surf[1])
                transfinite_surfs.add(surf[1])
                n_tsurf += 1
            except: pass
        else:
            n_skip += 1
            gmsh.model.mesh.setRecombine(2, surf[1])
    print(f"    Transfinite surfaces: {n_tsurf} (skipped {n_skip} with >4 edges)")

    # Set transfinite on volumes whose faces are ALL transfinite
    if not is_2d:
        n_tvol, n_vskip = 0, 0
        transfinite_vols = []
        for vol in gmsh.model.getEntities(dim):
            faces = gmsh.model.getBoundary([(dim, vol[1])], combined=False, oriented=False)
            face_tags = [abs(f[1]) for f in faces]
            if all(ft in transfinite_surfs for ft in face_tags) and len(face_tags) in (5, 6):
                try:
                    gmsh.model.mesh.setTransfiniteVolume(vol[1])
                    transfinite_vols.append(vol[1])
                    n_tvol += 1
                except: pass
            else:
                n_vskip += 1
        print(f"    Transfinite volumes: {n_tvol} (skipped {n_vskip})")

else:
    # === UNSTRUCTURED TET MESHING, PURE-HEX SUBDIVISION OR QUAD RECOMBINE ===
    if is_hex and is_2d and burrito_radius:
        print(f"  Unstructured recombined quad mesh (size={mesh_size})")
        base_size = mesh_size
        gmsh.option.setNumber("Mesh.Algorithm", 6)  # Frontal-Delaunay gives regular quads after blossom recombine
        gmsh.option.setNumber("Mesh.RecombineAll", 1)
        gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 1)  # blossom; full-quad (3) fails on the fragmented disk
        gmsh.option.setNumber("Mesh.Optimize", 1)
        gmsh.option.setNumber("Mesh.Smoothing", 10)
    elif is_hex and burrito_structured_3d:
        print(f"  Unstructured pure-hex mesh via subdivision (target size={mesh_size})")
        # Subdivision divides each edge in half, so we double the base unstructured mesh size
        base_size = mesh_size * 2.0
        gmsh.option.setNumber("Mesh.Algorithm", 1)   # MeshAdapt
        gmsh.option.setNumber("Mesh.Algorithm3D", 1) # Delaunay (more robust for thin fragments)
        gmsh.option.setNumber("Mesh.SubdivisionAlgorithm", 2) # All Hexahedra
        print("  NOTE: 3D circular pure-hex subdivision follows the underlying tet mesh, so quality stays below a mapped hex grid (typical min scaled Jacobian 0.09-0.14).")
        print("  QUALITY WARNING: for a high-quality mesh of a 3D circular burrito use fe_element_shape='tet'; distorted hexes are kept for compatibility.")
    else:
        print(f"  Unstructured tet mesh (size={mesh_size})")
        base_size = mesh_size
        gmsh.option.setNumber("Mesh.Algorithm", 6)   # Frontal-Delaunay
        # Enable element optimization to fix thin slivers in the transition zone
        gmsh.option.setNumber("Mesh.Optimize", 1)         
        gmsh.option.setNumber("Mesh.OptimizeNetgen", 1)   
        gmsh.option.setNumber("Mesh.Smoothing", 10)       
    
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 1 if (is_hex and is_2d and burrito_radius) else 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 12 if (any_round and fracture_regions) else 0)
    # Always enforce size via MeshSizeMin/Max — setSize alone is ignored when FromPoints=0
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.0 if (any_round and fracture_regions) else min(base_size, base_size * coarsening))
    gmsh.option.setNumber("Mesh.MeshSizeMax", max(base_size, base_size * coarsening))

    def _coarsening_thickness(positive_dists, fallback_size):
        thick = min(positive_dists) if positive_dists else fallback_size * 2
        if coarsen_thick is not None and float(coarsen_thick) > 0:
            cap = float(coarsen_thick)
            thick = min(thick, cap) if positive_dists else cap
        return thick

    fields = []  # pin geometric points inside the MD box so the thin BD shell keeps base_size (MeshSizeFromPoints=0 otherwise ignores them)
    pad_lo_m = map_2d(pad_min) if is_2d else pad_min
    pad_hi_m = map_2d(pad_max) if is_2d else pad_max
    for field_id, (box_min, box_max, _, _) in enumerate(domain_boxes, 1):
        spec = round_specs[field_id - 1]
        if spec is not None:
            cmin_mapped = [spec['center'][i] - spec['radius'] for i in range(3)]
            cmax_mapped = [spec['center'][i] + spec['radius'] for i in range(3)]
            if spec.get('axial_bounds') is not None:
                cmin_mapped[spec['axis']], cmax_mapped[spec['axis']] = spec['axial_bounds']
            fine_pts = []
            for _p in gmsh.model.getEntitiesInBoundingBox(cmin_mapped[0] - tol, cmin_mapped[1] - tol, cmin_mapped[2] - tol,
                                                          cmax_mapped[0] + tol, cmax_mapped[1] + tol, cmax_mapped[2] + tol, dim=0):
                if _round_point_radius(gmsh.model.getValue(0, _p[1], []), spec) <= spec['radius'] + tol:
                    fine_pts.append(_p)
            if fine_pts:
                gmsh.model.mesh.setSize(fine_pts, base_size)
                print(f"  Pinned {len(fine_pts)} geometric points inside round MD domain {field_id}")
            if coarsening != 1.0:
                if spec['kind'] == 'sphere' or is_2d:
                    gmsh.model.mesh.field.add("Ball", field_id)
                    gmsh.model.mesh.field.setNumber(field_id, "Radius", spec['radius'])
                    for i, axis in enumerate(('X', 'Y', 'Z')):
                        gmsh.model.mesh.field.setNumber(field_id, axis + "Center", spec['center'][i])
                    gmsh.model.mesh.field.setNumber(field_id, "VIn", base_size)
                    gmsh.model.mesh.field.setNumber(field_id, "VOut", base_size * coarsening)
                    chk_axes = [0, 1] if is_2d else [0, 1, 2]
                    distances = [pad_hi_m[i] - cmax_mapped[i] for i in chk_axes] + [cmin_mapped[i] - pad_lo_m[i] for i in chk_axes]
                    positive = [distance for distance in distances if distance > tol]
                    gmsh.model.mesh.field.setNumber(field_id, "Thickness", _coarsening_thickness(positive, base_size))
                else:
                    distances = [pad_hi_m[i] - cmax_mapped[i] for i in spec['cross']] + [cmin_mapped[i] - pad_lo_m[i] for i in spec['cross']]
                    positive = [distance for distance in distances if distance > tol]
                    if not positive and spec.get('axial_bounds') is not None:
                        ax = spec['axis']
                        positive = [d for d in (pad_hi_m[ax] - cmax_mapped[ax], cmin_mapped[ax] - pad_lo_m[ax]) if d > tol]
                    thick = _coarsening_thickness(positive, base_size)
                    ax_names = ('x', 'y', 'z')
                    c0, c1 = spec['cross']
                    r_expr = "sqrt(({}-({}))^2+({}-({}))^2)".format(
                        ax_names[c0], repr(spec['center'][c0]), ax_names[c1], repr(spec['center'][c1]))
                    if spec.get('axial_bounds') is not None:
                        alo, ahi = spec['axial_bounds']
                        ax_name = ax_names[spec['axis']]
                        d_rad_expr = "max(0.0,{}-({}))".format(r_expr, repr(spec['radius']))
                        d_ax_expr = "max(0.0,max(({})-({}),({})-({})))".format(repr(alo), ax_name, ax_name, repr(ahi))
                        d_expr = "max({},{})".format(d_rad_expr, d_ax_expr)
                        expr = "{}+({})*min(1.0,({})/({}))".format(
                            repr(base_size), repr(base_size * coarsening - base_size), d_expr, repr(thick))
                    else:
                        expr = "{}+({})*max(0.0,min(1.0,({}-({}))/({})))".format(
                            repr(base_size), repr(base_size * coarsening - base_size), r_expr, repr(spec['radius']), repr(thick))
                    gmsh.model.mesh.field.add("MathEval", field_id)
                    gmsh.model.mesh.field.setString(field_id, "F", expr)
                fields.append(field_id)
            continue
        cmin_mapped = map_2d(box_min) if is_2d else box_min
        cmax_mapped = map_2d(box_max) if is_2d else box_max
        fine_pts = gmsh.model.getEntitiesInBoundingBox(
            *(list(min(cmin_mapped[i], cmax_mapped[i]) - tol for i in range(3)) +
              list(max(cmin_mapped[i], cmax_mapped[i]) + tol for i in range(3))), dim=0)
        if fine_pts:
            gmsh.model.mesh.setSize(fine_pts, base_size)
            print(f"  Pinned {len(fine_pts)} geometric points inside MD domain {field_id}")
        if coarsening != 1.0:
            gmsh.model.mesh.field.add("Box", field_id)
            gmsh.model.mesh.field.setNumber(field_id, "VIn", base_size)
            gmsh.model.mesh.field.setNumber(field_id, "VOut", base_size * coarsening)
            for i, axis in enumerate(('X', 'Y', 'Z')):
                gmsh.model.mesh.field.setNumber(field_id, axis + "Min", min(cmin_mapped[i], cmax_mapped[i]) - tol)
                gmsh.model.mesh.field.setNumber(field_id, axis + "Max", max(cmin_mapped[i], cmax_mapped[i]) + tol)
            distances = [max(pad_hi_m[i] - cmax_mapped[i], cmin_mapped[i] - pad_lo_m[i]) for i in range(3)]
            positive = [distance for distance in distances if distance > tol]
            gmsh.model.mesh.field.setNumber(field_id, "Thickness", _coarsening_thickness(positive, base_size))
            fields.append(field_id)
    if fields:
        if len(fields) == 1:
            gmsh.model.mesh.field.setAsBackgroundMesh(fields[0])
        else:
            combined_field = len(fields) + 1
            gmsh.model.mesh.field.add("Min" if coarsening > 1 else "Max", combined_field)
            gmsh.model.mesh.field.setNumbers(combined_field, "FieldsList", fields)
            gmsh.model.mesh.field.setAsBackgroundMesh(combined_field)
        print(f"  Mesh sizing uses {len(fields)} MD-domain fields")

print("Generating Mesh...")
# Robust generation: if transfinite volume is incompatible, reset and fall back to recombine-only for that volume
try:
    gmsh.model.mesh.generate(dim)
except Exception as _e:
    if 'transfinite volume' in str(_e).lower() and is_hex:
        print(f"  WARNING: Transfinite volume incompatibility detected, falling back to surface-recombine only: {_e}")
        # Clear ALL transfinite volume constraints (no API to clear individual ones)
        # Reset mesh and regenerate without any volume transfinite constraints
        gmsh.model.mesh.clear()
        # Re-do curve transfinite (already set)
        # Just remove all volume transfinite by not re-setting them -> generate should succeed
        gmsh.model.mesh.generate(dim)
    elif any_round and ('plc error' in str(_e).lower() or 'intersect' in str(_e).lower()):
        print(f"  WARNING: Gmsh surface/edge intersection on curved+fracture geometry ({_e}); retrying with MeshAdapt + curvature refinement...")
        gmsh.model.mesh.clear()
        gmsh.option.setNumber("Mesh.MeshSizeMin", 0.0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 18)
        gmsh.option.setNumber("Mesh.Algorithm", 1)
        gmsh.model.mesh.generate(dim)
    else:
        raise
_et, _eg, _ = gmsh.model.mesh.getElements()
if sum(len(_t) for _t in _eg) == 0:
    raise RuntimeError('Gmsh generated an empty mesh (no elements); aborting instead of writing an empty .inp.')
print(f"  Generated {len(gmsh.model.mesh.getNodes()[0])} nodes")

gmsh.option.setNumber("Mesh.MshFileVersion", 2.2) 
gmsh.write(output_file + ".msh")
inp_filepath = output_file + ".inp"
gmsh.write(inp_filepath)
gmsh.finalize()

# ==============================================================================
# .INP File Post-Processor (Fixes full_elem_bridge & Abaqus syntax formatting)
# ==============================================================================
print("Formatting .inp file and evaluating BD centroids...")
def postprocess_inp(inp_path, params, l_min, l_max, is_2d):
    full_bridge = params.get('full_elem_bridge', True)
    bridge_cellset = params.get('bridge_cellset', False)
    
    with open(inp_path, 'r') as f: lines = f.readlines()
        
    nodes = {}
    elements = {} # elem_id -> { 'type': type_str, 'nodes': [n1, n2...] }
    
    raw_nsets = {} # name -> list of strings (IDs or other set names)
    raw_elsets = {} # name -> list of strings
    
    current_block = None
    current_set_name = None
    current_elem_type = 'UNKNOWN'
    
    # 1. Parse everything
    for line in lines:
        line_s = line.strip()
        if not line_s or line_s.startswith('**'): continue
        
        lowered = line_s.lower()
        if line_s.startswith('*'):
            current_block = None
            current_set_name = None
            
            if lowered.startswith('*node'):
                current_block = 'node'
            elif lowered.startswith('*element'):
                current_block = 'element'
                m_type = re.search(r'type=([a-zA-Z0-9_]+)', line_s, re.IGNORECASE)
                m_set = re.search(r'elset=([a-zA-Z0-9_]+)', line_s, re.IGNORECASE)
                current_elem_type = m_type.group(1).upper() if m_type else 'UNKNOWN'
                current_set_name = m_set.group(1) if m_set else None
                if current_set_name and current_set_name not in raw_elsets:
                    raw_elsets[current_set_name] = []
            elif lowered.startswith('*nset'):
                current_block = 'nset'
                m_set = re.search(r'nset=([a-zA-Z0-9_]+)', line_s, re.IGNORECASE)
                if m_set:
                    current_set_name = m_set.group(1)
                    if current_set_name not in raw_nsets: raw_nsets[current_set_name] = []
            elif lowered.startswith('*elset'):
                current_block = 'elset'
                m_set = re.search(r'elset=([a-zA-Z0-9_]+)', line_s, re.IGNORECASE)
                if m_set:
                    current_set_name = m_set.group(1)
                    if current_set_name not in raw_elsets: raw_elsets[current_set_name] = []
            else:
                current_block = 'other'
        else:
            if current_block == 'node':
                p = line_s.split(',')
                if len(p) >= 3:
                    try:
                        n_id = int(p[0])
                        nodes[n_id] = [float(x) for x in p[1:4]] if len(p)>=4 else [float(p[1]), float(p[2]), 0.0]
                    except: pass
            elif current_block == 'element':
                p = line_s.split(',')
                try:
                    e_id = int(p[0])
                    e_nodes = [int(x) for x in p[1:] if x.strip()]
                    elements[e_id] = {'type': current_elem_type, 'nodes': e_nodes}
                    if current_set_name:
                        raw_elsets[current_set_name].append(str(e_id))
                except: pass
            elif current_block == 'nset':
                if current_set_name:
                    raw_nsets[current_set_name].extend([x.strip() for x in line_s.split(',') if x.strip()])
            elif current_block == 'elset':
                if current_set_name:
                    raw_elsets[current_set_name].extend([x.strip() for x in line_s.split(',') if x.strip()])

    # 2. Resolve sets (flatten hierarchies)
    def flatten_set(raw_dict, name, visited=None):
        if visited is None: visited = set()
        if name in visited: return set()
        visited.add(name)
        
        flat = set()
        if name not in raw_dict: return flat
        
        for item in raw_dict[name]:
            if item.isdigit():
                flat.add(int(item))
            elif item in raw_dict: # it's a reference to another set
                flat.update(flatten_set(raw_dict, item, visited))
        return flat

    flat_nsets = {}
    for name in raw_nsets.keys():
        flat_nsets[name] = flatten_set(raw_nsets, name)
        
    flat_elsets = {}
    for name in raw_elsets.keys():
        flat_elsets[name] = flatten_set(raw_elsets, name)

    # 3. Identify valid physical groups (we want to keep these)
    # Exclude internal Gmsh names like 'Line2', 'Surface1', 'Volume3'
    custom_names = [bf['name'] for bf in params.get('boundary_features', [])]
    custom_pattern = '|'.join(custom_names) if custom_names else ''
    if custom_pattern: custom_pattern = '|' + custom_pattern
    valid_nset_patterns = r'^(FE|BD\d*|MD\d*|PAD|EMPTY|BOUN_.*|SURF_.*|EDGE_.*|VERT_.*|iface' + custom_pattern + r')$'
    valid_elset_patterns = r'^(FE|BD\d*|MD\d*|PAD|EMPTY)$'
    
    keep_nsets = {name: items for name, items in flat_nsets.items() if re.match(valid_nset_patterns, name) and items}
    keep_elsets = {name: items for name, items in flat_elsets.items() if re.match(valid_elset_patterns, name) and items}

    # CENTROID LOGIC for full_elem_bridge = False
    if not full_bridge and bridge_cellset and 'FE' in keep_elsets:
        new_bd = {} if numbered_sets else set()
        new_fe = set()
        tol_c = 1e-5
        for e_id in keep_elsets['FE']:
            e_nodes = elements[e_id]['nodes']
            valid = [n for n in e_nodes if n in nodes]
            if valid:
                cx_raw = sum(nodes[n][0] for n in valid) / len(valid)
                cy_raw = sum(nodes[n][1] for n in valid) / len(valid)
                cz_raw = sum(nodes[n][2] for n in valid) / len(valid)
                coords = list(map_3d(cx_raw, cy_raw)) if is_2d else [cx_raw, cy_raw, cz_raw]
                coords_m = [cx_raw, cy_raw, 0.0] if is_2d else coords
                hit = None
                for _i, _spec in enumerate(round_specs):
                    if _spec is None:
                        bmin, bmax = domain_boxes[_i][0], domain_boxes[_i][1]
                        if all(bmin[j]-tol_c <= coords[j] <= bmax[j]+tol_c for j in (kept_axes if is_2d else range(3))):
                            hit = _i
                            break
                    else:
                        _axb = _spec.get('axial_bounds')
                        if _axb is not None and not (_axb[0] - tol_c <= coords[_spec['axis']] <= _axb[1] + tol_c):
                            continue
                        if _round_point_radius(coords_m, _spec) <= _spec['radius'] + tol_c:
                            hit = _i
                            break
                if hit is not None:
                    if numbered_sets: new_bd.setdefault(hit, set()).add(e_id)
                    else: new_bd.add(e_id)
                else:
                    new_fe.add(e_id)
        
        keep_elsets['FE'] = new_fe
        if numbered_sets:
            for hit, ids in new_bd.items():
                keep_elsets.setdefault(_bd_label(hit), set()).update(ids)
        elif new_bd:
            if 'BD' not in keep_elsets: keep_elsets['BD'] = set()
            keep_elsets['BD'].update(new_bd)

    # 4. Filter elements: only keep elements that are part of SOME kept elset
    kept_element_ids = set()
    for items in keep_elsets.values():
        kept_element_ids.update(items)
        
    # 5. Re-index nodes and elements to be strictly 1-based and contiguous
    kept_node_ids = set()
    for e_id in kept_element_ids:
        kept_node_ids.update(elements[e_id]['nodes'])
        
    node_mapping = {old_id: new_id for new_id, old_id in enumerate(sorted(kept_node_ids), 1)}
    element_mapping = {old_id: new_id for new_id, old_id in enumerate(sorted(kept_element_ids), 1)}
    
    new_keep_elsets = {}
    for name, items in keep_elsets.items():
        new_keep_elsets[name] = {element_mapping[e_id] for e_id in items if e_id in element_mapping}
        
    new_keep_nsets = {}
    for name, items in keep_nsets.items():
        new_keep_nsets[name] = {node_mapping[n_id] for n_id in items if n_id in node_mapping}
        
    keep_elsets = new_keep_elsets
    keep_nsets = new_keep_nsets
        
    # 6. Write the clean INP file
    out_lines = ["*Heading\n", "** Cleaned by FEMDcoupler\n"]
    
    out_lines.append("*Node\n")
    for old_id in sorted(kept_node_ids):
        coords = nodes[old_id]
        new_id = node_mapping[old_id]
        out_lines.append(f"{new_id}, {coords[0]:.6g}, {coords[1]:.6g}, {coords[2]:.6g}\n")
        
    # Group kept elements by type and map Gmsh element types to match Abaqus backend
    type_mapping = {
        'CPS3': 'CPE3',
        'CPS4': 'CPE4',
        'CPS8': 'CPE8'
    }
    
    elems_by_type = {}
    for old_id in kept_element_ids:
        etype = elements[old_id]['type']
        etype = type_mapping.get(etype, etype) # Map to CPE if applicable
        if etype not in elems_by_type: elems_by_type[etype] = []
        elems_by_type[etype].append(old_id)
        
    for etype in sorted(elems_by_type.keys()):
        out_lines.append(f"*Element, type={etype}\n")
        for old_id in sorted(elems_by_type[etype]):
            new_id = element_mapping[old_id]
            mapped_nodes = [node_mapping[n] for n in elements[old_id]['nodes']]
            n_str = ", ".join(map(str, mapped_nodes))
            out_lines.append(f"{new_id}, {n_str}\n")
            
    # Write Nsets
    for name in sorted(keep_nsets.keys()):
        out_lines.append(f"*Nset, nset={name}\n")
        items = sorted(list(keep_nsets[name]))
        for i in range(0, len(items), 16):
            out_lines.append(", ".join(map(str, items[i:i+16])) + "\n")
            
    # Write Elsets
    for name in sorted(keep_elsets.keys()):
        out_lines.append(f"*Elset, elset={name}\n")
        items = sorted(list(keep_elsets[name]))
        for i in range(0, len(items), 16):
            out_lines.append(", ".join(map(str, items[i:i+16])) + "\n")
            
    with open(inp_path, 'w') as f:
        f.writelines(out_lines)

postprocess_inp(inp_filepath, params, l_min, l_max, is_2d)

print(f"\n[SUCCESS] Generated exact conformal mesh: {output_file}.msh/inp")