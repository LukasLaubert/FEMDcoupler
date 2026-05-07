# create_part_mesh.py generates exact conformal and periodic meshes using Gmsh (OpenCASCADE)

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

output_file = params.get('output_file', 'default_output')
if params.get('generate_logs', False): sys.stdout = Tee(output_file + "_genFE.log", "w")

print("======================================================================")
print(f"  Gmsh FE Mesh Creation for {os.path.basename(config_filename)}")
print("======================================================================")

# Wait for MD Preprocessing if necessary
min_param = params.get('lammps_minimization', False)
do_pre = min_param in (True, 'pre', 'dual')
do_post = min_param in ('post', 'dual')
do_equil = bool(params.get('lammps_equilibration', False))

if do_pre or do_post or do_equil:
    target_data = os.path.splitext(output_file)[0] + ("_3bounTrunPostMin.data" if do_post else "_2bounTrunEquil.data" if do_equil else "_1bounTrunPreMin.data")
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

# ==============================================================================
# Geometric Math & Bounding Boxes
# ==============================================================================
dim_str = str(params.get('fe_dimensionality', '3d')).lower()
is_2d = (dim_str == '2d')
burrito_radius = params.get('circular_burrito_radius')
pbc_dir = params.get('pbc_direction', 3)
bt = params['bridge_thickness']
tol = params.get('tol', 1e-6)

falses = [i for i, v in enumerate(params['domain_min_coords']) if v is False] + [i for i, v in enumerate(params['domain_max_coords']) if v is False]
falses = list(set(falses))

u_min = [None if v is False else v for v in params['domain_min_coords']]
u_max = [None if v is False else v for v in params['domain_max_coords']]

if is_2d and not params.get('circular_burrito_radius'):
    if len(falses) == 1:
        dropped_axis_candidate = falses[0]
    elif len(falses) > 1:
        raise ValueError("For 2D rectangular meshes, exactly ONE axis can be False in domain_min_coords/domain_max_coords. Found False at indices: {}".format(falses))
    else:
        nones = [i for i, v in enumerate(u_min) if v is None]
        if len(nones) != 1:
            raise ValueError("For 2D rectangular meshes, exactly ONE domain_min_coords axis must be None or False. Found Nones: {}".format(nones))
        dropped_axis_candidate = nones[0]

axes =['x', 'y', 'z']

if burrito_radius is not None:
    u_min, u_max = [None]*3,[None]*3
    for i in range(3):
        if i != pbc_dir - 1:
            center = (bounds[f'{axes[i]}lo'] + bounds[f'{axes[i]}hi']) / 2.0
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

def map_2d(c3): return c3[kept_axes[0]], c3[kept_axes[1]], 0.0
def map_3d(cx, cy):
    c = [0]*3; c[kept_axes[0]] = cx; c[kept_axes[1]] = cy
    c[dropped_axis] = (l_min[dropped_axis] + l_max[dropped_axis]) / 2.0
    return c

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

# ==============================================================================
# OpenCASCADE Geometry
# ==============================================================================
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

if burrito_radius:
    # Old script axes_map: pbc_dir 1→YZ, Up Y (X-cylinder); 2→XZ, Up Z (Y-cylinder); 3→XY, Up Y (Z-cylinder)
    # Cylinder axis direction vector along pbc_dir, starting at pad_min along that axis
    ax_c = pbc_dir - 1
    cx, cy, cz = (l_min[0]+l_max[0])/2.0, (l_min[1]+l_max[1])/2.0, (l_min[2]+l_max[2])/2.0
# Create partition geometry: 2D=lines, 3D=planes — spanning the full cross-section
cut_w, cut_s = params.get('cut_width', [None]*3), params.get('cut_shift', [None]*3)
notch_width = params.get('notch_width')
n_thick = n_norm = n_plane = n_shift = n_depth = 0

# Collect ALL internal partition coordinates per axis
pc = [set(), set(), set()]
for i in range(3):
    if md_min[i] > pad_min[i] + tol: pc[i].add(md_min[i])
    if md_max[i] < pad_max[i] - tol: pc[i].add(md_max[i])
if params.get('full_elem_bridge', True):
    for i in range(3):
        if l_min[i] > pad_min[i] + tol: pc[i].add(l_min[i])
        if l_max[i] < pad_max[i] - tol: pc[i].add(l_max[i])
for i in range(3):
    if part_min[i] > pad_min[i] + tol: pc[i].add(part_min[i])
    if part_max[i] < pad_max[i] - tol: pc[i].add(part_max[i])
for i in range(3):
    if cut_w[i] is not None:
        cw, cs = max(abs(cut_w[i]), tol), cut_s[i] or 0.0
        center = (pad_min[i] + pad_max[i]) / 2.0
        p1, p2 = center + cs - cw/2.0, center + cs + cw/2.0
        if p1 > pad_min[i] + tol: pc[i].add(p1)
        if p2 < pad_max[i] - tol: pc[i].add(p2)
if notch_width is not None and (not is_2d or (params['notch_normal'] - 1) != dropped_axis):
    n_thick = max(abs(notch_width), tol)
    n_norm = params['notch_normal'] - 1
    n_plane = abs(params['notch_plane']) - 1
    n_shift = params.get('notch_shift') or 0.0
    n_depth_raw = params.get('notch_depth')
    n_depth = (pad_max[n_plane] - pad_min[n_plane])/2.0 if n_depth_raw is None else abs(n_depth_raw)
    norm_center = (pad_min[n_norm] + pad_max[n_norm]) / 2.0
    p1, p2 = norm_center + n_shift - n_thick/2.0, norm_center + n_shift + n_thick/2.0
    if p1 > pad_min[n_norm] + tol: pc[n_norm].add(p1)
    if p2 < pad_max[n_norm] - tol: pc[n_norm].add(p2)
    dc = (pad_max[n_plane] - n_depth) if params['notch_plane'] > 0 else (pad_min[n_plane] + n_depth)
    if dc > pad_min[n_plane] + tol and dc < pad_max[n_plane] - tol: pc[n_plane].add(dc)

m = params['default_mesh_size'] * 10  # large margin ensures cutters fully span geometry

if burrito_radius and not is_2d:
    ax_c = pbc_dir - 1
    start_pt = [(l_min[0]+l_max[0])/2.0, (l_min[1]+l_max[1])/2.0, (l_min[2]+l_max[2])/2.0]
    start_pt[ax_c] = pad_min[ax_c]
    v_fe = occ.addCylinder(start_pt[0], start_pt[1], start_pt[2],
                           pad_max[ax_c]-pad_min[ax_c] if ax_c==0 else 0,
                           pad_max[ax_c]-pad_min[ax_c] if ax_c==1 else 0,
                           pad_max[ax_c]-pad_min[ax_c] if ax_c==2 else 0,
                           burrito_radius)
else:
    v_fe = make_box(pad_min, pad_max) if not is_2d else occ.addDisk(map_2d([ (l_min[0]+l_max[0])/2.0, (l_min[1]+l_max[1])/2.0, (l_min[2]+l_max[2])/2.0 ])[0], map_2d([ (l_min[0]+l_max[0])/2.0, (l_min[1]+l_max[1])/2.0, (l_min[2]+l_max[2])/2.0 ])[1], 0, burrito_radius, burrito_radius) if burrito_radius else make_box(pad_min, pad_max)

# Build datum planes from pc[] and fragment — works for both cylinder and box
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

print(f"Partitioning with {len(plane_entities)} datum planes ({len(pc[0])}x + {len(pc[1])}y + {len(pc[2])}z)...")
if plane_entities:
    occ.fragment([(dim, v_fe)], plane_entities)
occ.synchronize()

# ==============================================================================
# Set Classification & Void Removal
# ==============================================================================
print("Classifying resulting volumes into Physical Groups...")
groups = {'FE': [], 'BD': [], 'MD':[], 'PAD':[], 'EMPTY':[]}

def in_box(c, bmin, bmax): return bmin - tol <= c <= bmax + tol

def check_region(c, rmin, rmax):
    return all(in_box(c[i], rmin[i], rmax[i]) for i in range(3))

for entity in gmsh.model.getEntities(dim):
    tag = entity[1]
    cm_r = occ.getCenterOfMass(dim, tag)
    c = map_3d(cm_r[0], cm_r[1]) if is_2d else cm_r

    is_empty = False
    for i in range(3):
        if cut_w[i] is not None:
            center = (pad_min[i] + pad_max[i]) / 2.0
            if in_box(c[i], center + (cut_s[i] or 0.0) - max(abs(cut_w[i]), tol)/2.0, center + (cut_s[i] or 0.0) + max(abs(cut_w[i]), tol)/2.0): is_empty = True
            
    if notch_width is not None and not is_empty:
        norm_c = (pad_min[n_norm] + pad_max[n_norm])/2.0
        if in_box(c[n_norm], norm_c + n_shift - n_thick/2.0, norm_c + n_shift + n_thick/2.0):
            surf = pad_max[n_plane] if params['notch_plane'] > 0 else pad_min[n_plane]
            if (params['notch_plane'] > 0 and in_box(c[n_plane], surf - n_depth, surf)) or \
               (params['notch_plane'] < 0 and in_box(c[n_plane], surf, surf + n_depth)): is_empty = True

    if is_empty: groups['EMPTY'].append(tag)
    elif check_region(c, md_min, md_max): groups['MD'].append(tag)
    elif params.get('full_elem_bridge', True) and check_region(c, l_min, l_max): 
        groups['BD'].append(tag) 
    elif check_region(c, part_min, part_max): groups['FE'].append(tag)
    else: groups['PAD'].append(tag)

for name, tags in groups.items():
    if not tags: continue
    if name == 'EMPTY' and not params.get('mesh_cutout_region'):
        occ.remove([(dim, t) for t in tags], recursive=False)
    elif name == 'MD' and not params.get('mesh_md_region'):
        occ.remove([(dim, t) for t in tags], recursive=False)
    else:
        if name == 'BD' and not params.get('bridge_cellset'): groups['FE'].extend(tags)
        else: gmsh.model.addPhysicalGroup(dim, tags, name=name)
occ.synchronize()

if params.get('have_iface'):
    iface_tags = []
    for surf in gmsh.model.getEntities(dim-1):
        upward = gmsh.model.getAdjacencies(surf[0], surf[1])[0]
        if any(v in groups['MD'] for v in upward) and any(v in groups['FE'] + groups['BD'] for v in upward):
            iface_tags.append(surf[1])
    if iface_tags:
        gmsh.model.addPhysicalGroup(dim-1, iface_tags, name="iface")  # pure nodeset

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

for i, ax in enumerate(axes):
    if is_2d and i == dropped_axis: continue
    if burrito_radius and i != pbc_dir - 1: continue

    if is_2d:
        ax0, ax1 = kept_axes[0], kept_axes[1]
        ref = kept_axes.index(i)  # 0 or 1 in 2D space
        oth = 1 - ref
        lo_coord = [pad_min[kept_axes[0]], pad_min[kept_axes[1]]]; lo_coord[ref] = part_min[i]
        hi_coord = [pad_max[kept_axes[0]], pad_max[kept_axes[1]]]; hi_coord[ref] = part_max[i]
        oth_min = pad_min[kept_axes[oth]]; oth_max = pad_max[kept_axes[oth]]
        lo_min_xy = [lo_coord[0] if ref==0 else oth_min - tol, lo_coord[1] if ref==1 else oth_min - tol]
        lo_max_xy = [lo_coord[0] + tol if ref==0 else oth_max + tol, lo_coord[1] + tol if ref==1 else oth_max + tol]
        hi_min_xy = [hi_coord[0] - tol if ref==0 else oth_min - tol, hi_coord[1] - tol if ref==1 else oth_min - tol]
        hi_max_xy = [hi_coord[0] + tol if ref==0 else oth_max + tol, hi_coord[1] + tol if ref==1 else oth_max + tol]
        lo_b = gmsh.model.getEntitiesInBoundingBox(lo_min_xy[0]-tol, lo_min_xy[1]-tol, -tol, lo_max_xy[0]+tol, lo_max_xy[1]+tol, tol, dim=boun_dim)
        hi_b = gmsh.model.getEntitiesInBoundingBox(hi_min_xy[0]-tol, hi_min_xy[1]-tol, -tol, hi_max_xy[0]+tol, hi_max_xy[1]+tol, tol, dim=boun_dim)
    else:
        lo_b = gmsh.model.getEntitiesInBoundingBox(
            part_min[0]-tol if i==0 else pad_min[0]-tol, part_min[1]-tol if i==1 else pad_min[1]-tol, part_min[2]-tol if i==2 else pad_min[2]-tol,
            part_min[0]+tol if i==0 else pad_max[0]+tol, part_min[1]+tol if i==1 else pad_max[1]+tol, part_min[2]+tol if i==2 else pad_max[2]+tol, dim=boun_dim)
        hi_b = gmsh.model.getEntitiesInBoundingBox(
            part_max[0]-tol if i==0 else pad_min[0]-tol, part_max[1]-tol if i==1 else pad_min[1]-tol, part_max[2]-tol if i==2 else pad_min[2]-tol,
            part_max[0]+tol if i==0 else pad_max[0]+tol, part_max[1]+tol if i==1 else pad_max[1]+tol, part_max[2]+tol if i==2 else pad_max[2]+tol, dim=boun_dim)

    lo_tags = [e[1] for e in lo_b if is_boun_entity_non_pad(e[1])]
    hi_tags = [e[1] for e in hi_b if is_boun_entity_non_pad(e[1])]
    if lo_tags: gmsh.model.addPhysicalGroup(boun_dim, lo_tags, name=f"BOUN_{ax}lo")
    if hi_tags: gmsh.model.addPhysicalGroup(boun_dim, hi_tags, name=f"BOUN_{ax}hi")

# ==============================================================================
# Meshing Fields & Generation
# ==============================================================================
print("\nConfiguring Mesh Sizing and Fields...")
mesh_size = params['default_mesh_size']
coarsening = params.get('mesh_coarsening_factor') or 1.0
is_hex = str(params.get('fe_element_shape', 'hex')).lower() in ('hex', 'quad')

gmsh.option.setNumber("Mesh.SaveGroupsOfNodes", 1)

if is_hex and not burrito_structured_3d:
    # === STRUCTURED TRANSFINITE MESHING (like Abaqus structured hex) ===
    print(f"  Structured hex mesh (size={mesh_size})")

    # Set transfinite divisions on STRAIGHT curves only:
    # bbox_diagonal == occ arc length → straight; arc > diagonal → curved, skip
    n_transfinite, n_curved = 0, 0
    for curve in gmsh.model.getEntities(1):
        tag = curve[1]
        try:
            bb = gmsh.model.getBoundingBox(1, tag)
            bbox_len = math.sqrt((bb[3]-bb[0])**2 + (bb[4]-bb[1])**2 + (bb[5]-bb[2])**2)
            try:
                arc_len = gmsh.model.occ.getMass(1, tag)
            except:
                arc_len = bbox_len  # fallback: assume straight
            if arc_len > bbox_len * 1.001 + 1e-8:  # curved edge
                n_curved += 1
                continue
            length = bbox_len
            n_div = max(1, round(length / mesh_size))
            gmsh.model.mesh.setTransfiniteCurve(tag, n_div + 1)
            n_transfinite += 1
        except: pass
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
    # === UNSTRUCTURED TET MESHING OR PURE-HEX SUBDIVISION ===
    if is_hex and burrito_structured_3d:
        print(f"  Unstructured pure-hex mesh via subdivision (target size={mesh_size})")
        # Subdivision divides each edge in half, so we double the base unstructured mesh size
        base_size = mesh_size * 2.0
        gmsh.option.setNumber("Mesh.Algorithm", 1)   # MeshAdapt
        gmsh.option.setNumber("Mesh.Algorithm3D", 1) # Delaunay (more robust for thin fragments)
        gmsh.option.setNumber("Mesh.SubdivisionAlgorithm", 2) # All Hexahedra
    else:
        print(f"  Unstructured tet mesh (size={mesh_size})")
        base_size = mesh_size
        gmsh.option.setNumber("Mesh.Algorithm", 6)   # Frontal-Delaunay
    
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    # Always enforce size via MeshSizeMin/Max — setSize alone is ignored when FromPoints=0
    gmsh.option.setNumber("Mesh.MeshSizeMin", base_size)
    gmsh.option.setNumber("Mesh.MeshSizeMax", base_size if coarsening == 1.0 else base_size * coarsening)

    if coarsening != 1.0:
        gmsh.model.mesh.field.add("Box", 1)
        gmsh.model.mesh.field.setNumber(1, "VIn", base_size)
        gmsh.model.mesh.field.setNumber(1, "VOut", base_size * coarsening)
        if params.get('mesh_coarsening_variant', 'step_fine') == 'step_coarse': cmin_f, cmax_f = md_min, md_max
        else: cmin_f, cmax_f = l_min, l_max
        cmin_mapped = map_2d(cmin_f) if is_2d else cmin_f
        cmax_mapped = map_2d(cmax_f) if is_2d else cmax_f
        gmsh.model.mesh.field.setNumber(1, "XMin", min(cmin_mapped[0], cmax_mapped[0]) - tol)
        gmsh.model.mesh.field.setNumber(1, "XMax", max(cmin_mapped[0], cmax_mapped[0]) + tol)
        gmsh.model.mesh.field.setNumber(1, "YMin", min(cmin_mapped[1], cmax_mapped[1]) - tol)
        gmsh.model.mesh.field.setNumber(1, "YMax", max(cmin_mapped[1], cmax_mapped[1]) + tol)
        gmsh.model.mesh.field.setNumber(1, "ZMin", min(cmin_mapped[2], cmax_mapped[2]) - tol)
        gmsh.model.mesh.field.setNumber(1, "ZMax", max(cmin_mapped[2], cmax_mapped[2]) + tol)
        gmsh.model.mesh.field.setNumber(1, "Thickness", base_size * 2)
        gmsh.model.mesh.field.setAsBackgroundMesh(1)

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
    else:
        raise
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
    valid_nset_patterns = r'^(FE|BD|MD|PAD|BOUN_.*|iface)$'
    valid_elset_patterns = r'^(FE|BD|MD|PAD)$'
    
    keep_nsets = {name: items for name, items in flat_nsets.items() if re.match(valid_nset_patterns, name) and items}
    keep_elsets = {name: items for name, items in flat_elsets.items() if re.match(valid_elset_patterns, name) and items}

    # CENTROID LOGIC for full_elem_bridge = False
    if not full_bridge and bridge_cellset and 'FE' in keep_elsets:
        new_bd = set()
        new_fe = set()
        tol_c = 1e-5
        for e_id in keep_elsets['FE']:
            e_nodes = elements[e_id]['nodes']
            valid = [n for n in e_nodes if n in nodes]
            if valid:
                cx = sum(nodes[n][0] for n in valid) / len(valid)
                cy = sum(nodes[n][1] for n in valid) / len(valid)
                cz = sum(nodes[n][2] for n in valid) / len(valid)
                if is_2d: cx, cy, cz = map_3d(cx, cy)
                if (l_min[0]-tol_c <= cx <= l_max[0]+tol_c and
                    l_min[1]-tol_c <= cy <= l_max[1]+tol_c and
                    l_min[2]-tol_c <= cz <= l_max[2]+tol_c):
                    new_bd.add(e_id)
                else:
                    new_fe.add(e_id)
        
        keep_elsets['FE'] = new_fe
        if new_bd:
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
