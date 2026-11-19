import sys
import os
import json
import time
import re
from collections import OrderedDict
import glob
import shutil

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
        self.stdout.write(data)
    def flush(self):
        self.file.flush()
        self.stdout.flush()

# --- Data Structures for LAMMPS File ---
class AtomStyleInfo:
    def __init__(self, style_name, id_idx, mol_id_idx, type_idx, q_idx, x_idx, y_idx, z_idx):
        self.style_name = style_name
        self.id_idx = id_idx
        self.mol_id_idx = mol_id_idx
        self.type_idx = type_idx
        self.q_idx = q_idx
        self.x_idx = x_idx
        self.y_idx = y_idx
        self.z_idx = z_idx

class LammpsData:
    def __init__(self):
        self.initial_comment = ""
        self.header_counts = OrderedDict()
        self.box_bounds_lines = []
        self.box_dims = {}
        self.atom_style_info = None
        self.section_headers = {}
        self.atoms = []
        self.bonds = []
        self.velocities = []
        self.masses = []
        self.other_sections = OrderedDict()

# --- LAMMPS File Parsing ---
def _determine_atom_style_info(atom_section_header_line):
    parts = atom_section_header_line.split('#', 1)
    style = parts[1].strip().lower() if len(parts) > 1 else "atomic"
    
    mol_id_idx = 2 if 'molecular' in style or 'full' in style else None
    type_idx = 3 if mol_id_idx is not None else 2
    current_idx = type_idx + 1

    q_idx = current_idx if 'charge' in style or 'full' in style else None
    if q_idx is not None: current_idx += 1

    return AtomStyleInfo(style, 1, mol_id_idx, type_idx, q_idx, current_idx, current_idx + 1, current_idx + 2)

def _parse_atom_line(line_str, style_info):
    parts = line_str.split()
    try:
        atom = {
            'id': int(parts[style_info.id_idx-1]),
            'type': int(parts[style_info.type_idx-1]),
            'x': float(parts[style_info.x_idx-1]),
            'y': float(parts[style_info.y_idx-1]),
            'z': float(parts[style_info.z_idx-1]),
            'original_parts': parts
        }
        if style_info.mol_id_idx is not None: atom['mol_id'] = int(parts[style_info.mol_id_idx-1])
        if style_info.q_idx is not None: atom['q'] = float(parts[style_info.q_idx-1])
        return atom
    except (ValueError, IndexError):
        return None

def _parse_lammps_data(filepath):
    data = LammpsData()
    with open(filepath, 'r') as f:
        lines = f.readlines()
    
    data.initial_comment = lines[0].strip()
    
    header_keywords = ["atoms", "bonds", "angles", "dihedrals", "impropers", "atom types", "bond types", "angle types", "dihedral types", "improper types"]
    known_sections = ["Masses", "Atoms", "Velocities", "Bonds", "Angles", "Dihedrals", "Impropers", "Pair Coeffs", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs", "Improper Coeffs", "PairIJ Coeffs"]
    modifiable_sections = ["Atoms", "Bonds", "Velocities", "Masses"]
    
    current_section_name = None
    line_iter = iter(lines[1:])
    for line in line_iter:
        ln = line.strip()
        if not ln: continue
        words = ln.split()

        try:
            potential_kw = " ".join(words[1:])
            if potential_kw in header_keywords:
                data.header_counts[potential_kw] = int(words[0])
                current_section_name = None
                continue
        except (ValueError, IndexError):
            pass

        if any(s in ln for s in ["xlo xhi", "ylo yhi", "zlo zhi"]):
            data.box_bounds_lines.append(ln)
            if len(words) >= 4:
                try:
                    lo_val, hi_val = float(words[0]), float(words[1])
                    if "xlo xhi" in ln: data.box_dims['x'] = [lo_val, hi_val]
                    elif "ylo yhi" in ln: data.box_dims['y'] = [lo_val, hi_val]
                    elif "zlo zhi" in ln: data.box_dims['z'] = [lo_val, hi_val]
                except ValueError:
                    pass
            current_section_name = None
            continue

        section_header_candidate = ln.split('#')[0].strip()
        if section_header_candidate in known_sections:
            current_section_name = section_header_candidate
            data.section_headers[current_section_name] = ln
            if current_section_name not in modifiable_sections:
                data.other_sections[current_section_name] = []
            continue

        if current_section_name:
            if current_section_name == "Atoms":
                if data.atom_style_info is None:
                    data.atom_style_info = _determine_atom_style_info(data.section_headers["Atoms"])
                atom_obj = _parse_atom_line(ln, data.atom_style_info)
                if atom_obj: data.atoms.append(atom_obj)
            elif current_section_name == "Bonds":
                data.bonds.append([int(p) for p in words[:4]])
            elif current_section_name == "Velocities":
                data.velocities.append([int(words[0])] + [float(p) for p in words[1:4]])
            elif current_section_name == "Masses":
                data.masses.append(words[:2])
            else:
                data.other_sections[current_section_name].append(ln)
    return data

PREVIEW_TYPE_MODES = ('unique', 'anchor_unique', 'joint')


def _charge_signature(data):
    """Distinct charges per source type, used to keep joint preview types physically distinct."""
    style = data.atom_style_info
    if style is None or style.q_idx is None:
        return {}
    charges = {}
    for atom in data.atoms:
        if 'q' in atom:
            charges.setdefault(atom['type'], set()).add(round(float(atom['q']), 4))
    return {old_type: tuple(sorted(values)) for old_type, values in charges.items()}


def _is_anchor_mass(mass, anchor_mass):
    return abs(mass - anchor_mass) <= 1e-6 * max(abs(anchor_mass), abs(mass))


def _preview_type_key(mode, source, domain_index, old_type, mass, is_generated, is_anchor, charge_sig, original_old_count):
    """Type identity in the joint preview file, per merged_visualization_types."""
    if mode == 'unique':
        return (source, old_type, mass, domain_index if is_generated else None)
    if mode == 'anchor_unique':
        return ('anchor', domain_index) if is_anchor else (old_type, mass)
    if is_generated:
        return ('generated', old_type - original_old_count, mass, charge_sig)
    return ('original', mass, charge_sig)


def _combine_md_for_visualization(paths, sources, types_mode='joint', anchor_mass=1.0e-50):
    """Combine supported, matching MD layouts without asserting potential compatibility."""
    if types_mode not in PREVIEW_TYPE_MODES:
        raise ValueError('merged_visualization_types={!r} is invalid; use one of {}.'.format(
            types_mode, ', '.join(PREVIEW_TYPE_MODES)))
    print("Merged preview atom types: '{}'".format(types_mode))
    datasets = [_parse_lammps_data(path) for path in paths]
    if not datasets or len(datasets) != len(sources):
        raise ValueError('Expected one source filename per prepared MD domain.')
    styles = [d.atom_style_info.style_name if d.atom_style_info else None for d in datasets]
    if len(set(styles)) == 1 and styles[0] in ('atomic', 'charge', 'molecular', 'full'):
        output_style = styles[0]
    elif set(styles) <= {'charge', 'full'} and len({os.path.normcase(os.path.abspath(source)) for source in sources}) == 1:
        output_style = 'full'
    else:
        raise ValueError('Unsupported or mismatched MD atom styles: {}'.format(styles))
    combined = LammpsData()
    combined.initial_comment = 'Combined FE/MD visualization only; not a simulation input'
    combined.atom_style_info = _determine_atom_style_info('Atoms # ' + output_style)
    combined.section_headers = {'Atoms': 'Atoms # ' + output_style, 'Masses': 'Masses'}
    combined.other_sections = OrderedDict((name, []) for name in ('Angles', 'Dihedrals', 'Impropers'))
    type_map, mass_map, original_types = {}, {}, {}
    for source in sources:
        source = os.path.normcase(os.path.abspath(source))
        if source not in original_types:
            original_types[source] = _parse_lammps_data(source).header_counts.get('atom types', 0)
    next_ids = {'atom': 0, 'molecule': 0, 'bond': 0, 'angle': 0, 'dihedral': 0, 'improper': 0}
    topology_types = {}
    topology = [('Bonds', 2, 'bond'), ('Angles', 3, 'angle'), ('Dihedrals', 4, 'dihedral'), ('Impropers', 4, 'improper')]
    include_velocities = any(d.velocities for d in datasets)
    for domain_index, (data, source) in enumerate(zip(datasets, sources)):
        source = os.path.normcase(os.path.abspath(source))
        masses = {int(m[0]): m[1] for m in data.masses}
        charge_sigs = _charge_signature(data) if types_mode == 'joint' else {}
        atom_ids, molecule_ids = {}, {}
        velocities = {v[0]: v[1:] for v in data.velocities}
        info = data.atom_style_info
        for atom in data.atoms:
            old_id, old_type = atom['id'], atom['type']
            if old_id in atom_ids or old_type not in masses:
                raise ValueError('Duplicate atom ID or missing mass in MD domain.')
            mass = float(masses[old_type])
            key = _preview_type_key(types_mode, source, domain_index, old_type, mass,
                                    old_type > original_types[source],
                                    _is_anchor_mass(mass, anchor_mass),
                                    charge_sigs.get(old_type),
                                    original_types[source])
            if key not in type_map:
                type_map[key] = len(type_map) + 1
                mass_map[type_map[key]] = masses[old_type]
            next_ids['atom'] += 1
            atom_ids[old_id] = next_ids['atom']
            parts = list(atom['original_parts'])
            if info.style_name == 'charge' and output_style == 'full':
                parts.insert(1, '0')
            output_info = combined.atom_style_info
            parts[output_info.id_idx-1] = str(next_ids['atom'])
            parts[output_info.type_idx-1] = str(type_map[key])
            if output_info.mol_id_idx is not None:
                old_mol = int(parts[output_info.mol_id_idx-1])
                if old_mol > 0 and old_mol not in molecule_ids:
                    next_ids['molecule'] += 1
                    molecule_ids[old_mol] = next_ids['molecule']
                parts[output_info.mol_id_idx-1] = str(molecule_ids.get(old_mol, 0))
            combined.atoms.append(_parse_atom_line(' '.join(parts), output_info))
            if include_velocities:
                combined.velocities.append([next_ids['atom']] + velocities.get(old_id, [0.0, 0.0, 0.0]))
        for section, atom_count, kind in topology:
            entries = data.bonds if section == 'Bonds' else data.other_sections.get(section, [])
            for entry in entries:
                fields = list(map(int, entry if section == 'Bonds' else entry.split()))
                if len(fields) != atom_count + 2 or any(atom not in atom_ids for atom in fields[2:]):
                    raise ValueError('Unsupported or inconsistent {} topology.'.format(section))
                type_key = (source, kind, fields[1])
                if type_key not in topology_types:
                    topology_types[type_key] = 1 + max([v for k, v in topology_types.items() if k[1] == kind] or [0])
                next_ids[kind] += 1
                remapped = [next_ids[kind], topology_types[type_key]] + [atom_ids[a] for a in fields[2:]]
                if section == 'Bonds': combined.bonds.append(remapped)
                else: combined.other_sections[section].append(' '.join(map(str, remapped)))
            if entries: combined.section_headers[section] = section
        for axis in ('x', 'y', 'z'):
            lo, hi = data.box_dims[axis]
            if axis not in combined.box_dims: combined.box_dims[axis] = [lo, hi]
            else:
                combined.box_dims[axis][0] = min(combined.box_dims[axis][0], lo)
                combined.box_dims[axis][1] = max(combined.box_dims[axis][1], hi)
    combined.masses = [[str(k), str(v)] for k, v in sorted(mass_map.items())]
    combined.box_bounds_lines = ['{} {} {}lo {}hi'.format(*(combined.box_dims[axis] + [axis, axis])) for axis in ('x', 'y', 'z')]
    combined.header_counts['atoms'] = len(combined.atoms)
    combined.header_counts['atom types'] = len(combined.masses)
    for section, _, kind in topology:
        entries = combined.bonds if section == 'Bonds' else combined.other_sections[section]
        if entries:
            combined.header_counts[kind + 's'] = len(entries)
            combined.header_counts[kind + ' types'] = max(v for k, v in topology_types.items() if k[1] == kind)
    if combined.velocities: combined.section_headers['Velocities'] = 'Velocities'
    return combined

# --- FE Mesh Data Extraction ---
def _parse_inp_file(filepath):
    """Robustly parse .inp file for nodes, elements, and element sets, including generate."""
    nodes, elements, elsets = {}, {}, {}
    in_node_section, in_element_section, in_elset_section = False, False, False
    current_elset_name = None
    current_elem_type = None
    elset_generate_mode = False

    with open(filepath, 'r') as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith('**'):
                continue

            if stripped.startswith('*'):
                in_node_section, in_element_section, in_elset_section = False, False, False
                lowered_line = stripped.lower()
                
                if lowered_line.startswith('*node'):
                    in_node_section = True
                elif lowered_line.startswith('*element'):
                    in_element_section = True
                    match = re.search(r'type=([a-zA-Z0-9_]+)', stripped, re.IGNORECASE)
                    if match:
                        current_elem_type = match.group(1).upper()
                    else:
                        current_elem_type = None
                elif lowered_line.startswith('*elset'):
                    in_elset_section = True
                    # Check for generate parameter
                    elset_generate_mode = 'generate' in lowered_line
                    
                    match = re.search(r'elset=([^,]+)', stripped, re.IGNORECASE)
                    if match:
                        current_elset_name = match.group(1).strip()
                        if current_elset_name not in elsets:
                            elsets[current_elset_name] = set()
                    else:
                        current_elset_name = None
                continue
            
            if in_node_section:
                parts = [p.strip() for p in stripped.split(',')]
                try:
                    if len(parts) >= 4:
                        nodes[int(parts[0])] = [float(p) for p in parts[1:4]]
                    elif len(parts) == 3:
                        nodes[int(parts[0])] = [float(parts[1]), float(parts[2])]
                except ValueError:
                    pass
            elif in_element_section:
                parts = [p.strip() for p in stripped.split(',')]
                try:
                    elem_id = int(parts[0])
                    elem_nodes = [int(p) for p in parts[1:] if p]
                    if current_elem_type:
                        elem_type = current_elem_type
                    else:
                        elem_type = 'C3D8' if len(elem_nodes) == 8 else 'C3D4' if len(elem_nodes) == 4 else 'C3D6' if len(elem_nodes) == 6 else None
                    elements[elem_id] = {'type': elem_type, 'nodes': elem_nodes}
                except ValueError:
                    pass
            elif in_elset_section and current_elset_name:
                parts = [p.strip() for p in stripped.split(',') if p.strip()]
                if elset_generate_mode:
                    # Syntax: start, end, increment
                    if len(parts) == 3:
                        try:
                            start, end, inc = int(parts[0]), int(parts[1]), int(parts[2])
                            elsets[current_elset_name].update(range(start, end + 1, inc))
                        except ValueError:
                            pass
                else:
                    # Standard list of IDs
                    elsets[current_elset_name].update(int(p) for p in parts if p.isdigit())
                
    return nodes, elements, elsets

def _collect_sets(all_sets, prefix):
    """Union of element IDs in sets named exactly `prefix` or `{prefix}<n>`."""
    out = set()
    for name, ids in all_sets.items():
        if name == prefix or (name.startswith(prefix) and name[len(prefix):].isdigit()):
            out.update(ids)
    return out


def _extract_fe_mesh_data(all_nodes, all_elements, all_sets, cellset_names):
    EDGE_CONNECTIVITY = {
        'C3D8': [(0,1), (1,2), (2,3), (3,0), (4,5), (5,6), (6,7), (7,4), (0,4), (1,5), (2,6), (3,7)],
        'C3D6': [(0,1), (1,2), (2,0), (3,4), (4,5), (5,3), (0,3), (1,4), (2,5)],
        'C3D4': [(0,1), (1,2), (2,0), (0,3), (1,3), (2,3)],
        'CPE4': [(0,1), (1,2), (2,3), (3,0)],
        'CPE3': [(0,1), (1,2), (2,0)],
        'CPS4': [(0,1), (1,2), (2,3), (3,0)],  # Gmsh plane-stress quad
        'CPS3': [(0,1), (1,2), (2,0)],           # Gmsh plane-stress tri
        'CPS4R': [(0,1), (1,2), (2,3), (3,0)],
        'CPE4R': [(0,1), (1,2), (2,3), (3,0)],
    }
    
    relevant_elems = set()
    for name in cellset_names:
        if name in all_sets:
            relevant_elems.update(all_sets[name])

    fe_nodes, fe_edges = set(), set()
    for elem_id in relevant_elems:
        if elem_id not in all_elements: continue
        element = all_elements[elem_id]
        fe_nodes.update(element['nodes'])
        connectivity = EDGE_CONNECTIVITY.get(element['type'])
        if connectivity:
            for i, j in connectivity:
                try:
                    n1, n2 = element['nodes'][i], element['nodes'][j]
                    fe_edges.add(tuple(sorted((n1, n2))))
                except IndexError:
                    pass
    
    return sorted(list(fe_nodes)), sorted(list(fe_edges))

# --- LAMMPS File Writing ---
def _create_fe_atom_line(id, type_id, coords, style_info, template_parts):
    num_cols = len(template_parts)
    parts = ['0'] * num_cols
    
    parts[style_info.id_idx - 1] = str(id)
    parts[style_info.type_idx - 1] = str(type_id)
    if style_info.mol_id_idx is not None: parts[style_info.mol_id_idx - 1] = "0"
    if style_info.q_idx is not None: parts[style_info.q_idx - 1] = "0.0"
    # Ensure we have exactly 3 coordinates (pad with 0.0 if 2D)
    full_coords = [0.0, 0.0, 0.0]
    for i in range(min(len(coords), 3)):
        full_coords[i] = coords[i]
        
    parts[style_info.x_idx - 1] = "{:.15g}".format(full_coords[0])
    parts[style_info.y_idx - 1] = "{:.15g}".format(full_coords[1])
    parts[style_info.z_idx - 1] = "{:.15g}".format(full_coords[2])
    
    return " ".join(parts)

def _write_json_atomic(path, data):
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(data, f, indent=4)
    os.replace(tmp, path)


def _write_modified_lammps_file(output_filepath, data, new_atoms, new_bonds, new_velocities, new_atom_type, new_bond_type):
    with open(output_filepath, "w") as f:
        f.write(data.initial_comment + "\n\n")
        
        data.header_counts["atoms"] = data.header_counts.get("atoms", 0) + len(new_atoms)
        data.header_counts["bonds"] = data.header_counts.get("bonds", 0) + len(new_bonds)
        data.header_counts["atom types"] = max(data.header_counts.get("atom types", 0), new_atom_type)
        data.header_counts["bond types"] = max(data.header_counts.get("bond types", 0), new_bond_type)
        for key, val in data.header_counts.items(): f.write("{} {}\n".format(val, key))
        
        f.write("\n" + "\n".join(data.box_bounds_lines) + "\n\n")

        section_order = ["Masses", "Pair Coeffs", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs", "Improper Coeffs", "Atoms", "Velocities", "Bonds", "Angles", "Dihedrals", "Impropers"]
        
        for section in section_order:
            if section in data.section_headers or (section in ["Bonds", "Velocities"] and (data.bonds or data.velocities or new_bonds or new_velocities)):
                if section not in data.section_headers: data.section_headers[section] = section
                header_line = data.section_headers[section]
                
                has_content = False
                if section == "Masses" or section == "Atoms": has_content = True
                elif section == "Bonds": has_content = bool(data.bonds or new_bonds)
                elif section == "Velocities": has_content = bool(data.velocities or new_velocities)
                elif section in data.other_sections: has_content = bool(data.other_sections[section])

                if has_content:
                    f.write(header_line + "\n\n")
                    if section == "Masses":
                        for mass_entry in data.masses: f.write(" ".join(mass_entry) + "\n")
                        f.write("{} 1.0e-50\n".format(new_atom_type))
                    elif section == "Atoms":
                        for atom in sorted(data.atoms, key=lambda x: x['id']): f.write(" ".join(atom['original_parts']) + "\n")
                        if new_atoms: f.write("\n".join(new_atoms) + "\n")
                    elif section == "Velocities":
                        for v in sorted(data.velocities, key=lambda x: x[0]): f.write("{} {:.8e} {:.8e} {:.8e}\n".format(*v))
                        if new_velocities: f.write("\n".join(new_velocities) + "\n")
                    elif section == "Bonds":
                        for bond in sorted(data.bonds, key=lambda x: x[0]): f.write(" ".join(map(str, bond)) + "\n")
                        if new_bonds: f.write("\n".join(new_bonds) + "\n")
                    elif section in data.other_sections:
                        f.write("\n".join(data.other_sections[section]) + "\n")
                    f.write("\n")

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

# --- Main Function ---
def run_femd_merger():
    try:
        if len(sys.argv) > 1:
            with open(sys.argv[1], 'r') as f: params = json.load(f)
            _thin_axis, _file_mode = _resolve_fe_extents(params)
            preview_mode = str(params.get('merged_visualization_types', 'joint'))
            if preview_mode not in PREVIEW_TYPE_MODES:
                raise ValueError('merged_visualization_types={!r} is invalid; use one of {}.'.format(
                    preview_mode, ', '.join(PREVIEW_TYPE_MODES)))
            if 'fe_min_coords' not in params and 'domain_min_coords' in params:
                params['fe_min_coords'] = params['domain_min_coords']
            if 'fe_max_coords' not in params and 'domain_max_coords' in params:
                params['fe_max_coords'] = params['domain_max_coords']
            
            # Support 'False' as a marker for the dropped axis in 2D rectangular meshes
            falses = [i for i, v in enumerate(params.get('fe_min_coords', [])) if v is False] + \
                     [i for i, v in enumerate(params.get('fe_max_coords', [])) if v is False]
            params['falses_in_coords'] = list(set(falses))
            
            # Treat False as None for all other logic (periodicity, unbounded bounds, etc.)
            if 'fe_min_coords' in params: params['fe_min_coords'] = [None if v is False else v for v in params['fe_min_coords']]
            if 'fe_max_coords' in params: params['fe_max_coords'] = [None if v is False else v for v in params['fe_max_coords']]

            output_base = params['output_file']
            domains = params.get('md_domains') or []
            # The group file provides this run's bounds; the saved config gets them after merge
            group_file = output_base + '_domains.json'
            if domains and os.path.exists(group_file):
                with open(group_file, 'r') as gf:
                    geometry = json.load(gf)
                params['md_domain_bounds'] = geometry.get('md_domain_bounds', [])
                params['md_fracture_domains'] = geometry.get('md_domains', [])
            data_paths = [output_base + '{}.data'.format(i) for i in range(1, len(domains)+1)] if domains else [output_base + '.data']
            datafile_path = data_paths[0]
            inpfile_path = output_base + '.inp'

            print("Waiting for required files to merge: ")
            print("  - MD Data: {}".format(datafile_path))
            print("  - FE Mesh: {}".format(inpfile_path))
            
            wait_start = time.time()
            last_heartbeat = wait_start
            while not (all(os.path.exists(path) for path in data_paths) and os.path.exists(inpfile_path)):
                time.sleep(1)
                now = time.time()
                if now - last_heartbeat > 30:
                    elapsed = int(now - wait_start)
                    missing = []
                    if not all(os.path.exists(path) for path in data_paths): missing.append("MD Data")
                    if not os.path.exists(inpfile_path): missing.append("FE Mesh")
                    print("  ... still waiting for {} ({}s elapsed) ...".format(" and ".join(missing), elapsed))
                    last_heartbeat = now
            
            print("Required files found. Proceeding with merge.\n")
            n_domains = len(params.get('md_domain_bounds') or []) or len(params.get('md_domains') or [])
            if n_domains > 1:
                cellset_names = ["FE"] + ["BD{}".format(i) for i in range(1, n_domains + 1)]
            else:
                cellset_names = ["FE", "BD"] if params['bridge_cellset'] else ["FE"]
        else:
            print("INFO: No config file specified, searching for default files in current directory.")
            data_files = glob.glob('*.data')
            if not data_files: raise IOError("No .data file found in current directory.")
            datafile_path = data_files[0]
            data_paths = [datafile_path]
            domains = []
            inp_files = glob.glob('*.inp')
            if not inp_files: raise IOError("No .inp file found in current directory.")
            inpfile_path = inp_files[0]
            cellset_names = ["FE", "BD"] # Assume both if no config is given

        print("Using MD data file: {}".format(datafile_path))
        print("Using FE inp file:  {}".format(inpfile_path))
        
        fe_dimensionality = str(params.get('fe_dimensionality', '3d')).lower()
        is_burrito = params.get('circular_burrito_radius') is not None
        
        if fe_dimensionality == '2d':
            if is_burrito:
                dropped_axis = params['pbc_direction'] - 1
            else:
                falses = params.get('falses_in_coords', [])
                dropped_axis = None
                if len(falses) == 1:
                    dropped_axis = falses[0]
                else:
                    for i in range(3):
                        if params['fe_min_coords'][i] is None or params['fe_max_coords'][i] is None:
                            dropped_axis = i
                            break
            kept_axes = [0, 1, 2]
            if dropped_axis is not None:
                kept_axes.remove(dropped_axis)
                ax_char = ['x', 'y', 'z'][dropped_axis]
                if params.get('md_domain_bounds'):
                    dropped_center = sum((box[ax_char+'lo'] + box[ax_char+'hi']) / 2.0 for box in params['md_domain_bounds']) / len(params['md_domain_bounds'])
                elif params.get('lammps_original_box_bounds'):
                    dropped_center = (params['lammps_original_box_bounds'][ax_char+'lo'] + params['lammps_original_box_bounds'][ax_char+'hi']) / 2.0
                else:
                    # Fallback: read box bounds from the LAMMPS data file directly
                    dropped_center = 0.0
                    try:
                        with open(datafile_path, 'r') as _f:
                            for _line in _f:
                                _p = _line.split()
                                if len(_p) >= 4 and _p[2] == ax_char+'lo' and _p[3] == ax_char+'hi':
                                    dropped_center = (float(_p[0]) + float(_p[1])) / 2.0
                                    break
                    except: pass
            else:
                dropped_axis = 2
                kept_axes = [0, 1]
                dropped_center = 0.0

        all_nodes, all_elements, all_sets = _parse_inp_file(inpfile_path)
        fe_nodes, fe_edges = _extract_fe_mesh_data(all_nodes, all_elements, all_sets, cellset_names)
        print("Extracted {} nodes and {} edges from FE grid.".format(len(fe_nodes), len(fe_edges)))

        if domains:
            try:
                lammps_data = _combine_md_for_visualization(
                    data_paths, [d['lammps_file'] for d in domains],
                    str(params.get('merged_visualization_types', 'joint')),
                    float(params.get('ANCHOR_ATOM_MASS_VAL', 1.0e-50)))
            except ValueError as e:
                print('WARNING: Joint visualization skipped: {}'.format(e))
                return
        else:
            lammps_data = _parse_lammps_data(datafile_path)
        print("Parsed {} atoms and {} bonds from LAMMPS data.".format(len(lammps_data.atoms), len(lammps_data.bonds)))
        
        if not lammps_data.atoms: raise ValueError("LAMMPS data file contains no atoms to use as a format template.")
        template_parts = lammps_data.atoms[0]['original_parts']

        max_atom_id = max(a['id'] for a in lammps_data.atoms) if lammps_data.atoms else 0
        max_bond_id = max(b[0] for b in lammps_data.bonds) if lammps_data.bonds else 0
        max_atom_type = max(int(m[0]) for m in lammps_data.masses) if lammps_data.masses else 0
        max_bond_type = max(b[1] for b in lammps_data.bonds) if lammps_data.bonds else 0
        
        fe_atom_type = max_atom_type + 1
        fe_bond_type = max_bond_type + 1

        new_atoms, new_velocities, new_bonds = [], [], []
        fe_node_id_to_new_atom_id = {}
        all_fe_coords = []
        
        has_original_velocities = bool(lammps_data.velocities)

        for i, fe_node_id in enumerate(fe_nodes):
            new_atom_id = max_atom_id + i + 1
            fe_node_id_to_new_atom_id[fe_node_id] = new_atom_id
            coords = all_nodes[fe_node_id]
            
            if fe_dimensionality == '2d':
                coords_3d = [0.0, 0.0, 0.0]
                coords_3d[kept_axes[0]] = coords[0]
                coords_3d[kept_axes[1]] = coords[1]
                coords_3d[dropped_axis] = dropped_center
                coords = coords_3d
                
            all_fe_coords.append(coords)
            new_atoms.append(_create_fe_atom_line(new_atom_id, fe_atom_type, coords, lammps_data.atom_style_info, template_parts))
            if has_original_velocities:
                new_velocities.append("{} 0.0 0.0 0.0".format(new_atom_id))

        for i, edge in enumerate(fe_edges):
            new_bond_id = max_bond_id + i + 1
            atom1_id = fe_node_id_to_new_atom_id[edge[0]]
            atom2_id = fe_node_id_to_new_atom_id[edge[1]]
            new_bonds.append("{} {} {} {}".format(new_bond_id, fe_bond_type, atom1_id, atom2_id))

        if all_fe_coords and lammps_data.box_dims:
            min_fe_x = min(c[0] for c in all_fe_coords)
            max_fe_x = max(c[0] for c in all_fe_coords)
            min_fe_y = min(c[1] for c in all_fe_coords)
            max_fe_y = max(c[1] for c in all_fe_coords)
            min_fe_z = min(c[2] for c in all_fe_coords)
            max_fe_z = max(c[2] for c in all_fe_coords)

            merged_xlo = min(lammps_data.box_dims.get('x', [min_fe_x, max_fe_x])[0], min_fe_x)
            merged_xhi = max(lammps_data.box_dims.get('x', [min_fe_x, max_fe_x])[1], max_fe_x)
            merged_ylo = min(lammps_data.box_dims.get('y', [min_fe_y, max_fe_y])[0], min_fe_y)
            merged_yhi = max(lammps_data.box_dims.get('y', [min_fe_y, max_fe_y])[1], max_fe_y)
            merged_zlo = min(lammps_data.box_dims.get('z', [min_fe_z, max_fe_z])[0], min_fe_z)
            merged_zhi = max(lammps_data.box_dims.get('z', [min_fe_z, max_fe_z])[1], max_fe_z)

            tilt_lines = [ln for ln in lammps_data.box_bounds_lines if not any(s in ln for s in ["xlo xhi", "ylo yhi", "zlo zhi"])]
            lammps_data.box_bounds_lines = [
                "{:.15g} {:.15g} xlo xhi".format(merged_xlo, merged_xhi),
                "{:.15g} {:.15g} ylo yhi".format(merged_ylo, merged_yhi),
                "{:.15g} {:.15g} zlo zhi".format(merged_zlo, merged_zhi)
            ] + tilt_lines
            print("  - Updated simulation box to enclose FE mesh: x=[{:.4g}, {:.4g}], y=[{:.4g}, {:.4g}], z=[{:.4g}, {:.4g}]".format(
                merged_xlo, merged_xhi, merged_ylo, merged_yhi, merged_zlo, merged_zhi))

        output_filename = os.path.basename(output_base) + "_FEMD_merged.data" if domains else os.path.splitext(os.path.basename(datafile_path))[0] + "_FEMD_merged.data"
        output_path = os.path.join(os.path.dirname(datafile_path) or '.', output_filename)
        
        _write_modified_lammps_file(output_path, lammps_data, new_atoms, new_bonds, new_velocities, fe_atom_type, fe_bond_type)
        
        print("\nSuccessfully merged FE data.")
        print("  - Added {} atoms (type {})".format(len(new_atoms), fe_atom_type))
        print("  - Added {} bonds (type {})".format(len(new_bonds), fe_bond_type))
        print("Output written to: {}".format(output_path))

        # Fold the derived bounds into the saved config, then retire the transient barrier
        if domains and params.get('md_domain_bounds'):
            config_path = os.path.abspath(sys.argv[1])
            with open(config_path, 'r') as cf:
                final_config = json.load(cf)
            final_config['md_domain_bounds'] = params['md_domain_bounds']
            final_config['md_fracture_domains'] = params.get('md_fracture_domains') or params.get('md_domains', [])
            _write_json_atomic(config_path, final_config)
            if os.path.exists(group_file):
                try: os.remove(group_file)
                except OSError: pass

    except Exception as e:
        print("\nERROR: FE/MD Merging Process failed.")
        print("Reason: {}".format(e))
        sys.exit(1)
    finally:
        print("="*70)

if __name__ == "__main__":
    try:
        config_file_init = None
        if len(sys.argv) > 1 and '.json' in sys.argv[1]:
            config_file_init = sys.argv[1]
        else:
            json_files = glob.glob('*.json')
            if json_files:
                config_file_init = json_files[0]
        
        if config_file_init:
            with open(config_file_init, 'r') as f:
                params_init = json.load(f)
                if params_init.get('generate_logs', False):
                    output_file_init = params_init.get('output_file')
                    if output_file_init:
                        sys.stdout = Tee(output_file_init + "_genFE.log", "a")
    except:
        pass

    # Log a separator and header for the merging phase
    print("\n" + "="*70)
    print("  FE/MD Merging Phase for {}".format(os.path.basename(config_file_init)))
    print("="*70)
    run_femd_merger()

    # --- Extra Setup Folder Handling ---
    try:
        if config_file_init:
            with open(config_file_init, 'r') as f:
                params_final = json.load(f)
            
            if params_final.get('extra_setup_folder', False):
                output_base = params_final['output_file']
                setup_dir = output_base + ".setup"
                
                if not os.path.exists(setup_dir):
                    os.makedirs(setup_dir)
                
                # Close logger to release files
                if isinstance(sys.stdout, Tee):
                    log_file_path = sys.stdout.file.name
                    sys.stdout.file.close()
                    sys.stdout = sys.stdout.stdout
                else:
                    log_file_path = None

                print("\nOrganizing setup files into: {}".format(setup_dir))
                
                # Files to move: .json, merged .data, .cae, logs, and LAMMPS preprocess items
                # Note: original .inp and unmerged .data stay in the main folder
                files_to_move = [
                    config_file_init,
                    output_base + "_FEMD_merged.data",
                    output_base + ".cae", # Abaqus project file
                    output_base + ".msh", # Gmsh mesh file
                    output_base + "_0bounTrunOnly.data",
                    output_base + "_1bounTrunPreMin.data",
                    output_base + "_2bounTrunEquil.data",
                    output_base + "_3bounTrunPostMin.data",
                    output_base + "_preprocess.in"
                ]
                
                # Add logs
                if params_final.get('generate_logs', False):
                    files_to_move.append(output_base + "_genFE.log")
                    files_to_move.append(output_base + "_genMD.log")
                files_to_move.append(output_base + "_failed.txt")
                for index, _ in enumerate(params_final.get('md_domains', []), 1):
                    domain_base = output_base + str(index)
                    for suffix in ('_genMD.log', '_0bounTrunOnly.data', '_1bounTrunPreMin.data', '_2bounTrunEquil.data', '_3bounTrunPostMin.data', '_preprocess.in'):
                        files_to_move.append(domain_base + suffix)

                for fpath in files_to_move:
                    if fpath and os.path.exists(fpath):
                        destination = os.path.join(setup_dir, os.path.basename(fpath))
                        if os.path.abspath(fpath) == os.path.abspath(destination):
                            continue
                        moved = False
                        last_error = None
                        for attempt in range(10):
                            try:
                                if os.path.exists(destination):
                                    os.remove(destination)
                                shutil.move(fpath, destination)
                                moved = True
                                break
                            except Exception as e:
                                last_error = e
                                time.sleep(0.5)
                        if not moved:
                            print("  Warning: Could not move {}: {}".format(fpath, last_error))

                _keep = []
                _fm = params_final.get('fe_model_file')
                _keep += [_fm] if isinstance(_fm, str) else list(_fm or [])
                _lm = params_final.get('lammps_file')
                _keep += [_lm] if isinstance(_lm, str) else list(_lm or [])
                for _dom in params_final.get('md_domains') or []:
                    _dl = _dom.get('lammps_file')
                    if isinstance(_dl, str):
                        _keep.append(_dl)
                _seen = set()
                for _src in _keep:
                    _bn = os.path.basename(_src) if _src else None
                    if not _src or not os.path.isfile(_src) or _bn in _seen:
                        continue
                    _seen.add(_bn)
                    try:
                        shutil.copy2(_src, os.path.join(setup_dir, _bn))
                    except OSError as _e:
                        print("  Warning: Could not retain input file {}: {}".format(_src, _e))

                print("Setup files moved successfully.")
    except Exception as e:
        print("\nWarning: Extra setup folder organization failed: {}".format(e))