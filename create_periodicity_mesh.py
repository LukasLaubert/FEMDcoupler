#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
create_periodicity_mesh.py

Processes .inp files to adjust node coordinates for periodicity.
Groups nodes that are approximately aligned along certain directions and
makes their coordinates in the other directions exactly identical.
"""

import os
import re
import sys
from collections import Counter
import json
import glob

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

def parse_parameters():
    """Parse parameters from a .json file specified by argument or found in the path."""
    config_filename = None
    if len(sys.argv) > 1 and '.json' in sys.argv[1]:
        config_filename = sys.argv[1]
    else:
        json_files = glob.glob('*.json')
        if not json_files:
            print("Error: No .json configuration file found in the current directory.")
            sys.exit(1)
        config_filename = json_files[0]
        print(f"Info: No JSON file given as argument. Using first found: '{config_filename}'")
        
    try:
        with open(config_filename, 'r') as f:
            params = json.load(f)
    except FileNotFoundError:
        print(f"Error: Configuration file '{config_filename}' not found.")
        sys.exit(1)
    except Exception as e:
        print(f"Error parsing JSON file '{config_filename}': {e}")
        sys.exit(1)
    
    _thin_axis, _file_mode = _resolve_fe_extents(params)
    # Support 'False' as a marker for the dropped axis in 2D rectangular meshes
    falses = [i for i, v in enumerate(params.get('fe_min_coords', [])) if v is False] + \
             [i for i, v in enumerate(params.get('fe_max_coords', [])) if v is False]
    params['falses_in_coords'] = list(set(falses))
    
    # Treat False as None for all other logic (periodicity, unbounded bounds, etc.)
    if 'fe_min_coords' in params: params['fe_min_coords'] = [None if v is False else v for v in params['fe_min_coords']]
    if 'fe_max_coords' in params: params['fe_max_coords'] = [None if v is False else v for v in params['fe_max_coords']]

    return params

def find_inp_file(params):
    """Find .inp files, prioritizing output_file from params, then first available."""
    output_file = params.get('output_file')
    preferred_file = None
    if output_file:
        base_name = output_file
        preferred_file = f"{base_name}.inp"
        if os.path.exists(preferred_file):
            return preferred_file, f"Using file from parameters: {preferred_file}"

    # Fallback to searching the directory
    inp_files = [f for f in os.listdir('.') if f.endswith('.inp')]
    if not inp_files:
        print("Error: No .inp files found in current directory.")
        sys.exit(1)

    selected_file = inp_files[0]
    if preferred_file:
        message = f"File '{preferred_file}' not found. Using first available: {selected_file}"
    else:
        message = f"Using first available .inp file: {selected_file}"

    return selected_file, message

def parse_inp_file(file_path):
    """Parse .inp file to extract node coordinates, structure, and Nsets."""
    nodes_dict = {}
    file_structure = []
    node_formats = {}
    nsets = {}
    
    try:
        with open(file_path, 'r') as f:
            lines = f.readlines()
        
        in_node_section = False
        in_nset_section = False
        current_nset_name = None
        
        for line in lines:
            file_structure.append(line)
            stripped_line = line.strip()
            
            if stripped_line.startswith('*Node'):
                in_node_section = True
                in_nset_section = False
                continue
            
            if stripped_line.lower().startswith('*nset'):
                in_node_section = False
                in_nset_section = True
                match = re.search(r'nset=([^,]+)', stripped_line, re.IGNORECASE)
                if match:
                    current_nset_name = match.group(1).strip()
                    if current_nset_name.startswith('BOUN_'):
                        nsets[current_nset_name] = set()
                else:
                    current_nset_name = None
                continue

            if stripped_line.startswith('*'):
                in_node_section = False
                in_nset_section = False
                current_nset_name = None
                continue
            
            if in_node_section and stripped_line:
                parts = stripped_line.split(',')
                if len(parts) >= 4:
                    try:
                        node_id = int(parts[0].strip())
                        x, y, z = float(parts[1].strip()), float(parts[2].strip()), float(parts[3].strip())
                        nodes_dict[node_id] = [x, y, z]
                        
                        node_line_match = re.match(r'^(\s*)(\d+),(\s*)([^,]+),(\s*)([^,]+),(\s*)([^,]+)', line)
                        if node_line_match:
                            node_formats[node_id] = {
                                'leading_spaces': node_line_match.group(1), 'after_node_id': node_line_match.group(3),
                                'after_x': node_line_match.group(5), 'after_y': node_line_match.group(7),
                                'x_original': parts[1].strip(), 'y_original': parts[2].strip(),
                                'z_original': parts[3].strip(), 'full_line': line.rstrip('\n'), 'is_2d': False
                            }
                    except ValueError:
                        pass
                elif len(parts) == 3:
                    try:
                        node_id = int(parts[0].strip())
                        x, y = float(parts[1].strip()), float(parts[2].strip())
                        nodes_dict[node_id] = [x, y, 0.0]
                        
                        node_line_match = re.match(r'^(\s*)(\d+),(\s*)([^,]+),(\s*)([^,]+)', line)
                        if node_line_match:
                            node_formats[node_id] = {
                                'leading_spaces': node_line_match.group(1), 'after_node_id': node_line_match.group(3),
                                'after_x': node_line_match.group(5), 'after_y': '',
                                'x_original': parts[1].strip(), 'y_original': parts[2].strip(),
                                'z_original': '', 'full_line': line.rstrip('\n'), 'is_2d': True
                            }
                    except ValueError:
                        pass
            
            if in_nset_section and current_nset_name and current_nset_name.startswith('BOUN_') and stripped_line:
                node_ids = [int(n.strip()) for n in stripped_line.split(',') if n.strip().isdigit()]
                nsets[current_nset_name].update(node_ids)
                        
    except FileNotFoundError:
        print(f"Error: File {file_path} not found.")
        sys.exit(1)
    except Exception as e:
        print(f"Error parsing .inp file: {e}")
        sys.exit(1)
    
    return nodes_dict, file_structure, node_formats, nsets

def pre_correct_boun_nodes(nodes_dict, nsets, params):
    """Adjusts nodes in BOUN sets to be perfectly aligned on their respective planes."""
    print("Pre-correcting BOUN node sets for perfect alignment:")
    
    fe_dimensionality = str(params.get('fe_dimensionality', '3d')).lower()
    if fe_dimensionality == '2d':
        is_burrito = params.get('circular_burrito_radius') is not None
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
            
        axis_chars = ['x', 'y', 'z']
        axis_map = {axis_chars[physical_axis]: idx for idx, physical_axis in enumerate(kept_axes)}
    else:
        axis_map = {'x': 0, 'y': 1, 'z': 2}
    for nset_name, node_ids in nsets.items():
        if not node_ids or not nset_name.startswith('BOUN_'):
            continue

        axis_char = nset_name[5]
        if axis_char not in axis_map:
            continue
        
        axis_index = axis_map[axis_char]
        
        # Voting: find the most common coordinate
        coords = [nodes_dict[nid][axis_index] for nid in node_ids if nid in nodes_dict]
        if not coords:
            continue
        
        voted_coord = Counter(coords).most_common(1)[0][0]
        
        # Adjust nodes that deviate
        adjustment_count = 0
        for nid in node_ids:
            if nid in nodes_dict and abs(nodes_dict[nid][axis_index] - voted_coord) > 1e-12:
                nodes_dict[nid][axis_index] = voted_coord
                adjustment_count += 1
        
        if adjustment_count > 0:
            print(f"  Adjusted {adjustment_count} nodes in {nset_name} to {axis_char}={voted_coord}")

def get_processing_directions(params):
    """Determine which mapped directions (1 for X, 2 for Y in 2D, or 1-3 in 3D) need processing based on parameters."""
    fe_dimensionality = str(params.get('fe_dimensionality', '3d')).lower()

    if fe_dimensionality == '2d':
        is_burrito = params.get('circular_burrito_radius') is not None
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
            
        directions = []
        if is_burrito:
            # 2D cross sections of infinite cylinders have no periodicity in the 2D plane
            pass
        else:
            for i in kept_axes:
                if params['fe_min_coords'][i] is None or params['fe_max_coords'][i] is None:
                    mapped_idx = kept_axes.index(i) # 0 for X, 1 for Y
                    directions.append(mapped_idx + 1)
        return directions

    # --- 3D Logic ---
    if params.get('circular_burrito_radius') is not None:
        return [params['pbc_direction']]
    else:
        directions = []
        for i in range(3):
            if (params['fe_min_coords'][i] is None or 
                params['fe_max_coords'][i] is None):
                directions.append(i + 1)  # 1-indexed
        return directions

def calculate_typical_nodal_distance(nodes_dict, direction):
    """Calculate typical nodal distance in the processing direction."""
    processing_index = direction - 1
    processing_coords = [coords[processing_index] for coords in nodes_dict.values()]
    sorted_coords = sorted(processing_coords)
    
    differences = []
    for i in range(1, len(sorted_coords)):
        diff = sorted_coords[i] - sorted_coords[i-1]
        if diff > 1e-12:
            differences.append(diff)
    
    if not differences:
        return 1.0
    
    differences.sort()
    median_index = len(differences) // 2
    if len(differences) % 2 == 1:
        return differences[median_index]
    else:
        return (differences[median_index - 1] + differences[median_index]) / 2

def get_boundary_node_count(nodes_dict, direction, tol, nsets):
    """
    Get number of unique boundary node positions.
    Checks both BOUN node sets and geometric extrema to account for cases where BOUN sets might not cover the full periodic cross-section (e.g. padding).
    """
    # Determine non-processing indices and axis
    if direction == 1:
        non_processing_indices = [1, 2]  # y, z
        axis_idx = 0
        axis_char = 'x'
    elif direction == 2:
        non_processing_indices = [0, 2]  # x, z
        axis_idx = 1
        axis_char = 'y'
    else:
        non_processing_indices = [0, 1]  # x, y
        axis_idx = 2
        axis_char = 'z'
        
    # --- Method 1: BOUN Set ---
    boun_count = 0
    boun_positions = set()
    nset_name = f'BOUN_{axis_char}lo'
    
    if nset_name in nsets:
        boundary_node_ids = nsets[nset_name]
        for node_id in boundary_node_ids:
            if node_id in nodes_dict:
                coords = nodes_dict[node_id]
                boundary_pos = tuple(coords[i] for i in non_processing_indices)
                boun_positions.add(boundary_pos)
        boun_count = len(boun_positions)
    
    # --- Method 2: Geometric Search ---
    all_coords_in_dir = [coords[axis_idx] for coords in nodes_dict.values()]
    if not all_coords_in_dir:
        return 0, set()
        
    min_val = min(all_coords_in_dir)
    geo_positions = set()
    selection_tol = max(tol * 10, 1e-4) 
    
    for node_id, coords in nodes_dict.items():
        if abs(coords[axis_idx] - min_val) < selection_tol:
            pos = tuple(coords[i] for i in non_processing_indices)
            geo_positions.add(pos)
            
    geo_count = len(geo_positions)
    
    # --- Decision ---
    if geo_count > boun_count:
        print(f"  Geometric boundary node count ({geo_count}) > BOUN node count ({boun_count}). Using geometric.")
        return geo_count, geo_positions
    return boun_count, boun_positions

def _create_groups_with_tolerance(coord_combinations, tolerance):
    """Create groups of nodes within tolerance."""
    groups = {}
    used_coords = set()
    
    for base_coord, base_nodes in coord_combinations.items():
        if base_coord in used_coords:
            continue
            
        # Find all coordinates within tolerance
        group_coords = [base_coord]
        group_nodes = base_nodes[:]
        
        for other_coord, other_nodes in coord_combinations.items():
            if other_coord != base_coord and other_coord not in used_coords:
                # Check if all coordinates are within tolerance
                if all(abs(a - b) <= tolerance for a, b in zip(base_coord, other_coord)):
                    group_coords.append(other_coord)
                    group_nodes.extend(other_nodes)
                    used_coords.add(other_coord)
        
        # Use the base coordinate as key
        groups[base_coord] = group_nodes
        used_coords.add(base_coord)
    
    return groups

def group_nodes_by_direction(nodes_dict, direction, tol, max_tol, nsets):
    """Group nodes with adaptive tolerance search."""
    target_group_count, _ = get_boundary_node_count(nodes_dict, direction, tol, nsets)
    print(f"  Target: {target_group_count}, Limit: {max_tol:.2e}")

    # Determine coordinate indices
    if direction == 1:
        coord_indices = [1, 2]
    elif direction == 2:
        coord_indices = [0, 2]
    else:
        coord_indices = [0, 1]
    
    # Collect coordinate combinations
    coord_combinations = {}
    for node_id, coords in nodes_dict.items():
        group_coords = tuple(coords[i] for i in coord_indices)
        if group_coords not in coord_combinations:
            coord_combinations[group_coords] = []
        coord_combinations[group_coords].append(node_id)
    
    # Adaptive tolerance search
    tolerance_factor = 1.0
    adjustment_factor = 10.0
    current_tolerance = tol * tolerance_factor
    
    best_groups, best_tolerance, best_diff = None, None, float('inf')
    max_iterations, iteration = 30, 0
    history = []
    
    while iteration < max_iterations:
        iteration += 1
        
        if current_tolerance > max_tol:
            current_tolerance = max_tol
            print(f"  Capping tolerance at limit: {max_tol:.2e}")

        groups = _create_groups_with_tolerance(coord_combinations, current_tolerance)
        group_count = len(groups)
        diff = abs(group_count - target_group_count)
        
        print(f"  Iter {iteration}: tol={current_tolerance:.2e}, groups={group_count}, target={target_group_count}, diff={diff}")
        
        if group_count == target_group_count:
            best_groups, best_tolerance = groups, current_tolerance
            break
        
        if diff < best_diff or (diff == best_diff and current_tolerance > best_tolerance):
            best_diff, best_groups, best_tolerance = diff, groups, current_tolerance
        
        if current_tolerance >= max_tol and group_count > target_group_count:
             print("  Warning: Reached max tolerance limit without matching target group count.")
             break

        if diff <= 1 and iteration > 10:
            best_groups, best_tolerance = groups, current_tolerance
            break
        
        history.append({'group_count': group_count})
        
        if len(history) >= 3:
            recent = history[-3:]
            if ((recent[-2]['group_count'] > target_group_count and recent[-1]['group_count'] < target_group_count) or
                (recent[-2]['group_count'] < target_group_count and recent[-1]['group_count'] > target_group_count)):
                adjustment_factor *= 0.5
                print(f"  Oscillation detected, reduced adjustment factor to {adjustment_factor:.2f}")
        
        if group_count > target_group_count:
            tolerance_factor *= adjustment_factor
        else:
            tolerance_factor /= adjustment_factor
        
        current_tolerance = tol * tolerance_factor
        
        if current_tolerance > max_tol and abs(best_tolerance - max_tol) < 1e-12:
             current_tolerance = max_tol 
             if iteration > 1: pass 

    return best_groups, best_tolerance

def adjust_node_coordinates(nodes_dict, groups, direction, tolerance):
    """Adjust node coordinates for periodicity."""
    updated_nodes = nodes_dict.copy()
    adjustment_count = 0
    
    # Determine non-processing indices
    if direction == 1:
        non_processing_indices = [1, 2]
    elif direction == 2:
        non_processing_indices = [0, 2]
    else:
        non_processing_indices = [0, 1]
    
    for base_coord, node_ids in groups.items():
        if len(node_ids) <= 1:
            continue
        
        # Find most frequent values for non-processing coordinates
        coord_values = {i: [] for i in non_processing_indices}
        for node_id in node_ids:
            for idx in non_processing_indices:
                coord_values[idx].append(updated_nodes[node_id][idx])
        
        selected_values = {}
        for idx in non_processing_indices:
            counter = Counter(coord_values[idx])
            val = counter.most_common(1)[0][0]
            selected_values[idx] = 0.0 if abs(val) < 1e-12 else val
        
        # Apply adjustments
        for node_id in node_ids:
            adjusted = False
            for idx in non_processing_indices:
                target = selected_values[idx]
                if updated_nodes[node_id][idx] != target:
                    if abs(updated_nodes[node_id][idx] - target) > 1e-12:
                        adjusted = True
                    updated_nodes[node_id][idx] = target
            if adjusted:
                adjustment_count += 1
    
    return updated_nodes, adjustment_count

def validate_periodicity(nodes_dict, direction, tolerance, nsets):
    """Validate that periodicity is achieved."""
    # Determine non-processing indices
    if direction == 1:
        non_processing_indices = [1, 2]
    elif direction == 2:
        non_processing_indices = [0, 2]
    else:
        non_processing_indices = [0, 1]
    
    # Group nodes by non-processing coordinates
    position_groups = {}
    for node_id, coords in nodes_dict.items():
        pos_key = tuple(coords[i] for i in non_processing_indices)
        if pos_key not in position_groups:
            position_groups[pos_key] = []
        position_groups[pos_key].append(node_id)
    
    # Check if all coordinates are identical within groups
    all_identical = True
    for pos_key, node_ids in position_groups.items():
        if len(node_ids) <= 1:
            continue
        
        base_coords = nodes_dict[node_ids[0]]
        for node_id in node_ids[1:]:
            for idx in non_processing_indices:
                if abs(nodes_dict[node_id][idx] - base_coords[idx]) > 1e-12:
                    all_identical = False
                    break
            if not all_identical:
                break
        if not all_identical:
            break
    
    # Get boundary node count for comparison
    boundary_count, _ = get_boundary_node_count(nodes_dict, direction, tolerance, nsets)
    
    is_valid = (len(position_groups) == boundary_count) and all_identical
    
    status = "PASSED" if is_valid else "FAILED"
    message = f"  Validation: {status} (positions: {len(position_groups)}, boundary: {boundary_count})"
    
    return is_valid, message

def write_output_file(file_structure, nodes_dict, node_formats, output_file):
    """Write the output file with updated node coordinates."""
    try:
        with open(output_file, 'w') as f:
            in_node_section = False
            
            for line in file_structure:
                if line.strip().startswith('*Node'):
                    in_node_section = True
                    f.write(line)
                    continue
                
                if in_node_section and line.strip().startswith('*'):
                    in_node_section = False
                    f.write(line)
                    continue
                
                if in_node_section and line.strip():
                    parts = line.strip().split(',')
                    if len(parts) >= 3:
                        try:
                            node_id = int(parts[0].strip())
                            if node_id in nodes_dict and node_id in node_formats:
                                x, y, z = nodes_dict[node_id]
                                fmt = node_formats[node_id]
                                is_2d = fmt.get('is_2d', False)
                                
                                def format_coord(value, original):
                                    if value == int(value):
                                        return f"{int(value)}."
                                    else:
                                        formatted = f"{value:.10f}".rstrip('0').rstrip('.')
                                        return formatted if formatted else "0"
                                
                                x_str = format_coord(x, fmt['x_original'])
                                y_str = format_coord(y, fmt['y_original'])
                                
                                if is_2d:
                                    new_line = (fmt['leading_spaces'] + f"{node_id}," + fmt['after_node_id'] + x_str + "," + fmt['after_x'] + y_str + '\n')
                                else:
                                    z_str = format_coord(z, fmt['z_original'])
                                    new_line = (fmt['leading_spaces'] + f"{node_id}," + fmt['after_node_id'] + x_str + "," +
                                        fmt['after_x'] + y_str + "," + fmt['after_y'] + z_str + '\n')
                                
                                f.write(new_line)
                            else:
                                f.write(line)
                        except ValueError:
                            f.write(line)
                    else:
                        f.write(line)
                else:
                    f.write(line)
                    
    except Exception as e:
        print(f"Error writing output file: {e}")
        sys.exit(1)

def main():
    """Main function to execute the periodicity mesh creation process."""
    
    # Parse parameters
    params = parse_parameters()
    
    # Check if dPBC_correction is enabled
    if not params.get('dPBC_correction', False):
        print("\nInfo: dPBC_correction is False.")
        print("No changes to ensure dPBC compatibility will be applied.")
        print("Exiting with code 0.")
        sys.exit(0)
    
    # Find and parse input file
    inp_file, message = find_inp_file(params)
    print(f"Input file: {message}")
    
    nodes_dict, file_structure, node_formats, nsets = parse_inp_file(inp_file)
    print(f"Nodes found: {len(nodes_dict)}")
    print(f"BOUN Nsets found: {len([k for k in nsets if k.startswith('BOUN_')])}")

    # Pre-correct boundary nodes for perfect alignment
    pre_correct_boun_nodes(nodes_dict, nsets, params)
    
    # Determine processing directions
    processing_directions = get_processing_directions(params)
    dir_names = [['X', 'Y', 'Z'][d-1] for d in processing_directions]
    print(f"Processing directions: {', '.join(dir_names)}")
    
    # Determine max tolerance
    default_mesh_size = params['default_mesh_size']
    bridge_thickness = params['bridge_thickness']
    limit_dim = min(default_mesh_size, bridge_thickness) if bridge_thickness else default_mesh_size # Also takes care of case where bridge_thickness is None/0 in params
    max_tol = limit_dim * 0.45
    print(f"Max tolerance limit: {max_tol:.4f} (from mesh/bridge)")
    
    # Process each direction
    updated_nodes = nodes_dict.copy()
    total_adjustments = 0
    
    for direction in processing_directions:
        print(f"\n{'-'*40}")
        print(f"Direction {direction} ({['X', 'Y', 'Z'][direction-1]})")
        print(f"{'-'*40}")
        
        # Group nodes with adaptive tolerance
        print("Adaptive tolerance search:")
        groups, adaptive_tolerance = group_nodes_by_direction(updated_nodes, direction, params.get('tol', 1e-6), max_tol, nsets)
        print(f"Final: tol={adaptive_tolerance:.2e}, groups={len(groups)}")
        
        # Adjust coordinates
        updated_nodes, adjustments = adjust_node_coordinates(updated_nodes, groups, direction, adaptive_tolerance)
        print(f"Nodes adjusted: {adjustments}")
        total_adjustments += adjustments
        
        # Validate
        is_valid, validation_msg = validate_periodicity(updated_nodes, direction, adaptive_tolerance, nsets)
        print(validation_msg)
    
    # Write output file
    output_file = inp_file # Overwrite the input file
    
    print(f"\n{'-'*60}")
    print(f"Writing output to overwrite: {output_file}")
    write_output_file(file_structure, updated_nodes, node_formats, output_file)
    
    # Summary
    print(f"\n{'-'*60}")
    print("  SUMMARY")
    print(f"{'-'*60}")
    print(f"  Total nodes: {len(nodes_dict)}")
    print(f"  Total adjustments: {total_adjustments}")
    print(f"  Output file: {output_file}")
    print("-"*60)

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

    # Log a separator and header for the periodicity phase
    print("\n" + "="*70)
    print("  FE Periodicity Adjustment for {}".format(os.path.basename(config_file_init)))
    print("="*70)
    print("Cleaning up temporary Abaqus files...\n")
    params = parse_parameters()
    output_dir = os.path.dirname(params.get('output_file', ''))

    # Clean current directory and output directory (if different)
    for path in set(['.', output_dir or '.']):
        if os.path.isdir(path):
            for f in os.listdir(path):
                if f.endswith(('.pyc', '.jnl', '.exception', 'abaqus_acis.log', 'fort.7')) or 'abaqus.rpy' in f or (f.startswith('temp-') and f.endswith('.sat')):
                    try: os.remove(os.path.join(path, f))
                    except OSError: pass
                        
    main()