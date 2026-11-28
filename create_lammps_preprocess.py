"""
LAMMPS Preprocessing Module for FEMDcoupler
============================================
Generates and executes a LAMMPS input script for energy minimization
of the MD system after boundary cutting and chain cleanup.

Uses subprocess (not the Python LAMMPS API) so that any LAMMPS
installation works without requiring Python bindings.

The generated .in script and LAMMPS log are kept alongside
intermediate .data files for debugging and archival.
"""

import math
import os
import subprocess
import sys
import shutil
import time
import glob
import hashlib


def _wall_stiffness_prefactor(units):
    """Return fix indent K prefactor for the configured LAMMPS unit style"""
    unit_key = str(units or "lj").strip().lower()
    if unit_key == "lj":
        return 1.0e-3
    N_A = 6.02214076e23
    k_B = 1.380649e-23
    q_e = 1.60217663e-19
    E_h = 4.35974472e-18
    a_0 = 5.29177210e-11
    kcal2J = 4184.0
    ang = 1.0e-10
    amu = 1.0e-3 / N_A
    unit_scales = {
        "real":     (amu,     1.0e-15, kcal2J / N_A, ang),
        "metal":    (amu,     1.0e-12, q_e,          ang),
        "si":       (1.0,     1.0,     1.0,          1.0),
        "cgs":      (1.0e-3,  1.0,     1.0e-7,       1.0e-2),
        "electron": (amu,     1.0e-15, E_h,          a_0),
        "micro":    (1.0e-15, 1.0e-6,  1.0e-15,      1.0e-6),
        "nano":     (1.0e-21, 1.0e-9,  1.0e-21,      1.0e-9),
    }
    if unit_key not in unit_scales:
        raise ValueError("Unsupported lammps_units {!r} for automatic fix indent stiffness.".format(units))
    m_u, t_u, e_u, l_u = unit_scales[unit_key]
    return (1.0e-3 * (m_u ** 1.5) / ((t_u ** 3) * math.sqrt(k_B))) / (e_u / (l_u ** 3))


def _default_wall_dt_temp(units):
    """Return fallback (timestep, temp) for wall stiffness scaling"""
    unit_key = str(units or "lj").strip().lower()
    defaults = {
        "lj":       (0.005,   1.0),
        "real":     (1.0,     300.0),
        "metal":    (0.001,   300.0),
        "si":       (1.0e-8,  300.0),
        "cgs":      (1.0e-8,  300.0),
        "electron": (0.001,   300.0),
        "micro":    (2.0,     300.0),
        "nano":     (0.00045, 300.0),
    }
    return defaults.get(unit_key, (0.005, 1.0))


def _dipole_clearance_radius(units):
    """Return clearance radius around reflected anion site matching unit length scale"""
    unit_key = str(units or "lj").strip().lower()
    radii = {
        "lj":       0.8,
        "real":     1.5,
        "metal":    1.5,
        "si":       1.5e-10,
        "cgs":      1.5e-8,
        "electron": 1.5e-10 / 5.29177210e-11,
        "micro":    1.5e-4,
        "nano":     0.15,
    }
    return radii.get(unit_key, 1.5)


# ==============================================================================
# Unit conversion (ported from CapriccioSimulation/src/md_code.jl)
# ==============================================================================
def _pressure_force_conversion_factor(units):
    """
    Returns factor such that: Force = Pressure * Area * factor
    Converts [Pressure * Area] / [Force] for the given LAMMPS unit system.
    """
    N_A    = 6.02214076e+23   # Avogadro's constant
    q_e    = 1.60217663e-19   # Elementary charge (C or J/eV)
    E_h    = 4.35974472e-18   # Hartree energy (J)
    a_0    = 5.29177210e-11   # Bohr radius (m)
    kcal2J = 4184.0           # 1 kcal = 4184 J (thermochemical)
    atm2Pa = 101325.0         # 1 atm = 101325 Pa
    bar2Pa = 100000.0         # 1 bar = 100000 Pa
    ang2m  = 1.0e-10          # 1 Angstrom = 1e-10 m

    if units == "real":       # Pressure: atm, Area: A^2, Force: kcal/(mol*A)
        return (atm2Pa * ang2m**2) / ((kcal2J / N_A) / ang2m)
    elif units == "metal":    # Pressure: bar, Area: A^2, Force: eV/A
        return (bar2Pa * ang2m**2) / (q_e / ang2m)
    elif units == "electron": # Pressure: Pa, Area: Bohr^2, Force: Hartree/Bohr
        return (1.0 * a_0**2) / (E_h / a_0)
    else:                     # lj, si, cgs, micro, nano
        return 1.0


# ==============================================================================
# LAMMPS validation
# ==============================================================================
def validate_lammps(lammps_command):
    """
    Validates that the LAMMPS executable is available and functional.
    Prints version info on success, raises RuntimeError on failure.
    """
    try:
        result = subprocess.run(
            [lammps_command, "-h"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=30
        )
        # LAMMPS -h returns exit code 0 on success
        if result.returncode == 0:
            # Try to extract version from the first line of stdout
            stdout_text = result.stdout.decode("utf-8", errors="replace")
            first_line = stdout_text.strip().split("\n")[0] if stdout_text.strip() else ""
            sys.stdout.write("LAMMPS validation successful: {}\n".format(first_line))
            sys.stdout.flush()
            return True
        else:
            raise RuntimeError(
                "LAMMPS command '{}' returned exit code {}.\nstderr: {}".format(
                    lammps_command, result.returncode,
                    result.stderr.decode("utf-8", errors="replace")
                )
            )
    except FileNotFoundError:
        raise RuntimeError(
            "LAMMPS command '{}' not found. Please check the path or install LAMMPS.".format(
                lammps_command
            )
        )
    except subprocess.TimeoutExpired:
        raise RuntimeError(
            "LAMMPS command '{}' timed out during validation.".format(lammps_command)
        )


# ==============================================================================
# Atom style detection (standalone, reads only the header of a .data file)
# ==============================================================================
def _detect_atom_style(data_filepath):
    """Reads a LAMMPS .data file header to detect the atom style from 'Atoms # <style>'."""
    with open(data_filepath, "r") as f:
        for line in f:
            stripped = line.strip()
            if stripped.startswith("Atoms"):
                parts = stripped.split("#")
                if len(parts) >= 2:
                    return parts[1].strip()
                return "atomic"  # fallback if no style specified
    return "atomic"

def _read_data_bounds(data_filepath):
    """Reads xlo, xhi, ylo, yhi, zlo, zhi from LAMMPS data file."""
    bounds = {}
    with open(data_filepath, "r") as f:
        for line in f:
            if "xlo xhi" in line:
                parts = line.split()
                bounds['x'] = (parts[0], parts[1])
            elif "ylo yhi" in line:
                parts = line.split()
                bounds['y'] = (parts[0], parts[1])
            elif "zlo zhi" in line:
                parts = line.split()
                bounds['z'] = (parts[0], parts[1])
            if len(bounds) == 3:
                break
    return bounds


# Copies only potential-file references that exist on disk next to it.
def _potential_dependency_files(potential_file, _seen=None):
    """Return files referenced by a potential file that exist on disk."""
    if _seen is None:
        _seen = set()
    found = []
    if potential_file:
        potential_file = os.path.expanduser(potential_file)
    if not potential_file or not os.path.isfile(potential_file):
        return found
    real = os.path.realpath(potential_file)
    if real in _seen:
        return found
    _seen.add(real)
    base_dir = os.path.dirname(os.path.abspath(potential_file))
    try:
        with open(potential_file, "r") as handle:
            text = handle.read()
    except (OSError, IOError):
        return found
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        # Follow nested includes: `include other.file`
        if parts[0].lower() == "include" and len(parts) >= 2:
            inc = os.path.expanduser(parts[1].strip("\"'"))
            cand = inc if os.path.isabs(inc) else os.path.join(base_dir, inc)
            if os.path.isfile(cand) and os.path.realpath(cand) not in _seen:
                found.append(os.path.abspath(cand))
                found.extend([p for p in _potential_dependency_files(cand, _seen) if p not in found])
            continue
        for token in parts:
            tok = token.strip("\"',;")
            if not tok or tok.startswith("$") or tok.startswith("v_"):
                continue
            try:
                float(tok)
                continue
            except ValueError:
                pass
            tok = os.path.expanduser(tok)
            cand = tok if os.path.isabs(tok) else os.path.join(base_dir, tok)
            if os.path.isfile(cand):
                abs_cand = os.path.abspath(cand)
                if abs_cand != os.path.abspath(potential_file) and abs_cand not in found:
                    found.append(abs_cand)
    return sorted(found)


# ==============================================================================
# LAMMPS input script generation
# ==============================================================================
def _generate_lammps_script(params, intermediate_data_path, output_file_base):
    """
    Generates a LAMMPS input script string for energy minimization (pre/post) and equilibration with optional bridge pressure compensation.
    """
    # --- Parameter extraction (One confined block) ---
    units              = params['lammps_units']
    min_style          = params['lammps_min_style']
    min_criteria       = params['lammps_min_criteria']
    min_param          = params.get('lammps_minimization', False)
    do_pre             = min_param in (True, 'pre', 'dual')
    do_post            = min_param in ('post', 'dual')
    do_equil           = bool(params.get('lammps_equilibration', False))
    exec_mode          = str(params.get('lammps_execution_mode', 'local')).lower()
    is_cluster         = exec_mode in ('slurm', 'cluster')
    ext_raw            = params.get('lammps_fixed_boun_extension')
    extension          = float(ext_raw) if ext_raw is not None else None
    retain_boun        = bool(params.get('lammps_export_fixed_boundary'))
    neutralize_dipole  = bool(params.get('lammps_neutralize_dipole', False))
    domain_min         = params['fe_min_coords']
    domain_max         = params['fe_max_coords']
    
    # Optional parameters with default fallbacks and explicit types
    potential_file     = params.get('lammps_potential_file')
    p_target_raw       = params.get('lammps_pressure_target')
    pressure_target    = float(p_target_raw) if p_target_raw is not None else None
    bridge_thickness   = float(params.get('bridge_thickness', 10.0))
    thermo_output      = params.get('lammps_thermo_output')
    
    # Kill Zone
    k_raw              = params.get('lammps_kill_stray_distance')
    kill_dist          = float(k_raw) if k_raw is not None else None
    
    # Minimization / Equilibration settings
    min_thickness_raw  = params.get('lammps_min_thickness', 'bridge')
    equil_thickness_raw = params.get('lammps_equil_thickness', None)
    dt_def, temp_def   = _default_wall_dt_temp(units)
    raw_temp           = params.get('lammps_equil_temp')
    equil_temp         = float(raw_temp) if raw_temp is not None else temp_def
    raw_damp           = params.get('lammps_equil_damp')
    equil_damp         = float(raw_damp) if raw_damp is not None else 100.0
    raw_dt             = params.get('lammps_equil_timestep')
    equil_dt           = float(raw_dt) if raw_dt is not None else dt_def
    raw_steps          = params.get('lammps_equil_steps')
    equil_steps        = int(raw_steps) if raw_steps is not None else 10000
    dt_wall            = equil_dt if (raw_dt is not None and equil_dt > 0.0) else dt_def
    temp_wall          = equil_temp if (raw_temp is not None and equil_temp > 0.0) else temp_def

    # Round region geometry (sphere or cylinder), or None for box
    md_round_spec      = params.get('md_round_spec')
    is_round           = md_round_spec is not None
    if is_round:
        round_kind     = md_round_spec['kind']
        round_center   = [float(v) for v in md_round_spec['center']]
        round_radius   = float(md_round_spec['radius'])
        round_axis     = md_round_spec.get('axis')
        round_cross    = [int(i) for i in md_round_spec['cross']]

    # Internal variables
    atom_style = _detect_atom_style(intermediate_data_path)
    is_constrained = extension is not None

    def append_kill_step(label, line_list):
        if kill_dist is not None:
            line_list.append("")
            line_list.append("# --- STRAY ATOM CLEANUP ({}) ---".format(label))
            line_list.append("variable n_pre_kill_{} equal $(count(all))".format(label))
            # Only use 'bond yes' if we have a molecular or full atom style (as demanded by LAMMPS)
            bond_kw = "bond yes " if 'molecular' in atom_style or 'full' in atom_style else ""
            line_list.append("delete_atoms region r_kill_all {}compress no".format(bond_kw))
            line_list.append("variable n_post_kill_{} equal $(count(all))".format(label))
            line_list.append("variable n_stray_{} equal $(v_n_pre_kill_{} - v_n_post_kill_{})".format(label, label, label))
            line_list.append("variable n_total_stray_deleted equal $(v_n_total_stray_deleted + v_n_stray_{})".format(label))
    
    # Calculate thermo frequency for minimization (aim for ~10 outputs, min frequency 10)
    try:
        min_max_iter = int(min_criteria.split()[2]) if len(min_criteria.split()) >= 3 else 100
    except (ValueError, IndexError):
        min_max_iter = 100
    min_thermo_freq = max(10, min_max_iter // 10)

    # Determine active directions and boundary conditions (s on walled axes allows elastic fix indent penetration)
    domain_min = params['fe_min_coords']
    domain_max = params['fe_max_coords']
    dir_labels = ['x', 'y', 'z']
    if is_round:
        active_dirs = list(round_cross)
    else:
        active_dirs = [i for i in range(3) if domain_min[i] is not None or domain_max[i] is not None]
    active_set = set(active_dirs)
    bc_load_safe = []
    bc_simulation = []
    bc_export = []
    for i in range(3):
        if i not in active_set:
            bc_load_safe.append("p")
            bc_simulation.append("p")
            bc_export.append("p")
        else:
            bc_load_safe.append("s")
            bc_simulation.append("s")
            bc_export.append("m" if (is_constrained and retain_boun) else "s")

    # Convert paths to forward slashes for LAMMPS compatibility
    if is_cluster:
        data_path_lmp = os.path.basename(intermediate_data_path).replace("\\", "/")
        base_lmp = os.path.basename(output_file_base).replace("\\", "/")
    else:
        data_path_lmp = intermediate_data_path.replace("\\", "/")
        base_lmp = output_file_base.replace("\\", "/")

    pre_path_lmp = base_lmp + "_1bounTrunPreMin.data"
    equil_path_lmp = base_lmp + "_2bounTrunEquil.data"
    post_path_lmp = base_lmp + "_3bounTrunPostMin.data"

    lines = []
    lines.append("# === FEMDcoupler: LAMMPS Preprocessing (Minimization/Equil) ===")
    lines.append("")
    lines.append("# Basic settings")
    lines.append("units {}".format(units))
    lines.append("atom_style {}".format(atom_style))
    lines.append("dimension 3")
    lines.append("boundary {} {} {}".format(bc_load_safe[0], bc_load_safe[1], bc_load_safe[2]))
    lines.append("")
    lines.append("# Read data")
    lines.append("read_data {}".format(data_path_lmp))
    lines.append("")
    # Potentials before first run 0 so ghost atoms exist for bonded pairs.
    if potential_file is not None:
        pot_path_lmp = os.path.basename(potential_file).replace("\\", "/") if is_cluster else potential_file.replace("\\", "/")
        lines.append("# Interaction potentials")
        lines.append("include {}".format(pot_path_lmp))
    if thermo_output:
        lines.append("thermo_style custom {}".format(thermo_output))
    
    # Capture original box dimensions from the data file (Optimal Periodic BCs)
    # These serve as the master geographic frame for all physics, local regions, and dipole logic.
    lines.append("variable orig_xlo equal $(xlo)")
    lines.append("variable orig_xhi equal $(xhi)")
    lines.append("variable orig_ylo equal $(ylo)")
    lines.append("variable orig_yhi equal $(yhi)")
    lines.append("variable orig_zlo equal $(zlo)")
    lines.append("variable orig_zhi equal $(zhi)")
    lines.append("variable orig_lx  equal $(lx)")
    lines.append("variable orig_ly  equal $(ly)")
    lines.append("variable orig_lz  equal $(lz)")
    
    # Aliases for dipole neutralization logic (backward compatibility)
    lines.append("variable x_init   equal v_orig_lx")
    lines.append("variable y_init   equal v_orig_ly")
    lines.append("variable z_init   equal v_orig_lz")
    lines.append("")
        
    lines.append("run 0 post no") # Sync state and apply boundary types
    lines.append("")

    if is_constrained:
        dt_wall = equil_dt if (raw_dt is not None and equil_dt > 0.0) else dt_def
        temp_wall = equil_temp if (raw_temp is not None and equil_temp > 0.0) else temp_def
        k_pref = _wall_stiffness_prefactor(units)
        lines.append("# Compute potential-independent elastic wall stiffness K for fix indent")
        lines.append("variable lmp_atom_mass atom mass")
        lines.append("compute lmp_m_min all reduce min v_lmp_atom_mass")
        lines.append("run 0 post no")
        lines.append('variable lmp_wall_K equal "{pref:.10g}*(c_lmp_m_min^1.5)/(({dt:.10g}^3)*sqrt({T:.10g}))"'.format(
            pref=k_pref, dt=dt_wall, T=temp_wall))
        lines.append("variable lmp_wall_K_const equal $(v_lmp_wall_K)")
        lines.append("uncompute lmp_m_min")
        lines.append("variable lmp_atom_mass delete")
        lines.append("variable lmp_wall_K delete")
        lines.append("")

    def append_kill_zone_def(header_comment):
        if kill_dist is None or not active_dirs:
            return
        lines.append(header_comment)
        lines.append("variable n_total_stray_deleted equal 0")
        lines.append("variable n_stray_PreMin equal 0")
        lines.append("variable n_stray_Equilibration equal 0")
        lines.append("variable n_stray_PostMin equal 0")
        eff_kill_dist = kill_dist + (extension if extension is not None else 0.0)
        if is_round:
            r_kill = round_radius + eff_kill_dist
            if round_kind == 'sphere':
                lines.append("region r_kill_all sphere {:.15g} {:.15g} {:.15g} {:.15g} units box side out".format(
                    round_center[0], round_center[1], round_center[2], r_kill))
            else:
                ax_ch = dir_labels[round_axis]
                c0, c1 = round_cross
                lines.append("region r_kill_all cylinder {} {:.15g} {:.15g} {:.15g} INF INF units box side out".format(
                    ax_ch, round_center[c0], round_center[c1], r_kill))
        else:
            kill_regions = []
            for i in active_dirs:
                d = dir_labels[i]
                lo_args = ["INF"] * 6
                lo_args[i * 2 + 1] = "$(v_orig_{}lo - {:.10g})".format(d, eff_kill_dist)
                lines.append("region r_kill_{}lo block {} units box".format(d, " ".join(lo_args)))
                hi_args = ["INF"] * 6
                hi_args[i * 2] = "$(v_orig_{}hi + {:.10g})".format(d, eff_kill_dist)
                lines.append("region r_kill_{}hi block {} units box".format(d, " ".join(hi_args)))
                kill_regions.extend(["r_kill_{}lo".format(d), "r_kill_{}hi".format(d)])
            if kill_regions:
                lines.append("region r_kill_all union {n} {rs}".format(n=len(kill_regions), rs=" ".join(kill_regions)))
        lines.append("")

    # Define kill zone here if dipole neutralization is inactive
    if not (neutralize_dipole and active_dirs):
        append_kill_zone_def("# --- STRAY ATOM KILL ZONE DEFINITION (Non-Dipole Branch) ---")

    # -------------------------------------------------------------------
    # DYNAMIC DIPOLE NEUTRALIZATION (Adaptive Physics)
    # -------------------------------------------------------------------
    if neutralize_dipole and active_dirs:
        lines.append("")
        lines.append("# --- DYNAMIC DIPOLE NEUTRALIZATION ---")
        lines.append("variable lmp_is_anion atom \"q < -0.01\"")
        
        lines.append("# Global computes for dipole state")
        lines.append("compute lmp_sys_dipole all dipole")
        lines.append("variable lmp_q_val atom q")
        lines.append("compute lmp_q_min all reduce min v_lmp_q_val")
        lines.append("variable lmp_atom_id atom id")
        lines.append("run 0 post no  # Must run once after computes are defined to initialize them")

        for i in active_dirs:
            d = dir_labels[i]
            col = i + 1 # x=1, y=2, z=3
            
            lines.append("")
            lines.append("# --- {D} DIRECTION ---".format(D=d.upper()))
            lines.append("group anions variable lmp_is_anion")
            lines.append("variable count_dec_{d} equal 0".format(d=d))
            lines.append("variable count_inc_{d} equal 0".format(d=d))
            
            lines.append("compute lmp_{d}max anions reduce max v_lmp_atom_id {d} replace 1 2".format(d=d))
            lines.append("compute lmp_{d}min anions reduce min v_lmp_atom_id {d} replace 1 2".format(d=d))
            lines.append("group anions variable lmp_is_anion")
            lines.append("run 0 post no  # initialize lmp_{d}min/max and sys_dipole".format(d=d))
            
            lines.append("")
            # Variables depending on computes MUST be defined AFTER the run 0
            lines.append("variable loop_target_id_dec_{d} equal \"round(c_lmp_{d}min[1])\"".format(d=d))
            lines.append("variable loop_target_id_inc_{d} equal \"round(c_lmp_{d}max[1])\"".format(d=d))
            lines.append("variable lmp_q_step_{d}  equal abs(c_lmp_q_min)".format(d=d))
            lines.append("variable current_dipole_{d} equal c_lmp_sys_dipole[{col}]".format(d=d, col=col))
            if is_round:
                c_val = round_center[i]
                lines.append("variable lmp_limit_{d}   equal \"0.6 * v_lmp_q_step_{d} * {diam:.15g}\"".format(d=d, diam=2.0 * round_radius))
                lines.append("variable loop_n_anions_{d} equal \"count(anions)\"".format(d=d))
                lines.append("variable loop_pos_dec_{d}  equal \"c_lmp_{d}min[2]\"".format(d=d))
                lines.append("variable loop_pos_inc_{d}  equal \"c_lmp_{d}max[2]\"".format(d=d))
                lines.append("variable loop_shift_dec_{d} equal \"2.0 * ({c:.15g} - c_lmp_{d}min[2])\"".format(d=d, c=c_val))
                lines.append("variable loop_shift_inc_{d} equal \"2.0 * ({c:.15g} - c_lmp_{d}max[2])\"".format(d=d, c=c_val))
                lines.append("label loop_{d}".format(d=d))
                lines.append("if \"${{loop_n_anions_{d}}} <= 0\" then \"jump SELF end_loop_{d}\"".format(d=d))
                lines.append("print \"Checking {D}-Dipole: ${{current_dipole_{d}}} (limit: +/-${{lmp_limit_{d}}})\"".format(D=d.upper(), d=d))
                lines.append("if \"${{current_dipole_{d}}} > ${{lmp_limit_{d}}} && ${{loop_pos_dec_{d}}} < {c:.15g}\" then \"jump SELF move_dec_{d}\"".format(d=d, c=c_val))
                lines.append("if \"${{current_dipole_{d}}} < -${{lmp_limit_{d}}} && ${{loop_pos_inc_{d}}} > {c:.15g}\" then \"jump SELF move_inc_{d}\"".format(d=d, c=c_val))
                lines.append("jump SELF end_loop_{d}".format(d=d))

                # Reflect extreme anion across center coordinate with pre-move overlap skip
                r_clear = _dipole_clearance_radius(units)
                displace_vec = ["0.0", "0.0", "0.0"]
                displace_vec[i] = "${{d{0}_delta}}".format(d)
                chk_coords = [
                    "$(v_d{0}_pos_before+v_d{0}_delta)".format(d) if k == i else "$(bound(to_move,{0}min))".format(dir_labels[k])
                    for k in range(3)
                ]
                for move_kind, count_kind, ext_kind, arrow_lbl in (
                    ("dec", "dec", "min", "lo/hi reflect"),
                    ("inc", "inc", "max", "hi/lo reflect"),
                ):
                    lines.append("label move_{mk}_{d}".format(mk=move_kind, d=d))
                    lines.append("variable d{0}_move_id equal ${{loop_target_id_{1}_{0}}}".format(d, move_kind))
                    lines.append("group to_move id ${{d{0}_move_id}}".format(d))
                    lines.append("variable d{0}_pos_before equal c_lmp_{0}{1}[2]".format(d, ext_kind))
                    lines.append("variable d{0}_delta equal ${{loop_shift_{1}_{0}}}".format(d, move_kind))
                    lines.append("region r_chk sphere {cx} {cy} {cz} {rc:.10g} units box".format(
                        cx=chk_coords[0], cy=chk_coords[1], cz=chk_coords[2], rc=r_clear))
                    lines.append("variable n_chk equal $(count(all,r_chk))")
                    lines.append("region r_chk delete")
                    lines.append("if \"${n_chk} > 0\" then &")
                    lines.append("  \"print 'Skipped reflected anion (ID: ${{d{0}_move_id}}): target occupied'\" &".format(d))
                    lines.append("  \"group anions subtract anions to_move\" &")
                    lines.append("  \"group to_move clear\" &")
                    lines.append("  \"run 0 post no\" &")
                    lines.append("  \"jump SELF loop_{0}\"".format(d))
                    lines.append("displace_atoms to_move move {0}".format(" ".join(displace_vec)))
                    lines.append("variable d{0}_pos_after equal v_d{0}_pos_before+v_d{0}_delta".format(d))
                    lines.append("variable count_{1}_{0} equal $(v_count_{1}_{0}+1)".format(d, count_kind))
                    lines.append("print 'Reflected anion (ID: ${{d{d}_move_id}}) across {d}-center ({lbl}, {D}: ${{d{d}_pos_before}} -> ${{d{d}_pos_after}})'".format(
                        D=d.upper(), d=d, lbl=arrow_lbl))
                    lines.append("group anions subtract anions to_move")
                    lines.append("group to_move clear")
                    lines.append("run 0 post no")
                    lines.append("jump SELF loop_{0}".format(d))

                lines.append("label end_loop_{d}".format(d=d))
            else:
                lines.append("variable lmp_limit_{d}   equal \"0.6 * v_lmp_q_step_{d} * v_{d}_init\"".format(d=d))
                lines.append("label loop_{d}".format(d=d))
                lines.append("print \"Checking {D}-Dipole: ${{current_dipole_{d}}} (limit: +/-${{lmp_limit_{d}}})\"".format(D=d.upper(), d=d))
                # Case A: Dipole too positive -> Decrease by moving an anion from lo to hi
                lines.append("if \"${{current_dipole_{d}}} > ${{lmp_limit_{d}}}\" then &".format(d=d))
                lines.append("  \"group to_move id ${{loop_target_id_dec_{0}}}\" &".format(d))
                lines.append("  \"variable d{0}_pos_before equal c_lmp_{0}min[2]\" &".format(d))
                displace_vec = ["0.0", "0.0", "0.0"]
                displace_vec[i] = "${{{0}_init}}".format(d)
                lines.append("  \"displace_atoms to_move move {0}\" &".format(" ".join(displace_vec)))
                lines.append("  \"run 0 post no\" &")
                lines.append("  \"variable d{0}_pos_after equal v_d{0}_pos_before+${{{0}_init}}\" &".format(d))
                lines.append("  \"variable count_dec_{0} equal $(v_count_dec_{0}+1)\" &".format(d))
                lines.append("  \"print 'Moved anion (ID: ${{loop_target_id_dec_{d}}}) from {d}lo to {d}hi ({D}: ${{d{d}_pos_before}} -> ${{d{d}_pos_after}})'\" &".format(D=d.upper(), d=d))
                lines.append("  \"group anions subtract anions to_move\" &")  # exclude moved atom from future picks
                lines.append("  \"group to_move clear\" &")
                lines.append("  \"jump SELF loop_{0}\"".format(d))
                # Case B: Dipole too negative -> Increase by moving an anion from hi to lo
                lines.append("if \"${{current_dipole_{d}}} < -${{lmp_limit_{d}}}\" then &".format(d=d))
                lines.append("  \"group to_move id ${{loop_target_id_inc_{0}}}\" &".format(d))
                lines.append("  \"variable d{0}_pos_before equal c_lmp_{0}max[2]\" &".format(d))
                displace_vec_neg = ["0.0", "0.0", "0.0"]
                displace_vec_neg[i] = "-${{{0}_init}}".format(d)
                lines.append("  \"displace_atoms to_move move {0}\" &".format(" ".join(displace_vec_neg)))
                lines.append("  \"run 0 post no\" &")
                lines.append("  \"variable d{0}_pos_after equal v_d{0}_pos_before-${{{0}_init}}\" &".format(d))
                lines.append("  \"variable count_inc_{0} equal $(v_count_inc_{0}+1)\" &".format(d))
                lines.append("  \"print 'Moved anion (ID: ${{loop_target_id_inc_{d}}}) from {d}hi to {d}lo ({D}: ${{d{d}_pos_before}} -> ${{d{d}_pos_after}})'\" &".format(D=d.upper(), d=d))
                lines.append("  \"group anions subtract anions to_move\" &")  # exclude moved atom from future picks
                lines.append("  \"group to_move clear\" &")
                lines.append("  \"jump SELF loop_{0}\"".format(d))

            lines.append("print \"Dipole Moment Neutralization in {D} finished: ${{count_inc_{d}}} atoms moved to lo, ${{count_dec_{d}}} atoms moved to hi.\"".format(D=d.upper(), d=d))

        lines.append("")
        lines.append("# Cleanup dipole variables")
        lines.append("uncompute lmp_sys_dipole")
        lines.append("uncompute lmp_q_min")
        for d in dir_labels:
            if d in [dir_labels[id] for id in active_dirs]:
                lines.append("uncompute lmp_{0}min".format(d))
                lines.append("uncompute lmp_{0}max".format(d))
        lines.append("variable lmp_atom_id delete")
        lines.append("")

        if not is_round:
            lines.append("# --- Re-center system to initial geometric center ---")
            for i, d in enumerate(dir_labels):
                lines.append("variable {d}_new_min equal $(bound(all,{d}min))".format(d=d))
                lines.append("variable {d}_new_max equal $(bound(all,{d}max))".format(d=d))
                lines.append("variable {d}_shift equal \"((v_orig_{d}lo+v_orig_{d}hi)/2) - ((v_{d}_new_min+v_{d}_new_max)/2)\"".format(d=d))

            displace_all_vec = ["0.0", "0.0", "0.0"]
            for i in active_dirs:
                d = dir_labels[i]
                displace_all_vec[i] = "${{{d}_shift}}".format(d=d)

            lines.append("displace_atoms all move {0}".format(" ".join(displace_all_vec)))
            lines.append("run 0 post no  # Sync state after re-centering")
            
            for i, d in enumerate(dir_labels):
                lines.append("variable {d}_new_min delete".format(d=d))
                lines.append("variable {d}_new_max delete".format(d=d))
                lines.append("variable {d}_shift delete".format(d=d))
            lines.append("")

        append_kill_zone_def("# --- STRAY ATOM KILL ZONE DEFINITION ---")

        lines.append("print \"DIPOLE NEUTRALIZATION SUMMARY:\"")
        for i in active_dirs:
            d = dir_labels[i]
            lines.append("print \"  {D}-Direction: ${{count_inc_{d}}} atoms moved to lo, ${{count_dec_{d}}} atoms moved to hi\"".format(D=d.upper(), d=d))
        lines.append("")
        lines.append("")


    wall_fix_ids = []
    if is_constrained:
        lines.append("# Apply auto-scaled elastic walls (fix indent)")

        if is_round:
            r_wall = round_radius + extension
            if round_kind == 'sphere':
                lines.append("fix f_wall_round all indent $(v_lmp_wall_K_const) sphere {:.15g} {:.15g} {:.15g} {:.15g} side in units box".format(
                    round_center[0], round_center[1], round_center[2], r_wall))
            else:
                ax_ch = dir_labels[round_axis]
                c0, c1 = round_cross
                lines.append("fix f_wall_round all indent $(v_lmp_wall_K_const) cylinder {} {:.15g} {:.15g} {:.15g} side in units box".format(
                    ax_ch, round_center[c0], round_center[c1], r_wall))
            lines.append("fix_modify f_wall_round energy yes")
            wall_fix_ids.append("f_wall_round")
        else:
            for i in active_dirs:
                d = dir_labels[i]
                flo = "f_wall_{}lo".format(d)
                fhi = "f_wall_{}hi".format(d)
                lines.append("fix {} all indent $(v_lmp_wall_K_const) plane {} $(v_orig_{}lo - {:.10g}) lo units box".format(flo, d, d, extension))
                lines.append("fix_modify {} energy yes".format(flo))
                lines.append("fix {} all indent $(v_lmp_wall_K_const) plane {} $(v_orig_{}hi + {:.10g}) hi units box".format(fhi, d, d, extension))
                lines.append("fix_modify {} energy yes".format(fhi))
                wall_fix_ids.extend([flo, fhi])
        lines.append("")


    # Bridge pressure compensation
    pressure_bridge = pressure_target is not None
    if pressure_bridge:
        assert pressure_target is not None
        p_factor = _pressure_force_conversion_factor(units)

        lines.append("# Bridge pressure compensation: Constant per-atom forces applied based on boundary surface area")
        if is_round:
            r_press_in = max(0.0, round_radius - bridge_thickness)
            if round_kind == 'sphere':
                lines.append("region r_bridge_round sphere {:.15g} {:.15g} {:.15g} {:.15g} units box side out".format(
                    round_center[0], round_center[1], round_center[2], r_press_in))
                area_expr = "{:.15g}".format(4.0 * math.pi * (round_radius ** 2 - round_radius * bridge_thickness + (bridge_thickness ** 2) / 3.0))
            else:
                ax_ch = dir_labels[round_axis]
                c0, c1 = round_cross
                lines.append("region r_bridge_round cylinder {} {:.15g} {:.15g} {:.15g} INF INF units box side out".format(
                    ax_ch, round_center[c0], round_center[c1], r_press_in))
                area_expr = "{:.15g}*v_orig_l{}".format(2.0 * math.pi * (round_radius - 0.5 * bridge_thickness), ax_ch)
            lines.append("group g_bridge_round region r_bridge_round")
            lines.append("variable count_bridge_round equal count(g_bridge_round)")
            lines.append("variable force_press_round equal (v_count_bridge_round>0)*({p}*{area}*{pf}/(v_count_bridge_round+1.0e-12))".format(
                p=pressure_target, area=area_expr, pf=p_factor))
            lines.append("variable force_press_round_const equal $(v_force_press_round)")
            cross_terms = "+".join("({d}-({c:.15g}))^2".format(d=dir_labels[i], c=round_center[i]) for i in round_cross)
            lines.append('variable lmp_r_press atom "sqrt({})+1.0e-12"'.format(cross_terms))
            f_comps = ["0.0", "0.0", "0.0"]
            for i in round_cross:
                d = dir_labels[i]
                lines.append('variable fpress_{d} atom "-v_force_press_round_const*({d}-({c:.15g}))/v_lmp_r_press"'.format(
                    d=d, c=round_center[i]))
                f_comps[i] = "v_fpress_{}".format(d)
            lines.append('variable epress_round atom "v_force_press_round_const*v_lmp_r_press"')
            lines.append("fix fix_press_round g_bridge_round addforce {} {} {} energy v_epress_round".format(
                f_comps[0], f_comps[1], f_comps[2]))
            if do_pre or do_post:
                lines.append("fix_modify fix_press_round energy yes")
        else:
            for i in active_dirs:
                d = dir_labels[i]
                lines.append("variable {d}lo_bridge equal v_orig_{d}lo+{bt}".format(d=d, bt=bridge_thickness))
                lines.append("variable {d}hi_bridge equal v_orig_{d}hi-{bt}".format(d=d, bt=bridge_thickness))

                # Build region block arguments based on dimension; LAMMPS block args: xlo xhi ylo yhi zlo zhi
                region_lo_args = ["INF", "INF", "INF", "INF", "INF", "INF"]
                region_hi_args = ["INF", "INF", "INF", "INF", "INF", "INF"]
                region_lo_args[i * 2 + 1] = "$(v_{}lo_bridge)".format(d)  # upper bound = bridge boundary
                region_hi_args[i * 2] = "$(v_{}hi_bridge)".format(d)      # lower bound = bridge boundary

                lines.append("region r_bridge_{d}lo block {args} units box".format(d=d, args=" ".join(region_lo_args)))
                lines.append("region r_bridge_{d}hi block {args} units box".format(d=d, args=" ".join(region_hi_args)))

                lines.append("group g_bridge_{d}lo region r_bridge_{d}lo".format(d=d))
                lines.append("group g_bridge_{d}hi region r_bridge_{d}hi".format(d=d))
                lines.append("variable count_bridge_{d}lo equal count(g_bridge_{d}lo)".format(d=d))
                lines.append("variable count_bridge_{d}hi equal count(g_bridge_{d}hi)".format(d=d))

                # Force variables: F = P * A_cross * conversion / N_atoms
                # We use the static v_orig_l variables captured from the initial data file bounds.
                length_exprs = []
                for j in range(3):
                    if j != i:
                        length_exprs.append("v_orig_l{}".format(dir_labels[j]))
                
                area_expr = "{}*{}".format(length_exprs[0], length_exprs[1])

                lines.append("variable force_press_{d}lo equal (v_count_bridge_{d}lo>0)*({p}*{area}*{pf}/(v_count_bridge_{d}lo+1.0e-12))".format(d=d, p=pressure_target, area=area_expr, pf=p_factor))
                lines.append("variable force_press_{d}hi equal (v_count_bridge_{d}hi>0)*(-{p}*{area}*{pf}/(v_count_bridge_{d}hi+1.0e-12))".format(d=d, p=pressure_target, area=area_expr, pf=p_factor))

                # Apply addforce with constant evaluation ($(v_...) for minimization)
                force_lo = ["0.0", "0.0", "0.0"]
                force_hi = ["0.0", "0.0", "0.0"]
                force_lo[i] = "$(v_force_press_{}lo)".format(d)
                force_hi[i] = "$(v_force_press_{}hi)".format(d)

                lines.append("fix fix_press_{d}lo g_bridge_{d}lo addforce {fx} {fy} {fz}".format(d=d, fx=force_lo[0], fy=force_lo[1], fz=force_lo[2]))
                
                # Note: We evaluate energy if any minimization (pre or post) is requested.
                if do_pre or do_post:
                    lines.append("fix_modify fix_press_{d}lo energy yes".format(d=d))
                
                lines.append("fix fix_press_{d}hi g_bridge_{d}hi addforce {fx} {fy} {fz}".format(d=d, fx=force_hi[0], fy=force_hi[1], fz=force_hi[2]))
                
                if do_pre or do_post:
                    lines.append("fix_modify fix_press_{d}hi energy yes".format(d=d))


    # Resolve mobile surface thickness for minimization
    if min_thickness_raw == 'bridge':
        mobile_thickness = bridge_thickness
    elif isinstance(min_thickness_raw, (int, float)):
        mobile_thickness = float(min_thickness_raw)
    else:
        mobile_thickness = None  # all atoms mobile

    def setup_freeze_interior(thickness, prefix):
        if thickness is not None and active_dirs:
            if is_round:
                r_inner = round_radius - thickness
                if r_inner <= 1.0e-9:
                    return False
                if round_kind == 'sphere':
                    lines.append("region r_interior_{p} sphere {cx:.15g} {cy:.15g} {cz:.15g} {r:.15g} units box side in".format(
                        p=prefix, cx=round_center[0], cy=round_center[1], cz=round_center[2], r=r_inner))
                else:
                    ax_ch = dir_labels[round_axis]
                    c0, c1 = round_cross
                    lines.append("region r_interior_{p} cylinder {ax} {c0:.15g} {c1:.15g} {r:.15g} INF INF units box side in".format(
                        p=prefix, ax=ax_ch, c0=round_center[c0], c1=round_center[c1], r=r_inner))
                lines.append("group g_interior_{p} region r_interior_{p}".format(p=prefix))
                lines.append("group g_surf_{p}_all subtract all g_interior_{p}".format(p=prefix))
                lines.append("fix freeze_interior_{p} g_interior_{p} setforce 0.0 0.0 0.0".format(p=prefix))
                lines.append("")
                return True
            # Build union of mobile (surface) regions, then freeze complement
            region_names = []
            for i in active_dirs:
                d = dir_labels[i]
                # Define boundary variables for LAMMPS
                lines.append("variable {d}surf_{p}_lo equal v_orig_{d}lo+{t}".format(d=d, p=prefix, t=thickness))
                lines.append("variable {d}surf_{p}_hi equal v_orig_{d}hi-{t}".format(d=d, p=prefix, t=thickness))
                # lo surface slab
                lo_args = ["INF", "INF", "INF", "INF", "INF", "INF"]
                lo_args[i * 2 + 1] = "$(v_{}surf_{}_lo)".format(d, prefix)
                lines.append("region r_surf_{p}_{d}lo block {args} units box".format(p=prefix, d=d, args=" ".join(lo_args)))
                region_names.append("r_surf_{p}_{d}lo".format(p=prefix, d=d))
                # hi surface slab
                hi_args = ["INF", "INF", "INF", "INF", "INF", "INF"]
                hi_args[i * 2] = "$(v_{}surf_{}_hi)".format(d, prefix)
                lines.append("region r_surf_{p}_{d}hi block {args} units box".format(p=prefix, d=d, args=" ".join(hi_args)))
                region_names.append("r_surf_{p}_{d}hi".format(p=prefix, d=d))

            if region_names:
                lines.append("region r_surf_{p}_all union {n} {rn}".format(p=prefix, n=len(region_names), rn=" ".join(region_names)))
                lines.append("group g_surf_{p}_all region r_surf_{p}_all".format(p=prefix))
                lines.append("group g_interior_{p} subtract all g_surf_{p}_all".format(p=prefix))
                lines.append("fix freeze_interior_{p} g_interior_{p} setforce 0.0 0.0 0.0".format(p=prefix))
                lines.append("")
                return True
        return False

    def append_export(path, is_final):
        lines.append("")
        if is_round:
            cross_terms = "+".join("({d}-({c:.15g}))^2".format(d=dir_labels[i], c=round_center[i]) for i in round_cross)
            lines.append('variable lmp_r_export atom "sqrt({})"'.format(cross_terms))
            lines.append("compute lmp_rmax_export all reduce max v_lmp_r_export")
            lines.append("run 0 post no")
            if is_constrained and retain_boun:
                r_target = round_radius + extension
                lines.append('variable lmp_rexp equal "({rt:.15g}>c_lmp_rmax_export)*{rt:.15g}+({rt:.15g}<=c_lmp_rmax_export)*c_lmp_rmax_export"'.format(
                    rt=r_target))
            else:
                lines.append("variable lmp_rexp equal c_lmp_rmax_export")
            cb_export_args = []
            for i in round_cross:
                d = dir_labels[i]
                lines.append('variable lmp_exp_{d}lo equal "{c:.15g} - v_lmp_rexp"'.format(d=d, c=round_center[i]))
                lines.append('variable lmp_exp_{d}hi equal "{c:.15g} + v_lmp_rexp"'.format(d=d, c=round_center[i]))
                cb_export_args.append("{d} final $(v_lmp_exp_{d}lo) $(v_lmp_exp_{d}hi)".format(d=d))
            bc_round_export = ["p" if i not in active_set else "m" for i in range(3)]
            lines.append("change_box all {} boundary {}".format(" ".join(cb_export_args), " ".join(bc_round_export)))
            lines.append("write_data {} nocoeff".format(path))
            lines.append("uncompute lmp_rmax_export")
            lines.append("variable lmp_r_export delete")
            lines.append("variable lmp_rexp delete")
            for i in round_cross:
                d = dir_labels[i]
                lines.append("variable lmp_exp_{d}lo delete".format(d=d))
                lines.append("variable lmp_exp_{d}hi delete".format(d=d))
            if not is_final:
                lines.append("change_box all boundary " + " ".join(bc_simulation))
            return

        if not is_constrained:
            lines.append("write_data {} nocoeff".format(path))
            return

        if retain_boun:
            lines.append("# Export retaining extended boundaries (expanding only if elastic wall allowed tiny transient overshoot)")
            cb_export_args = []
            for i in active_dirs:
                d = dir_labels[i]
                lines.append('variable lmp_exp_{d}lo equal "(v_orig_{d}lo-({e:.10g})<bound(all,{d}min))*(v_orig_{d}lo-({e:.10g}))+(v_orig_{d}lo-({e:.10g})>=bound(all,{d}min))*bound(all,{d}min)"'.format(
                    d=d, e=extension))
                lines.append('variable lmp_exp_{d}hi equal "(v_orig_{d}hi+({e:.10g})>bound(all,{d}max))*(v_orig_{d}hi+({e:.10g}))+(v_orig_{d}hi+({e:.10g})<=bound(all,{d}max))*bound(all,{d}max)"'.format(
                    d=d, e=extension))
                cb_export_args.append("{d} final $(v_lmp_exp_{d}lo) $(v_lmp_exp_{d}hi)".format(d=d))
            lines.append("change_box all {} boundary {}".format(" ".join(cb_export_args), " ".join(bc_export)))
            lines.append("write_data {} nocoeff".format(path))
            for i in active_dirs:
                d = dir_labels[i]
                lines.append("variable lmp_exp_{d}lo delete".format(d=d))
                lines.append("variable lmp_exp_{d}hi delete".format(d=d))
            if not is_final:
                lines.append("change_box all boundary " + " ".join(bc_simulation))
        else:
            lines.append("# Shrink wrap boundaries for clean data export")
            lines.append("write_data {} nocoeff".format(path))

    if do_pre:
        lines.append("")
        lines.append("# === PRE-EQUILIBRATION ENERGY MINIMIZATION ===")
        has_freeze_pre = setup_freeze_interior(mobile_thickness, "pre")

        lines.append("reset_timestep 0")
        lines.append("thermo {}".format(min_thermo_freq))
        lines.append("thermo_modify flush yes")
        lines.append("min_style {}".format(min_style))
        lines.append("minimize {}".format(min_criteria))

        append_kill_step("PreMin", lines)

        if has_freeze_pre:
            lines.append("unfix freeze_interior_pre")

        append_export(pre_path_lmp, not (do_equil or do_post))

    if do_equil:
        lines.append("")
        lines.append("# === TIME INTEGRATION (EQUILIBRATION) ===")

        if pressure_bridge:
            if is_round:
                if do_pre and kill_dist is not None:
                    lines.append("variable force_press_round_const equal $(v_force_press_round)")
            else:
                lines.append("# Switch pressure compensation to dynamic variable evaluation for integration")
                for i in active_dirs:
                    d = dir_labels[i]
                    lines.append("unfix fix_press_{d}lo".format(d=d))
                    lines.append("unfix fix_press_{d}hi".format(d=d))
                    integ_force_lo = ["0.0", "0.0", "0.0"]
                    integ_force_hi = ["0.0", "0.0", "0.0"]
                    integ_force_lo[i] = "v_force_press_{d}lo".format(d=d)
                    integ_force_hi[i] = "v_force_press_{d}hi".format(d=d)
                    lines.append("fix fix_integ_press_{d}lo g_bridge_{d}lo addforce {fx} {fy} {fz}".format(d=d, fx=integ_force_lo[0], fy=integ_force_lo[1], fz=integ_force_lo[2]))
                    lines.append("fix fix_integ_press_{d}hi g_bridge_{d}hi addforce {fx} {fy} {fz}".format(d=d, fx=integ_force_hi[0], fy=integ_force_hi[1], fz=integ_force_hi[2]))

        # Resolve mobile surface thickness for equilibration
        if equil_thickness_raw == 'bridge':
            equil_mobile_thickness = bridge_thickness
        elif isinstance(equil_thickness_raw, (int, float)):
            equil_mobile_thickness = float(equil_thickness_raw)
        else:
            equil_mobile_thickness = None  # all atoms mobile

        has_freeze_equil = setup_freeze_interior(equil_mobile_thickness, "equil")
        
        # Setup velocity and integration
        lines.append("reset_timestep 0")
        lines.append("timestep {}".format(equil_dt))
        
        if has_freeze_equil:
            lines.append("velocity g_surf_equil_all create {T} 87287 dist gaussian loop geom rot yes".format(T=equil_temp))
            lines.append("fix f_nvt g_surf_equil_all nvt temp {T} {T} {D}".format(T=equil_temp, D=(equil_damp * equil_dt)))
        else:
            lines.append("velocity all create {T} 87287 dist gaussian loop geom rot yes".format(T=equil_temp))
            lines.append("fix f_nvt all nvt temp {T} {T} {D}".format(T=equil_temp, D=(equil_damp * equil_dt)))
            if is_round:
                if round_kind == 'sphere':
                    lines.append("fix f_mom all momentum 100 linear 1 1 1 angular")
                else:
                    lin = ["1" if i in round_cross else "0" for i in range(3)]
                    lines.append("fix f_mom all momentum 100 linear {} {} {}".format(lin[0], lin[1], lin[2]))
            
        equil_thermo_freq = max(10, equil_steps // 10)
        lines.append("thermo {}".format(equil_thermo_freq))
        lines.append("thermo_modify flush yes")
        lines.append("run {}".format(equil_steps))

        append_kill_step("Equilibration", lines)

        if has_freeze_equil:
            lines.append("unfix f_nvt")
            lines.append("unfix freeze_interior_equil")
        else:
            lines.append("unfix f_nvt")
            if is_round:
                lines.append("unfix f_mom")
            
        # Unfix dynamic integration pressure forces for box mode
        if pressure_bridge and not is_round:
            if do_post:
                lines.append("")
                lines.append("# Switch pressure compensation back to static for post-minimization")
            else:
                lines.append("")
                lines.append("# Remove dynamic pressure compensation fixes")
            for i in active_dirs:
                d = dir_labels[i]
                lines.append("unfix fix_integ_press_{d}lo".format(d=d))
                lines.append("unfix fix_integ_press_{d}hi".format(d=d))
                if do_post:
                    # Re-apply with static (immediate) evaluation for minimization
                    static_force_lo = ["0.0", "0.0", "0.0"]
                    static_force_hi = ["0.0", "0.0", "0.0"]
                    static_force_lo[i] = "${{force_press_{d}lo}}".format(d=d)
                    static_force_hi[i] = "${{force_press_{d}hi}}".format(d=d)
                    lines.append("fix fix_press_{d}lo g_bridge_{d}lo addforce {fx} {fy} {fz}".format(d=d, fx=static_force_lo[0], fy=static_force_lo[1], fz=static_force_lo[2]))
                    lines.append("fix_modify fix_press_{d}lo energy yes".format(d=d))
                    lines.append("fix fix_press_{d}hi g_bridge_{d}hi addforce {fx} {fy} {fz}".format(d=d, fx=static_force_hi[0], fy=static_force_hi[1], fz=static_force_hi[2]))
                    lines.append("fix_modify fix_press_{d}hi energy yes".format(d=d))
            
        append_export(equil_path_lmp, not do_post)

    if do_post:
        lines.append("")
        lines.append("# === POST-EQUILIBRATION ENERGY MINIMIZATION ===")

        if pressure_bridge and is_round and (do_pre or do_equil) and kill_dist is not None:
            lines.append("variable force_press_round_const equal $(v_force_press_round)")

        has_freeze_post = setup_freeze_interior(mobile_thickness, "post")

        lines.append("reset_timestep 0")
        lines.append("thermo {}".format(min_thermo_freq))
        lines.append("thermo_modify flush yes")
        lines.append("min_style {}".format(min_style))
        lines.append("minimize {}".format(min_criteria))

        append_kill_step("PostMin", lines)

        if has_freeze_post:
            lines.append("unfix freeze_interior_post")

        append_export(post_path_lmp, True)

    if is_constrained and wall_fix_ids:
        lines.append("")
        lines.append("# Clean up elastic wall fixes")
        for fid in wall_fix_ids:
            lines.append("unfix {}".format(fid))

    if kill_dist is not None:
        lines.append("")
        summary_expr = "STRAY ATOM SUMMARY: "
        parts = []
        if do_pre:   parts.append("PreMin=${n_stray_PreMin}")
        if do_equil: parts.append("Equil=${n_stray_Equilibration}")
        if do_post:  parts.append("PostMin=${n_stray_PostMin}")
        lines.append("print \"{}{} | Total=${{n_total_stray_deleted}} atoms removed.\"".format(summary_expr, ", ".join(parts)))

    return "\n".join(lines)


# ==============================================================================
# Preprocessing cache
# ==============================================================================
# Identical systems (same intermediate bytes, settings, potential) run LAMMPS once

_PREPROCESS_CACHE_FIELDS = (
    "lammps_units", "lammps_minimization", "lammps_min_style", "lammps_min_criteria",
    "lammps_min_thickness", "lammps_equilibration", "lammps_equil_steps",
    "lammps_equil_timestep", "lammps_equil_temp", "lammps_equil_damp",
    "lammps_equil_thickness", "lammps_pressure_target", "lammps_fixed_boun_extension",
    "lammps_export_fixed_boundary", "lammps_neutralize_dipole", "lammps_kill_stray_distance",
    "fe_min_coords", "fe_max_coords", "bridge_thickness",
    "md_region_shape", "md_round_spec",
)

_CACHE_STALE = float(os.environ.get("FEMDCOUPLER_PREPROCESS_CACHE_STALE", 6 * 3600))


def _preprocess_result_path(params, output_file_base):
    mode = params.get('lammps_minimization', False)
    if mode in ('post', 'dual'):
        return output_file_base + "_3bounTrunPostMin.data"
    if params.get('lammps_equilibration', False):
        return output_file_base + "_2bounTrunEquil.data"
    if mode in (True, 'pre'):
        return output_file_base + "_1bounTrunPreMin.data"
    raise ValueError("LAMMPS preprocessing was invoked without minimization or equilibration flags active.")


def _cache_key(params, intermediate_data_path):
    digest = hashlib.sha256()
    with open(intermediate_data_path, "rb") as handle:
        digest.update(handle.read())
    digest.update(repr(sorted((name, params.get(name)) for name in _PREPROCESS_CACHE_FIELDS)).encode("utf-8"))
    potential = params.get("lammps_potential_file")
    for path in [potential] + _potential_dependency_files(potential):
        if path and os.path.isfile(path):
            with open(path, "rb") as handle:
                digest.update(handle.read())
    return digest.hexdigest()


def _cache_paths(key):
    root = os.environ.get("FEMDCOUPLER_PREPROCESS_CACHE_DIR") or os.path.join(os.getcwd(), "_preprocess_cache")
    os.makedirs(root, exist_ok=True)
    return tuple(os.path.join(root, key + ext) for ext in (".data", ".lock", ".failed"))


def _remove(path):
    """Delete a cache marker, tolerating races with other workers"""
    try:
        os.remove(path)
    except OSError:
        pass


def _write_cluster_handshake(params, output_file_base, key):
    """Deduplicated domains still need their .ready marker for SLURM packaging"""
    shared = params.get("lammps_cluster_dir")
    if not shared or str(params.get("lammps_execution_mode", "")).lower() not in ("slurm", "cluster"):
        return
    folder = os.path.join(shared, os.path.basename(output_file_base))
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "DEDUPLICATED.txt"), "w") as handle:
        handle.write("Reuses the preprocessing result of an identical MD system.\n")
        handle.write("Cache key: {}\nNo LAMMPS job was created for this domain.\n".format(key))
    with open(os.path.join(folder, ".ready"), "w") as handle:
        handle.write("ready\n")


def _cache_claim(paths, announce):
    """Cached result path, or None when this process must compute it"""
    data_path, lock_path, failed_path = paths
    while True:
        if os.path.isfile(data_path):
            return data_path
        try:
            os.close(os.open(lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
        except FileExistsError:
            pass
        except OSError:
            return None
        else:
            if os.path.isfile(data_path):
                # Result published while we were taking the lock
                _remove(lock_path)
                return data_path
            _remove(failed_path)
            return None
        if os.path.isfile(failed_path):
            with open(failed_path) as handle:
                raise RuntimeError("Identical MD preprocessing case failed in another worker: " + handle.read().strip())
        try:
            locked_for = time.time() - os.path.getmtime(lock_path)
        except OSError:
            continue
        if locked_for > _CACHE_STALE:
            _remove(lock_path)
            continue
        print("  [cache] Identical system is already being processed by another worker; reusing that "
              "result instead of running LAMMPS again...", flush=True)
        try:
            announce()
        except Exception as exc:
            print("  [cache] WARNING: could not write the cluster handshake: {}".format(exc))
        while not os.path.isfile(data_path):
            if os.path.isfile(failed_path):
                with open(failed_path) as handle:
                    raise RuntimeError("Identical MD preprocessing case failed in another worker: " + handle.read().strip())
            time.sleep(1)
        return data_path


def run_lammps_preprocess(params, intermediate_data_path, output_file_base):
    """LAMMPS preprocessing; identical systems reuse the first result"""
    if params.get('lammps_cluster_prepare_only') and str(params.get('lammps_execution_mode', 'local')).lower() in ('slurm', 'cluster'):
        shared_dir = params.get('lammps_cluster_dir')
        if shared_dir:
            try:
                os.makedirs(shared_dir, exist_ok=True)
                key = _cache_key(params, intermediate_data_path)
                prep_lock = os.path.join(shared_dir, '.prep_' + key)
                try:
                    fd = os.open(prep_lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                    try:
                        os.write(fd, _preprocess_result_path(params, output_file_base).encode('utf-8'))
                    finally:
                        os.close(fd)
                except FileExistsError:
                    _write_cluster_handshake(params, output_file_base, key)
                    return None
            except (OSError, IOError):
                pass
        return _run_lammps_preprocess_uncached(params, intermediate_data_path, output_file_base)

    if str(os.environ.get("FEMDCOUPLER_PREPROCESS_CACHE", "1")).strip().lower() in ("0", "false", "no", "off"):
        return _run_lammps_preprocess_uncached(params, intermediate_data_path, output_file_base)

    final_data_path = _preprocess_result_path(params, output_file_base)
    try:
        key = _cache_key(params, intermediate_data_path)
        data_path, lock_path, failed_path = _cache_paths(key)
    except (OSError, IOError) as exc:
        print("  [cache] WARNING: cache unavailable ({}); running without deduplication.".format(exc))
        return _run_lammps_preprocess_uncached(params, intermediate_data_path, output_file_base)

    if _cache_claim((data_path, lock_path, failed_path),
                    lambda: _write_cluster_handshake(params, output_file_base, key)):
        shutil.copy2(data_path, final_data_path)
        _write_cluster_handshake(params, output_file_base, key)
        with open(output_file_base + "_preprocess.in", "w") as handle:
            handle.write(_generate_lammps_script(params, intermediate_data_path, output_file_base))
        print("=" * 70)
        print("  DEDUPLICATED: this MD system was already preprocessed with identical settings,")
        print("  so the stored result is reused instead of running LAMMPS again.")
        print("=" * 70, flush=True)
        return final_data_path

    try:
        result = _run_lammps_preprocess_uncached(params, intermediate_data_path, output_file_base)
    except BaseException as exc:
        try:
            with open(failed_path, "w") as handle:
                handle.write("{}: {}".format(type(exc).__name__, exc))
        except OSError:
            pass
        _remove(lock_path)
        raise
    try:
        shutil.copy2(result, data_path + ".tmp")
        os.replace(data_path + ".tmp", data_path)
    except OSError as exc:
        print("  [cache] WARNING: could not store the result ({}); this run continues uncached.".format(exc))
        _remove(data_path + ".tmp")
    _remove(lock_path)
    return result


def _run_lammps_preprocess_uncached(params, intermediate_data_path, output_file_base):
    """
    Runs the LAMMPS preprocessing (energy minimization and/or equilibration with optional bridge
    pressure compensation).

    Args:
        params: dict with all FEMDcoupler parameters
        intermediate_data_path: path to the intermediate .data file
            (after boundary cutting and chain cleanup)
        output_file_base: base output file path (without extension),
            used to derive the processed .data filename and script name

    Returns:
        Path to the processed .data file.
    """
    lammps_local_command = params.get('lammps_local_command', 'lmp')
    min_param = params.get('lammps_minimization', False)
    do_pre = min_param in (True, 'pre', 'dual')
    do_post = min_param in ('post', 'dual')
    do_equil = bool(params.get('lammps_equilibration', False))
    
    if do_post:
        final_data_path = output_file_base + "_3bounTrunPostMin.data"
    elif do_equil:
        final_data_path = output_file_base + "_2bounTrunEquil.data"
    elif do_pre:
        final_data_path = output_file_base + "_1bounTrunPreMin.data"
    else:
        raise ValueError("LAMMPS preprocessing was invoked without minimization or equilibration flags active.")
        
    script_path = output_file_base + "_preprocess.in"

    # Generate LAMMPS input script
    script_content = _generate_lammps_script(
        params, intermediate_data_path, output_file_base
    )

    # Write input script
    script_dir = os.path.dirname(script_path)
    if script_dir and not os.path.exists(script_dir):
        os.makedirs(script_dir)

    exec_mode = params.get('lammps_execution_mode', 'local').lower()
    is_cluster = exec_mode in ('slurm', 'cluster')
    is_manual = exec_mode == 'manual'

    if is_cluster or is_manual:
        # Cluster or Manual execution branch
        mode_label = "CLUSTER" if is_cluster else "MANUAL"
        print("-" * 35 + " {} RUN PREPARATION ".format(mode_label) + "-" * 35)

        if is_cluster:
            shared_cluster_dir = params.get('lammps_cluster_dir')
            cluster_dir = os.path.join(shared_cluster_dir, os.path.basename(output_file_base)) if shared_cluster_dir else output_file_base + ".cluster"
            if not os.path.exists(cluster_dir):
                try:
                    os.makedirs(cluster_dir)
                except OSError:
                    if not os.path.isdir(cluster_dir): raise

            # 1. Copy data file to cluster dir
            shutil.copy2(intermediate_data_path, os.path.join(cluster_dir, os.path.basename(intermediate_data_path)))
            
            # Copy potential file and existing files it references.
            potential_file = params.get('lammps_potential_file')
            if potential_file:
                if os.path.exists(potential_file):
                    shutil.copy2(potential_file, os.path.join(cluster_dir, os.path.basename(potential_file)))
                    for dep in _potential_dependency_files(potential_file):
                        shutil.copy2(dep, os.path.join(cluster_dir, os.path.basename(dep)))
                else:
                    print("WARNING: Potential file '{}' not found on disk. It was not copied to cluster directory.".format(potential_file))

            # 3. Write input script (Unix line endings)
            script_filename = os.path.basename(output_file_base) + "_preprocess.in"
            script_path_cluster = os.path.join(cluster_dir, script_filename)
            with open(script_path_cluster, "w", newline='\n') as f:
                f.write(script_content)

            # 4. Generate .job file
            job_filename = os.path.basename(output_file_base) + ".job"
            job_path = os.path.join(cluster_dir, job_filename)
            
            job_lines = [
                params.get('lammps_cluster_header') or '#!/bin/bash\n#SBATCH --time=24:00:00',
                "",
                "input_file=$1",
                "if [ -z \"$input_file\" ]; then echo 'Error: No input file specified'; exit 1; fi",
                "SIM_DIR=$(dirname \"$input_file\")",
                "cd \"$SIM_DIR\"",
                "",
                "{} {} -in \"$(basename \"$input_file\")\" -log none".format(
                    params.get('lammps_cluster_srun_cmd') or 'srun',
                    params.get('lammps_cluster_lammps_cmd') or 'lmp'
                ),
                "echo \"Simulation Completed.\""
            ]
            job_lines = [line for line in job_lines if line]
            
            with open(job_path, "w", newline='\n') as f:
                f.write("\n".join(job_lines))

            sh_path = os.path.join(cluster_dir, "submit.sh")
            if not params.get('lammps_cluster_dir'):
                with open(sh_path, "w", newline='\n') as f:
                    f.write("#!/bin/bash\nsbatch {} {}\n".format(job_filename, script_filename))
            
            # Change file permissions for Unix compatibility
            try:
                os.chmod(job_path, 0o755)
                if os.path.exists(sh_path): os.chmod(sh_path, 0o755)
            except:
                pass
                
            if shared_cluster_dir:
                with open(os.path.join(cluster_dir, '.ready'), 'w') as ready:
                    ready.write('ready\n')
            print("Cluster files generated in: {}".format(cluster_dir))
            if not shared_cluster_dir:
                print("Instruction: Copy folder to cluster, then: chmod 755 *; ./submit.sh")
            print("When finished, copy results back to: {}".format(os.path.dirname(final_data_path) or "."))
            if params.get('lammps_cluster_prepare_only'):
                return None
            wait_target = os.path.join(cluster_dir, os.path.basename(final_data_path))
        else:
            # Manual setup
            with open(script_path, "w") as f:
                f.write(script_content)
            print("LAMMPS input script written to: {}".format(script_path))
            print("Instruction: Execute manually via: {} -in {} -log none".format(lammps_local_command, os.path.basename(script_path)))
            wait_target = final_data_path

        print("Waiting for {} run to finish...".format(mode_label.lower()))

        # Unified Wait loop
        wait_start = time.time()
        expected_file = os.path.basename(final_data_path)
        while not os.path.exists(final_data_path) and not (is_cluster and os.path.exists(wait_target)):
            elapsed = int(time.time() - wait_start)
            dots = "." * ((elapsed % 3) + 1)
            sys.stdout.write("\r  [Elapsed: {}s] Waiting for {} {:<3}".format(elapsed, expected_file, dots))
            sys.stdout.flush()
            time.sleep(1)
        
        total_wait = int(time.time() - wait_start)
        
        if is_cluster and not os.path.exists(final_data_path):
            # If the files are NOT in the main folder, move them from the cluster folder
            data_pattern = os.path.join(cluster_dir, os.path.basename(output_file_base) + "*.data")
            files_moved = False
            for src_path in glob.glob(data_pattern):
                dst_path = os.path.join(os.path.dirname(final_data_path) or ".", os.path.basename(src_path))
                if os.path.exists(dst_path):
                    os.remove(dst_path)
                shutil.move(src_path, dst_path)
                files_moved = True
            msg = "Output found and moved!" if files_moved else "Output found!"
        else:
            msg = "Output found!"

        sys.stdout.write("\r  [Elapsed: {}s] {} Proceeding.                        \n".format(total_wait, msg))
        sys.stdout.flush()
        print("-" * 35 + " {} RUN PREPARATION END ".format(mode_label) + "-" * 35 + "\n")
        return final_data_path

    # Local execution branch
    with open(script_path, "w") as f:
        f.write(script_content)
    print("LAMMPS input script written to: {}".format(script_path))

    # Execute LAMMPS
    print("Running LAMMPS preprocessing...")
    log_file_tmp = script_path + ".lammpslog"
    try:
        # Use Popen to read output in real-time and pass it through our Tee logger
        process = subprocess.Popen(
            [lammps_local_command, "-in", script_path, "-log", log_file_tmp],
            cwd=os.path.dirname(intermediate_data_path) or ".",
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            universal_newlines=True
        )
        print("-"*35 + " LAMMPS OUTPUT START " + "-"*35)
        
        # Read and print output in real-time
        for line in iter(process.stdout.readline, ""):
            sys.stdout.write(line)
            sys.stdout.flush()
        
        process.stdout.close()
        return_code = process.wait()
        
        if return_code != 0:
            raise subprocess.CalledProcessError(return_code, [lammps_local_command, "-in", script_path])
            
        sys.stdout.write("-"*35 + " LAMMPS OUTPUT END " + "-"*35 + "\n\n")
        sys.stdout.flush()
        
        # Clean up the temporary log if desired, though we've captured the output
        try:
            if os.path.exists(log_file_tmp):
                os.remove(log_file_tmp)
        except:
            pass

    except subprocess.CalledProcessError as e:
        # Output has already been printed in real-time through the loop above
        raise RuntimeError("LAMMPS preprocessing failed (exit code {}).".format(e.returncode))
    except FileNotFoundError:
        raise RuntimeError(
            "LAMMPS command '{}' not found during execution.".format(lammps_local_command)
        )

    # Verify output exists
    if not os.path.isfile(final_data_path):
        raise RuntimeError(
            "LAMMPS preprocessing completed but final output file not found: {}".format(
                final_data_path
            )
        )

    print("LAMMPS preprocessing complete. Final output: {}".format(final_data_path))
    return final_data_path


# ==============================================================================
# Standalone execution (for testing)
# ==============================================================================
if __name__ == "__main__":
    print("This module is intended to be imported by create_anchors_cut_notch.py.")
    print("For standalone testing, call validate_lammps() and run_lammps_preprocess().")