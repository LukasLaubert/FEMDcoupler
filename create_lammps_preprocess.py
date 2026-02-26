"""
LAMMPS Preprocessing Module for FEMDcoupler
============================================
Generates and executes a LAMMPS input script for energy minimization
of the MD system after boundary cutting and chain cleanup.

Uses subprocess (not the Python LAMMPS API) so that any LAMMPS
installation works without requiring Python bindings.

The generated .in script and LAMMPS log are kept alongside the
intermediate .data file for debugging and archival.
"""

import os
import subprocess
import sys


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


# ==============================================================================
# LAMMPS input script generation
# ==============================================================================
def _generate_lammps_script(params, intermediate_data_path, output_file_base):
    """
    Generates a LAMMPS input script string for energy minimization (pre/post) and equilibration with optional bridge pressure compensation.
    """
    units = params['lammps_units']
    atom_style = _detect_atom_style(intermediate_data_path)
    min_style = params['lammps_min_style']
    min_criteria = params['lammps_min_criteria']
    
    min_param = params.get('lammps_minimization', False)
    do_pre = min_param in (True, 'pre', 'dual')
    do_post = min_param in ('post', 'dual')
    do_equil = bool(params.get('lammps_equilibration', False))

    # Determine boundary conditions: p where domain coord is None (PBC), s otherwise
    domain_min = params['domain_min_coords']
    domain_max = params['domain_max_coords']
    bc = []
    for i in range(3):
        if domain_min[i] is None and domain_max[i] is None:
            bc.append("p")
        else:
            bc.append("s")

    # Convert paths to forward slashes for LAMMPS compatibility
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
    lines.append("boundary {} {} {}".format(bc[0], bc[1], bc[2]))
    lines.append("")
    lines.append("# Read data")
    lines.append("read_data {}".format(data_path_lmp))
    lines.append("")

    # Include potential file if specified
    potential_file = params.get('lammps_potential_file')
    if potential_file is not None:
        pot_path_lmp = potential_file.replace("\\", "/")
        lines.append("# Interaction potentials")
        lines.append("include {}".format(pot_path_lmp))
        lines.append("")

    # Bridge pressure compensation
    pressure_bridge = params.get('lammps_pressure_bridge', False)
    if pressure_bridge:
        bridge_thickness = params['bridge_thickness']
        pressure_target = params['lammps_pressure_target']
        p_factor = _pressure_force_conversion_factor(units)

        # Determine active bridge directions (where domain coords are not None)
        dir_labels = ['x', 'y', 'z']
        active_dirs = [i for i in range(3)
                       if domain_min[i] is not None or domain_max[i] is not None]

        lines.append("# Bridge pressure compensation")
        lines.append("# (constant forces applied during minimization)")

        for i in active_dirs:
            d = dir_labels[i]

            lines.append("")
            lines.append("variable {d}lo_bridge equal {d}lo+{bt}".format(d=d, bt=bridge_thickness))
            lines.append("variable {d}hi_bridge equal {d}hi-{bt}".format(d=d, bt=bridge_thickness))

            # Build region block arguments based on dimension
            # LAMMPS block args: xlo xhi ylo yhi zlo zhi
            region_lo_args = ["INF", "INF", "INF", "INF", "INF", "INF"]
            region_hi_args = ["INF", "INF", "INF", "INF", "INF", "INF"]
            region_lo_args[i * 2 + 1] = "${{{}lo_bridge}}".format(d)  # upper bound = bridge boundary
            region_hi_args[i * 2] = "${{{}hi_bridge}}".format(d)      # lower bound = bridge boundary

            lines.append("region r_bridge_{d}lo block {args} units box".format(
                d=d, args=" ".join(region_lo_args)))
            lines.append("region r_bridge_{d}hi block {args} units box".format(
                d=d, args=" ".join(region_hi_args)))

            lines.append("group g_bridge_{d}lo region r_bridge_{d}lo".format(d=d))
            lines.append("group g_bridge_{d}hi region r_bridge_{d}hi".format(d=d))
            lines.append("variable count_bridge_{d}lo equal count(g_bridge_{d}lo)".format(d=d))
            lines.append("variable count_bridge_{d}hi equal count(g_bridge_{d}hi)".format(d=d))

            # Force variables: F = P * A_cross * conversion / N_atoms
            area_dims = [dir_labels[j] for j in range(3) if j != i]
            area_expr = "l{} * l{}".format(area_dims[0], area_dims[1])

            lines.append(
                "variable force_press_{d}lo equal (v_count_bridge_{d}lo>0) * ({p} * {area} * {pf} / (v_count_bridge_{d}lo + 1.0e-12))".format(
                    d=d, p=pressure_target, area=area_expr, pf=p_factor))
            lines.append(
                "variable force_press_{d}hi equal (v_count_bridge_{d}hi>0) * (-{p} * {area} * {pf} / (v_count_bridge_{d}hi + 1.0e-12))".format(
                    d=d, p=pressure_target, area=area_expr, pf=p_factor))

            # Apply addforce with constant evaluation (${} for minimization)
            force_lo = ["0.0", "0.0", "0.0"]
            force_hi = ["0.0", "0.0", "0.0"]
            force_lo[i] = "${{force_press_{}lo}}".format(d)
            force_hi[i] = "${{force_press_{}hi}}".format(d)

            lines.append(
                "fix fix_press_{d}lo g_bridge_{d}lo addforce {fx} {fy} {fz}".format(
                    d=d, fx=force_lo[0], fy=force_lo[1], fz=force_lo[2]))
            
            # Note: We evaluate energy if any minimization (pre or post) is requested.
            if do_pre or do_post:
                lines.append("fix_modify fix_press_{d}lo energy yes".format(d=d))
            
            lines.append(
                "fix fix_press_{d}hi g_bridge_{d}hi addforce {fx} {fy} {fz}".format(
                    d=d, fx=force_hi[0], fy=force_hi[1], fz=force_hi[2]))
            
            if do_pre or do_post:
                lines.append("fix_modify fix_press_{d}hi energy yes".format(d=d))
            
    lines.append("")

    # Resolve mobile surface thickness for minimization
    surf_param = params.get('lammps_min_thickness', 'bridge')
    if surf_param == 'bridge':
        mobile_thickness = params['bridge_thickness']
    elif isinstance(surf_param, (int, float)):
        mobile_thickness = float(surf_param)
    else:
        mobile_thickness = None  # all atoms mobile

    def setup_freeze_interior(thickness, prefix):
        if thickness is not None and active_dirs:
            # Build union of mobile (surface) regions, then freeze complement
            region_names = []
            for i in active_dirs:
                d = dir_labels[i]
                # Define boundary variables for LAMMPS
                lines.append("variable {d}surf_{p}_lo equal {d}lo+{t}".format(d=d, p=prefix, t=thickness))
                lines.append("variable {d}surf_{p}_hi equal {d}hi-{t}".format(d=d, p=prefix, t=thickness))
                # lo surface slab
                lo_args = ["INF", "INF", "INF", "INF", "INF", "INF"]
                lo_args[i * 2 + 1] = "${{{}surf_{}_lo}}".format(d, prefix)
                lines.append("region r_surf_{p}_{d}lo block {args} units box".format(
                    p=prefix, d=d, args=" ".join(lo_args)))
                region_names.append("r_surf_{p}_{d}lo".format(p=prefix, d=d))
                # hi surface slab
                hi_args = ["INF", "INF", "INF", "INF", "INF", "INF"]
                hi_args[i * 2] = "${{{}surf_{}_hi}}".format(d, prefix)
                lines.append("region r_surf_{p}_{d}hi block {args} units box".format(
                    p=prefix, d=d, args=" ".join(hi_args)))
                region_names.append("r_surf_{p}_{d}hi".format(p=prefix, d=d))

            if region_names:
                lines.append("region r_surf_{p}_all union {n} {rn}".format(
                    p=prefix, n=len(region_names), rn=" ".join(region_names)))
                lines.append("group g_surf_{p}_all region r_surf_{p}_all".format(p=prefix))
                lines.append("group g_interior_{p} subtract all g_surf_{p}_all".format(p=prefix))
                lines.append("fix freeze_interior_{p} g_interior_{p} setforce 0.0 0.0 0.0".format(p=prefix))
                lines.append("")
                return True
        return False

    if do_pre:
        lines.append("")
        lines.append("# === PRE-EQUILIBRATION ENERGY MINIMIZATION ===")
        has_freeze_pre = setup_freeze_interior(mobile_thickness, "pre")

        lines.append("reset_timestep 0")
        lines.append("thermo 10")
        lines.append("min_style {}".format(min_style))
        lines.append("minimize {}".format(min_criteria))

        if has_freeze_pre:
            lines.append("unfix freeze_interior_pre")
            
        lines.append("")
        lines.append("write_data {} nocoeff".format(pre_path_lmp))
        lines.append("")

    if do_equil:
        lines.append("")
        lines.append("# === TIME INTEGRATION (EQUILIBRATION) ===")
        
        # Unfix previous constant minimization pressure forces, apply dynamic block
        if pressure_bridge:
            lines.append("# Switch pressure compensation to dynamic variable evaluation for integration")
            for i in active_dirs:
                d = dir_labels[i]
                lines.append("unfix fix_press_{d}lo".format(d=d))
                lines.append("unfix fix_press_{d}hi".format(d=d))
                lines.append("fix fix_integ_press_{d}lo g_bridge_{d}lo addforce v_force_press_{d}lo 0.0 0.0".format(d=d))
                lines.append("fix fix_integ_press_{d}hi g_bridge_{d}hi addforce v_force_press_{d}hi 0.0 0.0".format(d=d))

        # Resolve mobile surface thickness for equilibration
        equil_surf_param = params.get('lammps_equil_thickness', 'bridge')
        if equil_surf_param == 'bridge':
            equil_mobile_thickness = params['bridge_thickness']
        elif isinstance(equil_surf_param, (int, float)):
            equil_mobile_thickness = float(equil_surf_param)
        else:
            equil_mobile_thickness = None  # all atoms mobile

        has_freeze_equil = setup_freeze_interior(equil_mobile_thickness, "equil")
        
        # Setup velocity and integration
        equil_temp = params.get('lammps_equil_temp', 300.0)
        equil_damp = params.get('lammps_equil_damp', 100.0)
        equil_dt = params.get('lammps_equil_timestep', 1.0)
        equil_steps = int(params.get('lammps_equil_steps', 10000))
        
        lines.append("reset_timestep 0")
        lines.append("timestep {}".format(equil_dt))
        
        if has_freeze_equil:
            lines.append("velocity g_surf_equil_all create {T} 87287 dist gaussian loop geom".format(T=equil_temp))
            lines.append("fix f_nvt g_surf_equil_all nvt temp {T} {T} {D}".format(T=equil_temp, D=(equil_damp * equil_dt)))
        else:
            lines.append("velocity all create {T} 87287 dist gaussian loop geom".format(T=equil_temp))
            lines.append("fix f_nvt all nvt temp {T} {T} {D}".format(T=equil_temp, D=(equil_damp * equil_dt)))
            
        lines.append("thermo 100")
        lines.append("run {}".format(equil_steps))
        
        if has_freeze_equil:
            lines.append("unfix f_nvt")
            lines.append("unfix freeze_interior_equil")
        else:
            lines.append("unfix f_nvt")
            
        # Switch back to static forces if post minimization follows
        if pressure_bridge and do_post:
            lines.append("")
            lines.append("# Switch pressure compensation back to static for post-minimization")
            for i in active_dirs:
                d = dir_labels[i]
                lines.append("unfix fix_integ_press_{d}lo".format(d=d))
                lines.append("unfix fix_integ_press_{d}hi".format(d=d))
                lines.append("fix fix_press_{d}lo g_bridge_{d}lo addforce ${{force_press_{d}lo}} 0.0 0.0".format(d=d))
                lines.append("fix_modify fix_press_{d}lo energy yes".format(d=d))
                lines.append("fix fix_press_{d}hi g_bridge_{d}hi addforce ${{force_press_{d}hi}} 0.0 0.0".format(d=d))
                lines.append("fix_modify fix_press_{d}hi energy yes".format(d=d))
            
        lines.append("")
        lines.append("write_data {} nocoeff".format(equil_path_lmp))
        lines.append("")

    if do_post:
        lines.append("")
        lines.append("# === POST-EQUILIBRATION ENERGY MINIMIZATION ===")
        has_freeze_post = setup_freeze_interior(mobile_thickness, "post")

        lines.append("reset_timestep 0")
        lines.append("thermo 10")
        lines.append("min_style {}".format(min_style))
        lines.append("minimize {}".format(min_criteria))

        if has_freeze_post:
            lines.append("unfix freeze_interior_post")
            
        lines.append("")
        lines.append("write_data {} nocoeff".format(post_path_lmp))
        lines.append("")

    return "\n".join(lines)


# ==============================================================================
# Main entry point
# ==============================================================================
def run_lammps_preprocess(params, intermediate_data_path, output_file_base):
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
    lammps_command = params.get('lammps_command', 'lmp')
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

    with open(script_path, "w") as f:
        f.write(script_content)
    print("LAMMPS input script written to: {}".format(script_path))

    # Execute LAMMPS
    print("Running LAMMPS preprocessing...")
    log_file_tmp = script_path + ".lammpslog"
    try:
        # Use Popen to read output in real-time and pass it through our Tee logger
        process = subprocess.Popen(
            [lammps_command, "-in", script_path, "-log", log_file_tmp],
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
            raise subprocess.CalledProcessError(return_code, [lammps_command, "-in", script_path])
            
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
            "LAMMPS command '{}' not found during execution.".format(lammps_command)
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