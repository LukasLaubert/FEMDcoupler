# ==============================================================================
# Parameter Class
# ==============================================================================
class ParamConfig:
    # --- LEGEND / ABBREVIATIONS ---
    # MD: Molecular Dynamics   -> The particle-based core of the setup
    # FE: Finite Element       -> The surrounding continuum part of the setup
    # BD: Bridging Domain      -> The transition/overlap region between FE and MD
    
    # --- PATH & FILE HANDLING ----
    md_input_mode = None                   # None: one input; "multi_setup": separate setups; "multi_domain": one setup with multiple domains; "combined": multiple setups with multiple domains
    lammps_file = "../equilSystems/silica_quench026_100x100x50_5.data"  # specify a file name with (optional) a path; if "None" (without ""), uses first file with ".data" extension in current path. Also supports lists ["sys1.data", "sys2.data"] or wildcards "sys*.data" for parallel execution of multiple data files.
    output_file = "../silica_burrito/silica_q026_100x100x50_bur1"  # file name of the output files excluding file extension with (optional) output path. Also supports lists ["out1", "out2"] (if using a wildcard for inputs, provide a list of output names with the matching total count).
    generate_logs = True                   # if True, creates separate log files for FE and MD generation (<output_file>_genFE.log and <output_file>_genMD.log)
    extra_setup_folder = True              # if True, moves logs, setup files, & preview/FE-MD-merged files to a separate folder "<output_file>.setup" after the coupling process
    merged_visualization_types = "joint"   # atom types in the merged preview file: "unique" keeps every domain's types separate, "anchor_unique" shares identical types across domains but keeps anchor types per domain, "joint" shares matching original types and matching generated retypes across domains without merging generated retypes into original types
    mesher = "gmsh"                        # meshing backend: "gmsh" (Gmsh/OpenCASCADE), "abaqus_gui" (Abaqus CAE with GUI), or "abaqus_nogui" (Abaqus CAE headless)
    random_seed = None                     # positive integer seed for reproducible random processes (anchor placement/pruning and LAMMPS velocity initialization); None picks a random seed

    # --- FE GEOMETRY PARAMETERS ---
    fe_dimensionality = "auto"          # "auto" (detect: planar input -> 2D, else 3D), "2d" or "3d" as override; in 2D mode, the axis with None/False bounds (rectangular), pbc_direction (burrito) or zero model thickness (file) is dropped and a 2D planar part is generated
    # (a) Rectangular FE systam: set 'circular_burrito_radius = None' below to use
    fe_min_coords = [-115, -460, None]  # X_min, Y_min, Z_min of FE domain (or None for PBCs in this direction); in 2D, use False to explicitly indicate the dropped axis (treating it as None otherwise); ignored when fe_model_file is set
    fe_max_coords = [115, 460, None]    # X_max, Y_max, Z_max of FE domain (or None for PBCs in this direction); in 2D, use False to explicitly indicate the dropped axis (treating it as None otherwise); ignored when fe_model_file is set
    # (b) Circular FE system
    circular_burrito_radius = None      # radius of a circular burrito system from MD center | !!overwrites '(a) rectuangular FE system' if not None!!
    pbc_direction = 2                   # direction of periodic boundary conditions; 1: x, 2: y, 3: z
    # (c) CAD file FE system: set a filename to use (replaces (a) and (b) numerics)
    fe_model_file = None                # CAD file (.step/.stp; .iges/.igs Gmsh only); ["multiple", "path/to/files", "supported"] ; planar file + fe_dimensionality = "2d" drops the thin axis, fe_dimensionality = "3d" extrudes it over the MD bounds plus padding with no bridge in the uncoupled extrusion direction

    # --- FE REGION & PARTITION PARAMETERS ---
    fe_element_shape = "quad"         # "hex"/"quad" (structured Hex/Quad) or "tet"/"tri" (unstructured Tet/Tri (recommended for mesh coarsening))
    sectioning = "datum"              # "datum" (default grid slicing for hex compatibility) or "CSG" (Constructive Solid Geometry for perfectly localized domain boundaries, recommended for tet meshes)
    bridge_thickness = 12             # FE extends this much into MD box, creating the BD
    default_mesh_size = 10            # default mesh size, which is automatically adapted to match the domain sizes well
    mesh_coarsening_factor = 3        # coarsens mesh with values >1 by the factor given up to the outermost border; refines mesh with 0<values<1; disable with None or 0 or 1
    mesh_coarsening_thickness = None  # optional transition distance outside MD/BD to reach full coarsening; None transitions up to the outermost FE boundary
    tol = 1e-6
    
    boundary_sets_file = "boundary_sets.json" # Specifies additional sets (nodes, lines, areas) as topological constraints on BOUN_* surfaces. Set to a filename (e.g., "boundary_sets.json") to enable, or None to disable.
    
    full_elem_bridge = True      # if True, FE elements are always fully covered with MD particles in the BD (mesh size for BD is seperately calculated from rest of FE); if False, MD can also extend into only parts of FE elements (BD mesh size is calculated together with rest of FE)
    bridge_cellset = True        # if True, BD is a seperate cell set; if False, BD is part of the FE cell set (and no separate BD cellset is created)
    have_padding = True          # if True, creates a padding layer of FE elements whereever there is no FE(/BD) layer (i.e. where we have PBCs in the MD system)
    
    mesh_md_region = True        # if True, meshes the MD region as well
    mesh_cutout_region = True    # if True, meshes the "empty" (cut/notch) region as well
    have_iface = False           # if True, creates a nodeset at the boundary between the FE(/BD) and the pure MD partition
    
    dPBC_correction = True       # if True, postprocesses the mesh outside of Abaqus to guarantee that periodic Dirichlet boundary conditions can be imposed seamlessly; overwrites output .inp file from Abaqus

    # --- MD PARAMETERS ---                # for multiple MD domains/setups, each parameter below can also be a list, e.g. ["box", "round", ...], [1, 4, 3, ...], or [[80, 0, 0], [-80, 0, 0], ...]
    md_center_coords = [None, None, None]  # [x, y, z] positioning of MD system: None (keep original), "fe_center" (center MD according to FE boundaries or 0 if FE is None/unbounded), or a number (sets MD center coordinate to this value)
    md_region_shape = "box"                # "box" (rectangular MD region, original behaviour) or "round" (largest circle/sphere inscribed in the atom extents: sphere when the FE wraps all directions, cylinder when exactly one direction is open/PBC, sandwich -> error; 2D builds the cylinder around the dropped axis); needs fe_element_shape "tet"/"tri"
    dpd_thickness = 15                     # all particles reaching from MD border up to this thickness in each nonperiodic boundary direction are converted to seperate types; set to 0 or None for disabling DPD conversion
    anchor_placement_probability = 0.8     # probability of putting an anchor atom on a particle in the bridge_thickness region; set to 0 for having no anchors
    anchor_eligible_types = [1, 2]         # List of atom types allowed to receive anchors, format: [1,3,6,13]; if None, all atoms in BD are eligible
    anchor_symmetric_correction = True     # if true (box regions only), adjusts the number of anchors to ensure that each opposite region/edge/corner has the same number of anchors; for md_region_shape "round" set a NUMBER instead: it splits the bridge ring into that many equal-volume patches (angular/axial for a cylinder, equal-angle bands/sectors for a sphere) that each get the same number of anchors
    ANCHOR_ATOM_MASS_VAL = 1.0e-50         # mass of the anchor atoms (must be non-zero)
    truncate_chains = True                 # if True, truncates border chains in directions of specified fe_min_coords and/or fe_max_coords (where we have FE) (this is essential wherever we do not have PBCs in the MD region)
    remove_molecules_threshold = None      # threshold of atoms per molecule: molecules with <= this number of atoms (after cut) are deleted entirely; None disables this
    remove_bridge_interactions = False     # if True, removes all bonded, angle, dihedral, and improper interactions between atoms within bridging region if ALL involved atoms are inside brdige (excludes anchor bonds)

    # --- FRACTURE PARAMETERS (optional) ---
    # - GENERAL -
    md_remove_shape = 'ellipse'   # cutout shape in MD: 'ellipse', 'cube' | holds for cutout and notch

    # - CUTOUT -
    # Defines a void/shape removed from the inside of the model.
    # Width defines the diameter of the ellipsoid (or side length) in that direction.
    cut_width = [None, None, None]   # width of cut through the whole model in the specified plane(s) [x, y, z] | 0 will set the width to tol, negative value will be used similar to positive values | None means "no cut" in this plane, resulting in an infinite extension in this direction
    cut_shift = [None, None, None]   # shift of the cut from the center in the direction of the specified plane [x, y, z] | None will be treated as 0 | can only be defined if a cut_width is defined in the respective direction

    # - NOTCH -
    # Defines a cut starting from the outer surface/edge of the part.
    notch_width = 10  # width of a centered notch along the specified plane (positive and negative values lead to same result; None means "no notch", function is skipped; 0 will result in width of tol)
    notch_normal = 2  # normal direction of the plane where the notch is cut through; the cut is along that plane; 1: x, 2: y; 3: z
    notch_plane = -1  # part's outer surface plane at which the notch starts to be cut through the whole part (cannot be equal to +/-notch_normal); 1: xhi, -1: xlo, 2: yhi, -2: ylo, 3: zhi, -3: zlo
    notch_shift = 0   # shift perpendicular to the normal direction of the cut notch; "None" is interpreted as 0
    notch_depth = None  # depth of the notch measured from outer notch_plane FE surface (going inside the part no matter if positive or negative); "None" specifies that the notch ranges until the middle of the MD region


    # --- LAMMPS PREPROCESSING (optional) ---
    # -- General --
    lammps_potential_file = "silica.potential"   # path to a LAMMPS potential/interaction file (pair_style, pair_coeff, neigh_modify, etc.); if None, only potentials from the .data file header are used
    lammps_units = "metal"                       # LAMMPS unit system; must match the units used in the input .data file (common: "lj", "real", "metal", "si")
    
    lammps_pressure_target = 0.0                 # if set to a number (units of pressure), applies this pressure via pressure-compensating per-atom forces to the bridge-region atoms during minimization and equilibration (pressure-to-force unit conversion is done automatically based on lammps_units); if None, feature is disabled (no pressure application/compensation)
    lammps_kill_stray_distance = 3               # if set to a number, deletes any atoms that drift further than this distance from the model boundaries (initial boundaries + lammps_fixed_boun_extension) during minimization or equilibration; if None, feature is disabled
    lammps_fixed_boun_extension = None           # if set to a number (including 0), extends non-periodic/radial MD boundaries by this value and applies auto-scaled elastic walls (fix indent) during minimization and equilibration; If None, uses default shrink-wrapped "s" boundaries without walls (i.e. free/open boundaries in bridge directions). Note: consider increasing bridge_thickness (& lammps_min_thickness/lammps_equil_thickness) by this value
    lammps_export_fixed_boundary = True          # if True, retains the specified box boundary extension (from lammps_fixed_boun_extension (if not None) -> new box bouns = each initial box boun + lammps_fixed_boun_extension) in the exported LAMMPS data files; if False, shrink-wraps the boundaries back to the actual atom limits for each write_data
    
    # - Electric dipole moment neutralization -
    lammps_neutralize_dipole = True              # if True, automatically counteracts the global dipole moment in all nonperiodic/bridge directions by iteratively shifting external anions prior to minimizations & equilibration

    # - Minimization -
    lammps_minimization = False                   # minimization mode: "pre" (before equilibration), "post" (after equilibration), "dual" (both), or False (no minimization/disabled). Minimization is applied to boundary-cut and chain-truncated geometry before notching/cutting, anchor setting, and dpd conversion
    lammps_min_style = "fire"                     # minimization algorithm: "cg" (conjugate gradient), "fire" (fast inertial relaxation engine), or "sd" (steepest descent)
    lammps_min_criteria = "0.0 1e-8 10000 100000" # stopping criteria: "etol ftol maxiter maxeval" (energy tol, force tol, max iterations, max force/energy evaluations)
    lammps_min_thickness = None                   # controls which atoms are free to move during minimization; if set to "bridge", freezes/excludes all atoms for minimization outside bridge_thickness from each non-periodic boundary; if set to a number, uses that thickness instead; if None, leaves all atoms mobile (full-system minimization)

    # - Equilibration (time integration) -
    lammps_equilibration = False                 # if True, runs a LAMMPS time integration after/before (or instead of) minimization
    lammps_equil_steps = 10000                   # number of time steps to run for equilibration
    lammps_equil_timestep = 0.0016               # timestep size in LAMMPS units
    lammps_equil_temp = 300.0                    # target temperature for the NVT ensemble
    lammps_equil_damp = 100.0                    # temperature damping factor (will be multiplied by timestep, i.e. equil_damp*equil_timestep)
    lammps_equil_thickness = None                # controls which atoms are time integrated; if set to "bridge", freezes all atoms outside the bridge_thickness layer(s); if set to a number, uses that thickness instead; if None, integrates all atoms (full-system equilibration)
    lammps_thermo_output = None                  # custom LAMMPS thermo columns as one string, pasted after "thermo_style custom" (e.g. "step temp epair emol etotal press vol lx ly lz"); if None, LAMMPS default columns are used (Step Temp E_pair E_mol TotEng Press Volume)

    # -- LAMMPS EXECUTION SETTINGS --
    lammps_execution_mode = "slurm"              # execution mode for LAMMPS preprocessing: "local" starts LAMMPS directly; "slurm" creates an execution directory with a job script for semi-automatic cluster submission
    lammps_local_command = "lmp"                 # Local Execution: LAMMPS executable command or full path (e.g., "lmp", "lmp_serial", "/usr/local/bin/lmp_mpi")
    lammps_cluster_srun_cmd = "srun"             # Cluster Execution: the command to execute lammps in slurm (e.g. srun, mpirun)
    lammps_cluster_lammps_cmd = "/home/hpc/b136dc/b136dc18/lammps/src/lmp_mpi" # Cluster Execution: the lammps executable to call on the cluster
    lammps_cluster_header = """#!/bin/bash -l
#SBATCH --job-name=FEMDcouplerJob_%j
#SBATCH --partition=singlenode
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=72
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH --export=NONE
#SBATCH --output=job_%j.log
#SBATCH --error=Job_%j.err
unset SLURM_EXPORT_ENV
export UCX_WARN_UNUSED_ENV_VARS=n
module load nvhpc
module load openmpi
export LD_LIBRARY_PATH=/home/hpc/b136dc/b136dc18/lammps/src:$LD_LIBRARY_PATH"""



# ==============================================================================
# Let's go
# ==============================================================================
import os
import json

def create_json_config():
    """Serializes the ParamConfig class to a JSON file and prints the filename."""    
    params_dict = {
        key: value for key, value in vars(ParamConfig).items()
        if not key.startswith('__')
    }
    
    # Bundle boundary features into the JSON payload if specified
    boun_sets_file = getattr(ParamConfig, 'boundary_sets_file', None)
    params_dict['boundary_features'] = json.load(open(boun_sets_file, 'r')) if boun_sets_file and os.path.exists(boun_sets_file) else []
    if boun_sets_file and not os.path.exists(boun_sets_file): print("WARNING: Boundary sets file '{}' not found. Ignoring.".format(boun_sets_file))
    
    json_filename = "{}.json".format(ParamConfig.output_file)

    with open(json_filename, 'w') as f:
        json.dump(params_dict, f, indent=4)
        
    print(json_filename)

if __name__ == "__main__":
    # Ensure output directory exists
    output_dir = os.path.dirname(ParamConfig.output_file)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir)
        print("Created output directory: {}".format(output_dir))

    create_json_config()