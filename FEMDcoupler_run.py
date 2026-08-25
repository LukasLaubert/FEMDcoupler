import sys
import os
import glob
import json
import subprocess
import time

def execute_fe_worker(json_file):
    with open(json_file, 'r') as f:
        params = json.load(f)
        
    shape = str(params.get('fe_element_shape', 'hex')).lower()
    if shape not in ('hex', 'quad', 'tet', 'tri'):
        raise ValueError("Invalid fe_element_shape '{}'. Must be one of: 'hex', 'quad', 'tet', 'tri'.".format(shape))
        
    def fe_print(msg, end="\n"):
        sys.stdout.write(msg + end)
        sys.stdout.flush()
        if params.get('generate_logs', False) and params.get('output_file'):
            try:
                base = os.path.splitext(params.get('output_file'))[0]
                log_path = params.get('output_file') + "_genFE.log"
                setup_dir = base + ".setup"
                
                if params.get('extra_setup_folder', False) and os.path.exists(os.path.join(setup_dir, os.path.basename(log_path))):
                    log_path = os.path.join(setup_dir, os.path.basename(log_path))
                    
                clean_msg = msg.replace('\r', '')
                if clean_msg.strip() or '\n' in clean_msg:
                    with open(log_path, "a") as logf:
                        logf.write(clean_msg + end)
            except: pass

    # Unified mesher selection
    mesher = params.get('mesher', 'gmsh').lower()

    try:
        # Resolve config and scripts to absolute paths for directory-agnostic execution
        json_abs = os.path.abspath(json_file)
        abaqus_script_abs = os.path.abspath("create_part_mesh_abaqus.py")
        gmsh_script_abs = os.path.abspath("create_part_mesh_gmsh.py")
        output_dir = os.path.dirname(os.path.abspath(params.get('output_file', '')))

        # --- Wait for LAMMPS preprocessing output before starting FE mesher ---
        exec_mode = params.get('lammps_execution_mode', 'local').lower()
        min_param = params.get('lammps_minimization', False)
        do_pre  = min_param in (True, 'pre', 'dual')
        do_post = min_param in ('post', 'dual')
        do_equil = bool(params.get('lammps_equilibration', False))
        needs_lammps_output = do_pre or do_post or do_equil
        waits_externally = exec_mode in ('slurm', 'cluster', 'manual')

        if needs_lammps_output and waits_externally:
            output_file_base = os.path.splitext(os.path.abspath(params.get('output_file', '')))[0]
            if do_post:
                target_data_path = output_file_base + "_3bounTrunPostMin.data"
            elif do_equil:
                target_data_path = output_file_base + "_2bounTrunEquil.data"
            else:
                target_data_path = output_file_base + "_1bounTrunPreMin.data"

            if not os.path.exists(target_data_path):
                mesher_name = "Gmsh" if mesher == 'gmsh' else "Abaqus"
                fe_print("[FE] Waiting for LAMMPS output before starting {}...".format(mesher_name))
                wait_start = time.time()
                while not os.path.exists(target_data_path):
                    elapsed = int(time.time() - wait_start)
                    dots = "." * ((elapsed % 3) + 1)
                    # For dynamic terminal updates, we don't log every tick to file
                    sys.stdout.write("\r  [Elapsed: {}s] Waiting for {} {:<3}".format(
                        elapsed, os.path.basename(target_data_path), dots))
                    sys.stdout.flush()
                    time.sleep(1)
                total_wait = int(time.time() - wait_start)
                fe_print("\r  [Elapsed: {}s] Found LAMMPS output! Starting {} now.                    ".format(
                    total_wait, mesher_name))
        # ---------------------------------------------------------------------

        if mesher in ('abaqus_gui', 'abaqus_nogui'):
            abaqus_mode = "noGUI" if mesher == 'abaqus_nogui' else "script"
            fe_print("[FE] Starting Abaqus mesh creation...")
            if os.name == 'nt':
                r1 = subprocess.call('abaqus cae {name}={script} -- "{json}"'.format(name=abaqus_mode, script=abaqus_script_abs, json=json_abs), cwd=output_dir, shell=True)
            else:
                r1 = subprocess.call(['abaqus', 'cae', '{}={}'.format(abaqus_mode, abaqus_script_abs), '--', json_abs], cwd=output_dir)
        else:  # 'gmsh'
            fe_print("[FE] Starting Gmsh mesh creation...")
            r1 = subprocess.call([sys.executable, gmsh_script_abs, json_abs], cwd=output_dir)
        if r1 != 0: raise RuntimeError("Mesh creation failed with code {}.".format(r1))

        # --- Cleanup temporary Abaqus files ---
        if mesher in ('abaqus_gui', 'abaqus_nogui'):
            fe_print("  [FE] Cleaning up temporary Abaqus files...")
            for path in set(['.', output_dir or '.']):
                if os.path.isdir(path):
                    for f in os.listdir(path):
                        if f.endswith(('.pyc', '.jnl', '.exception', 'abaqus_acis.log', 'fort.7')) or 'abaqus.rpy' in f:
                            try: os.remove(os.path.join(path, f))
                            except OSError: pass
        # --------------------------------------

        if params.get('dPBC_correction', True):
            fe_dim = str(params.get('fe_dimensionality', '3d')).lower()
            is_hex = str(params.get('fe_element_shape', 'hex')).lower() in ('hex', 'quad')
            is_burrito = params.get('circular_burrito_radius') is not None
            
            if not is_hex:
                fe_print("\n[FE] Skipping periodicity adjustment (only applicable for structured hex meshes).")
            elif is_burrito:
                fe_print("\n[FE] Skipping periodicity adjustment (not applicable for circular burrito geometry).")
            else:
                fe_print("\n[FE] Adjusting periodicity...")
                r2 = subprocess.call([sys.executable, "create_periodicity_mesh.py", json_file])
                if r2 != 0: raise RuntimeError("Periodicity adjustment failed with code {}.".format(r2))

        fe_print("\n[FE] Merging FE/MD system...")
        r3 = subprocess.call([sys.executable, "create_merge_FEMD_data_inp.py", json_file])
        if r3 != 0: raise RuntimeError("Merging failed with code {}.".format(r3))
        
        fe_print("\n[FE] All jobs finished successfully for this configuration.")
    except Exception as e:
        fe_print("\n" + "!"*70)
        fe_print("  [FE] ERROR: {}".format(e))
        fe_print("!"*70 + "\n")
        try:
            if sys.version_info[0] < 3:
                raw_input("Press Enter to close this window...")
            else:
                input("Press Enter to close this window...")
        except:
            pass
        sys.exit(1)

def generate_json_configs():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import FEMDcoupler_params
    Config = FEMDcoupler_params.ParamConfig
    
    # 1. Expand lammps_files
    l_val = getattr(Config, 'lammps_file', None)
    lammps_list = []
    if l_val is None or (isinstance(l_val, str) and l_val.lower() == "none"):
        all_data = glob.glob("*.data")
        lammps_list = sorted(all_data) if all_data else []
    elif isinstance(l_val, list):
        for item in l_val:
            if "*" in item or "?" in item:
                lammps_list.extend(sorted(glob.glob(item)))
            else:
                lammps_list.append(item)
    else:
        if "*" in l_val or "?" in l_val:
            lammps_list.extend(sorted(glob.glob(l_val)))
        else:
            lammps_list.append(l_val)
            
    # 2. Expand output_files
    o_val = getattr(Config, 'output_file', "default_output")
    out_list = []
    if isinstance(o_val, list):
        out_list = o_val
    else:
        out_list = [o_val]
        
    if len(lammps_list) != len(out_list):
        sys.stderr.write("Error: Number of matched lammps_files ({}) does not match number of output_files ({}).\n".format(len(lammps_list), len(out_list)))
        sys.exit(1)
        
    # Pre-load boundary features outside the loop to prevent redundant disk I/O
    b_file = getattr(Config, 'boundary_sets_file', None)
    global_boundary_features = []
    if b_file and os.path.exists(b_file):
        try:
            with open(b_file, 'r') as f: global_boundary_features = json.load(f)
        except Exception as e:
            sys.stderr.write(f"WARNING: Failed to read {b_file}: {e}\n")

    json_files = []
    for i in range(len(lammps_list)):
        params_dict = {
            key: value for key, value in vars(Config).items()
            if not key.startswith('__')
        }
        
        # Resolve paths to absolute to ensure workers are directory-agnostic
        abs_lammps = os.path.abspath(lammps_list[i]).replace('\\', '/')
        abs_output = os.path.abspath(out_list[i]).replace('\\', '/')
        
        params_dict['lammps_file'] = abs_lammps
        params_dict['output_file'] = abs_output

        # Inject the pre-loaded boundary features into the worker payload
        params_dict['boundary_features'] = global_boundary_features
        
        out_dir = os.path.dirname(abs_output)
        if out_dir and not os.path.exists(out_dir):
            os.makedirs(out_dir)
            
        json_filename = "{}.json".format(abs_output)
        with open(json_filename, 'w') as f:
            json.dump(params_dict, f, indent=4)
        json_files.append(os.path.abspath(json_filename))
        
    return json_files

def main():
    if len(sys.argv) > 1:
        if sys.argv[1] == '--fe_worker':
            execute_fe_worker(sys.argv[2])
            return

    # 1. Load config and generate a JSON file for every input/output pair
    try:
        json_files = generate_json_configs()
    except Exception as e:
        sys.stderr.write("Error reading parameters: {}\n".format(e))
        sys.exit(1)

    json_files = sorted(list(set(json_files)))
    if not json_files:
        print("No valid JSON configuration files found. Execution aborted.")
        sys.exit(1)
        
    print("Found {} pair(s). Spawning {} consoles (1 FE and 1 MD per pair)...".format(len(json_files), len(json_files)*2))
    
    # 2. For each pair, spawn exactly one MD console and one FE console
    for jfile in json_files:
        base = os.path.basename(jfile)
        
        if os.name == 'nt':
            # Windows: use start to independently open native processes
            md_cmd = 'start "MD Processing ({})" "{}" create_anchors_cut_notch.py "{}"'.format(base, sys.executable, jfile)
            subprocess.Popen(md_cmd, shell=True)
            
            fe_cmd = 'start "FE Processing ({})" "{}" FEMDcoupler_run.py --fe_worker "{}"'.format(base, sys.executable, jfile)
            subprocess.Popen(fe_cmd, shell=True)
            
        else:
            # Linux: use x-terminal-emulator
            md_cmd = 'x-terminal-emulator -e "{}" create_anchors_cut_notch.py "{}" &'.format(sys.executable, jfile)
            subprocess.Popen(md_cmd, shell=True)
            
            fe_cmd = 'x-terminal-emulator -e "{}" FEMDcoupler_run.py --fe_worker "{}" &'.format(sys.executable, jfile)
            subprocess.Popen(fe_cmd, shell=True)
            
    print("All worker consoles have been successfully dispatched. This central orchestrator will now exit.")

if __name__ == '__main__':
    main()