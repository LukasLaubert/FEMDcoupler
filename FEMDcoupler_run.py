import sys
import os
import glob
import json
import subprocess
import time
import shutil
import importlib.util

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

def find_linux_terminal():
    """Detects available graphical terminal emulator on POSIX systems if a display is present."""
    has_display = bool(os.environ.get('DISPLAY') or os.environ.get('WAYLAND_DISPLAY'))
    if not has_display:
        return None
    for term in ['x-terminal-emulator', 'gnome-terminal', 'konsole', 'xfce4-terminal', 'xterm', 'mate-terminal', 'alacritty', 'kitty']:
        if shutil.which(term):
            return term
    return None

def spawn_worker(title, script_args):
    """
    Spawns a worker command in a new terminal window or falls back to background process.
    script_args is a list of strings: [sys.executable, script_name, ...]
    """
    if os.name == 'nt':
        cmd = 'start "{}" {}'.format(title, ' '.join('"{}"'.format(a) for a in script_args))
        subprocess.Popen(cmd, shell=True)
    else:
        term = find_linux_terminal()
        if term == 'gnome-terminal':
            cmd = [term, '--title', title, '--'] + script_args
            subprocess.Popen(cmd)
        elif term in ('konsole', 'alacritty'):
            cmd = [term, '--title', title, '-e'] + script_args
            subprocess.Popen(cmd)
        elif term in ('xfce4-terminal', 'mate-terminal'):
            cmd = [term, '--title={}'.format(title), '-e', ' '.join('"{}"'.format(a) for a in script_args)]
            subprocess.Popen(cmd)
        elif term in ('x-terminal-emulator', 'xterm'):
            cmd = [term, '-T', title, '-e'] + script_args
            subprocess.Popen(cmd)
        elif term == 'kitty':
            cmd = [term, '--title', title] + script_args
            subprocess.Popen(cmd)
        else:
            # Fallback for headless environments, servers without X11/Wayland, or missing terminal emulator
            subprocess.Popen(script_args)

def load_param_config(params_path=None):
    """Dynamically loads the ParamConfig class from the given filename or default FEMDcoupler_params.py."""
    if not params_path:
        params_path = "FEMDcoupler_params.py"
    if not params_path.endswith('.py'):
        params_path += '.py'
        
    abs_params = os.path.abspath(params_path)
    if not os.path.exists(abs_params):
        raise IOError("Parameter file not found: {}".format(abs_params))
        
    module_dir = os.path.dirname(abs_params)
    module_name = os.path.splitext(os.path.basename(abs_params))[0]
    if module_dir not in sys.path:
        sys.path.insert(0, module_dir)
        
    spec = importlib.util.spec_from_file_location(module_name, abs_params)
    if spec is None or spec.loader is None:
        raise ImportError("Could not load module specification from {}".format(abs_params))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    
    if not hasattr(mod, 'ParamConfig'):
        raise AttributeError("Parameter file '{}' does not define class 'ParamConfig'.".format(abs_params))
    return mod.ParamConfig

def generate_json_configs(params_path=None):
    Config = load_param_config(params_path)
    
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
            sys.stderr.write("WARNING: Failed to read {}: {}\n".format(b_file, e))

    json_files = []
    for i in range(len(lammps_list)):
        params_dict = {
            key: value for key, value in vars(Config).items()
            if not key.startswith('__')
        }
        
        # Ensure fe_min_coords / fe_max_coords backwards compatibility
        if 'fe_min_coords' not in params_dict and 'domain_min_coords' in params_dict:
            params_dict['fe_min_coords'] = params_dict['domain_min_coords']
        if 'fe_max_coords' not in params_dict and 'domain_max_coords' in params_dict:
            params_dict['fe_max_coords'] = params_dict['domain_max_coords']
        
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

    # Check for direct .json configuration inputs
    has_json_arg = any(a.endswith('.json') or '*.json' in a for a in sys.argv[1:])
    json_files = []
    
    if has_json_arg:
        for arg in sys.argv[1:]:
            files = glob.glob(arg) if ('*' in arg or '?' in arg) else [arg]
            for f in files:
                if f.endswith('.json') and os.path.exists(f):
                    if os.path.basename(f) == '.zenodo.json':
                        continue
                    try:
                        with open(f, 'r') as jf:
                            d = json.load(jf)
                        if isinstance(d, dict) and 'output_file' in d:
                            json_files.append(os.path.abspath(f))
                    except Exception:
                        pass
        if not json_files:
            sys.stderr.write("No valid JSON configuration files found matching arguments. Execution aborted.\n")
            sys.exit(1)
    else:
        # Otherwise evaluate parameter file (specified or default)
        params_arg = sys.argv[1] if len(sys.argv) > 1 else None
        if params_arg:
            print("Using parameter file: {}".format(params_arg))
        try:
            json_files = generate_json_configs(params_arg)
        except Exception as e:
            sys.stderr.write("Error reading parameters: {}\n".format(e))
            sys.exit(1)

    json_files = sorted(list(set(json_files)))
    if not json_files:
        print("No valid JSON configuration files found. Execution aborted.")
        sys.exit(1)
        
    print("Found {} pair(s). Spawning {} consoles (1 FE and 1 MD per pair)...".format(len(json_files), len(json_files)*2))
    
    if os.name != 'nt' and find_linux_terminal() is None:
        print("[Runner] No graphical terminal emulator detected or running in headless mode. Spawning workers in background...")

    # 2. For each pair, spawn exactly one MD console and one FE console
    for jfile in json_files:
        base = os.path.basename(jfile)
        spawn_worker("MD Processing ({})".format(base), [sys.executable, "create_anchors_cut_notch.py", jfile])
        spawn_worker("FE Processing ({})".format(base), [sys.executable, "FEMDcoupler_run.py", "--fe_worker", jfile])
            
    print("All worker consoles have been successfully dispatched. This central orchestrator will now exit.")

if __name__ == '__main__':
    main()
