import sys
import os
import glob
import json
import subprocess
import time
import shutil
import importlib.util
import shlex
import tempfile
import traceback

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def _pause_on_console_error(prompt="Press Enter to close this window..."):
    """Pause only when stdin is an interactive TTY."""
    if sys.stdin is not None and sys.stdin.isatty():
        try:
            if sys.version_info[0] < 3:
                raw_input(prompt)
            else:
                input(prompt)
        except Exception:
            pass

def _write_json_atomic(path, data):
    """Write JSON through a sibling temp file so readers never see a partial file."""
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(data, f, indent=4)
    # Windows blocks replacing a file another worker still has open, so retry briefly
    for attempt in range(40):
        try:
            os.replace(tmp, path)
            return
        except OSError:
            if attempt == 39:
                raise
            time.sleep(0.25)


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
                base = params.get('output_file')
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
        abaqus_script_abs = os.path.join(SCRIPT_DIR, "create_part_mesh_abaqus.py")
        gmsh_script_abs = os.path.join(SCRIPT_DIR, "create_part_mesh_gmsh.py")
        output_dir = os.path.dirname(os.path.abspath(params.get('output_file', '')))

        # --- Wait for LAMMPS preprocessing output before starting FE mesher ---
        if params.get('md_domains'):
            base = os.path.abspath(params['output_file'])
            group_file = base + '_domains.json'
            fail_file = base + '_failed.txt'
            while not os.path.exists(group_file):
                if os.path.exists(fail_file):
                    with open(fail_file) as ff: err = ff.read()
                    raise RuntimeError("MD processing failed: " + err)
                time.sleep(1)
            # The mesher and merger read the runtime barrier, not the input config
        exec_mode = params.get('lammps_execution_mode', 'local').lower()
        min_param = params.get('lammps_minimization', False)
        do_pre  = min_param in (True, 'pre', 'dual')
        do_post = min_param in ('post', 'dual')
        do_equil = bool(params.get('lammps_equilibration', False))
        needs_lammps_output = do_pre or do_post or do_equil
        waits_externally = exec_mode in ('slurm', 'cluster', 'manual')

        if not params.get('md_domains') and needs_lammps_output and waits_externally:
            output_file_base = os.path.abspath(params.get('output_file', ''))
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

        _stale_inp = os.path.abspath(params.get('output_file', '')) + '.inp'
        if os.path.exists(_stale_inp):
            os.remove(_stale_inp)  # never pass on a stale mesh from a previous run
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
        mesh_out = os.path.abspath(params.get('output_file', '')) + '.inp'  # Abaqus can exit 0 after an internal error, so require the artifact
        if not os.path.exists(mesh_out):
            raise RuntimeError("Mesh creation produced no {} ; aborting before merging.".format(mesh_out))

        # --- Cleanup temporary Abaqus files ---
        if mesher in ('abaqus_gui', 'abaqus_nogui'):
            fe_print("  [FE] Cleaning up temporary Abaqus files...")
            for path in set(['.', output_dir or '.']):
                if os.path.isdir(path):
                    for f in os.listdir(path):
                        if f.endswith(('.pyc', '.jnl', '.exception', 'abaqus_acis.log', 'fort.7')) or 'abaqus.rpy' in f or (f.startswith('temp-') and f.endswith('.sat')):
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
                r2 = subprocess.call([sys.executable, os.path.join(SCRIPT_DIR, "create_periodicity_mesh.py"), json_file])
                if r2 != 0: raise RuntimeError("Periodicity adjustment failed with code {}.".format(r2))

        fe_print("\n[FE] Merging FE/MD system...")
        r3 = subprocess.call([sys.executable, os.path.join(SCRIPT_DIR, "create_merge_FEMD_data_inp.py"), json_file])
        if r3 != 0: raise RuntimeError("Merging failed with code {}.".format(r3))
        
        fe_print("\n[FE] All jobs finished successfully for this configuration.")
    except Exception as e:
        fe_print("\n" + "!"*70)
        fe_print("  [FE] ERROR: {}".format(e))
        fe_print("!"*70 + "\n")
        _pause_on_console_error()
        sys.exit(1)

def _run_bounded_worker_pool(cmds, max_parallel, err_label):
    """Run commands with at most max_parallel concurrent subprocesses."""
    active = []
    pending = list(cmds)
    try:
        while pending or active:
            while pending and len(active) < max_parallel:
                active.append(subprocess.Popen(pending.pop(0), stdin=subprocess.DEVNULL))
            still_running = []
            for worker in active:
                rc = worker.poll()
                if rc is None:
                    still_running.append(worker)
                elif rc != 0:
                    raise RuntimeError('{} failed with exit code {}.'.format(err_label, rc))
            active = still_running
            if active:
                time.sleep(0.2)
    finally:
        for worker in active:
            if worker.poll() is None:
                worker.terminate()
                worker.wait()


def _finish_bounds_barrier(bounds_files, group_file, md_domains):
    """Verify per-domain bounds files exist, write group barrier atomically, and clean up bounds files."""
    if not all(os.path.isfile(path) for path in bounds_files):
        raise RuntimeError('An MD domain worker stopped before reporting its bounds.')
    bounds = []
    for path in bounds_files:
        with open(path) as f:
            box = json.load(f)
        bounds.append({axis + side: box[axis][i] for axis in 'xyz' for i, side in enumerate(('lo', 'hi'))})
    geometry = {'md_domain_bounds': bounds, 'md_domains': md_domains}
    with open(group_file + '.tmp', 'w') as f:
        json.dump(geometry, f, indent=4)
    os.replace(group_file + '.tmp', group_file)
    for path in bounds_files:
        try:
            os.remove(path)
        except OSError:
            pass


def _collect_cluster_outputs(cluster_dir, job_wait_targets):
    """Poll for cluster job outputs and copy/move results into each domain's final_path."""
    while not all(
        (not os.path.isfile(job_path)) or os.path.exists(final_path) or os.path.exists(wait_target)
        for _, final_path, wait_target, job_path in job_wait_targets
    ):
        time.sleep(1)
    for _, final_path, wait_target, job_path in job_wait_targets:
        if os.path.isfile(job_path) and not os.path.exists(final_path) and os.path.exists(wait_target):
            shutil.move(wait_target, final_path)
    for sub, final_path, _, job_path in job_wait_targets:
        if os.path.isfile(job_path) or os.path.exists(final_path):
            continue
        dedup_txt = os.path.join(cluster_dir, sub, 'DEDUPLICATED.txt')
        key = None
        with open(dedup_txt) as f:
            for line in f:
                if line.startswith('Cache key:'):
                    key = line.split(':', 1)[1].strip()
                    break
        if not key:
            raise RuntimeError('Missing cache key in {}'.format(dedup_txt))
        with open(os.path.join(cluster_dir, '.prep_' + key)) as f:
            leader_final = f.read().strip()
        shutil.copy2(leader_final, final_path)


def _finalize_cluster_submit(cluster_dir, jobs):
    """Verify .ready markers, remove them, and write submit.sh."""
    for sub, _, _ in jobs:
        ready_path = os.path.join(cluster_dir, sub, '.ready')
        if not os.path.isfile(ready_path):
            raise RuntimeError('Cluster preparation did not create {}.'.format(ready_path))
    for sub, _, _ in jobs:
        try:
            os.remove(os.path.join(cluster_dir, sub, '.ready'))
        except OSError:
            pass
    submit = os.path.join(cluster_dir, 'submit.sh')
    deduplicated = 0
    with open(submit, 'w', newline='\n') as f:
        f.write('#!/bin/bash\nset -e\ncd "$(dirname "$0")"\n')
        for sub, job, inp in jobs:
            if not os.path.isfile(os.path.join(cluster_dir, sub, job)):
                deduplicated += 1
                continue
            f.write('(cd "{}" && sbatch "{}" "{}")\n'.format(sub, job, inp))
    ready_message = 'Cluster jobs ready in {}. Copy the entire folder to the cluster and run ./submit.sh.'.format(cluster_dir)
    if deduplicated:
        ready_message += ' {} of {} domain(s) reused an identical preprocessing result and run no separate job.'.format(deduplicated, len(jobs))
    print(ready_message, flush=True)


def run_md_domains(json_file):
    """Run independent MD workers and package their cluster jobs together."""
    with open(json_file) as f:
        params = json.load(f)
    base = os.path.abspath(params['output_file'])
    fail_file = base + '_failed.txt'
    # Ignore bounds left by a previous run; this run recomputes them
    if params.get('md_domains'):
        # All domains share one folder and one submit.sh
        params['lammps_cluster_dir'] = base + '.cluster'
        for key in ('md_domain_bounds', 'md_fracture_domains', 'md_group_file'):
            params.pop(key, None)
        try:
            _write_json_atomic(os.path.abspath(json_file), params)
        except OSError as exc:
            # Without this the FE worker could wait forever for the barrier file
            with open(fail_file, 'w') as ff:
                ff.write('Could not update the shared config: {}'.format(exc))
            raise
    cluster_dir = base + '.cluster'
    group_file = base + '_domains.json'
    bounds_files = ['{}{}_bounds.json'.format(base, i) for i in range(1, len(params['md_domains']) + 1)]
    stale_files = bounds_files + [f + '.tmp' for f in bounds_files] + [group_file + '.tmp', group_file, fail_file]
    for f in stale_files:
        if os.path.exists(f):
            try: os.remove(f)
            except OSError: pass
    workers, jobs, job_indices = [], [], set()
    job_wait_targets = []
    script = os.path.join(SCRIPT_DIR, 'create_anchors_cut_notch.py')
    for index, domain in enumerate(params['md_domains'], 1):
        mode = str(domain.get('lammps_execution_mode', 'local')).lower()
        needs_preprocessing = bool(domain.get('lammps_minimization') or domain.get('lammps_equilibration'))
        if mode in ('slurm', 'cluster') and needs_preprocessing:
            sub = os.path.basename('{}{}'.format(base, index))
            if os.path.exists(os.path.join(cluster_dir, sub)):
                raise RuntimeError('Cluster job folder already exists: {}. Choose a new output name to avoid reusing old results.'.format(os.path.join(cluster_dir, sub)))
            jobs.append((sub, sub + '.job', sub + '_preprocess.in'))
            job_indices.add(index)
            from create_lammps_preprocess import _preprocess_result_path
            final_path = _preprocess_result_path(domain, '{}{}'.format(base, index))
            job_wait_targets.append((sub, final_path, os.path.join(cluster_dir, sub, os.path.basename(final_path)), os.path.join(cluster_dir, sub, sub + '.job')))

    n_domains = len(params['md_domains'])
    max_parallel = int(params.get('max_parallel_md_workers') or max(1, min(8, (getattr(os, 'cpu_count', lambda: 4)() or 4) // 2)))
    any_fracture = any(
        any(c is not None for c in d.get('cut_width', [None] * 3)) or d.get('notch_width') is not None
        for d in params['md_domains']
    )

    if n_domains <= max_parallel:
        for index in range(1, n_domains + 1):
            workers.append(subprocess.Popen([sys.executable, script, json_file, str(index)], stdin=subprocess.DEVNULL))
        try:
            if jobs:
                while not all(os.path.isfile(os.path.join(cluster_dir, sub, '.ready')) for sub, _, _ in jobs):
                    if any(worker.poll() not in (None, 0) for worker in workers):
                        raise RuntimeError('An MD worker failed while preparing cluster jobs.')
                    time.sleep(1)
                _finalize_cluster_submit(cluster_dir, jobs)
            while not all(os.path.isfile(path) for path in bounds_files):
                for _w, _bp in zip(workers, bounds_files):
                    _rc = _w.poll()
                    if _rc is not None and (_rc != 0 or not os.path.isfile(_bp)):
                        raise RuntimeError('An MD domain worker stopped before reporting its bounds.')
                time.sleep(1)
            _finish_bounds_barrier(bounds_files, group_file, params['md_domains'])
            while any(worker.poll() is None for worker in workers):
                if any(worker.poll() not in (None, 0) for worker in workers):
                    raise RuntimeError('An MD domain worker failed.')
                time.sleep(1)
            if any(worker.returncode != 0 for worker in workers):
                raise RuntimeError('An MD domain worker failed with exit code {}.'.format([w.returncode for w in workers]))
        except Exception as e:
            with open(fail_file, 'w') as ff: ff.write(str(e))
            raise
        finally:
            for worker in workers:
                if worker.poll() is None:
                    worker.terminate()
                    worker.wait()
        return

    try:
        indices = list(range(1, n_domains + 1))
        if jobs:
            _run_bounded_worker_pool(
                [[sys.executable, script, json_file, str(i), '--cluster_prepare_only'] for i in indices],
                max_parallel, 'MD cluster preparation worker',
            )
            _finalize_cluster_submit(cluster_dir, jobs)
            _collect_cluster_outputs(cluster_dir, job_wait_targets)

        if any_fracture:
            _run_bounded_worker_pool(
                [[sys.executable, script, json_file, str(i), '--bounds_only'] + (['--skip_preprocess'] if i in job_indices else []) for i in indices],
                max_parallel, 'MD bounds worker',
            )
            _finish_bounds_barrier(bounds_files, group_file, params['md_domains'])
            _run_bounded_worker_pool(
                [[sys.executable, script, json_file, str(i), '--skip_preprocess'] for i in indices],
                max_parallel, 'MD domain worker',
            )
        else:
            _run_bounded_worker_pool(
                [[sys.executable, script, json_file, str(i)] + (['--skip_preprocess'] if i in job_indices else []) for i in indices],
                max_parallel, 'MD domain worker',
            )
            _finish_bounds_barrier(bounds_files, group_file, params['md_domains'])
    except Exception as e:
        with open(fail_file, 'w') as ff: ff.write(str(e))
        raise


def _has_macos_gui():
    """Returns True when running locally on macOS with Terminal launcher available."""
    return (
        sys.platform == 'darwin'
        and not (os.environ.get('SSH_CONNECTION') or os.environ.get('SSH_TTY'))
        and shutil.which('open') is not None
    )


def find_linux_terminal():
    """Detects available graphical terminal emulator on Linux/BSD systems if a display is present."""
    if os.name == 'nt' or sys.platform == 'darwin':
        return None
    has_display = bool(os.environ.get('DISPLAY') or os.environ.get('WAYLAND_DISPLAY'))
    if not has_display:
        return None
    for term in [
        'x-terminal-emulator', 'gnome-terminal', 'kgx', 'ptyxis', 'konsole',
        'xfce4-terminal', 'xterm', 'mate-terminal', 'alacritty', 'kitty',
        'foot', 'wezterm'
    ]:
        if shutil.which(term):
            return term
    return None


def _spawn_macos_terminal(title, script_args):
    """Launches a worker command in a new macOS Terminal.app window via a self-deleting .command file."""
    cmd_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode='w', prefix='femdcoupler_', suffix='.command', delete=False, newline='\n'
        ) as tf:
            cmd_path = tf.name
            tf.write('#!/bin/sh\n')
            tf.write('trap \'rm -f -- "$0"\' EXIT\n')
            tf.write('printf \'\\033]0;%s\\007\' {}\n'.format(shlex.quote(title)))
            tf.write('cd {} || exit 1\n'.format(shlex.quote(os.getcwd())))
            tf.write('export PATH={}\n'.format(shlex.quote(os.environ.get('PATH', ''))))
            tf.write('{}\n'.format(' '.join(shlex.quote(str(a)) for a in script_args)))
        os.chmod(cmd_path, 0o700)
        res = subprocess.run(
            ['open', '-a', 'Terminal', cmd_path],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        if res.returncode == 0:
            return True
    except OSError:
        pass
    if cmd_path:
        try:
            os.remove(cmd_path)
        except OSError:
            pass
    return False


def spawn_worker(title, script_args):
    """
    Spawns a worker command in a new terminal window (returning None) or falls back
    to an inline child process in the current shell (returning the Popen object).
    script_args is a list of strings: [sys.executable, script_name, ...]
    """
    if os.name == 'nt':
        safe_title = title.replace('"', "'")
        cmd = 'start "{}" {}'.format(safe_title, ' '.join('"{}"'.format(a) for a in script_args))
        subprocess.Popen(cmd, shell=True)
        return None

    if sys.platform == 'darwin':
        if _has_macos_gui() and _spawn_macos_terminal(title, script_args):
            return None

    term = find_linux_terminal()
    if term is not None:
        if term in ('gnome-terminal', 'kgx', 'ptyxis'):
            cmd = [term, '--title', title, '--'] + script_args
        elif term in ('konsole', 'alacritty'):
            cmd = [term, '--title', title, '-e'] + script_args
        elif term in ('xfce4-terminal', 'mate-terminal'):
            cmd = [term, '--title={}'.format(title), '-e', ' '.join(shlex.quote(str(a)) for a in script_args)]
        elif term in ('x-terminal-emulator', 'xterm'):
            cmd = [term, '-T', title, '-e'] + script_args
        elif term in ('kitty', 'foot'):
            cmd = [term, '--title', title] + script_args
        elif term == 'wezterm':
            cmd = [term, 'start', '--'] + script_args
        try:
            subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True)
            return None
        except OSError:
            pass

    # Fallback for headless environments, SSH sessions, or missing/unsupported terminal emulators
    return subprocess.Popen(script_args, stdin=subprocess.DEVNULL)

def load_param_config(params_path=None):
    """Dynamically loads the ParamConfig class from the given filename or default FEMDcoupler_params.py."""
    if not params_path:
        params_path = "FEMDcoupler_params.py"
    if not params_path.endswith('.py'):
        params_path += '.py'
        
    abs_params = os.path.abspath(params_path)
    if not os.path.exists(abs_params):
        script_candidate = os.path.join(SCRIPT_DIR, params_path)
        if os.path.exists(script_candidate):
            abs_params = script_candidate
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

# MD values that are themselves lists, rather than lists of scalar domain values.
_MD_LIST_VALUES = {'md_center_coords', 'anchor_eligible_types', 'cut_width', 'cut_shift'}
_MD_PARAMETERS = {
    'md_center_coords', 'dpd_thickness', 'anchor_placement_probability',
    'anchor_eligible_types', 'anchor_symmetric_correction', 'ANCHOR_ATOM_MASS_VAL',
    'truncate_chains', 'remove_molecules_threshold', 'remove_bridge_interactions',
    'md_remove_shape', 'cut_width', 'cut_shift', 'notch_width', 'notch_normal',
    'notch_plane', 'notch_shift', 'notch_depth', 'lammps_potential_file',
    'md_region_shape',
    'lammps_units', 'lammps_pressure_target', 'lammps_kill_stray_distance',
    'lammps_fixed_boun_extension', 'lammps_export_fixed_boundary',
    'lammps_neutralize_dipole', 'lammps_minimization', 'lammps_min_style',
    'lammps_min_criteria', 'lammps_min_thickness', 'lammps_equilibration',
    'lammps_equil_steps', 'lammps_equil_timestep', 'lammps_equil_temp',
    'lammps_equil_damp', 'lammps_equil_thickness', 'lammps_execution_mode',
    'lammps_local_command', 'lammps_cluster_srun_cmd',
    'lammps_cluster_lammps_cmd', 'lammps_cluster_header', 'random_seed'
}


def _expand_input_files(value):
    if value is None or (isinstance(value, str) and value.lower() == 'none'):
        return sorted(glob.glob('*.data'))
    items = value if isinstance(value, list) else [value]
    files = []
    for item in items:
        if not isinstance(item, str):
            raise ValueError('Every MD input must be a filename or wildcard.')
        matches = sorted(glob.glob(item)) if glob.has_magic(item) else [item]
        if not matches:
            raise ValueError('No MD input files match {!r}.'.format(item))
        files.extend(matches)
    return files

_FE_CAD_EXTS = ('.step', '.stp', '.iges', '.igs')
_FE_MESH_EXTS = ('.msh', '.inp', '.obj', '.stl')
_fe_model_bbox_cache = {}

def _check_fe_model_ext(path):
    ext = os.path.splitext(path)[1].lower()
    if ext in _FE_CAD_EXTS:
        return
    if ext in _FE_MESH_EXTS:
        raise ValueError('FE model file {!r} is a mesh, not CAD geometry. Provide the CAD model (.step/.stp{}) instead.'.format(path, ', .iges/.igs' if ext not in ('.msh', '.inp') else ''))
    raise ValueError('FE model file {!r} has unsupported extension. Use CAD geometry (.step/.stp, .iges/.igs where supported).'.format(path))

def _expand_fe_model_files(value):
    items = value if isinstance(value, list) else [value]
    files = []
    for item in items:
        if not isinstance(item, str):
            raise ValueError('Every FE model file must be a filename or wildcard.')
        matches = sorted(glob.glob(item)) if glob.has_magic(item) else [item]
        if not matches:
            raise ValueError('No FE model files match {!r}.'.format(item))
        for match in matches:
            _check_fe_model_ext(match)
            if not os.path.exists(match):
                raise ValueError('FE model file not found: {!r}.'.format(match))
        files.extend(matches)
    return files

def _cached_fe_model_bbox(path):
    key = os.path.abspath(path)
    if key not in _fe_model_bbox_cache:
        try:
            import gmsh
        except ImportError:
            raise RuntimeError('fe_model_file requires the gmsh Python package for model bounding-box resolution.')
        gmsh.initialize()
        try:
            gmsh.model.add('fe_bbox_probe')
            ents = gmsh.model.occ.importShapes(key)
            if not ents:
                raise ValueError('FE model file {!r} contains no importable geometry.'.format(path))
            gmsh.model.occ.synchronize()
            boxes = [gmsh.model.getBoundingBox(e[0], e[1]) for e in ents]
            _fe_model_bbox_cache[key] = [min(b[0] for b in boxes), min(b[1] for b in boxes), min(b[2] for b in boxes), max(b[3] for b in boxes), max(b[4] for b in boxes), max(b[5] for b in boxes)]
        finally:
            gmsh.finalize()
    return list(_fe_model_bbox_cache[key])

def _read_data_box(path):
    box = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 4 and parts[2] in ('xlo', 'ylo', 'zlo') and parts[3] in ('xhi', 'yhi', 'zhi'):
                box[parts[2]] = float(parts[0])
                box[parts[3]] = float(parts[1])
    if len(box) != 6:
        raise ValueError('Could not read MD box from {!r}.'.format(path))
    return box

def _extrude_fe_model(files, axis, lo_v, hi_v, out_path, tol):
    try:
        import gmsh
    except ImportError:
        raise RuntimeError('fe_model_file extrusion requires the gmsh Python package.')
    gmsh.initialize()
    try:
        gmsh.model.add('fe_extrude')
        faces = []
        for f in files:
            faces.extend([t for d, t in gmsh.model.occ.importShapes(f) if d == 2])
        if not faces:
            raise ValueError('Planar FE model must contain 2D faces for extrusion.')
        gmsh.model.occ.synchronize()
        plane = [(gmsh.model.getBoundingBox(2, t)[axis] + gmsh.model.getBoundingBox(2, t)[axis + 3]) / 2.0 for t in faces]
        if max(plane) - min(plane) > tol:
            raise ValueError('Planar FE model faces must lie in one plane for extrusion.')
        delta = [0.0, 0.0, 0.0]
        delta[axis] = lo_v - plane[0]
        if abs(delta[axis]) > 0:
            gmsh.model.occ.translate([(2, t) for t in faces], delta[0], delta[1], delta[2])
            gmsh.model.occ.synchronize()
        vec = [0.0, 0.0, 0.0]
        vec[axis] = hi_v - lo_v
        vols = []
        for t in faces:
            vols.extend([e for e in gmsh.model.occ.extrude([(2, t)], vec[0], vec[1], vec[2]) if e[0] == 3])
        if not vols:
            raise ValueError('FE model extrusion produced no 3D volumes.')
        gmsh.model.occ.synchronize()
        gmsh.write(out_path)
    finally:
        gmsh.finalize()


def _resolve_domain_values(name, value, count):
    """Broadcast one value, or validate one value per MD domain."""
    if not isinstance(value, list):
        return [value] * count
    if name in _MD_LIST_VALUES and not any(isinstance(v, list) for v in value):
        if name != 'anchor_eligible_types' or any(v is not None for v in value):
            return [value] * count
    if len(value) not in (1, count):
        raise ValueError('{} has {} values but this setup has {} MD domains.'.format(name, len(value), count))
    return value * count if len(value) == 1 else value


def _resolve_multidomain_params(params, domains, combined=False, setup_index=0, setup_count=1):
    """Resolve per-domain values; in combined mode, outer lists select setups."""
    if isinstance(params.get('have_padding'), list):
        raise ValueError('have_padding is global to every MD domain; provide a single value, not one per domain.')
    resolved = [dict(params, lammps_file=os.path.abspath(path).replace('\\', '/')) for path in domains]
    for name in _MD_PARAMETERS.intersection(params):
        value = params[name]
        if combined and isinstance(value, list):
            # A plain vector/type list remains a shared value. Other lists carry
            # an explicit setup level; list-valued MD parameters require one
            # additional level for each setup/domain value.
            list_value = name in _MD_LIST_VALUES
            if not list_value or any(isinstance(v, list) for v in value):
                min_depth = 3 if list_value else 2
                def list_depth(item):
                    return 1 + max([list_depth(v) for v in item] or [0]) if isinstance(item, list) else 0
                if list_depth(value) >= min_depth:
                    if len(value) not in (1, setup_count):
                        raise ValueError('{} has {} setup entries, expected 1 or {}.'.format(name, len(value), setup_count))
                    value = value[0 if len(value) == 1 else setup_index]
                elif not list_value:
                    raise ValueError('{} must use explicit setup and domain nesting in combined mode.'.format(name))
        values = _resolve_domain_values(name, value, len(domains))
        for domain, domain_value in zip(resolved, values):
            domain[name] = domain_value
    return resolved


def _validate_round_md(params_dict):
    """Validate md_region_shape and drop LAMMPS preprocessing for round MD regions."""
    shape = params_dict.get('md_region_shape', 'box')
    if isinstance(shape, list):
        raise ValueError("md_region_shape as a list is only valid in multi_domain/combined mode; provide 'box' or 'round'.")
    shape = str(shape).lower()
    if shape not in ('box', 'round'):
        raise ValueError("Invalid md_region_shape {!r}; use 'box' or 'round'.".format(params_dict.get('md_region_shape')))
    if shape == 'box':
        return
    elem = str(params_dict.get('fe_element_shape', 'hex')).lower()
    if elem not in ('tet', 'tri'):
        raise ValueError("md_region_shape = 'round' requires fe_element_shape 'tet' or 'tri'; a curved MD/FE interface cannot follow a structured hex/quad grid.")
    asc = params_dict.get('anchor_symmetric_correction', False)
    if asc is True or (asc not in (False, None, 0) and (isinstance(asc, bool) or not isinstance(asc, int) or asc < 0)):
        raise ValueError("anchor_symmetric_correction=True is only defined for box MD regions; for md_region_shape = 'round' set a non-negative integer patch count or False/0/None.")
    if not params_dict.get('fe_model_file') and params_dict.get('circular_burrito_radius') is None:
        umin = [None if v is False else v for v in params_dict.get('fe_min_coords', [None, None, None])]
        umax = [None if v is False else v for v in params_dict.get('fe_max_coords', [None, None, None])]
        open_axes = [i for i in range(3) if umin[i] is None or umax[i] is None]
        if len(open_axes) > 1:
            raise ValueError("md_region_shape = 'round' does not support sandwich setups (open directions {}); bound all but at most one FE direction or use 'box'.".format(['xyz'[i] for i in open_axes]))

def generate_json_configs(params_path=None):
    Config = load_param_config(params_path)
    
    # A missing mode preserves the original one-input-per-setup behavior.
    mode = getattr(Config, 'md_input_mode', 'multi_setup')
    l_val = getattr(Config, 'lammps_file', None)
    if mode not in (None, 'multi_setup', 'multi_domain', 'combined'):
        raise ValueError('Invalid md_input_mode {!r}.'.format(mode))
    if mode == 'combined':
        if not isinstance(l_val, list) or not l_val or not all(isinstance(v, list) for v in l_val):
            raise ValueError('combined mode requires a list of input-file lists.')
        setup_inputs = [_expand_input_files(v) for v in l_val]
    else:
        files = _expand_input_files(l_val)
        if not files:
            raise ValueError('No MD input files found.')
        if mode is None and len(files) != 1:
            raise ValueError('md_input_mode=None requires exactly one input file.')
        setup_inputs = [files] if mode == 'multi_domain' else [[item] for item in files]
    if any(not setup for setup in setup_inputs):
        raise ValueError('Each setup must contain at least one MD input.')
    if isinstance(getattr(Config, 'have_padding', True), list):
        raise ValueError('have_padding is global to every MD domain; provide a single value, not one per domain.')

    # 2. Expand output_files
    o_val = getattr(Config, 'output_file', "default_output")
    out_list = []
    if isinstance(o_val, list):
        out_list = o_val
    else:
        out_list = [o_val]
        
    if len(setup_inputs) != len(out_list):
        raise ValueError('Number of setups ({}) does not match number of output files ({}).'.format(len(setup_inputs), len(out_list)))
    if len({os.path.normcase(os.path.abspath(path)) for path in out_list}) != len(out_list):
        raise ValueError('Each setup must have a distinct output file.')
        
    # Pre-load boundary features outside the loop to prevent redundant disk I/O
    b_file = getattr(Config, 'boundary_sets_file', None)
    global_boundary_features = []
    if b_file and os.path.exists(b_file):
        try:
            with open(b_file, 'r') as f: global_boundary_features = json.load(f)
        except Exception as e:
            sys.stderr.write("WARNING: Failed to read {}: {}\n".format(b_file, e))

    f_val = getattr(Config, 'fe_model_file', None)
    if isinstance(f_val, str) and f_val.lower() == 'none':
        f_val = None
    if f_val is None:
        fe_setup_values = [None] * len(setup_inputs)
    elif mode == 'combined':
        if not isinstance(f_val, list) or len(f_val) != len(setup_inputs):
            raise ValueError('combined mode requires one fe_model_file value per setup.')
        fe_setup_values = list(f_val)
    elif mode == 'multi_domain':
        fe_setup_values = [f_val] * len(setup_inputs)
    else:
        flat = _expand_fe_model_files(f_val)
        if len(flat) == 1:
            fe_setup_values = flat * len(setup_inputs)
        elif len(flat) == len(setup_inputs):
            fe_setup_values = flat
        else:
            raise ValueError('FE model files ({} expanded) must be 1 shared file or one per setup ({}).'.format(len(flat), len(setup_inputs)))

    json_files, pending = [], []
    for i in range(len(setup_inputs)):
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
        abs_output = os.path.abspath(out_list[i]).replace('\\', '/')
        domain_files = setup_inputs[i]
        params_dict['lammps_file'] = os.path.abspath(domain_files[0]).replace('\\', '/')
        params_dict['output_file'] = abs_output
        if mode in ('multi_domain', 'combined'):
            params_dict['md_domains'] = _resolve_multidomain_params(params_dict, domain_files, mode == 'combined', i, len(setup_inputs))
        elif isinstance(params_dict.get('random_seed'), list):
            rs = params_dict['random_seed']
            if len(rs) not in (1, len(setup_inputs)):
                raise ValueError('random_seed has {} values, expected 1 or {}.'.format(len(rs), len(setup_inputs)))
            params_dict['random_seed'] = rs[0 if len(rs) == 1 else i]
        fe_val = fe_setup_values[i]
        if fe_val is None:
            params_dict['fe_model_file'] = None
            params_dict['fe_model_bbox'] = None
        else:
            if params_dict.get('circular_burrito_radius') is not None:
                print('INFO: fe_model_file replaces numeric/burrito geometry; ignoring circular_burrito_radius.')
                params_dict['circular_burrito_radius'] = None
            dom_files = _expand_fe_model_files(fe_val)
            if len(dom_files) == 1:
                dom_files = dom_files * len(domain_files)
            if len(dom_files) != len(domain_files):
                raise ValueError('Setup {}: FE model files ({}) must be 1 shared file or one per MD domain ({}).'.format(i, len(dom_files), len(domain_files)))
            dom_files = [os.path.abspath(f).replace('\\', '/') for f in dom_files]
            dom_boxes = [_cached_fe_model_bbox(f) for f in dom_files]
            extrusion = None
            if str(getattr(Config, 'fe_dimensionality', 'auto')).lower() == '3d':
                _t = max(float(getattr(Config, 'tol', 1e-6)), 1e-9)
                _ub = [min(b[0] for b in dom_boxes), min(b[1] for b in dom_boxes), min(b[2] for b in dom_boxes), max(b[3] for b in dom_boxes), max(b[4] for b in dom_boxes), max(b[5] for b in dom_boxes)]
                _thin = [k for k in range(3) if _ub[k + 3] - _ub[k] <= _t]
                if len(_thin) > 1:
                    raise ValueError('FE model is degenerate in multiple axes; provide a planar or volumetric CAD model.')
                extrusion = _thin[0] if _thin else None
            if extrusion is not None:
                _md = [_read_data_box(f) for f in domain_files]
                _pad = float(getattr(Config, 'default_mesh_size', 10)) if getattr(Config, 'have_padding', True) else 0.0
                _elo = min(b[['xlo', 'ylo', 'zlo'][extrusion]] for b in _md) - _pad
                _ehi = max(b[['xhi', 'yhi', 'zhi'][extrusion]] for b in _md) + _pad
                _derived = abs_output + '.cad.step'
                _extrude_fe_model(dom_files, extrusion, _elo, _ehi, _derived, _t)
                dom_files = [_derived.replace('\\', '/')]
                dom_boxes = [_cached_fe_model_bbox(_derived)]
            _ub = [min(b[0] for b in dom_boxes), min(b[1] for b in dom_boxes), min(b[2] for b in dom_boxes), max(b[3] for b in dom_boxes), max(b[4] for b in dom_boxes), max(b[5] for b in dom_boxes)]
            _planar = extrusion is not None or any(_ub[k + 3] - _ub[k] <= max(float(getattr(Config, 'tol', 1e-6)), 1e-9) for k in range(3))
            if _planar and extrusion is None and str(getattr(Config, 'mesher', 'gmsh')).lower().startswith('abaqus'):
                raise ValueError("Abaqus cannot mesh a planar CAD model in 2d; use mesher='gmsh' or fe_dimensionality='3d' (the planar model is then extruded over the MD bounds).")
            params_dict['fe_model_extrude_axis'] = extrusion
            if mode in ('multi_domain', 'combined'):
                for domain, fpath, box in zip(params_dict['md_domains'], dom_files, dom_boxes):
                    domain['fe_model_file'] = fpath
                    domain['fe_model_bbox'] = box
            params_dict['fe_model_file'] = dom_files[0] if len(set(dom_files)) == 1 else dom_files
            params_dict['fe_model_bbox'] = [min(b[0] for b in dom_boxes), min(b[1] for b in dom_boxes), min(b[2] for b in dom_boxes), max(b[3] for b in dom_boxes), max(b[4] for b in dom_boxes), max(b[5] for b in dom_boxes)]

        # Inject the pre-loaded boundary features into the worker payload
        params_dict['boundary_features'] = global_boundary_features
        if params_dict.get('md_domains'):
            for _domain in params_dict['md_domains']:
                _validate_round_md(_domain)
        else:
            _validate_round_md(params_dict)
        
        pending.append((abs_output, params_dict))

    _preflight_check([p for _, p in pending])
    for abs_output, params_dict in pending:
        out_dir = os.path.dirname(abs_output)
        if out_dir and not os.path.exists(out_dir): os.makedirs(out_dir)
        json_filename = "{}.json".format(abs_output)
        with open(json_filename, 'w') as f: json.dump(params_dict, f, indent=4)
        json_files.append(os.path.abspath(json_filename))
    return json_files

def _preflight_check(configs):
    """Validate required external tools (Gmsh, local LAMMPS) before spawning worker terminals."""
    errors = []
    if any(str(c.get('mesher', 'gmsh')).lower() == 'gmsh' for c in configs) and importlib.util.find_spec('gmsh') is None:
        errors.append("Python package 'gmsh' not found. Install via 'pip install gmsh' (or in a venv / 'sudo apt update && sudo apt install python3-gmsh'), or set 'mesher' to 'abaqus_nogui' / 'abaqus_gui'.")
    for c in configs:
        for d in (c.get('md_domains') or [c]):
            s = d.get('random_seed')
            if s is not None and (isinstance(s, bool) or not isinstance(s, int) or s <= 0):
                errors.append("random_seed must be a positive integer or None, got {!r}.".format(s))
                break
    cmds = list(dict.fromkeys(
        d.get('lammps_local_command') or 'lmp'
        for c in configs for d in (c.get('md_domains') or [c])
        if (d.get('lammps_minimization') or d.get('lammps_equilibration')) and str(d.get('lammps_execution_mode', 'local')).lower() not in ('slurm', 'cluster')
    ))
    if cmds:
        if SCRIPT_DIR not in sys.path: sys.path.insert(0, SCRIPT_DIR)
        from create_lammps_preprocess import validate_lammps
        for cmd in cmds:
            try: validate_lammps(cmd)
            except Exception as e: errors.append(str(e))
    if errors:
        sys.stderr.write("".join("Error: {}\n".format(e) for e in errors))
        sys.exit(1)

def main():
    if len(sys.argv) > 1:
        if sys.argv[1] == '--fe_worker':
            execute_fe_worker(sys.argv[2])
            return
        if sys.argv[1] == '--md_worker':
            try:
                run_md_domains(sys.argv[2])
            except Exception:
                traceback.print_exc()
                _pause_on_console_error()
                sys.exit(1)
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
        
    config_pairs = []
    for jf in json_files:
        with open(jf) as f: config_pairs.append((jf, json.load(f)))
    if has_json_arg: _preflight_check([cfg for _, cfg in config_pairs])

    print("Found {} pair(s). Spawning {} consoles (1 FE and 1 MD per pair)...".format(len(json_files), len(json_files)*2))
    
    if os.name != 'nt' and not _has_macos_gui() and find_linux_terminal() is None:
        print("[Runner] No graphical terminal emulator detected or running in headless mode. Running workers in parallel in this shell...")

    # 2. For each pair, spawn exactly one MD console and one FE console
    inline_workers = []
    run_script = os.path.join(SCRIPT_DIR, "FEMDcoupler_run.py")
    md_script = os.path.join(SCRIPT_DIR, "create_anchors_cut_notch.py")
    for jfile, config in config_pairs:
        base = os.path.basename(jfile)
        md_command = [sys.executable, run_script, "--md_worker", jfile] if config.get('md_domains') else [sys.executable, md_script, jfile]
        md_proc = spawn_worker("MD Processing ({})".format(base), md_command)
        if md_proc is not None:
            inline_workers.append(("MD Processing ({})".format(base), md_proc))
        fe_proc = spawn_worker("FE Processing ({})".format(base), [sys.executable, run_script, "--fe_worker", jfile])
        if fe_proc is not None:
            inline_workers.append(("FE Processing ({})".format(base), fe_proc))

    if inline_workers:
        failures = []
        try:
            for label, proc in inline_workers:
                rc = proc.wait()
                if rc != 0:
                    failures.append((label, rc))
        except KeyboardInterrupt:
            for _, proc in inline_workers:
                if proc.poll() is None:
                    proc.terminate()
            for _, proc in inline_workers:
                if proc.poll() is None:
                    proc.wait()
            sys.exit(130)
        if failures:
            details = ", ".join("{} (exit code {})".format(label, rc) for label, rc in failures)
            sys.stderr.write("Worker process failed: {}\n".format(details))
            sys.exit(1)
        print("All worker processes have finished successfully.")
    else:
        print("All worker consoles have been successfully dispatched. This central orchestrator will now exit.")

if __name__ == '__main__':
    main()
