# FEMDcoupler

FEMDcoupler is a pre-processing toolkit for generating coupled Finite Element (FE) and Molecular Dynamics (MD) models. It creates simulation-ready systems by integrating an MD core with a surrounding FE domain, supporting features like pre-cracks and periodic boundaries.

The workflow is orchestrated through a series of Python scripts that use Abaqus for FE mesh generation and perform data manipulation on LAMMPS data files.

## Features

- **FE & MD Model Generation**: Prepares models with a central MD region integrated into a surrounding FE continuum based on a single LAMMPS data file. Supports both rectangular and cylindrical FE domains as well as 3D and true 2D FE meshes.
- **Meshing**: Generates a 3D hexahedral or 2D quadrilateral-dominated mesh via Gmsh or Abaqus. In 2D mode, a planar mesh is generated along the two active axes and translated into the native 3D spatial orientation. The mesh density is configurable and adapts to the geometry specified and given by the LAMMPS data file.
- **Fracture Mechanics**: Optionally introduces pre-cracks into the model.
    - **Notches**: Create notches starting from the outer surface/edge with configurable width, depth, and orientation.
    - **Cutouts**: Insert internal voids or channels (elliptical or cuboid) through the entire model.
- **Periodic Boundary Support**: Post-processes the Abaqus-generated mesh to ensure node-for-node periodicity, which allows for applying periodic Dirichlet boundary conditions.
- **FE-MD Interface Handling**:
    - **Anchor Atoms**: Probabilistically places anchor atoms in the bridging region between the FE and MD domains to facilitate coupling.
    - **Interaction Management**: Can automatically remove interactions at the boundary of the bridging region to avoid interactions between particles at non-periodic boundaries.
    - **Chain Truncation**: Optional truncation of molecular chains at the FE-MD boundary to ensure clean coupling interfaces.
    - **Molecule Cleanup**: Automated removal of molecules or fragments whose atom count is at or below a defined threshold, regardless of their origin (pre-existing or formed by other operations like cuts/notches/truncation).
    - **DPD Support**: Capabilities to re-type atoms near non-periodic boundaries, facilitating Dissipative Particle Dynamics (DPD) setups.
- **MD System Minimization & Equilibration**: Optionally performs energy minimization and/or time integration (equilibration) of the MD system (using LAMMPS) after boundary preparation and before anchor atom and notch/cut insertion. 
    - **Boundary & Pressure Control**: Includes optional box extensions and force-based per-atom pressure compensation for bridge-region atoms to mimic bulk surroundings.
    - **Local & Cluster Execution**: Native support for automatic local runs and semi-automatic SLURM cluster execution.
- **Configuration**: A centralized Python configuration file (`FEMDcoupler_params.py`) allows for customization of the model, from geometry and mesh size to pre-crack parameters. This script generates a JSON configuration file used by the subsequent pipeline.

## Software Requirements

- **Note:** You only need **either** the Python Gmsh package **or** Abaqus/CAE. The `mesher` parameter in `FEMDcoupler_params.py` selects which backend to use.
- **Python 3.x**: A standard Python 3 interpreter is needed to run the data processing and orchestration scripts.
- **Gmsh Python Package**: Required for FE part creation and meshing when using the Gmsh backend. No separate Gmsh installation is needed as the Python package provides full meshing capabilities via the OpenCASCADE geometry kernel.
- **Abaqus/CAE**: Required for FE part creation and meshing when using the Abaqus backend. The scripts interface with the Abaqus Python environment.
    - *Note:* The **Abaqus Learning Edition** (Student Version) is fully sufficient for using this toolkit as node limitations of the Learning Edition only apply to solving analysis jobs, not to generating the model files and meshes used here.
- **LAMMPS** (Optional): Required only if `lammps_minimization` or `lammps_equilibration` is enabled. The `lmp` command (or your specified path) must be accessible.


## Installation

1. Clone or download the repository to your local machine.
2. When aiming for the Gmsh backend, install the Gmsh Python package:
```bash
pip install gmsh
```
3. If using the Abaqus backend, ensure that the `abaqus` command is available in your system's PATH. Alternatively, you can specify another alias or the full path to the Abaqus executable directly inside the `FEMDcoupler_run.sh` (Linux/macOS) or `FEMDcoupler_run.bat` (Windows) file.
4. On Linux/macOS, make the shell script executable before the first run:
```bash
chmod +x FEMDcoupler_run.sh
```

## Usage

The primary workflow is managed by the main run scripts, which execute a sequence of Python scripts in the correct order.

### 1. Configuration

All model parameters are defined within the `ParamConfig` class in the **`FEMDcoupler_params.py`** file. Before running the workflow, modify this file to define your desired model.

Key configurable aspects include:
- FE domain geometry (rectangular or circular).
- Meshing and cell set parameters, as well as bridging region thickness.
- Cut and notch parameters for fracture studies.
- Anchor atom placement probability.
- Input and output file paths.

Refer to the comments in `FEMDcoupler_params.py` for a detailed explanation of each parameter.

### 2. Execution

- **On Windows**:
  ```batch
  .\FEMDcoupler_run.bat [optional: path/to/config.json] [optional: wildcard *.json]
  ```
- **On Linux/macOS**:
  ```bash
  ./FEMDcoupler_run.sh [optional: path/to/config.json] [optional: wildcard *.json]
  ```

Running these scripts will initiate the central `FEMDcoupler_run.py` orchestrator. If run without arguments, it evaluates `FEMDcoupler_params.py` to generate the configurations and processes them. If a specific `.json` file is provided as an argument, it will bypass `FEMDcoupler_params.py` and exclusively use that configuration file. Additionally, multiple `.json` files (or wildcards) can be provided as arguments to activate parallel execution, processing all specified files simultaneously across dedicated execution consoles.

### Tips & Error Handling

- **Running Scripts Individually**: All scripts can be run independently using the `.json` configuration file generated by running **`FEMDcoupler_params.py`** via the commands given in **Workflow Overview** below. The `.bat` or `.sh` files automatically trigger the `FEMDcoupler_run.py` overarching pipeline.

- **Gmsh Mesh Inspection**: While the Gmsh Python API handles all mesh generation, the standalone Gmsh graphical application (available from https://gmsh.info/) is useful for visual inspection of generated meshes. Open the `.msh` or `.inp` output files in the Gmsh GUI to examine the mesh.

- **Abaqus GUI Interaction**:
    - When the FE meshing process is executed, its behavior depends on the `mesher` parameter in `FEMDcoupler_params.py`. When using the default Gmsh backend (`mesher = "gmsh"`), an OpenCASCADE/Gmsh backend will generate the mesh and no Abaqus license is required. If set to `"abaqus_gui"`, it will launch the Abaqus/CAE GUI, allowing to make custom changes to the model.
    - **Note for Linux Users**: In some Linux environments, the script might not execute automatically once the Abaqus GUI opens. If the model is not generated automatically, inside Abaqus go to `File > Run Script...` and select `create_part_mesh.py` manually. To avoid this and graphics driver issues, it is highly recommended to use the **Headless Mode** (see below) or Gmsh instead.
    - To ensure your changes are recognized by subsequently executed scripts, you must save the model by overwriting the already generated `.inp` file. To do so, expand `Jobs` in the `Analysis` section on the Model Worktree (click `+` left of it) > right click the only existing job listed there > `Write Input` > `OK` > `Yes`.
    - If no changes are made, saving is not required, as the script handles file generation automatically. Abaqus may be closed without saving.

- **Subsequent overwriting of .inp file and using periodic Dirichlet boundary conditions**:
    - If you overwrite the generated `.inp` file with Abaqus Job writing *after* the automated workflow has finished, it is recommended to manually rerun `create_periodicity_mesh.py`. This ensures that minor mesh irregularities introduced by the Abaqus mesher by saving/overwriting the .inp file are corrected. This is only relevant if you aim to use periodic Dirichlet boundary conditions in your following simulation.

- **Abaqus Version Incompatibilities**: `create_part_mesh.py` is written in Python 2.7, which is only compatible with Abaqus/CAE. For running it in Abaqus CAE 2024 or newer, please refer to this guide: https://tecnodigitalschool.com/upgrade-from-python2-to-python3-abaqus-2024/

- **Common Linux Issues**:
    - **X2Go Rendering Issues**: If running Abaqus/CAE via a remote desktop solution like X2Go, you may encounter rendering problems. To resolve this, add the ` -mesa` flag after `abaqus cae` in the `FEMDcoupler_run.sh` for starting Abaqus.
    - **Headless Mode (highly recommended if using Abaqus)**: To prevent the Abaqus GUI from starting altogether when using the Abaqus backend (e.g., to avoid graphics driver issues), set `mesher = "abaqus_nogui"` in `FEMDcoupler_params.py`. This is significantly faster and **ensures the script executes automatically**, whereas the GUI mode on Linux often requires manual triggering (see section **Abaqus GUI Interaction**). However, this removes the ability to interactively modify the FE model within the scope of the automated workflow. Note: Using the default `"gmsh"` mesher is also entirely headless. If the FE model/.inp file is modified later using Abaqus, please see section **Subsequent overwriting of .inp file and using periodic Dirichlet boundary conditions**.

## Workflow Overview

The `FEMDcoupler` toolkit follows this sequence to build the final model:

1.  **`FEMDcoupler_params.py`**: Reads the user-defined parameters and generates a `.json` configuration file.
    ```bash
    python FEMDcoupler_params.py
    ```
2.  **`create_anchors_cut_notch.py`**: Modifies the source LAMMPS data file based on the JSON configuration to truncate atom bonds at the boundaries, performs optional **LAMMPS Preprocessing** (minimization and equilibration), introduces cuts, notches, and anchor atoms, and re-groups boundary atoms for DPD deployment.
    ```bash
    python create_anchors_cut_notch.py <config_filename>.json
    ```
3.  **`create_part_mesh.py`**: Launches Abaqus/CAE to build the FE part, partition it, generate the mesh, assign sets, and write an initial `.inp` file.
    ```powershell
    abaqus cae noGUI=create_part_mesh.py -- <config_filename>.json
    ```
    *(Note: Use `script=...` instead of `noGUI=...` to open the GUI).*
4.  **`create_periodicity_mesh.py`**: Post-processes the `.inp` file: adjusts node coordinates to ensure node-for-node matching at the boundary for applying periodic constraints.
    ```bash
    python create_periodicity_mesh.py <config_filename>.json
    ```
5.  **`create_merge_FEMD_data_inp.py`**: Merges the FE mesh data from the (corrected) `.inp` file with the modified MD atom data for inspection of the coupled configuration with tools like OVITO.
    ```bash
    python create_merge_FEMD_data_inp.py <config_filename>.json
    ```

## License

This software is distributed under the MIT License. See the `LICENSE` file for more details.