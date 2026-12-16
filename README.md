# FEMDcoupler

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.17094376-blue.svg)](https://doi.org/10.5281/zenodo.17094376)
[![Python](https://img.shields.io/badge/Python-3.9%2B-3776AB.svg)](https://www.python.org/)
[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

FEMDcoupler is a pre-processing toolkit for generating coupled Finite Element (FE) and Molecular Dynamics (MD) models. It creates simulation-ready systems by integrating one or multiple MD cores with a surrounding FE domain, supporting features like pre-cracks and periodic boundaries.
The workflow is orchestrated through a series of Python scripts that use Gmsh or Abaqus for FE mesh generation and perform data manipulation on LAMMPS data files.

![FEMDcoupler coupled FE–MD model examples](assets/overviewVis_wide.png)

## Features

- **FE & MD model generation**: Integrates a central MD region into a surrounding FE continuum based on a single LAMMPS data file, automatically conforming the FE geometry to the MD box coordinates. Supports both rectangular and cylindrical FE domains.
- **Dimensionality (2D & 3D)**: Generates 3D or true 2D planar FE domains wrapping around the central MD box; `fe_dimensionality = "auto"` detects planar CAD input. In 2D, the mesh is generated along the active axes and automatically aligned in 3D space.
- **FE domain from CAD file**: Optionally, `fe_model_file` imports a single-solid STEP/IGES model for the FE part instead, allowing arbitrary FE geometries.
- **Meshing**: Generates structured (hexahedral/quadrilateral) or unstructured (tetrahedral/triangular) meshes via Gmsh or Abaqus. Mesh density is fully configurable and supports adaptive coarsening towards boundaries. Both backends produce the same element/node sets (MD/BD/FE, BOUN/EDGE/SURF/VERT).
- **Fracture mechanics**: Optionally introduces pre-cracks into the model.
    - **Notches**: Create notches starting from the outer surface/edge with configurable width, depth, and orientation.
    - **Cutouts**: Insert internal voids or channels (elliptical or cuboid) through the entire model.
- **Round MD regions**: Optionally shapes MD region as inscribed sphere or cylinder (enveloped by round FE/bridging region) instead of cube-shaped box.
- **Multiple MD systems in one setup**: Optionally places several independently configurable MD regions (each from its own LAMMPS data file) inside a single shared FE domain, each with its own boundary treatment and bridging domain.
- **Periodic boundary support**: Post-processes the generated mesh to ensure node-for-node alignment for hex/quad meshes, allowing node-based affine constraints to establish mesh periodicity.
- **Custom boundary sets**: Allows defining arbitrary point, line, strip, and patch sets on FE boundary surfaces.
- **FE–MD interface handling**:
    - **Anchor atoms**: Probabilistically places anchor atoms in the bridging region between the FE and MD domains to facilitate coupling.
    - **Interaction management**: Can automatically remove interactions at the boundary of the bridging region to avoid interactions between particles at non-periodic boundaries.
    - **Chain truncation**: Optional truncation of molecular chains at the FE–MD boundary to ensure clean coupling interfaces.
    - **Molecule cleanup**: Automated removal of molecules or fragments whose atom count is at or below a defined threshold, regardless of their origin (pre-existing or formed by other operations like cuts/notches/truncation).
    - **DPD support**: Capabilities to re-type atoms near non-periodic boundaries, facilitating Dissipative Particle Dynamics (DPD) setups.
- **MD system minimization & equilibration**: Optionally performs energy minimization and/or time integration (equilibration) of the MD system (using LAMMPS) after boundary preparation and before anchor atom and notch/cut insertion. 
    - **Boundary & pressure control**: Includes optional box extensions and force-based per-atom pressure compensation for bridge-region atoms to mimic bulk surroundings.
    - **Local & cluster execution**: Native support for automatic local runs and semi-automatic SLURM cluster execution.
- **Configuration**: A centralized Python configuration file (`FEMDcoupler_params.py`, or any `.py` parameter file as command-line argument) allows for customization of the model, from geometry and mesh size to pre-crack parameters. This script generates a JSON configuration file used by the subsequent pipeline.

## Software requirements

- **Note:** You only need **either** the Python Gmsh package **or** Abaqus/CAE. The `mesher` parameter in `FEMDcoupler_params.py` selects which backend to use.
- **Python 3.x**: A standard Python 3 interpreter is needed to run the data processing and orchestration scripts.
- **Gmsh Python package**: Required for FE part creation and meshing when using the Gmsh backend. No separate Gmsh installation is needed as the Python package provides full meshing capabilities via the OpenCASCADE geometry kernel.
- **Abaqus/CAE**: Required for FE part creation and meshing when using the Abaqus backend. The scripts interface with the Abaqus Python environment.
    - *Note:* The **Abaqus Learning Edition** (Student Version) is fully sufficient for using this toolkit as node limitations of the Learning Edition only apply to solving analysis jobs, not to generating the model files and meshes used here.
- **LAMMPS** (optional): Required only if `lammps_minimization` or `lammps_equilibration` is enabled. The `lmp` command (or your specified path) must be accessible.


## Installation

1. Clone or download the repository to your local machine.
2. When aiming for the Gmsh backend, install the Gmsh Python package:
   ```bash
   pip install gmsh
   ```
   On Linux/macOS systems that block global `pip` installs (`externally-managed-environment`), install `gmsh` inside a virtual environment (kept active when running) or via your system package manager (e.g., `sudo apt update && sudo apt install python3-gmsh`).

3. If using the Abaqus backend, ensure `abaqus` is in your PATH (or adjust the `abaqus` command in `FEMDcoupler_run.py`).
4. On Linux/macOS, make the shell script executable:
   ```bash
   chmod +x FEMDcoupler_run.sh
   ```

## Usage

The primary workflow is managed by the main run scripts, which execute a sequence of Python scripts in the correct order.

### 1. Configuration

All model parameters are defined within the `ParamConfig` class in the **`FEMDcoupler_params.py`** file. Before running the workflow, modify this file to define your desired model.

Key configurable aspects include:
- FE domain geometry (rectangular, circular, or a CAD file; 3D or 2D) and bridging region thickness.
- Placement of each MD region (original coordinates, a custom center, or centered on the FE domain).
- Shape of each MD region (rectangular box, or an inscribed sphere/cylinder).
- Multi-domain and batch setups, where MD parameters accept either a single shared value or a per-domain/setup list.
- Mesh parameters (element shape, sizing, and coarsening).
- Custom boundary sets (e.g., using `boundary_sets.json`).
- Cut and notch parameters for fracture studies.
- Anchor atom placement probability.
- Input and output file paths.
- LAMMPS preprocessing (minimization and/or equilibration).

Refer to the comments in `FEMDcoupler_params.py` for a detailed explanation of each parameter.

### 2. Execution

- **On Windows**:
  ```batch
  .\FEMDcoupler_run.bat [optional: parameter_file.py or config.json]
  ```
- **On Linux/macOS**:
  ```bash
  ./FEMDcoupler_run.sh [optional: parameter_file.py or config.json]
  ```

Running these scripts will initiate the central `FEMDcoupler_run.py` orchestrator. If run without arguments, it evaluates `FEMDcoupler_params.py` to generate the configurations and processes them. Alternatively, a custom parameter file (such as `FEMDcoupler_params_dgeba.py`) can be passed as an argument. If a specific `.json` file is provided as an argument, it will bypass `FEMDcoupler_params.py` and exclusively use that configuration file. Additionally, multiple .json files (or shell wildcards like *.json) can be provided to generate multiple coupled FE–MD systems in parallel, each in its own pair of console windows.

### Tips & error handling

- **Running scripts individually**: All scripts can be run independently using the `.json` configuration file generated by running **`FEMDcoupler_params.py`** via the commands given in **Workflow overview** below. The `.bat` or `.sh` files automatically trigger the `FEMDcoupler_run.py` overarching pipeline.

- **Gmsh mesh inspection**: While the Gmsh Python API handles all mesh generation, the standalone Gmsh graphical application (available from https://gmsh.info/) is useful for visual inspection of generated meshes. Open the `.msh` or `.inp` output files in the Gmsh GUI to examine the mesh.

- **Abaqus GUI interaction**:
    - When the FE meshing process is executed, its behavior depends on the `mesher` parameter in `FEMDcoupler_params.py`. When using the default Gmsh backend (`mesher = "gmsh"`), an OpenCASCADE/Gmsh backend will generate the mesh and no Abaqus license is required. If set to `"abaqus_gui"`, it will launch the Abaqus/CAE GUI, allowing to make custom changes to the model.
    - **Note for Linux users**: In some Linux environments, the script might not execute automatically once the Abaqus GUI opens. If the model is not generated automatically, inside Abaqus go to `File > Run Script...` and select `create_part_mesh_abaqus.py` manually. To avoid this and graphics driver issues, it is highly recommended to use the **Headless mode** (see below) or Gmsh instead.
    - To ensure your changes are recognized by subsequently executed scripts, you must save the model by overwriting the already generated `.inp` file. To do so, expand `Jobs` in the `Analysis` section on the Model Worktree (click `+` left of it) > right click the only existing job listed there > `Write Input` > `OK` > `Yes`.
    - If no changes are made, saving is not required, as the script handles file generation automatically. Abaqus may be closed without saving.

- **Subsequent overwriting of .inp file and using periodic Dirichlet boundary conditions**:
    - If you overwrite the generated `.inp` file with Abaqus Job writing *after* the automated workflow has finished, it is recommended to manually rerun `create_periodicity_mesh.py`. This ensures that minor mesh irregularities introduced by the Abaqus mesher by saving/overwriting the .inp file are corrected. This is only relevant if you aim to use periodic Dirichlet boundary conditions in your following simulation.

- **Common Linux issues**:
    - **X2Go rendering issues**: If running Abaqus/CAE via X2Go causes rendering issues, pass `-mesa` to the `abaqus cae` call in `FEMDcoupler_run.py`.
    - **Headless mode (highly recommended if using Abaqus)**: To prevent the Abaqus GUI from starting altogether when using the Abaqus backend (e.g., to avoid graphics driver issues), set `mesher = "abaqus_nogui"` in `FEMDcoupler_params.py`. This is significantly faster and **ensures the script executes automatically**, whereas the GUI mode on Linux often requires manual triggering (see section **Abaqus GUI interaction**). However, this removes the ability to interactively modify the FE model within the scope of the automated workflow. Note: Using the default `"gmsh"` mesher is also entirely headless. If the FE model/.inp file is modified later using Abaqus, please see section **Subsequent overwriting of .inp file and using periodic Dirichlet boundary conditions**.

## Workflow overview

The `FEMDcoupler` toolkit follows this sequence to build the final model:

1.  **`FEMDcoupler_params.py`**: Reads the user-defined parameters and generates a `.json` configuration file.
    ```bash
    python FEMDcoupler_params.py
    ```
2.  **`create_anchors_cut_notch.py`**: Modifies the source LAMMPS data file based on the JSON configuration to truncate atom bonds at the boundaries, performs optional **LAMMPS preprocessing** (minimization and equilibration), introduces cuts, notches, and anchor atoms, and re-groups boundary atoms for DPD deployment.
    ```bash
    python create_anchors_cut_notch.py <config_filename>.json
    ```
3.  **`create_part_mesh_abaqus.py` / `create_part_mesh_gmsh.py`**: Builds the FE part, partitions it, generates the mesh, assigns sets, and writes the `.inp` file.
    ```bash
    # For Abaqus backend (headless mode)
    abaqus cae noGUI=create_part_mesh_abaqus.py -- <config_filename>.json
    
    # For Gmsh backend
    python create_part_mesh_gmsh.py <config_filename>.json
    ```
    *(Note: For Abaqus GUI mode, use `script=create_part_mesh_abaqus.py` instead of `noGUI=...`).*
4.  **`create_periodicity_mesh.py`**: Post-processes the `.inp` file: adjusts node coordinates to ensure node-for-node matching at the boundary for applying periodic constraints.
    ```bash
    python create_periodicity_mesh.py <config_filename>.json
    ```
5.  **`create_merge_FEMD_data_inp.py`**: Merges the FE mesh data from the (corrected) `.inp` file with the modified MD atom data for inspection of the coupled configuration with tools like OVITO.
    ```bash
    python create_merge_FEMD_data_inp.py <config_filename>.json
    ```

## License

MIT License, Copyright (c) 2025 Lukas Laubert. See `LICENSE`.