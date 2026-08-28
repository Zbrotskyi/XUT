<table align="center">
<tr>
<td align="center" width="50%">
  <img src="helpers/Logo.png" alt="iGEM Marburg Logo" width="200"/>
</td>
<td align="center" width="50%">
  <img src="helpers/mATChmaker_rectangle.png" alt="mATChmaker Logo" width="240"/>
</td>
</tr>
</table>

# mATChmaker — NRPieces Software Tool


This software tool was developed as a one-stop solution to support the wet-lab team in running various analysis pipelines and data-processing tasks. The motivation came from the challenges of dealing with different dependencies and packages required by each tool, the diversity of operating systems used across team members
, and the need for a user-friendly interface that could be operated even by those without Python experience. To overcome these issues, the tool leverages Docker to create a unified environment that ensures reproducibility, simplifies usage, and eliminates the hassle of manual setup.

This repository contains the Docker-based environment with various bioinformatics tools commonly used in our iGEM projects.
The Docker image is built on Ubuntu and includes tools such as Python, Biopython, Bioconductor, and others.

Watch the video to see how to use it:
https://youtu.be/OJozUQiWLOM?si=TaEUeSgdDXRh09X5

---

## Main Components
The software provides the following functionalities:
1. **PARAS** – Substrate prediction for NRPS.
2. **TTE Extraction and Similarity Calculation** – Phylogenetic analysis (requires GenBank files with `PFAM_domains` annotated).
3. **Data Pipeline** – TCT Chain Extraction with GetContacts (requires GenBank files with `aSDomain` annotations).
4. **GetContacts** – Ligand and chain interaction prediction.

---

## Prerequisites
- [Docker](https://docs.docker.com/get-docker/) must be installed.

(`git` is required if cloning from GitLab)  

Refer to the [Docker Installation Guide](./helpers/Docker%20Installation/README.md) for detailed setup instructions.

---

## Repository Structure
- `Dockerfile` – Ubuntu 20.04 based Dockerfile that installs all required tools and dependencies.
- `run_software_tools_windows.bat` – Batch script to build and run the Docker container on **Windows**.
- `run_software_tools_linux.sh` – Shell script to build and run the Docker container on **Linux/MacOS**.
- `helpers/` – Contains installation guides, screenshots, and helper files.
- `models/` – Stores pre-trained models used by PARAS.
- `workspace/` – Mounted as a volume inside the container; used for data storage and execution.

### Workspace Layout
```
workspace/
├── data/          # Input files and datasets
├── meta/          # Metadata files used in the pipeline
├── utils/         # Utility scripts and helper functions
└── main.py        # Main entry script for the software
```

---

## Installation
1. Clone or download the repository (.zip) :
   ```bash
   git clone https://gitlab.igem.org/2025/software-tools/marburg.git
   ```
2. Navigate into the cloned or downloaded repository.
3. Create a new folder called `models` in the same place as the `Dockerfile`.
4. Download the required models from [Zenodo](https://zenodo.org/records/13165500) and place in `models` folder:
   - `all_substrates_model.paras`
   - `model.paras`
   - `model.parasect`
5. Ensure a `workspace/` directory exists in the same location as the `Dockerfile`. This directory is used to share data between your local device and the Docker container.
6. Build and run the Docker container using the provided scripts:
   - **Windows**: Double-click `run_software_tools_windows.bat`
   - **Linux/MacOS**: Run
     ```bash
     bash run_software_tools_linux.sh
     ```
7. Once the container is running, open your browser and go to:
   ```
   http://localhost:8888
   ```
   Enter the password `nrps` to access the Jupyter Notebook interface.

---

## Usage
1. Place your input files inside the `workspace/data/` directory.  
   (Other subdirectories are supported as long as correct paths are provided.)
2. Open a terminal in the Jupyter Notebook interface (click the **Terminal** icon).  
   <p align="center">
     <img src="helpers/jn_ss.png" alt="Jupyter Notebook Screenshot" width="400"/>
   </p>
3. Navigate to the `workspace` directory:
   ```bash
   cd /workspace
   ```
4. Run the main program:
   ```bash
   python main.py
   ```
   You will see the following output in terminal:
   ```terminal
   (base) root@78304caa0b9c:/workspace# python main.py
   ====== SOFTWARE OPTIONS ======

   Choose what to run:
     1) PARAS
     2) TTE Extraction and Similarity Identification
     3) TCT Extraction and Chemical Interaction Prediction
     4) Run GetContacts for predicted structures
   Enter 1-4: 
   ```
5. Follow the on-screen prompts to execute the desired component.

💡 **Tip**: Use the `clear` command in the terminal to clear outputs.

---

## Documentations
- [Sample Commands](./helpers/Sample%20Inputs%20and%20outputs/README.md) – Example workflows and input/output samples.  
- [Developer’s Guide](./helpers/Developers%20Guide/README.md) – For contributors and developers extending the tool.  
- [TCT Data Library](https://zenodo.org/records/17274407) - Zenoda link to the predicted 3D Structures.

---

## Refrences
- [PARAS](https://github.com/BTheDragonMaster/parasect?tab=readme-ov-file)
- [GetContacts](https://getcontacts.github.io/index.html)
- [ChaiDiscovery](https://www.chaidiscovery.com/news/introducing-chai-1)