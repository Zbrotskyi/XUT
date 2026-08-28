# Developer's Guide – iGEM Software Tool

This guide is intended for developers and contributors who want to extend or customize the **mATChmacker**.  
It assumes familiarity with **Jupyter Notebooks**, **Docker**, and basic bioinformatics workflows.

The tool is designed to be **developer-friendly**, allowing extension with custom scripts and pipelines.

---

## ️ Repository Architecture


```
repository/
├── run_software_tools_windows.bat
├── run_software_tools_linux.sh
├── Dockerfile              
├── workspace/              
│   ├── data/
│   │     ├── tct_sample
│   │     ├── tte_sample
│   │     └──  other sample file               
│   ├── utils/              
│   │     ├── clustural_utils.py
│   │     ├── run_paras.py
│   │     ├── run_tct.py
│   │     ├── tct_contacts.py
│   │     ├── tct_pipeline.py
│   │     └── tte_pipeline.py
│   └── main.py             
├── models/                 
├── helpers/                
└── results/                
```

---

##  File Functions

### **Dockerfile**
- Based on **Ubuntu 22.04**.  
- Installs core system tools: `git`, `vim`, `clustalo`, etc.  
- Creates 3 conda environments:
  1. **base** → basic Python packages (`ipython`, `rdkit`, `pydantic`, `pyyaml`, `pandas`).  
  2. **getcontacts** → clones and installs [GetContacts](https://github.com/getcontacts/getcontacts) with dependencies.  
     - `get_static_contacts.py` is made executable for terminal usage.  
  3. **paras** → clones [PARAS](https://github.com/BTheDragonMaster/parasect?tab=readme-ov-file) repo, installs dependencies, copies models from `models/`, and validates setup.  
- Starts **Jupyter Notebook** with password `nrps`.  
- The Docker image is stored under the name software_tool. Whenever changes are made to the Dockerfile, the existing image must be removed and rebuilt to ensure that the modifications take effect.
```bash
# Remove the old image
docker rmi software_tool

# Rebuild the image with the latest changes
docker build -t software_tool .
```

### **Core Scripts**
- **main.py** → CLI-style entry point; provides menu options and orchestrates different modules.  
- **clustural_utils.py** → Handles **Clustal Omega alignments** and sequence similarity scoring.  
- **run_paras.py** → Implements PARAS functionality using the dedicated `paras` environment.  
- **run_tct.py** → Coordinates the **TCT pipeline**.  
  - Supports single-file, three-file, and high-throughput processing.  
  - Calls `tct_pipeline.py`, `tct_contacts.py`, and GetContacts when needed.  
- **tct_contacts.py** → Extracts contacts from predicted structures and converts `.npz` score files into `.txt`.  
- **tct_pipeline.py** → Implements the algorithm for **TCT complex extraction** from GenBank files.  
  - Produces **FASTA** and **restraint** files for structure prediction.  
- **tte_pipeline.py** → Implements **TTE sequence extraction** and similarity scoring.  
  - Supports both **single GenBank file** and **high-throughput multi-file** processing.  

---

## Packages Functions

- OpenBabel (obabel) – Used in `tct_contacts.py` to add hydrogen atoms to predicted structures and convert .cif files to .pdb format, as GetContacts only processes .pdb files.

- RDKit (rdkit) – Used in `tct_pipeline.py` to validate SMILES strings before including them in FASTA files for structure generation or downstream analysis.

- Clustal Omega (clustalo) – Used in `clustural_utils.py` to align two amino acid sequences and compute sequence similarity. This replicates the multiple sequence alignment performed in software like Geneious.

- Biopython (biopython) – Provides utilities for reading and processing GenBank and FASTA files, extensively used across the `PARAS`, `TTE`, and `TCT` modules.

- PyYAML (pyyaml) – Used for parsing YAML configuration files, maintaining structured parameter and log management.

- MDAnalysis – Integrated into the GetContacts environment for analyzing protein–ligand contacts and residue interactions.

---

##  Advantages for Developers
- **Cross-platform reproducibility** → No need for dual-boot Linux or WSL. Everything runs inside Docker.  
- **Custom script support** → Developers can drop any Python script into `workspace/utils/` and run it within the container.  
- **Temporary installs** → Extra Python packages can be installed during development; once the container is stopped, unused packages are removed (saves disk space).  
- **Jupyter-ready** → Create and test new notebooks inside the container with access to **all three environments** (`base`, `paras`, `getcontacts`).  
- **Seamless integration** → Extend existing pipelines (e.g., adding new scoring metrics to TTE or new visualization steps in TCT).  


