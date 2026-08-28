
### Sample Command Statements
The `data/` folder contains various sample input files for reference. You can use these files to test the functionality of the software tools.

> Annotated Genebank files can be taken form [antiSMASH database](https://antismash-db.secondarymetabolites.org/)
---

### 1. Run PARAS on a Protein Sequence File
Use the `data/AMP.fasta` as the input file.

PARAS supports 7 functions:
1. Standard PARAS run (`.fasta`)
2. PARAS with 252-substrate model (`-all_substrates`) (`.fasta`)
3. Standard PARAS from GenBank file (`-f gbk`) (`.gbk`)
4. Structure-guided feature extraction (`-p`) (`.fasta`)
5. Report top 10 predictions (`-n 10`) (`.fasta`)
6. Save extended FASTAs, domains, and signatures (`-save_extended -save_domains -save_signatures`) (`.fasta`)
7. Run all presets compatible with the provided input type

When prompted, enter the option you want to run and provide the required input file (either `.fasta` or `.gbk`).  
Results are stored in: `results/PARAS/`

---

### 2. Run TTE Extraction and Similarity Identification
This function supports both single GenBank file processing and multiple GenBank file (high-throughput) processing.

#### 2.1 Single File Comparison
- Input: `data/tte_sample/Sample_1.gbk`
- Reference: `data/Reference.gb`  

⚠️ **Note**: GenBank files must contain `PFAM_domain` annotations, as the script relies on them for TTE sequence extraction.

#### 2.2 High-Throughput Comparison
- Input folder: `data/tte_sample/`
- Reference file: `data/Reference.gb`  

All `*.gbk, *.gb, *.genbank` files in the folder are processed.  
Results are saved in: `results/TTE/<output_file_name>.csv`

**Results Table Example**


| File Name | File Locus | Region ID | Monomer Pairing | CDS Locus Tag | TTE Length | TTE Sequence | Similarity |
|------------|-------------|------------|-----------------|----------------|--------------|--------------|-------------|
| **Reference.gb** | *Xenorhabdus sp. PB61.4 – Chaiyaphumine* | proto_core_1 | Thr -> Thr,Phe -> D-Phe,Ala -> D-Ala,Pro -> Pro,Trp -> Trp | ctg207_14 | 325 | <details><summary>Show Sequence</summary>QLCAIWQDILELGRVGIEDNFFRIGGNSLLAIKLTSAIRHKMAIDIPLNILFSCKCIALLSQWLATDNKEISLFNFLTPESLATDKLFMIHPANGGSESYAPLANILADNYNCIGIDNYNLSTDNQIDSLQRLAQIYMELILTEISIDQTIRILGWSLGGQLAMEIAYQLEQIGAQKIKLFLLDTVINNAEIKKLKDNIDISYINLLITDELQKASASETYINRVLEAAPVEYKIADCNLSGILKHTRIMLFKAGEINPDYNDPSQIKLTESIIKVTDNNISQWVTTPLEVILLKNHHHNNILECTSVIRKEIINVLGVNETSLI</details> | REFERENCE |
| **Sample1.gb** | *Xenorhabdus sp. KK7.4 – Xentrivalpeptide* | proto_core_1 | val -> val,thr -> thr,phe -> D-phe,pro -> pro,val -> val,val -> val,val -> val| XEKKV2_12065 | 325 | <details><summary>Show Sequence</summary>QLCAIWQDILALERVGIEDNFFRIGGNSLLAIKLTSAIRHKMTIDIPLNILFNCKCIALLSQWLVTDNKKISLLNFLTPESMAMDKLFMIHPANGGSESYAPLANILADSYNCIGIDNYNLSTDNQIDSLQELANIYMQLILTEISINQPIRILGWSLGGQLAMEIAYQLEQIGVQKIQLFLLDTVINNAETKILRNNIDISNSNLLLADKLQEMGASETYINKVLKAAPFEYKTADCDLSGILKHTNITLFKAGEINPDYNDVSQVKLAESIIKVTDNNISQWATTPLEVILLKNHHHNNILECTSVIRKEIINALGVKETSLI</details> | 87.06% |


**Column Descriptions**
- **File Name** → Name of the input GenBank file.  
- **File Locus** → Identifier of the gene/protein locus. If multiple NRPS clusters are present, this acts as an identifier.  
- **Region ID** → Protocluster ID.  
- **Monomer Pairing** → Pairwise mapping of monomers in the NRPS Cluster.
- **CDS Locus Tag** → CDS ID from which TTE is Extracted.
- **TTE Length** → Length of the extracted TTE sequence.
- **TTE Sequence** → Extracted TTE sequence.  
- **Similarity** → Pairwise similarity against the reference sequence.  

---

### 3. Run TCT Extraction and Chemical Interaction Prediction
This function includes three main steps:
1. **PARAS run** → Identify AMP-binding domains and predict substrate specificity. (Optional)  
2. **TCT extraction** → Extract TCT chains from GenBank files using `aSDomain` annotations, and create restraint files for ChaiDiscovery.  
3. **Contact analysis** → Extract scores (`.npz`) and residue contacts (`.cif`) with GetContacts.

#### 3.1 Single GenBank File
- Input: `data/BGC0001133.gbk`  
- Results saved in: `results/TCT/<output_file>/`

> By default, PARAS is disabled. You can enable it during execution to predict ligands.  

A `smile.csv` file in `meta/` is used for SMILES conversion. Modify it to add new conversions.  

Each chain folder contains FASTA + restraint files. Logs and configs are saved for reproducibility.

**Structure Prediction**

The structure predictions is done using [chai-1](https://www.chaidiscovery.com/news/introducing-chai-1), Since its the only proteine structure predictions model to allow restrains.

You can predict structures using this Colab sample notebook:  
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/drive/1VCv4MZ7eWxBgncueTsKZ5GGIuIwCHuAW?usp=sharing)  

Or, run locally in your system after installing ChaiDiscovery:
```bash
chai-lab fold chain0.fasta prediction_chain0 --constraint-path chain0.restraints
```
⚠️ Requires A100 or V100 GPU for structure prediction.

The folder `data/getcontacts_sample/` contains sample predicted structures for the given input GenBank file.
You can copy and paste them into the appropriate results folder to complete the pipeline execution.

Each chain produces five predicted structures `(.cif)` and their corresponding score files `(.npz)`.
The `.cif` files contain the 3D structure predictions, while the `.npz` files store the associated confidence scores.

GetContacts identifies all chemical interactions and summarizes the count of each interaction type in a CSV file.
Contacts and scores are merged into:  
`results/TCT/<output_file>/contacts_merged.csv`

#### 3.2 Three GenBank Files (S/E/T)
- Input: Three files for Starter, Elongation, and Termination plasmids.  
- Example: `data/tct_sample/` (sample files provided).  

The pipeline merges them to consider it as one Genebank file and follows step 3.1.

#### 3.3 Intein Shuffling (High-Throughput)
Input folder must contain files named as:
- `<file>_S.gbk` → Starter plasmid  
- `<file>_E.gbk` → Elongation plasmid  
- `<file>_T.gbk` → Termination plasmid  

All possible combinations are processed.  
Results include individual folders per combination + `consolidated.csv` summarizing complexes.

⚠️ Note: Unlike 3.1 and 3.2, this stops after extracting the chains and restraints (input for chai-1).

---

### 4. Run GetContacts for Predicted Structures
If you already have predicted structures from chai-1 (`.npz` and `.cif`), you can directly run this step.  
When prompted, provide the directory containing your structures.

For testing or demonstration purposes, you can use any of the prediction_chain folders inside `data/getcontacts_sample/`
The results will be saved in the same directory as the input structures.

---
