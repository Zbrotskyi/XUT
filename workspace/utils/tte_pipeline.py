#!/usr/bin/env python3
import os
import tempfile
from datetime import datetime
from pathlib import Path
import re

import pandas as pd
from Bio import SeqIO
from tqdm.auto import tqdm
from utils.clustral_utils import clustalo_pairwise_identity


def get_similarity(in_seq: str, ref_seq: str):
    if not in_seq or not ref_seq:
        return None

    try:
        with tempfile.TemporaryDirectory() as tmpd:
            tmpd = Path(tmpd)
            in_out = tmpd / "Input.faa"
            ref_out = tmpd / "Reference.faa"

            in_out.write_text(f">Input_TTE\n{in_seq}\n")
            ref_out.write_text(f">Reference_TTE\n{ref_seq}\n")

            similarity = clustalo_pairwise_identity(str(in_out), str(ref_out))
            # if your clustalo_pairwise_identity returns a list, extract the single float:
            if isinstance(similarity, list) and similarity:
                # Expecting one pair only
                # Pull the 'identity' field if present
                if isinstance(similarity[0], dict) and "identity" in similarity[0]:
                    return similarity[0]["identity"]
                else:
                    return float(similarity[0])
            return similarity
    except Exception as e:
        print(f" Error processing similarity: {e}")
        return None


def qget(feat, key, default=""):
    vals = feat.qualifiers.get(key, [])
    return vals[0] if vals else default


def save_fasta(rows, out_path, seq_key="TTE Sequence"):
    with open(out_path, "w") as f:
        for row in rows:
            seq_id = row.get("CDS_locus_tag", "unknown")
            seq = row.get(seq_key, "")
            if seq:
                f.write(f">{seq_id}\n{seq}\n")


def fpos(feat):
    return int(feat.location.start), int(feat.location.end)


def overlaps(a, b, c, d):
    return not (b <= c or d <= a)


def is_protocore(feat):
    return feat.type == "protocluster"


def extract_tte_from_cds(cds_feat, feats_in_cds, mode="TTE", filter_motif=False, ignore_integrated=False):
    translation = qget(cds_feat, "translation")
    if not translation:
        return ""
    strand = cds_feat.location.strand
    cs, ce = fpos(cds_feat)
    prot_len = len(translation)


    pfams = [f for f in feats_in_cds if f.type == "PFAM_domain" or f.type == "aSDomain"]
    # TE domains inside CDS
    te_feats = [f for f in pfams if qget(f, "aSDomain") == "Thioesterase" and f.type == "PFAM_domain"]
    if not te_feats:
        return ""  # no TE => skip

    te_feats.sort(key=lambda f: fpos(f)[0], reverse=(strand == -1))
    te = te_feats[0]
    te_start_nt, _ = fpos(te)
    te_start_nt = qget(te, "protein_start")

    # PP-binding/PCP/PMP inside CDS, upstream of TE
    upstream_caps = {"PP-binding", "PCP", "PMP"}
    temp_caps = [f for f in feats_in_cds if qget(f, "aSDomain") in upstream_caps]
    if not temp_caps:
        return ""
    temp_caps.sort(key=lambda f: fpos(f)[0], reverse=(strand != -1))

    anchor = temp_caps[0]

    if ignore_integrated:
        anchor_s, anchor_e = fpos(anchor)
        te_s, te_e = fpos(te)
        
        if strand == 1:
            gap_start = anchor_e
            gap_end = te_s
        else:
            gap_start = te_e
            gap_end = anchor_s
            
        has_integrated = False
        for f in pfams:
            fs, fe = fpos(f)
            fc = (fs + fe) / 2
            if gap_start < fc < gap_end:
                d_name = qget(f, "aSDomain")
                if d_name and d_name not in {"Thioesterase", "PP-binding", "PCP", "PMP"}:
                    has_integrated = True
                    break
        if has_integrated:
            return ""

    if filter_motif:
        ps_t = qget(anchor, "protein_start")
        pe_t = qget(anchor, "protein_end")
        if ps_t and pe_t:
            try:
                t_seq = translation[int(ps_t):int(pe_t)]
                if not re.search(r'FF..GG.S', t_seq):
                    return ""
            except (ValueError, TypeError):
                return ""
        else:
            return ""

    # find start AA index: prefer protein_start; fallback to nt mapping
    ps = qget(anchor, "protein_start")
    try:
        if int(te_start_nt) > int(ps):
            if mode == "TE":
                return translation[int(te_start_nt):]
            else:
                return translation[int(ps):]
    except (ValueError, TypeError):
        pass
    return ""


def get_tte_records(gbk_path, mode="TTE", filter_motif=False, ignore_integrated=False):

    rows = []

    for rec in SeqIO.parse(gbk_path, "genbank"):
        name = rec.name
        org = rec.annotations.get("organism", "Unknown Organism")
        source_feats = [f for f in rec.features if f.type == "source"]
        strain = qget(source_feats[0], "strain", "") if source_feats else ""
        if strain and strain not in org:
            org_name = f"{org} {strain}"
        else:
            org_name = org

        proto_regions = [f for f in rec.features if is_protocore(f)]
        for r_idx, region in enumerate(proto_regions, start=1):
            rs, re = fpos(region)
            region_id = f"proto_core_{r_idx}"


            mono_feats = [f for f in rec.features if overlaps(rs, re, *fpos(f)) and "monomer_pairings" in f.qualifiers]
            mono_feats.sort(key=lambda f: fpos(f)[0])
            monomers = []
            for mf in mono_feats:
                for v in mf.qualifiers.get("monomer_pairings", []):
                    monomers.append(str(v))
            monomers_str = " | ".join(monomers)


            cds_list = [f for f in rec.features if f.type == "CDS" and overlaps(rs, re, *fpos(f))]


            feats_in_region = [f for f in rec.features if overlaps(rs, re, *fpos(f))]

            for cds in cds_list:
                cs, ce = fpos(cds)

                feats_in_cds = [f for f in feats_in_region if cs <= fpos(f)[0] and fpos(f)[1] <= ce]


                has_te = any(f.type == "PFAM_domain" and qget(f, "aSDomain") == "Thioesterase" for f in feats_in_cds)
                if not has_te:
                    continue
                tte_seq = extract_tte_from_cds(cds, feats_in_cds, mode, filter_motif, ignore_integrated)
                if tte_seq:
                    rows.append({
                        "File Name": gbk_path.name,
                        "File Locus": name,
                        "Organism Name": org_name,
                        "RegionID": region_id,
                        "Monomer Pairing": monomers_str,
                        "CDS_locus_tag": qget(cds, "locus_tag") or qget(cds, "locus_tags"),
                        f"{mode} Sequence": tte_seq,
                        f"{mode} Length": len(tte_seq),
                        "Full Protein": qget(cds, "translation")
                    })
    
    # Deduplicate by CDS_locus_tag to resolve overlapping protocluster regions
    unique_rows = {}
    for r in rows:
        tag = r["CDS_locus_tag"]
        if tag not in unique_rows:
            unique_rows[tag] = r
        else:
            if len(r["Monomer Pairing"]) > len(unique_rows[tag]["Monomer Pairing"]):
                unique_rows[tag] = r
                
    return list(unique_rows.values())

def get_TTE_sim_single():

    # --- Input file ---
    while True:
        file_path = input("Enter the input GenBank file path (or press ENTER to quit): ").strip()
        if not file_path:  # user pressed enter
            print("Exiting program.")
            return
        in_path = Path(file_path)
        if in_path.is_file():
            break
        else:
            print(f" Input file not found: {in_path}. Please try again.")

    # --- Reference file ---
    while True:
        reference_path = input("Enter the reference GenBank file path (or press ENTER to quit): ").strip()
        if not reference_path:  # user pressed enter
            print("Exiting program.")
            return
        ref_path = Path(reference_path)
        if ref_path.is_file():
            break
        else:
            print(f" Reference file not found: {ref_path}. Please try again.")

    unique_run = f"TTE_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    output_file = input(f"Enter the output name (DEFAULT : results/TTE/{unique_run}.csv): ").strip()
    if not output_file:
        output_file = unique_run

    extract_mode = input("Which sequence type to extract? (1: TTE [Default], 2: TE only): ").strip()
    mode_str = "TE" if extract_mode == "2" else "TTE"

    save_fasta_prompt = input(f"Do you want to save FASTA files for {mode_str} and full protein sequences? (y/N): ").strip().lower()
    save_fastas = save_fasta_prompt in ["y", "yes"]

    motif_prompt = input("Do you want to filter candidates by the presence of the FFxxGGxS motif in the upstream T domain? (y/N): ").strip().lower()
    filter_motif = motif_prompt in ["y", "yes"]

    integrated_prompt = input("Do you want to ignore cases where there is an integrated domain between T and TE? (y/N): ").strip().lower()
    ignore_integrated = integrated_prompt in ["y", "yes"]

    os.makedirs("results/TTE", exist_ok=True)

    input_rows = get_tte_records(in_path, mode_str, filter_motif, ignore_integrated)
    refrence_rows = get_tte_records(ref_path, mode_str, filter_motif, ignore_integrated)
    if not refrence_rows:
        print(f"No {mode_str} extracted from Reference file, Please check again")
    rows = []
    if len(refrence_rows)>1:
        print(f"Multiple {mode_str} found in reference file")
    # For each TE module in the reference, compare against each TE module in the input
    for ref_row in refrence_rows:
        ref_row["Similarity"] = "REFERENCE"
        rows.append(ref_row)
        for in_row in input_rows:
            in_row["Similarity"] = get_similarity(str(ref_row[f"{mode_str} Sequence"]),str(in_row[f"{mode_str} Sequence"]))
            rows.append(in_row)

    store_csv_path = Path(f"results/TTE/{output_file}.csv")
    df = pd.DataFrame(rows, columns=["File Name", "File Locus", "Organism Name", "RegionID", "Monomer Pairing", "CDS_locus_tag" , f"{mode_str} Length", f"{mode_str} Sequence", "Similarity"])
    df.to_csv(store_csv_path, index=False)
    print(f"Built {len(df)} rows for {store_csv_path.stem}")

    all_unique_rows = refrence_rows + input_rows
    attr_csv_path = Path(f"results/TTE/{output_file}_attributes.csv")
    attr_df = pd.DataFrame(all_unique_rows, columns=["CDS_locus_tag", "Monomer Pairing", "File Locus", "Organism Name"]).drop_duplicates()
    attr_df.to_csv(attr_csv_path, index=False)
    print(f"Saved Attributes CSV to {attr_csv_path}")

    if save_fastas:
        tte_fasta_path = Path(f"results/TTE/{output_file}_{mode_str}.fasta")
        full_fasta_path = Path(f"results/TTE/{output_file}_full_proteins.fasta")
        save_fasta(all_unique_rows, tte_fasta_path, f"{mode_str} Sequence")
        save_fasta(all_unique_rows, full_fasta_path, "Full Protein")
        print(f"Saved {mode_str} FASTA to {tte_fasta_path}")
        print(f"Saved Full Protein FASTA to {full_fasta_path}")


def get_TTE_sim_multiple():
    # --- Get inputs from user ---
    print("Please make sure the reference GenBank file is not inside the input folder.")
    while True:
        folder_path = input("Enter the input folder path containing GenBank files (or press ENTER to quit): ").strip()
        if not folder_path:
            print("Exiting program.")
            return
        in_folder = Path(folder_path)
        if in_folder.is_dir():
            break
        else:
            print(f" Input folder not found: {in_folder}. Please try again.")

    # --- Reference file ---
    while True:
        reference_path = input("Enter the reference GenBank file path (or press ENTER to quit): ").strip()
        if not reference_path:
            print("Exiting program.")
            return
        ref_path = Path(reference_path)
        if ref_path.is_file():
            break
        else:
            print(f" Reference file not found: {ref_path}. Please try again.")

    unique_run = f"TTE_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    output_file = input(f"Enter the output name (DEFAULT : results/TTE/{unique_run}.csv): ").strip()
    if not output_file:
        output_file = unique_run

    extract_mode = input("Which sequence type to extract? (1: TTE [Default], 2: TE only): ").strip()
    mode_str = "TE" if extract_mode == "2" else "TTE"

    save_fasta_prompt = input(f"Do you want to save FASTA files for {mode_str} and full protein sequences? (y/N): ").strip().lower()
    save_fastas = save_fasta_prompt in ["y", "yes"]

    motif_prompt = input("Do you want to filter candidates by the presence of the FFxxGGxS motif in the upstream T domain? (y/N): ").strip().lower()
    filter_motif = motif_prompt in ["y", "yes"]

    integrated_prompt = input("Do you want to ignore cases where there is an integrated domain between T and TE? (y/N): ").strip().lower()
    ignore_integrated = integrated_prompt in ["y", "yes"]

    os.makedirs("results/TTE", exist_ok=True)
    gbk_files = []
    for ext in ("*.gbk", "*.gb", "*.genbank"):
        gbk_files.extend(in_folder.glob(ext))
    gbk_files = sorted(set(gbk_files))

    if not gbk_files:
        print(f" No GenBank files found in folder: {in_folder}")
        return

    print("Number of GenBank files found:", len(gbk_files))
    input_rows = []
    for in_path in tqdm(gbk_files,desc=f"Getting {mode_str} Sequences from Genebank files", unit="file"):
        input_rows.extend(get_tte_records(in_path, mode_str, filter_motif, ignore_integrated))

    refrence_rows = get_tte_records(ref_path, mode_str, filter_motif, ignore_integrated)

    if not refrence_rows:
        print(f"No {mode_str} extracted from Reference file, Please check again")
    rows = []
    if len(refrence_rows) > 1:
        print(f"Multiple {mode_str} found in reference file")

    for ref_row in refrence_rows:
        ref_row["Similarity"] = "REFERENCE"
        rows.append(ref_row)
        for in_row in tqdm(input_rows, desc=f"Calculating Similarity for Input files with Reference {ref_row['File Locus']} ", unit="file"):
            in_row["Similarity"] = get_similarity(str(ref_row[f"{mode_str} Sequence"]), str(in_row[f"{mode_str} Sequence"]))
            rows.append(in_row)

    store_csv_path = Path(f"results/TTE/{output_file}.csv")
    df = pd.DataFrame(rows,
                      columns=["File Name", "File Locus", "Organism Name", "RegionID", "Monomer Pairing", "CDS_locus_tag", f"{mode_str} Length",
                               f"{mode_str} Sequence", "Similarity"])
    df.to_csv(store_csv_path, index=False)
    print(f"Built {len(df)} rows for {store_csv_path.stem}")

    all_unique_rows = refrence_rows + input_rows
    attr_csv_path = Path(f"results/TTE/{output_file}_attributes.csv")
    attr_df = pd.DataFrame(all_unique_rows, columns=["CDS_locus_tag", "Monomer Pairing", "File Locus", "Organism Name"]).drop_duplicates()
    attr_df.to_csv(attr_csv_path, index=False)
    print(f"Saved Attributes CSV to {attr_csv_path}")

    if save_fastas:
        tte_fasta_path = Path(f"results/TTE/{output_file}_{mode_str}.fasta")
        full_fasta_path = Path(f"results/TTE/{output_file}_full_proteins.fasta")
        save_fasta(all_unique_rows, tte_fasta_path, f"{mode_str} Sequence")
        save_fasta(all_unique_rows, full_fasta_path, "Full Protein")
        print(f"Saved {mode_str} FASTA to {tte_fasta_path}")
        print(f"Saved Full Protein FASTA to {full_fasta_path}")


def run_tte_pipeline():
    print("Enter the Choice:")
    print("1. Single Comparison")
    print("2. Multiple files for Comparison [HIGH THROUGHPUT] (Input is a path to folder contains all the Genebank files)")
    choice = input("Enter 1 or 2: ").strip()
    if choice == "1":
        get_TTE_sim_single()
    elif choice == "2":
        get_TTE_sim_multiple()
    else:
        print("Invalid choice. Please enter 1 or 2. Exiting.")


if __name__ == "__main__":
    run_tte_pipeline()