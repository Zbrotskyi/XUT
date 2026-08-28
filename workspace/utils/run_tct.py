#!/usr/bin/env python3

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from collections import defaultdict
from itertools import product
import re
import pandas as pd
import yaml
from tqdm.auto import tqdm
import sys
import os
import contextlib

THIS_DIR = Path(__file__).resolve().parent
WORKSPACE_DIR = THIS_DIR.parent
DEFAULT_SMILES = WORKSPACE_DIR / "meta" / "smiles.csv"

from utils.tct_pipeline import tct_pipeline
from utils.tct_contacts import get_contacts, _validate_prediction_folder


@contextlib.contextmanager
def suppress_output_fd():

    devnull = os.open(os.devnull, os.O_WRONLY)
    # duplicate current fds so we can restore them
    old_stdout = os.dup(1)
    old_stderr = os.dup(2)
    try:
        os.dup2(devnull, 1)   # stdout -> /dev/null
        os.dup2(devnull, 2)   # stderr -> /dev/null
        yield
    finally:
        os.dup2(old_stdout, 1)
        os.dup2(old_stderr, 2)
        os.close(old_stdout)
        os.close(old_stderr)
        os.close(devnull)

def _find_chain_indices(outdir: Path) -> list[int]:
    indices: list[int] = []
    for f in sorted(outdir.glob("chain*.fasta")):
        name = f.stem  # e.g. "chain0"
        if name.startswith("chain"):
            idx_str = name[len("chain"):]
            if idx_str.isdigit():
                indices.append(int(idx_str))
    return sorted(set(indices))


def _validate_all_predictions(outdir: Path, chain_indices: list[int]) -> dict[int, dict[str, list[str]]]:

    results: dict[int, dict[str, list[str]]] = {}
    for idx in chain_indices:
        pdir = outdir / f"prediction_chain{idx}"
        if not pdir.is_dir():
            results[idx] = {
                "present": [],
                "missing": [f"<missing folder> {pdir.name}"],
            }
            continue
        present, missing = _validate_prediction_folder(pdir)
        results[idx] = {"present": present, "missing": missing}
    return results


def ask_bool(prompt: str, default: bool) -> bool:
    default_str = "Default : Yes" if default else "Default : No"
    while True:
        ans = input(f"{prompt} [{default_str}]: ").strip().lower()
        if ans == "":
            return default
        if ans in {"y", "yes", "1", "true", "t"}:
            return True
        if ans in {"n", "no", "0", "false", "f"}:
            return False
        print("Please answer y or n.")


def run_tct_single() -> None:
    # GBK files
    gbk_items = []

    while True:
        p = input("Enter path to GenBank (.gbk/.gb) file : ").strip()
        path = Path(p).expanduser().resolve()
        if path.is_file():
            break
        else:
            print(f" Input file not found: {path}. Please try again.")
    assume = False
    gbk_items.append({"path": str(path), "assume_mixed": assume})

    # SMILES
    smiles = (DEFAULT_SMILES).expanduser().resolve()
    if not smiles.is_file():
        print(f"✖ SMILES file not found: {smiles} please check the github for the correct smiles template and place them in meta folder")
        return

    # Outdir
    unique_run = f"run_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    default_dir = WORKSPACE_DIR / "results" / "TCT" / unique_run

    out_dir_in = input(f"\nOutput directory (default: {default_dir}): ").strip().strip('"').strip("'")

    if out_dir_in:
        outdir = (Path(WORKSPACE_DIR / "results" / "TCT" / out_dir_in).expanduser().resolve())
    else:
        outdir = default_dir

    outdir.mkdir(parents=True, exist_ok=True)

    # Flags
    use_paras = ask_bool("Use PARAS for AMP-binding substrate predictions? [default: False]", default=False)

    # Build config dict
    config = {
        "gbk_files": gbk_items,
        "smiles": str(smiles),
        "outdir": str(outdir),
        "use_paras": use_paras,
        "log_dirname": "logs",
        "effective_config_name": "run_config.resolved.yaml",
    }

    # Write config next to logs
    logs_dir = outdir / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)
    cfg_path = logs_dir / "tct_config.yaml"
    with open(cfg_path, "w", encoding="utf-8") as f:
        yaml.safe_dump(config, f, sort_keys=True)

    print(f"\n[ok] Wrote config to: {cfg_path}")
    print("[info] Running pipeline...")

    # Call the pipeline with this config path
    tct_pipeline(cfg_path)

    # -------- Post-pipeline guidance --------
    print("\n++ Chains & restraints created ++")
    print("Next step:")
    print("  1) Generate 3D structures for each chain using Chai Discovery with the help colab (or your chosen tool).")
    print("  2) Place each chain’s predictions under:")
    print("       {outdir}/prediction_chain<IDX>/")
    print("     where <IDX> matches the chain number in 'chain<IDX>.fasta'.")
    print("  3) For each prediction folder, include the files:")
    print("       pred.model_idx_0.cif … pred.model_idx_4.cif")
    print("       scores.model_idx_0.npz … scores.model_idx_4.npz")
    print("  4) When ready, press ENTER to validate the layout (or type 'skip' to skip validation).")

    end_program = False
    # Detect chain indices from generated FASTAs
    chain_indices = _find_chain_indices(outdir)
    if not chain_indices:
        print("WARNING: No chain*.fasta files found. Skipping structure validation.")
    else:
        while True:
            ans = input(
                "\nPress ENTER to validate predictions now, or type 'skip' to continue without validation: ").strip().lower()
            if ans == "skip":
                print("[info] Skipping validation on user request.")
                break

            results = _validate_all_predictions(outdir, chain_indices)

            all_missing = all(len(v["present"]) == 0 for v in results.values())
            all_ok = all(len(v["missing"]) == 0 for v in results.values())

            if all_ok:
                print("[ok]  All prediction folders and required files are present.")
                break

            if all_missing:
                print("✖ No prediction files found at all.")
                choice = input("Wait and re-check? (y/n): ").strip().lower()
                if choice == "y":
                    continue
                else:
                    print("[info] Proceeding without predictions.")
                    end_program = True
                    break

            # Partial case
            print("⚠️ Some predictions are missing. Details:")
            for idx, res in results.items():
                if res["missing"]:
                    print(f"  - prediction_chain{idx}/ missing:")
                    for m in res["missing"]:
                        print(f"      • {m}")

            choice = input("Proceed with available predictions? (y to proceed / ENTER to wait): ").strip().lower()
            if choice == "y":
                print("[info] Proceeding with partial predictions.")
                break
            else:
                print("[info] Waiting for missing predictions. Please add them and press ENTER again.")

    # -------- get_contacts(outdir) --------
    get_contacts_all: dict[int, dict] = {}
    if not end_program:
        try:
            print("\n[info] Running contact extraction …")
            for idx in chain_indices:
                pdir = outdir / f"prediction_chain{idx}"
                if not pdir.is_dir():
                    print(f"[warn] Skipping chain {idx}: folder {pdir.name} not found.")
                    continue
                print(f"   → extracting contacts for {pdir.name}")
                result = get_contacts(pdir)
                get_contacts_all[idx] = result
            print("[done] Contacts extracted successfully for available chains.")
        except Exception as e:
            print(f"[error] get_contacts failed: {e}")

        # ---------- Merge into CSV from pipeline ----------
        try:
            chains_csv = outdir / "chains.csv"
            if not chains_csv.is_file():
                print(f"[warn] Base CSV not found at {chains_csv}; creating merged CSV without chain columns.")
                base_df = pd.DataFrame()
            else:
                base_df = pd.read_csv(chains_csv)

            # Gather all interaction type names to create stable columns
            all_itypes: set[str] = set()
            for chain_idx, per_model in get_contacts_all.items():
                for model_idx, payload in per_model.items():
                    contacts = payload.get("contacts", {}) or {}
                    all_itypes.update(contacts.keys())
            all_itypes = sorted(all_itypes)

            # Build rows
            rows = []
            for chain_idx, per_model in get_contacts_all.items():
                for model_idx, payload in per_model.items():
                    scores = payload.get("scores", {}) or {}
                    contacts = payload.get("contacts", {}) or {}
                    files = payload.get("files", {}) or {}
                    row = {
                        "chain_idx": chain_idx,
                        "model_idx": model_idx,
                        "aggregate_score": scores.get("aggregate_score"),
                        "iptm": scores.get("iptm"),
                        "ptm": scores.get("ptm"),
                        "cif_path": files.get("cif"),
                        "contacts_tsv": files.get("contacts_tsv"),
                    }
                    # add each interaction type count; 0 if missing
                    for it in all_itypes:
                        row[f"contact_{it}"] = int(contacts.get(it, 0))
                    rows.append(row)

            merged_df = pd.DataFrame(rows)


            if not base_df.empty and "ID" in base_df.columns:

                def _to_idx(x):
                    x = str(x)
                    return int(x.replace("chain", "")) if x.startswith("chain") and x[len("chain"):].isdigit() else None

                base_df = base_df.copy()
                base_df["chain_idx"] = base_df["ID"].map(_to_idx)
                base_cols = [c for c in base_df.columns if c not in {"chain_idx"}]

                merged_df = merged_df.merge(base_df[["chain_idx"] + base_cols].drop_duplicates("chain_idx"),
                                            on="chain_idx", how="left")

            out_csv = outdir / "contacts_merged.csv"
            merged_df.to_csv(out_csv, index=False)
            print(f"[ok] Wrote merged contacts CSV: {out_csv}")
        except Exception as e:
            print(f"[error] Failed to merge contacts into CSV: {e}")

    print("\n=== Run complete ===")
    print(f"• Output directory: {outdir}")
    print(f"• Logs:            {outdir / 'logs' / 'run.log'}")
    print(f"• Resolved config: {outdir / 'logs' / 'run_config.resolved.yaml'}")
    print("If you need to re-run validation later, just re-launch this driver and select the same outdir.")


def run_tct_3_files() -> None:
    # GBK files
    gbk_items = []
    for type_file in ["Starter (_S)","Elongation (_E)","Termination (_T)"]:
        while True:
            p = input(f"Enter path to {type_file} GenBank (.gbk/.gb) file : ").strip()
            path = Path(p).expanduser().resolve()
            if path.is_file():
                break
            else:
                print(f" Input file not found: {path}. Please try again.")
        assume = False
        gbk_items.append({"path": str(path), "assume_mixed": assume})

    smiles = (DEFAULT_SMILES).expanduser().resolve()
    if not smiles.is_file():
        print(
            f"✖ SMILES file not found: {smiles} please check the github for the correct smiles template and place them in meta folder")
        return

    unique_run = f"run_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    default_dir = WORKSPACE_DIR / "results" / "TCT" / unique_run

    out_dir_in = input(f"\nOutput directory (default: {default_dir}): ").strip().strip('"').strip("'")

    if out_dir_in:
        outdir = (Path(WORKSPACE_DIR / "results" / "TCT" / out_dir_in).expanduser().resolve())
    else:
        outdir = default_dir

    outdir.mkdir(parents=True, exist_ok=True)

    use_paras = ask_bool("Use PARAS for AMP-binding substrate predictions? [default: False]", default=False)

    config = {
        "gbk_files": gbk_items,
        "smiles": str(smiles),
        "outdir": str(outdir),
        "use_paras": use_paras,
        "log_dirname": "logs",
        "effective_config_name": "run_config.resolved.yaml",
    }

    logs_dir = outdir / "logs"
    logs_dir.mkdir(parents=True, exist_ok=True)
    cfg_path = logs_dir / "tct_config.yaml"
    with open(cfg_path, "w", encoding="utf-8") as f:
        yaml.safe_dump(config, f, sort_keys=True)

    print(f"\n[ok] Wrote config to: {cfg_path}")
    print("[info] Running pipeline...")

    tct_pipeline(cfg_path)

    # -------- Post-pipeline guidance --------
    print("\n++ Chains & restraints created ++")
    print("Next step:")
    print("  1) Generate 3D structures for each chain using Chai Discovery with the help colab (or your chosen tool).")
    print("  2) Place each chain’s predictions under:")
    print("       {outdir}/prediction_chain<IDX>/")
    print("     where <IDX> matches the chain number in 'chain<IDX>.fasta'.")
    print("  3) For each prediction folder, include the files:")
    print("       pred.model_idx_0.cif … pred.model_idx_4.cif")
    print("       scores.model_idx_0.npz … scores.model_idx_4.npz")
    print("  4) When ready, press ENTER to validate the layout (or type 'skip' to skip validation).")

    end_program = False
    chain_indices = _find_chain_indices(outdir)
    if not chain_indices:
        print("WARNING: No chain*.fasta files found. Skipping structure validation.")
    else:
        while True:
            ans = input(
                "\nPress ENTER to validate predictions now, or type 'skip' to continue without validation: ").strip().lower()
            if ans == "skip":
                print("[info] Skipping validation on user request.")
                break

            results = _validate_all_predictions(outdir, chain_indices)

            all_missing = all(len(v["present"]) == 0 for v in results.values())
            all_ok = all(len(v["missing"]) == 0 for v in results.values())

            if all_ok:
                print("[ok]  All prediction folders and required files are present.")
                break

            if all_missing:
                print("✖ No prediction files found at all.")
                choice = input("Wait and re-check? (y/n): ").strip().lower()
                if choice == "y":
                    continue
                else:
                    print("[info] Proceeding without predictions.")
                    end_program = True
                    break

            # Partial case
            print("⚠️ Some predictions are missing. Details:")
            for idx, res in results.items():
                if res["missing"]:
                    print(f"  - prediction_chain{idx}/ missing:")
                    for m in res["missing"]:
                        print(f"      • {m}")

            choice = input("Proceed with available predictions? (y to proceed / ENTER to wait): ").strip().lower()
            if choice == "y":
                print("[info] Proceeding with partial predictions.")
                break
            else:
                print("[info] Waiting for missing predictions. Please add them and press ENTER again.")

    # -------- get_contacts(outdir) --------
    get_contacts_all: dict[int, dict] = {}
    if not end_program:
        try:
            print("\n[info] Running contact extraction …")
            for idx in chain_indices:
                pdir = outdir / f"prediction_chain{idx}"
                if not pdir.is_dir():
                    print(f"[warn] Skipping chain {idx}: folder {pdir.name} not found.")
                    continue
                print(f"   → extracting contacts for {pdir.name}")
                result = get_contacts(pdir)  # returns {model_idx: {...}}
                get_contacts_all[idx] = result
            print("[done] Contacts extracted successfully for available chains.")
        except Exception as e:
            print(f"[error] get_contacts failed: {e}")

        # ---------- Merge into CSV from pipeline ----------
        try:
            chains_csv = outdir / "chains.csv"
            if not chains_csv.is_file():
                print(f"[warn] Base CSV not found at {chains_csv}; creating merged CSV without chain columns.")
                base_df = pd.DataFrame()
            else:
                base_df = pd.read_csv(chains_csv)

            # Gather all interaction type names to create stable columns
            all_itypes: set[str] = set()
            for chain_idx, per_model in get_contacts_all.items():
                for model_idx, payload in per_model.items():
                    contacts = payload.get("contacts", {}) or {}
                    all_itypes.update(contacts.keys())
            all_itypes = sorted(all_itypes)

            # Build rows
            rows = []
            for chain_idx, per_model in get_contacts_all.items():
                for model_idx, payload in per_model.items():
                    scores = payload.get("scores", {}) or {}
                    contacts = payload.get("contacts", {}) or {}
                    files = payload.get("files", {}) or {}
                    row = {
                        "chain_idx": chain_idx,
                        "model_idx": model_idx,
                        "aggregate_score": scores.get("aggregate_score"),
                        "iptm": scores.get("iptm"),
                        "ptm": scores.get("ptm"),
                        "cif_path": files.get("cif"),
                        "contacts_tsv": files.get("contacts_tsv"),
                    }
                    # add each interaction type count; 0 if missing
                    for it in all_itypes:
                        row[f"contact_{it}"] = int(contacts.get(it, 0))
                    rows.append(row)

            merged_df = pd.DataFrame(rows)

            if not base_df.empty and "ID" in base_df.columns:
                def _to_idx(x):
                    x = str(x)
                    return int(x.replace("chain", "")) if x.startswith("chain") and x[len("chain"):].isdigit() else None

                base_df = base_df.copy()
                base_df["chain_idx"] = base_df["ID"].map(_to_idx)
                base_cols = [c for c in base_df.columns if c not in {"chain_idx"}]
                merged_df = merged_df.merge(base_df[["chain_idx"] + base_cols].drop_duplicates("chain_idx"),
                                            on="chain_idx", how="left")

            out_csv = outdir / "contacts_merged.csv"
            merged_df.to_csv(out_csv, index=False)
            print(f"[ok] Wrote merged contacts CSV: {out_csv}")
        except Exception as e:
            print(f"[error] Failed to merge contacts into CSV: {e}")

    # Final summary
    print("\n=== Run complete ===")
    print(f"• Output directory: {outdir}")
    print(f"• Logs:            {outdir / 'logs' / 'run.log'}")
    print(f"• Resolved config: {outdir / 'logs' / 'run_config.resolved.yaml'}")
    print("If you need to re-run validation later, just re-launch this driver and select the same outdir.")


def find_gbk_by_suffix(gbk_dir: Path):
    groups = defaultdict(list)

    suffix_re = re.compile(r"_(S|E|T)\.gbk$")

    for ext in ("*.gbk", "*.gb", "*.genbank"):
        for p in gbk_dir.glob(ext):
            m = suffix_re.search(p.name)
            if m:
                groups[m.group(1)].append(p)

    return groups.get("S", []), groups.get("E", []), groups.get("T", [])


def get_combinations(in_folder: Path):
    S, E, T = find_gbk_by_suffix(in_folder)
    print(f"Found: {len(S)} _S files, {len(E)} _E files, {len(T)} _T files in the path {in_folder}")
    return list(product(S, E, T))


def run_intein_schuffling():

    print("The input folder must contain all the GenBank files with suffixes:")
    print("  _S for starter domains")
    print("  _E for elongation domains")
    print("  _T for termination domains")

    # --- Input folder loop ---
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

    # --- SMILES path (with default) ---
    smiles = (DEFAULT_SMILES).expanduser().resolve()
    if not smiles.is_file():
        print(
            f"✖ SMILES file not found: {smiles} please check the github for the correct smiles template and place them in meta folder")
        return

    # --- Output base dir ---
    unique_run = f"run_{datetime.now().strftime('%y%m%d_%H%M')}"  # shorter label
    default_dir = WORKSPACE_DIR / "results" / "TCT" / unique_run
    out_dir_in = input(f"\nOutput directory (default: {default_dir}): ").strip().strip('"').strip("'")
    if out_dir_in:
        outdir = (Path(WORKSPACE_DIR / "results" / "TCT" / out_dir_in).expanduser().resolve())
    else:
        outdir = default_dir
    outdir.mkdir(parents=True, exist_ok=True)

    use_paras = ask_bool("Use PARAS for AMP-binding substrate predictions?", default=False)

    combinations = get_combinations(in_folder)

    rows = []
    merged_frames = []

    for idx, combi in enumerate(tqdm(combinations, desc="Processing Combinations")):
        try:
            temp = {
                "S_Peptide": combi[0].stem,
                "E_Peptide": combi[1].stem,
                "T_Peptide": combi[2].stem,
            }

            gbk_items = [{"path": str(path), "assume_mixed": False} for path in combi]

            out_name = "_".join(p.stem.split("_", 1)[0] for p in combi)
            temp["Folder Name"] = out_name

            new_outdir = outdir / out_name
            new_outdir.mkdir(parents=True, exist_ok=True)

            config = {
                "gbk_files": gbk_items,
                "smiles": str(smiles),
                "outdir": str(new_outdir),
                "use_paras": use_paras,
                "log_dirname": "logs",
                "effective_config_name": "run_config.resolved.yaml",
            }
            logs_dir = new_outdir / "logs"
            logs_dir.mkdir(parents=True, exist_ok=True)
            cfg_path = logs_dir / "tct_config.yaml"
            with open(cfg_path, "w", encoding="utf-8") as f:
                yaml.safe_dump(config, f, sort_keys=True)

            with suppress_output_fd():
                tct_pipeline(cfg_path)

            chains_count = len(list(new_outdir.glob("chain*.fasta")))
            temp["Number of chain created"] = chains_count


            print(f"{idx}) For the combination {temp['S_Peptide']} , {temp['E_Peptide']} and {temp['T_Peptide']} found {temp['Number of chain created']} chains")

            chains_csv = new_outdir / "chains.csv"
            if not chains_csv.is_file():
                print(f"⚠️  chains.csv not found for {out_name}; skipping merge for this combo.")
                temp["Number of chain created"] = 0
                rows.append(temp)
                continue

            temp_df = pd.read_csv(chains_csv)

            temp_df["S_Peptide"] = combi[0].stem
            temp_df["E_Peptide"] = combi[1].stem
            temp_df["T_Peptide"] = combi[2].stem
            temp_df["Folder Name"] = out_name

            rows.append(temp)

            merged_frames.append(temp_df)

        except Exception as e:
            print(f" Error while processing combination as {e}")
            temp = {
                "Folder Name": "_".join(p.stem.split("_", 1)[0] for p in combi),
                "S_Peptide": combi[0].stem,
                "E_Peptide": combi[1].stem,
                "T_Peptide": combi[2].stem,
                "Number of chain created": 0
            }
            rows.append(temp)
            continue

    merged_csv = outdir / "Consolidated.csv"
    if merged_frames:
        merged_df = pd.concat(merged_frames, ignore_index=True)

        # Ensure these columns are first
        first_cols = ["Folder Name", "S_Peptide", "E_Peptide", "T_Peptide"]
        other_cols = [c for c in merged_df.columns if c not in first_cols]
        merged_df = merged_df[first_cols + other_cols]

        merged_df.to_csv(merged_csv, index=False)
    print("\n=== Run complete ===")
    print(f"Processing done all the result present in {outdir}")


def run_tct():
    print("Enter the Choice:")
    print("1. Process single Genebank file")
    print("2. Process Starter , Elongation and Termination Genebank files together")
    print("3. Perform Intein Schuffling for Genebank files in a folder.  [HIGH THROUGHPUT] (Make sure the files are name with correct "
          "suffix)")
    choice = input("Enter 1 - 3: ").strip()
    if choice == "1":
        run_tct_single()
    elif choice == "2":
        run_tct_3_files()
    elif choice == "3":
        run_intein_schuffling()
    else:
        print("Invalid choice. Please enter 1 to 2. Exiting.")


if __name__ == "__main__":
    run_tct()
