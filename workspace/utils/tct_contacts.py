#!/usr/bin/env python3
from __future__ import annotations

import re
import subprocess
from pathlib import Path
from typing import Optional, Dict, Any, List
from typing import Tuple

import numpy as np
import pandas as pd


def _validate_prediction_folder(folder: Path) -> tuple[list[str], list[str]]:
    present: list[str] = []
    missing: list[str] = []
    for i in range(5):
        cif = folder / f"pred.model_idx_{i}.cif"
        npz = folder / f"scores.model_idx_{i}.npz"
        if cif.is_file():
            present.append(cif.name)
        else:
            missing.append(cif.name)
        if npz.is_file():
            present.append(npz.name)
        else:
            missing.append(npz.name)
    return present, missing


# ----------------------------- Scores helpers -----------------------------

def _extract_scores_for_npz(npz_path: Path) -> Dict[str, Optional[float]]:
    out = {"aggregate_score": None, "iptm": None, "ptm": None}
    try:
        data = np.load(npz_path, allow_pickle=True)

        def _maybe_scalar(k):
            if k not in data:
                return None
            v = data[k]
            try:
                v = float(np.asarray(v).squeeze())
            except Exception:
                v = None
            return v

        iptm = _maybe_scalar("iptm")
        ptm = _maybe_scalar("ptm")
        agg = _maybe_scalar("aggregate_score")

        if agg is None:
            # common alternatives observed in AF-multimer packs
            agg = _maybe_scalar("ranking_confidence") or _maybe_scalar("confidence")

        # compute if still missing and we have iptm/ptm
        if agg is None and (iptm is not None or ptm is not None):
            # use 0.8*iptm + 0.2*ptm if both, else whichever exists
            if iptm is not None and ptm is not None:
                agg = 0.8 * iptm + 0.2 * ptm
            else:
                agg = iptm if iptm is not None else ptm

        out["iptm"] = iptm
        out["ptm"] = ptm
        out["aggregate_score"] = agg
    except Exception:
        pass
    return out


def _collect_all_scores(chain_dir: Path) -> Dict[int, Dict[str, Optional[float]]]:
    result: Dict[int, Dict[str, Optional[float]]] = {}
    for npz in chain_dir.glob("scores.model_idx_*.npz"):
        m = re.search(r"scores\.model_idx_(\d+)\.npz$", npz.name)
        if not m:
            continue
        idx = int(m.group(1))
        result[idx] = _extract_scores_for_npz(npz)
    return result


# ----------------------------- Contacts helpers -----------------------------

def _conda_run(env: str, args: List[str]) -> None:
    cmd = ["conda", "run", "-n", env] + args
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _obabel_cif_to_pdb_add_h(env: str, cif_file: Path, tmp_dir: Path) -> Tuple[Path, Path]:
    no_h = tmp_dir / (cif_file.stem + ".noH.pdb")
    yes_h = tmp_dir / (cif_file.stem + ".H.pdb")

    # 2.1 CIF -> PDB (no H)
    _conda_run(env, ["obabel", "-i", "cif", str(cif_file), "-o", "pdb", "-O", str(no_h)])

    # 2.2 Add hydrogens
    _conda_run(env, ["obabel", str(no_h), "-O", str(yes_h), "-h"])

    return no_h, yes_h


def _run_static_contacts(env: str, pdb_with_h: Path, out_tsv: Path) -> None:
    _conda_run(env, [
        "get_static_contacts.py",
        "--structure", str(pdb_with_h),
        "--output", str(out_tsv),
        "--sele", "chain A",
        "--sele2", "chain B",
        "--itypes", "all",
    ])


def _read_pred_counts(p: Path) -> Optional[Dict[str, int]]:
    try:
        t = pd.read_csv(p, sep="\t", comment="#", header=None)
        t.columns = ["frame", "interaction_type", "atom_1", "atom_2", "atom_3", "atom_4"][:t.shape[1]]
        counts = t["interaction_type"].value_counts().to_dict()
        return counts
    except Exception as e:
        print(e)
        return None


def get_contacts(chain_dir: Path | str, conda_env: str = "getcontacts") -> Dict[int, Dict]:
    chain_dir = Path(chain_dir)
    tmp_dir = chain_dir / ".tmp_getcontacts"
    tmp_dir.mkdir(exist_ok=True)


    try:
        from tqdm.auto import tqdm
    except Exception:
        def tqdm(x, **kwargs):
            return x

    scores_map: Dict[int, Dict[str, Optional[float]]] = _collect_all_scores(chain_dir)
    by_idx: Dict[int, Dict] = dict((k, {"scores": v.copy()}) for k, v in scores_map.items())

    cif_files = list(chain_dir.glob("pred.model_idx_*.cif"))
    cif_map: Dict[int, Path] = {}
    for cif in cif_files:
        m = re.search(r"pred\.model_idx_(\d+)\.cif$", cif.name)
        if not m:
            continue
        idx = int(m.group(1))
        cif_map[idx] = cif
        by_idx.setdefault(idx, {"scores": {"aggregate_score": None, "iptm": None, "ptm": None}})

    for idx, entry in by_idx.items():
        entry.setdefault("scores", {"aggregate_score": None, "iptm": None, "ptm": None})
        if idx in scores_map:
            entry["scores"].update(scores_map[idx])

    for idx, cif_file in tqdm(list(cif_map.items()), desc="Processing CIF files for contacts", unit="file"):
        out_tsv = chain_dir / f"contacts.model_idx_{idx}.tsv"

        try:
            no_h, yes_h = _obabel_cif_to_pdb_add_h(conda_env, cif_file, tmp_dir)
            _run_static_contacts(conda_env, yes_h, out_tsv)
            counts = _read_pred_counts(out_tsv) or {}
        except subprocess.CalledProcessError as e:
            counts = {}
            print(f"[contacts] Failed for idx {idx} with exit code {e.returncode}")
        except Exception as e:
            counts = {}
            print(f"[contacts] Error for idx {idx}: {e}")

        entry = by_idx.setdefault(idx, {})
        entry["contacts"] = counts
        entry.setdefault("files", {})
        entry["files"]["cif"] = str(cif_file)
        entry["files"]["contacts_tsv"] = str(out_tsv)

    try:
        for f in tmp_dir.glob("*"):
            try:
                f.unlink()
            except Exception:
                pass
        tmp_dir.rmdir()
    except Exception:
        pass

    return by_idx


def run_contacts(indir: Path, outfile: Optional[Path] = None) -> None:
    present, missing = _validate_prediction_folder(indir)

    while True:
        if missing:
            print("Some files are missing in the prediction folder:")
            for m in missing:
                print(f"  {m}")
            ans = input(
                "Do you want to proceed with contact calculation for the present files? [y/N] (Default : N): ").strip().lower()
            if ans not in {"y", "yes"}:
                print("[info] Aborting contact extraction.")
                return
        break

    data = get_contacts(indir)

    if not data:
        print("[warn] No predictions found to process.")
        return

    itypes: List[str] = sorted({
        itype
        for payload in data.values()
        for itype in (payload.get("contacts", {}) or {}).keys()
    })

    rows: List[Dict[str, Any]] = []
    for model_idx, payload in sorted(data.items(), key=lambda kv: kv[0]):
        scores = payload.get("scores", {}) or {}
        contacts = payload.get("contacts", {}) or {}
        files = payload.get("files", {}) or {}
        row = {
            "model_idx": model_idx,
            "aggregate_score": scores.get("aggregate_score"),
            "iptm": scores.get("iptm"),
            "ptm": scores.get("ptm"),
            "cif_path": files.get("cif"),
            "contacts_tsv": files.get("contacts_tsv"),
        }
        for it in itypes:
            row[f"contact_{it}"] = int(contacts.get(it, 0))
        # optional summary column
        row["total_contacts"] = sum(int(contacts.get(it, 0)) for it in itypes)
        rows.append(row)

    df = pd.DataFrame(rows)

    out_csv = outfile if outfile else (indir / "contacts_merged.csv")
    out_csv = Path(out_csv)

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)
    print(f"[ok] Wrote contacts CSV: {out_csv}")


if __name__ == "__main__":
    run_contacts()
