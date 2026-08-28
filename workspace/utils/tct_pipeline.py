#!/usr/bin/env python3
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from rdkit import Chem
from rdkit import rdBase, RDLogger

# third-party
try:
    import yaml  # pip install pyyaml
except Exception:
    yaml = None

try:
    from pydantic import BaseModel, Field, ValidationError, field_validator
except Exception:
    raise SystemExit("ERROR: Please install dependencies: pip install pydantic pyyaml biopython pandas")

import pandas as pd
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature
import subprocess
import os
import numpy as np
import shutil
import logging
import sys


# --------------------------- Pydantic config ---------------------------

class GBKItem(BaseModel):
    path: Path
    assume_mixed: bool = False

    @field_validator("path")
    @classmethod
    def _exists(cls, v: Path) -> Path:
        p = Path(v)
        if not p.is_file():
            raise ValueError(f"GenBank file not found: {v}")
        return p


class PipelineConfig(BaseModel):
    gbk_files: List[GBKItem] = Field(..., description="List of GBK items (path + optional assume_mixed)")
    smiles: Path = Field(..., description="CSV with amino-acid SMILES table")
    outdir: Path = Field(..., description="Output directory")

    use_paras: bool = True
    log_dirname: str = "logs"
    effective_config_name: str = "run_config.resolved.yaml"

    @field_validator("smiles")
    @classmethod
    def _smiles_exists(cls, v: Path) -> Path:
        p = Path(v)
        if not p.is_file():
            raise ValueError(f"smiles not found or not a file: {v}")
        return p

    @field_validator("outdir")
    @classmethod
    def _outdir_is_path(cls, v: Path) -> Path:
        return Path(v).expanduser().resolve()


DEFAULTS = {
    "log_dirname": "logs",
    "effective_config_name": "run_config.resolved.yaml",
    "use_paras": True
}


def load_config_file(path: str | Path) -> dict:
    if not path:
        raise FileNotFoundError("No config path provided.")
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")
    if path.suffix.lower() in {".yaml", ".yml"}:
        if yaml is None:
            raise RuntimeError("YAML config given but pyyaml not installed. Try: pip install pyyaml")
        with open(path, "r", encoding="utf-8") as f:
            return yaml.safe_load(f) or {}
    elif path.suffix.lower() == ".json":
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f) or {}
    else:
        raise ValueError("Unsupported config format. Use .yaml/.yml or .json.")


def build_effective_config(config_path: str | Path) -> PipelineConfig:
    file_cfg = load_config_file(config_path)
    cfg_dict = dict(DEFAULTS)

    # gbk_files (required)
    gbk_items: List[GBKItem] = []
    if "gbk_files" in file_cfg:
        raw = file_cfg["gbk_files"]

        def to_item(x):
            if isinstance(x, dict):
                return GBKItem(**x)
            return GBKItem(path=Path(x))

        if isinstance(raw, list):
            for x in raw:
                gbk_items.append(to_item(x))
        else:
            gbk_items.append(to_item(raw))

    if not gbk_items:
        raise SystemExit("ERROR: No GenBank files provided in config under 'gbk_files'.")

    for key in ("smiles", "outdir", "log_dirname", "effective_config_name", "use_paras"):
        if key in file_cfg and file_cfg[key] is not None:
            cfg_dict[key] = file_cfg[key]

    cfg_dict["gbk_files"] = gbk_items

    try:
        return PipelineConfig(**cfg_dict)
    except ValidationError as e:
        raise SystemExit(f"ERROR: Config validation failed:\n{e}")


def emit_effective_config(cfg: PipelineConfig, runtime: dict) -> None:
    if yaml is None:
        print("WARNING: pyyaml not installed; skipping writing effective config.")
        return
    target_dir = cfg.outdir / cfg.log_dirname
    target_dir.mkdir(parents=True, exist_ok=True)

    data = json.loads(cfg.model_dump_json())
    data["smiles"] = str(cfg.smiles)
    data["outdir"] = str(cfg.outdir)
    data["gbk_files"] = [{"path": str(it.path), "assume_mixed": it.assume_mixed} for it in cfg.gbk_files]
    data["_runtime"] = runtime

    out_path = target_dir / cfg.effective_config_name
    with open(out_path, "w", encoding="utf-8") as f:
        yaml.safe_dump(data, f, sort_keys=True)
    print(f"[ok] wrote effective config to: {out_path}")


# --------------------------- Domain dataclasses ---------------------------

@dataclass
class Module:
    cds: SeqFeature
    asdomains: List[SeqFeature] = field(default_factory=list)
    source_idx: int = -1


@dataclass
class ChainItem:
    T1C: Optional[str] = None
    ligand1: Optional[str] = None
    T2: Optional[str] = None
    ligand2: Optional[str] = None
    source_idx: int = -1


# --------------------------- Helpers ---------------------------

def load_smiles_table(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    must_have = {"Name", "3-letter-code", "L-amino acid SMILES snippet", "D-amino acid SMILES snippet"}
    missing = must_have - set(df.columns)
    if missing:
        raise ValueError(f"SMILES CSV is missing required columns: {missing}")
    df["Name"] = df["Name"].str.lower()
    df["3-letter-code"] = df["3-letter-code"].str.lower()
    return df


def read_features_single(gbk_path: Path, verbose: bool) -> List[SeqFeature]:
    recs = [rec for rec in SeqIO.parse(str(gbk_path), "genbank")]
    if not recs:
        raise ValueError(f"No records found in {gbk_path}")
    feats = recs[0].features
    print(f"[info] {gbk_path} → {len(feats)} features")
    if not verbose:
        return feats

    print(f"[verbose] Listing aSDomains in {gbk_path}:")
    for idx, feat in enumerate(feats):
        if feat.type == "aSDomain":
            dtype = feat.qualifiers.get("aSDomain", ["Unknown"])[0]
            dom_id = feat.qualifiers.get("domain_id", ["NA"])[0]
            pstart = feat.qualifiers.get("protein_start", ["?"])[0]
            pend = feat.qualifiers.get("protein_end", ["?"])[0]
            sub = feat.qualifiers.get("domain_subtypes", ["-"])[0]
            spec = feat.qualifiers.get("specificity", ["-"])[0]
            trans_len = len(feat.qualifiers.get("translation", [""])[0])
            print(f"  - #{idx} type={dtype} id={dom_id} pos={pstart}:{pend} "
                  f"subtype={sub} spec={spec} trans_len={trans_len}")
    return feats


def detect_start_condensation(features: List[SeqFeature]) -> bool:
    for feat in features:
        if feat.type == "aSDomain":
            dtype = feat.qualifiers.get("aSDomain", ["Unknown"])[0]
            return dtype == "Condensation"
    return False


def _domain_type(feat: SeqFeature) -> str:
    return feat.qualifiers.get("aSDomain", ["Unknown"])[0]


def group_modules_for_file(features: List[SeqFeature], source_idx: int, verbose: bool) -> Tuple[
    List[Module], List[Dict[str, str]]]:
    modules: List[Module] = []
    strand_counts = {1: 0, -1: 0}
    current_cds: Optional[SeqFeature] = None
    current_as: List[SeqFeature] = []

    for feat in features:
        if feat.type == "CDS":
            if verbose:
                cds_id = feat.qualifiers.get("locus_tag", feat.qualifiers.get("protein_id", ["?"]))[0] if isinstance(
                    feat.qualifiers.get("protein_id", ["?"]), list) else feat.qualifiers.get("protein_id", "?")
                print(
                    f"[verbose] New CDS -> starting module (src={source_idx}) id={cds_id} strand={feat.location.strand}")
            strand_counts[feat.location.strand] = strand_counts.get(feat.location.strand, 0) + 1
            if current_cds is not None:
                if current_cds.location.strand == -1:
                    current_as.reverse()
                modules.append(Module(cds=current_cds, asdomains=current_as, source_idx=source_idx))
                current_as = []
            current_cds = feat

        elif feat.type == "aSDomain":
            strand_counts[feat.location.strand] = strand_counts.get(feat.location.strand, 0) + 1
            current_as.append(feat)
            if _domain_type(feat) == "AMP-binding":
                lig = feat.qualifiers.get("specificity", ["Unknown:Unknown"])[0].split(":")[-1].strip()
                domain_id = feat.qualifiers.get("domain_id", ["NA"])[0]
                trans = feat.qualifiers.get("translation", [""])[0]
            if verbose:
                dtype = _domain_type(feat)
                dom_id = feat.qualifiers.get("domain_id", ["NA"])[0]
                pstart = feat.qualifiers.get("protein_start", ["?"])[0]
                pend = feat.qualifiers.get("protein_end", ["?"])[0]
                sub = feat.qualifiers.get("domain_subtypes", ["-"])[0]
                spec = feat.qualifiers.get("specificity", ["-"])[0]
                print(
                    f"[verbose]   aSDomain added: type={dtype} id={dom_id} pos={pstart}:{pend} subtype={sub} spec={spec}")

    if current_cds is not None:
        if current_cds.location.strand == -1:
            current_as.reverse()
        modules.append(Module(cds=current_cds, asdomains=current_as, source_idx=source_idx))

    if strand_counts.get(1, 0) < strand_counts.get(-1, 0):
        print("[info] reverse-strand dominant → reversing module order (file scope).")
        modules.reverse()

    modules = [m for m in modules if m.asdomains]
    if verbose:
        for mi, m in enumerate(modules):
            print(f"[verbose] Module #{mi} (src={m.source_idx}) has {len(m.asdomains)} aSDomains")
    return modules


def maybe_fix_mixed_modules(modules: List[Module], assume_mixed: bool) -> None:
    if assume_mixed and modules:
        print("[info] assume-mixed: moving last module to front (file scope).")
        modules.insert(0, modules.pop())


# --------------------------- PARAS integration ---------------------------

def create_fasta_for_domain(dom: SeqFeature, outdir: Path) -> Path:
    domain_id = dom.qualifiers.get("domain_id", ["NA"])[0]
    seq = dom.qualifiers.get("translation", [""])[0]
    fasta_path = outdir / f"{domain_id}.fasta"
    with open(fasta_path, "w", encoding="utf-8") as f:
        f.write(f">{domain_id}\n{seq}\n")
    return fasta_path


def parse_result(result_path: Path, builder: SmilesBuilder) -> str:
    try:
        df = pd.read_csv(result_path, sep="\t")
    except Exception as e:
        print(f"[WARNING] Failed to read PARAS result at {result_path}: {e}")
        return "UNKNOWN"

    needed_sub = ["substrate_1", "substrate_2", "substrate_3"]
    needed_conf = ["confidence_score_1", "confidence_score_2", "confidence_score_3"]
    for c in needed_sub + needed_conf:
        if c not in df.columns:
            print(f"[WARNING] Missing expected column '{c}' in PARAS result. Columns={list(df.columns)}")
            return "UNKNOWN"

    row = df.iloc[0]
    confidences = np.array([row[c] for c in needed_conf], dtype=float)
    idx = int(np.nanargmax(confidences))
    best_name = str(row[needed_sub[idx]]).strip()

    return builder.get_code(best_name)


def run_paras(dom: SeqFeature, builder: SmilesBuilder, outdir: Path, verbose: bool) -> str:
    fasta_file = create_fasta_for_domain(dom, outdir)
    domain_id = dom.qualifiers.get("domain_id", ["NA"])[0]
    paras_outdir = outdir / domain_id
    paras_outdir.mkdir(exist_ok=True)

    cmd = [
        "conda", "run", "-n", "paras", "paras",
        "-i", str(fasta_file),
        "-f", "fasta",
        "-o", str(paras_outdir),
        "-j", "from_fasta",
    ]

    if verbose:
        print(f"[verbose] Running PARAS for domain {domain_id}")

    try:
        result = subprocess.run(
            cmd,
            check=True,
            text=True,
            capture_output=True
        )
        # Forward both streams into run.log
        if result.stdout.strip():
            print(f"[paras:{domain_id}:stdout]\n{result.stdout.strip()}")
        if result.stderr.strip():
            print(f"[paras:{domain_id}:stderr]\n{result.stderr.strip()}")

    except subprocess.CalledProcessError as e:
        print(f"[WARNING] PARAS execution failed for {domain_id} (exit={e.returncode})")
        if e.stdout:
            print(f"[paras:{domain_id}:stdout]\n{e.stdout}")
        if e.stderr:
            print(f"[paras:{domain_id}:stderr]\n{e.stderr}")
        return "Unknown"

    result_file = paras_outdir / "from_fasta_paras_results.txt"
    if not result_file.exists():
        print(f"[WARNING] PARAS output missing for domain {domain_id}")
        return "Unknown"

    return parse_result(result_file, builder)


# --------------------------- Validating Domains ---------------------------
def validate_domains_against_cds(modules: List[Module], builder: SmilesBuilder, paras_outdir: Path, use_paras: bool,
                                 verbose: bool) -> bool:
    any_fail = False
    for mi, mod in enumerate(modules, start=1):
        cds_tr = mod.cds.qualifiers.get("translation", [""])[0]
        for di, dom in enumerate(mod.asdomains):
            if "translation" not in dom.qualifiers:
                continue
            d_tr = dom.qualifiers["translation"][0]
            ps = int(dom.qualifiers.get("protein_start", [0])[0])
            pe = int(dom.qualifiers.get("protein_end", [0])[0])
            cds_slice = cds_tr[ps:pe]
            match = (d_tr == cds_slice)
            if not match:
                print(f"WARNING: module {mi} (src {mod.source_idx}) domain {di} translation mismatch.")
                any_fail = True
            elif verbose:
                dtype = _domain_type(dom)
                print(f"[verbose] module {mi} domain {di} OK (type={dtype}, pos={ps}:{pe}, len={len(d_tr)})")

            if dom.qualifiers.get("aSDomain", [""])[0] == "AMP-binding":
                if use_paras:
                    ligand = run_paras(dom, builder, paras_outdir, verbose)
                    if verbose:
                        spec = dom.qualifiers.get("specificity", ["Unknown:Unknown"])[0]
                        code = spec.split(":")[-1].strip()
                        print(f"[verbose - PARAS]  Domain original ligand {code} predicted ligand {ligand}")
                    dom.qualifiers["specificity"] = [f"Predicted:{ligand}"]
                else:
                    # keep existing specificity (lowercased code) or UNKNOWN
                    spec = dom.qualifiers.get("specificity", ["Unknown:Unknown"])[0]
                    code = spec.split(":")[-1].strip().lower()
                    dom.qualifiers["specificity"] = [f"Predicted:{code}"]
    if any_fail:
        print(" ⚠️ WARNING: Some domain translations did not match CDS windows.")
    else:
        print("[ok] domain translations validated against CDS slices.")
    return any_fail


# --------------------------- Chain building ---------------------------
def _condensation_is_LCL(feat: SeqFeature) -> bool:
    sub = feat.qualifiers.get("domain_subtypes", ["Unknown"])[0]
    if sub in {"Condensation_Dual", "Condensation_DCL"}:
        return False
    if sub in {"Condensation_LCL"}:
        return True
    return True 


def _get_T2_in_same_or_next(modules: List[Module], mod_idx: int, verbose: bool) -> Tuple[Optional[str], Optional[str]]:
    def _find_upstream_amp_binding_across_previous(from_module_idx: int) -> Optional[str]:
        # Start from module immediately before 'from_module_idx' and scan backwards
        for m in range(from_module_idx - 1, -1, -1):
            asds = modules[m].asdomains
            # scan this module from end to start for an AMP-binding
            for k in range(len(asds) - 1, -1, -1):
                if _domain_type(asds[k]) == "AMP-binding":
                    spec = asds[k].qualifiers.get("specificity", ["Unknown:Unknown"])[0]
                    code = spec.split(":")[-1].strip()
                    if verbose:
                        print(f"[verbose]     AMP-binding found in previous module {m}: ligand2={code}")
                    return code
        return None

    if mod_idx + 1 >= len(modules):
        return None, None

    next_mod = modules[mod_idx + 1]
    if verbose:
        print(f"[verbose]   searching next module (index {mod_idx + 1}, src={next_mod.source_idx}) for T2")

    t2_seq = None
    t2_pc_idx = None
    for j, feat in enumerate(next_mod.asdomains):
        if _domain_type(feat) == "PCP":
            t2_seq = feat.qualifiers.get("translation", [""])[0]
            t2_pc_idx = j
            if verbose:
                print(f"[verbose]     found T2 PCP in next module (len={len(t2_seq)}) at asdomain index {j}")
            break

    if t2_seq is None:
        return None, None

    ligand2_code = None
    if t2_pc_idx is not None:
        for k in range(t2_pc_idx - 1, -1, -1):
            cand = next_mod.asdomains[k]
            if _domain_type(cand) == "AMP-binding":
                spec = cand.qualifiers.get("specificity", ["Unknown:Unknown"])[0]
                ligand2_code = spec.split(":")[-1].strip()
                if verbose:
                    print(f"[verbose]     found upstream AMP-binding in next module: ligand2={ligand2_code}")
                break

    if ligand2_code is None:
        if verbose:
            print("[verbose]     no AMP-binding upstream in next module; scanning previous modules...")
        ligand2_code = _find_upstream_amp_binding_across_previous(mod_idx + 1)

    if ligand2_code is None and verbose:
        print("[verbose]     no AMP-binding found across previous modules either")

    return t2_seq, ligand2_code


def go_upstream_for_condensation(modules: List[Module], current_module: int, current_index: int, verbose: bool) -> bool:
    mi = current_module
    while mi < len(modules):
        mod = modules[mi]
        i = current_index if mi == current_module else 0
        while i < len(mod.asdomains):
            feat = mod.asdomains[i]
            if _domain_type(feat) == "Condensation":
                cond_L_flag = _condensation_is_LCL(feat)  # bool
                if verbose:
                    print(f"[verbose]   Condensation found at module {mi}, index {i} → Lflag={cond_L_flag}")
                return cond_L_flag
            i += 1
        mi += 1
    if verbose:
        print("[warning] Condensation domain not found downstream; defaulting Lflag=True")
    return True


def build_condensation_chains(modules: List[Module], verbose: bool) -> List[dict]:
    chains_all_modules: List[List[dict]] = []
    ligand_history: List[Tuple[str, bool]] = []

    for mi, mod in enumerate(modules):
        cds_tr = mod.cds.qualifiers.get("translation", [""])[0]
        chains_this_module: List[dict] = []
        i = 0
        while i < len(mod.asdomains):
            feat = mod.asdomains[i]

            if _domain_type(feat) == "AMP-binding":
                spec = feat.qualifiers.get("specificity", ["Unknown:Unknown"])[0]
                code = spec.split(":")[-1].strip()
                if verbose:
                    print(
                        f"[verbose] Found AMP-binding: {code} (module {mi}, index {i}); scanning downstream for Condensation")
                cond_L_flag = go_upstream_for_condensation(modules, mi, i + 1, verbose)  # always bool after fix
                ligand_history.append((code, cond_L_flag))
                if verbose:
                    print(f"[verbose]   ligand history += ({code}, {cond_L_flag}) → {ligand_history}")

            if _domain_type(feat) != "PCP":
                i += 1
                continue

            if verbose:
                print(
                    f"[verbose] PCP encountered in module {mi} (src={mod.source_idx}), scanning forward for Condensation")

            start_idx = int(feat.qualifiers.get("protein_start", [0])[0])
            end_idx = None
            cond_L_flag = None

            j = i + 1
            while j < len(mod.asdomains):
                nd = mod.asdomains[j]
                nd_type = _domain_type(nd)
                if nd_type == "Condensation":
                    end_idx = int(nd.qualifiers.get("protein_start", [0])[0]) + 450
                    cond_L_flag = _condensation_is_LCL(nd)
                    if verbose:
                        print(f"[verbose]   Condensation found: T1C window {start_idx}:{end_idx}, Lflag={cond_L_flag}")
                    break
                if nd_type == "Thioesterase":
                    if verbose:
                        print("[verbose]   Thioesterase encountered; stopping at current chain boundary")
                    break
                j += 1

            temp_chain: Dict[str, object] = {"source_idx": mod.source_idx}
            if end_idx is not None:
                t1c = cds_tr[start_idx:end_idx]
                temp_chain["T1C"] = t1c
                if verbose:
                    print(f"[verbose]   T1C length={len(t1c)}")

            temp_chain["ligand1"] = list(ligand_history)
            if verbose:
                print(f"[verbose]   ligand1 (history snapshot) = {temp_chain['ligand1']}")

            t2_found = False
            j = i + 1
            while j < len(mod.asdomains):
                nd = mod.asdomains[j]
                nd_type = _domain_type(nd)
                if nd_type == "PCP":
                    temp_chain["T2"] = nd.qualifiers.get("translation", [""])[0]
                    if verbose:
                        print(f"[verbose]   T2 PCP found in same module (len={len(temp_chain['T2'])})")
                    kk = j - 1
                    while kk >= 0:
                        cand = mod.asdomains[kk]
                        if _domain_type(cand) == "AMP-binding":
                            spec = cand.qualifiers.get("specificity", ["Unknown:Unknown"])[0]
                            temp_chain["ligand2"] = spec.split(":")[-1].strip()
                            if verbose:
                                print(f"[verbose]   ligand2 found upstream in same module: {temp_chain['ligand2']}")
                            break
                        kk -= 1
                    chains_this_module.append(temp_chain)
                    t2_found = True
                    break
                if nd_type == "Thioesterase":
                    if verbose:
                        print("[verbose]   Thioesterase before next PCP; closing chain")
                    chains_this_module.append(temp_chain)
                    t2_found = True
                    break
                j += 1

            if not t2_found:
                t2_seq, t2_lig = _get_T2_in_same_or_next(modules, mi, verbose)
                if t2_seq and t2_lig:
                    temp_chain["T2"] = t2_seq
                    temp_chain["ligand2"] = t2_lig
                    chains_this_module.append(temp_chain)
                    if verbose:
                        print(f"[verbose]   T2 taken from next module; ligand2={t2_lig}")

            i += 1

        chains_all_modules.append(chains_this_module)

    cleaned: List[dict] = []
    for module_chains in chains_all_modules:
        for ch in module_chains:
            if set(ch.keys()) >= {"T1C", "ligand1", "T2", "ligand2", "source_idx"}:
                cleaned.append(ch)
                if verbose:
                    print(f"[verbose] Chain ready (src={ch['source_idx']}): "
                          f"T1C_len={len(ch['T1C'])} T2_len={len(ch['T2'])} "
                          f"lig1={ch['ligand1']} lig2={ch['ligand2']}")
    print(f"[info] total condensation complexes found: {len(cleaned)}")
    return cleaned


# --------------------------- SMILES ---------------------------

class SmilesBuilder:
    def __init__(self, smiles_df: pd.DataFrame):
        self.df = smiles_df

    def _code_lookup(self, name: str) -> Optional[dict]:
        name = (name or "").strip().lower()
        rows = self.df[self.df["Name"] == name]
        if rows.empty:
            print(f"WARNING: SMILES not found for name: {name}")
            return None
        return rows.iloc[0].to_dict()

    def _lookup(self, code: str) -> Optional[dict]:
        code = (code or "").strip().lower()
        rows = self.df[self.df["3-letter-code"] == code]
        if rows.empty:
            print(f"WARNING: SMILES not found for code: {code}")
            return None
        return rows.iloc[0].to_dict()

    def get_code(self, name: str) -> str:
        row = self._code_lookup(name)
        if not row:
            return "UNKNOWN"
        return row.get("3-letter-code", "UNKNOWN")

    def get_smiles(self, code_flag: Tuple[str, bool]) -> Tuple[str, bool]:
        code, is_L = code_flag
        row = self._lookup(code)
        if row is None:
            return "UNKNOWN", None
        key = "L-amino acid SMILES snippet" if is_L else "D-amino acid SMILES snippet"
        base = row.get(key, "UNKNOWN")
        pro_case = bool(row.get("proline special case"))
        if pro_case:
            print(f"[info] Proline special case applied for {code}.")
            return base, pro_case
        return base, pro_case

    def construct_t2_smiles(self, code_flag: Tuple[str, bool]) -> Optional[str]:
        try:
            code, is_L = code_flag
            smile, p_case = self.get_smiles(code_flag)
            if smile in {"UNKNOWN", "*UNKNOWN*"}:
                return None
            base = "[O-]P(=O)OCC(C)(C)[C@@H](O)C(=O)NCCC(=O)NCCSC(=O)"
            suffix = "[NH2+](C1)" if p_case else "[NH3+]"
            return f"{base}{smile}{suffix}"
        except Exception as e:
            print(f"ERROR: T2 SMILES error: {e}")
            return None

    def construct_t1_smiles(self, codes: List[Tuple[str, bool]], condensation_flag: bool) -> Optional[str]:
        try:
            if not codes:
                return None
            codes = list(reversed(codes))
            chain = "[O-]P(=O)OCC(C)(C)[C@@H](O)C(=O)NCCC(=O)NCCSC(=O)"

            for code, is_L in codes[:-1]:
                s, p_case = self.get_smiles((code, is_L))
                joiner = "(C1)" if p_case else ""
                chain += f"{s}N{joiner}C(=O)"

            last_code, last_is_L = codes[-1]
            last_s, p_case = self.get_smiles((last_code, last_is_L))

            if condensation_flag:
                chain += f"{last_s}N(C1)C(=O)C" if p_case else f"{last_s}NC(=O)C"
            else:
                chain += f"{last_s}[NH2+](C1)" if p_case else f"{last_s}[NH3+]"

            return chain
        except Exception as e:
            print(f"ERROR: T1 SMILES error: {e}")
            return None


def smiles_to_string(lig1_list: List[Tuple[str, bool]]) -> str:
    return " -> ".join(lig for lig, flag in lig1_list)

def validate_smiles(idx: int, org_smiles_str: str, smiles: str) -> bool:
    logger = logging.getLogger("nrps_final_transform")  # reuse existing logger
    if not isinstance(smiles, str):
        logger.error(f"[Validation] In Chain{str(idx)} :")
        logger.error(f"[Validation] Invalid SMILES CODE : {org_smiles_str}")
        logger.error(f"[Validation] Input is not a string: {smiles!r}")
        return False

    mol = Chem.MolFromSmiles(smiles, sanitize=True)
    if mol is None:
        logger.error(f"[Validation] In Chain{str(idx)} :")
        logger.error(f"[Validation] Invalid SMILES CODE : {org_smiles_str}")
        logger.error(f"[Validation] Invalid SMILES: {smiles}")
        return False

    return True


def attach_smiles(chains: List[dict], builder: SmilesBuilder, start_condensation_map: Dict[int, bool],
                  verbose: bool) -> List[ChainItem]:
    completed: List[ChainItem] = []
    string_completed: List[ChainItem] = []
    for idx, ch in enumerate(chains):
        src = int(ch.get("source_idx", -1))
        start_condensation = bool(start_condensation_map.get(src, False))

        item = ChainItem(source_idx=src)
        sitem = ChainItem(source_idx=src)
        item.T1C = ch.get("T1C")
        sitem.T1C = ("1" if start_condensation else "0") + str(ch.get("T1C"))
        lig1_list: List[Tuple[str, bool]] = ch.get("ligand1", [])
        item.ligand1 = builder.construct_t1_smiles(lig1_list, start_condensation)
        sitem.ligand1 = smiles_to_string(lig1_list)
        print(f"[Validation] Validating SMILES ligand 1 {lig1_list}")
        print(f"[Validation] ", "PASSED" if validate_smiles(idx, str(lig1_list), item.ligand1) else "ERROR")
        item.T2 = ch.get("T2")
        sitem.T2 = ch.get("T2")
        lig2_code = ch.get("ligand2")
        if lig2_code:
            item.ligand2 = builder.construct_t2_smiles((lig2_code, True))  # default L for T2
            sitem.ligand2 = str(lig2_code)
            print(f"[Validation] Validating SMILES ligand 2 {lig2_code}: ",
                  "Passed" if validate_smiles(idx, str(lig2_code), item.ligand2) else "Error")
        if verbose:
            print(f"[verbose] SMILES for chain#{idx} (src={src}): "
                  f"T1_polymer={'<none>' if not item.ligand1 else 'ok'} "
                  f"T2_monomer={'<none>' if not item.ligand2 else 'ok'} "
                  f"(start_condensation={start_condensation})")
        completed.append(item)
        string_completed.append(sitem)
    return completed, string_completed


# --------------------------- create constraints ---------------------------

MOTIF = "FFXXGGXS"


def read_fasta_proteins(path: Path) -> Tuple[Optional[str], Optional[str]]:
    seqs: List[str] = []
    current: List[str] = []
    is_protein = False

    with open(path, "r", encoding="utf-8") as f:
        for raw in f:
            line = raw.rstrip("\n")
            if line.startswith(">"):
                # flush previous
                if current and is_protein:
                    seqs.append("".join(current))
                hdr = line[1:]
                is_protein = hdr.startswith("protein|")
                current = []
            else:
                if line and is_protein:
                    current.append(line.strip())

    if current and is_protein:
        seqs.append("".join(current))

    a = seqs[0].upper() if len(seqs) >= 1 else None
    b = seqs[1].upper() if len(seqs) >= 2 else None
    return a, b


def find_sequence(seq: str, search: str = MOTIF) -> Optional[int]:
    if not seq:
        return None

    seq = seq.upper().strip()
    search = search.upper().strip()

    positions: List[int] = []
    j = 0
    for i, ch in enumerate(seq):
        if search[j] == "X" or search[j] == ch:
            j += 1
            if j == len(search):
                positions.append(i + 1)
                j = 0
        else:
            j = 0

    if len(positions) != 1:
        return None
    return positions[0]


def create_constraint_file(fasta_path: Path, logger_print=print) -> Optional[Path]:
    seqA, seqB = read_fasta_proteins(fasta_path)
    pos_a = find_sequence(seqA) if seqA else None
    pos_b = find_sequence(seqB) if seqB else None

    if pos_a is None or pos_b is None:
        logger_print(f"[warning] constraints: motif '{MOTIF}' not uniquely found "
                     f"(A={pos_a}, B={pos_b}) for {fasta_path.name}; skipping restraints.")
        return None

    out_path = fasta_path.with_suffix(".restraints")
    lines = [
        "chainA,res_idxA,chainB,res_idxB,connection_type,confidence,min_distance_angstrom,max_distance_angstrom,comment,restraint_id",
        f"A,S{pos_a}@OG,C,@P1,covalent,1.0,0.0,0.0,protein-ligand,bond1",
        f"B,S{pos_b}@OG,D,@P1,covalent,1.0,0.0,0.0,protein-ligand,bond2",
    ]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")

    logger_print(f"[info] constraints: wrote {out_path.name} (Ser positions A={pos_a}, B={pos_b})")
    return out_path


# --------------------------- Outputs ---------------------------


def write_chains_fasta(chains: List[ChainItem], outdir: Path, verbose: bool) -> None:
    for idx, ch in enumerate(chains):
        path = outdir / f"chain{idx}.fasta"
        with open(path, "w", encoding="utf-8") as f:
            if ch.T1C:
                f.write(f">protein|XtpS_T1-CE{idx + 1}\n{ch.T1C}\n\n")
            if ch.T2:
                f.write(f">protein|XtpS_T{idx + 1}\n{ch.T2}\n\n")
            if ch.ligand1:
                f.write(">ligand|PPant-ligand1\n" + ch.ligand1 + "\n\n")
            if ch.ligand2:
                f.write(">ligand|PPant-ligand2\n" + ch.ligand2 + "\n\n")
        if verbose:
            print(f"[verbose] wrote chain FASTA: {path}")

        create_constraint_file(path, logger_print=print)


def write_chains_csv(chains: List[ChainItem], outdir: Path, verbose: bool) -> Path:
    rows = []

    for i, ch in enumerate(chains):
        rows.append({
            "ID": f"chain{i}",
            "T1C": ch.T1C or "",
            "T2": ch.T2 or "",
            "L1": ch.ligand1 or "",
            "L2": ch.ligand2 or "",
        })

    df = pd.DataFrame(rows, columns=["ID", "T1C", "T2", "L1", "L2"])
    csv_path = outdir / "chains.csv"
    df.to_csv(csv_path, index=False)

    if verbose:
        print(f"[verbose] wrote chains CSV: {csv_path} (rows={len(df)})")
    return csv_path


# --------------------------- Logging ---------------------------

class _StreamToLogger:
    def __init__(self, logger: logging.Logger, level: int):
        self.logger = logger
        self.level = level
        self._buffer = ""

    def write(self, buf: str):
        for line in buf.splitlines(True):
            self._buffer += line
            if self._buffer.endswith("\n"):
                msg = self._buffer.rstrip("\n")
                if msg:
                    self.logger.log(self.level, msg)
                self._buffer = ""

    def flush(self):
        if self._buffer:
            self.logger.log(self.level, self._buffer)
            self._buffer = ""


def setup_logger(log_dir: Path) -> logging.Logger:
    log_dir.mkdir(parents=True, exist_ok=True)
    log_path = log_dir / "run.log"

    logger = logging.getLogger("nrps_final_transform")
    logger.setLevel(logging.DEBUG)
    logger.handlers.clear()
    logger.propagate = False

    fh = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter(fmt=" %(levelname)-7s | %(message)s"))
    logger.addHandler(fh)

    ch = logging.StreamHandler(sys.__stdout__)
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter("%(message)s"))
    logger.addHandler(ch)

    try:
        rdkit_logger = logging.getLogger("rdkit")
        rdkit_logger.setLevel(logging.ERROR)
        rdkit_logger.handlers.clear()
        rdkit_logger.addHandler(fh)
        rdkit_logger.propagate = False
        rdBase.LogToPythonLogger()
        RDLogger.DisableLog("rdApp.info")
        RDLogger.DisableLog("rdApp.warning")
    except Exception:
        pass

    sys.stdout = _StreamToLogger(logger, logging.INFO)
    sys.stderr = _StreamToLogger(logger, logging.ERROR)
    logger.info(f"[logger] initialized, file={log_path}")
    return logger


# --------------------------- Main ---------------------------
def tct_pipeline(config_path: str | Path) -> None:
    try:
        cfg = build_effective_config(config_path)
        logger = setup_logger(cfg.outdir / cfg.log_dirname)
        verbose = True
        use_paras = cfg.use_paras
        print(f"[info] Using PARAS : {use_paras}")

        print("[start] building config (file only)...")
        print(f"[prep] making output directory: {cfg.outdir}")
        cfg.outdir.mkdir(parents=True, exist_ok=True)

        all_modules: List[Module] = []
        start_condensation_map: Dict[int, bool] = {}
        first_start_condensation: Optional[bool] = None
        paras_outdir = None

        if use_paras:
            paras_outdir = cfg.outdir / "paras_results"
            os.makedirs(paras_outdir, exist_ok=True)

        smiles_df = load_smiles_table(cfg.smiles)
        builder = SmilesBuilder(smiles_df)

        for idx, item in enumerate(cfg.gbk_files):
            feats = read_features_single(item.path, verbose=verbose)
            sc = detect_start_condensation(feats)
            if first_start_condensation is None:
                first_start_condensation = sc
                print(f"[info] start_condensation (from FIRST file {idx} = {item.path}): {first_start_condensation}")
            else:
                print(
                    f"[info] start_condensation (file {idx} = {item.path}) OVERRIDDEN to first-file value: {first_start_condensation}")

            start_condensation_map[idx] = bool(first_start_condensation)
            print(f"[info] start_condensation (file {idx} = {item.path}): {sc}")

            modules = group_modules_for_file(feats, source_idx=idx, verbose=verbose)
            maybe_fix_mixed_modules(modules, item.assume_mixed)

            print(f"[step] validating domains for file {idx}...")
            validate_domains_against_cds(modules, builder, paras_outdir, use_paras=use_paras, verbose=verbose)

            all_modules.extend(modules)

        if use_paras and paras_outdir and paras_outdir.exists() and paras_outdir.is_dir():
            shutil.rmtree(paras_outdir)

        runtime = {
            "per_file_start_condensation": [
                {"index": i, "path": str(cfg.gbk_files[i].path),
                 "start_condensation": bool(start_condensation_map.get(i, False))}
                for i in range(len(cfg.gbk_files))
            ]
        }

        print("[step] building condensation chains (combined)...")
        raw_chains = build_condensation_chains(all_modules, verbose=verbose)

        print("[step] attaching SMILES (per-file start_condensation applied to T1)...")
        completed, string_completed = attach_smiles(raw_chains, builder, start_condensation_map, verbose=verbose)

        print("[step] writing chains CSV...")
        write_chains_csv(string_completed, cfg.outdir, verbose=verbose)

        print("[step] writing FASTA outputs...")
        write_chains_fasta(completed, cfg.outdir, verbose=verbose)

        runtime = {"num_chains": len(completed)}
        emit_effective_config(cfg, runtime)

        print(f"[done] wrote {len(completed)} chain FASTAs to: {cfg.outdir}")

    except FileNotFoundError as e:
        print(f"ERROR: {e}")
    except ValidationError as e:
        print(f"ERROR: Config validation failed:\n{e}")
    except Exception as e:
        print(f"ERROR: {e}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("USAGE: python3 tct_pipeline.py <config.yaml|config.json>")
        sys.exit(1)
    tct_pipeline(sys.argv[1])
