#!/usr/bin/env python3

import shlex
import subprocess
from datetime import datetime
from pathlib import Path
from typing import Optional, List


def ensure_tool(env_name: str = "paras"):

    try:
        subprocess.run(
            ["conda", "run", "-n", env_name, "paras", "--help"],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL
        )
        print(f"✔ Conda environment '{env_name}' is available and 'paras' works.")
    except subprocess.CalledProcessError:
        raise RuntimeError(
            f"Conda env '{env_name}' exists but 'paras' is not working inside it."
        )
    except FileNotFoundError:
        raise RuntimeError(
            "Conda is not installed or not in PATH. Please install Miniconda/Anaconda."
        )


def ensure_outdir(outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)


def run_cmd(cmd_list: List[str]):
    print("\n> Running:", " ".join(shlex.quote(c) for c in cmd_list))
    try:
        subprocess.run(cmd_list,
                       stdout=subprocess.PIPE,
                       stderr=subprocess.DEVNULL ,
                       check=True)
        print("✔ Done.\n")
    except subprocess.CalledProcessError as e:
        print(f"✖ PARAS failed with return code {e.returncode}.\n")


def default_label(prefix: str) -> str:
    # timestamped label if user leaves -j blank
    return f"{prefix}_{datetime.now().strftime('%Y%m%d_%H%M%S')}"


# Simple type checks
FASTA_EXTS = {".fasta", ".fa", ".faa", ".fna"}
GBK_EXTS = {".gbk", ".gb", ".genbank"}


def is_fasta(p: Path) -> bool:
    return p.suffix.lower() in FASTA_EXTS


def is_gbk(p: Path) -> bool:
    return p.suffix.lower() in GBK_EXTS


# Always run inside this env
CONDA_PREFIX = ["conda", "run", "-n", "paras"]


# -------- Preset builders --------
def preset_standard(inp: Path, outdir: Path, j: Optional[str]) -> List[str]:
    cmd = CONDA_PREFIX + ["paras", "-i", str(inp), "-o", str(outdir)]
    cmd += ["-j", j or default_label("standard")]
    return cmd


def preset_all_substrates(inp: Path, outdir: Path, j: Optional[str]) -> List[str]:
    cmd = CONDA_PREFIX + ["paras", "-i", str(inp), "-o", str(outdir), "-all_substrates"]
    cmd += ["-j", j or default_label("all_substrates")]
    return cmd


def preset_from_gbk(inp: Path, outdir: Path, j: Optional[str]) -> List[str]:
    cmd = CONDA_PREFIX + ["paras", "-i", str(inp), "-f", "gbk", "-o", str(outdir)]
    cmd += ["-j", j or default_label("from_gbk")]
    return cmd


def preset_profile_alignment(inp: Path, outdir: Path, j: Optional[str]) -> List[str]:
    cmd = CONDA_PREFIX + ["paras", "-i", str(inp), "-o", str(outdir), "-p"]
    cmd += ["-j", j or default_label("profile_alignment")]
    return cmd


def preset_topn(inp: Path, outdir: Path, j: Optional[str], n: int = 10) -> List[str]:
    cmd = CONDA_PREFIX + ["paras", "-i", str(inp), "-o", str(outdir), "-n", str(n)]
    cmd += ["-j", j or default_label(f"{n}_predictions")]
    return cmd


def preset_save_files(inp: Path, outdir: Path, j: Optional[str]) -> List[str]:
    cmd = CONDA_PREFIX + [
        "paras", "-i", str(inp), "-o", str(outdir),
        "-save_extended", "-save_domains", "-save_signatures"
    ]
    cmd += ["-j", j or default_label("save_files")]
    return cmd


# -------- Interactive flow --------
def run_paras():
    ensure_tool("paras")
    while True:
        inp_path = input("Path to input file (.fasta/.fa or .gbk/.gb)  (or press ENTER to quit) : ").strip().strip('"').strip("'")
        if not inp_path:  # user pressed enter
            print("Exiting program.")
            return
        inp = Path(inp_path)
        if not inp.exists():
            print(f"Input file not found: {inp} try again")
        else:
            break

    inp_name = inp.stem

    out_dir = input(f"Output folder (will be created if missing) [default: results/PARAS/{inp_name}]: ").strip().strip(
        '"').strip("'")

    outdir = Path("results") / "PARAS" / (out_dir if out_dir else inp_name)

    ensure_outdir(outdir)
    print(f"✔ Output directory created at: {outdir}")

    # Determine input kind
    input_is_fasta = is_fasta(inp)
    input_is_gbk = is_gbk(inp)

    if not (input_is_fasta or input_is_gbk):
        print(
            f"Unsupported input extension '{inp.suffix}'. Use one of FASTA {sorted(FASTA_EXTS)} or GBK {sorted(GBK_EXTS)}.")
        return

    print("\nChoose what to run:")
    print("  1) Standard PARAS run (FASTA)")
    print("  2) PARAS with 252-substrate model (-all_substrates) (FASTA)")
    print("  3) Standard PARAS from .gbk (-f gbk) (GBK)")
    print("  4) Structure-guided feature extraction (-p) (FASTA)")
    print("  5) Report top 10 predictions (-n 10) (FASTA)")
    print("  6) Save extra FASTAs (-save_extended -save_domains -save_signatures) (FASTA)")
    print("  7) RUN ALL presets compatible with the provided input type")
    choice = input("Enter 1-7: ").strip()

    print("\nTip: Leaving the next prompt empty will auto-generate a unique -j label.")
    job_label = input("Optional -j output fine name (leave empty for auto): ").strip()

    cmds: List[List[str]] = []

    # Validation helpers
    def require_fasta() -> bool:
        if not input_is_fasta:
            print("✖ This preset requires a FASTA input (e.g., .fasta/.fa). Please provide a FASTA file.")
            return False
        return True

    def require_gbk() -> bool:
        if not input_is_gbk:
            print("✖ This preset requires a GBK input (e.g., .gbk/.gb). Please provide a GBK file.")
            return False
        return True

    if choice == "1":
        if require_fasta():
            cmds.append(preset_standard(inp, outdir, job_label))
    elif choice == "2":
        if require_fasta():
            cmds.append(preset_all_substrates(inp, outdir, job_label))
    elif choice == "3":
        if require_gbk():
            cmds.append(preset_from_gbk(inp, outdir, job_label))
    elif choice == "4":
        if require_fasta():
            cmds.append(preset_profile_alignment(inp, outdir, job_label))
    elif choice == "5":
        if require_fasta():
            n_str = input("Top-N predictions (default 10): ").strip()
            n = 10
            if n_str.isdigit() and int(n_str) > 0:
                n = int(n_str)
            cmds.append(preset_topn(inp, outdir, job_label, n=n))
    elif choice == "6":
        if require_fasta():
            cmds.append(preset_save_files(inp, outdir, job_label))
    elif choice == "7":
        # Only run the presets compatible with the provided input type
        if input_is_fasta:
            cmds.extend([
                preset_standard(inp, outdir, None),
                preset_all_substrates(inp, outdir, None),
                preset_profile_alignment(inp, outdir, None),
                preset_topn(inp, outdir, None, n=10),
                preset_save_files(inp, outdir, None),
            ])
            print("ℹ Running all FASTA-compatible presets. (GBK preset skipped)")
        elif input_is_gbk:
            cmds.append(preset_from_gbk(inp, outdir, None))
            print("ℹ Running GBK preset only (other presets require FASTA)")
    else:
        print("Invalid choice. Exiting.")
        return

    if not cmds:
        print("No commands to run (likely due to incompatible input type). Exiting.")
        return

    # Execute
    for c in cmds:
        run_cmd(c)

    print("All requested runs finished.")
    print("\nNote: Runs will overwrite previous outputs unless you pass a unique -j label.")


if __name__ == "__main__":
    run_paras()
