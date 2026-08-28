import subprocess
import tempfile
from pathlib import Path

from Bio import SeqIO, AlignIO


def clustalo_pairwise_identity(fasta1: str, fasta2: str) -> float:

    def pid(a: str, b: str) -> float:
        matches = valid = 0
        for x, y in zip(a, b):
            if x != "-" and y != "-":
                valid += 1
                matches += (x == y)
        return 100.0 * matches / valid if valid else 0.0

    with tempfile.TemporaryDirectory() as tmpd:
        concat = Path(tmpd) / "both.faa"
        msa = Path(tmpd) / "aln.fasta"

        with open(concat, "w") as out:
            for rec in SeqIO.parse(fasta1, "fasta"):
                SeqIO.write(rec, out, "fasta")
            for rec in SeqIO.parse(fasta2, "fasta"):
                SeqIO.write(rec, out, "fasta")

        subprocess.run(
            ["clustalo", "-i", str(concat), "-o", str(msa), "--force", "--threads=4"],
            check=True
        )

        aln = AlignIO.read(str(msa), "fasta")
        recs = list(aln)
        return pid(str(recs[0].seq), str(recs[1].seq))


if __name__ == "__main__":
    score = clustalo_pairwise_identity("A.faa", "B.faa")
    print(f"Pairwise identity: {score:.3f}%")
