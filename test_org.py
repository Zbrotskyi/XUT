from Bio import SeqIO
from workspace.utils.tte_pipeline import qget

for f in ["workspace/data/tte_sample/Sample_1.gb", "NZ_KB913037.1.region029.gbk"]:
    for rec in SeqIO.parse(f, "genbank"):
        org = rec.annotations.get("organism", "")
        source_feats = [feat for feat in rec.features if feat.type == "source"]
        strain = ""
        if source_feats:
            strain = qget(source_feats[0], "strain", "")
        
        print(f"File: {f}")
        print(f"Organism: {org}")
        print(f"Strain: {strain}")
        print(f"Description: {rec.description}")
        print("---")
