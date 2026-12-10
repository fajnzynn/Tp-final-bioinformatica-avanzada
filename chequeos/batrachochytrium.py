from Bio import SeqIO
import pandas as pd

def identidad(a, b):
    comparadas = iguales = 0
    for x, y in zip(a, b):
        if x == "-" or y == "-":
            continue
        comparadas += 1
        iguales += (x == y)
    return 100 * iguales / comparadas if comparadas else float("nan")

sub = pd.read_csv("resultados/subfamilias.tsv", sep="\t")
sf_de = dict(zip(sub["accesion"], sub["subfamilia"]))
esp_de = dict(zip(sub["accesion"], sub["especie"]))
seqs = {r.id.split("|")[1]: str(r.seq) for r in SeqIO.parse("resultados/mapkk_core.fasta", "fasta")}

especie = "Batrachochytrium dendrobatidis"
for acc in sub[sub["especie"] == especie]["accesion"]:
    print(f"{acc} (asignada a {sf_de[acc]})")
    for sf in ["Pbs2", "Ste7", "Mkk1/2"]:
        otros = [a for a in seqs if sf_de.get(a) == sf and esp_de.get(a) != especie]
        valores = pd.Series([identidad(seqs[acc], seqs[o]) for o in otros])
        print(f"    contra {sf}: mediana {valores.median():.1f} %")
