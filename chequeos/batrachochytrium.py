"""
chequeos/batrachochytrium.py
Verifica la asignación de subfamilia de las MAPKK de B. dendrobatidis por un
método independiente del árbol: para cada una, la mediana de identidad contra
las Pbs2, Ste7 y Mkk1/2 de las demás especies (alineamiento de las 417
posiciones del perfil).

Correr desde la carpeta principal:  python chequeos/batrachochytrium.py

Entrada: resultados/subfamilias.tsv, resultados/mapkk_core.fasta
Resultado (dic 2026): F4NZC6 se parece más a Pbs2 y F4PAL6 a Ste7. F4P6X1,
ubicada en el borde del clado de Ste7, también se parece más a Ste7 (45,7 %
contra 38-39 % con las otras subfamilias), aunque menos que F4PAL6 (55,9 %).
"""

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
