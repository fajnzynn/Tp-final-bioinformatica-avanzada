"""
12_identidad.py
Identidad entre todos los pares de especies (91 pares) para la kinasa, el
N-terminal y el N-terminal barajado.

Entrada: resultados/pbs2_{kinasa,nterm,nterm_barajado}_aln.fasta, proteomas.tsv
Salida:  resultados/identidad_pbs2.tsv (identidad, posiciones comparadas y si el
         par es del mismo linaje)

Identidad = % de posiciones iguales entre las posiciones sin gap en ninguna de
las dos secuencias.
"""

from Bio import SeqIO
from itertools import combinations
import pandas as pd
import sys

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")

proteomas = pd.read_csv("proteomas.tsv", sep="\t")

regiones = pd.read_csv(f"resultados/regiones_{TAG}.tsv", sep="\t")
linaje_de = dict(zip(regiones["accesion"], regiones["linaje"]))
etiqueta_de = dict(zip(regiones["accesion"], regiones["etiqueta"]))


def identidad(a, b):
    """% de identidad entre dos secuencias alineadas, sobre las posiciones sin gap en ninguna."""
    comparadas = 0
    iguales = 0
    for x, y in zip(a, b):
        if x == "-" or y == "-":
            continue
        comparadas += 1
        if x == y:
            iguales += 1
    if comparadas == 0:              # sin posiciones en común: identidad indefinida
        return float("nan"), 0
    return 100 * iguales / comparadas, comparadas

filas = []
for region in ["kinasa", "nterm", "nterm_barajado"]:
    registros = list(SeqIO.parse(f"resultados/{TAG}_{region}_aln.fasta", "fasta"))
    for r1, r2 in combinations(registros, 2):
        ident, comp = identidad(str(r1.seq), str(r2.seq))
        filas.append({"region": region, "especie_1": etiqueta_de[r1.id], "especie_2": etiqueta_de[r2.id],
                      "identidad": ident, "comparadas": comp,"relacion": "mismo linaje" if linaje_de[r1.id] == linaje_de[r2.id] else "distinto linaje"})

tabla = pd.DataFrame(filas)
sin_solapamiento = tabla["identidad"].isna().sum()
if sin_solapamiento:
    print(f"ATENCIÓN: {sin_solapamiento} pares sin posiciones en común (identidad indefinida)")

tabla.to_csv(f"resultados/identidad_{TAG}.tsv", sep="\t", index=False)
print(len(tabla), "comparaciones")
print(tabla.groupby("region")["identidad"].describe())
nterm = tabla[tabla["region"] == "nterm"]
print(tabla.groupby(["region", "relacion"])["identidad"].median())
