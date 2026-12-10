"""
12_identidad.py
Identidad entre todos los pares de especies para la kinasa, el N-terminal y el
N-terminal barajado (en el barajado, una fila por par y por réplica).

Uso: python 12_identidad.py [Subfamilia]   (por defecto Pbs2)

Entrada: resultados/{tag}_{kinasa,nterm}_aln.fasta
         resultados/{tag}_nterm_barajado_r*_aln.fasta  (réplicas del 11)
         resultados/regiones_{tag}.tsv
Salida:  resultados/identidad_{tag}.tsv (región, réplica, identidad, posiciones
         comparadas y si el par es del mismo linaje)

Identidad = % de posiciones iguales entre las posiciones sin gap en ninguna de
las dos secuencias. El nivel de azar es la mediana entre linajes de cada réplica
del barajado; se informa la mediana de esas réplicas y su rango.
"""

from glob import glob
from itertools import combinations
import sys

import pandas as pd
from Bio import SeqIO

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")
MIN_COMPARADAS = 30 # Número minimo de posiciones de secuencia comparadas para considerar el alineamiento. Hay especies que no tienen casi N-terminal,
                    #y añadirlas al analisis n oes representativo

regiones = pd.read_csv(f"resultados/regiones_{TAG}.tsv", sep="\t")
linaje_de = dict(zip(regiones["accesion"], regiones["linaje"]))
etiqueta_de = dict(zip(regiones["accesion"], regiones["etiqueta"]))

# Alineamientos a comparar: (región, réplica, ruta)
alineamientos = [("kinasa", None, f"resultados/{TAG}_kinasa_aln.fasta"),
                 ("nterm",  None, f"resultados/{TAG}_nterm_aln.fasta")]

rutas_barajado = sorted(glob(f"resultados/{TAG}_nterm_barajado_r*_aln.fasta"))
assert rutas_barajado, f"Faltan los archivos de {TAG} barajado en resultados/ (correr el 11)"

for ruta in rutas_barajado:
    replica = int(ruta.split("_r")[-1].split("_")[0])    # ..._r7_aln.fasta -> 7
    alineamientos.append(("nterm_barajado", replica, ruta))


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
    if comparadas < MIN_COMPARADAS:    # muy pocas posiciones: identidad indefinida
        return float("nan"), comparadas
    return 100 * iguales / comparadas, comparadas


filas = []
for region, replica, ruta in alineamientos:
    registros = list(SeqIO.parse(ruta, "fasta"))
    for r1, r2 in combinations(registros, 2):
        ident, comp = identidad(str(r1.seq), str(r2.seq))
        mismo = linaje_de[r1.id] == linaje_de[r2.id]
        filas.append({"region": region,
                      "replica": replica,
                      "especie_1": etiqueta_de[r1.id],
                      "especie_2": etiqueta_de[r2.id],
                      "identidad": ident,
                      "comparadas": comp,
                      "relacion": "mismo linaje" if mismo else "distinto linaje"})

tabla = pd.DataFrame(filas)
tabla["replica"] = tabla["replica"].astype("Int64")    # entero que admite vacíos (regiones reales)

# Chequeo: cada réplica tiene que comparar los mismos pares que el N-terminal real
pares_nterm = (tabla["region"] == "nterm").sum()
pares_por_replica = tabla[tabla["region"] == "nterm_barajado"].groupby("replica").size()
assert (pares_por_replica == pares_nterm).all(), \
    "Alguna réplica del barajado no tiene las mismas secuencias que el N-terminal"

indefinidos = tabla["identidad"].isna().sum()

if indefinidos:
    print(f"ATENCIÓN: {indefinidos} pares con menos de {MIN_COMPARADAS} posiciones comparadas (identidad indefinida)")

tabla.to_csv(f"resultados/identidad_{TAG}.tsv", sep="\t", index=False)
print(len(tabla), "comparaciones")
print(tabla.groupby(["region", "relacion"])["identidad"].median().round(1))

# Nivel de azar: mediana entre linajes de cada réplica, y su rango
barajado = tabla[(tabla["region"] == "nterm_barajado") & (tabla["relacion"] == "distinto linaje")]
por_replica = barajado.groupby("replica")["identidad"].median()
print("\nBarajado entre linajes, mediana por réplica:")
print(por_replica.round(1).to_string())
print(f"Azar {SUBFAMILIA}: {por_replica.median():.1f} % "
      f"(rango {por_replica.min():.1f}–{por_replica.max():.1f}, {len(por_replica)} réplicas)")
