"""
07_extraer_pbs2.py
Extrae las secuencias completas de los ortólogos de Pbs2.

Entrada: resultados/subfamilias.tsv, resultados/mapkk.fasta
Salida:  resultados/pbs2.fasta (14 secuencias, una por especie de hongo)
"""

from Bio import SeqIO
import pandas as pd
import sys

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")
subfamilias = pd.read_csv("resultados/subfamilias.tsv", sep="\t")

# --- filtro de pandas: la tabla solo con las filas de Pbs2, y de ahí la lista de accesiones ----

seleccion = subfamilias[subfamilias["subfamilia"] == SUBFAMILIA] # va de adentro hacia afuera, subfamilias["subfamilia"] es la columna de familias
accs = list(seleccion["accesion"])
print(len(accs), SUBFAMILIA, "en la tabla")

# --- recorrer el fasta y quedarse con las que están en la lista
registros = []

for registro in SeqIO.parse("resultados/mapkk.fasta", "fasta"):
    acc = registro.id.split("|")[1]
    if acc in accs:
        registros.append(registro)

# --- escribir
SeqIO.write(registros, f"resultados/{TAG}.fasta", "fasta")
print(len(registros), "secuencias escritas")
