"""
07_extraer_pbs2.py
Extrae las secuencias completas de los ortólogos de Pbs2.

Entrada: resultados/subfamilias.tsv, resultados/mapkk.fasta
Salida:  resultados/pbs2.fasta (14 secuencias, una por especie de hongo)
"""

from Bio import SeqIO
import pandas as pd


subfamilias = pd.read_csv("resultados/subfamilias.tsv", sep="\t")

# --- filtro de pandas: la tabla solo con las filas de Pbs2, y de ahí la lista de accesiones ----

pbs2 = subfamilias[subfamilias["subfamilia"] == "Pbs2"] # va de adentro hacia afuera, subfamilias["subfamilia"] es la columna de familias
accs_pbs2 = list(pbs2["accesion"])
print(len(accs_pbs2), "Pbs2 en la tabla")

# --- recorrer el fasta y quedarse con las que están en la lista
registros = []

for registro in SeqIO.parse("resultados/mapkk.fasta", "fasta"):
	acc = registro.id.split("|")[1]
	if acc in accs_pbs2:
		registros.append(registro)

# --- escribir
SeqIO.write(registros, "resultados/pbs2.fasta", "fasta")
print(len(registros), "secuencias escritas")
