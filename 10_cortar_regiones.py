"""
10_cortar_regiones.py
Separa el N-terminal y el dominio kinasa de cada Pbs2 y alinea cada región con
MAFFT L-INS-i (el mismo método para ambas).

Entrada: resultados/pbs2.fasta, resultados/regiones_pbs2.tsv
Salida:  resultados/pbs2_nterm.fasta, resultados/pbs2_kinasa.fasta
         resultados/pbs2_nterm_aln.fasta, resultados/pbs2_kinasa_aln.fasta
"""

from Bio import SeqIO
import pandas as pd
import subprocess
import sys

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")

tabla = pd.read_csv(f"resultados/regiones_{TAG}.tsv", sep="\t")

# diccionario accesión -> secuencia completa
secuencias = {}
for registro in SeqIO.parse(f"resultados/{TAG}.fasta", "fasta"):
    acc = registro.id.split("|")[1]
    secuencias[acc] = str(registro.seq)

with open(f"resultados/{TAG}_nterm.fasta", "w") as f_n, open(f"resultados/{TAG}_kinasa.fasta", "w") as f_k:
    for i, fila in tabla.iterrows():
        seq = secuencias[fila["accesion"]]
        n = fila["n_term"]
        k = fila["kinasa"]
        seq_n = seq[:n]
        seq_k = seq[n : n + k]
        assert len(seq_n) == n and len(seq_k) == k, f"cortes mal en {fila['accesion']}"
        f_n.write(f">{fila['accesion']}\n{seq_n}\n")
        f_k.write(f">{fila['accesion']}\n{seq_k}\n")

for region in ["nterm", "kinasa"]:
    subprocess.run(f"mafft --quiet --localpair --maxiterate 1000 "
                   f"resultados/{TAG}_{region}.fasta > resultados/{TAG}_{region}_aln.fasta",
                   shell=True, check=True)

n_escritas = sum(1 for _ in SeqIO.parse(f"resultados/{TAG}_kinasa.fasta", "fasta"))
assert n_escritas == len(tabla), f"se escribieron {n_escritas} secuencias en vez de {len(tabla)}"
