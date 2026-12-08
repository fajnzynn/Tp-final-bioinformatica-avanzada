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


tabla = pd.read_csv("resultados/regiones_pbs2.tsv", sep="\t")

# diccionario accesión -> secuencia completa
secuencias = {}
for registro in SeqIO.parse("resultados/pbs2.fasta", "fasta"):
    acc = registro.id.split("|")[1]
    secuencias[acc] = str(registro.seq)

with open("resultados/pbs2_nterm.fasta", "w") as f_n, open("resultados/pbs2_kinasa.fasta", "w") as f_k:
    for i, fila in tabla.iterrows():
        seq = secuencias[fila["accesion"]]
        nombre = fila["especie"].replace(" ", "_")
        n = fila["n_term"]
        k = fila["kinasa"]

        seq_n = seq[:n]
        seq_k = seq[n : n + k]
        assert len(seq_n) == n and len(seq_k) == k, f"cortes mal en {nombre}"

        f_n.write(f">{nombre}\n{seq_n}\n")
        f_k.write(f">{nombre}\n{seq_k}\n")

for region in ["nterm", "kinasa"]:
    subprocess.run(f"mafft --quiet --localpair --maxiterate 1000 "
                   f"resultados/pbs2_{region}.fasta > resultados/pbs2_{region}_aln.fasta",
                   shell=True, check=True)
