"""
11_control_barajado.py
Control de identidad esperada por azar: baraja cada N-terminal (misma composición,
sin orden) y lo alinea con el mismo método que las secuencias reales.

Entrada: resultados/pbs2_nterm.fasta
Salida:  resultados/pbs2_nterm_barajado.fasta, resultados/pbs2_nterm_barajado_aln.fasta

Semilla fija (random.seed(42)) para que el resultado sea reproducible.
"""

import random
import subprocess
from Bio import SeqIO
import sys

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")

random.seed(42)    # semilla fija: el barajado sale igual cada vez que lo corrés

with open(f"resultados/{TAG}_nterm_barajado.fasta", "w") as f:
    for registro in SeqIO.parse(f"resultados/{TAG}_nterm.fasta", "fasta"):
        letras = list(str(registro.seq))
        random.shuffle(letras)
        f.write(f">{registro.id}\n{''.join(letras)}\n")

subprocess.run("mafft --quiet --localpair --maxiterate 1000 "
               f"resultados/{TAG}_nterm_barajado.fasta > resultados/{TAG}_nterm_barajado_aln.fasta",
               shell=True, check=True)
