import random
import subprocess
from Bio import SeqIO

random.seed(42)    # semilla fija: el barajado sale igual cada vez que lo corrés

with open("resultados/pbs2_nterm_barajado.fasta", "w") as f:
    for registro in SeqIO.parse("resultados/pbs2_nterm.fasta", "fasta"):
        letras = list(str(registro.seq))
        random.shuffle(letras)
        f.write(f">{registro.id}\n{''.join(letras)}\n")

subprocess.run("mafft --quiet --localpair --maxiterate 1000 "
               "resultados/pbs2_nterm_barajado.fasta > resultados/pbs2_nterm_barajado_aln.fasta",
               shell=True, check=True)
