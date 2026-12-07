from Bio import SeqIO

buscadas = ["V5INR7", "V5ILY0"]
seqs = {}
registros = []

for registro in SeqIO.parse("data/todos_proteomas.fasta", "fasta"):
    acc = registro.id.split("|")[1]      # "tr|V5INR7|V5INR7_NEUCR" -> "V5INR7"
    if acc in buscadas:
        registros.append(registro)

SeqIO.write(registros, "resultados/neurospora_mek2.fasta", "fasta")
