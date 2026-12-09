from Bio import SeqIO

registros = list(SeqIO.parse("resultados/mapkk_aln.fasta", "fasta"))

# 2. índices de las columnas del modelo, según la primer secuencia

primera = str(registros[0].seq)
columnas = []

for i, c in enumerate(primera):
    if c.isupper() or c == "-":
        columnas.append(i)

print(len(columnas), "columnas del modelo")

# 3 y 4. escribir solo esas columnas

with open("resultados/mapkk_core.fasta", "w") as f:
    for registro in registros:
        seq = str(registro.seq)
        nueva = "".join(seq[i] for i in columnas)
        f.write(f">{registro.id}\n{nueva}\n")


