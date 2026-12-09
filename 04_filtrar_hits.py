"""
04_filtrar_hits.py
Selecciona las MAPKK a partir de la búsqueda con el perfil HMM.

Entrada: resultados/hmmsearch_mapkk.tbl (salida --tblout de hmmsearch)
         excluir.txt (accesiones a descartar, p. ej. isoformas redundantes)
         data/todos_proteomas.fasta
Salida:  resultados/mapkk.fasta (secuencias que pasan el corte)
         resultados/scores_hmmsearch.png (scores ordenados, con el corte marcado)

El corte (SCORE_DE_CORTE) se ubicó en el salto de la distribución de scores,
entre la última MAPKK (381,6 bits) y la primera kinasa que no lo es (275,9 bits).
"""

from Bio import SeqIO
import matplotlib.pyplot as plt

SCORE_DE_CORTE = 300   # bits; ubicado entre el salto 381 y 275 (ver readme)

exclusiones = open("excluir.txt").read().split()
seqs = []
hits = []
todos_scores = []

for linea in open("resultados/hmmsearch_mapkk.tbl"):
    if linea.startswith("#"):    # es un comentario?
        continue            # paso a la siguiente linea
    campos = linea.split()
    acc = campos[0].split("|")[1]
    score = float(campos[5])
    todos_scores.append(score)    # guardo todos los scores para poder comparar luego
    if score >= SCORE_DE_CORTE and acc not in exclusiones:
        hits.append(acc)


for registro in SeqIO.parse("data/todos_proteomas.fasta", "fasta"):
    acc = registro.id.split("|")[1]
    if acc in hits:
        seqs.append(registro)

SeqIO.write(seqs, "resultados/mapkk.fasta", "fasta")


print(len(hits), "hits pasan el corte")
print(len(seqs), "secuencias escritas")


############## gráfico ####################

N_MOSTRAR = 150   # zona a mirar
scores = todos_scores[:N_MOSTRAR]  # tomo un slice,  los primeros 150. como la tabla de HMMER ya viene ordenada, la lista es un ranking
rangos = range(1, len(scores) + 1)
colores = ["#2a6fdb" if s >= SCORE_DE_CORTE else "#b5b5b5" for s in scores]   # 1 color por score de corte
n_sobre_corte = sum(1 for s in todos_scores if s >= SCORE_DE_CORTE)


fig, ax = plt.subplots(figsize=(7, 4))
ax.scatter(rangos, scores, c=colores, s=12)
ax.axhline(SCORE_DE_CORTE, color="#555555", linestyle="--", linewidth=1)
ax.text(len(hits) + 3, 420, f"{n_sobre_corte} hits sobre el corte", fontsize=9, color="#333333")

# etiquetas directas en lugar de leyenda

ax.text(len(hits) + 3, 420, f"MAPKK (n = {len(hits)})", fontsize=9, color="#333333")
ax.text(N_MOSTRAR * 0.6, 250, "otras kinasas", fontsize=9, color="#333333")
ax.text(N_MOSTRAR, SCORE_DE_CORTE + 6, f"corte: {SCORE_DE_CORTE} bits",
        ha="right", fontsize=9, color="#555555")

ax.set_xlabel("Posición en el ranking")
ax.set_ylabel("Score (bits)")
ax.set_title(f"hmmsearch con el perfil de MAPKK (primeros {N_MOSTRAR} de {len(todos_scores)} hits)")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e8e8e8", linewidth=0.5)

fig.tight_layout()
fig.savefig("resultados/scores_hmmsearch.png", dpi=200)
