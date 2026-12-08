"""
16_comparar_perfiles.py
Compara el perfil propio de MAPKK con el perfil genérico Pkinase de Pfam:
busca con Pkinase en los 15 proteomas y grafica, para ambos perfiles, dónde
quedan en el ranking las MAPKK identificadas en el análisis.

Entrada: data/pfam/PF00069.hmm, data/todos_proteomas.fasta,
         resultados/hmmsearch_mapkk.tbl
Salida:  resultados/hmmsearch_pkinase.tbl, resultados/comparacion_perfiles.png
"""

import subprocess
import matplotlib.pyplot as plt

SCORE_DE_CORTE = 300

# búsqueda con el perfil genérico de Pfam, sobre los mismos 15 proteomas
subprocess.run("hmmsearch --tblout resultados/hmmsearch_pkinase.tbl "
               "data/pfam/PF00069.hmm data/todos_proteomas.fasta > /dev/null",
               shell=True, check=True)

def leer_tbl(ruta):
    """Lista de (accesión, score), en el orden de la tabla (de mayor a menor)."""
    hits = []
    for linea in open(ruta):
        if linea.startswith("#"):
            continue
        c = linea.split()
        hits.append((c[0].split("|")[1], float(c[5])))
    return hits

propio = leer_tbl("resultados/hmmsearch_mapkk.tbl")
pfam = leer_tbl("resultados/hmmsearch_pkinase.tbl")
mapkk = {acc for acc, s in propio if s >= SCORE_DE_CORTE}     # las 50 que separó tu perfil

fig, ejes = plt.subplots(1, 2, figsize=(11, 4))
paneles = [(ejes[0], propio, "Perfil propio de MAPKK"),
           (ejes[1], pfam, "Perfil genérico Pfam Pkinase (PF00069)")]

for ax, hits, titulo in paneles:
    rangos_mapkk = [i for i, (acc, s) in enumerate(hits, start=1) if acc in mapkk]
    ultima = max(rangos_mapkk)
    otras_antes = ultima - len(rangos_mapkk)       # no-MAPKK por encima de la última MAPKK
    mostrados = hits[:ultima + 20]

    x_otras = [i for i, (acc, s) in enumerate(mostrados, start=1) if acc not in mapkk]
    y_otras = [s for acc, s in mostrados if acc not in mapkk]
    x_mapkk = [i for i, (acc, s) in enumerate(mostrados, start=1) if acc in mapkk]
    y_mapkk = [s for acc, s in mostrados if acc in mapkk]

    ax.scatter(x_otras, y_otras, s=8, color="#c8c8c8", label="otras kinasas")
    ax.scatter(x_mapkk, y_mapkk, s=10, color="#257de0", label="MAPKK")    # azul encima del gris
    ax.set_title(titulo, fontsize=10)
    ax.set_xlabel("Posición en el ranking")
    ax.set_ylabel("Score (bits)")
    ax.spines[["top", "right"]].set_visible(False)
    print(f"{titulo}: última MAPKK en el puesto {ultima}; {otras_antes} kinasas no-MAPKK por encima")

ejes[0].legend(frameon=False)
fig.tight_layout()
fig.savefig("resultados/comparacion_perfiles.png", dpi=200, bbox_inches="tight")
