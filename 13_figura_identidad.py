"""
13_figura_identidad.py
Figura de identidad entre pares por región y por relación (mismo o distinto
linaje), con el rango del control barajado como referencia.

Entrada: resultados/identidad_pbs2.tsv
Salida:  resultados/identidad_pbs2.png
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import sys

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")

tabla = pd.read_csv(f"resultados/identidad_{TAG}.tsv", sep="\t")
rng = np.random.default_rng(42)        # azar reproducible para el desplazamiento de los puntos

colores = {"kinasa": "#257de0", "nterm": "#f47230"}
grupos = [("kinasa", "mismo linaje"), ("kinasa", "distinto linaje"),
          ("nterm", "mismo linaje"), ("nterm", "distinto linaje")]
posiciones = [0, 1, 2.5, 3.5]

fig, ax = plt.subplots(figsize=(7, 4.5))

# piso de azar: banda gris (cuartiles del barajado) y su mediana punteada
azar = tabla[tabla["region"] == "nterm_barajado"]["identidad"]
ax.fill_between([1.9, 4.1], azar.quantile(0.25), azar.quantile(0.75), color="#eeeeee", zorder=0)
ax.hlines(azar.median(), 1.9, 4.1, color="#999999", linestyle="--", linewidth=1, zorder=1)
ax.text(4.15, azar.median(), "azar\n(N-term barajado)", va="center", fontsize=8, color="#666666")

etiquetas = []
for pos, (region, relacion) in zip(posiciones, grupos):
    valores = tabla[(tabla["region"] == region) & (tabla["relacion"] == relacion)]["identidad"]
    x = pos + rng.uniform(-0.15, 0.15, len(valores))      # desplazamiento horizontal
    ax.scatter(x, valores, s=14, color=colores[region], alpha=0.8, zorder=3)
    ax.hlines(valores.median(), pos - 0.25, pos + 0.25, color="#333333", linewidth=2, zorder=4)
    etiquetas.append(f"{relacion.replace(' ', chr(10))}\n(n = {len(valores)})")

ax.set_xticks(posiciones)
ax.set_xticklabels(etiquetas, fontsize=9)
for centro, nombre in [(0.5, "Dominio kinasa"), (3.0, "N-terminal")]:
    ax.text(centro, -0.25, nombre, transform=ax.get_xaxis_transform(), ha="center", fontsize=10)

ax.set_ylabel("Identidad entre pares (%)")
ax.set_ylim(0, 100)
ax.set_xlim(-0.6, 4.8)
ax.spines[["top", "right"]].set_visible(False)
ax.set_title(SUBFAMILIA, loc="left", pad=30, fontweight="bold")

fig.tight_layout()
fig.savefig(f"resultados/identidad_{TAG}.png", dpi=200, bbox_inches="tight")
