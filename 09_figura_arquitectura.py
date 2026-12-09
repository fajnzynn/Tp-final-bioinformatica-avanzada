"""
09_figura_arquitectura.py
Figura de arquitectura de los 14 Pbs2: N-terminal, kinasa y C-terminal,
alineados por el inicio del dominio kinasa, con la inserción marcada.

Entrada: resultados/regiones_pbs2.tsv
Salida:  resultados/arquitectura_pbs2.png
"""

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import sys

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")

plt.rcParams["hatch.linewidth"] = 1.5

tabla = pd.read_csv(f"resultados/regiones_{TAG}.tsv", sep="\t")

colores = {"n": "#f47230", "k": "#257de0", "c": "#00b894"}  #naranja, azul y aqua(?)
y = range(len(tabla))
borde = dict(edgecolor="white", linewidth=1.5)  #separación blanca entre segmentos

fig, ax = plt.subplots(figsize=(8, 5))
ax.barh(y, tabla["n_term"], left=-tabla["n_term"], color=colores["n"], label="N-terminal", **borde)
ax.barh(y, tabla["kinasa"], left=0, color=colores["k"], label="Dominio kinasa", **borde)
ax.barh(y, tabla["c_term"], left=tabla["kinasa"], color=colores["c"], label="C-terminal", **borde)

for i, fila in tabla.iterrows():
    if pd.notna(fila["ins_largo"]):
        ax.barh(i, fila["ins_largo"], left=fila["ins_desde"],
                color="none", hatch="////", edgecolor="white", linewidth=0)

# nombres de especie; asterisco = dominio partido por la inserción
etiquetas = list(tabla["etiqueta"])
ax.set_yticks(list(y))
ax.set_yticklabels(etiquetas, fontstyle="italic")
ax.invert_yaxis()                      # primera especie arriba

# nombres de linaje

for linaje in tabla["linaje"].unique():
    indices = tabla.index[tabla["linaje"] == linaje]
    centro = (indices.min() + indices.max()) / 2
    ax.text(1.01, centro, linaje, transform=ax.get_yaxis_transform(),
            va="center", fontsize=9, color="#555555")
# líneas finas entre linajes
for i in range(1, len(tabla)):
    if tabla["linaje"][i] != tabla["linaje"][i - 1]:
        ax.axhline(i - 0.5, color="#dddddd", linewidth=0.8)

ax.axvline(0, color="#999999", linewidth=0.8)
ax.set_xlabel("Posición relativa al inicio del dominio kinasa (aa)")
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.set_title(SUBFAMILIA, loc="left", pad=30, fontweight="bold")


## chequear si hay una inserción

manejadores, nombres = ax.get_legend_handles_labels()     # 1. crear las listas
if tabla["ins_largo"].notna().any():                       # 2. agregar la inserción si hay
    manejadores.append(Patch(facecolor="#257de0", hatch="////", edgecolor="white"))
    nombres.append("Inserción (aprox.)")
ax.legend(manejadores, nombres, ncol=4, loc="upper center",  # 3. dibujar la leyenda
          bbox_to_anchor=(0.5, 1.08), frameon=False)

## escala del eje x

ax.set_xlim(-430, 520)

fig.tight_layout()
fig.savefig(f"resultados/arquitectura_{TAG}.png", dpi=200, bbox_inches="tight")
