"""
15_figura_plddt.py
Mapa de pLDDT por residuo de los 14 Pbs2, en las bandas de confianza habituales
(< 50, 50-70, 70-90, > 90), alineado por el inicio del dominio kinasa.

Entrada: resultados/regiones_pbs2.tsv, resultados/plddt_por_residuo.tsv
Salida:  resultados/plddt_pbs2.png
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from matplotlib.colors import ListedColormap, BoundaryNorm
import sys

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")

regiones = pd.read_csv(f"resultados/regiones_{TAG}.tsv", sep="\t")
residuos = pd.read_csv(f"resultados/plddt_por_residuo_{TAG}.tsv", sep="\t")
bandas = ListedColormap(["#cce3fd", "#84b9f3", "#2370cd", "#0e3d7e"])   # de claro a oscuro
bandas.set_bad("white")
norma = BoundaryNorm([0, 50, 70, 90, 100], bandas.N)


# matriz especies x posiciones, vacía (NaN) donde no hay proteína
xmin, xmax = residuos["relativa"].min(), residuos["relativa"].max()
matriz = np.full((len(regiones), xmax - xmin + 1), np.nan)
for i, especie in enumerate(regiones["especie"]):
    filas = residuos[residuos["especie"] == especie]
    matriz[i, (filas["relativa"] - xmin).to_numpy()] = filas["plddt"].to_numpy()

azules = LinearSegmentedColormap.from_list(
    "azules", ["#cce3fd", "#6aabf1", "#257de0", "#1757ac", "#0e3d7e"])
azules.set_bad("white")                          # NaN = sin proteína = blanco

fig, ax = plt.subplots(figsize=(9, 5))
im = ax.imshow(matriz, aspect="auto", cmap=bandas, norm=norma,
               interpolation="none",
               extent=[xmin - 0.5, xmax + 0.5, len(regiones) - 0.5, -0.5])

# bordes de la kinasa: inicio (línea en 0) y fin (marca corta por fila)
ax.axvline(0, color="#333333", linewidth=0.8)
for i, fila in regiones.iterrows():
    ax.vlines(fila["kinasa"] - 0.5, i - 0.4, i + 0.4, color="#333333", linewidth=0.8)
    if pd.notna(fila["ins_desde"]):
        ax.add_patch(Rectangle((fila["ins_desde"] - 0.5, i - 0.4), fila["ins_largo"], 0.8,
                               fill=False, edgecolor="#333333", linestyle="--", linewidth=0.8))

# líneas finas entre linajes
for i in range(1, len(regiones)):
    if regiones["linaje"][i] != regiones["linaje"][i - 1]:
        ax.axhline(i - 0.5, color="#bbbbbb", linewidth=0.8)

ax.set_yticks(range(len(regiones)))
ax.set_yticklabels(regiones["especie"], fontstyle="italic")
ax.set_xlabel("Posición relativa al inicio del dominio kinasa (aa)")
ax.tick_params(axis="y", length=0)
ax.set_title(SUBFAMILIA, loc="left", pad=30, fontweight="bold")

for lado in ["top", "right", "left"]:
    ax.spines[lado].set_visible(False)

barra = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
barra.set_label("pLDDT")
barra.set_ticks([0, 50, 70, 90, 100])
ax.set_xlim(-430, 520)


fig.tight_layout()
fig.savefig(f"resultados/plddt_{TAG}.png", dpi=200, bbox_inches="tight")
