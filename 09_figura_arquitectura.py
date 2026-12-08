import pandas as pd
import matplotlib.pyplot as plt

tabla = pd.read_csv("resultados/regiones_pbs2.tsv", sep="\t")

colores = {"n": "#f47230", "k": "#257de0", "c": "#00b894"}  #naranja, azul y aqua(?)
y = range(len(tabla))
borde = dict(edgecolor="white", linewidth=1.5) 	#separación blanca entre segmentos

fig, ax = plt.subplots(figsize=(8, 5))
ax.barh(y, tabla["n_term"], left=-tabla["n_term"], color=colores["n"], label="N-terminal", **borde)
ax.barh(y, tabla["kinasa"], left=0, color=colores["k"], label="Dominio kinasa", **borde)
ax.barh(y, tabla["c_term"], left=tabla["kinasa"], color=colores["c"], label="C-terminal", **borde)

# nombres de especie; asterisco = dominio partido por la inserción
etiquetas = [e + (" *" if f == 2 else "") for e, f in zip(tabla["especie"], tabla["fragmentos"])]
ax.set_yticks(list(y))
ax.set_yticklabels(etiquetas, fontstyle="italic")
ax.invert_yaxis()                      # primera especie arriba

# líneas finas entre linajes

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
ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.08), frameon=False)
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(axis="y", length=0)

fig.tight_layout()
fig.savefig("resultados/arquitectura_pbs2.png", dpi=200, bbox_inches="tight")
