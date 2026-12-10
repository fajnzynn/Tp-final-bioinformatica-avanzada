import pandas as pd
from Bio import Phylo
from Bio import SeqIO


# nombre de gen (GN=) de cada secuencia, sacado del encabezado
gen_de = {}
for r in SeqIO.parse("resultados/mapkk.fasta", "fasta"):
    acc = r.id.split("|")[1]
    gen_de[acc] = r.description.split("GN=")[1].split()[0] if "GN=" in r.description else ""

etiquetas = ["LABELS", "SEPARATOR TAB", "DATA"]

subfamilias = pd.read_csv("resultados/subfamilias.tsv", sep="\t")
info = {fila["accesion"]: fila for _, fila in subfamilias.iterrows()}

colores = {"Pbs2": "#ee7fac", "Ste7": "#008a17", "Mkk1/2": "#f2a600", "sin_asignar": "#9c9c9c"}

arbol = Phylo.read("resultados/arbol_mapkk.treefile", "newick")
lineas = ["TREE_COLORS", "SEPARATOR TAB", "DATA"]

for hoja in arbol.get_terminals():
    acc = hoja.name.split("|")[1]
    genero, epiteto = info[acc]["especie"].split()[:2]
    nombre = f"{genero[0]}._{epiteto}_{acc}"        # ej. S._cerevisiae_P08018
    if info[acc]["especie"] == "Homo sapiens":
        visible = gen_de[acc]                    # MAP2K1 ... MAP2K7
    else:
        visible = f"{genero[0]}. {epiteto}"      # S. cerevisiae
    etiquetas.append(f"{nombre}\t{visible}")
    hoja.name = nombre
    sf = info[acc]["subfamilia"]
    lineas.append(f"{nombre}\trange\t{colores[sf]}\t{sf}")

Phylo.write(arbol, "resultados/itol_arbol.nwk", "newick")

with open("resultados/itol_colores.txt", "w") as f:
    f.write("\n".join(lineas) + "\n")

with open("resultados/itol_etiquetas.txt", "w") as f:
    f.write("\n".join(etiquetas) + "\n")
