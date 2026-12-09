"""
06_analisis_arbol.py
Asigna cada MAPKK a una subfamilia (Pbs2, Ste7, Mkk1/2) a partir del árbol.

Entrada: resultados/arbol_mapkk.treefile, anclas.tsv, proteomas.tsv,
         resultados/mapkk.fasta
Salida:  resultados/subfamilias.tsv (accesion, especie, subfamilia)

Criterio: para cada subfamilia, se enraíza el árbol en un ancla de otra
subfamilia y se toma el clado más grande que contiene a sus anclas sin incluir
anclas de otras subfamilias ni secuencias humanas. Las secuencias que no caen
en ningún clado quedan como "sin_asignar". Si una secuencia cae en dos
subfamilias, el script avisa.

Nota: los valores de soporte no se leen de este script, porque re-enraizar
puede desplazarlos de nodo. Se reportan a partir del árbol original de IQ-TREE.
"""

from Bio import SeqIO
from  Bio import Phylo
import pandas as pd

arbol = Phylo.read("resultados/arbol_mapkk.treefile", "newick")


#----- paso A : diccionario accesión -> hoja ----------

hoja_de = {}

for hoja in arbol.get_terminals():
    acc = hoja.name.split("|")[1]
    hoja_de[acc] = hoja

def accs_de(clado):
    """Conjunto de acesiones de las hojas de un clado."""
    return {h.name.split("|")[1] for h in clado.get_terminals()}


anclas = pd.read_csv("anclas.tsv", sep="\t")
todas_anclas = set(anclas["accesion"])
humanas = {acc for acc, h in hoja_de.items() if h.name.endswith("_HUMAN")}
ajenas = {"P06784", "P10506", "Q99078", "G4NEB8",
          "P32490", "P32491", "Q9Y884", "G4N6Z6"} | humanas   # | es la unión


asignacion = {}

for sf in anclas["subfamilia"].unique():
    propias = list(anclas[anclas["subfamilia"] == sf]["accesion"])
    otras = todas_anclas - set(propias)
    ajenas = otras | humanas

    arbol.root_with_outgroup(hoja_de[sorted(otras)[0]])   # enraizar en un ancla de otra subfamilia
    clado = arbol.common_ancestor([hoja_de[a] for a in propias])

    while True:
        camino = arbol.get_path(clado)
        padre = camino[-2] if len(camino) > 1 else arbol.root
        if accs_de(padre) & ajenas:
            break
        clado = padre
    print(sf, len(accs_de(clado)))

    for acc in accs_de(clado):
        if acc in asignacion:
            print(f"ATENCIÓN: {acc} cae en {asignacion[acc]} y en {sf}")
        asignacion[acc] = sf

# --- tabla final con la especie ---

proteomas = pd.read_csv("proteomas.tsv", sep="\t")
taxid_a_especie = dict(zip(proteomas["Organism Id"], proteomas["especie"]))

filas = []
for registro in SeqIO.parse("resultados/mapkk.fasta", "fasta"):
    acc = registro.id.split("|")[1]
    taxid = int(registro.description.split("OX=")[1].split()[0])
    filas.append({"accesion": acc,
                  "especie": taxid_a_especie[taxid],
                  "subfamilia": asignacion.get(acc, "sin_asignar")})

tabla = pd.DataFrame(filas)
tabla.to_csv("resultados/subfamilias.tsv", sep="\t", index=False)
print(tabla["subfamilia"].value_counts())
