"""
18_imagen_estructura.py
Imágenes de los modelos de AlphaFold de Pbs2 de F. graminearum (con inserción)
y S. cerevisiae (sin inserción), superpuestos por el dominio kinasa.
Se corre con PyMOL:  pymol -cq 18_imagen_estructura.py

Entrada: data/alphafold/{I1RWL6,P08018}.cif, resultados/regiones_pbs2.tsv
Salida:  resultados/estructura_fusarium.png, resultados/estructura_scerevisiae.png
"""
import csv
from pymol import cmd

# mismos colores que las figuras; la inserción en rojo
colores = {"nterm":     [0.957, 0.447, 0.188],   # naranja
           "kinasa":    [0.145, 0.490, 0.878],   # azul
           "cterm":     [0.000, 0.722, 0.580],   # aqua
           "insercion": [0.925, 0.275, 0.278]}   # rojo
for nombre, rgb in colores.items():
    cmd.set_color(nombre, rgb)

with open("resultados/regiones_pbs2.tsv") as f:
    regiones = {fila["accesion"]: fila for fila in csv.DictReader(f, delimiter="\t")}

proteinas = [("I1RWL6", "fusarium"), ("P08018", "scerevisiae")]
kinasa_sel = {}

for acc, nombre in proteinas:
    r = regiones[acc]
    ini_k = int(r["n_term"]) + 1
    fin_k = int(r["n_term"]) + int(r["kinasa"])
    kinasa_sel[nombre] = f"{nombre} and resi {ini_k}-{fin_k}"

    cmd.load(f"data/alphafold/{acc}.cif", nombre)
    cmd.hide("everything", nombre)
    cmd.show("cartoon", nombre)
    cmd.hide("cartoon", f"{nombre} and b < 70 and not resi {ini_k}-{fin_k}")

    cmd.color("nterm", f"{nombre} and resi 1-{ini_k - 1}")
    cmd.color("kinasa", kinasa_sel[nombre])
    cmd.color("cterm", f"{nombre} and resi {fin_k + 1}-9999")
    if r["ins_desde"]:                                  # vacío si no hay inserción
        a = ini_k + int(float(r["ins_desde"]))
        b = a + int(float(r["ins_largo"])) - 1
        cmd.color("insercion", f"{nombre} and resi {a}-{b}")

# superposición estructural de las kinasas (mueve S. cerevisiae sobre Fusarium)
res = cmd.super(f"{kinasa_sel['scerevisiae']} and name CA",
                f"{kinasa_sel['fusarium']} and name CA")
print(f"RMSD: {res[0]:.2f} Å sobre {res[1]} carbonos alfa")

cmd.bg_color("white")
cmd.orient(kinasa_sel["fusarium"])
for nombre in ["fusarium", "scerevisiae"]:
    cmd.disable("all")
    cmd.enable(nombre)
    cmd.png(f"resultados/estructura_{nombre}.png", width=1600, height=1200, dpi=300, ray=1)
