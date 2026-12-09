"""
08_regiones_pbs2.py
Divide cada Pbs2 en N-terminal, dominio kinasa y C-terminal.

Entrada: resultados/pbs2.fasta, data/pfam/PF00069.hmm (descarga manual, ver README),
         resultados/subfamilias.tsv, proteomas.tsv
Salida:  resultados/pbs2_pkinase.domtbl (hmmsearch --domtblout)
         resultados/regiones_pbs2.tsv (largo de cada región y posición de la inserción)

Se conservan los hits de dominio con E-value < 0,01. Si el dominio aparece en más
de un fragmento, se toma desde el inicio del primero hasta el final del último, y
el hueco entre fragmentos se registra como inserción (ins_desde: relativo al inicio
de la kinasa; ins_largo). Los bordes de la inserción son aproximados.
"""


import pandas as pd
import os
import subprocess
import sys

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")


# El perfil de Pfam se descarga a mano (ver README). Si falta, avisar en vez de fallar raro.
if not os.path.exists("data/pfam/PF00069.hmm"):
    raise SystemExit("Falta data/pfam/PF00069.hmm: descargarlo de InterPro (ver README)")

# Buscar el dominio kinasa en los 14 Pbs2
subprocess.run(f"hmmsearch --domtblout resultados/{TAG}_pkinase.domtbl "
               f"data/pfam/PF00069.hmm resultados/{TAG}.fasta > /dev/null",
               shell=True, check=True)

dominios = {}  # accesión -> {"largo", "inicio", "fin", "fragmentos"}

for linea in open(f"resultados/{TAG}_pkinase.domtbl"):
	if linea.startswith("#"):
		continue
	c = linea.split()
	acc = c[0].split("|")[1]		# awk cuenta las columnas desde 1 y Python desde 0, así que $3 de awk es c[2] en Python, $13 es c[12], y así.
	largo = int(c[2])
	evalue = float(c[12])
	ini = int(c[19])
	fin = int(c[20])

	if evalue >= 0.01:         # descartar los no significativos
		continue

	if acc not in dominios:
        	dominios[acc] = {"largo": largo, "inicio": ini, "fin": fin,
                         "fragmentos": 1, "piezas": [(ini, fin)]}
	else:
		dominios[acc]["inicio"] = min(dominios[acc]["inicio"], ini)
		dominios[acc]["fin"] = max(dominios[acc]["fin"], fin)
		dominios[acc]["fragmentos"] += 1
		dominios[acc]["piezas"].append((ini, fin))

subfamilias = pd.read_csv("resultados/subfamilias.tsv", sep="\t")
proteomas = pd.read_csv("proteomas.tsv", sep="\t")

solo_fs = subfamilias[subfamilias["subfamilia"] == SUBFAMILIA]
acc_de = dict(zip(solo_fs["especie"], solo_fs["accesion"]))   # especie -> accesión
linaje_de = dict(zip(proteomas["especie"], proteomas["linaje"]))   # especie -> linaje

filas = []
for especie in proteomas["especie"]:
    if especie not in acc_de:
        continue
    acc = acc_de[especie]
    d = dominios[acc]

    n_term = d["inicio"] - 1
    kinasa = d["fin"] - d["inicio"] + 1
    c_term = d["largo"] - d["fin"]
    assert n_term + kinasa + c_term == d["largo"], f"las regiones no suman el largo en {acc}"

    piezas = sorted(d["piezas"])
    if len(piezas) == 2:
        ins_desde = piezas[0][1] + 1 - d["inicio"]
        ins_largo = piezas[1][0] - piezas[0][1] - 1
    else:
        ins_desde, ins_largo = None, None

    filas.append({"especie": especie, "linaje": linaje_de[especie], "accesion": acc,
                  "largo": d["largo"], "n_term": n_term, "kinasa": kinasa,
                  "c_term": c_term, "fragmentos": d["fragmentos"],
                  "ins_desde": ins_desde, "ins_largo": ins_largo})

tabla = pd.DataFrame(filas)
tabla.to_csv(f"resultados/regiones_{TAG}.tsv", sep="\t", index=False)
print(tabla)
