import pandas as pd
import os
import subprocess

"""
# El perfil de Pfam se descarga a mano (ver README). Si falta, avisar en vez de fallar raro.
if not os.path.exists("data/pfam/PF00069.hmm"):
    raise SystemExit("Falta data/pfam/PF00069.hmm: descargarlo de InterPro (ver README)")

# Buscar el dominio kinasa en los 14 Pbs2
subprocess.run("hmmsearch --domtblout resultados/pbs2_pkinase.domtbl "
               "data/pfam/PF00069.hmm resultados/pbs2.fasta > /dev/null",
               shell=True, check=True)
""" ### corrido a mano

dominios = {}  # accesión -> {"largo", "inicio", "fin", "fragmentos"}

for linea in open("resultados/pbs2_pkinase.domtbl"):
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

solo_pbs2 = subfamilias[subfamilias["subfamilia"] == "Pbs2"]
pbs2_de = dict(zip(solo_pbs2["especie"], solo_pbs2["accesion"]))   # especie -> accesión
linaje_de = dict(zip(proteomas["especie"], proteomas["linaje"]))   # especie -> linaje

filas = []
for especie in proteomas["especie"]:
    if especie not in pbs2_de:
        continue
    acc = pbs2_de[especie]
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
tabla.to_csv("resultados/regiones_pbs2.tsv", sep="\t", index=False)
print(tabla)
