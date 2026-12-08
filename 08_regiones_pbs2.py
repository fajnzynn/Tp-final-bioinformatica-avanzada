import pandas as pd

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

	if acc not in dominios:   # primer pedazo de esta proteina
		dominios[acc] = {"largo": largo, "inicio": ini, "fin": fin, "fragmentos": 1}
	else:
		dominios[acc]["inicio"] = min(dominios[acc]["inicio"], ini)
		dominios[acc]["fin"] = max(dominios[acc]["fin"], fin)
		dominios[acc]["fragmentos"] += 1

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
    # ... calcular n_term, kinasa, c_term y el assert (igual que ahora)
    filas.append({"especie": especie, "linaje": linaje_de[especie], "accesion": acc,
                  "largo": d["largo"], "n_term": n_term, "kinasa": kinasa,
                  "c_term": c_term, "fragmentos": d["fragmentos"]})

tabla = pd.DataFrame(filas)
tabla.to_csv("resultados/regiones_pbs2.tsv", sep="\t", index=False)
print(tabla)
