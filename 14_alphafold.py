"""
14_alphafold.py
Descarga los modelos de AlphaFold DB de los 14 Pbs2 y resume el pLDDT por región.

Entrada: resultados/regiones_pbs2.tsv, resultados/pbs2.fasta
Salida:  data/alphafold/{accesion}.cif (modelos)
         resultados/plddt_regiones.tsv (pLDDT medio y fracción < 50 por región)
         resultados/plddt_por_residuo.tsv (pLDDT de cada residuo)

Solo se usa un modelo si su secuencia es idéntica a la nuestra. El pLDDT se lee
del carbono alfa de cada residuo (columna B-factor del archivo).
"""
import os
import requests
import pandas as pd
from Bio import SeqIO
from Bio.PDB import MMCIFParser
import sys

SUBFAMILIA = sys.argv[1] if len(sys.argv) > 1 else "Pbs2"
TAG = SUBFAMILIA.lower().replace("/", "")

regiones = pd.read_csv(f"resultados/regiones_{TAG}.tsv", sep="\t")
secuencias = {r.id.split("|")[1]: str(r.seq) for r in SeqIO.parse(f"resultados/{TAG}.fasta", "fasta")}
os.makedirs("data/alphafold", exist_ok=True)

for i, fila in regiones.iterrows():
    acc = fila["accesion"]
    ruta = f"data/alphafold/{acc}.cif"
    if os.path.exists(ruta):
        print(f"{acc}: ya estaba")
        continue

    respuesta = requests.get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    if respuesta.status_code != 200:
        print(f"{acc}: SIN MODELO en AlphaFold DB (código {respuesta.status_code})")
        continue

    info = respuesta.json()[0]
    if info["sequence"] != secuencias[acc]:
        print(f"{acc}: la secuencia del modelo NO coincide con la nuestra, se saltea")
        continue

    with open(ruta, "wb") as f:
        f.write(requests.get(info["cifUrl"]).content)
    print(f"{acc}: descargado")


parser = MMCIFParser(QUIET=True)     # QUIET: no larga salidas
resumen = []
por_residuo = []

for i, fila in regiones.iterrows():
    acc = fila["accesion"]
    estructura = parser.get_structure(acc, f"data/alphafold/{acc}.cif")
    plddt = [res["CA"].get_bfactor() for res in estructura[0].get_residues()]
    assert len(plddt) == fila["largo"], f"largo del modelo distinto en {acc}"

    n, k = fila["n_term"], fila["kinasa"]
    tramos = {"nterm": plddt[:n], "kinasa": plddt[n:n + k], "cterm": plddt[n + k:]}

    if pd.notna(fila["ins_desde"]):                     # solo Pezizomycotina
        a = n + int(fila["ins_desde"])
        tramos["insercion"] = plddt[a:a + int(fila["ins_largo"])]

    for region, valores in tramos.items():
        if len(valores) == 0:       # región vacía (ej. sin C-terminal): no hay nada que promediar
            continue
        resumen.append({"especie": fila["especie"], "etiqueta": fila["etiqueta"], "accesion": acc,
                        "region": region,"plddt_medio": sum(valores) / len(valores),
                        "frac_desorden": sum(v < 50 for v in valores) / len(valores)})

    for pos, v in enumerate(plddt, start=1):
        por_residuo.append({"especie": fila["especie"], "accesion": acc, "posicion": pos,
                            "relativa": pos - (n + 1), "plddt": v})

pd.DataFrame(resumen).to_csv(f"resultados/plddt_regiones_{TAG}.tsv", sep="\t", index=False)
pd.DataFrame(por_residuo).to_csv(f"resultados/plddt_por_residuo_{TAG}.tsv", sep="\t", index=False)
print(pd.DataFrame(resumen).groupby("region")[["plddt_medio", "frac_desorden"]].median())
