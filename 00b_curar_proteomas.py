"""
00b_curar_proteomas.py
Arma proteomas.tsv a partir de los candidatos y de las decisiones de curación.

Entrada: especies.tsv, proteomas_candidatos.tsv (salida del 00)
         proteomas_descartados.tsv (UPID, especie y motivo de cada descarte)
         filtros.tsv (filtro extra de descarga por especie)
Salida:  proteomas.tsv (exactamente un proteoma por especie)

Si después de descartar queda alguna especie con más de un proteoma, o alguna
sin ninguno, el script se detiene y dice cuáles: falta tomar una decisión.
"""
import pandas as pd

especies = pd.read_csv("especies.tsv", sep="\t")
candidatos = pd.read_csv("proteomas_candidatos.tsv", sep="\t")
descartados = pd.read_csv("proteomas_descartados.tsv", sep="\t")
filtros = pd.read_csv("filtros.tsv", sep="\t")

# sacar los descartados
curados = candidatos[~candidatos["Proteome Id"].isin(descartados["upid"])].copy()

# chequeo 1: ninguna especie con más de un proteoma
conteo = curados["especie"].value_counts()
repetidas = list(conteo[conteo > 1].index)
if repetidas:
    raise SystemExit(f"Falta decidir: más de un proteoma en {repetidas}")

# chequeo 2: ninguna especie sin proteoma
faltantes = sorted(set(especies["especie"]) - set(curados["especie"]))
if faltantes:
    raise SystemExit(f"Especies sin proteoma (¿taxid mal?): {faltantes}")

# filtro de descarga: vacío salvo lo indicado en filtros.tsv
filtro_de = dict(zip(filtros["especie"], filtros["filtro"]))
curados["filtro"] = curados["especie"].map(filtro_de).fillna("")

curados.to_csv("proteomas.tsv", sep="\t", index=False)
print(curados[["especie", "Proteome Id", "filtro"]].to_string(index=False))
