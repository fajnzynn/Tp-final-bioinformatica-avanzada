"""
19_resumen_comparativo.py
Tabla comparativa entre subfamilias de MAPKK (medianas), a partir de las salidas
de 08, 12 y 14.
Uso: python 19_resumen_comparativo.py

Entrada: resultados/{regiones,identidad,plddt_regiones,segmento_previo}_{tag}.tsv
Salida:  resultados/resumen_comparativo.tsv
El azar es la mediana entre linajes de cada réplica del barajado.
Se informan la mediana de las réplicas, su mínimo y su máximo, y el exceso del N-terminal sobre esa mediana.
"""
import pandas as pd

SUBFAMILIAS = ["Pbs2", "Ste7", "Mkk1/2"]

def mediana_identidad(ide, region, relacion=None):
    sel = ide[ide["region"] == region]
    if relacion:
        sel = sel[sel["relacion"] == relacion]
    return sel["identidad"].median()

def azar_por_replica(ide):
    """Mediana entre linajes de cada réplica del barajado (un valor por réplica)."""
    sel = ide[(ide["region"] == "nterm_barajado") & (ide["relacion"] == "distinto linaje")]
    return sel.groupby("replica")["identidad"].median()

columnas = {}
for sf in SUBFAMILIAS:
    tag = sf.lower().replace("/", "")
    reg = pd.read_csv(f"resultados/regiones_{tag}.tsv", sep="\t")
    ide = pd.read_csv(f"resultados/identidad_{tag}.tsv", sep="\t")
    pl = pd.read_csv(f"resultados/plddt_regiones_{tag}.tsv", sep="\t")
    prev = pd.read_csv(f"resultados/segmento_previo_{tag}.tsv", sep="\t")
    nt = pl[pl["region"] == "nterm"]
    kin = pl[pl["region"] == "kinasa"]
    azar = azar_por_replica(ide)
    nterm_entre = mediana_identidad(ide, "nterm", "distinto linaje")

    columnas[sf] = {
        "Proteínas": len(reg),
        "N-term, largo (aa)": reg["n_term"].median(),
        "N-term, identidad entre linajes (%)": nterm_entre,
        "N-term, identidad dentro del linaje (%)": mediana_identidad(ide, "nterm", "mismo linaje"),
        "Azar entre linajes, mediana (%)": azar.median(),
        "Azar, mínimo (%)": azar.min(),
        "Azar, máximo (%)": azar.max(),
        "N-term, exceso sobre el azar (puntos)": nterm_entre - azar.median(),
        "N-term, pLDDT": nt["plddt_medio"].median(),
        "N-term, fracción < 50": nt["frac_desorden"].median(),
        "Kinasa, identidad entre linajes (%)": mediana_identidad(ide, "kinasa", "distinto linaje"),
        "Kinasa, pLDDT": kin["plddt_medio"].median(),
        "Segmento previo a la kinasa (aa)": prev["segmento_previo"].median(),
    }

tabla = pd.DataFrame(columnas).round(1)
tabla.to_csv("resultados/resumen_comparativo.tsv", sep="\t")
print(tabla.to_string())
