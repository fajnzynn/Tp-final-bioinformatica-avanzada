"""
01_descarga.py 
Descargar los proteomas de referencia listados en proteomas.tsv desde UniProt.

Entrada: proteomas.tsv (curado a mano a partir de proteomas_candidatos.tsv)
Salida: data/proteomas/{UPID}.fasta.gz, un archivo por especie

Si un proteoma ya fue descargado, lo saltea.
Para sumar especies hay que agregarlas a proteomas.tsv y volver a correr el script

"""
import os
import pandas as pd
import requests

##Leer la tabla de proteomas elegidos
df = pd.read_csv("proteomas.tsv", sep="\t")

## Se rellenan los "nan" de la columna de filtros
df["filtro"] = df["filtro"].fillna("")

## Creo la carpeta de destino 

carpeta_destino = "data/proteomas"
os.makedirs(carpeta_destino, exist_ok=True)

## Una vuelta por especie

for i, fila in df.iterrows():
    upid = fila["Proteome Id"]
    filtro = fila["filtro"]   ### Condición extra de la query
    especie = fila["especie"]

## URL de descarga: todas las proteinas del proteoma, en FASTA comprimido
    url = f"https://rest.uniprot.org/uniprotkb/stream?query=proteome:{upid}{filtro}&format=fasta&compressed=true"
    ruta = f"{carpeta_destino}/{upid}.fasta.gz"
    if os.path.exists(ruta):
        print(f"La especie {especie} ya existía, así que se saltea")
        continue
    respuesta = requests.get(url)
    with open(ruta, "wb") as f:
        f.write(respuesta.content)
    print(f"{especie} descargada")

