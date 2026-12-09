"""
00_buscar_proteomas.py
Busca en UniProt el proteoma de referencia de cada especie listada en especies.tsv

Entrada: especies.tsv (columnas: especie, linaje, taxid)
Salida: proteomas_candidatos.tsv, con todos los proteomas de referencia encontrados
    (UPDI, cepa, taxid de la cepa, cantidad de proteinas, BUSCO, especie, linaje)

Si una especie tiene mas de un proteoma de diferencia (por ejemplo, distintas cepas),
el script avisa en pantalla y guarda todos los que hay. La elección final es a mano, 
y pasamos de proteomas_candidatos.tsv a proteomas.tsv, el cual es entrada de  01_descarga.py

"""




import pandas as pd
import requests
import io


df = pd.read_csv("especies.tsv", sep="\t")

resultados = []

for i, fila in df.iterrows():             ### Un solo loop: una vuelta por especie
    taxid = fila["taxid"]         ### Saco el taxid de la fila
    url = f"https://rest.uniprot.org/proteomes/search?query=taxonomy_id:{taxid}+AND+proteome_type:REFERENCE&fields=upid,organism,organism_id,protein_count,busco&format=tsv"
    respuesta = requests.get(url)      ## request a uniprot
    tabla = pd.read_csv(io.StringIO(respuesta.text), sep="\t")     ##paso de texto a dataframe
    tabla["especie"] = fila["especie"]
    tabla["linaje"] = fila["linaje"]
    resultados.append(tabla)

    if len(tabla) > 1:                ### por si hay mas de un proteoma de referencia
        print(f"ojo: {fila['especie']} tiene {len(tabla)} proteomas")

    print(tabla)

final = pd.concat(resultados)      ### guardo los resultados concatenados
final.to_csv("proteomas_candidatos.tsv", sep="\t", index = False)  ##guardar los proteomas candidatos como .tsv
