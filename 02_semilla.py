"""
02_semilla.py
Descarga desde UniProt las secuencias de la semilla del perfil HMM de MAPKK.

Entrada: semilla_accesiones.txt (una accesión de UniProt por línea;
         16 MAPKK de hongos + MAP2K1-7 humanas, curadas a mano según el README)
Salida:  semilla.fasta, con todas las secuencias en un solo archivo

Cada accesión debe devolver exactamente una secuencia. Si no, el script avisa
por pantalla y esa accesión no se escribe en el archivo de salida.
"""

import requests

accesiones = open("semilla_accesiones.txt").read().split()


with open("semilla.fasta", "w") as f:
    for acc in accesiones:
        url = f"https://rest.uniprot.org/uniprotkb/stream?query=accession:{acc}&format=fasta"
        respuesta = requests.get(url)
        if respuesta.text.count(">") != 1:
            print(f"falló la accesion {acc}")
        else:
            f.write(respuesta.text)
