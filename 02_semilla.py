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
