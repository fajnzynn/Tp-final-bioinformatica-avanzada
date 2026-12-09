#!/bin/bash
# 05_arbol.sh
# Alinea las MAPKK contra el perfil, conserva solo las columnas del modelo
# y construye el árbol de máxima verosimilitud.
# Entrada: resultados/mapkk.fasta, resultados/mapkk.hmm
# Salida:  resultados/mapkk_core.fasta, resultados/arbol_mapkk.*
set -e

hmmalign --trim --outformat afa -o resultados/mapkk_aln.fasta resultados/mapkk.hmm resultados/mapkk.fasta
python 05_columnas_modelo.py
iqtree2 -s resultados/mapkk_core.fasta -m MFP -B 1000 -T AUTO -seed 12345 \
        --prefix resultados/arbol_mapkk -redo
