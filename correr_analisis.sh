#!/bin/bash
# correr_analisis.sh
# Corre el pipeline completo desde la semilla (los proteomas ya deben estar en data/).
set -e
mkdir -p resultados

python 02_semilla.py
./03_hmm.sh
python 04_filtrar_hits.py
./05_arbol.sh
python 06_analisis_arbol.py
for sf in Pbs2 Ste7 Mkk1/2; do
    ./analizar_subfamilia.sh "$sf"
done
python 16_comparar_perfiles.py
python 17_itol.py
python 19_resumen_comparativo.py
