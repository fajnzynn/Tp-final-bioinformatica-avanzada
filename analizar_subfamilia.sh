#!/bin/bash
# analizar_subfamilia.sh
# Corre el análisis por subfamilia (pasos 07 a 15) para la subfamilia indicada.
# Uso: ./analizar_subfamilia.sh Ste7    (sin argumento: Pbs2)
set -e
SF=${1:-Pbs2}

for script in 07_extraer_subfamilia.py 08_regiones.py 09_figura_arquitectura.py \
              10_cortar_regiones.py 11_control_barajado.py 12_identidad.py \
              13_figura_identidad.py 14_alphafold.py 15_figura_plddt.py; do
    echo ">> $script $SF"
    python "$script" "$SF"
done
