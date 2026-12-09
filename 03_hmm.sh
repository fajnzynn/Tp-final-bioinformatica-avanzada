#!/bin/bash
# 03_hmm.sh
# Construye el perfil HMM de MAPKK a partir de la semilla y busca en todos los proteomas.
# Entrada: semilla.fasta, data/proteomas/*.fasta.gz
# Salida:  resultados/semilla_aln.fasta, resultados/mapkk.hmm,
#          resultados/hmmsearch_mapkk.tbl (tabla de hits)

set -e   # si algún comando falla, el script se detiene

mkdir -p resultados

# Alineamiento de la semilla (L-INS-i: un dominio homólogo con extremos variables)
mafft --quiet --localpair --maxiterate 1000 semilla.fasta > resultados/semilla_aln.fasta

# Perfil HMM
hmmbuild resultados/mapkk.hmm resultados/semilla_aln.fasta

# Búsqueda en todos los proteomas juntos, sin corte de E-value
zcat data/proteomas/*.fasta.gz > data/todos_proteomas.fasta
hmmsearch --tblout resultados/hmmsearch_mapkk.tbl resultados/mapkk.hmm data/todos_proteomas.fasta > resultados/hmmsearch_mapkk.txt
