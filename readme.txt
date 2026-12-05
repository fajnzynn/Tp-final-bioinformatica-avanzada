## Semilla del perfil HMM de MAPKK

**Fecha de consulta:** 2026-12-05



**MAPKK de hongos.** Consulta a UniProtKB:

    family:"MAP kinase kinase" AND reviewed:true AND taxonomy_id:4751

Devolvió 35 entradas. Filtrado:
- Se descartaron 16 MAPKKK (STE11, SSK2, SSK22, BCK1, byr2, wis4, win1, mkh1,
  MST11, MCK1, VST11), incluidas porque el texto "MAP kinase kinase" también
  aparece en "MAP kinase kinase kinase subfamily".
- Se descartaron 3 entradas redundantes (misma proteína en otra cepa):
  STE7 de *C. albicans* (C4YLK8, P0CY25; se conservó Q5A6T5, cepa SC5314,
  la misma del proteoma usado) y mkk2 de *A. fumigatus* (B0XPE4; se conservó
  Q4WJJ0, cepa Af293).
- Quedaron 16 MAPKK de las subfamilias Pbs2, Ste7 y Mkk1/2.

**MAPKK humanas.** MAP2K1 a MAP2K7, obtenidas con
`gene_exact:<gen> AND organism_id:9606 AND reviewed:true`.

**Semilla final:** 23 secuencias (`semilla_accesiones.txt`).

**Limitaciones:**
- 11 de las 16 MAPKK de hongos pertenecen a especies incluidas en el análisis,
  por lo que no son controles independientes. La asignación de ortología se
  basa en el árbol filogenético, no en el HMM.
- No hay Pbs2 de basidiomicetes revisados en Swiss-Prot: la única MAPKK de
  Basidiomycota en la semilla es FUZ7 (subfamilia Ste7) de *U. maydis*.