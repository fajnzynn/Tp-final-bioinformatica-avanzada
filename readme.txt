# Caracterización de la variación estructural de Pbs2 en hongos

Trabajo final de Bioinformática Avanzada (FCEN-UBA).

## Pregunta

Pbs2 es la MAPKK de la vía HOG (respuesta a estrés osmótico) y además funciona
como proteína andamio: su región N-terminal une a Sho1 y a Ste11. Este trabajo
caracteriza cómo varía Pbs2 entre linajes de hongos, comparando el dominio
kinasa (esperablemente conservado) con la región N-terminal de andamio.

Flujo general:
1. Identificar todas las MAPKK de 14 especies de hongos con un perfil HMM propio.
2. Asignar ortología (cuál de las MAPKK es Pbs2 en cada especie) mediante un
   árbol filogenético que incluye las MAPKK humanas como grupo externo.
3. Comparar los Pbs2 identificados a nivel de secuencia (alineamiento múltiple,
   conservación de dominios y motivos) y de estructura (modelos de AlphaFold DB).

## Dependencias

Probado en Linux (Debian/Ubuntu).

    sudo apt install hmmer mafft iqtree fasttree tm-align python3-venv
    python3 -m venv .venv
    source .venv/bin/activate
    pip install -r requirements.txt

Versiones usadas: HMMER [completar], MAFFT [completar], IQ-TREE [completar].

## Especies y criterio de curación

**Fecha de consulta:** 2026-12-05

Se eligieron 14 especies de hongos que cubren los principales linajes
(Saccharomycotina, Taphrinomycotina, Pezizomycotina y Basidiomycota),
priorizando especies con Pbs2 caracterizado experimentalmente, que sirven
como controles positivos de la asignación de ortología. *H. sapiens* se
incluye como grupo externo para enraizar el árbol de MAPKK.

Para cada especie se usó el proteoma de referencia de UniProt
(`proteome_type:REFERENCE`).

| Especie | Linaje | Cepa | Proteoma |
|---|---|---|---|
| *Saccharomyces cerevisiae* | Saccharomycotina | S288c | UP000002311 |
| *Candida albicans* | Saccharomycotina | SC5314 | UP000000559 |
| *Kluyveromyces lactis* | Saccharomycotina | CBS 2359 | UP000000598 |
| *Yarrowia lipolytica* | Saccharomycotina | CLIB 122 | UP000001300 |
| *Komagataella phaffii* | Saccharomycotina | GS115 | UP000000314 |
| *Schizosaccharomyces pombe* | Taphrinomycotina | 972 | UP000002485 |
| *Aspergillus nidulans* | Pezizomycotina | FGSC A4 | UP000000560 |
| *Neurospora crassa* | Pezizomycotina | 74-OR23-1A | UP000001805 |
| *Magnaporthe oryzae* | Pezizomycotina | 70-15 | UP000009058 |
| *Fusarium graminearum* | Pezizomycotina | PH-1 | UP000070720 |
| *Botrytis cinerea* | Pezizomycotina | B05.10 | UP000001798 |
| *Cryptococcus neoformans* | Basidiomycota | H99 | UP000010091 |
| *Ustilago maydis* | Basidiomycota | — | UP000000561 |
| *Pleurotus ostreatus* | Basidiomycota | — | UP000623687 |
| *Homo sapiens* | grupo externo | — | UP000005640 |

**Curación.** Tres especies tenían más de un proteoma de referencia:
- *S. cerevisiae*: se conservó S288c (cepa de referencia, mayor BUSCO);
  se descartó RM11-1a (UP000008335).
- *C. albicans*: se conservó SC5314 (cepa de referencia, mayor BUSCO);
  se descartó WO-1 (UP000001429).
- *K. phaffii*: se conservó GS115; se descartó CBS 7435 (UP000006853).
  [completar criterio]

**Notas:**
- *S. pombe* tiene BUSCO 81,8 %, bajo para un genoma tan bien anotado.
  Probablemente refleja pérdidas de genes propias del linaje y no un proteoma
  incompleto: BUSCO usa un set de genes de hongos en general.
- Para *H. sapiens* se descargaron solo entradas revisadas (Swiss-Prot,
  `reviewed:true`, 20.414 proteínas) para evitar isoformas y entradas
  redundantes. En los hongos no se aplicó ese filtro porque la mayoría de
  sus proteínas no están revisadas.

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
  
  ## Cómo correrlo

Los scripts se corren en orden desde la carpeta del proyecto, con el entorno activado.

1. `python 00_buscar_proteomas.py`
   Busca el proteoma de referencia de cada especie de `especies.tsv` y genera
   `proteomas_candidatos.tsv`.

2. **Paso manual:** copiar `proteomas_candidatos.tsv` como `proteomas.tsv`,
   borrar las cepas descartadas y completar la columna `filtro`
   (`+AND+reviewed:true` para *H. sapiens*, vacía en el resto).
   Criterio en la sección *Especies y criterio de curación*.

3. `python 01_descarga.py`
   Descarga los proteomas de `proteomas.tsv` en `data/proteomas/`.
   Si un proteoma ya existe, lo saltea.

4. `python 02_semilla.py`
   Descarga las secuencias de `semilla_accesiones.txt` en `semilla.fasta`.
   Criterio de selección en la sección *Semilla del perfil HMM de MAPKK*.

Para verificar las descargas:

    for f in data/proteomas/*.fasta.gz; do echo "$f $(zcat "$f" | grep -c '>')"; done
    grep -c ">" semilla.fasta    # debe dar 23
