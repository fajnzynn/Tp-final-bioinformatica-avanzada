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

## Resultados principales

- Se identificaron las MAPKK de 14 hongos con un perfil HMM propio y se asignaron
  a sus tres subfamilias (Pbs2, Ste7, Mkk1/2) con un árbol filogenético. El perfil
  propio separa las 49 MAPKK del resto de las kinasas; el perfil genérico de Pfam
  no lo logra. *Y. lipolytica* no tiene ortólogo de Ste7 en su proteoma.
- Las tres subfamilias comparten una arquitectura: un dominio kinasa plegado y
  conservado, y un N-terminal predicho como desordenado cuya secuencia, entre
  linajes, queda cerca del nivel del azar.
- Pbs2 y Mkk1/2 tienen un segmento plegado inmediatamente antes de la kinasa
  (~20 aa), ausente en Ste7.
- Pbs2 se distingue por el N-terminal más largo (mediana ~290 aa, contra ~215 en
  Mkk1/2 y ~110 en Ste7) y por la kinasa más conservada entre linajes.
- Las novedades propias de cada linaje (inserciones y extensiones) son siempre
  regiones predichas como desordenadas, agregadas a un núcleo plegado conservado.


## Perspectivas

- Evaluar la conservación del motivo de unión a Sho1 en el N-terminal.
- Delimitar con precisión la inserción de Pezizomycotina mediante alineamiento.
- Buscar el gen de Ste7 en el genoma de *Y. lipolytica* (tblastn).
- Repetir el control barajado con varias réplicas.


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

5. `./03_hmm.sh`
   Alinea la semilla, construye el perfil HMM y busca en todos los proteomas.
   Genera `resultados/hmmsearch_mapkk.tbl`.

6. `python 04_filtrar_hits.py`
   Aplica el corte de score, quita las accesiones de `excluir.txt`, escribe
   `resultados/mapkk.fasta` y genera el gráfico `resultados/scores_hmmsearch.png`.

**Pipeline completo** (con los proteomas ya descargados y curados, pasos 1-3):

    ./correr_todo.sh

Regenera todos los resultados desde la semilla. Todos los pasos con azar usan
semilla fija (barajado: 42; IQ-TREE: 12345), así que dos corridas dan resultados
idénticos.

**Análisis por subfamilia** (pasos 07 a 15):

    ./analizar_subfamilia.sh Pbs2      # también: Ste7, Mkk1/2

Cada script del 07 al 15 acepta la subfamilia como argumento (por defecto, Pbs2)
y escribe sus salidas con el nombre de la subfamilia (`regiones_pbs2.tsv`,
`regiones_ste7.tsv`, ...). Para analizar otra subfamilia del árbol, alcanza con
pasarla como argumento.

16. `python 13_figura_identidad.py`
    Genera `resultados/identidad_pbs2.png`.

17. `python 14_alphafold.py`
    Descarga los modelos de AlphaFold DB y calcula el pLDDT por región.

18. `python 15_figura_plddt.py`
    Genera `resultados/plddt_pbs2.png`.

19. `python 16_comparar_perfiles.py`
    Compara el perfil propio con el perfil Pkinase de Pfam.
    Genera `resultados/comparacion_perfiles.png`.

20. `python 17_itol.py`
    Genera `resultados/itol_arbol.nwk`, `itol_colores.txt` e `itol_etiquetas.txt`.
    **Paso manual:** subir el árbol a iTOL (itol.embl.de), arrastrar los dos
    archivos de anotación, elegir el modo "Unrooted" y exportar la imagen.

21. `pymol -cq 18_imagen_estructura.py`
    Imágenes de los modelos de Pbs2 de *F. graminearum* y *S. cerevisiae*
    superpuestos por la kinasa: `resultados/estructura_*.png`.

Para verificar las descargas:

	for f in data/proteomas/*.fasta.gz; do echo "$f $(zcat "$f" | grep -c '>')"; done
	grep -c ">" semilla.fasta    # debe dar 23
	grep -c ">" resultados/mapkk.fasta    # debe dar 49
	grep -c ">" resultados/pbs2.fasta # debe dar 14

## Identificación de MAPKK

**Perfil HMM.** La semilla (23 secuencias) se alineó con MAFFT L-INS-i
(`--localpair --maxiterate 1000`), una estrategia adecuada para secuencias que
comparten un dominio homólogo flanqueado por regiones no alineables. Con
`hmmbuild` (HMMER 3.4) se construyó el perfil `mapkk.hmm`: de 1116 columnas del
alineamiento, 417 quedaron como posiciones del modelo. Las columnas con mayoría
de gaps (N-terminales propios de cada proteína) se tratan como inserciones, por
lo que el perfil queda centrado en el dominio kinasa y sus regiones adyacentes.

**Búsqueda.** Se buscó con `hmmsearch` en los 15 proteomas juntos
(140.785 proteínas), sin umbral de E-value, para observar también las kinasas
que no son MAPKK. Se obtuvieron 1949 hits.

**Corte.** La distribución de scores muestra un salto marcado
(`resultados/scores_hmmsearch.png`): el último hit de la zona alta tiene
381,6 bits y el siguiente 275,9 bits (STK3 humana). Se fijó el corte en
300 bits. Cualquier valor entre ~280 y ~380 bits selecciona exactamente el
mismo conjunto, por lo que el resultado no depende de la posición exacta del
corte. Los primeros hits debajo del corte son kinasas del grupo STE20
(STK3/4, STK24-26, MAP4K, KIC1, STE20), que pertenecen al mismo grupo STE que
las MAPKK y son las kinasas más parecidas fuera de ellas.

**Control positivo.** Las 18 secuencias de la semilla que pertenecen a especies
del análisis aparecen todas por encima del corte.

**Resultado.** 50 hits superan el corte. Por especie: 3 en la mayoría de los
hongos, 7 en *H. sapiens* (MAP2K1-7) y tres casos particulares:
- *S. cerevisiae* (4): MKK1 y MKK2 son parálogos de la duplicación genómica
  completa del linaje. *K. lactis*, que divergió antes de esa duplicación,
  tiene 3.
- *N. crassa* (4): dos entradas (V5ILY0 y V5INR7, ambas `mek-2`) son isoformas
  del mismo gen. Son idénticas en los primeros ~400 aminoácidos y difieren
  solo en el extremo C-terminal (último exón alternativo). Se conservó la más
  larga (V5ILY0) y se excluyó V5INR7 (`excluir.txt`).
- *Y. lipolytica* (2): el hit siguiente tiene 252,2 bits, dentro del rango de
  las STE20, así que no hay una tercera MAPKK cerca del corte.
  **Pendiente:** identificar con el árbol qué subfamilia falta y evaluar si se
  trata de una pérdida real o de un gen no anotado.

Set final: **49 MAPKK** (`resultados/mapkk.fasta`).

Con el perfil genérico Pkinase de Pfam, las 50 MAPKK quedan distribuidas entre los puestos ~100 y 1126, con 1076 kinasas de otros tipos intercaladas,
sin ningún salto que permita separarlas (comparacion_perfiles.png)".

## Identificación de MAPKK

**Perfil HMM.** La semilla (23 secuencias) se alineó con MAFFT L-INS-i
(`--localpair --maxiterate 1000`), una estrategia adecuada para secuencias que
comparten un dominio homólogo flanqueado por regiones no alineables. Con
`hmmbuild` (HMMER 3.4) se construyó el perfil `mapkk.hmm`: de 1116 columnas del
alineamiento, 417 quedaron como posiciones del modelo. Las columnas con mayoría
de gaps (N-terminales propios de cada proteína) se tratan como inserciones, por
lo que el perfil queda centrado en el dominio kinasa y sus regiones adyacentes.

**Búsqueda.** Se buscó con `hmmsearch` en los 15 proteomas juntos
(140.785 proteínas), sin umbral de E-value, para observar también las kinasas
que no son MAPKK. Se obtuvieron 1949 hits.

**Corte.** La distribución de scores muestra un salto marcado
(`resultados/scores_hmmsearch.png`): el último hit de la zona alta tiene
381,6 bits y el siguiente 275,9 bits (STK3 humana). Se fijó el corte en
300 bits. Cualquier valor entre ~280 y ~380 bits selecciona exactamente el
mismo conjunto, por lo que el resultado no depende de la posición exacta del
corte. Los primeros hits debajo del corte son kinasas del grupo STE20
(STK3/4, STK24-26, MAP4K, KIC1, STE20), que pertenecen al mismo grupo STE que
las MAPKK y son las kinasas más parecidas fuera de ellas.

**Control positivo.** Las 18 secuencias de la semilla que pertenecen a especies
del análisis aparecen todas por encima del corte.

**Resultado.** 50 hits superan el corte. Por especie: 3 en la mayoría de los
hongos, 7 en *H. sapiens* (MAP2K1-7) y tres casos particulares:
- *S. cerevisiae* (4): MKK1 y MKK2 son parálogos de la duplicación genómica
  completa del linaje. *K. lactis*, que divergió antes de esa duplicación,
  tiene 3.
- *N. crassa* (4): dos entradas (V5ILY0 y V5INR7, ambas `mek-2`) son isoformas
  del mismo gen. Son idénticas en los primeros ~400 aminoácidos y difieren
  solo en el extremo C-terminal (último exón alternativo). Se conservó la más
  larga (V5ILY0) y se excluyó V5INR7 (`excluir.txt`).
- *Y. lipolytica* (2): el hit siguiente tiene 252,2 bits, dentro del rango de
  las STE20, así que no hay una tercera MAPKK cerca del corte.
  **Pendiente:** identificar con el árbol qué subfamilia falta y evaluar si se
  trata de una pérdida real o de un gen no anotado.

Set final: **49 MAPKK** (`resultados/mapkk.fasta`).

## Árbol y asignación de subfamilias

**Alineamiento.** Las 49 MAPKK se alinearon contra el perfil con
`hmmalign --trim`, que descarta los extremos fuera del modelo. Luego se
conservaron solo las columnas del modelo y se descartaron las inserciones
(`05_columnas_modelo.py`): 417 posiciones, el mismo número de posiciones del
perfil (`mlen` de `hmmbuild`).

**Árbol.** IQ-TREE [versión], con selección de modelo por ModelFinder (BIC)
y 1000 réplicas de ultrafast bootstrap (UFBoot). Modelo elegido: Q.yeast+R6.
Se consideran bien soportados los clados con UFBoot ≥ 95. El árbol no se
enraizó: las MAPKK humanas no forman un grupo monofilético (MEK1/2, MEK5 y
MKK3/4/6/7 caen en posiciones distintas), lo que indica que las subfamilias de
MAPKK son anteriores a la separación entre hongos y animales y que las humanas
no sirven como grupo externo.

**Asignación.** Automática (`06_analisis_arbol.py`), a partir de 10 anclas
caracterizadas experimentalmente (`anclas.tsv`). Para cada subfamilia se tomó
el clado más grande que contiene a sus anclas sin incluir anclas de otras
subfamilias ni secuencias humanas.

| Subfamilia | n | Soporte del clado (UFBoot) |
|---|---|---|
| Pbs2 | 14 (una por especie) | 100 |
| Mkk1/2 | 15 (*S. cerevisiae*: MKK1 y MKK2) | 100 |
| Ste7 | 13 | 98 |
| sin asignar (humanas) | 7 | — |

**Resultado sobre *Y. lipolytica*:** sus dos MAPKK son Pbs2 (Q6CEG1) y
Mkk1/2 (Q6CET2). No se identificó un ortólogo de Ste7 en su proteoma de
referencia. No se evaluó si el gen está presente sin anotar en el genoma.

## Regiones de Pbs2

**Dominio kinasa.** Se ubicó con el perfil Pkinase de Pfam (PF00069, descargado
de InterPro el [fecha]) mediante `hmmsearch --domtblout` sobre los 14 Pbs2. Se
conservaron los hits con E-value de dominio < 0,01 (se descartó un hit espurio en
*K. lactis*, E = 6,7). Cuando el dominio aparece en más de un fragmento, se tomó
desde el inicio del primero hasta el final del último. Cada proteína se dividió en
N-terminal, dominio kinasa y C-terminal (`regiones_pbs2.tsv`,
`arquitectura_pbs2.png`).

**Resultados:**
- Kinasa: 257–264 aa en 8 de las 9 especies que no son Pezizomycotina;
  275 en *C. neoformans*.
- N-terminal: 170 (*P. ostreatus*) a 417 aa (*K. lactis*), con variación amplia
  incluso dentro de Saccharomycotina.
- C-terminal: 26–91 aa; las 5 Pezizomycotina tienen entre 82 y 91.

**Inserción en Pezizomycotina.** En las 5 especies de Pezizomycotina, el dominio
kinasa aparece partido en dos fragmentos: el primero cubre las posiciones ~2–23
del perfil y el segundo retoma en ~13–22. El dominio es unos 35–45 aa más largo
que en el resto. En ninguna otra especie ocurre. La inserción también está
presente en el Pbs2 revisado de *Verticillium dahliae* (G2WX04), especie que no
forma parte del análisis. La ubicación marcada en la figura es aproximada: los
bordes de los fragmentos de HMMER no definen los límites exactos de la inserción.

## Conservación de secuencia por región

Las regiones N-terminal y kinasa se alinearon por separado con MAFFT L-INS-i
(el mismo método para ambas). Para cada par de especies (91 pares por región) se
calculó la identidad sobre las posiciones sin gap en ninguna de las dos
secuencias.

**Control.** Para estimar la identidad esperada por azar, las secuencias
N-terminales se barajaron (manteniendo su composición; `random.seed(42)`), se
alinearon con el mismo método y se calculó la identidad igual.

| | Mismo linaje (n = 23) | Distinto linaje (n = 68) |
|---|---|---|
| Kinasa | 75 % | 64 % |
| N-terminal | 37 % | 25 % |
| N-terminal barajado | 18 % | 17 % |

(medianas; `identidad_pbs2.tsv`, `identidad_pbs2.png`)

El dominio kinasa conserva más del 60 % de identidad incluso entre linajes
distintos. El N-terminal solo muestra conservación clara entre especies cercanas
(hasta 60 % entre Sordariomycetes y 50 % entre *S. cerevisiae* y *K. lactis*);
entre linajes distintos queda apenas por encima del azar. El control barajado no
depende del parentesco (18 % y 17 %), como se espera tras eliminar el orden de
las secuencias.

**Limitaciones:**
- El control se hizo con una sola réplica de barajado: es suficiente para
  estimar la media, pero no para caracterizar los extremos de la distribución.
- Los pares que incluyen a *P. ostreatus* comparan menos posiciones (~130) por
  tener el N-terminal más corto, lo que hace su identidad más imprecisa.

## Estructura predicha (AlphaFold)

**Modelos.** Se descargaron de AlphaFold DB (modelos v6) mediante su API, el
[fecha]. Los 14 Pbs2 tienen modelo, y en los 14 la secuencia del modelo es
idéntica a la usada en el análisis.

**pLDDT.** Para cada residuo se tomó el pLDDT (confianza de la predicción,
0-100) del carbono alfa. Se usó pLDDT < 50 como indicador de probable desorden.

| Región | pLDDT (mediana) | Residuos con pLDDT < 50 |
|---|---|---|
| Kinasa | 85 | 7 % |
| C-terminal | 62 | 44 % |
| N-terminal | 42 | 79 % |
| Inserción (Pezizomycotina) | 39 | 82 % |

(`plddt_regiones.tsv`, `plddt_pbs2.png`)

**Observaciones:**
- El N-terminal está predicho como mayoritariamente desordenado en las 14
  especies, con pocos tramos cortos de confianza baja a media. La excepción es
  *K. lactis*, con un tramo de pLDDT > 90 entre las posiciones −330 y −280
  respecto del inicio de la kinasa.
- Inmediatamente antes del dominio definido por Pfam hay un segmento plegado (mediana de 24 residuos consecutivos con pLDDT ≥ 70 en Pbs2)
- Dentro de la kinasa hay una región de menor confianza común a todas las
  especies (alrededor de +150 a +175), compatible con el loop de activación.
- La inserción de Pezizomycotina está predicha como desordenada, y la zona de
  baja confianza se extiende más allá de los bordes estimados por HMMER
  (hasta ~+55-60), coherente con una inserción de ~35-45 aa.
- Las 5 Pezizomycotina tienen un tramo plegado adicional en el C-terminal
  (alrededor de +330 a +360), ausente en las demás especies.
- *C. neoformans* muestra una región de baja confianza cerca de +90 a +105, no
  presente en las demás especies, que podría corresponder a una inserción corta
  (su dominio kinasa es ~12 residuos más largo). No confirmado.

**Limitaciones:**
- Un pLDDT bajo indica desorden probable, pero también puede reflejar falta de
  información evolutiva para la predicción.
- Los modelos corresponden a la proteína aislada; regiones desordenadas pueden
  plegarse al unirse a sus socios (Sho1, Ste11), lo que este análisis no evalúa.


"La superposición estructural del dominio kinasa de F. graminearum y S. cerevisiae (PyMOL, super) da un RMSD de 0,55 Å sobre 189 carbonos alfa,
entre modelos predichos".

## Comparación entre subfamilias de MAPKK

El análisis por regiones se repitió para Ste7 (13 especies; *Y. lipolytica* no
tiene) y Mkk1/2 (15 proteínas; *S. cerevisiae* tiene MKK1 y MKK2, parálogos de la
duplicación genómica).

| | Pbs2 | Ste7 | Mkk1/2 |
|---|---|---|---|
| N-terminal, largo (mediana) | ~290 aa | ~110 aa | ~215 aa |
| N-terminal, identidad entre linajes | 25 % | 26 % | 21 % |
| N-terminal, identidad dentro del linaje | 37 % | 44 % | 24 % |
| Azar (N-terminal barajado) | 17-18 % | 16-19 % | 18 % |
| N-terminal, pLDDT / % desordenado | 42 / 79 % | 40 / 86 % | 40 / 86 % |
| Kinasa, identidad entre linajes | 64 % | 54 % | 55 % |
| Kinasa, pLDDT | 85 | 85 | 87 |
| Segmento plegado previo a la kinasa | 24 aa | 6 aa | 19 aa |

(medianas; segmento previo = residuos consecutivos con pLDDT ≥ 70 inmediatamente
antes del dominio kinasa)

**Novedades de linaje:** en Ste7, *C. albicans* y los tres basidiomicetes tienen
una región desordenada dentro del lóbulo C de la kinasa (dominio de 300-315 aa), y
las Pezizomycotina una extensión C-terminal desordenada de ~190 aa (excepto
*M. oryzae*). En Mkk1/2, *U. maydis* tiene una extensión C-terminal desordenada
de ~190 aa.

**Limitaciones:** pocas especies por linaje (1 a 6) y N-terminales cortos en Ste7,
que comparan menos posiciones. Diferencias de pocos puntos de identidad entre
subfamilias no se consideran relevantes.
