# Caracterización de la variación estructural de Pbs2 en hongos

Trabajo final de Bioinformática Avanzada (FCEN-UBA).

## Pregunta

Pbs2 es la MAPKK de la vía HOG (respuesta a estrés osmótico) y además funciona
como proteína andamio: su región N-terminal une a Sho1 y a Ste11. Este trabajo
caracteriza cómo varía Pbs2 entre linajes de hongos, comparando el dominio
kinasa (esperablemente conservado) con la región N-terminal de andamio. Para
distinguir qué rasgos son propios de Pbs2 y cuáles comparte con cualquier MAPKK,
el mismo análisis se repitió para las otras dos subfamilias de MAPKK de hongos,
Ste7 y Mkk1/2.

Flujo general:
1. Identificar todas las MAPKK de 19 especies de hongos con un perfil HMM propio.
2. Asignar cada MAPKK a su subfamilia (Pbs2, Ste7 o Mkk1/2) con un árbol
   filogenético.
3. Para cada subfamilia, dividir las proteínas en N-terminal, dominio kinasa y
   C-terminal, y comparar las regiones por conservación de secuencia (identidad
   entre pares, contra un control barajado) y por estructura predicha (pLDDT de
   AlphaFold DB).

## Resultados principales

- Se identificaron 60 MAPKK en 19 hongos de seis linajes, incluidos dos linajes
  tempranos (Mucoromycota y Chytridiomycota), y se asignaron a sus tres
  subfamilias con un árbol filogenético. El perfil HMM propio separa las MAPKK
  del resto de las kinasas; el perfil genérico de Pfam no lo logra.
- Las tres subfamilias están presentes también en los linajes tempranos, lo que
  indica que se separaron antes de la diversificación de los hongos. Hay
  ausencias puntuales: *Y. lipolytica* no tiene Ste7 y *B. dendrobatidis* no
  tiene Mkk1/2 en su proteoma.
- Las tres subfamilias comparten una arquitectura: un dominio kinasa plegado y
  conservado (52–63 % de identidad entre linajes) y un N-terminal predicho como
  desordenado (pLDDT ~41), mucho menos conservado.
- Aun así, el N-terminal conserva algo de señal entre linajes en las tres
  subfamilias: su identidad supera a las 10 réplicas del control barajado, por
  11,7 puntos en Pbs2, 10,5 en Ste7 y 4,5 en Mkk1/2.
- Pbs2 se distingue por el N-terminal más largo (mediana 277 aa, contra 211 en
  Mkk1/2 y 71 en Ste7), la kinasa más conservada entre linajes (63 %) y el mayor
  exceso del N-terminal sobre el azar.
- Pbs2 y Mkk1/2 tienen un segmento plegado inmediatamente antes de la kinasa
  (~20 aa), ausente en Ste7.
- En Pbs2 y Mkk1/2, los N-terminales de los linajes tempranos son más cortos que
  los de Dikarya. Con una sola especie por linaje temprano no se puede afirmar,
  pero sugiere que la región de andamio se alargó en Dikarya.
- Las novedades propias de cada linaje (inserciones y extensiones) son regiones
  predichas como desordenadas, agregadas a un núcleo plegado conservado. Las dos
  regiones plegadas agregadas que aparecen están en *R. delemar* y probablemente
  son fusiones con otros genes: una de sus Ste7 incluye en el N-terminal una
  proteína ribosomal mitocondrial (bL27m), y uno de sus Pbs2 tiene una extensión
  C-terminal que parece una GTPasa Rab completa.

## Perspectivas

- Evaluar la conservación del motivo de unión a Sho1 en el N-terminal de Pbs2, y
  si Sho1 está presente en los linajes tempranos, donde ese N-terminal es más
  corto.
- Recortar el segmento plegado contiguo a la kinasa y repetir la comparación del
  N-terminal contra el azar, para separar su aporte del de la región de andamio.
- Delimitar con precisión la inserción de Pezizomycotina mediante alineamiento.
- Buscar Ste7 en el genoma de *Y. lipolytica* y Mkk1/2 en el de
  *B. dendrobatidis* (tblastn), para distinguir pérdidas reales de genes no
  anotados.
- Determinar si los N-terminales cortos de *B. dendrobatidis* (Pbs2 y una de
  sus Ste7) son reales o modelos génicos truncados, mirando la región genómica
  río arriba o comparando con otro quitridio.
- Aplicar el pipeline a otras proteínas de la vía (MAPKKK, MAPK): alcanza con
  cambiar la semilla y las anclas.

## Dependencias

Probado en Linux (Debian/Kali).

    sudo apt install hmmer mafft iqtree pymol python3-venv
    python3 -m venv .venv
    source .venv/bin/activate
    pip install -r requirements.txt

Versiones usadas: HMMER 3.4, MAFFT 7.526, IQ-TREE 2.4.0, Python 3.14.

## Especies y criterio de curación

**Fecha de consulta:** 05-12-2026 (14 especies iniciales) y 10-12-2026
(5 especies agregadas).

Se eligieron 19 especies de hongos que cubren los principales linajes:
Saccharomycotina, Taphrinomycotina y Pezizomycotina (Ascomycota), Basidiomycota
y dos linajes tempranos, Mucoromycota y Chytridiomycota. Se priorizaron especies
con MAPKK caracterizadas experimentalmente, que sirven como anclas para asignar
las subfamilias en el árbol. *H. sapiens* se incluye como referencia: sus MAPKK
(MAP2K1-7) están bien caracterizadas y permiten ver cómo se ubican las
subfamilias de hongos respecto de las de animales.

Para cada especie se usó el proteoma de referencia de UniProt
(`proteome_type:REFERENCE`).

| Especie | Linaje | Cepa | Proteoma |
|---|---|---|---|
| *Saccharomyces cerevisiae* | Saccharomycotina | S288c | UP000002311 |
| *Candida albicans* | Saccharomycotina | SC5314 | UP000000559 |
| *Candida glabrata* | Saccharomycotina | ATCC 2001 | UP000002428 |
| *Kluyveromyces lactis* | Saccharomycotina | CBS 2359 | UP000000598 |
| *Yarrowia lipolytica* | Saccharomycotina | CLIB 122 | UP000001300 |
| *Komagataella phaffii* | Saccharomycotina | GS115 | UP000000314 |
| *Schizosaccharomyces pombe* | Taphrinomycotina | 972 | UP000002485 |
| *Aspergillus nidulans* | Pezizomycotina | FGSC A4 | UP000000560 |
| *Neurospora crassa* | Pezizomycotina | 74-OR23-1A | UP000001805 |
| *Magnaporthe oryzae* | Pezizomycotina | 70-15 | UP000009058 |
| *Fusarium graminearum* | Pezizomycotina | PH-1 | UP000070720 |
| *Botrytis cinerea* | Pezizomycotina | B05.10 | UP000001798 |
| *Zymoseptoria tritici* | Pezizomycotina | ST99CH_3D7 | UP000215127 |
| *Cryptococcus neoformans* | Basidiomycota | H99 | UP000010091 |
| *Ustilago maydis* | Basidiomycota | — | UP000000561 |
| *Pleurotus ostreatus* | Basidiomycota | — | UP000623687 |
| *Puccinia graminis* | Basidiomycota | f. sp. *tritici* | UP000324748 |
| *Rhizopus delemar* | Mucoromycota | — | UP000740926 |
| *Batrachochytrium dendrobatidis* | Chytridiomycota | JAM81 | UP000007241 |
| *Homo sapiens* | referencia | — | UP000005640 |

**Curación.** `00_buscar_proteomas.py` devuelve todos los proteomas de
referencia de cada especie (`proteomas_candidatos.tsv`). Las decisiones de
curación se registran en dos archivos, y `00b_curar_proteomas.py` las aplica para
generar `proteomas.tsv`. El script se detiene si alguna especie queda con más de
un proteoma o con ninguno.

- `proteomas_descartados.tsv` (proteoma, especie, motivo). Tres especies tenían
  más de un proteoma de referencia:
  - *S. cerevisiae*: se conservó S288c (cepa de referencia, mayor BUSCO);
    se descartó RM11-1a (UP000008335).
  - *C. albicans*: se conservó SC5314 (cepa de referencia, mayor BUSCO);
    se descartó WO-1 (UP000001429).
  - *K. phaffii*: se conservó GS115 (cepa de referencia, mayor BUSCO);
    se descartó CBS 7435 (UP000006853).
- `filtros.tsv` (especie, filtro): filtros adicionales para la descarga. Solo se
  usa para *H. sapiens* (ver Notas).

**Notas:**
- *S. pombe* tiene BUSCO 81,8 %, bajo para un genoma tan bien anotado.
  Probablemente refleja pérdidas de genes propias del linaje y no un proteoma
  incompleto: BUSCO usa un set de genes de hongos en general.
- Para *H. sapiens* se descargaron solo entradas revisadas (Swiss-Prot,
  `reviewed:true`, 20.414 proteínas) para evitar isoformas y entradas
  redundantes. En los hongos no se aplicó ese filtro porque la mayoría de
  sus proteínas no están revisadas.

## Semilla del perfil HMM de MAPKK

**Fecha de consulta:** 05-12-2026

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

## Identificación de MAPKK

**Perfil HMM.** La semilla (23 secuencias) se alineó con MAFFT L-INS-i
(`--localpair --maxiterate 1000`), una estrategia adecuada para secuencias que
comparten un dominio homólogo flanqueado por regiones no alineables. Con
`hmmbuild` se construyó el perfil `mapkk.hmm`: de 1116 columnas del alineamiento,
417 quedaron como posiciones del modelo. Las columnas con mayoría de gaps
(N-terminales propios de cada proteína) se tratan como inserciones, por lo que el
perfil queda centrado en el dominio kinasa y sus regiones adyacentes.

**Búsqueda.** Se buscó con `hmmsearch` en los 20 proteomas juntos
(221.293 proteínas), sin umbral de E-value, para observar también las kinasas
que no son MAPKK. Se obtuvieron 2886 hits.

**Corte.** La distribución de scores muestra un salto marcado
(`resultados/scores_hmmsearch.png`): el último hit de la zona alta tiene
342,0 bits y el siguiente 275,9 bits (STK3 humana). Se fijó el corte en
300 bits. Cualquier valor entre ~280 y ~340 bits selecciona exactamente el
mismo conjunto, por lo que el resultado no depende de la posición exacta del
corte. Los primeros hits debajo del corte son kinasas del grupo STE20
(STK3/4, STK24-26, MAP4K, KIC1, STE20), que pertenecen al mismo grupo STE que
las MAPKK y son las kinasas más parecidas fuera de ellas.

**Control positivo.** Las 18 secuencias de la semilla que pertenecen a especies
del análisis aparecen todas por encima del corte.

**Resultado.** 71 hits superan el corte: 3 en la mayoría de los hongos, 7 en
*H. sapiens* (MAP2K1-7) y estos casos particulares:
- *S. cerevisiae* (4): MKK1 y MKK2 son parálogos de la duplicación genómica
  completa del linaje. *K. lactis*, que divergió antes de esa duplicación, tiene
  3. *C. glabrata*, que también desciende de la duplicación, tiene 3: conservó
  una sola copia de Mkk1/2.
- *N. crassa* (4): dos entradas (V5ILY0 y V5INR7, ambas `mek-2`) son isoformas
  del mismo gen. Son idénticas en los primeros ~400 aminoácidos y difieren solo
  en el extremo C-terminal (último exón alternativo). Se conservó la más larga
  (V5ILY0) y se excluyó V5INR7.
- *R. delemar* (6): dos MAPKK de cada subfamilia, con 71 a 98 % de identidad
  entre las copias. Se conservaron como parálogos. Solo se excluyen copias con
  más de 99 % de identidad.
- *P. graminis* (6): tres pares de copias con 99,6 a 100 % de identidad, que
  corresponden a alelos del mismo gen, lo que es compatible con un proteoma que
  incluye los dos núcleos de esta especie dicariótica. Se conservó una copia por
  par (la primera en orden alfabético) y se excluyeron A0A5B0NVD4, A0A5B0PM30
  y A0A5B0REQ1.
- *Y. lipolytica* (2): el hit siguiente tiene 252,2 bits, dentro del rango de
  las STE20, así que no hay una tercera MAPKK cerca del corte.
- *B. dendrobatidis* (3): una Pbs2 y dos Ste7; ninguna Mkk1/2 (ver *Árbol*).

Las exclusiones se registran en `excluir.tsv` (accesión, especie, motivo) y las
aplica `04_filtrar_hits.py`. Set final: **67 MAPKK**, 60 de hongos y 7 humanas
(`resultados/mapkk.fasta`).

**Comparación con Pfam.** Con el perfil propio, las 71 MAPKK ocupan los primeros
71 puestos. Con el perfil genérico Pkinase de Pfam (PF00069), la última MAPKK
aparece en el puesto 1659, con 1588 kinasas de otros tipos por encima y sin
ningún salto que permita separarlas (`16_comparar_perfiles.py`,
`resultados/comparacion_perfiles.png`).

## Árbol y asignación de subfamilias

**Alineamiento.** Las 67 MAPKK se alinearon contra el perfil con
`hmmalign --trim`, que descarta los extremos fuera del modelo. Luego se
conservaron solo las columnas del modelo y se descartaron las inserciones
(`05_columnas_modelo.py`): 417 posiciones, el mismo número de posiciones del
perfil (`mlen` de `hmmbuild`).

**Árbol.** IQ-TREE 2.4.0, con selección de modelo por ModelFinder (BIC), 1000
réplicas de ultrafast bootstrap (UFBoot) y semilla fija (12345). Modelo elegido:
Q.yeast+R6. Se consideran bien soportados los clados con UFBoot ≥ 95. El árbol
no se enraizó: las MAPKK humanas no forman un grupo monofilético (MEK1/2, MEK5 y
MKK3/4/6/7 caen en posiciones distintas), lo que indica que las subfamilias de
MAPKK son anteriores a la separación entre hongos y animales y que las humanas
no sirven como grupo externo. IQ-TREE marca dos secuencias con composición
atípica (test χ², p < 0,05): Ste7 de *S. cerevisiae* y de *C. albicans*. Su
ubicación coincide con la esperada: STE7 de *S. cerevisiae* es una de las anclas.

**Asignación.** Automática (`06_analisis_arbol.py`), a partir de 10 anclas
caracterizadas experimentalmente (`anclas.tsv`). Para cada subfamilia se tomó
el clado más grande que contiene a sus anclas sin incluir anclas de otras
subfamilias ni secuencias humanas.

| Subfamilia | n | Composición | Soporte del clado (UFBoot) |
|---|---|---|---|
| Pbs2 | 20 | 19 especies; *R. delemar* tiene 2 | 100 |
| Ste7 | 20 | 18 especies (falta *Y. lipolytica*); *R. delemar* y *B. dendrobatidis* tienen 2 | 71 (86 sin F4P6X1; 96 sin las dos de *B. dendrobatidis*) |
| Mkk1/2 | 20 | 18 especies (falta *B. dendrobatidis*); *S. cerevisiae* y *R. delemar* tienen 2 | 100 |
| sin asignar (humanas) | 7 | | — |

**Linajes tempranos.** Las tres subfamilias tienen representantes en Mucoromycota
y Chytridiomycota, así que su separación es anterior a la diversificación de
estos linajes. Dentro de cada subfamilia, el orden de ramificación sigue la
filogenia de las especies: primero los linajes tempranos, después Basidiomycota
y por último Ascomycota, como se espera para un clado de ortólogos.

Las dos Ste7 de *B. dendrobatidis* se ubican en la base de su clado, como
corresponde al linaje más temprano, pero el punto de unión tiene soporte bajo:
el clado sin ellas tiene UFBoot 96, con F4PAL6 baja a 86 y con F4P6X1 a 71.
F4P6X1 tiene una rama muy larga, típica de secuencias de evolución rápida y
difíciles de ubicar. Su dominio kinasa es más parecido a Ste7 (45,7 %) que a las
otras subfamilias (38-39 %; `chequeos/batrachochytrium.py`). El árbol y la
identidad coinciden en asignarla a Ste7, aunque ninguno de los dos con margen
amplio. Por eso, que *B. dendrobatidis* tenga dos Ste7 y ninguna Mkk1/2 se
presenta con cautela.

**Ausencias.** *Y. lipolytica* no tiene Ste7 y *B. dendrobatidis* no tiene
Mkk1/2 en sus proteomas de referencia. No se evaluó si los genes están presentes
sin anotar en los genomas.

## Regiones de Pbs2

**Dominio kinasa.** Se ubicó con el perfil Pkinase de Pfam (PF00069, descargado
de InterPro el 05-12-2026) mediante `hmmsearch --domtblout` sobre los 20
Pbs2. Se conservaron los hits con E-value de dominio < 0,01 (se descartó un hit
espurio en *K. lactis*, E = 6,7). Cuando el dominio aparece en más de un
fragmento, se tomó desde el inicio del primero hasta el final del último. Cada
proteína se dividió en N-terminal, dominio kinasa y C-terminal
(`regiones_pbs2.tsv`, `arquitectura_pbs2.png`).

**Resultados:**
- Kinasa: 251–264 aa en 13 de los 14 Pbs2 que no son de Pezizomycotina; 275 en
  *C. neoformans*. En las 6 Pezizomycotina, 296–317 aa (ver inserción).
- N-terminal: en Dikarya, de 170 (*P. ostreatus*) a 417 aa (*K. lactis*), con
  variación amplia incluso dentro de Saccharomycotina. Mucho más corto en los
  linajes tempranos: 104 y 132 aa en los dos Pbs2 de *R. delemar*, y
  prácticamente ausente en *B. dendrobatidis* (3 aa).
- C-terminal: 22–81 aa en la mayoría; 82–101 en las Pezizomycotina. Uno de los
  Pbs2 de *R. delemar* tiene una extensión C-terminal de 192 aa.

**Inserción en Pezizomycotina.** En las 6 Pezizomycotina, que representan cuatro
clases (Eurotiomycetes, Sordariomycetes, Leotiomycetes y Dothideomycetes), el
dominio kinasa aparece partido en dos fragmentos de Pfam y es ~35–55 aa más
largo que en el resto. En ninguna otra especie ocurre. La inserción también está
presente en el Pbs2 revisado de *Verticillium dahliae* (G2WX04), especie que no
forma parte del análisis. Su presencia en cuatro clases sugiere que es un rasgo
ancestral de Pezizomycotina. La ubicación marcada en la figura es aproximada: el
hueco entre los fragmentos (14–39 aa según la especie) no define los límites
exactos de la inserción.

## Conservación de secuencia por región

Las regiones N-terminal y kinasa se alinearon por separado con MAFFT L-INS-i
(el mismo método para ambas). Para cada par de proteínas (190 pares por región)
se calculó la identidad sobre las posiciones sin gap en ninguna de las dos
secuencias.

**Mínimo de posiciones comparadas.** Una identidad calculada sobre pocas
posiciones no es informativa: con 3 posiciones solo puede valer 0, 33, 67 o
100 %. Los pares con menos de 30 posiciones comparadas quedan con identidad
indefinida. El valor cae en un salto de la distribución: en Pbs2, los 19 pares
con *B. dendrobatidis* comparan 3 posiciones y el par siguiente 73; en Ste7, los
19 pares con una de las Ste7 de *B. dendrobatidis* comparan 20–22 y el siguiente
46. En Mkk1/2 no se excluye ningún par (el mínimo es 32).

**Control.** Para estimar la identidad esperada por azar, cada N-terminal se
barajó (manteniendo su composición) y el conjunto barajado se alineó con el
mismo método. Se hicieron 10 réplicas independientes (`random.seed(42)` una sola
vez, antes de las réplicas). En cada réplica se tomó la mediana de identidad
entre linajes; el nivel de azar es la mediana de esas 10 medianas, y se informa
su rango.

| | Mismo linaje | Distinto linaje |
|---|---|---|
| Kinasa | 74,4 % (n = 37) | 63,4 % (n = 153) |
| N-terminal | 37,8 % (n = 37) | 28,6 % (n = 134) |
| N-terminal barajado | 16,5 % | 16,9 % (rango entre réplicas: 15,0–18,2) |

(medianas; `identidad_pbs2.tsv`, `identidad_pbs2.png`)

El dominio kinasa conserva más del 60 % de identidad incluso entre linajes
distintos. El N-terminal muestra conservación alta solo entre secuencias muy
cercanas: 88 % entre los dos parálogos de *R. delemar* y 54–56 % entre
*S. cerevisiae* y *C. glabrata* y entre Sordariomycetes. La excepción aparente,
53 % entre *P. ostreatus* y *R. delemar*, se calcula sobre solo 88 posiciones.
Entre linajes distintos, la identidad del N-terminal es mucho menor que la de la
kinasa, pero supera a las 10 réplicas del control, con un exceso de 11,7 puntos
sobre la mediana del azar. El control no depende del parentesco (16,5 % y
16,9 %), como se espera tras eliminar el orden de las secuencias.

**Limitaciones:**
- La región N-terminal incluye el segmento plegado contiguo a la kinasa
  (~20 aa en Pbs2 y Mkk1/2), probablemente más conservado que el resto. Parte del
  exceso sobre el azar podría deberse a ese segmento y no a la región de andamio.
- El barajado elimina también los tramos de baja complejidad, frecuentes en las
  regiones desordenadas, que se alinean mejor que una secuencia al azar. Parte
  del exceso sobre el azar podría deberse a ellos y no a un orden conservado.
- En el barajado, MAFFT tiende a escalonar las secuencias, y quedan más pares
  bajo el mínimo de 30 posiciones que en el N-terminal real (en Pbs2, ~10 % de
  los pares barajados). El azar se estima con algo menos de pares que el valor
  real.
- *B. dendrobatidis* no entra en la comparación del N-terminal (3 aa).

## Estructura predicha (AlphaFold)

**Modelos.** Se descargaron de AlphaFold DB (modelos v6) mediante su API, el
05-12-2026. Los 20 Pbs2 tienen modelo, y en todos la secuencia del modelo es
idéntica a la usada en el análisis.

**pLDDT.** Para cada residuo se tomó el pLDDT (confianza de la predicción,
0-100) del carbono alfa. Se usó pLDDT < 50 como indicador de probable desorden.

| Región | pLDDT (mediana) | Residuos con pLDDT < 50 (mediana) |
|---|---|---|
| Kinasa | 85,5 | 7 % |
| C-terminal | 72,2 | 31 % |
| N-terminal | 42,4 | 78 % |
| Inserción (Pezizomycotina) | 38,5 | 81 % |

(`plddt_regiones_pbs2.tsv`, `plddt_pbs2.png`)

**Observaciones:**
- El N-terminal está predicho como mayoritariamente desordenado, con pocos tramos
  cortos de confianza baja a media. La excepción es *K. lactis*, con un tramo de
  pLDDT > 90 entre las posiciones −330 y −280 respecto del inicio de la kinasa.
- Inmediatamente antes del dominio definido por Pfam hay un segmento plegado
  (mediana de 23 residuos consecutivos con pLDDT ≥ 70).
- Dentro de la kinasa hay una región de menor confianza común a todas las
  especies (alrededor de +150 a +175), compatible con el loop de activación.
- La inserción de Pezizomycotina está predicha como desordenada en las 6
  especies, y la zona de baja confianza se extiende más allá de los bordes
  estimados por HMMER (hasta ~+55-70).
- Las 6 Pezizomycotina tienen un tramo plegado adicional en el C-terminal
  (alrededor de +330 a +370), ausente en las demás especies.
- *C. neoformans* muestra una región de baja confianza cerca de +90 a +105, no
  presente en las demás especies, que podría corresponder a una inserción corta
  (su dominio kinasa es ~12 residuos más largo). No confirmado.
- La extensión C-terminal de uno de los Pbs2 de *R. delemar* (G6F50_005907)
  está predicha como plegada: ~90 residuos con pLDDT > 70 entre +320 y +410.
  UniProt anota en esa extensión las regiones Switch-I y Switch-II, propias de
  las GTPasas pequeñas, y la proteína termina en CAC, el motivo CXC de
  prenilación de las GTPasas Rab. La extensión parece una Rab completa unida a la
  MAPKK. Que esté entera, incluido su extremo, es más compatible con la unión de
  dos modelos génicos vecinos que con una fusión funcional, aunque no se evaluó.

**Superposición.** La superposición del dominio kinasa de *F. graminearum* y
*S. cerevisiae* (PyMOL, `super`) da un RMSD de 0,55 Å sobre 189 carbonos alfa
(`18_imagen_estructura.py`, `resultados/estructura_*.png`). Es una comparación
entre modelos predichos, no entre estructuras experimentales.

**Limitaciones:**
- Un pLDDT bajo indica desorden probable, pero también puede reflejar falta de
  información evolutiva para la predicción.
- Los modelos corresponden a la proteína aislada; regiones desordenadas pueden
  plegarse al unirse a sus socios (Sho1, Ste11), lo que este análisis no evalúa.

## Comparación entre subfamilias de MAPKK

El análisis por regiones se repitió para Ste7 y Mkk1/2 (20 proteínas cada una;
composición en *Árbol y asignación de subfamilias*). La tabla la genera
`19_resumen_comparativo.py` (`resultados/resumen_comparativo.tsv`).

| | Pbs2 | Ste7 | Mkk1/2 |
|---|---|---|---|
| N-terminal, largo | 277 aa | 71 aa | 211 aa |
| N-terminal, identidad entre linajes | 28,6 % | 25,4 % | 20,2 % |
| N-terminal, identidad dentro del linaje | 37,8 % | 45,4 % | 25,9 % |
| Azar entre linajes (rango en 10 réplicas) | 16,9 % (15,0–18,2) | 14,9 % (12,3–16,8) | 15,7 % (14,6–16,2) |
| N-terminal, exceso sobre el azar | 11,7 puntos | 10,5 puntos | 4,5 puntos |
| N-terminal, pLDDT / residuos < 50 | 42,4 / 78 % | 40,9 / 83 % | 40,6 / 86 % |
| Kinasa, identidad entre linajes | 63,4 % | 52,1 % | 54,1 % |
| Kinasa, pLDDT | 85,5 | 84,8 | 86,8 |
| Segmento plegado previo a la kinasa | 23 aa | 6 aa | 19 aa |

(medianas; segmento previo = residuos consecutivos con pLDDT ≥ 70 inmediatamente
antes del dominio kinasa)

- En las tres subfamilias, la kinasa es la región conservada y plegada, y el
  N-terminal la variable y desordenada.
- El N-terminal supera al azar en las tres. El exceso es parecido en Pbs2 y
  Ste7, y bastante menor en Mkk1/2.
- Pbs2 combina el N-terminal más largo, la kinasa más conservada entre linajes y
  el mayor exceso del N-terminal sobre el azar.
- El rango del azar es más ancho en Ste7, cuyos N-terminales cortos comparan
  menos posiciones por par, y más angosto en Mkk1/2.

**N-terminal en linajes tempranos.** En Pbs2 y Mkk1/2, los N-terminales de los
linajes tempranos son más cortos que los de Dikarya. En Pbs2: 104 y 132 aa en
*R. delemar* y 3 aa en *B. dendrobatidis*, contra 170–417 en Dikarya. En Mkk1/2:
56 y 106 aa en *R. delemar*, contra 148–330 en Dikarya (salvo *S. pombe*, 79).
En Ste7, una de las copias de *B. dendrobatidis* también tiene un N-terminal muy
corto. Que el patrón aparezca en dos proteomas independientes y en más de una
subfamilia sugiere una tendencia biológica (N-terminales que se alargaron en
Dikarya). Con una sola especie por linaje temprano no se puede afirmar, y el
valor extremo de *B. dendrobatidis* podría deberse a un modelo génico truncado.
Además, al menos un modelo génico de *R. delemar* es una fusión, lo que indica
que la anotación de ese proteoma no es del todo confiable.

**Novedades de linaje:**
- Pbs2: la inserción en la kinasa de las Pezizomycotina, y una extensión
  C-terminal de 192 aa, en buena parte plegada, en uno de los Pbs2 de
  *R. delemar*.
- Ste7: *C. albicans* y los cuatro basidiomicetes tienen una región desordenada
  dentro del lóbulo C de la kinasa (dominio de 300-315 aa). Las Pezizomycotina
  tienen una extensión C-terminal desordenada: ~190 aa en *A. nidulans*,
  *N. crassa*, *F. graminearum* y *B. cinerea*, 127 en *Z. tritici* y 90 en
  *M. oryzae*. Una de las Ste7 de *R. delemar* (A0A9P7CRD2) tiene una inserción
  de 82 aa en la kinasa, predicha como desordenada (pLDDT ~32), y un tramo
  plegado en el N-terminal (~−150 a −60). UniProt nombra esta entrada como
  proteína ribosomal mitocondrial bL27m: el tramo plegado corresponde
  probablemente a ese dominio, y la entrada sería la unión de dos modelos génicos
  vecinos.
- Mkk1/2: *U. maydis* tiene una extensión C-terminal desordenada de 192 aa.

**Limitaciones:**
- Pocas especies por linaje (1 a 6), y una sola por linaje temprano.
- Los N-terminales cortos de Ste7 comparan menos posiciones, y ~25 % de sus
  pares barajados quedan bajo el mínimo de 30 posiciones.
- La asignación de F4P6X1 (*B. dendrobatidis*) a Ste7 es la más incierta del
  análisis (ver *Árbol*).
- El proteoma de *R. delemar* tiene al menos un modelo génico fusionado
  (A0A9P7CRD2). Eso resta confianza a las observaciones que dependen de sus
  modelos génicos, incluida la de los N-terminales cortos en los linajes
  tempranos.
- Diferencias de pocos puntos de identidad entre subfamilias no se consideran
  relevantes.

## Cómo correrlo

Los scripts se corren desde la carpeta del proyecto, con el entorno activado.
Las salidas van a `resultados/`.

**1. Proteomas** (una sola vez):

    python 00_buscar_proteomas.py    # proteomas de referencia de cada especie de especies.tsv
    python 00b_curar_proteomas.py    # aplica proteomas_descartados.tsv y filtros.tsv -> proteomas.tsv
    python 01_descarga.py            # descarga los proteomas en data/proteomas/ (saltea los que ya están)

Para agregar una especie: sumarla a `especies.tsv`, correr `00`, registrar en
`proteomas_descartados.tsv` los proteomas que sobren (y en `filtros.tsv` un
filtro, si hace falta) y correr `00b` y `01`.

**2. Análisis completo:**

    ./correr_analisis.sh

Regenera todos los resultados desde la semilla:

| Script | Qué hace | Salida principal |
|---|---|---|
| `02_semilla.py` | descarga la semilla (`semilla_accesiones.txt`) | `semilla.fasta` |
| `03_hmm.sh` | alinea la semilla, construye el perfil y busca en los proteomas | `mapkk.hmm`, `hmmsearch_mapkk.tbl` |
| `04_filtrar_hits.py` | corte de 300 bits y exclusiones de `excluir.tsv` | `mapkk.fasta`, `scores_hmmsearch.png` |
| `05_arbol.sh` | alineamiento contra el perfil (`05_columnas_modelo.py`) y árbol con IQ-TREE | `arbol_mapkk.*` |
| `06_analisis_arbol.py` | asignación de subfamilias con las anclas (`anclas.tsv`) | `subfamilias.tsv` |
| `analizar_subfamilia.sh` | pasos 07 a 15 para Pbs2, Ste7 y Mkk1/2 | ver abajo |
| `16_comparar_perfiles.py` | perfil propio contra Pkinase de Pfam | `comparacion_perfiles.png` |
| `17_itol.py` | archivos para iTOL | `itol_arbol.nwk`, `itol_colores.txt`, `itol_etiquetas.txt` |
| `19_resumen_comparativo.py` | tabla comparativa entre subfamilias | `resumen_comparativo.tsv` |

**Análisis por subfamilia:**

    ./analizar_subfamilia.sh Pbs2      # también: Ste7, Mkk1/2

| Script | Qué hace | Salida principal |
|---|---|---|
| `07_extraer_subfamilia.py` | secuencias de la subfamilia | `pbs2.fasta` |
| `08_regiones.py` | N-terminal, kinasa (Pfam PF00069) y C-terminal | `regiones_pbs2.tsv` |
| `09_figura_arquitectura.py` | figura de arquitectura | `arquitectura_pbs2.png` |
| `10_cortar_regiones.py` | corta y alinea cada región (MAFFT L-INS-i) | `pbs2_{kinasa,nterm}_aln.fasta` |
| `11_control_barajado.py` | 10 réplicas del N-terminal barajado | `pbs2_nterm_barajado_r*_aln.fasta` |
| `12_identidad.py` | identidad entre pares | `identidad_pbs2.tsv` |
| `13_figura_identidad.py` | figura de identidad | `identidad_pbs2.png` |
| `14_alphafold.py` | modelos de AlphaFold DB y pLDDT por región | `plddt_regiones_pbs2.tsv`, `segmento_previo_pbs2.tsv` |
| `15_figura_plddt.py` | figura de pLDDT | `plddt_pbs2.png` |

Cada script del 07 al 15 acepta la subfamilia como argumento (por defecto, Pbs2)
y escribe sus salidas con su nombre (`regiones_pbs2.tsv`, `regiones_ste7.tsv`,
...). Para analizar otra subfamilia del árbol, alcanza con pasarla como
argumento.

**3. Pasos manuales:**
- **iTOL:** subir `itol_arbol.nwk` a itol.embl.de, arrastrar los dos archivos de
  anotación, elegir el modo "Unrooted", mostrar los soportes (Advanced →
  Bootstraps / metadata → Display) y exportar el árbol completo.
- **PyMOL:** `pymol -cq 18_imagen_estructura.py` genera las imágenes de los
  modelos de Pbs2 de *F. graminearum* y *S. cerevisiae* superpuestos por la
  kinasa (`estructura_*.png`).

**Reproducibilidad.** Todos los pasos con azar usan semilla fija (barajado: 42,
una vez antes de las 10 réplicas; IQ-TREE: 12345; desplazamiento de los puntos
en las figuras: 42). Verificado: después de regenerar todo con
`correr_analisis.sh`, `git status` no muestra cambios en ningún `.tsv` de
`resultados/`.

**Chequeos** (carpeta `chequeos/`, se corren desde la carpeta del proyecto):
- `isoformas_neurospora.py`: compara las dos entradas `mek-2` de *N. crassa*.
- `batrachochytrium.py`: identidad del dominio kinasa de cada MAPKK de
  *B. dendrobatidis* con las tres subfamilias.

**Verificación rápida:**

    grep -c ">" semilla.fasta              # 23
    grep -c ">" resultados/mapkk.fasta     # 67
    grep -c ">" resultados/pbs2.fasta      # 20
