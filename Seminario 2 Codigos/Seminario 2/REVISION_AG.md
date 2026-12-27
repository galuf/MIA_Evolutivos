# Revisión de los algoritmos genéticos de Seminario 2

Revisé la selección, la mutación y el cruce de las seis variantes `hypertrainp2_*.cc`.
Todas usan el mismo operador de mutación (`change_mol_structure_prob` de `src/simfunc04.cc`):
cada molécula muta con probabilidad `mutation_rate_mol_cell`% y, si muta, se reescriben con un bit
al azar `mutation_rate_atom_mol`% de las posiciones de su forma y de su receptor de activación
(y del de inhibición si es inhibible). Ese operador está bien. Las diferencias están en cómo se
arma cada generación.

## Resumen

| Variante | Selección | Mutación | Cruce | Estado |
|----------|-----------|----------|-------|--------|
| `_0` | Truncamiento: queda el 60% mejor; el mejor pasa igual | El resto del 60% muta en su lugar; el 40% son mutantes del mejor | No tiene | Bien |
| `_1` | Truncamiento: pasa el 20% mejor | 60% mutantes de los que pasan; 20% mutantes de los últimos | No tiene, aunque el comentario decía 20% cruce | Corregido el comentario |
| `_2` | (μ+μ): de padres + hijos quedan los npop mejores | Un hijo mutado por padre | No tiene | Corregido un desborde |
| `_3` | Truncamiento: pasa el 20% mejor | 70% mutantes de los que pasan | 10%, de un punto, entre los mejores y los peores | Bien |
| `_4` | El mejor siempre pasa y el resto del 20% sale por ruleta | 60% mutantes de los que pasan | 20%, de un punto, entre sobrevivientes seguidos | Bien |
| `_5` | Igual que `_3`, evaluando en paralelo con OpenMP | Igual que `_3` | Igual que `_3` | Corregido: se caía |

## Errores corregidos

**`hypertrainp2_5.cc` se caía con un fallo de segmentación.** Dentro de la región paralela, las
variables del bucle (`p`, `ncurrmol`, `ncell`, `nmolp`, `totalnmol`) eran compartidas entre hilos,
así que cada hilo pisaba los índices de los otros. Además, la evaluación (`epoch_pop`) estaba
comentada, por lo que `epop` nunca se calculaba y la selección ordenaba basura. Ahora es un
`#pragma omp parallel for` con variables propias por iteración, un organismo, un arreglo auxiliar
y un vector de salidas por hilo, y una copia de `gd` por evaluación (porque `epoch_pop` la
modifica). El número de hilos sale de `OMP_NUM_THREADS` o de los núcleos disponibles. Con las
mismas semillas da exactamente los mismos resultados que `hypertrainp2_3` (probado con
poblaciones 10, 15 y 20 y con 1, 3 y 8 hilos).

**`hypertrainp2_2.cc` se desbordaba con poblaciones grandes.** Evalúa `2*npop` organismos por
época pero el arreglo `epop` tenía `MAXPOP` (1000) lugares, así que con `npop > 500` escribía
fuera del arreglo (con 800 da fallo de segmentación). Ahora tiene `2*MAXPOP`. También quité
`orgs_mut`, que se creaba y nunca se usaba. Con poblaciones de 500 o menos los resultados no
cambian.

**`hypertrainp2_1.cc` no tenía cruce.** El comentario decía "20% cruce", pero ese bloque solo
muta a los últimos del ranking anterior. Probé reemplazarlo por un cruce de un punto entre
`orgs[k]` y `orgs[k+1]`: con 20 semillas en paridad de 4 bits (población 10, 3000 épocas) acertó
el 100% solo en 8, contra 20 de 20 sin cruce. El cruce entre los mejores, que ya son casi iguales,
le quita a la población esos individuos que exploraban. Por eso dejé el algoritmo como estaba y
corregí el comentario para que diga lo que hace.

## Observaciones sin cambios

- `_0`: el bucle inicial copia el mismo organismo (el base mutado `npop` veces) a todos los
  sobrevivientes, así que la población arranca sin diversidad. Coincide con el comentario
  ("todos parten de un solo organismo base"), por eso no lo cambié.
- `_2`: el comentario dice "Programación genética", pero es una estrategia evolutiva (μ+μ) sin
  cruce. Agregué esa aclaración al comentario.
- `_3`: el cruce une a los mejores con los peores del ranking (`orgs[npop-contador-1]`). Es
  válido para mantener diversidad, pero con población 10 solo hay 1 hijo cruzado por época.
- Todas las variantes con cruce usan el mismo punto de corte para todos los hijos de una época.
- Una molécula que "muta" puede quedar igual, porque el bit nuevo es al azar. No es un error,
  pero el número que devuelve `change_mol_structure_prob` cuenta las moléculas elegidas, no las que cambiaron.
- En `src/hypertrainp2.cc` (fuera de esta carpeta), después del punto de corte cada molécula se
  copia de un organismo distinto elegido al azar (`rnd.Next` está dentro del bucle de moléculas).
  Eso es una mezcla de muchos padres, no un cruce de un punto. No lo cambié porque la versión en
  Java reproduce ese programa tal cual.

## Resultados

Paridad de 4 bits (`4bit/param4-2.txt`), población 10, hasta 3000 épocas, semillas 11, 22, 33, 44
y 55. Épocas hasta acertar el 100%:

| Variante | 11 | 22 | 33 | 44 | 55 | Mediana |
|----------|----|----|----|----|----|---------|
| `_0` | 285 | 106 | 1371 | 795 | 591 | 591 |
| `_1` | 230 | 632 | 2350 | 414 | 1804 | 632 |
| `_2` | 927 | 710 | 63 | 96 | 1298 | 710 (evalúa el doble por época) |
| `_3` | 853 | 356 | 1383 | 453 | 2842 | 853 |
| `_4` | 521 | 591 | 1406 | 2178 | 209 | 591 |
| `_5` | igual que `_3` | | | | | |

## Compilar

```
cd "Seminario 2 Codigos/Seminario 2"
make
./hypertrainp2_3 ../../4bit/param4-2.txt ../../4bit/data4parity 3000 res.txt 10
OMP_NUM_THREADS=4 ./hypertrainp2_5 ../../4bit/param4-2.txt ../../4bit/data4parity 3000 res.txt 10
```
