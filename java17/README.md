# Hypernetwork en Java 17

Versión en Java de los seis programas en C++ de `src/`. Con las mismas semillas,
cada programa escribe exactamente los mismos archivos que el original.

| Programa C++   | Clase Java                | Qué hace |
|----------------|---------------------------|----------|
| `hypertrain2`  | `hypernetwork.HyperTrain2`  | Escalada con un solo organismo: muta, evalúa y se queda con el cambio si no empeora. |
| `hypertrain22` | `hypernetwork.HyperTrain22` | Igual, con tasa de mutación que se ajusta tras 1500 épocas sin mejorar. |
| `hypertrainp`  | `hypernetwork.HyperTrainP`  | El mejor organismo más `npop - 1` mutantes suyos en cada época. |
| `hypertrainp2` | `hypernetwork.HyperTrainP2` | Algoritmo genético: 20% pasa, 60% muta, 20% se cruza. |
| `hypertrainp3` | `hypernetwork.HyperTrainP3` | Como el anterior, con selección por ruleta. |
| `hypertrainp2_4` (Seminario 2) | `hypernetwork.HyperTrainGA` | Algoritmo genético con torneo, cruce por célula y caché (ver abajo). No reproduce al original número por número. |
| `hypertrainpm` | `hypernetwork.HyperTrainPMemetic` | Memético: islas de hypertrainp y un paso genético entre ellas (ver abajo). |
| `hypertrainpi` | `hypernetwork.HyperTrainPIslands` | Modelo de islas: varios hypertrainp en paralelo que migran en anillo (ver abajo). |
| `hypertraingai` | `hypernetwork.HyperTrainGAIslands` | Modelo de islas: varios hypertrainga en paralelo que intercambian a sus mejores (ver abajo). |
| (paralelo)     | `hypernetwork.HyperTrainGAParallel` | El mismo algoritmo que `HyperTrainGA`, evaluando en varios hilos (ver abajo). |
| `hypertest`    | `hypernetwork.HyperTest`    | Evalúa el organismo guardado en `<parámetros>-organism.txt`. |

## Compilar

Necesitas un JDK 17 o más nuevo y Gradle 8.

```
cd java17
gradle build
```

Esto compila, corre las pruebas y deja `build/libs/hypernetwork.jar`.

Sin Gradle también funciona con `javac`:

```
cd java17
mkdir -p out
javac -d out $(find src/main/java -name '*.java')
```

## Correr

Los argumentos son los mismos que los del programa en C++, con su nombre delante:

```
cd 4bit
java -jar ../java17/build/libs/hypernetwork.jar hypertrainp2 param4-2.txt data4parity 10000 res-p2 10
java -jar ../java17/build/libs/hypernetwork.jar hypertest param4-2.txt data4parity 1
```

Con `javac` se usa `java -cp ../java17/out hypernetwork.Main` en lugar de `java -jar ...`.

| Programa | Argumentos |
|----------|------------|
| `hypertrain2`, `hypertrain22` | `parametros datos #epocas resultado [1 = mostrar aprendizaje, 2 = dibujar]` |
| `hypertrainp`, `hypertrainp2`, `hypertrainp3` | `parametros datos #epocas resultado #poblacion [1 o 2]` |
| `hypertest` | `parametros datos modo(1 o 2)` |

Cada entrenador guarda el mejor organismo en `<parametros>-organism.txt`, que es lo que lee `hypertest`.
Para repetir una corrida exacta, cambia `seeds clock clock` del archivo de parámetros por dos números, por ejemplo `seeds 12345 67890`.

## Algoritmo genético avanzado (`hypertrainga`)

`HyperTrainGA` parte de `Seminario 2 Codigos/Seminario 2/hypertrainp2_4.cc` (elitismo, mutación,
cruce y mutación adaptativa) y cambia las piezas que hacían gastar más evaluaciones. Es de un solo
hilo, sin paralelismo.

- **Caché de aptitud:** la simulación es determinista, así que un organismo que ya se evaluó (un
  élite que pasa igual o un hijo idéntico a otro) no se vuelve a simular.
- **Selección por torneo** de 3 en vez de ruleta. Como todas las aptitudes están entre 0.5 y 1,
  la ruleta le da casi la misma probabilidad a todos.
- **Cruce uniforme por célula:** cada célula del hijo viene entera de uno de los dos padres, así no
  se separan moléculas que trabajan juntas. Siempre con dos padres distintos.
- **Mutación después del cruce**, con el mismo operador del original.
- **Deriva neutral:** si dos organismos empatan, gana el más nuevo, para que la búsqueda siga
  avanzando en las mesetas.
- **Inmigrantes:** tras 2000 épocas sin mejorar, el 30% peor se reemplaza por mutaciones fuertes
  del mejor. La mutación adaptativa de `hypertrainp2_4` se mantiene.

Se corre con los mismos argumentos que `hypertrainp3`, y `hypertest` lee su organismo igual:

```
java -jar build/libs/hypernetwork.jar hypertrainga param4-2.txt data4parity 10000 res-ga 10
java -jar build/libs/hypernetwork.jar hypertrainga param4-2.txt data4parity 10000 res-ga 10 1   # muestra cada época
```

El archivo de resultados tiene el mismo formato y agrega `## Evaluations` (organismos simulados).
Cada parámetro se puede cambiar con `-D`, por ejemplo
`java -Dga.tournament=2 -Dga.crossover=0.5 -jar ...`: `elite` (0.10), `crossover` (0.70),
`tournament` (3), `adapt` (1000), `immigrantEvery` (2000), `immigrants` (0.30) y
`maxEvaluations` (0, sin límite).

Comparación con `hypertrainp2_4` en C++, población 10:

| Problema | hypertrainp2_4 | hypertrainga |
|----------|----------------|--------------|
| Paridad 4 bits, 20 semillas, hasta 5000 épocas | 18 de 20 resueltas, mediana 9895 evaluaciones | 20 de 20, mediana 5763 evaluaciones |
| Paridad 6 bits, 8 semillas, 30 000 evaluaciones | 0 resueltas, mediana 0.875 | 3 resueltas, mediana 0.875 |
| Multiplicador 2x2, 8 semillas, 30 000 evaluaciones | 0 resueltas, mediana 0.906 | 0 resueltas, mediana 0.922 |

## Versión paralela (`hypertraingap`)

`HyperTrainGAParallel` es el mismo algoritmo que `hypertrainga`, pero evalúa los organismos de
cada generación en varios hilos con un `ForkJoinPool` (un hilo por núcleo). Cada hilo tiene su propia
copia del organismo, del arreglo auxiliar, de las salidas y de los datos globales, así que no
comparten nada mientras simulan. La caché se consulta antes y se llena después, en el hilo
principal, y los organismos repetidos de una generación se simulan una sola vez.

Con las mismas semillas da **exactamente la misma corrida** que `hypertrainga`, con cualquier número
de hilos. La selección, el cruce y la mutación se quedan en el hilo principal porque usan menos del
2% del tiempo; con `-Dga.parallelBreeding=true` también van en paralelo, con un generador aleatorio
por hijo, pero entonces la corrida ya no es la de `hypertrainga`.

```
java -jar build/libs/hypernetwork.jar hypertraingap param4-2.txt data4parity 10000 res-gap 10
java -Dga.threads=2 -jar build/libs/hypernetwork.jar hypertraingap ...   # número de hilos
```

El archivo de resultados agrega `## Time (ms)` con el tiempo de evaluación, selección, cruce y
mutación. Medido en una máquina de 4 núcleos (semilla 201, mejor de 2 corridas):

| Caso | Secuencial | 2 hilos | 4 hilos | 4 hilos + cruce y mutación en paralelo |
|------|-----------:|--------:|--------:|---------------------------------------:|
| Paridad 6 bits, población 10, 400 épocas | 4.2 s | 2.8 s | 2.2 s | 2.0 s |
| Paridad 6 bits, población 40, 100 épocas | 4.0 s | 2.7 s | 1.9 s | 1.9 s |
| SubDataSet1, población 10, 15 épocas | 2.8 s | 1.9 s | 1.5 s | 1.4 s |
| SubDataSet1, población 40, 4 épocas | 2.5 s | 1.6 s | 1.3 s | 1.2 s |

Por partes, en la corrida secuencial de 6 bits con población 10: evaluación 3949 ms, mutación 50 ms,
cruce 8 ms y selección 2 ms. Por eso lo que se paraleliza es la evaluación. En esa máquina, cuatro
corridas secuenciales independientes al mismo tiempo rinden solo 2.6 veces más que una, y la
evaluación en paralelo llega a entre 1.9 y 2.3 veces con 4 hilos, cerca de ese techo.

## Modelo de islas con hypertrainp (`hypertrainpi`)

`HyperTrainPIslands` corre varias copias de hypertrainp a la vez, una por isla, cada una en su hilo
y con su propio generador aleatorio. Cada isla guarda su mejor organismo, hace `#población - 1`
mutantes por época y se queda con el mejor, igual que hypertrainp.

Cada `intervalo` épocas las islas migran en anillo: la isla k recibe una copia del mejor organismo de
la isla k-1, lo cruza con el suyo célula por célula (cruce uniforme) y se queda con el mejor de los
tres: el suyo, el que llegó o el hijo. Si hay empate se queda con el suyo.

```
java -cp out hypernetwork.Main hypertrainpi param6-1.txt data6parity 1600 res-pi 10 4 20 1
#                                           parámetros  datos      épocas resultados población islas intervalo [1 = ver]
```

Con 1 isla da exactamente la misma corrida que `hypertrainp` con las mismas semillas. Con varias islas,
la misma semilla da la misma corrida aunque cambie el número de núcleos. Con la opción 1 muestra en cada
época el mejor de cada isla y el mejor de todas. El archivo de resultados guarda el mejor de todas por
época y al final el número de islas, de migraciones, el mejor de cada isla y las evaluaciones.

Comparación en una máquina de 4 núcleos, población 10, 4 islas e intervalo 20:

| Caso | hypertrainp | 4 islas, mismas épocas | hypertrainp con 4 veces las épocas |
|------|------------:|-----------------------:|-----------------------------------:|
| Paridad 6 bits, 400 épocas, 6 semillas | 0 resueltas, mediana 0.75, 5 s | 1 resuelta, mediana 0.81, 6 s | 0 resueltas, mediana 0.875, 20 s |
| Paridad 6 bits, 1600 épocas, 6 semillas | 0 resueltas, mediana 0.875, 20 s | 4 resueltas, entre 5 y 27 s | (no medido) |
| SubDataSet1, 100 épocas, 3 semillas | 0.633 / 0.669 / 0.646, 21 s | 0.704 / 0.685 / 0.685, 24 s | 0.679 / 0.711 / 0.695, 79 s |

Con el mismo tiempo, las islas aprenden más que hypertrainp; en SubDataSet1 llegan en unos 24 s a lo que
hypertrainp logra en unos 80 s.

## Modelo de islas con hypertrainga (`hypertraingai`)

`HyperTrainGAIslands` corre varias copias de hypertrainga a la vez. Cada isla guarda su propia población
de `#población` individuos de una generación a la siguiente, con élite, selección por torneo, cruce por
célula, mutación adaptativa, inmigrantes y caché, igual que hypertrainga. Cada isla corre en su hilo y
tiene su propio generador aleatorio, con las mismas semillas derivadas que `hypertrainpi`.

Cada `intervalo` generaciones, cada isla manda copias de sus mejores individuos a la siguiente del anillo,
donde reemplazan a los peores. Desde ahí compiten en los torneos y se cruzan como cualquier otro. Por
defecto migra 1 individuo; `-Dga.migrants=N` lo cambia.

```
java -cp out hypernetwork.Main hypertraingai param6-1.txt data6parity 1600 res-gai 10 4 20 1
#                                            parámetros  datos      épocas resultados población islas intervalo [1 = ver]
```

Con 1 isla da exactamente la misma corrida que `hypertrainga` con las mismas semillas.

Comparación en una máquina de 4 núcleos, población 10, 4 islas e intervalo 20:

| Caso | hypertrainga | 4 islas de hypertrainga | 4 islas de hypertrainp |
|------|-------------:|------------------------:|-----------------------:|
| Paridad 6 bits, 1600 épocas, 6 semillas | 1 resuelta, 15 a 24 s | 2 resueltas, 10 a 32 s | 4 resueltas, 5 a 27 s |
| SubDataSet1, 100 épocas, 3 semillas | 0.749 / 0.648 / 0.699, 20 s | 0.749 / 0.669 / 0.686, 25 s | 0.704 / 0.685 / 0.685, 24 s |

En estas pruebas las islas de hypertrainga no superan con claridad a un solo hypertrainga, y en 6 bits
las islas de hypertrainp resolvieron más. Migrar cada 5 generaciones o mandar 2 individuos no resolvió
ninguna de las corridas que faltaban. Son pocas semillas, así que las diferencias pueden ser ruido.

## Islas de hypertrainp con paso genético (`hypertrainpm`)

`HyperTrainPMemetic` es un algoritmo memético: mezcla la búsqueda local de hypertrainp con un paso de
algoritmo genético.

1. Cada una de las `#islas` islas corre hypertrainp sobre su propio organismo durante `intervalo` épocas,
   todas a la vez, cada una en su hilo y con su propio generador aleatorio.
2. El mejor organismo de cada isla forma una población de `#islas` individuos. Esa población pasa por una
   generación de algoritmo genético, como en hypertrainga: el mejor pasa sin cambios (élite) y los demás
   salen de selección por torneo, cruce por célula y mutación.
3. Los hijos son los nuevos organismos de partida de las islas, y se vuelve al paso 1.

El mejor organismo encontrado se guarda aparte, así que un paso genético que produce hijos peores no lo
pierde. La corrida para cuando una isla llega al error mínimo o se acaban las épocas.

```
java -cp out hypernetwork.Main hypertrainpm param6-1.txt data6parity 1600 res-pm 10 10 20 1
#                                           parámetros  datos      épocas resultados población islas intervalo [1 = ver]
```

Comparación con 10 islas, población 10 e intervalo 20, en una máquina de 4 núcleos:

| Caso | `hypertrainpm` | `hypertrainpi` con 10 islas |
|------|---------------:|----------------------------:|
| Paridad 6 bits, 1600 épocas, 6 semillas | 3 resueltas, 25 a 66 s | 5 resueltas, 10 a 47 s |
| SubDataSet1, 100 épocas, 3 semillas | 0.721 / 0.701 / 0.701, 51 a 56 s | 0.705 / 0.745 / 0.730, 53 a 55 s |

En estas pruebas `hypertrainpi` aprendió mejor. El paso genético reemplaza los organismos de las islas por
hijos que todavía no se adaptaron, y la búsqueda local tiene que empezar de nuevo desde ellos. Son pocas
semillas, así que las diferencias pueden ser ruido.

## Comprobar que da lo mismo que C++

```
java17/scripts/compare_with_cpp.sh
```

El script (desde la raíz del repositorio, con `g++` y `make`) compila las dos versiones, corre 17 casos
con semillas fijas en paridad de 4 y 6 bits, el multiplicador 2x2 y `SubDataSet1`, y compara el archivo
de resultados, el organismo guardado, la salida en pantalla y la de `hypertest`. Solo ignora las líneas
de tiempo de ejecución y fecha.

Las pruebas de `gradle test` hacen lo mismo con salidas de C++ guardadas en `src/test/resources/golden`.

## Diferencias que quedan

- Las líneas `## Runtime`, `## Started at` y similares dependen del reloj.
- El modo de dibujo (`2`) genera los mismos scripts Perl/Tk en `plotorg/` y los ejecuta igual que C++; si Perl/Tk
  no está instalado, el script falla y el programa sigue, como en el original.
