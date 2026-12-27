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
