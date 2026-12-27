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
