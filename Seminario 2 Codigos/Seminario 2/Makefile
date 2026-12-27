# Compila las variantes del Seminario 2 con las librerias de ../../src.
#   make            -> hypertrainp2_0 ... hypertrainp2_5
#   make clean
SRC      = ../../src
CXX      = g++
CXXFLAGS = -O3 -I$(SRC)
LIBS     = $(SRC)/filemag04.cc $(SRC)/simfunc04.cc $(SRC)/objects.cc $(SRC)/cran32.cc $(SRC)/misc.cc
PROGS    = hypertrainp2_0 hypertrainp2_1 hypertrainp2_2 hypertrainp2_3 hypertrainp2_4 hypertrainp2_5

all: $(PROGS)

hypertrainp2_%: hypertrainp2_%.cc $(LIBS)
	$(CXX) $(CXXFLAGS) -o $@ $< $(LIBS)

# La variante 5 evalua la poblacion en paralelo con OpenMP.
hypertrainp2_5: hypertrainp2_5.cc $(LIBS)
	$(CXX) $(CXXFLAGS) -fopenmp -o $@ $< $(LIBS)

clean:
	rm -f $(PROGS)

.PHONY: all clean
