#!smake

CC		= mpicxx

CCOPT		= -c -O3  -I. -Wno-deprecated

MPI_DIR         = /opt/local

# OpenMP (libomp de MacPorts, mpicxx utilise clang)
OMP_FLAGS       = -Xpreprocessor -fopenmp -I$(MPI_DIR)/include/libomp
OMP_LIBS        = -L$(MPI_DIR)/lib/libomp -lomp

INCLUDE_PATH    = -I. -I$(MPI_DIR)/include
LIB_PATH        = -L. -L$(MPI_DIR)/lib \
                  -Wl,-rpath,$(MPI_DIR)/lib/libomp

LIBS            = $(LIB_PATH) $(OMP_LIBS) $(SOLVER_LIBS) -lm -lfftw3 -llapack -lblas

COMMON          = Array.o

# Solveur lineaire pour Poisson : MUMPS (comme PIC-3D)
SOLVER_LIBS     = -ldmumps -lmumps_common

#####################################################################

# code principal : geometrie et donnee initiale lues dans physics.dat
all : main

main : main.o $(COMMON)
	$(CC) $(INCLUDE_PATH) -o main main.o $(COMMON) $(LIBS)


#######################################################################
# compilation des fichiers principaux

main.o : main.cpp *.hpp
	   $(CC) $(CCOPT) $(OMP_FLAGS) $(INCLUDE_PATH) $<

# compilation du fichier array

Array.o : Array.cpp
	   $(CC) $(CCOPT) $(INCLUDE_PATH) Array.cpp


clean :
	\rm -rf *.o *.mod *~ main *.out *.vtk macro.* fxvx* fxy* phi*
menage :
	\rm -rf *.out *.vtk macro.* fxvx* fxy* phi*
