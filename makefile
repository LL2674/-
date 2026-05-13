#######################################################################
#   make       ... compile 
#   make all   ... make stand-alone fortran file
#   make run   ... execute 
#   make clean ... cleaning (rm *.obj)
#   make tar.gz... make compressed file (tar+gzip)
########################################################################
TARGET=	run 

##########################################
# Compiler & optimization
FC= gfortran -O2 -ffree-line-length-none -finit-local-zero #-Wuninitialized -O


#LDFLAGS = -L/cern/pro/lib `/cern/pro/bin/cernlib` -L/usr/lib/ -lg2c
#LDFLAGS = -L/usr/lib `cernlib` -L/usr/lib/ -lmathlib -lpacklib
#LDFLAGS = -L/usr/lib64/cernlib/2006/lib/ -lmathlib -lpacklib

# For Debuging
FFLAGS= -g 
#FFLAGS	= -check all -O2
#FFLAGS = -check bounds
#########################################
# Sources
SRC =abcd.f90 main_23.f parcas_23.f sfm_23.f coales_23.f hadcas_23.f p_23.f analy.f eps09.f parini_23.f wigner.f gauss.f
#SRC=   1para.f90 2LSeq.f90 fcn.f90 main.f90 

# objects
OBJ =abcd.o main_23.o parcas_23.o sfm_23.o coales_23.o hadcas_23.o p_23.o analy.o eps09.o parini_23.o wigner.o gauss.o
#OBJ=   1para.o 2LSeq.o fcn.o main.o

%.o: %.f90
	$(FC) $(FFLAGS)  -c $<
########################################################################
$(TARGET): $(OBJ) makefile 
	$(FC) $(FFLAGS) $(OBJ) -o $(TARGET) $(LDFLAGS) 

clean	:
	rm -f *.o   *.mod  *.f90~
