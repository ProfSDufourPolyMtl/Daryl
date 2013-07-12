F90	= gfortran
FFLAGS	= -O2 -m64 -ffixed-form

CC	= gcc
CFLAGS	= -O2 -m64

LIBNAME = libkernel
LIBRARY = $(LIBNAME).a

CPP	= g++
CPPFLAGS= -O2 -m64 
CPPINCLUDE= -I../../dep/ANN/include/
ARFLAGS = crsu

OBJS	=	Element.o \
		Mesh.o \
		NodalInterpolation.o \
		Quadrature.o \
		TimeScheme.o \
		Transform.o \
		VectorialInterpolation.o \
		ANNWrapper.o

FINCLUDE=	-I ../../global/include/ \
		-I ../../linalg/include/ \
		-I ../../graph/include/ \
		-I ../../pblms/include

INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)

Element.o:./Element.f90 
	 $(F90) -c $(FFLAGS) ./Element.f90 $(FINCLUDE)

Mesh.o:./Mesh.f90 Element.o Quadrature.o Transform.o \
	NodalInterpolation.o VectorialInterpolation.o
	 $(F90) -c $(FFLAGS) ./Mesh.f90 $(FINCLUDE)

NodalInterpolation.o:./NodalInterpolation.f90
	 $(F90) -c $(FFLAGS) ./NodalInterpolation.f90 $(FINCLUDE)
	 
Quadrature.o:./Quadrature.f90
	 $(F90) -c $(FFLAGS) ./Quadrature.f90 $(FINCLUDE)
	 
TimeScheme.o:./TimeScheme.f90
	 $(F90) -c $(FFLAGS) ./TimeScheme.f90 $(FINCLUDE)
	 
Transform.o:./Transform.f90 
	 $(F90) -c $(FFLAGS) ./Transform.f90 $(FINCLUDE)
	 
VectorialInterpolation.o:./VectorialInterpolation.f90 \
			NodalInterpolation.o
	 $(F90) -c $(FFLAGS) ./VectorialInterpolation.f90 $(FINCLUDE)

ANNWrapper.o:./ANNWrapper.cpp
	 $(CPP) -c $(CPPFLAGS) ./ANNWrapper.cpp $(CPPINCLUDE)

clean:
	 rm -f -r *.o *.mod

purge: 
	 rm -f -r *.o *.mod $(LIB)/*.a $(INCLUDE)/*.mod
