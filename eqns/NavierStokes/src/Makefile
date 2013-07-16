F90	= gfortran
FFLAGS	= -O2 -m64 -ffixed-form

CPP	= g++
CPPFLAGS= -O2 -m64 
CPPINCLUDE= -I ../../../dep/ANN/include/

LIBNAME = libns3d
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	=	NS3DDataIO.o \
		NS3DEquations.o \
		NS3DMultiphase.o \
		NS3DPhysics.o \
		NS3DResidu.o \
		NS3DTurbulence.o \
		ANNWrapper.o

FINCLUDE=	-I ../../../global/include/ \
		-I ../../../kernel/include/ \
		-I ../../../linalg/include/ \
		-I ../../../pblms/include/ \
		-I ../../../tools/include/

INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)
	
NS3DDataIO.o:./NS3DDataIO.f90
	 $(F90) -c $(FFLAGS) ./NS3DDataIO.f90 $(FINCLUDE)
	 
NS3DEquations.o:./NS3DEquations.f90 NS3DPhysics.o NS3DMultiphase.o \
		NS3DResidu.o NS3DTurbulence.o
	 $(F90) -c $(FFLAGS) ./NS3DEquations.f90 $(FINCLUDE)

NS3DMultiphase.o:./NS3DMultiphase.f90
	 $(F90) -c $(FFLAGS) ./NS3DMultiphase.f90 $(FINCLUDE)
	 
NS3DPhysics.o:./NS3DPhysics.f90
	 $(F90) -c $(FFLAGS) ./NS3DPhysics.f90 $(FINCLUDE)
	 
NS3DResidu.o:./NS3DResidu.f90
	 $(F90) -c $(FFLAGS) ./NS3DResidu.f90 $(FINCLUDE)

NS3DTurbulence.o: ./NS3DTurbulence.f90
	 $(F90) -c $(FFLAGS) ./NS3DTurbulence.f90 $(FINCLUDE)
	 
ANNWrapper.o:./ANNWrapper.cpp
	 $(CPP) -c $(CPPFLAGS) ./ANNWrapper.cpp $(CPPINCLUDE)

clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod
