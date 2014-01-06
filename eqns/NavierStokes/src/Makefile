include ../../../make.inc

F90	= $(DARYL_F90)
FFLAGS	= $(DARYL_F90FLAGS)

CC	= $(DARYL_CC)
CFLAGS	= $(DARYL_CFLAGS)

LIBNAME = libns3d
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	=	NS3DDataIO.o \
		NS3DEquations.o \
		NS3DMultiphase.o \
		NS3DPhysics.o \
		NS3DResidu.o \
		NS3DDGTools.o \
		NS3DTurbulence.o \
		NS3DViscoelastic.o

FINCLUDE=	-I ../../../global/include/ \
		-I ../../../kernel/include/ \
		-I ../../../graph/include/ \
		-I ../../../linalg/include/ \
		-I ../../../pblms/include/ \
		-I ../../../tools/include/ \
		-I $(HSL_PATH)/include/

INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)
	
NS3DDataIO.o:./NS3DDataIO.f90 NS3DViscoelastic.o
	 $(F90) -c $(FFLAGS) ./NS3DDataIO.f90 $(FINCLUDE)
	 
NS3DEquations.o:./NS3DEquations.f90 NS3DPhysics.o NS3DMultiphase.o \
		NS3DResidu.o NS3DDGTools.o NS3DTurbulence.o
	 $(F90) -c $(FFLAGS) ./NS3DEquations.f90 $(FINCLUDE)

NS3DMultiphase.o:./NS3DMultiphase.f90
	 $(F90) -c $(FFLAGS) ./NS3DMultiphase.f90 $(FINCLUDE)
	 
NS3DPhysics.o:./NS3DPhysics.f90
	 $(F90) -c $(FFLAGS) ./NS3DPhysics.f90 $(FINCLUDE)
	 
NS3DResidu.o:./NS3DResidu.f90
	 $(F90) -c $(FFLAGS) ./NS3DResidu.f90 $(FINCLUDE)
	 
NS3DDGTools.o:./NS3DDGTools.f90
	 $(F90) -c $(FFLAGS) ./NS3DDGTools.f90 $(FINCLUDE)

NS3DTurbulence.o: ./NS3DTurbulence.f90
	 $(F90) -c $(FFLAGS) ./NS3DTurbulence.f90 $(FINCLUDE)

NS3DViscoelastic.o: ./NS3DViscoelastic.f90
	 $(F90) -c $(FFLAGS) ./NS3DViscoelastic.f90 $(FINCLUDE)

clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod
