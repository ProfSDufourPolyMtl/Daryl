F90	= gfortran
FFLAGS	= -O2 -m64 -ffixed-form

LIBNAME = libns3d
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	=	NS3DMultiphase.o \
			NS3DTurbulence.o

FINCLUDE=	-I../../../global/include/ \
		-I../../../kernel/include/ \
		-I ../../../linalg/include/ \
		-I../../../pblms/include/

INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)

NS3DMultiphase.o:./NS3DMultiphase.f90
	 $(F90) -c $(FFLAGS) ./NS3DMultiphase.f90 $(FINCLUDE)

NS3DTurbulence.o: ./NS3DTurbulence.f90
	 $(F90) -c $(FFLAGS) ./NS3DTurbulence.f90 $(FINCLUDE)



clean:
	 rm -f -r *.o *.mod

purge: 
	 rm -f -r *.o *.mod $(LIB)/*.a $(INCLUDE)/*.mod
