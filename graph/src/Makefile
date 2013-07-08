F90 	= gfortran
FFLAGS 	= -O2 -m64 -ffixed-form

LIBNAME = libgraph
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	= 	EdgeGraph.o \
		FaceGraph.o

FINCLUDE= 	-I ../../global/include/ \
		-I ../../linalg/include/

INCLUDE = ../include/

LIB 	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)

EdgeGraph.o:./EdgeGraph.f90
	 $(F90) -c $(FFLAGS) ./EdgeGraph.f90 $(FINCLUDE)

FaceGraph.o:./FaceGraph.f90
	 $(F90) -c $(FFLAGS) ./FaceGraph.f90 $(FINCLUDE)

clean:
	 rm -f -r *.o *.mod

purge: 
	 rm -f -r *.o *.mod $(LIB)/*.a $(INCLUDE)/*.mod
