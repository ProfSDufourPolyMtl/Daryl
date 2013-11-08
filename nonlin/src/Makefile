F90	= gfortran
FFLAGS 	= -cpp -O2 -m64 -ffixed-form

LIBNAME = libnonlin
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	= NonLinSolver.o


FINCLUDE= 	-I ../../global/include/ \
		-I ../../linalg/include/ \
		-I ../../tools/include/ \
		-I ../../pblms/include/ \
		-I ../../kernel/include/ \
		-I ../../eqns/Maxwell/include/ \
		-I ../../eqns/NavierStokes/include/
		
INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)
	
NonLinSolver.o:./NonLinSolver.f90
	 $(F90) -c $(FFLAGS) ./NonLinSolver.f90 $(FINCLUDE)

clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod
