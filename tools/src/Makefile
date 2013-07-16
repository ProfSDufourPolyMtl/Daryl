F90	= gfortran
FFLAGS	= -O2 -m64 -ffixed-form
FINCLUDE=	-I ../../global/include/ \
		-I ../../linalg/include/ \
		-I ../../graph/include/ \
		-I ../../pblms/include/ \
		-I ../../kernel/include/ \
		-I ../../dep/HSL/include/

CPP	= g++
CPPFLAGS= -O2 -m64 
CPPINCLUDE= -I../../dep/ANN/include/

LIBNAME = libtools
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS	=	DerivativeRecovery.o \
			Fitting.o 

INCLUDE = ../include/

LIB	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)

DerivativeRecovery.o:./DerivativeRecovery.f90 Fitting.o 
	 $(F90) -c $(FFLAGS) ./DerivativeRecovery.f90 $(FINCLUDE)

Fitting.o:./Fitting.f90
	 $(F90) -c $(FFLAGS) ./Fitting.f90 $(FINCLUDE)

clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod
