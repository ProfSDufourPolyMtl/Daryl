F90	= gfortran
FFLAGS 	= -O2 -m64 -ffixed-form

ARFLAGS = crsu

LIBNAME = libuserdef
LIBRARY = $(LIBNAME).a

OBJS	= UserDefine.o

FINCLUDE= -I ../../global/include/
		
INCLUDE = ../include/

LIB 	= ../lib/

UserDefine.o:./UserDefine.f90
	 $(F90) -c $(FFLAGS) ./UserDefine.f90 

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)

clean:
	rm -f -r *.o *.mod $(LIB)*.a $(INCLUDE)*.mod
