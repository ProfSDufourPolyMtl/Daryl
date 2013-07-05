F90	= gfortran
FFLAGS 	= -O2 -m64 -ffixed-form

OBJS	= UserDefine.o

FINCLUDE= -I ../../global/include/
		
INCLUDE = ../include/

lib:  $(OBJS)
	cp *.mod $(INCLUDE)
	
UserDefine.o:./UserDefine.f90
	 $(F90) -c $(FFLAGS) ./UserDefine.f90 $(FINCLUDE)

clean:
	rm -f -r *.o *.mod $(INCLUDE)*.mod
