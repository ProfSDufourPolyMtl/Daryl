F90 	= gfortran
FFLAGS 	= -O2 -m64 -ffixed-form

LDFLAGS = 

LIBNAME = libglobal
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS 	= 	Constant.o \
		IOStream.o \
		Error.o \
		ServiceFunction.o \
		TypeExtension.o

INCLUDE = ../include/

LIB 	= ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)


Constant.o:./Constant.f90
	 $(F90) -c $(FFLAGS) ./Constant.f90

IOStream.o:./IOStream.f90
	 $(F90) -c $(FFLAGS) ./IOStream.f90

Error.o:./Error.f90 IOStream.o
	 $(F90) -c $(FFLAGS) ./Error.f90
	 
ServiceFunction.o:./ServiceFunction.f90 IOStream.o
	 $(F90) -c $(FFLAGS) ./ServiceFunction.f90
	 
TypeExtension.o:./TypeExtension.f90
	 $(F90) -c $(FFLAGS) ./TypeExtension.f90

# This entry allows you to type " make clean " to get rid of
# all object and module files
clean:
	 rm -f -r *.o *.mod *.a

purge: 
	 rm -f -r *.o *.mod *.a $(LIB)/*.a $(INCLUDE)/*.mod
