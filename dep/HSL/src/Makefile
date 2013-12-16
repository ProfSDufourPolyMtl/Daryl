# Make file genere pas fmkmf.sh
# Complete et modifie par Roland Rivard 2008
# F90 = gfortran
# FFLAGS = -O2 -m64 #-vec-report0 #-warn all -g #
include ../../../make.inc

F90	= $(DARYL_F90)
FFLAGS	= -O2 -m64

LDFLAGS = 

LIBNAME = libHSL
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS = mc54ad.o mc55ad.o ma57d.o ma57d.o ma57ad.o zd11d.o fd15ad.o \
	mc34ad.o mc47ad.o mc64ad.o mc71ad.o mc59ad.o mc21ad.o zd12.o \
	mc60.o ma38.o ma41.o ma42.o mi11.o mi12.o mi15.o mi21.o mi23.o \
	mi25.o mi26.o

MODULES = hsl_ma57_double.mod hsl_zd11_double.mod

INCLUDE = ../include/

LIB = ../lib/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp *.mod $(INCLUDE); cp $(LIBRARY) $(LIB)


ma57d.o:./ma57d.f90 ma57ad.o zd11d.o fd15ad.o mc34ad.o mc47ad.o \
	   mc64ad.o mc71ad.o mc59ad.o mc21ad.o 
	 $(F90) -c $(FFLAGS) ./ma57d.f90

mc60.o:./mc60.f zd12.o fd15ad.o
	 $(F90) -c $(FFLAGS) ./mc60.f

ma38.o:./ma38.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./ma38.f

ma41.o:./ma41.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./ma41.f

ma42.o:./ma42.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./ma42.f

mi11.o:./mi11.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./mi11.f

mi12.o:./mi12.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./mi12.f

mi15.o:./mi15.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./mi15.f

mi21.o:./mi21.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./mi21.f

mi23.o:./mi23.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./mi23.f

mi24.o:./mi24.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./mi24.f

mi25.o:./mi25.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./mi25.f

mi26.o:./mi26.f fd15ad.o zd12.o
	 $(F90) -c $(FFLAGS) ./mi26.f

zd11d.o:./zd11d.f90
	 $(F90) -c $(FFLAGS) ./zd11d.f90

zd12.o:./zd12.f
	$(F90) -c $(FFLAGS) ./zd12.f

ma57ad.o:./ma57ad.f
	 $(F90) -c $(FFLAGS) ./ma57ad.f

fd15ad.o:./fd15ad.f
	 $(F90) -c $(FFLAGS) ./fd15ad.f

mc34ad.o:./mc34ad.f
	 $(F90) -c $(FFLAGS) ./mc34ad.f

mc47ad.o:./mc47ad.f
	 $(F90) -c $(FFLAGS) ./mc47ad.f

mc64ad.o:./mc64ad.f
	 $(F90) -c $(FFLAGS) ./mc64ad.f

mc71ad.o:./mc71ad.f
	 $(F90) -c $(FFLAGS) ./mc71ad.f

mc54ad.o:./mc54ad.f
	 $(F90) -c $(FFLAGS) ./mc54ad.f

mc55ad.o:./mc55ad.f
	 $(F90) -c $(FFLAGS) ./mc55ad.f

mc59ad.o:./mc59ad.f
	 $(F90) -c $(FFLAGS) ./mc59ad.f

mc21ad.o:./mc21ad.f
	 $(F90) -c $(FFLAGS) ./mc21ad.f

# This entry allows you to type " make clean " to get rid of
# all object and module files
clean:
	 rm -f -r f_{files,modd}* *.o *.mod *.M *.d V*.inc \
	 *.vo  V*.f *.dbg album F.err

purge: 
	 rm -f -r f_{files,modd}* *.o *.mod *.M *.d V*.inc \
	 *.vo  V*.f *.dbg $(LIBRARY) album F.err
