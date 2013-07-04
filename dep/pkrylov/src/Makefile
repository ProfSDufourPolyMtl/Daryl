# Make file genere pas fmkmf.sh
# Complete et modifie par Roland Rivard 2008
F90 = gfortran
FFLAGS = -O2 -m64 #-vec-report0 -nowarn #-warn all -g #

LDFLAGS = 

FINCLUDE = -I ../../HSL/include/

LIBNAME = libpkrylov
LIBRARY = $(LIBNAME).a

ARFLAGS = crsu

OBJS = pbcgstab_proj.o ptfqmr_proj.o pcgs_proj.o pcg_proj.o precision.o projection_ma57.o 

MODULES = dopbcgstab.mod  doptfqmr.mod dopcgs.mod dopcg.mod precision.mod  projection_ma57.mod

LIB = ../lib/

INCLUDE = ../include/

lib:  $(OBJS)
	@ar $(ARFLAGS) $(LIBRARY) $(OBJS)
	cp $(MODULES) $(INCLUDE); cp $(LIBRARY) $(LIB);

pbcgstab_proj.o:./pbcgstab_proj.f90 precision.o projection_ma57.o
	 $(F90) -c $(FFLAGS) ./pbcgstab_proj.f90 $(FINCLUDE)

ptfqmr_proj.o:./ptfqmr_proj.f90  precision.o projection_ma57.o
	 $(F90) -c $(FFLAGS) ./ptfqmr_proj.f90 $(FINCLUDE)

pcgs_proj.o:./pcgs_proj.f90  precision.o projection_ma57.o
	 $(F90) -c $(FFLAGS) ./pcgs_proj.f90 $(FINCLUDE)

pcg_proj.o:./pcg_proj.f90  precision.o projection_ma57.o
	$(F90) -c $(FFLAGS) ./pcg_proj.f90 $(FINCLUDE)

precision.o:./precision.f90
	 $(F90) -c $(FFLAGS) ./precision.f90

projection_ma57.o:./projection_ma57.f90 precision.o 
	 $(F90) -c $(FFLAGS) ./projection_ma57.f90 $(FINCLUDE)


# This entry allows you to type " make clean " to get rid of
# all object and module files
clean:
	 rm -f -r f_{files,modd}* *.o *.mod *.M *.d V*.inc *.a \
	 *.vo  V*.f *.dbg album F.err

purge: 
	 rm -f -r f_{files,modd}* *.o *.mod *.M *.d V*.inc *.a \
	 *.vo  V*.f *.dbg $(LIBRARY) album F.err
