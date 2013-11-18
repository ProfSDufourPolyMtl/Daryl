#------------------------------------------------------
# Makefile : Construction complete de Daryl et de ses
# 	     dependences.
#------------------------------------------------------
include rules.mk

default: rules deps pstprc daryl

rules:
# On genere le fichier de regles de compilation.
	@rm -f rules.inc
	@touch rules.inc
	@rm -f rules.py
	@touch rules.py
ifeq ($(PARDISO_MKL),1)
	@echo "#define PARDISO_"        > rules.inc
	@echo "#define PARDISO_MKL_"   >> rules.inc
	@echo "PARDISO_MKL = 1"        >> rules.py
else
	@echo "PARDISO_MKL = 0"        >> rules.py
endif 

ifeq ($(PARDISO_PRJ),1)
	@echo "#define PARDISO_"        > rules.inc
	@echo "#define PARDISO_PRJ_"   >> rules.inc
	@echo "PARDISO_PRJ = 1"        >> rules.py
else
	@echo "PARDISO_PRJ = 0"        >> rules.py
endif  

ifeq ($(HSL),1)
	@echo "#define HSL_"           >> rules.inc
	@echo "HSL = 1"                >> rules.py
  ifeq ($(PROJ_KRYLOV),1)
	@echo "#define PROJ_KRYLOV_"   >> rules.inc
	@echo "PROJ_KRYLOV = 1"        >> rules.py
  else
	@echo "PROJ_KRYLOV = 0"        >> rules.py
  endif
else
	@echo "HSL = 0"                >> rules.py
	@echo "PROJ_KRYLOV = 0"        >> rules.py
endif

ifeq ($(NAVIER_STOKES),1)
	@echo "#define NAVIER_STOKES_" >> rules.inc
	@echo "NAVIER_STOKES = 1"      >> rules.py
else
	@echo "NAVIER_STOKES = 0"      >> rules.py
endif

ifeq ($(MAXWELL),1)
	@echo "#define MAXWELL_"       >> rules.inc
	@echo "MAXWELL = 1"            >> rules.py
else
	@echo "MAXWELL = 0"            >> rules.py
endif
	@cp rules.py main/
	@cp rules.py tests/

deps: 
ifeq ($(MPI),1)
	(cd dep/mpi; make)
endif
	(cd dep/ANN; rm -f bin lib; mkdir bin lib; make unix-g++)
ifeq ($(METIS),1)
	(cd dep/metis; make)
#	(cd dep/ParMetisSrc; make config; make install)
endif
	(cd dep/SuiteSparse; make library)
ifeq ($(HSL),1)
	(cd dep/HSL/src; make)
endif
	(cd dep/BLAS/BLAS; make)
	(cd dep/lapack; make)

daryl: 
	(cd global/src; make clean; make)
	(cd linalg/src; make clean; make)
	(cd graph/src; make clean; make)
	(cd pblms/default; make clean; make)
	(cd kernel/src; make clean; make)
ifeq ($(HSL),1)
	(cd tools/src; make clean; make)
endif
ifeq ($(NAVIER_STOKES),1)
	(cd eqns/NavierStokes/src; make clean; make)
endif
ifeq ($(MAXWELL),1)
	(cd eqns/Maxwell/src; make clean; make)	
endif
	(cd nonlin/src; make clean; make)

mx3d:
	(cd eqns/Maxwell/src; make clean; make)
	(cd nonlin/src; make clean; make)
	
ns3d:
ifeq ($(NAVIER_STOKES),1)
	(cd eqns/NavierStokes/src; make clean; make)
endif
	(cd nonlin/src; make clean; make)
	
pstprc: 
	(cd postproc/src; make; make install)

test:
	(cd tests; python DarylTest.py)

clean:
ifeq ($(MPI),1)
	(cd dep/mpi; make clean)
endif
	(cd dep/ANN; make clean)
ifeq ($(METIS),1)
	(cd dep/metis; make clean)
#	(cd dep/ParMetisSrc; make distclean)
endif
	(cd dep/SuiteSparse; make clean)
ifeq ($(HSL),1)
	(cd dep/HSL/src; make clean)
endif
	(cd dep/BLAS/BLAS; make clean)
	(cd dep/lapack; make clean)
	(cd postproc/src; make clean)
	(cd global/src; make clean)
	(cd linalg/src; make clean)
	(cd graph/src; make clean)
	(cd pblms/default; make clean)
	(cd kernel/src; make clean)
ifeq ($(HSL),1)
	(cd tools/src; make clean)
endif 

ifeq ($(MAXWELL),1)	
	(cd eqns/Maxwell/src; make clean)
endif
ifeq ($(NAVIER_STOKES),1)
	(cd eqns/NavierStokes/src; make clean)
endif
	(cd nonlin/src; make clean)

purge:
ifeq ($(MPI),1)
	(cd dep/mpi; make purge)
endif
	(cd dep/ANN; make realclean)
ifeq ($(METIS),1)
	(cd dep/metis; make realclean)
#	(cd dep/ParMetisSrc; make uninstall; make distclean)
endif
	(cd dep/SuiteSparse; make purge)
ifeq ($(HSL),1)
	(cd dep/HSL/src; make purge)
endif
	(cd dep/BLAS/BLAS; make clean)
	(cd dep/lapack; make clean)
	(cd postproc/src; make clean)
	(cd global/src; make purge)
	(cd linalg/src; make purge)
	(cd graph/src; make purge)
	(cd pblms/default; make purge)
	(cd kernel/src; make purge)
	
ifeq ($(HSL),1)
	(cd tools/src; make purge)
endif

ifeq ($(MAXWELL),1)
	(cd eqns/Maxwell/src; make purge)
endif
ifeq ($(NAVIER_STOKES),1)
	(cd eqns/NavierStokes/src; make purge)
endif
	(cd nonlin/src; make purge)
