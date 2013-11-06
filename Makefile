#------------------------------------------------------
# Makefile : Construction complete de Daryl et de ses
# 	     dependences.
#------------------------------------------------------

default: deps pstprc daryl

deps: 
	(cd dep/Sundials; ./configure CC=gcc F77=gfortran --prefix=$(shell pwd)/dep/Sundials_lib/; make; make install)
	(cd dep/mpi; make)
	(cd dep/ANN; make unix-g++)
	(cd dep/metis; make)
#	(cd dep/ParMetisSrc; make config; make install)
	(cd dep/SuiteSparse; make library)
	(cd dep/HSL/src; make)
	(cd dep/BLAS/BLAS; make)
	(cd dep/lapack; make)

daryl: 
	(cd global/src; make clean; make)
	(cd linalg/src; make clean; make)
	(cd graph/src; make clean; make)
	(cd pblms/default; make clean; make)
	(cd kernel/src; make clean; make)
	(cd tools/src; make clean; make)
	(cd eqns/Maxwell/src; make clean; make)
	(cd eqns/NavierStokes/src; make clean; make)
	(cd nonlin/src; make clean; make)
	
mx3d:
	(cd eqns/Maxwell/src; make clean; make)
	(cd nonlin/src; make clean; make)
	
ns3d:
	(cd eqns/NavierStokes/src; make clean; make)
	(cd nonlin/src; make clean; make)
	
pstprc: 
	(cd postproc/src; make; make install)

test:
	(cd tests; python DarylTest.py)

clean:
	(cd dep/Sundials; make clean)
	(cd dep/mpi; make clean)
	(cd dep/ANN; make clean)
	(cd dep/metis; make clean)
#	(cd dep/ParMetisSrc; make distclean)
	(cd dep/SuiteSparse; make clean)
	(cd dep/HSL/src; make clean)
	(cd dep/BLAS/BLAS; make clean)
	(cd dep/lapack; make clean)
	(cd postproc/src; make clean)
	(cd global/src; make clean)
	(cd linalg/src; make clean)
	(cd graph/src; make clean)
	(cd pblms/default; make clean)
	(cd kernel/src; make clean)
	(cd tools/src; make clean)
	(cd eqns/Maxwell/src; make clean)
	(cd eqns/NavierStokes/src; make clean)
	(cd nonlin/src; make clean)

purge:
	(cd dep/Sundials; make clean; make uninstall)
	(cd dep/mpi; make purge)
	(cd dep/ANN; make realclean)
	(cd dep/metis; make realclean)
#	(cd dep/ParMetisSrc; make uninstall; make distclean)
	(cd dep/SuiteSparse; make purge)
	(cd dep/HSL/src; make purge)
	(cd dep/BLAS/BLAS; make clean)
	(cd dep/lapack; make clean)
	(cd postproc/src; make clean)
	(cd global/src; make purge)
	(cd linalg/src; make purge)
	(cd graph/src; make purge)
	(cd pblms/default; make purge)
	(cd kernel/src; make purge)
	(cd tools/src; make purge)
	(cd eqns/Maxwell/src; make purge)
	(cd eqns/NavierStokes/src; make purge)
	(cd nonlin/src; make purge)
