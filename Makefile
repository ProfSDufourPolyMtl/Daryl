#------------------------------------------------------
# Makefile : Construction complete de Daryl et de ses
# 	     dependences.
#------------------------------------------------------

default:
	(cd dep/Sundials; ./configure --prefix=$(shell pwd)/dep/Subdials_lib/; make; make install;)
# 	(cd dep/MPICH; make)
	(cd dep/ANN; make unix-g++)
	(cd dep/metis; make)
#	(cd dep/ParMetisSrc; make config; make install)
	(cd dep/SuiteSparse; make)
	(cd dep/SPARSKIT2; make)
	(cd dep/HSL/src; make)
	(cd dep/BLAS/BLAS; make)
#	(cd dep/BLAS/GotoBLAS; make)
	(cd postproc; make; make install)
	(cd src; make; make install)

clean:
	(cd dep/Sundials; make clean)
# 	(cd dep/MPICH; make clean)
	(cd dep/ANN; make clean)
	(cd dep/metis; make clean)
#	(cd dep/ParMetisSrc; make distclean)
	(cd dep/SuiteSparse; make clean)
	(cd dep/SPARSKIT2; make clean)
	(cd dep/HSL/src; make clean)
	(cd dep/BLAS/BLAS; make clean)
#	(cd dep/BLAS/GotoBLAS; make clean )
	(cd postproc; make clean)
	(cd src; make clean)

purge:
	(cd dep/Sundials; make clean; make uninstall)
# 	(cd dep/MPICH; make purge)
	(cd dep/ANN; make realclean)
	(cd dep/metis; make realclean)
#	(cd dep/ParMetisSrc; make uninstall; make distclean)
	(cd dep/SuiteSparse; make purge)
	(cd dep/SPARSKIT2; make clean)
	(cd dep/HSL/src; make purge)
	(cd dep/BLAS/BLAS; make clean)
#	(cd dep/BLAS/GotoBLAS; make clean )
	(cd postproc; make clean)
	(cd src; make clean)
