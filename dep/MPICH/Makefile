#------------------------------------------------------
# Makefile : Construction complete de Daryl et de ses
# 	     dependences.
#------------------------------------------------------

default:
	(cd mpich_src; ./configure CC=gcc CXX=g++ F77=gfortran FC=gfortran --prefix=$(DARYL_DIR)/Dependencies/MPICH/; make; make install)
#	(cd mpich_src; ./configure CC=icc CXX=icpc F77=ifort FC=ifort --prefix=$(DARYL_DIR)/Dependencies/MPICH/; make; make install)

clean:
	(cd mpich_src; make clean)


purge:
	(rm -r bin  etc  include  lib  sbin  share; cd mpich_src; make clean;)
