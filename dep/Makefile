#------------------------------------------------------
# Makefile : Construction complete de Daryl et de ses
# 	     dependences.
#------------------------------------------------------
include ../rules.mk

OS = $(shell uname)

deps: 
ifeq ($(OS),Darwin)
	(tar zxvf ann_1.1.2.tar.gz; cd ann_1.1.2; make macosx-g++)
else
	(tar zxvf ann_1.1.2.tar.gz; cd ann_1.1.2; make linux-g++)
endif

ifeq ($(METIS),1)
	(tar zxvf metis-4.0.3.tar.gz; cd metis-4.0.3; make)
endif
	(tar zxvf SuiteSparse-4.2.1.tar.gz; cd SuiteSparse; make library)
ifeq ($(HSL),1)
	(tar zxvf HSL.tar.gz; cd HSL/src; make)
endif
	(tar zxvf blas.tgz; cd BLAS; make; rm -f libblas.a; cp *.a libblas.a)
	(tar zxvf lapack-3.5.0.tgz; cd lapack-3.5.0; cp make.inc.example make.inc; make lib)

clean:
	(cd ann_1.1.2; make clean)
ifeq ($(METIS),1)
	(cd metis-4.0.3; make clean)
#	(cd ParMetisSrc; make distclean)
endif
	(cd SuiteSparse; make clean)
ifeq ($(HSL),1)
	(cd HSL/src; make clean)
endif
	(cd BLAS; make clean)
	(cd lapack-3.5.0; make clean)

purge:
	(rm -rf ann_1.1.2;)
ifeq ($(METIS),1)
	(rm -rf metis-4.0.3;)
#	(cd ParMetisSrc; make uninstall; make distclean)
endif
	(rm -rf SuiteSparse;)
ifeq ($(HSL),1)
	(rm -rf HSL;)
endif
	(rm -rf BLAS;)
	(rm -rf lapack-3.5.0;)

