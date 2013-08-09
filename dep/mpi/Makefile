#------------------------------------------------------
# Makefile : Construction complete de Daryl et de ses
# 	     dependences.
#------------------------------------------------------
VERSION=3.0.4

default:
	(tar zxvf mpich-$(VERSION).tar.gz; cd mpich-$(VERSION); ./configure CC=gcc CXX=g++ F77=gfortran FC=gfortran --prefix=$(shell pwd); make; make install)

clean:
	(cd mpich-$(VERSION); make clean)


purge:
	(rm -r bin  etc  include  lib  share; rm -r mpich-$(VERSION))
