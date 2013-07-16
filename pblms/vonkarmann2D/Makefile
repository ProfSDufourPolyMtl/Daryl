OS          = $(shell uname)
F90	= gfortran
FFLAGS 	= -O2 -m64 -ffixed-form
LDFLAGS	= -lstdc++ -lgcc_eh \
	-L../../nonlin/lib/ -lnonlin \
	-L../../eqns/NavierStokes/lib/ -lns3d \
	-L../../eqns/Maxwell/lib/ -lmx3d \
	-L../../tools/lib/ -ltools \
	-L../../kernel/lib/ -lkernel \
	-L../../graph/lib/ -lgraph \
	-L../../linalg/lib/ -llinalg \
	-L../../global/lib/ -lglobal \
	-L$(MKLROOT)/lib/intel64/ -lmkl_intel_lp64 -lmkl_sequential \
	-lmkl_lapack95_lp64 -lmkl_core -lmkl_solver_lp64 \
	-L../../dep/SuiteSparse/UMFPACK/Lib/ -lumfpack \
	-L../../dep/SuiteSparse/AMD/Lib/ -lamd \
	-L../../dep/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
	-L../../dep/SuiteSparse/COLAMD/Lib/ -lcolamd \
	-L../../dep/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
	-L../../dep/SuiteSparse/CAMD/Lib/ -lcamd \
	-L../../dep/HSL/lib/ -lHSL \
	-L../../dep/metis/ -lmetis \
	-L../../dep/ANN/lib/ -lANN 
ifeq ($(OS),Darwin)
LDFLAGS     = -lstdc++ -lgcc_eh \
				  -L../../nonlin/lib/ -lnonlin \
	              -L../../eqns/NavierStokes/lib/ -lns3d \
	 			  -L../../eqns/Maxwell/lib/ -lmx3d \
				  -L../../tools/lib/ -ltools \
				  -L../../kernel/lib/ -lkernel \
				  -L../../graph/lib/ -lgraph \
				  -L../../linalg/lib/ -llinalg \
				  -L../../global/lib/ -lglobal \
                  -L$(MKLROOT)/lib/ -lmkl_intel_lp64 -lmkl_sequential \
                  -lmkl_blas95_lp64 -lmkl_lapack95_lp64 -lmkl_core \
                  -L../../dep/SuiteSparse/UMFPACK/Lib/ -lumfpack \
                  -L../../dep/SuiteSparse/AMD/Lib/ -lamd \
                  -L../../dep/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
                  -L../../dep/SuiteSparse/COLAMD/Lib/ -lcolamd \
                  -L../../dep/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
                  -L../../dep/SuiteSparse/CAMD/Lib/ -lcamd \
                  -L../../dep/HSL/lib/ -lHSL \
                  -L../../dep/metis/ -lmetis \
                  -L../../dep/ANN/lib/ -lANN 
endif
DESTBIN	= ./bin

DESTLIB	= ./lib

PROGRAM	= Daryl.exe

OBJS	= UserDefine.o

INCLUDE = ../include/

mod:  $(OBJS)
	cp *.mod $(INCLUDE)
	
problem: UserDefine.o Daryl.o
	@echo ""
	@echo "COMPILATION"
	$(F90) -o $(PROGRAM) Daryl.o UserDefine.o $(LDFLAGS)
# 	@echo ""
# 	@echo "INSTALLATION"	
# 	cp $(PROGRAM) $(DESTBIN)
# 	cp GECNL.py GECNLUI.py $(DESTBIN)
# 	cp Quadrature1D.dat Quadrature2D.dat Quadrature3D.dat $(DESTLIB)

Daryl.o:../../main/Daryl.f90 UserDefine.o
	$(F90) -c $(FFLAGS) ../../main/Daryl.f90 -I ../../global/include/ -I ../../nonlin/include
	
UserDefine.o:./UserDefine.f90
	 $(F90) -c $(FFLAGS) ./UserDefine.f90 -I ../../global/include/

clean:
	rm -f -r *.o *.mod $(INCLUDE)*.mod
