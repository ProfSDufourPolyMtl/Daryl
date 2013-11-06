OS          = $(shell uname)
F90	= gfortran
FFLAGS 	= -O2 -m64 -ffixed-form

# 
PDS = 1
MKL = 1

LDFLAGS	= -L../../nonlin/lib/ -lnonlin \
	-L../../eqns/Maxwell/lib/ -lmx3d \
	-L../../eqns/NavierStokes/lib/ -lns3d \
	-L../../dep/ANN/lib/ -lANN \
	-lstdc++ -lgcc_eh \
	-L../../tools/lib/ -ltools \
	-L../../kernel/lib/ -lkernel \
	-L../../dep/ANN/lib/ -lANN \
	-L../../graph/lib/ -lgraph \
	-L../../linalg/lib/ -llinalg \
	-L../../global/lib/ -lglobal

ifeq ($(PDS),1)
	ifeq ($(MKL),0)
		LDFLAGS += -L$(PARDISO_LIB_PATH) -lpardiso \
			-L../../BLAS/BLAS/ -lblas \
			-L../../lapack/ -llapack -lgfortran -fopenmp -lpthread -lm 
	else
		ifeq ($(OS),Darwin)
			LDFLAGS += -L$(MKLROOT)/lib/ -lmkl_intel_lp64 -lmkl_sequential -lmkl_lapack95_lp64 -lmkl_core -lpthread 
		else
			LDFLAGS += -L$(MKLROOT)/lib/intel64/ -lmkl_intel_lp64 -lmkl_sequential -lmkl_lapack95_lp64 -lmkl_core -lpthread 
		endif	
	endif 
else
		LDFLAGS += -L../../BLAS/BLAS/ -lblas \
		-L../../lapack/ -llapack -lgfortran -lm 
endif

LDFLAGS +=-L../../dep/SuiteSparse/UMFPACK/Lib/ -lumfpack \
	-L../../dep/SuiteSparse/AMD/Lib/ -lamd \
	-L../../dep/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
	-L../../dep/SuiteSparse/COLAMD/Lib/ -lcolamd \
	-L../../dep/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
	-L../../dep/SuiteSparse/CAMD/Lib/ -lcamd \
	-L../../dep/HSL/lib/ -lHSL \
	-L../../dep/metis/ -lmetis  

DESTBIN	= ./bin

DESTQUAD= ./quad

PROGRAM	= Daryl.exe

OBJS	= UserDefine.o

INCLUDE = ../include/

mod:  $(OBJS)
	cp *.mod $(INCLUDE)

maxwell: UserDefine.o Daryl.o
	 @echo ""
	 @echo "COMPILATION"
	 $(F90) -o $(PROGRAM) Daryl.o UserDefine.o $(LDFLAGS)
	 @echo ""
	 @echo "INSTALLATION"	
	 mkdir -p $(DESTBIN) $(DESTQUAD) sol
	 cp $(PROGRAM) $(DESTBIN)
	 cp ../../main/Daryl.py ../../eqns/Maxwell/src/DarylUI.py ../../postproc/bin/sol2vtk ../../postproc/bin/sol2vu $(DESTBIN)
	 cp ../../kernel/data/*.dat $(DESTQUAD)
	
stokes: UserDefine.o Daryl.o
	@echo ""
	@echo "COMPILATION"
	$(F90) -o $(PROGRAM) Daryl.o UserDefine.o $(LDFLAGS)
	@echo ""
	@echo "INSTALLATION"	
	mkdir -p $(DESTBIN) $(DESTQUAD) sol
	cp $(PROGRAM) $(DESTBIN)
	cp ../../main/Daryl.py ../../eqns/NavierStokes/src/DarylUI.py ../../postproc/bin/sol2vtk ../../postproc/bin/sol2vu $(DESTBIN)
	cp ../../kernel/data/*.dat $(DESTQUAD)

Daryl.o:../../main/Daryl.f90 UserDefine.o
	$(F90) -c $(FFLAGS) ../../main/Daryl.f90 -I ../../global/include/ -I ../../nonlin/include
	
UserDefine.o:./UserDefine.f90
	 $(F90) -c $(FFLAGS) ./UserDefine.f90 -I ../../global/include/

clean:
	rm -f -r *.o *.mod *.exe

purge:
	rm -f -r *.o *.mod *.exe $(INCLUDE)*.mod $(DESTQUAD) $(DESTBIN)
