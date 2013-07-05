CFLAGS	 = -O2 -m64 
# POUR COMPILOS INTELS
#-vec-report0 -idirafter/usr/include/linux #-p -g 

CPPFLAGS     = -O2 -m64 
# POUR LES COMPILOS INTELS
#-vec-report0 -fexceptions -idirafter/usr/include/linux #-p -g 

FFLAGS = -O2 -m64 -ffixed-form 
# POUR LES COMPILOS INTELS
#FFLAGS	 = -O2 -FI -m64 -vec-report0 -fexceptions #-p -g
#FFLAGS   = -O2 -FI -m64 -assume realloc_lhs -check all -traceback -warn all -fstack-protector -assume protect_parens -implicitnone

INSTALL	 = mv

LD	    = gfortran

F90         = gfortran

CC	    = gcc

CPP 	    = g++

DESTBIN     = ../bin

DESTLIB     = ../lib

PROGRAM     = Daryl.exe

OS          = $(shell uname)

# VERSION GCC AVEC MKL (LINUX)
LDFLAGS     = -lstdc++ -lgcc_eh \
		  -L$(MKLROOT)/lib/intel64/ -lmkl_intel_lp64 -lmkl_sequential \
		  -lmkl_lapack95_lp64 -lmkl_core -lmkl_solver_lp64 \
		  -L../../Dependencies/SuiteSparse/UMFPACK/Lib/ -lumfpack \
		  -L../../Dependencies/SuiteSparse/AMD/Lib/ -lamd \
                  -L../../Dependencies/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
                  -L../../Dependencies/SuiteSparse/COLAMD/Lib/ -lcolamd \
                  -L../../Dependencies/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
                  -L../../Dependencies/SuiteSparse/CAMD/Lib/ -lcamd \
		  -L../../Dependencies/HSL/lib/ -lHSL \
                  -L../../Dependencies/metis/ -lmetis \
		  -L../../Dependencies/ANN/lib/ -lANN \
		  -L../../Dependencies/pkrylov/lib/ -lpkrylov
		 
# VERSION GCC AVEC MKL (OS X)
ifeq ($(OS),Darwin)
LDFLAGS     = -lstdc++ -lgcc_eh \
                  -L$(MKLROOT)/lib/ -lmkl_intel_lp64 -lmkl_sequential \
                  -lmkl_blas95_lp64 -lmkl_lapack95_lp64 -lmkl_core \
                  -L../../Dependencies/SuiteSparse/UMFPACK/Lib/ -lumfpack \
                  -L../../Dependencies/SuiteSparse/AMD/Lib/ -lamd \
                  -L../../Dependencies/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
                  -L../../Dependencies/SuiteSparse/COLAMD/Lib/ -lcolamd \
                  -L../../Dependencies/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
                  -L../../Dependencies/SuiteSparse/CAMD/Lib/ -lcamd \
                  -L../../Dependencies/HSL/lib/ -lHSL \
                  -L../../Dependencies/metis/ -lmetis \
                  -L../../Dependencies/ANN/lib/ -lANN \
                  -L../../Dependencies/pkrylov/lib/ -lpkrylov
endif

# VERSION GCC SANS MKL (LINUX / OS X)
# LDFLAGS     = -lstdc++ -lgcc_eh \
# 		  -L../../Dependencies/BLAS/BLAS/ -lblas \
# 		  -L../../Dependencies/SuiteSparse/UMFPACK/Lib/ -lumfpack \
# 		  -L../../Dependencies/SuiteSparse/AMD/Lib/ -lamd \
#                   -L../../Dependencies/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
#                   -L../../Dependencies/SuiteSparse/COLAMD/Lib/ -lcolamd \
#                   -L../../Dependencies/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
#                   -L../../Dependencies/SuiteSparse/CAMD/Lib/ -lcamd \
# 		  -L../../Dependencies/HSL/lib/ -lHSL \
#                   -L../../Dependencies/metis/ -lmetis \
# 		  -L../../Dependencies/ANN/lib/ -lANN \
# 		  -L../../Dependencies/pkrylov/lib/ -lpkrylov

CPPINCLUDE  = -I../../Dependencies/ANN/include/

CINCLUDE    =   -I ../../Dependencies/SuiteSparse/UMFPACK/Include \
	        -I ../../Dependencies/SuiteSparse/AMD/Include \
	        -I ../../Dependencies/SuiteSparse/UFconfig 

FINCLUDE    = -I ../../Dependencies/HSL/include/ \
              -I../../Dependencies/pkrylov/include/

OBJS	      = Daryl.o \
		DataIO.o \
		IOStream.o \
		Error.o \
		Constant.o \
		Element.o \
		Mesh.o \
		BlasAddons.o \
		Transform.o \
		EdgeGraph.o \
		Matrix.o \
		UserDefine.o \
		FaceGraph.o \
		ServiceFunction.o \
		Evaluation.o \
		Interpolation.o \
		Quadrature.o \
		CFDProblem.o \
		CFDResidu.o \
		Physics.o \
		Multiphase.o \
		Turbulence.o \
		TimeScheme.o \
		LinearSolver.o \
		KrylovMethod.o \
		Preconditioner.o \
		ProjectedKrylovMethod.o \
		Projection.o \
		umf4_f77wrapper.o \
		ANNWrapper.o \
		Fitting_MA57.o \
		DerivativeRecovery.o \
		FEMSolver.o

Daryl: $(OBJS)
	@echo ""
	@echo "COMPILATION"
	$(F90) -o $(PROGRAM) $(OBJS) $(LDFLAGS)

Daryl.o:Daryl.f90 DataIO.o BlasAddons.o ServiceFunction.o EdgeGraph.o \
	FaceGraph.o Evaluation.o Interpolation.o Quadrature.o \
	Transform.o Element.o Mesh.o CFDProblem.o TimeScheme.o Matrix.o \
	LinearSolver.o Preconditioner.o KrylovMethod.o UserDefine.o \
	ANNWrapper.o Fitting_MA57.o DerivativeRecovery.o Projection.o \
	ProjectedKrylovMethod.o IOStream.o Error.o Constant.o FEMSolver.o
	 $(F90) -c $(FFLAGS) Daryl.f90 $(FINCLUDE)

DataIO.o:./DataIO.f90 Element.o Mesh.o ServiceFunction.o TimeScheme.o IOStream.o \
	Error.o Constant.o UserDefine.o
	 $(F90) -c $(FFLAGS) ./DataIO.f90

IOStream.o:./IOStream.f90
	$(F90) -c $(FFLAGS) ./IOStream.f90

Error.o:./Error.f90 IOStream.o
	$(F90) -c $(FFLAGS) ./Error.f90

Constant.o:./Constant.f90
	$(F90) -c $(FFLAGS) ./Constant.f90

Element.o:./Element.f90 BlasAddons.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Element.f90

Mesh.o:./Mesh.f90 BlasAddons.o Element.o Transform.o EdgeGraph.o \
	Matrix.o UserDefine.o FaceGraph.o Interpolation.o IOStream.o \
	Error.o Constant.o ServiceFunction.o
	 $(F90) -c $(FFLAGS) ./Mesh.f90

BlasAddons.o:./BlasAddons.f90
	 $(F90) -c $(FFLAGS) ./BlasAddons.f90 $(FINCLUDE)

Transform.o:./Transform.f90 IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Transform.f90

EdgeGraph.o:./EdgeGraph.f90 IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./EdgeGraph.f90

Matrix.o:./Matrix.f90 BlasAddons.o IOStream.o Error.o Constant.o
	 $(F90) -c $(FFLAGS) ./Matrix.f90 $(FINCLUDE)

Fitting_MA57.o:./Fitting_MA57.f90 BlasAddons.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Fitting_MA57.f90 $(FINCLUDE)

umf4_f77wrapper.o: ./umf4_f77wrapper.c
	$(CC) -c $(CFLAGS) ./umf4_f77wrapper.c $(CINCLUDE)

UserDefine.o:./UserDefine.f90
	 $(F90) -c $(FFLAGS) ./UserDefine.f90

FaceGraph.o:./FaceGraph.f90 BlasAddons.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./FaceGraph.f90

ServiceFunction.o:./ServiceFunction.f90
	 $(F90) -c $(FFLAGS) ./ServiceFunction.f90

Evaluation.o:./Evaluation.f90 BlasAddons.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Evaluation.f90

Interpolation.o:./Interpolation.f90 IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Interpolation.f90

Quadrature.o:./Quadrature.f90 IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Quadrature.f90

DerivativeRecovery.o:./DerivativeRecovery.f90 Element.o Mesh.o Multiphase.o \
	Transform.o Fitting_MA57.o Quadrature.o Interpolation.o \
	Evaluation.o  IOStream.o Error.o
	$(F90) -c $(FFLAGS) ./DerivativeRecovery.f90 $(FINCLUDE)

TimeScheme.o:./TimeScheme.f90 BlasAddons.o  IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./TimeScheme.f90

Physics.o:./Physics.f90 BlasAddons.o Evaluation.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Physics.f90

CFDResidu.o:./CFDResidu.f90 BlasAddons.o Evaluation.o Element.o Quadrature.o \
	IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./CFDResidu.f90

Multiphase.o:./Multiphase.f90 BlasAddons.o IOStream.o Error.o Constant.o
	 $(F90) -c $(FFLAGS) ./Multiphase.f90

Turbulence.o:./Turbulence.f90 BlasAddons.o Evaluation.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Turbulence.f90

CFDProblem.o:./CFDProblem.f90 BlasAddons.o Matrix.o Element.o Mesh.o Transform.o \
	DataIO.o Quadrature.o Interpolation.o LinearSolver.o DerivativeRecovery.o \
	Evaluation.o TimeScheme.o Fitting_MA57.o Physics.o CFDResidu.o Multiphase.o \
	Turbulence.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./CFDProblem.f90 $(FINCLUDE)

LinearSolver.o:./LinearSolver.f90 BlasAddons.o Matrix.o \
	KrylovMethod.o ProjectedKrylovMethod.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./LinearSolver.f90 $(FINCLUDE)

KrylovMethod.o:./KrylovMethod.f90 BlasAddons.o Preconditioner.o \
	IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./KrylovMethod.f90 $(FINCLUDE)

Preconditioner.o:./Preconditioner.f90 BlasAddons.o  IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Preconditioner.f90 $(FINCLUDE)

Projection.o:./Projection.f90 IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Projection.f90 $(FINCLUDE)

ProjectedKrylovMethod.o:./ProjectedKrylovMethod.f90 BlasAddons.o Projection.o \
	Preconditioner.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./ProjectedKrylovMethod.f90 $(FINCLUDE)
	 
FEMSolver.o:./FEMSolver.f90 BlasAddons.o Matrix.o Element.o Mesh.o Transform.o \
	DataIO.o Quadrature.o Interpolation.o LinearSolver.o DerivativeRecovery.o \
	Evaluation.o TimeScheme.o Fitting_MA57.o Physics.o CFDResidu.o Multiphase.o \
	Turbulence.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./FEMSolver.f90 $(FINCLUDE)	 

ANNWrapper.o:./ANNWrapper.cpp
	 $(CPP) -c $(CPPFLAGS) ./ANNWrapper.cpp $(CPPINCLUDE)


install: Daryl 
	@echo ""
	@echo "INSTALLATION"	
	cp $(PROGRAM) $(DESTBIN)
	cp Daryl.py DarylUI.py $(DESTBIN)
# 	cp Quadrature1D.dat Quadrature2D.dat Quadrature3D.dat $(DESTLIB)

problem: 
	@echo ""
	@echo "COMPILATION"
	$(F90) -c $(FFLAGS) ./UserDefine.f90
	$(F90) -o $(PROGRAM) $(OBJS) $(LDFLAGS)
	@echo ""
	@echo "INSTALLATION"	
	cp $(PROGRAM) $(DESTBIN)
	cp Daryl.py DarylUI.py $(DESTBIN)
# 	cp Quadrature1D.dat Quadrature2D.dat Quadrature3D.dat $(DESTLIB)

clean:
	rm -f -r *.o *.mod 
