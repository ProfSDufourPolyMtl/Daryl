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

DESTBIN     = ../../../bin

DESTLIB     = ../../../lib

PROGRAM     = GECNL.exe

OS          = $(shell uname)

# VERSION GCC AVEC MKL (LINUX)
LDFLAGS     = -lstdc++ -lgcc_eh \
		  -L$(MKLROOT)/lib/intel64/ -lmkl_intel_lp64 -lmkl_sequential \
		  -lmkl_lapack95_lp64 -lmkl_core -lmkl_solver_lp64 \
		  -L../../../dep/SuiteSparse/UMFPACK/Lib/ -lumfpack \
		  -L../../../dep/SuiteSparse/AMD/Lib/ -lamd \
                  -L../../../dep/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
                  -L../../../dep/SuiteSparse/COLAMD/Lib/ -lcolamd \
                  -L../../../dep/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
                  -L../../../dep/SuiteSparse/CAMD/Lib/ -lcamd \
		  -L../../../dep/HSL/lib/ -lHSL \
                  -L../../../dep/metis/ -lmetis \
		  -L../../../dep/ANN/lib/ -lANN 
# 		  -L../../../dep/pkrylov/lib/ -lpkrylov
		 
# VERSION GCC AVEC MKL (OS X)
ifeq ($(OS),Darwin)
LDFLAGS     = -lstdc++ -lgcc_eh \
                  -L$(MKLROOT)/lib/ -lmkl_intel_lp64 -lmkl_sequential \
                  -lmkl_blas95_lp64 -lmkl_lapack95_lp64 -lmkl_core \
                  -L../../../dep/SuiteSparse/UMFPACK/Lib/ -lumfpack \
                  -L../../../dep/SuiteSparse/AMD/Lib/ -lamd \
                  -L../../../dep/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
                  -L../../../dep/SuiteSparse/COLAMD/Lib/ -lcolamd \
                  -L../../../dep/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
                  -L../../../dep/SuiteSparse/CAMD/Lib/ -lcamd \
                  -L../../../dep/HSL/lib/ -lHSL \
                  -L../../../dep/metis/ -lmetis \
                  -L../../../dep/ANN/lib/ -lANN 
#                   -L../../../dep/pkrylov/lib/ -lpkrylov
endif

# VERSION GCC SANS MKL (LINUX / OS X)
# LDFLAGS     = -lstdc++ -lgcc_eh \
# 		  -L../../../dep/BLAS/BLAS/ -lblas \
# 		  -L../../../dep/SuiteSparse/UMFPACK/Lib/ -lumfpack \
# 		  -L../../../dep/SuiteSparse/AMD/Lib/ -lamd \
#                   -L../../../dep/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
#                   -L../../../dep/SuiteSparse/COLAMD/Lib/ -lcolamd \
#                   -L../../../dep/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
#                   -L../../../dep/SuiteSparse/CAMD/Lib/ -lcamd \
# 		  -L../../../dep/HSL/lib/ -lHSL \
#                   -L../../../dep/metis/ -lmetis \
# 		  -L../../../dep/ANN/lib/ -lANN \
# 		  -L../../../dep/pkrylov/lib/ -lpkrylov

CPPINCLUDE  = -I../../../dep/ANN/include/

CINCLUDE    =   -I ../../../dep/SuiteSparse/UMFPACK/Include \
	        -I ../../../dep/SuiteSparse/AMD/Include \
	        -I ../../../dep/SuiteSparse/UFconfig 

FINCLUDE    = -I ../../../dep/HSL/include/

OBJS	      = GECNL.o \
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
		NodalInterpolation.o \
		VectorialInterpolation.o \
		Quadrature.o \
		Physics.o \
		TimeScheme.o \
		LinearSolver.o \
		KrylovMethod.o \
		Preconditioner.o \
		ProjectedKrylovMethod.o \
		Projection.o \
		umf4_f77wrapper.o \
		ANNWrapper.o \
		Fitting_MA57.o \
		FEMSolver.o \
		CEMResidu.o \
		CEMProblem.o

GECNL: $(OBJS)
	@echo ""
	@echo "COMPILATION"
	$(F90) -o $(PROGRAM) $(OBJS) $(LDFLAGS)

GECNL.o:GECNL.f90 DataIO.o BlasAddons.o ServiceFunction.o EdgeGraph.o \
	FaceGraph.o NodalInterpolation.o Quadrature.o \
	Transform.o Element.o Mesh.o TimeScheme.o Matrix.o \
	LinearSolver.o Preconditioner.o KrylovMethod.o UserDefine.o \
	ANNWrapper.o Fitting_MA57.o  Projection.o CEMResidu.o CEMProblem.o\
	ProjectedKrylovMethod.o IOStream.o Error.o Constant.o FEMSolver.o
	 $(F90) -c $(FFLAGS) GECNL.f90 $(FINCLUDE)

DataIO.o:./DataIO.f90 Element.o Mesh.o ServiceFunction.o TimeScheme.o IOStream.o \
	Error.o Constant.o UserDefine.o
	 $(F90) -c $(FFLAGS) ./DataIO.f90

IOStream.o:./IOStream.f90
	$(F90) -c $(FFLAGS) ./IOStream.f90

Error.o:./Error.f90 IOStream.o
	$(F90) -c $(FFLAGS) ./Error.f90

Constant.o:./Constant.f90
	$(F90) -c $(FFLAGS) ./Constant.f90

Element.o:./Element.f90 BlasAddons.o IOStream.o Error.o Constant.o
	 $(F90) -c $(FFLAGS) ./Element.f90

Mesh.o:./Mesh.f90 BlasAddons.o Element.o Transform.o EdgeGraph.o \
	Matrix.o UserDefine.o FaceGraph.o NodalInterpolation.o IOStream.o \
	Error.o Constant.o ServiceFunction.o VectorialInterpolation.o Quadrature.o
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

NodalInterpolation.o:./NodalInterpolation.f90 IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./NodalInterpolation.f90
	 
VectorialInterpolation.o:./VectorialInterpolation.f90 IOStream.o Error.o NodalInterpolation.o
	 $(F90) -c $(FFLAGS) ./VectorialInterpolation.f90

Quadrature.o:./Quadrature.f90 IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Quadrature.f90

TimeScheme.o:./TimeScheme.f90 BlasAddons.o  IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./TimeScheme.f90

Physics.o:./Physics.f90 BlasAddons.o IOStream.o Error.o
	 $(F90) -c $(FFLAGS) ./Physics.f90
	 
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
	DataIO.o Quadrature.o NodalInterpolation.o LinearSolver.o  \
	TimeScheme.o Fitting_MA57.o Physics.o IOStream.o Error.o \
	CEMResidu.o CEMProblem.o
	 $(F90) -c $(FFLAGS) ./FEMSolver.f90 $(FINCLUDE)
	 
CEMResidu.o:./CEMResidu.f90 Error.o Element.o Quadrature.o
	 $(F90) -c $(FFLAGS) ./CEMResidu.f90 $(FINCLUDE)
	 
CEMProblem.o:./CEMProblem.f90 Error.o IOStream.o BlasAddons.o Element.o \
	 NodalInterpolation.o VectorialInterpolation.o Matrix.o Mesh.o \
	 Quadrature.o TimeScheme.o Transform.o UserDefine.o ServiceFunction.o \
	 Physics.o CEMResidu.o 
	 $(F90) -c $(FFLAGS) ./CEMProblem.f90 $(FINCLUDE)
	 
ANNWrapper.o:./ANNWrapper.cpp
	 $(CPP) -c $(CPPFLAGS) ./ANNWrapper.cpp $(CPPINCLUDE)


install: GECNL 
	@echo ""
	@echo "INSTALLATION"	
	cp $(PROGRAM) $(DESTBIN)
	cp GECNL.py GECNLUI.py $(DESTBIN)
# 	cp Quadrature1D.dat Quadrature2D.dat Quadrature3D.dat $(DESTLIB)

problem: 
	@echo ""
	@echo "COMPILATION"
	$(F90) -c $(FFLAGS) ./UserDefine.f90
	$(F90) -o $(PROGRAM) $(OBJS) $(LDFLAGS)
	@echo ""
	@echo "INSTALLATION"	
	cp $(PROGRAM) $(DESTBIN)
	cp GECNL.py GECNLUI.py $(DESTBIN)
# 	cp Quadrature1D.dat Quadrature2D.dat Quadrature3D.dat $(DESTLIB)

clean:
	rm -f -r *.o *.mod 
