CFLAGS	 = -O2 -m64
# POUR COMPILOS INTELS
#-vec-report0 -idirafter/usr/include/linux #-p -g 

CPPFLAGS     = -O2 -m64 -w 
# POUR LES COMPILOS INTELS
#-vec-report0 -fexceptions -idirafter/usr/include/linux #-p -g 

FFLAGS = -O2 -m64 -ffixed-form 
# -Wall -Warray-bounds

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
		  -L../dep/SuiteSparse/UMFPACK/Lib/ -lumfpack \
		  -L../dep/SuiteSparse/AMD/Lib/ -lamd \
                  -L../dep/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
                  -L../dep/SuiteSparse/COLAMD/Lib/ -lcolamd \
                  -L../dep/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
                  -L../dep/SuiteSparse/CAMD/Lib/ -lcamd \
		  -L../dep/HSL/lib/ -lHSL \
                  -L../dep/metis/ -lmetis \
		  -L../dep/ANN/lib/ -lANN \
		 
# VERSION GCC AVEC MKL (OS X)
ifeq ($(OS),Darwin)
LDFLAGS     = -lstdc++ -lgcc_eh \
                  -L$(MKLROOT)/lib/ -lmkl_intel_lp64 -lmkl_sequential \
                  -lmkl_blas95_lp64 -lmkl_lapack95_lp64 -lmkl_core \
                  -L../dep/SuiteSparse/UMFPACK/Lib/ -lumfpack \
                  -L../dep/SuiteSparse/AMD/Lib/ -lamd \
                  -L../dep/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
                  -L../dep/SuiteSparse/COLAMD/Lib/ -lcolamd \
                  -L../dep/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
                  -L../dep/SuiteSparse/CAMD/Lib/ -lcamd \
                  -L../dep/HSL/lib/ -lHSL \
                  -L../dep/metis/ -lmetis \
                  -L../dep/ANN/lib/ -lANN \

endif

# VERSION GCC SANS MKL (LINUX / OS X)
# LDFLAGS     = -lstdc++ -lgcc_eh \
# 		  -L../../dep/BLAS/BLAS/ -lblas \
# 		  -L../../dep/SuiteSparse/UMFPACK/Lib/ -lumfpack \
# 		  -L../../dep/SuiteSparse/AMD/Lib/ -lamd \
#                   -L../../dep/SuiteSparse/CHOLMOD/Lib/ -lcholmod \
#                   -L../../dep/SuiteSparse/COLAMD/Lib/ -lcolamd \
#                   -L../../dep/SuiteSparse/CCOLAMD/Lib/ -lccolamd \
#                   -L../../dep/SuiteSparse/CAMD/Lib/ -lcamd \
# 		  -L../../dep/HSL/lib/ -lHSL \
#                   -L../../dep/metis/ -lmetis \
# 		  -L../../dep/ANN/lib/ -lANN \
# 		  -L../../dep/pkrylov/lib/ -lpkrylov

CPPINCLUDE  = -I../dep/ANN/include/

CINCLUDE    =   -I ../dep/SuiteSparse/UMFPACK/Include \
	        -I ../dep/SuiteSparse/AMD/Include \
	        -I ../dep/SuiteSparse/UFconfig 

FINCLUDE    = -I ../dep/HSL/include/ \
              -I../dep/pkrylov/include/

OBJS	      =  Daryl.o \
		Constant.o \
		IOStream.o \
		Error.o \
		ServiceFunction.o \
		BlasAddons.o \
		KrylovMethod.o \
		LinearSolver.o \
		Matrix.o \
		Preconditioner.o \
		ProjectedKrylovMethod.o \
		Projection.o \
		umf4_f77wrapper.o \
		EdgeGraph.o \
		FaceGraph.o \
		UserDefine.o \
		Element.o \
		Mesh.o \
		NodalInterpolation.o \
		Quadrature.o \
		TimeScheme.o \
		Transform.o \
		VectorialInterpolation.o \
		ANNWrapper.o \
		DerivativeRecovery.o \
	    Fitting.o \
		MX3DDataIO.o \
		MX3DEquations.o \
		MX3DPhysics.o \
		MX3DResidu.o\
		NS3DDataIO.o \
		NS3DEquations.o \
		NS3DMultiphase.o \
		NS3DPhysics.o \
		NS3DResidu.o \
		NS3DTurbulence.o \
		NonLinSolver.o



Daryl: $(OBJS)
	@echo ""
	@echo "COMPILATION"
	$(F90) -o $(PROGRAM) $(OBJS) $(LDFLAGS)

Daryl.o:Daryl.f90 \
		Constant.o \
		IOStream.o \
		Error.o \
		ServiceFunction.o \
		BlasAddons.o \
		KrylovMethod.o \
		LinearSolver.o \
		Matrix.o \
		Preconditioner.o \
		ProjectedKrylovMethod.o \
		Projection.o \
		umf4_f77wrapper.o \
		EdgeGraph.o \
		FaceGraph.o \
		UserDefine.o \
		Element.o \
		Mesh.o \
		NodalInterpolation.o \
		Quadrature.o \
		TimeScheme.o \
		Transform.o \
		VectorialInterpolation.o \
		ANNWrapper.o \
		DerivativeRecovery.o \
	    Fitting.o \
		MX3DDataIO.o \
		MX3DEquations.o \
		MX3DPhysics.o \
		MX3DResidu.o\
		NS3DDataIO.o \
		NS3DEquations.o \
		NS3DMultiphase.o \
		NS3DPhysics.o \
		NS3DResidu.o \
		NS3DTurbulence.o \
		NonLinSolver.o 
	     $(F90) -c $(FFLAGS) Daryl.f90 $(FINCLUDE)

Constant.o:./Constant.f90
	 $(F90) -c $(FFLAGS) ./Constant.f90

IOStream.o:./IOStream.f90
	 $(F90) -c $(FFLAGS) ./IOStream.f90

Error.o:./Error.f90 IOStream.o
	 $(F90) -c $(FFLAGS) ./Error.f90
	 
ServiceFunction.o:./ServiceFunction.f90 IOStream.o
	 $(F90) -c $(FFLAGS) ./ServiceFunction.f90

NS3DDataIO.o:./NS3DDataIO.f90
	 $(F90) -c $(FFLAGS) ./NS3DDataIO.f90 $(FINCLUDE)
	 
NS3DEquations.o:./NS3DEquations.f90 NS3DPhysics.o NS3DMultiphase.o \
		NS3DResidu.o NS3DTurbulence.o
	 $(F90) -c $(FFLAGS) ./NS3DEquations.f90 $(FINCLUDE)

NS3DMultiphase.o:./NS3DMultiphase.f90
	 $(F90) -c $(FFLAGS) ./NS3DMultiphase.f90 $(FINCLUDE)
	 
NS3DPhysics.o:./NS3DPhysics.f90
	 $(F90) -c $(FFLAGS) ./NS3DPhysics.f90 $(FINCLUDE)
	 
NS3DResidu.o:./NS3DResidu.f90
	 $(F90) -c $(FFLAGS) ./NS3DResidu.f90 $(FINCLUDE)

NS3DTurbulence.o: ./NS3DTurbulence.f90
	 $(F90) -c $(FFLAGS) ./NS3DTurbulence.f90 $(FINCLUDE)

MX3DDataIO.o:./MX3DDataIO.f90
	 $(F90) -c $(FFLAGS) ./MX3DDataIO.f90 $(FINCLUDE)

MX3DEquations.o:./MX3DEquations.f90 MX3DPhysics.o MX3DResidu.o
	 $(F90) -c $(FFLAGS) ./MX3DEquations.f90 $(FINCLUDE)

MX3DPhysics.o:./MX3DPhysics.f90 
	 $(F90) -c $(FFLAGS) ./MX3DPhysics.f90 $(FINCLUDE)
	 
MX3DResidu.o:./MX3DResidu.f90
	 $(F90) -c $(FFLAGS) ./MX3DResidu.f90 $(FINCLUDE)

EdgeGraph.o:./EdgeGraph.f90
	 $(F90) -c $(FFLAGS) ./EdgeGraph.f90 $(FINCLUDE)

FaceGraph.o:./FaceGraph.f90
	 $(F90) -c $(FFLAGS) ./FaceGraph.f90 $(FINCLUDE)

UserDefine.o:./UserDefine.f90
	 $(F90) -c $(FFLAGS) ./UserDefine.f90 -I ../../global/include/

Element.o:./Element.f90 IOStream.o Error.o Constant.o BlasAddons.o
	 $(F90) -c $(FFLAGS) ./Element.f90 $(FINCLUDE)

Mesh.o:./Mesh.f90 Element.o Quadrature.o Transform.o \
	NodalInterpolation.o VectorialInterpolation.o EdgeGraph.o \
	FaceGraph.o UserDefine.o ServiceFunction.o
	 $(F90) -c $(FFLAGS) ./Mesh.f90 $(FINCLUDE)

NodalInterpolation.o:./NodalInterpolation.f90
	 $(F90) -c $(FFLAGS) ./NodalInterpolation.f90 $(FINCLUDE)
	 
Quadrature.o:./Quadrature.f90
	 $(F90) -c $(FFLAGS) ./Quadrature.f90 $(FINCLUDE)
	 
TimeScheme.o:./TimeScheme.f90
	 $(F90) -c $(FFLAGS) ./TimeScheme.f90 $(FINCLUDE)
	 
Transform.o:./Transform.f90 
	 $(F90) -c $(FFLAGS) ./Transform.f90 $(FINCLUDE)
	 
VectorialInterpolation.o:./VectorialInterpolation.f90 \
			NodalInterpolation.o
	 $(F90) -c $(FFLAGS) ./VectorialInterpolation.f90 $(FINCLUDE)

ANNWrapper.o:./ANNWrapper.cpp
	 $(CPP) -c $(CPPFLAGS) ./ANNWrapper.cpp $(CPPINCLUDE)

BlasAddons.o:./BlasAddons.f90
	 $(F90) -c $(FFLAGS) ./BlasAddons.f90 $(FINCLUDE)

KrylovMethod.o:./KrylovMethod.f90 BlasAddons.o Preconditioner.o
	 $(F90) -c $(FFLAGS) ./KrylovMethod.f90 $(FINCLUDE)

LinearSolver.o:./LinearSolver.f90 KrylovMethod.o Matrix.o \
		ProjectedKrylovMethod.o BlasAddons.o
	 $(F90) -c $(FFLAGS) ./LinearSolver.f90 $(FINCLUDE)
	 
Matrix.o:./Matrix.f90 BlasAddons.o
	 $(F90) -c $(FFLAGS) ./Matrix.f90 $(FINCLUDE)
	 
Preconditioner.o:./Preconditioner.f90 BlasAddons.o
	 $(F90) -c $(FFLAGS) ./Preconditioner.f90 $(FINCLUDE)
	 
ProjectedKrylovMethod.o:./ProjectedKrylovMethod.f90 BlasAddons.o \
			Projection.o Preconditioner.o
	 $(F90) -c $(FFLAGS) ./ProjectedKrylovMethod.f90 $(FINCLUDE)
	 
Projection.o:./Projection.f90 BlasAddons.o
	 $(F90) -c $(FFLAGS) ./Projection.f90 $(FINCLUDE)
	 
umf4_f77wrapper.o: ./umf4_f77wrapper.c
	$(CC) -c $(CFLAGS) ./umf4_f77wrapper.c $(CINCLUDE)

DerivativeRecovery.o:./DerivativeRecovery.f90 Fitting.o 
	 $(F90) -c $(FFLAGS) ./DerivativeRecovery.f90 $(FINCLUDE)

Fitting.o:./Fitting.f90
	 $(F90) -c $(FFLAGS) ./Fitting.f90 $(FINCLUDE)

NonLinSolver.o:./NonLinSolver.f90
	 $(F90) -c $(FFLAGS) ./NonLinSolver.f90 $(FINCLUDE)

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
