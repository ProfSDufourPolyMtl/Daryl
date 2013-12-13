# Jeu de compilateurs pour Daryl et HSL seulement et flag de base.
# GNU
DARYL_F90 = gfortran
DARYL_CC  = gcc

DARYL_F90FLAGS = -cpp -O2 -m64 -ffixed-form
DARYL_CCFLAGS  = -O2 -m64

# INTEL
DARYL_F90 = ifort
DARYL_CC  = icc

DARYL_F90FLAGS = -cpp -O2 -m64 -FI
DARYL_CCFLAGS  = -O2 -m64

# DEBUGGAGE
# DARYL_F90 = ifort
# DARYL_CC  = icc

# DARYL_F90FLAGS = -cpp -O2 -FI -m64 -assume realloc_lhs -check all -traceback -warn all -fstack-protector -assume protect_parens -implicitnone -nofor-main
# DARYL_CCFLAGS  = -O2 -m64



# Inscrire le chemin absolu pour les librairies.

ANN_PATH     = $(HOME)/TestCompilation/DarylMaxwell/dep/ann_1.1.2/
BLAS_PATH    = $(HOME)/TestCompilation/DarylMaxwell/dep/BLAS/
LAPACK_PATH  = $(HOME)/TestCompilation/DarylMaxwell/dep/lapack-3.5.0/
UMFPACK_PATH = $(HOME)/TestCompilation/DarylMaxwell/dep/SuiteSparse/UMFPACK/Lib/
AMD_PATH     = $(HOME)/TestCompilation/DarylMaxwell/dep/SuiteSparse/AMD/Lib/
CHOLMOD_PATH = $(HOME)/TestCompilation/DarylMaxwell/dep/SuiteSparse/CHOLMOD/Lib/
COLAMD_PATH  = $(HOME)/TestCompilation/DarylMaxwell/dep/SuiteSparse/COLAMD/Lib/
CCOLAMD_PATH = $(HOME)/TestCompilation/DarylMaxwell/dep/SuiteSparse/CCOLAMD/Lib/
CAMD_PATH    = $(HOME)/TestCompilation/DarylMaxwell/dep/SuiteSparse/CAMD/Lib/
HSL_PATH     = 
METIS_PATH   =  
PARDISO_PATH = 

# Inscrire le nom des lib pour chaque chemin.
ANN_LIB      = -L$(ANN_PATH)/lib/libANN.a
BLAS_LIB     = -L$(BLAS_PATH)/blas_LINUX.a
LAPACK_LIB   = -L$(LAPACK_PATH)/liblapack.a
UMFPACK_LIB  = -L$(UMFPACK_PATH)/libumfpack.a
AMD_LIB      = -L$(AMD_PATH)/libamd.a
CHOLMOD_LIB  = -L$(CHOLMOD_PATH)/libcholmod.a
COLAMD_LIB   = -L$(COLAMD_PATH)/libcolamd.a 
CCOLAMD_LIB  = -L$(CCOLAMD_PATH)/libccolamd.a 
CAMD_LIB     = -L$(CAMD_PATH)/libcamd.a
HSL_LIB      = -L$()/
METIS_LIB    = -L$()/
PARDISO_LIB  = -L$()/
