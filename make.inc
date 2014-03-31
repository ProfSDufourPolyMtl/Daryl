# Jeu de compilateurs pour Daryl et HSL seulement et flag de base.
# GNU
DARYL_F90 = gfortran
DARYL_CC  = gcc

DARYL_F90FLAGS = -cpp -O2 -m64 -ffixed-form
DARYL_CCFLAGS  = -O2 -m64

# INTEL
# DARYL_F90 = ifort
# DARYL_CC  = icc

# DARYL_F90FLAGS = -cpp -O2 -m64 -FI
# DARYL_CCFLAGS  = -O2 -m64

# DEBUGGAGE
#DARYL_F90 = ifort
#DARYL_CC  = icc
#DARYL_F90FLAGS = -cpp -O2 -FI -m64 -assume realloc_lhs -check all -traceback -warn all -fstack-protector -assume protect_parens -implicitnone -nofor-main -lgfortran
#DARYL_CCFLAGS  = -O2 -m64


# POUR LA DISTRIBUTION
# Inscrire le chemin absolu pour les librairies.

ANN_PATH     = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/ann_1.1.2/
BLAS_PATH    = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/BLAS/
LAPACK_PATH  = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/lapack-3.5.0/
UFCONFIG_PATH= $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/SuiteSparse/SuiteSparse_config/
UMFPACK_PATH = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/SuiteSparse/UMFPACK/
AMD_PATH     = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/SuiteSparse/AMD/
CHOLMOD_PATH = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/SuiteSparse/CHOLMOD/
COLAMD_PATH  = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/SuiteSparse/COLAMD/
CCOLAMD_PATH = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/SuiteSparse/CCOLAMD/
CAMD_PATH    = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/SuiteSparse/CAMD/
HSL_PATH     = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/HSL/
METIS_PATH   = $(HOME)/Prive/masterProject/DarylYMLKC/Daryl/dep/metis-4.0.3/
PARDISO_PATH = /opt/pardiso/

# Inscrire le nom des lib pour chaque chemin.
ANN_LIB      = -L$(ANN_PATH)/lib/ -lANN
BLAS_LIB     = -L$(BLAS_PATH)/ -lblas
LAPACK_LIB   = -L$(LAPACK_PATH)/ -llapack
UFCONFIG_LIB = -L$(UFCONFIG_PATH)/ -lsuitesparseconfig
UMFPACK_LIB  = -L$(UMFPACK_PATH)/Lib/ -lumfpack
AMD_LIB      = -L$(AMD_PATH)/Lib/ -lamd
CHOLMOD_LIB  = -L$(CHOLMOD_PATH)/Lib/ -lcholmod
COLAMD_LIB   = -L$(COLAMD_PATH)/Lib/ -lcolamd 
CCOLAMD_LIB  = -L$(CCOLAMD_PATH)/Lib/ -lccolamd 
CAMD_LIB     = -L$(CAMD_PATH)/Lib/ -lcamd
HSL_LIB      = -L$(HSL_PATH)/lib/ -lHSL
METIS_LIB    = -L$(METIS_PATH)/ -lmetis
PARDISO_LIB  = -L$(PARDISO_PATH)/ -lpardiso $(BLAS_LIB) $(LAPACK_LIB) -lgfortran -fopenmp -lpthread -lm
