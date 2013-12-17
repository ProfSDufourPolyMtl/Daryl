# Jeu de compilateurs pour Daryl et HSL seulement et flag de base.
# GNU
DARYL_F90 = gfortran
DARYL_CC  = gcc

DARYL_F90FLAGS = -cpp -O2 -m64 -ffixed-form
DARYL_CCFLAGS  = -O2 -m64

# INTEL
#DARYL_F90 = ifort
#DARYL_CC  = icc

#DARYL_F90FLAGS = -cpp -O2 -m64 -FI
#DARYL_CCFLAGS  = -O2 -m64

# DEBUGGAGE
#DARYL_F90 = ifort
#DARYL_CC  = icc

#DARYL_F90FLAGS = -cpp -O2 -FI -m64 -assume realloc_lhs -check all -traceback -warn all -fstack-protector -assume protect_parens -implicitnone -nofor-main
#DARYL_CCFLAGS  = -O2 -m64


# POUR LA DISTRIBUTION
# Inscrire le chemin absolu pour les librairies.

# ANN_PATH     = $(HOME)/Project/Daryl/dep/ann_1.1.2/
# BLAS_PATH    = $(HOME)/Project/Daryl/dep/BLAS/
# LAPACK_PATH  = $(HOME)/Project/Daryl/dep/lapack-3.5.0/
# UFCONFIG_PATH= $(HOME)/Project/Daryl/dep/dep/SuiteSparse/SuiteSparse_config/
# UMFPACK_PATH = $(HOME)/Project/Daryl/dep/SuiteSparse/UMFPACK/
# AMD_PATH     = $(HOME)/Project/Daryl/dep/SuiteSparse/AMD/
# CHOLMOD_PATH = $(HOME)/Project/Daryl/dep/SuiteSparse/CHOLMOD/
# COLAMD_PATH  = $(HOME)/Project/Daryl/dep/SuiteSparse/COLAMD/
# CCOLAMD_PATH = $(HOME)/Project/Daryl/dep/SuiteSparse/CCOLAMD/
# CAMD_PATH    = $(HOME)/Project/Daryl/dep/SuiteSparse/CAMD/
# HSL_PATH     = $(HOME)/Project/Daryl/dep/SuiteSparse/HSL/
# METIS_PATH   = $(HOME)/Project/Daryl/dep/metis-4.0.3/
# PARDISO_PATH = /opt/pardiso/

# POUR LE DEVELOPPEMENT
# Vous pouvez aussi utiliser le chemin du point de vue d'un dossier dans pblms/<qqc>.
ANN_PATH     = ../../dep/ann_1.1.2/
BLAS_PATH    = ../../dep/BLAS/
LAPACK_PATH  = ../../dep/lapack-3.5.0/
UFCONFIG_PATH= ../../dep/SuiteSparse/SuiteSparse_config/
UMFPACK_PATH = ../../dep/SuiteSparse/UMFPACK/
AMD_PATH     = ../../dep/SuiteSparse/AMD/
CHOLMOD_PATH = ../../dep/SuiteSparse/CHOLMOD/
COLAMD_PATH  = ../../dep/SuiteSparse/COLAMD/
CCOLAMD_PATH = ../../dep/SuiteSparse/CCOLAMD/
CAMD_PATH    = ../../dep/SuiteSparse/CAMD/
HSL_PATH     = ../../dep/HSL/
METIS_PATH   = ../../dep/metis-4.0.3/
PARDISO_PATH = /opt/pardiso/


# Inscrire le nom des lib pour chaque chemin.
ANN_LIB      = -L$(ANN_PATH)/lib/ -lANN
BLAS_LIB     = -L$(BLAS_PATH)/ -lblas
LAPACK_LIB   = -L$(LAPACK_PATH)/ -llapack
UMFPACK_LIB  = -L$(UMFPACK_PATH)/ -lumfpack
AMD_LIB      = -L$(AMD_PATH)/ -lamd
CHOLMOD_LIB  = -L$(CHOLMOD_PATH)/ -lcholmod
COLAMD_LIB   = -L$(COLAMD_PATH)/ -lcolamd 
CCOLAMD_LIB  = -L$(CCOLAMD_PATH)/ -lccolamd 
CAMD_LIB     = -L$(CAMD_PATH)/ -lcamd
HSL_LIB      = -L$(HSL_PATH)/lib/ -lHSL
METIS_LIB    = -L$(METIS_PATH)/ -lmetis
PARDISO_LIB  = -L$(PARDISO_PATH)/ -lpardiso $(BLAS_LIB) $(LAPACK_LIB) -lgfortran -fopenmp -lpthread -lm
