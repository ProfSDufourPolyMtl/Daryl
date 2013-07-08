/* -*- Mode: C; c-basic-offset:4 ; -*- */
/*  
 *  (C) 2007 by Argonne National Laboratory.
 *      See COPYRIGHT in top-level directory.
 */

/* This file creates strings for the most important configuration options.
   These are then used in the file src/mpi/init/initthread.c to initialize
   global variables that will then be included in both the library and 
   executables, providing a way to determine what version and features of
   MPICH2 were used with a particular library or executable. 
*/
#ifndef MPICH2INFO_H_INCLUDED
#define MPICH2INFO_H_INCLUDED

#define MPICH2_CONFIGURE_ARGS_CLEAN "CC=gcc CXX=g++ F77=gfortran FC=gfortran --prefix=/Users/yann/Prive/masterProject/DarylGD/Dependencies/MPICH/ --no-create --no-recursion"
#define MPICH2_VERSION_DATE "Mon Oct  8 14:00:48 CDT 2012"
#define MPICH2_DEVICE "ch3:nemesis"
#define MPICH2_COMPILER_CC "gcc    -O2"
#define MPICH2_COMPILER_CXX "g++   -O2"
#define MPICH2_COMPILER_F77 "gfortran   -O2"
#define MPICH2_COMPILER_FC "gfortran   -O2"

#endif
