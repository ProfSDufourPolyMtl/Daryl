C COPYRIGHT (c) 1989 AEA Technology and
C Council for the Central Laboratory of the Research Councils
C Original date March 2005
C 6th March 2005 Version 1.0.0. Originally ZA02.

      DOUBLE PRECISION FUNCTION ZA12AD(X)
      DOUBLE PRECISION X

C  Returns the current CPU time in seconds when compiled
C  on a Generic Unix machine.  This version is appropriate
C  for Compaq/Dec, HP, Silicon Graphics, Sun and Intel(Linux)
C  machines, using default compilers.

      REAL RRTIME(2)
      REAL ETIME
      EXTERNAL ETIME

C  Note: DTIME can be used for time difference
      ZA12AD = ETIME(RRTIME)

      END
