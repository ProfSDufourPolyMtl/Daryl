C *******************************************************************
C COPYRIGHT (c) 1995 Council for the Central Laboratory
*                    of the Research Councils
C All rights reserved.
C
C None of the comments in this Copyright notice between the lines
C of asterisks shall be removed or altered in any way.
C
C This Package is intended for compilation without modification,
C so most of the embedded comments have been removed.
C
C ALL USE IS SUBJECT TO LICENCE. For full details of the ACADEMIC
C SOFTWARE LICENCE, see http://hsl.rl.ac.uk/hsl2007/cou/academic.html
C
C Please note that for an ACADEMIC Licence:
C
C 1. The Packages may only be used for academic research or teaching
C    purposes by the Licensee, and must not be copied by the Licensee for
C    use by any other persons. Use of the Packages in any commercial
C    application shall be subject to prior written agreement between
C    Hyprotech UK Limited and the Licensee on suitable terms and
C    conditions, which will include financial conditions.
C 2. All information on the Package is provided to the Licensee on the
C    understanding that the details thereof are confidential.
C 3. All publications issued by the Licensee that include results obtained
C    with the help of one or more of the Packages shall acknowledge the
C    use of the Packages. The Licensee will notify the Numerical Analysis
C    Group at Rutherford Appleton Laboratory (STFC) of any such publication.
C 4. The Packages may be modified by or on behalf of the Licensee
C    for such use in research applications but at no time shall such
C    Packages or modifications thereof become the property of the
C    Licensee. The Licensee shall make available free of charge to the
C    copyright holder for any purpose all information relating to
C    any modification.
C 5. Neither STFC nor Hyprotech UK Limited shall be liable for any
C    direct or consequential loss or damage whatsoever arising out of
C    the use of Packages by the Licensee.
C *******************************************************************
C
C Original date 23 March 2001
C  March 2001: threadsafe version of IM01
C
C 12th July 2004 Version 1.0.0. Version numbering added.
C 6th August 2004: Version 1.1.0. ICNTL(7) used to allow normalized
C                  curvature to be tested.
C 22nd February 2005 Version 1.2.0. FD05 dependence changed to FD15.
C March 2008 Version 1.2.1   Some comments reflowed to length < 73.

      SUBROUTINE MI21ID( ICNTL, CNTL, ISAVE, RSAVE )
      DOUBLE PRECISION CNTL( 5 )
      INTEGER ICNTL( 8 )
      INTEGER ISAVE(10)
      DOUBLE PRECISION RSAVE(6)
      INTEGER I
      DOUBLE PRECISION FD15AD
      EXTERNAL FD15AD
      INTRINSIC SQRT
      ICNTL( 1 ) = 6
      ICNTL( 2 ) = 6
      ICNTL( 3 ) = 0
      ICNTL( 4 ) = 0
      ICNTL( 5 ) = 0
      ICNTL( 6 ) = - 1
      ICNTL(7) = 0
      ICNTL(8) = 0
      CNTL( 1 ) = SQRT( FD15AD( 'E' ) )
      CNTL( 2 ) = 0.0
      CNTL( 3 ) = - 1.0
      CNTL(4) = 0.0
      CNTL(5) = 0.0
      DO 10 I = 1, 10
      ISAVE(I) = 0
   10 CONTINUE
      DO 20 I = 1, 6
      RSAVE(I) = 0.0
   20 CONTINUE
      RETURN
      END
      SUBROUTINE MI21AD( IACT, N, W, LDW, LOCY, LOCZ, RESID,
     *                   ICNTL, CNTL, INFO, ISAVE, RSAVE )
      DOUBLE PRECISION RESID
      INTEGER          IACT, LDW, LOCY, LOCZ, N
      DOUBLE PRECISION CNTL( 5 ), W( LDW, 4 )
      INTEGER          ICNTL( 8 ), INFO( 4 )
      INTEGER ISAVE(10)
      DOUBLE PRECISION RSAVE(6)
      DOUBLE PRECISION ONE, ZERO
      PARAMETER ( ONE = 1.0D+0, ZERO = 0.0D+0 )
      INTEGER          I, IPOS, ITMAX, B, P, Q, R, X, Z
      DOUBLE PRECISION ALPHA, BETA, BNRM2, CURV, RHO, RHO1
      DOUBLE PRECISION DDOT, DNRM2, FD15AD
      EXTERNAL         DDOT, DNRM2, FD15AD
      INTRINSIC        SQRT
      EXTERNAL         DAXPY, DCOPY, DSCAL
      IPOS  = ISAVE(1)
      ITMAX = ISAVE(2)
      B     = ISAVE(3)
      P     = ISAVE(4)
      Q     = ISAVE(5)
      R     = ISAVE(6)
      X     = ISAVE(7)
      Z     = ISAVE(8)
      BNRM2 = RSAVE(1)
      RHO   = RSAVE(2)
      RHO1  = RSAVE(3)
      CURV  = RSAVE(4)
      IF ( IACT .NE. 0 ) THEN
         IF ( IACT .LT. 0 ) GO TO 1000
         IF ( IACT .EQ. 1 .AND. ICNTL( 4 ) .EQ. 0 ) GO TO 1000
         IF ( IACT .EQ. 1 .AND. BNRM2 .EQ. ZERO ) GO TO 1000
         GO TO ( 30, 50, 60, 70 ), IPOS
      END IF
      INFO( 1 ) = 0
      IF ( N .LT. 1 ) THEN
         INFO( 1 ) = - 1
      ELSE IF ( LDW .LT. N ) THEN
         INFO( 1 ) = - 2
      END IF
      IF ( INFO( 1 ) .LT. 0 ) THEN
         IACT = - 1
         IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2000 ) INFO( 1 )
         GO TO 1000
      END IF
      B = 1
      R = B
      X = 2
      P = 3
      Q = 4
      IF ( ICNTL( 3 ) .NE. 0 ) THEN
         Z = Q
      ELSE
         Z = R
      END IF
      INFO( 2 ) = 0
      IF ( ICNTL( 6 ) .GT. 0 ) THEN
         ITMAX = ICNTL( 6 )
      ELSE
         ITMAX = N
      END IF
      IF ( CNTL( 3 ) .LE. ZERO ) CNTL( 3 ) = N * FD15AD( 'E' )
      BNRM2 = DNRM2( N, W( 1, B ), 1 )
      IF ( BNRM2. EQ. ZERO ) THEN
         IACT = 1
         DO 10 I = 1, N
            W( I, X ) = ZERO
            W( I, B ) = ZERO
   10    CONTINUE
         RESID = ZERO
         GO TO 1000
      END IF
      IF ( ICNTL( 4 ) .EQ. 0 ) THEN
         IF ( CNTL( 1 ) .LT. FD15AD('E') .OR. CNTL( 1 ) .GT. ONE ) THEN
            INFO( 1 ) = 1
            IF (ICNTL( 2 ) .GT. 0 ) THEN
               WRITE( ICNTL( 2 ), 2010 ) INFO( 1 )
               WRITE( ICNTL( 2 ), 2020 )
            END IF
            CNTL( 1 ) = SQRT( FD15AD( 'E' ) )
         END IF
      END IF
      IF ( ICNTL( 5 ) .EQ. 0 ) THEN
         DO 20 I = 1, N
            W( I, X ) = ZERO
   20    CONTINUE
         GO TO 40
      ELSE
         IF ( DNRM2( N, W( 1, X ), 1 ) .EQ. ZERO ) GO TO 40
         IPOS = 1
         IACT = 2
         LOCY = P
         LOCZ = X
         GO TO 1000
      END IF
   30 CONTINUE
      CALL DAXPY( N, - ONE, W( 1, P ), 1, W( 1, R ), 1 )
      BNRM2 = DNRM2( N, W( 1, R ), 1 )
   40 CONTINUE
      INFO( 2 ) = INFO( 2 ) + 1
      IF ( INFO( 2 ) .GT. ITMAX ) THEN
         INFO( 1 ) = - 4
         IACT = - 1
         IF (ICNTL( 1 ) .GT. 0 ) THEN
            WRITE( ICNTL( 1 ), 2000 ) INFO( 1 )
            WRITE( ICNTL( 1 ), 2030 ) ITMAX
         END IF
         GO TO 1000
      END IF
      IF ( ICNTL( 3 ) .NE. 0 ) THEN
         IPOS = 2
         IACT = 3
         LOCY = Z
         LOCZ = R
         GO TO 1000
      END IF
   50 CONTINUE
      RHO = DDOT( N, W( 1, R ), 1, W( 1, Z ), 1 )
      IF ( INFO( 2 ) .EQ. 1 ) THEN
         CALL DCOPY( N, W( 1, Z ), 1, W( 1, P ), 1 )
      ELSE
         BETA = RHO / RHO1
         CALL DSCAL( N, BETA, W( 1, P ), 1 )
         CALL DAXPY( N, ONE, W( 1, Z ), 1, W( 1, P ), 1 )
      END IF
      IPOS = 3
      IACT = 2
      LOCY = Q
      LOCZ = P
      GO TO 1000
   60 CONTINUE
      CURV = DDOT( N, W( 1, P ), 1, W( 1, Q ), 1 )
      IF (ICNTL(7).EQ.1) THEN
        IF ( CURV .LT. CNTL( 3 )*DDOT( N, W( 1, P ), 1, W( 1, P ), 1 ))
     +     INFO( 1 ) = - 3
      ELSE IF ( CURV .LT. CNTL( 3 ) ) THEN
         INFO( 1 ) = - 3
      END IF
      IF (INFO(1).EQ.-3) THEN
         IACT = - 1
         IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2000 ) INFO( 1 )
         GO TO 1000
      END IF
      ALPHA = RHO / CURV
      CALL DAXPY( N, ALPHA, W( 1, P ), 1, W( 1, X ), 1 )
      CALL DAXPY( N, - ALPHA, W( 1, Q ), 1, W( 1, R ), 1 )
      RESID = DNRM2( N, W( 1, R ), 1 )
      IPOS = 4
      IF ( ICNTL( 4 ) .NE. 0 ) THEN
         IACT = 1
         GO TO 1000
      ELSE
         IF ( RESID .LE. MAX( BNRM2 * CNTL( 1 ), CNTL( 2 ) ) ) THEN
            IACT = 1
            GO TO 1000
         END IF
      END IF
   70 CONTINUE
      RHO1 = RHO
      GO TO 40
 1000 CONTINUE
      ISAVE(1) = IPOS
      ISAVE(2) = ITMAX
      ISAVE(3) = B
      ISAVE(4) = P
      ISAVE(5) = Q
      ISAVE(6) = R
      ISAVE(7) = X
      ISAVE(8) = Z
      RSAVE(1) = BNRM2
      RSAVE(2) = RHO
      RSAVE(3) = RHO1
      RSAVE(4) = CURV
      RETURN
 2000 FORMAT( / ' Error message from MI21A/AD. INFO(1) = ', I4 )
 2010 FORMAT( / ' Warning message from MI21A/AD. INFO(1) = ', I4 )
 2020 FORMAT( ' Convergence tolerance out of range.' )
 2030 FORMAT( ' Number of iterations required exceeds the maximum of ',
     *        I8, / ' allowed by ICNTL(6)' )
      END
