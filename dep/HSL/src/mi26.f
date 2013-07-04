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
C Original date 29 March 2001
C  March 2001: threadsafe version of MI06 and extend control arguments

C 12th July 2004 Version 1.0.0. Version numbering added.
C 22nd February 2005 Version 1.1.0. FD05 dependence changed to FD15.

      SUBROUTINE MI26ID(ICNTL,CNTL,ISAVE,RSAVE)
      DOUBLE PRECISION CNTL(5)
      INTEGER ICNTL(8)
      INTEGER ISAVE(14)
      DOUBLE PRECISION RSAVE(9)
      INTEGER I
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D+0)
      DOUBLE PRECISION FD15AD
      EXTERNAL FD15AD
      INTRINSIC SQRT
      ICNTL(1) = 6
      ICNTL(2) = 6
      ICNTL(3) = 0
      ICNTL(4) = 0
      ICNTL(5) = 0
      ICNTL(6) = -1
      ICNTL(7) = 0
      ICNTL(8) = 0
      CNTL(1) = SQRT(FD15AD('E'))
      CNTL(2) = ZERO
      CNTL(3) = FD15AD('E')
      CNTL(4) = ZERO
      CNTL(5) = ZERO
      DO 10 I = 1, 14
      ISAVE(I) = 0
   10 CONTINUE
      DO 20 I = 1, 9
      RSAVE(I) = 0.0
   20 CONTINUE
      RETURN
      END
      SUBROUTINE MI26AD(IACT,N,W,LDW,LOCY,LOCZ,RESID,ICNTL,CNTL,INFO,
     +                 ISAVE,RSAVE)
      DOUBLE PRECISION RESID
      INTEGER IACT,LDW,LOCY,LOCZ,N
      DOUBLE PRECISION CNTL(5),W(LDW,8)
      INTEGER ICNTL(8),INFO(4)
      INTEGER ISAVE(14)
      DOUBLE PRECISION RSAVE(9)
C***************************************************
      DOUBLE PRECISION ONE,ZERO
      PARAMETER (ONE=1.0D+0,ZERO=0.0D+0)
      DOUBLE PRECISION ALPHA,BETA,BNRM2,OMEGA,RHO,RHO1,RNRM2,RTNRM2,
     +                 RSTOP,SNORM2,TNORM2
      INTEGER B,I,IPOS,ITMAX,P,PHAT,R,RTLD,S,SHAT,T,V,X
      DOUBLE PRECISION DDOT,DNRM2,FD15AD
      EXTERNAL DDOT,DNRM2,FD15AD
      INTRINSIC ABS,MAX,SQRT
      EXTERNAL DAXPY,DCOPY,DSCAL
      IPOS   = ISAVE(1)
      ITMAX  = ISAVE(2)
      B      = ISAVE(3)
      R      = ISAVE(4)
      X      = ISAVE(5)
      P      = ISAVE(6)
      S      = ISAVE(7)
      T      = ISAVE(8)
      V      = ISAVE(9)
      PHAT   = ISAVE(10)
      RTLD   = ISAVE(11)
      SHAT   = ISAVE(12)
      BNRM2  = RSAVE(1)
      ALPHA  = RSAVE(2)
      BETA   = RSAVE(3)
      RHO    = RSAVE(4)
      RHO1   = RSAVE(5)
      RSTOP  = RSAVE(6)
      OMEGA  = RSAVE(7)
      IF (IACT.EQ.0) GO TO 10
      IF (IACT.LT.0) GO TO 1000
      IF (IACT.EQ.1 .AND. ICNTL(4).EQ.0) GO TO 1000
      IF (IACT.EQ.1 .AND. BNRM2.EQ.ZERO) GO TO 1000
      IF (IPOS.EQ.1) GO TO 40
      IF (IPOS.EQ.2) GO TO 70
      IF (IPOS.EQ.3) GO TO 80
      IF (IPOS.EQ.4) GO TO 90
      IF (IPOS.EQ.5) GO TO 100
      IF (IPOS.EQ.6) GO TO 110
      IF (IPOS.EQ.7) GO TO 120
   10 CONTINUE
      INFO(1) = 0
      IF (N.LE.0) THEN
         INFO(1) = -1
      ELSE IF (LDW.LT.MAX(1,N)) THEN
         INFO(1) = -2
      END IF
      IF (INFO(1).LT.0) THEN
         IACT = -1
         IF (ICNTL(1).GT.0) WRITE (ICNTL(1),FMT=9000) INFO(1)
         GO TO 1000
      END IF
      B = 1
      X = 2
      R = 1
      RTLD = 3
      P = 4
      V = 5
      T = 6
      PHAT = 7
      SHAT = 8
      S = 1
      INFO(2) = 0
      ITMAX = N
      IF (ICNTL(6).GT.0) ITMAX = ICNTL(6)
      BNRM2 = DNRM2(N,W(1,B),1)
      IF (BNRM2.EQ.ZERO) THEN
         IACT = 1
         DO 20 I = 1,N
            W(I,X) = ZERO
            W(I,B) = ZERO
   20    CONTINUE
         RESID = ZERO
         GO TO 1000
      END IF
      IF (ICNTL(4).EQ.0) THEN
         IF (CNTL(1).LT.FD15AD('E') .OR. CNTL(1).GT.ONE) THEN
            INFO(1) = 1
            IF (ICNTL(2).GT.0) THEN
               WRITE (ICNTL(2),FMT=9010) INFO(1)
               WRITE (ICNTL(2),FMT=9020)
            END IF
            CNTL(1) = SQRT(FD15AD('E'))
         END IF
      END IF
      IF (ICNTL(5).EQ.0) THEN
         DO 30 I = 1,N
            W(I,X) = ZERO
   30    CONTINUE
         GO TO 50
      ELSE
         IF (DNRM2(N,W(1,X),1).EQ.ZERO) GO TO 50
         IPOS = 1
         IACT = 2
         LOCY = P
         LOCZ = X
         GO TO 1000
      END IF
   40 CALL DAXPY(N,-ONE,W(1,P),1,W(1,R),1)
   50 CONTINUE
      RSTOP = DNRM2(N,W(1,R),1)
      CALL DCOPY(N,W(1,R),1,W(1,RTLD),1)
   60 CONTINUE
      INFO(2) = INFO(2) + 1
Check maximum number of iterations has not been exceeded.
      IF (INFO(2).GT.ITMAX) THEN
         INFO(1) = -4
         IACT = -1
         IF (ICNTL(1).GT.0) THEN
            WRITE (ICNTL(1),FMT=9000) INFO(1)
            WRITE (ICNTL(1),FMT=9030) ITMAX
         END IF
         GO TO 1000
      END IF
      RHO = DDOT(N,W(1,RTLD),1,W(1,R),1)
      IF (ABS(RHO).LT.CNTL(3)*N) THEN
         RNRM2 = DNRM2(N,W(1,R),1)
         RTNRM2 = DNRM2(N,W(1,RTLD),1)
         IF (ABS(RHO).LT.CNTL(3)*RNRM2*RTNRM2) THEN
            INFO(1) = -3
            IACT = -1
            IF (ICNTL(1).GT.0) WRITE (ICNTL(1),FMT=9000) INFO(1)
            GO TO 1000
         END IF
      END IF
      IF (INFO(2).GT.1) THEN
         BETA = (RHO/RHO1)* (ALPHA/OMEGA)
         CALL DAXPY(N,-OMEGA,W(1,V),1,W(1,P),1)
         CALL DSCAL(N,BETA,W(1,P),1)
         CALL DAXPY(N,ONE,W(1,R),1,W(1,P),1)
      ELSE
         CALL DCOPY(N,W(1,R),1,W(1,P),1)
      END IF
      IF (ICNTL(3).NE.0) THEN
         IPOS = 2
         IACT = 3
         LOCY = PHAT
         LOCZ = P
         GO TO 1000
      ELSE
         CALL DCOPY(N,W(1,P),1,W(1,PHAT),1)
      END IF
   70 CONTINUE
      IPOS = 3
      IACT = 2
      LOCY = V
      LOCZ = PHAT
      GO TO 1000
   80 CONTINUE
      ALPHA = RHO/DDOT(N,W(1,RTLD),1,W(1,V),1)
      CALL DAXPY(N,-ALPHA,W(1,V),1,W(1,R),1)
      CALL DAXPY(N,ALPHA,W(1,PHAT),1,W(1,X),1)
      RESID = DNRM2(N,W(1,S),1)
      IPOS = 4
      IF (ICNTL(4).NE.0) THEN
         IACT = 1
         GO TO 1000
      ELSE
         IF (RESID.LE.MAX(CNTL(2),RSTOP*CNTL(1))) THEN
            IACT = 1
            GO TO 1000
         END IF
      END IF
   90 CONTINUE
      IF (ICNTL(3).NE.0) THEN
         IPOS = 5
         IACT = 3
         LOCY = SHAT
         LOCZ = S
         GO TO 1000
      ELSE
         CALL DCOPY(N,W(1,S),1,W(1,SHAT),1)
      END IF
  100 CONTINUE
      IPOS = 6
      IACT = 2
      LOCY = T
      LOCZ = SHAT
      GO TO 1000
  110 CONTINUE
      OMEGA = DDOT(N,W(1,T),1,W(1,S),1)/DDOT(N,W(1,T),1,W(1,T),1)
      IF (ABS(OMEGA).LT.CNTL(3)*N) THEN
         SNORM2 = DNRM2(N,W(1,S),1)
         TNORM2 = DNRM2(N,W(1,T),1)
         IF (ABS(RHO).LT.CNTL(3)*SNORM2/TNORM2) THEN
            INFO(1) = -3
            IACT = -1
            IF (ICNTL(1).GT.0) WRITE (ICNTL(1),FMT=9000) INFO(1)
            GO TO 1000
         END IF
      END IF
      CALL DAXPY(N,OMEGA,W(1,SHAT),1,W(1,X),1)
      CALL DAXPY(N,-OMEGA,W(1,T),1,W(1,R),1)
      RESID = DNRM2(N,W(1,R),1)
      IPOS = 7
      IF (ICNTL(4).NE.0) THEN
         IACT = 1
         GO TO 1000
      ELSE
         IF (RESID.LE.MAX(CNTL(2),RSTOP*CNTL(1))) THEN
            IACT = 1
            GO TO 1000
         END IF
      END IF
  120 CONTINUE
      RHO1 = RHO
      GO TO 60
 1000 CONTINUE
      ISAVE(1)  = IPOS
      ISAVE(2)  = ITMAX
      ISAVE(3)  = B
      ISAVE(4)  = R
      ISAVE(5)  = X
      ISAVE(6)  = P
      ISAVE(7)  = S
      ISAVE(8)  = T
      ISAVE(9)  = V
      ISAVE(10) = PHAT
      ISAVE(11) = RTLD
      ISAVE(12) = SHAT
      RSAVE(1)  = BNRM2
      RSAVE(2)  = ALPHA
      RSAVE(3)  = BETA
      RSAVE(4)  = RHO
      RSAVE(5)  = RHO1
      RSAVE(6)  = RSTOP
      RSAVE(7)  = OMEGA
      RETURN
 9000 FORMAT (/' Error message from MI26A/AD. INFO(1) = ',I4)
 9010 FORMAT (/' Warning message from MI26A/AD. INFO(1) = ',I4)
 9020 FORMAT (' Convergence tolerance out of range.')
 9030 FORMAT (' Number of iterations required exceeds the maximum of ',
     +       I8,/' allowed by ICNTL(6)')
      END
