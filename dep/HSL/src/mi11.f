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
C Original date 30 November 1995

C 12th July 2004 Version 1.0.0. Version numbering added.
C 22nd February 2005 Version 1.1.0. FD05 dependence changed to FD15.

      SUBROUTINE MI11ID(ICNTL,CNTL)
      DOUBLE PRECISION CNTL(2)
      INTEGER ICNTL(4)
      ICNTL(1) = 6
      ICNTL(2) = 6
      ICNTL(3) = 0
      ICNTL(4) = 0
      CNTL(1) = 0.0001D0
      CNTL(2) = 1.0D0
      RETURN
      END
      SUBROUTINE MI11AD(N,NZ,INDEX,A,IP,JCN,FACTOR,IFPTR,IW,ICNTL,CNTL,
     +                  INFO)
      DOUBLE PRECISION ONE,ZERO
      PARAMETER (ONE=1.0D0,ZERO=0.0D0)
      INTEGER N,NZ
      DOUBLE PRECISION A(NZ),CNTL(2),FACTOR(NZ)
      INTEGER ICNTL(4),IFPTR(N+1),INDEX(NZ),INFO(6),IP(N+1),IW(5*N+NZ),
     +        JCN(NZ)
      INTEGER I,IDUP,IOUT,IPERM,IROW,IWORK,JROW,K,KE,KS,LP,MP,NE,NZA,
     +        NZJ,NZNEW
      DOUBLE PRECISION FD15AD
      EXTERNAL FD15AD
      EXTERNAL MC38AD,MI11CD
      LP = ICNTL(1)
      MP = ICNTL(2)
      DO 10 I = 1,6
         INFO(I) = 0
   10 CONTINUE
      IF (CNTL(2).LT.SQRT(FD15AD('E'))) CNTL(2) = ONE
      IF (N.LT.1) THEN
         INFO(1) = -1
      ELSE IF (NZ.LT.IP(N+1)-1 .OR. NZ.LT.N) THEN
         INFO(1) = -2
      END IF
      IF (INFO(1).LT.0) THEN
         IF (LP.GT.0) WRITE (LP,FMT=9000) INFO(1)
         RETURN
      END IF
      IF (ICNTL(4).EQ.0) THEN
         DO 20 I = 1,IP(N+1) - 1
            JCN(I) = INDEX(I)
            FACTOR(I) = A(I)
   20    CONTINUE
         DO 30 I = 1,N + 1
            IFPTR(I) = IP(I)
   30    CONTINUE
      ELSE
         NE = IP(N+1) - 1
         CALL MC38AD(N,N,NE,IP,INDEX,.TRUE.,A,IFPTR,JCN,FACTOR)
      END IF
      IOUT = 0
      IDUP = 0
      NZA = 0
      IF (ICNTL(3).NE.0) THEN
         NZNEW = IFPTR(N+1) - 1
         INFO(5) = NZNEW
         GO TO 70
      END IF
      DO 40 I = 1,N
         IW(I) = 0
   40 CONTINUE
      NZNEW = 0
      KS = 1
      NZJ = 0
      DO 60 JROW = 1,N
         KE = IFPTR(JROW+1) - 1
         IFPTR(JROW+1) = IFPTR(JROW)
         DO 50 K = KS,KE
            I = JCN(K)
            IF (I.GT.N .OR. I.LT.1) THEN
               IOUT = IOUT + 1
               GO TO 50
            END IF
            IF (FACTOR(K).EQ.ZERO) THEN
               NZA = NZA + 1
               GO TO 50
            END IF
            IF (IW(I).LE.NZJ) THEN
               NZNEW = NZNEW + 1
               JCN(NZNEW) = I
               FACTOR(NZNEW) = FACTOR(K)
               IFPTR(JROW+1) = IFPTR(JROW+1) + 1
               IW(I) = NZNEW
            ELSE
               IDUP = IDUP + 1
               FACTOR(IW(I)) = FACTOR(IW(I)) + FACTOR(K)
            END IF
   50    CONTINUE
         KS = KE + 1
         NZJ = NZNEW
   60 CONTINUE
      INFO(5) = NZNEW
      IF (IOUT.GT.0) THEN
         INFO(1) = 1
         INFO(2) = IOUT
         IF (IOUT.EQ.NZ) THEN
            IF (MP.GT.0) THEN
               WRITE (MP,FMT=9010) INFO(1)
               WRITE (MP,FMT=9030) INFO(2)
            END IF
            RETURN
         END IF
      END IF
      IF (IDUP.GT.0) THEN
         INFO(1) = 1
         INFO(3) = IDUP
      END IF
      IF (NZA.GT.0) THEN
         INFO(1) = 1
         INFO(4) = NZA
         IF (NZA.EQ.NZ) THEN
            IF (MP.GT.0) THEN
               WRITE (MP,FMT=9010) INFO(1)
               WRITE (MP,FMT=9050) INFO(4)
            END IF
            RETURN
         END IF
      END IF
   70 CONTINUE
      IF (N.EQ.1) THEN
         IW(1) = 1
         IW(2) = 1
         RETURN
      END IF
      IPERM = 1
      IROW = IPERM + N
      IWORK = IROW + N
      CALL MI11CD(N,NZNEW,JCN,FACTOR,IFPTR,IW(IPERM),IW(IROW),IW(IWORK),
     +            ICNTL,CNTL,INFO)
      IF (INFO(1).EQ.-3) THEN
         IF (LP.GT.0) THEN
            WRITE (LP,FMT=9000) INFO(1)
            WRITE (LP,FMT=9020) IW(1)
         END IF
         RETURN
      END IF
      IF (INFO(6).GT.0) INFO(1) = 1
      IF (INFO(1).GT.0 .AND. MP.GT.0) THEN
         WRITE (MP,FMT=9010) INFO(1)
         IF (IOUT.GT.0) WRITE (MP,FMT=9030) INFO(2)
         IF (IDUP.GT.0) WRITE (MP,FMT=9040) INFO(3)
         IF (NZA.GT.0) WRITE (MP,FMT=9050) INFO(4)
         IF (INFO(6).GT.0) WRITE (MP,FMT=9060) INFO(6)
      END IF
      RETURN
 9000 FORMAT (/' Error message from MI11A/AD. INFO(1) = ',I4)
 9010 FORMAT (/' Warning message from MI11A/AD. INFO(1) = ',I4)
 9020 FORMAT (/' The permuted matrix has ',I6,' zeros on the diagonal.')
 9030 FORMAT (/I6,' indices are out-of-range.')
 9040 FORMAT (/I6,' duplicated entries were entered.')
 9050 FORMAT (/I6,' matrix entries with value zero were entered.')
 9060 FORMAT (/I6,' diagonal entries were increased during the ',
     +       'elimination process.')
      END
      SUBROUTINE MI11BD(TRANS,N,NZ,JCN,FACTOR,IFPTR,IW,Y,Z,W)
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D0)
      INTEGER N,NZ
      LOGICAL TRANS
      DOUBLE PRECISION FACTOR(NZ),W(*),Y(N),Z(N)
      INTEGER IFPTR(N+1),IW(2*N),JCN(NZ)
      DOUBLE PRECISION T
      INTEGER I,IE,IR,IS,J
      IF (TRANS) GO TO 50
      DO 20 I = 1,N
         T = ZERO
         IS = IFPTR(I)
         IE = IW(N+I) - 1
         DO 10 IR = IS,IE
            T = T + FACTOR(IR)*Y(JCN(IR))
   10    CONTINUE
         Y(I) = (Z(IW(I))-T)/FACTOR(IW(N+I))
   20 CONTINUE
      DO 40 I = N - 1,1,-1
         T = ZERO
         IS = IW(N+I) + 1
         IE = IFPTR(I+1) - 1
         DO 30 IR = IS,IE
            T = T + FACTOR(IR)*Y(JCN(IR))
   30    CONTINUE
         Y(I) = Y(I) - T
   40 CONTINUE
      RETURN
   50 CONTINUE
      DO 60 I = 1,N
         W(I) = Z(I)
   60 CONTINUE
      DO 80 I = 1,N - 1
         IS = IW(N+I) + 1
         IE = IFPTR(I+1) - 1
         DO 70 IR = IS,IE
            J = JCN(IR)
            W(J) = W(J) - W(I)*FACTOR(IR)
   70    CONTINUE
   80 CONTINUE
      DO 100 I = N,1,-1
         W(I) = W(I)/FACTOR(IW(N+I))
         IS = IFPTR(I)
         IE = IW(N+I) - 1
         DO 90 IR = IS,IE
            J = JCN(IR)
            W(J) = W(J) - W(I)*FACTOR(IR)
   90    CONTINUE
  100 CONTINUE
      DO 110 I = 1,N
         Y(IW(I)) = W(I)
  110 CONTINUE
      RETURN
      END
      SUBROUTINE MI11CD(N,NZ,JCN,FACTOR,IFPTR,IPERM,IROW,IW,ICNTL,CNTL,
     +                  INFO)
      INTEGER N,NZ
      DOUBLE PRECISION CNTL(2),FACTOR(NZ)
      INTEGER ICNTL(4),IFPTR(N+1),INFO(6),IPERM(N),IROW(N),IW(3*N+NZ),
     +        JCN(NZ)
      DOUBLE PRECISION AMAXC,AMAXR,ATEMP
      INTEGER I,IE,IK,IS,ITEMP,J,JROW,K,KDIAG,KDUMMY,KE,KJ,KLO,KMAX,KOR,
     +        KS,L,N1,N2,NUMNZ,INFO6
      EXTERNAL MC21AD,MC22AD
      INTRINSIC ABS,MAX,MIN
      DOUBLE PRECISION ZERO
      PARAMETER (ZERO=0.0D0)
      DO 30 K = 1,N
         KS = IFPTR(K)
         KE = IFPTR(K+1) - 1
         DO 10 L = KS,KE
            IF (JCN(L).EQ.K .AND. ICNTL(3).EQ.0) GO TO 30
            IF (JCN(L).EQ.K) GO TO 20
   10    CONTINUE
         GO TO 50
   20    KDIAG = L
         IF (FACTOR(KDIAG).EQ.ZERO) GO TO 50
   30 CONTINUE
      DO 40 I = 1,N
         IPERM(I) = I
   40 CONTINUE
      GO TO 90
   50 CONTINUE
      DO 60 I = 1,N
         IROW(I) = IFPTR(I+1) - IFPTR(I)
   60 CONTINUE
      CALL MC21AD(N,JCN,NZ,IFPTR,IROW,IPERM,NUMNZ,IW)
      IF (NUMNZ.LT.N) THEN
         INFO(1) = -3
         IPERM(1) = NUMNZ
         RETURN
      END IF
      DO 70 I = 1,N
         IW(I) = I
   70 CONTINUE
      N1 = N + 1
      N2 = N1 + 2*N
      CALL MC22AD(N,JCN,FACTOR,NZ,IROW,IPERM,IW,IW(N1),IW(N2))
      DO 80 I = 1,N
         IFPTR(I+1) = IFPTR(I) + IROW(I)
   80 CONTINUE
   90 CONTINUE
      KMAX = NZ
      DO 140 JROW = 1,N
         J = N + 1 - JROW
         KLO = IFPTR(J) + 1
         IF (KLO.GT.KMAX) GO TO 130
         KOR = KMAX
         DO 120 KDUMMY = KLO,KMAX
            ATEMP = FACTOR(KOR-1)
            ITEMP = JCN(KOR-1)
            DO 100 K = KOR,KMAX
               IK = JCN(K)
               IF (ITEMP.LE.IK) GO TO 110
               JCN(K-1) = IK
               FACTOR(K-1) = FACTOR(K)
  100       CONTINUE
            K = KMAX + 1
  110       JCN(K-1) = ITEMP
            FACTOR(K-1) = ATEMP
            KOR = KOR - 1
  120    CONTINUE
  130    KMAX = KLO - 2
  140 CONTINUE
      DO 160 K = 1,N
         KS = IFPTR(K)
         KE = IFPTR(K+1) - 1
         DO 150 L = KS,KE
            IF (JCN(L).EQ.K) THEN
               IROW(K) = L
               GO TO 160
            END IF
  150    CONTINUE
  160 CONTINUE
      DO 260 K = 1,N
         KDIAG = IROW(K)
         IF (KDIAG.EQ.KE) THEN
            IF (ABS(FACTOR(KDIAG)).LT.CNTL(2)) THEN
               FACTOR(KDIAG) = CNTL(2)
               INFO(6) = INFO(6) + 1
            END IF
            GO TO 260
         END IF
         AMAXR = ZERO
         KS = IROW(K) + 1
         KE = IFPTR(K+1) - 1
         DO 170 L = KS,KE
            AMAXR = MAX(AMAXR,ABS(FACTOR(L)))
  170    CONTINUE
         INFO6 = INFO(6)
         IF (ABS(FACTOR(KDIAG)).LT.CNTL(1)*AMAXR) THEN
            AMAXC = ZERO
            DO 190 I = K + 1,N
               IS = IFPTR(I)
               IE = IROW(I) - 1
               DO 180 L = IS,IE
                  IF (K.EQ.JCN(L)) THEN
                     AMAXC = MAX(AMAXC,ABS(FACTOR(L)))
                     GO TO 190
                  ELSE IF (K.LT.JCN(L)) THEN
                     GO TO 190
                  END IF
  180          CONTINUE
  190       CONTINUE
            IF (ABS(FACTOR(KDIAG)).LT.CNTL(1)*AMAXC) THEN
               FACTOR(KDIAG) = MIN(AMAXC,AMAXR)
               INFO6 = INFO6 + 1
            END IF
         END IF
         IF (ABS(FACTOR(KDIAG)).LT.CNTL(1)) THEN
            FACTOR(KDIAG) = CNTL(2)
            IF (INFO6.EQ.INFO(6)) INFO6 = INFO6 + 1
         END IF
         INFO(6) = INFO6
         DO 200 L = KS,KE
            FACTOR(L) = FACTOR(L)/FACTOR(KDIAG)
  200    CONTINUE
         DO 250 I = K + 1,N
            IS = IFPTR(I)
            IE = IROW(I) - 1
            DO 210 L = IS,IE
               IF (K.EQ.JCN(L)) THEN
                  IK = L
                  GO TO 220
               ELSE IF (K.LT.JCN(L)) THEN
                  GO TO 250
               END IF
  210       CONTINUE
            GO TO 250
  220       CONTINUE
            KJ = KDIAG + 1
            IE = IFPTR(I+1) - 1
            DO 240 J = IK + 1,IE
  230          CONTINUE
               IF (JCN(KJ).GT.JCN(J)) GO TO 240
               IF (JCN(KJ).LT.JCN(J)) THEN
                  KJ = KJ + 1
                  IF (KJ.GT.KE) GO TO 250
                  GO TO 230
               ELSE
                  FACTOR(J) = FACTOR(J) - FACTOR(IK)*FACTOR(KJ)
               END IF
  240       CONTINUE
  250    CONTINUE
  260 CONTINUE
      RETURN
      END
