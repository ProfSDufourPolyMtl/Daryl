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
C Use of MC23 changed to MC25 to make threadsafe
C 3/12/2002: Incorrect f90 style dummy argument changed to f77
C            style in MI12D/E

C 12th July 2004 Version 1.0.0. Version numbering added.
C 22nd February 2005 Version 1.1.0. FD05 dependence changed to FD15.

      SUBROUTINE MI12ID( ICNTL, CNTL )
      INTEGER          ICNTL( 6 )
      DOUBLE PRECISION CNTL( 1 )
      ICNTL( 1 ) = 6
      ICNTL( 2 ) = 6
      ICNTL( 3 ) = 10
      ICNTL( 4 ) = 1
      ICNTL( 5 ) = 1
      ICNTL( 6 ) = 1
      CNTL( 1 ) = 0.1
      RETURN
      END
      SUBROUTINE MI12AD( N , A , IRNA  , LA    , IPCA  , IWORK , LIWORK,
     *                   WORK  , LWORK , ICNTL , CNTL  , INFO )
      INTEGER          N , LA
      INTEGER          LIWORK, LWORK
      INTEGER          IRNA  ( LA     ), IPCA  ( N + 1  )
      INTEGER          IWORK ( LIWORK )
      INTEGER          INFO  ( 9      ), ICNTL ( 6      )
      DOUBLE PRECISION A     ( LA     )
      DOUBLE PRECISION WORK  ( LWORK  ), CNTL  ( 1 )
      INTEGER          I , J , K, IW1, IW, NB, NBLOCK, LINV
      INTEGER          ISTART, W1, MMAX  , NMAX  , IPERMR
      INTEGER          ISM1  , IPP   , NNZINV, IPERMC
      INTEGER          AA    , IIRNA , IIPCA , IPOFFD, LAA
      INTEGER          IPINV, IRNINV, INV, ICNT25(10), INFO25(10)
      INTEGER          MAXRL , MAXIN , NP1   , IDISP( 2 )
      DOUBLE PRECISION ZERO  , ONE   , DET   , A2BY2( 2, 2 )
      PARAMETER      ( ZERO = 0.0D+0 , ONE = 1.0D+0 )
      EXTERNAL MC25AD
      ICNT25( 1 ) = ICNTL( 1 )
      ICNT25( 2 ) = 1
      DO 10 I = 1, 9
         INFO( I ) = 0
   10 CONTINUE
      NP1 = N + 1
      IF ( N .LT. 1 ) THEN
         IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2040 )
         INFO( 1 ) = - 5
         RETURN
      END IF
      IF ( LA .LT. IPCA( NP1 ) - 1 ) THEN
         IF ( ICNTL( 1 ) .GT. 0 )
     *        WRITE( ICNTL( 1 ), 2020 ) IPCA( NP1 ) - 1
         INFO( 1 ) = - 6
         RETURN
      END IF
      DO 20 I = 1, IPCA( NP1 ) - 1
         IF ( IRNA( I ) .LT. 1 .OR. IRNA( I ) .GT. N ) THEN
            IF ( ICNTL( 2 ) .GT. 0 )
     *           WRITE( ICNTL( 2 ), 2000 ) I, IRNA( I ), A( I )
            INFO( 1 ) = 2
            INFO( 7 ) = INFO( 7 ) + 1
            IRNA( I ) = 1
            A( I ) = ZERO
         END IF
   20 CONTINUE
      NMAX  = MAX( 1, N )
      MMAX  = MIN( NMAX, MAX( 1, ICNTL( 3 ) ) )
      MAXIN = 5 * N + 2 + MAX( 7 * N,
     *                         4 * N + IPCA( NP1 ) + ICNTL( 5 ) + 1 )
      MAXRL = 3 * N + MMAX * ( N + MMAX )
      LAA = IPCA( NP1 ) + N - 1
      IF ( MAXIN + LAA .GT. LIWORK ) THEN
         IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2030 ) MAXIN + LAA
         INFO( 1 ) = - 1
         RETURN
      END IF
      IF ( MAXRL + LAA .GT. LWORK ) THEN
         IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2060 ) MAXRL + LAA
         INFO( 1 ) = - 2
         RETURN
      END IF
      LAA = MAX( LAA, MIN( LIWORK - MAXIN, LWORK - MAXRL ) )
      IPERMR = 0
      IPERMC = IPERMR + N
      IPOFFD = IPERMC + N
      IIRNA  = IPOFFD + NP1
      IIPCA  = LIWORK - NP1
      IW1    = IIPCA  - 2 * N
      IW     = IW1    - 5 * N
      AA = 0
      IF ( ICNTL( 6 ) .EQ. 1 ) THEN
         DO 30 I = 1, N
            IWORK( IIPCA + I + 1 ) = IPCA( I + 1 ) - IPCA( I )
   30    CONTINUE
         DO 40 I = 1, IPCA( NP1 ) - 1
            IWORK( IIRNA + I ) = IRNA( I )
            WORK ( AA    + I ) = A( I )
   40    CONTINUE
         CALL MC25AD( N     , IWORK( IIRNA + 1 ), WORK( AA + 1 ), LAA,
     *                IWORK( IIPCA  + 2 ), IDISP,
     *                IWORK( IPERMC + 1 ), IWORK( IPERMR + 1 ),
     *                IWORK( IPOFFD + 2 ), IWORK( IW + 1 ),
     *                IWORK( IW1    + 1 ), ICNT25, INFO25 )
         IF ( INFO25( 1 ) .LT. 0 ) THEN
            IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2050 )
            INFO( 1 ) = - 4
            GO TO 600
         END IF
         INFO( 3 ) = INFO25(4)
         INFO( 4 ) = INFO25(5)
      ELSE
         INFO( 3 ) = 1
         INFO( 4 ) = N
      END IF
      IW  = LIWORK - 4 * N - 1 - MAX( 1, ICNTL( 5 ) ) - IPCA( NP1 )
      IW1 = IW + NP1
      W1 = LWORK - 3 * N - MMAX * ( N + MMAX )
      IF ( INFO( 3 ) .EQ. 1 ) THEN
         LINV   = IW1
         IPINV  = 0
         IRNINV = IPINV + NP1
         INV    = AA + 0
         CALL MI12CD( N, A, IRNA, LA, IPCA, WORK( INV + 1 ),
     *                IWORK( IRNINV + 1 ), LINV  , IWORK( IPINV + 1 ),
     *                IWORK( IW1 + 1 ), LIWORK - IW1,
     *                WORK( W1 + 1 ), LWORK - W1, ICNTL, CNTL, INFO )
         INFO( 8 ) = IWORK( IRNINV ) - 1
         INFO( 5 ) = IRNINV + IWORK( IRNINV ) - 1
         INFO( 6 ) = INFO( 8 ) + N
         NBLOCK = 1
         NNZINV = 0
         IF ( INFO( 1 ) .LT. 0 ) GO TO 600
      ELSE
         LINV   = IDISP( 2 ) - IDISP( 1 ) - NP1
         NNZINV = IDISP( 1 ) - 1
         IPINV  = IIRNA + NNZINV
         IRNINV = IPINV + NP1
         INV    = AA + NNZINV
         IWORK( IPOFFD + 1 ) = 1
         IWORK( IIPCA  + 1 ) = IDISP( 2 )
         DO 120 I = 2, NP1
            IWORK( IIPCA + I ) = IWORK( IIPCA + I ) +
     *                           IWORK( IIPCA + I - 1 )
            IWORK( IPOFFD + I ) = IWORK( IPOFFD + I ) +
     *                            IWORK( IPOFFD + I - 1 )
  120    CONTINUE
         ISTART = 1
         ISM1   = ISTART - 1
         NBLOCK = 1
         IWORK( IPINV + ISTART ) = 1
         DO 300 I = 1, N
            IF ( IWORK( IPERMC + I ) .LT. 0 .OR. I .EQ. N ) THEN
               NB = I - ISM1
               J = IWORK( IIPCA + ISTART )
               IPP = IWORK( IPINV + ISTART )
               IF ( NB .EQ. 1 ) THEN
                  INFO( 9 ) = MAX( INFO( 9 ), 1 )
                  IF ( WORK( AA + J ) .EQ. ZERO ) THEN
                     IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2050 )
                     INFO( 1 ) = - 4
                     GO TO 600
                  END IF
                  WORK( INV + IPP ) = ONE / WORK( AA + J )
                  IWORK( IRNINV + IPP ) = ISTART
                  IWORK( IPINV + ISTART + 1 ) = IPP + 1
               ELSE IF ( NB .EQ. 2 ) THEN
                  IF ( IWORK( IIRNA + J ) .EQ. ISTART ) THEN
                     A2BY2( 1, 1 ) = WORK( AA + J )
                     A2BY2( 2, 1 ) = WORK( AA + J + 1 )
                  ELSE
                     A2BY2( 1, 1 ) = WORK( AA + J + 1 )
                     A2BY2( 2, 1 ) = WORK( AA + J )
                  END IF
                  IF ( IWORK( IIRNA + J + 2 ) .EQ. ISTART ) THEN
                     A2BY2( 1, 2 ) = WORK( AA + J + 2 )
                     A2BY2( 2, 2 ) = WORK( AA + J + 3 )
                  ELSE
                     A2BY2( 1, 2 ) = WORK( AA + J + 3 )
                     A2BY2( 2, 2 ) = WORK( AA + J + 2 )
                  END IF
                  DET = A2BY2( 1, 1 ) * A2BY2( 2, 2 ) -
     *                  A2BY2( 2, 1 ) * A2BY2( 1, 2 )
                  IF ( DET .EQ. ZERO ) THEN
                     INFO( 1 ) = - 4
                     IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2050 )
                     GO TO 600
                  END IF
                  IF (  A2BY2( 2, 2 ) .NE. ZERO )  THEN
                     WORK( INV + IPP ) = A2BY2( 2, 2 ) / DET
                     IWORK( IRNINV + IPP ) = ISTART
                     IPP = IPP + 1
                  END IF
                  IF (  A2BY2( 2, 1 ) .NE. ZERO )  THEN
                     WORK( INV + IPP ) = - A2BY2( 2, 1 ) / DET
                     IWORK( IRNINV + IPP ) = ISTART + 1
                     IPP = IPP + 1
                  END IF
                  IWORK( IPINV + ISTART + 1 ) = IPP
                  IF (  A2BY2( 1, 2 ) .NE. ZERO )  THEN
                     WORK( INV + IPP ) = - A2BY2( 1, 2 ) / DET
                     IWORK( IRNINV + IPP ) = ISTART
                     IPP = IPP + 1
                  END IF
                  IF (  A2BY2( 1, 1 ) .NE. ZERO )  THEN
                     WORK( INV + IPP ) = A2BY2( 1, 1 ) / DET
                     IWORK( IRNINV + IPP ) = ISTART + 1
                     IPP = IPP + 1
                  END IF
                  IWORK( IPINV + ISTART + 2 ) = IPP
               ELSE
                  DO 210 K = IWORK( IIPCA + ISTART ),
     *                       IWORK( IIPCA + I + 1 ) - 1
                     IWORK( IIRNA + K ) = IWORK( IIRNA + K ) - ISM1
  210             CONTINUE
                  IWORK( IW + 1 ) = 1
                  DO 230 K = 1, NB
                     IWORK( IW + K + 1 ) = IWORK( IW + K ) +
     *                                     IWORK( IIPCA + ISTART + K ) -
     *                                     IWORK( IIPCA + ISM1 + K )
  230             CONTINUE
                  CALL MI12CD( NB, WORK( AA + J ), IWORK( IIRNA + J ),
     *                         LAA - J + 1, IWORK( IW + 1 ),
     *                         WORK( INV + IPP ), IWORK( IRNINV + IPP ),
     *                         LINV - IPP , IWORK( IPINV + ISTART ),
     *                         IWORK( IW1 + 1 ), LIWORK - IW1,
     *                         WORK ( W1  + 1 ), LWORK  - W1 ,
     *                         ICNTL , CNTL  , INFO )
                  IF ( INFO( 1 ) .LT. 0 ) GO TO 600
                  DO 240 K = ISTART, I + 1
                     IWORK( IPINV + K ) = IWORK( IPINV + K ) + IPP - 1
  240             CONTINUE
                  DO 250 K = IWORK( IIPCA + ISTART ),
     *                       IWORK( IIPCA + I + 1 ) - 1
                     IWORK( IIRNA + K ) = IWORK( IIRNA + K ) + ISM1
  250             CONTINUE
                  DO 260 K = IWORK( IPINV + ISTART ),
     *                       IWORK( IPINV + I + 1 ) - 1
                     IWORK( IRNINV + K ) = IWORK( IRNINV + K ) + ISM1
  260             CONTINUE
               END IF
               ISTART = I + 1
               ISM1   = ISTART - 1
               NBLOCK = NBLOCK + 1
            END IF
  300    CONTINUE
         INFO( 8 ) = NNZINV + IWORK( IRNINV ) - 1
         INFO( 5 ) = IRNINV + IWORK( IRNINV ) - 1
         INFO( 6 ) = INFO( 8 ) + N
      END IF
      IF ( INFO( 2 ) .GT. 0 ) THEN
         IF ( ICNTL( 2 ) .GT. 0 ) WRITE( ICNTL( 2 ), 2010 ) INFO( 2 )
         INFO( 1 ) = INFO( 1 ) + 1
      END IF
      RETURN
  600 CONTINUE
      RETURN
 2000 FORMAT( ' Entry ', I6, ' row ', I6, ' value ', 1P, D10.2,
     *        ' out of range and reset by MI12AD ' )
 2010 FORMAT( ' Warning: required accuracy not attained for ', I8,
     *        ' columns of preconditioner', / )
 2020 FORMAT( ' LA too small. Increase LA to ', I10, ' and retry ' )
 2030 FORMAT( ' Insufficient integer workspace. Increase LIWORK to ',
     *        I10, ' and retry ' )
 2040 FORMAT( ' N not positive ' )
 2050 FORMAT( ' Matrix is probably singular. Check the data ' )
 2060 FORMAT( ' Insufficient real workspace. Increase LWORK to ',
     *        I10, ' and retry ' )
      END
      SUBROUTINE MI12BD( TRANS , N     , IWORK , LIWORK, WORK  , LWORK ,
     *                   ICNTL , INFO  , Z , Y )
      INTEGER          N , LIWORK, LWORK
      LOGICAL          TRANS
      INTEGER          IWORK( LIWORK ), ICNTL( 6 ), INFO( 9 )
      DOUBLE PRECISION WORK  ( LWORK ), Z( N ), Y( N )
      INTEGER          IPERMC, IPERMR, IPOFFD, IIRNA , X, LAA, AA
      INTEGER          IPINV, IRNINV, INV , LINV
      EXTERNAL         DCOPY
      INFO( 1 ) = 0
      IF ( INFO( 5 ) .GT. LIWORK ) THEN
         IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2000 ) INFO( 5 )
         INFO( 1 ) = - 1
         RETURN
      END IF
      IF ( INFO( 6 ) .GT. LWORK ) THEN
         IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2010 ) INFO( 6 )
         INFO( 1 ) = - 2
         RETURN
      END IF
      IPERMR = 0
      IF ( INFO( 3 ) .EQ. 1 ) THEN
         IPERMC = 0
         IPOFFD = 0
         IIRNA  = 0
         IPINV  = 0
      ELSE
         IPERMC = IPERMR + N
         IPOFFD = IPERMC + N
         IIRNA  = IPOFFD + N + 1
         IPINV  = IIRNA + IWORK( IIRNA ) - 1
      END IF
      IRNINV = IPINV + N + 1
      AA = 0
      IF ( INFO( 3 ) .EQ. 1 ) THEN
         LAA = 1
         INV = 0
      ELSE
         LAA = IWORK( IIRNA ) - 1
         INV = LAA
      END IF
      LINV = IWORK( IRNINV ) - 1
      X    = INV + LINV
      CALL DCOPY( N, Z, 1, WORK( X + 1 ), 1 )
      CALL MI12FD( TRANS , N, LAA, WORK( AA + 1 ), IWORK( IIRNA + 1 ),
     *             WORK ( INV    + 1 ), IWORK( IRNINV + 1 ), LINV  ,
     *             IWORK( IPINV  + 1 ),
     *             IWORK( IPERMR + 1 ), IWORK( IPERMC + 1 ),
     *             IWORK( IPOFFD + 1 ), INFO, WORK ( X + 1 ), Y )
      RETURN
 2000 FORMAT( ' Insufficient integer workspace. Increase LIWORK to ',
     *        I10, ' and retry ' )
 2010 FORMAT( ' Insufficient real workspace. Increase LWORK to ',
     *        I10, ' and retry ' )
      END
      SUBROUTINE MI12CD( N , A , IRNA  , LA    , IPCA  , INV   , IRNINV,
     *                   LINV  , IPINV , IWORK , LIWORK, WORK  , LWORK ,
     *                   ICNTL , CNTL  , INFO )
      INTEGER          N , LA, LINV
      INTEGER          LIWORK, LWORK
      INTEGER          IRNA  ( LA     ), IPCA ( N + 1   )
      INTEGER          IRNINV( LINV   ), IPINV( N + 1   )
      INTEGER          IWORK ( LIWORK ), ICNTL( 6 ), INFO( 9 )
      DOUBLE PRECISION A     ( LA     ), INV   ( LINV   )
      DOUBLE PRECISION WORK  ( LWORK  ), CNTL  ( 1 )
      INTEGER          ISTCLJ, NNZINV, ICNA  , IPRA  , MMMAX , MAXNEN
      INTEGER          ICOL  , R , Y , RES, V
      INTEGER          USECOL, USEROW, PCNRM2, ISMALL, INFORM
      DOUBLE PRECISION SSQRS
      EXTERNAL         MI12ED, MI12DD
      MMMAX = MIN( N, MAX( 1, ICNTL( 3 ) ) )
      MAXNEN = MAX( 1, ICNTL( 5 ) )
      USECOL = 1
      USEROW = USECOL + N
      ISMALL = USEROW + N
      ICNA   = ISMALL + MAXNEN
      IPRA   = ICNA   + IPCA( N + 1 ) - 1
      RES    = 1
      V      = RES    + N
      PCNRM2 = V      + N
      R      = PCNRM2 + N
      Y      = R + MMMAX * MMMAX
      CALL MI12ED( N, LA, IRNA, IPCA, IWORK( ICNA ),
     *             IPCA( N + 1 ) - 1, IWORK( IPRA ) )
      IPINV( 1 ) = 1
      DO 200 ICOL = 1, N
         ISTCLJ = IPINV( ICOL )
         IF ( ISTCLJ + N .GT. LINV ) THEN
            IF ( ICNTL( 1 ) .GE. 1 ) WRITE( ICNTL( 1 ), 2000 )
            INFO( 1 ) = - 3
            RETURN
         END IF
         CALL MI12DD( ICOL  , N , A , IRNA  , LA   , IPCA  ,
     *                IWORK( ICNA ), IPCA( N + 1 ) - 1, IWORK( IPRA ),
     *                MMMAX  , MAXNEN, INV( ISTCLJ ),
     *                IRNINV( ISTCLJ ), NNZINV, SSQRS,
     *                WORK( R ), WORK( Y ), N, MMMAX,
     *                IWORK( USECOL ), IWORK( USEROW ),
     *                IWORK( ISMALL ), WORK( PCNRM2 ), WORK( RES ),
     *                WORK( V ), ICNTL, CNTL, INFORM )
         IF ( INFORM .GE. 0 ) THEN
            INFO( 2 ) = INFO( 2 ) + INFORM
         ELSE
            INFO( 1 ) = INFORM
            RETURN
         END IF
         IPINV( ICOL + 1 ) = ISTCLJ + NNZINV
         INFO( 9 ) = MAX( INFO( 9 ), NNZINV )
  200 CONTINUE
      RETURN
 2000 FORMAT( ' Insufficient space for inverse.',
     *        ' Increase workspace and retry ' )
      END
      SUBROUTINE MI12DD( ICOL  , N , A , IRNA  , LA    , IPCA  , ICNA  ,
     *                   LICNA , IPRA  , MMAX  , MAXNEN, INV   ,
     *                   IRNINV, NNZINV, SSQRS , R , Y , LD    , NYR   ,
     *                   USECOL, USEROW, ISMALL, PCNRM2, RES, V,
     *                   ICNTL , CNTL  , INFORM )
      INTEGER          ICOL  , N     , LD  , NYR   , MMAX  , LA
      INTEGER          LICNA, NNZINV, MAXNEN, INFORM, ICNTL( 6 )
      DOUBLE PRECISION SSQRS
      INTEGER          IRNA( LA ), IPCA( N + 1 )
CCC Bug corrected 30/8/2001. ICNA is of length IPCA(N+1)-1
CCC Bug corrected 3/12/2002. dummy array length for ICNA introduced
      INTEGER          ICNA( LICNA ), IPRA( N + 1 )
      INTEGER          USECOL( LD ), USEROW( LD )
      INTEGER          IRNINV( LD ), ISMALL( MAXNEN )
      DOUBLE PRECISION INV ( LD ), A( LA ), CNTL( 1 )
      DOUBLE PRECISION R( NYR, NYR ), Y( LD, NYR )
      DOUBLE PRECISION V( LD ), RES( LD ), PCNRM2( LD )
      INTEGER          I , J , K , L , NCOL  , NCOLM1, NCANDI
      INTEGER          JJ    , IUSECL, NROW  , NEWROW, NEWCOL
      INTEGER          KSMALL, NINBLK, MAXNE1
      DOUBLE PRECISION CTR   , PRED  , RHO   , ZERO  , ONE
      DOUBLE PRECISION STPS  , STPC  , RHOMIN, STOPSQ, YNORM
      DOUBLE PRECISION CONDMX, RMAX  , RMIN  , EPSMCH
      DOUBLE PRECISION OYNORM, ROOTWO, RTEPS
      PARAMETER      ( ROOTWO = 1.4142D+0 )
      PARAMETER      ( ZERO = 0.0D+0, ONE = 1.0D+0 )
      DOUBLE PRECISION FD15AD
      EXTERNAL         FD15AD
      DOUBLE PRECISION DNRM2
      EXTERNAL         DNRM2
      EXTERNAL         DGEMV, DTRSV, DAXPY, DCOPY, DSCAL
      MAXNE1 = MAXNEN - 1
      STOPSQ = CNTL( 1 ) ** 2
      EPSMCH = FD15AD( 'E' )
      RTEPS  = SQRT( EPSMCH )
      CONDMX = ONE / EPSMCH
      PRED = ONE
      DO 20 J = 1, N
         USECOL( J ) = 0
         USEROW( J ) = 0
         STPS = ZERO
         DO 10 I = IPCA( J ), IPCA( J + 1 ) - 1
             STPS = STPS + A( I ) * A( I )
   10    CONTINUE
         PCNRM2( J ) = STPS
   20 CONTINUE
      NNZINV = 0
      NCANDI = 0
      DO 30 I = IPRA( ICOL ), IPRA( ICOL + 1 ) - 1
         J = ICNA( I )
         IF ( USECOL( J ) .EQ. 0 ) THEN
            NCANDI = NCANDI + 1
            USECOL( J ) = - NCANDI
            IRNINV( NCANDI ) = J
         END IF
   30 CONTINUE
      IF ( NCANDI .EQ. 0 ) GO TO 740
      IUSECL = 0
      SSQRS = ONE
      NROW = 0
      KSMALL = 1
      NINBLK = 0
      DO 700 NCOL = 1, MIN( MMAX, N )
         NCOLM1 = NCOL - 1
         IF ( KSMALL .GT. NINBLK ) THEN
            KSMALL = 1
            NINBLK = 0
            RHOMIN = SSQRS + 0.1
            DO 190 JJ = NNZINV + 1, NCANDI
               J = IRNINV( JJ )
               CTR = ZERO
               IF ( IUSECL .GT. 0 ) THEN
                  DO 110 I = IPCA( J ), IPCA( J + 1 ) - 1
                     K = USEROW( IRNA( I ) )
                     IF ( K .GT. 0 ) CTR = CTR + A( I ) * RES( K )
  110             CONTINUE
               ELSE
                  DO 120 I = IPCA( J ), IPCA( J + 1 ) - 1
                     IF ( IRNA( I ) .EQ. ICOL ) CTR = CTR + A( I )
  120             CONTINUE
               END IF
               RHO = SSQRS
               IF ( PCNRM2( J ) .NE. ZERO )
     *              RHO = RHO - CTR * ( CTR / PCNRM2( J ) )
               IF ( MAXNEN .GT. 1 ) THEN
                  IF ( NINBLK .GT. 0 ) THEN
                     IF ( RHO .LT. V( ISMALL( NINBLK ) ) ) THEN
                        DO 140 I = 1, MIN( NINBLK, MAXNEN )
                           IF ( RHO .LE. V( ISMALL( I ) ) ) THEN
                              DO 130 K = MIN( NINBLK, MAXNE1 ), I, - 1
                                 ISMALL( K + 1 ) = ISMALL( K )
  130                         CONTINUE
                              ISMALL( I ) = J
                              V( J ) = RHO
                              GO TO 150
                           END IF
  140                   CONTINUE
                     ELSE IF ( NINBLK .LT. MAXNEN ) THEN
                        ISMALL( NINBLK + 1 ) = J
                        V( J ) = RHO
                     END IF
                  ELSE
                     ISMALL( NINBLK + 1 ) = J
                     V( J ) = RHO
                  END IF
  150             CONTINUE
                  NINBLK = MIN( NINBLK + 1, MAXNEN )
                  NEWCOL = ISMALL( 1 )
                  RHOMIN = V( NEWCOL )
               ELSE
                  IF ( RHO .LT. RHOMIN ) THEN
                     NEWCOL = J
                     RHOMIN = RHO
                  END IF
               END IF
  190       CONTINUE
            PRED = RHOMIN
            IF ( PRED .EQ. SSQRS ) THEN
               GO TO 710
            END IF
         ELSE
            NEWCOL = ISMALL( KSMALL )
            RHOMIN = V( NEWCOL )
         END IF
         KSMALL = KSMALL + 1
         NEWROW = NROW
         DO 210 I = 1, NROW
            RES( I ) = ZERO
  210    CONTINUE
         DO 230 I = IPCA( NEWCOL ), IPCA( NEWCOL + 1 ) - 1
            J = IRNA( I )
            K = USEROW( J )
            IF ( K .GT. 0 ) THEN
               RES( K ) = RES( K ) + A( I )
            ELSE
               NEWROW = NEWROW + 1
               RES( NEWROW ) = A( I )
               USEROW( J ) = NEWROW
               IF ( J .EQ. ICOL ) IUSECL = NEWROW
               DO 220 K = IPRA( J ), IPRA( J + 1 ) - 1
                  L = ICNA( K )
                  IF ( USECOL( L ) .EQ. 0 ) THEN
                     NCANDI = NCANDI + 1
                     USECOL( L ) = - NCANDI
                     IRNINV( NCANDI ) = L
                  END IF
  220          CONTINUE
            END IF
  230    CONTINUE
         IF ( NEWROW .GT. NROW ) THEN
            DO 320 J = 1, NCOLM1
               DO 310 I = NROW + 1, NEWROW
                  Y( I, J ) = ZERO
  310          CONTINUE
  320       CONTINUE
            NROW = NEWROW
         END IF
         YNORM = DNRM2( NROW, RES, 1 )
         IF ( YNORM .LT. RTEPS ) GO TO 730
         IF ( NCOLM1 .GT. 0 ) THEN
            K = 0
            OYNORM = YNORM
  340       CONTINUE
            CALL DGEMV( 'T', NROW, NCOLM1, ONE, Y, LD,
     *                  RES, 1, ZERO, V, 1 )
            IF ( K .EQ. 0 ) THEN
               CALL DCOPY( NCOLM1, V, 1, R( 1, NCOL ), 1 )
            ELSE
               CALL DAXPY( NCOLM1, ONE, V, 1, R( 1, NCOL ), 1 )
            END IF
            CALL DGEMV( 'N', NROW, NCOLM1, - ONE, Y, LD,
     *                  V, 1, ONE, RES, 1)
            YNORM = DNRM2( NROW, RES, 1 )
            K = K + 1
            IF ( OYNORM .GE. ROOTWO * YNORM ) THEN
               OYNORM = YNORM
               IF ( K .LE. 3 ) GO TO 340
               GO TO 740
            END IF
            RMAX = MAX( YNORM, RMAX )
            RMIN = MIN( YNORM, RMIN )
            IF ( ( RMIN / RMAX ) * CONDMX .LT. ONE ) GO TO 730
         ELSE
            RMAX = YNORM
            RMIN = YNORM
            IF ( YNORM .LT. ONE / CONDMX ) GO TO 730
         END IF
         R( NCOL, NCOL ) = YNORM
         CALL DCOPY( NROW, RES, 1, Y( 1, NCOL ), 1 )
         CALL DSCAL( NROW, ONE / YNORM, Y( 1, NCOL ), 1 )
         I = IRNINV( NCOL )
         IF ( I .NE. NEWCOL ) THEN
            J = USECOL( NEWCOL )
            IRNINV( - J ) = I
            IRNINV( NCOL ) = NEWCOL
            USECOL( I ) = J
         END IF
         USECOL( NEWCOL ) = NCOL
         IF ( ICNTL( 4 ) .EQ. 1 ) THEN
            STPS = ZERO
            DO 510 I = IPCA( NEWCOL ), IPCA( NEWCOL + 1 ) - 1
               STPS = STPS + A( I ) * RES( USEROW( IRNA( I ) ) )
  510       CONTINUE
            DO 530 JJ = NNZINV + 1, NCANDI
               J = IRNINV( JJ )
               STPC = ZERO
               DO 520 I = IPCA( J ), IPCA( J + 1 ) - 1
                  K = USEROW( IRNA( I ) )
                  IF ( K .GT. 0 ) STPC = STPC + A( I ) * RES( K )
  520          CONTINUE
               PCNRM2( J ) = PCNRM2( J ) - STPC * ( STPC / STPS )
  530       CONTINUE
         END IF
         DO 610 I = 1, NROW
            RES( I ) = ZERO
  610    CONTINUE
         RES( IUSECL ) = ONE
         CALL DCOPY( NCOL, Y( IUSECL, 1 ), LD, INV, 1 )
         CALL DGEMV( 'N', NROW, NCOL, - ONE, Y, LD, INV, 1,
     *                  ONE, RES, 1 )
         SSQRS = RES( IUSECL )
         NNZINV = NCOL
         IF ( SSQRS .LE. STOPSQ ) GO TO 720
  700 CONTINUE
      NCOLM1 = MIN( MMAX, N )
  710 CONTINUE
      INFORM = 1
      CALL DTRSV( 'U', 'N', 'N', NCOLM1, R, NYR, INV, 1 )
      RETURN
  720 CONTINUE
      INFORM = 0
      CALL DTRSV( 'U', 'N', 'N', NCOL, R, NYR, INV, 1 )
      RETURN
  730 CONTINUE
      IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2000 )
      INFORM = - 4
      RETURN
  740 CONTINUE
      IF ( ICNTL( 1 ) .GT. 0 ) WRITE( ICNTL( 1 ), 2010 )
      INFORM = - 4
      RETURN
 2000 FORMAT( / ' Matrix is so ill-conditioned that the approximate',
     *          ' inverse is likely worthless ' )
 2010 FORMAT( ' Matrix is probably singular. Check the data ' )
      END
      SUBROUTINE MI12ED( N, LA, IRNA, IPCA, ICNA, LICNA, IPRA )
      INTEGER          N , LA, LICNA
      INTEGER          IRNA  ( LA     ), IPCA ( N + 1 )
CCC Bug corrected 30/8/2001. ICNA is of length IPCA(N+1)-1
CCC Bug corrected 3/12/2002. dummy array length for ICNA introduced
      INTEGER          ICNA( LICNA ), IPRA( N + 1 )
      INTEGER          I , II, J
      DO 10 I = 1, N
         IPRA( I ) = 0
   10 CONTINUE
      DO 20 I = 1, IPCA( N + 1 ) - 1
         IPRA( IRNA( I ) ) = IPRA( IRNA( I ) ) + 1
   20 CONTINUE
      IPRA( 1 ) = IPRA( 1 ) + 1
      DO 30 I = 2, N
         IPRA( I ) = IPRA( I ) + IPRA( I - 1 )
   30 CONTINUE
      IPRA( N + 1 ) = IPCA( N + 1 )
      DO 50 J = 1, N
         DO 40 II = IPCA( J ), IPCA( J + 1 ) - 1
            I = IRNA( II )
            IPRA( I ) = IPRA( I ) - 1
            ICNA( IPRA( I ) ) = J
   40    CONTINUE
   50 CONTINUE
      RETURN
      END
      SUBROUTINE MI12FD( TRANS , N , LA, A     , IRNA  ,
     *                   INV   , IRNINV, LINV  , IPINV ,
     *                   IPERMR, IPERMC, IPOFFD, INFO, X , Y )
      INTEGER          N , LA, LINV
      LOGICAL          TRANS
      INTEGER          IRNA  ( LA    )
      INTEGER          IRNINV( LINV  ), IPINV ( N + 1 )
      INTEGER          IPERMC( N     ), IPERMR( N     )
      INTEGER          IPOFFD( N + 1 ), INFO( 9 )
      DOUBLE PRECISION A     ( LA   ), INV   ( LINV  ), X( N ), Y( N )
      INTEGER          I, COL, K, ROW, ISTART, ISTOP  , JJ, J , NBLOCK
      DOUBLE PRECISION ZERO
      PARAMETER      ( ZERO = 0.0D+0 )
      DO 10 I = 1, N
         Y( I ) = ZERO
   10 CONTINUE
      IF ( INFO( 3 ) .EQ. 1 ) THEN
         IF ( TRANS ) THEN
            DO 200 J = 1, N
               ROW = J
               DO 120 K = IPINV( J ), IPINV( J + 1 ) - 1
                  COL = IRNINV( K )
                  Y( ROW ) = Y( ROW ) + INV( K ) * X( COL )
  120          CONTINUE
  200       CONTINUE
         ELSE
            DO 300 J = 1, N
               COL = J
               DO 220 K = IPINV( J ), IPINV( J + 1 ) - 1
                  ROW = IRNINV( K )
                  Y( ROW ) = Y( ROW ) + INV( K ) * X( COL )
  220          CONTINUE
  300       CONTINUE
         END IF
      ELSE
         IF ( TRANS ) THEN
            ISTART = 1
            NBLOCK = 1
            DO 400 I = 1, N
               IF ( IPERMC( I ) .LT. 0 .OR. I .EQ. N ) THEN
                  ISTOP = I
                  IF ( ISTART .GT. 1 ) THEN
                     DO 320 JJ = ISTART, ISTOP
                        J = ABS( IPERMC( JJ ) )
                        ROW = J
                        DO 310 K = IPOFFD( J ), IPOFFD( J + 1 ) - 1
                           COL = IRNA( K )
                           X( ROW ) = X( ROW ) - A( K ) * Y( COL )
  310                   CONTINUE
  320                CONTINUE
                  END IF
                  DO 340 J = ISTART, ISTOP
                     ROW = IPERMR( J )
                     DO 330 K = IPINV( J ), IPINV( J + 1 ) - 1
                        COL = ABS( IPERMC( IRNINV( K ) ) )
                        Y( ROW ) = Y( ROW ) + INV( K ) * X( COL )
  330                CONTINUE
  340             CONTINUE
                  ISTART = I + 1
                  NBLOCK = NBLOCK + 1
               END IF
  400       CONTINUE
         ELSE
            ISTOP = N
            NBLOCK = - 1
            DO 500 I = N, 1, - 1
               IF ( IPERMC( I ) .LT. 0 .OR. I .EQ. 1 ) THEN
                  IF ( IPERMC( I ) .LT. 0 ) THEN
                     ISTART = I + 1
                  ELSE
                     ISTART = 1
                  END IF
                  DO 420 J = ISTART, ISTOP
                     COL = IPERMR( J )
                     DO 410 K = IPINV( J ), IPINV( J + 1 ) - 1
                        ROW = ABS( IPERMC( IRNINV( K ) ) )
                        Y( ROW ) = Y( ROW ) + INV( K ) * X( COL )
  410                CONTINUE
  420             CONTINUE
                  IF ( ISTART .GT. 1 ) THEN
                     DO 440 JJ = ISTART, ISTOP
                        J = ABS( IPERMC( JJ ) )
                        COL = J
                        DO 430 K = IPOFFD( J ), IPOFFD( J + 1 ) - 1
                           ROW = IRNA( K )
                           X( ROW ) = X( ROW ) - A( K ) * Y( COL )
  430                   CONTINUE
  440                CONTINUE
                     ISTOP = I
                     NBLOCK = NBLOCK - 1
                  END IF
               END IF
  500       CONTINUE
            IF ( ISTART .EQ. 2 .AND. ISTOP .EQ. 1 ) THEN
               COL = IPERMR( 1 )
               K = IPINV( 1 )
               ROW = ABS( IPERMC( IRNINV( K ) ) )
               Y( ROW ) = Y( ROW ) + INV( K ) * X( COL )
            END IF
         END IF
      END IF
      RETURN
      END
