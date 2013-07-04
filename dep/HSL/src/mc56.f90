Module RutherfordBoeing
  !
  ! A Fortran 90/95 module adapted from HSL's MC56
  ! This is a convenience translation of MC56 into Fortran 90 so as to allow
  ! dynamic allocation of arrays holding the data. For writing sparse matrices
  ! and/or supplementary data in Rutherford-Boeing format, MC54 and MC55 should
  ! be used.
  !
  ! This version is only for double precision real data.
  !
  ! D. Orban, Montreal, 2009 <dominique.orban@gerad.ca>
  !
  Use PRECISION
  Use HSL_ZD11_double, Only : ZD11_type

  Implicit None
  Type, Public :: MC56_Data_Type
     Integer, Dimension(10) :: ICNTL
     Character( Len = 72 ) :: TITLE
     Character( Len = 8 ) :: KEY, CASEID
     Character( Len = 3 ) :: DATTYP
     Character :: POSITN, ORGNIZ
     Type(ZD11_type) :: data
     Integer, Dimension(5) :: INFO
  End Type MC56_Data_Type

Contains

  !=============================================================================

  ! Initialize RB%INFO

  Subroutine RB_Initialize(RB)
    Implicit None
    Type( MC56_Data_Type ), Intent( InOut ) :: RB
    Integer :: I
    Do I = 1, 5
       RB%INFO(I) = 0
    End Do
    Return
  End Subroutine RB_Initialize

  !=============================================================================

  ! Read data in Rutherford-Boeing format from the unit specified in RB%ICNTL(1)
  !
  ! If a matrix is being read, is it stored in compressed column format in
  ! RB%data. The nonzero elements of the i-th column are located at row indices
  ! given by RB%data%row(j) for j = RB%data%ptr(i), ..., RB%data%ptr(i+1)-1. The
  ! values are in RB%data%val(j) for the same indices j.
  !
  ! The Rutherford-Boeing format imposes that row indices within a given column
  ! be in strict ascending order.

  Subroutine RB_ReadData(RB)
    Implicit None
    Type( MC56_Data_Type ), Intent( InOut ) :: RB

    Character( Len = 80 ) :: BUFFER1, BUFFER2
    Character( Len = 20 ) :: AUXFM1, AUXFM2, AUXFM3
    Integer :: I, K, LUNIT, NAUXD
    Integer :: NELTVL, NP1, NREAL
    Character( Len = 16 ) :: PTRFMT, INDFMT
    Character( Len = 20 ) :: VALFMT

    LUNIT  = RB%ICNTL(1)
    Rewind(LUNIT)

    ! ------------------------
    ! Read in header block
    ! ------------------------
     
    Read (LUNIT,'(A72,A8/A80/A80)') RB%TITLE, RB%KEY, BUFFER1, BUFFER2

    If (BUFFER2(3:3) == 'e' .Or. BUFFER2(3:3) == 'a') Then

       ! Matrix data being read
       Read(BUFFER2,'(A3,11X,4(1X,I13))') &
            RB%DATTYP, RB%data%m, RB%data%n, RB%data%ne, NELTVL
       Read(LUNIT,'(2A16,A20)') PTRFMT, INDFMT, VALFMT
        
       ! Read IP array
       NP1 = RB%data%n + 1
       If (RB%DATTYP(3:3) == 'e' .And. RB%DATTYP(2:2) == 'r') &
            NP1 = 2 * RB%data%n + 1

       ! Allocate and populate column pointer array
       Allocate(RB%data%ptr(NP1))
       Read(LUNIT,PTRFMT) (RB%data%ptr(I), I=1,NP1)

       ! Allocate and populate row index array
       Allocate(RB%data%row(RB%data%ne))
       Read(LUNIT,INDFMT) (RB%data%row(I), I=1,RB%data%ne)

       ! Jump if no reals
       If (RB%DATTYP(1:1) == 'p' .Or. RB%DATTYP(1:1) == 'x') GO TO 500

       ! Read VALUE array
        NREAL = RB%data%ne
        If (NELTVL > 0) NREAL = NELTVL

        ! Allocate and populate VALUE array
        Allocate( RB%data%val(NREAL) )
        Read(LUNIT,VALFMT) (RB%data%val(I), I=1,NREAL)
        
      Else

         ! Supplementary data being read
         Read(BUFFER1,999) RB%DATTYP, RB%POSITN, RB%ORGNIZ, RB%CASEID, &
              RB%data%m, RB%data%n, NAUXD
        Read(BUFFER2,998) AUXFM1, AUXFM2, AUXFM3
 999    Format (A3, 2A1, 1X, A8, 2X, 3(1X, I13))
 998    Format (3A20)

        ! Read integer data
        If ((RB%DATTYP == 'rhs' .And. RB%ORGNIZ == 's') .Or.     &
             (RB%DATTYP == 'ipt') .Or. (RB%DATTYP == 'icv') .Or. &
             (RB%DATTYP == 'ord')) Then
           If (RB%DATTYP == 'ord') Then
              NAUXD = RB%data%m * RB%data%n
           Else
              ! Read pointer array
              ! Allocate and populate column pointer array
              Allocate( RB%data%ptr( RB%data%n + 1 ) )
              Read(LUNIT,AUXFM1) (RB%data%ptr(K), K=1, RB%data%n + 1)
          Endif

          ! Read indices
          ! Allocate and populate row index array
          Allocate( RB%data%row(NAUXD) )
          If (RB%DATTYP == 'ord') Then
            Read(LUNIT,AUXFM1) (RB%data%row(K), K=1,NAUXD)
          Else
            Read(LUNIT,AUXFM2) (RB%data%row(K), K=1,NAUXD)
          Endif
          If (RB%DATTYP /= 'rhs') GO TO 500
        Endif

        ! Read values
        If (RB%DATTYP /= 'rhs') NAUXD = RB%data%m * RB%data%n
        ! Allocate and populate VALUE
        Allocate( RB%data%val(NAUXD) )
        If (RB%DATTYP == 'rhs' .And. RB%ORGNIZ == 's') Then
          Read(LUNIT,AUXFM3) (RB%data%val(K), K=1,NAUXD)
        Else
          Read(LUNIT,AUXFM1) (RB%data%val(K), K=1,NAUXD)
        Endif
        RB%data%ne = NAUXD
!       End of read on supplementary data
      End If

500   Return

    End Subroutine RB_ReadData

  !=============================================================================

  Subroutine RB_Finalize(RB)
    Type( MC56_Data_Type ), Intent( InOut ) :: RB
    If( Allocated(RB%data%ptr) ) Deallocate(RB%data%ptr)
    If( Allocated(RB%data%row) ) Deallocate(RB%data%row)
    If( Allocated(RB%data%val) ) Deallocate(RB%data%val)
    Return
  End Subroutine RB_Finalize

  !=============================================================================

  ! Compute a matrix-vector product with a matrix stored in a RB derived type.
  ! The input vector is x and the output vector is y.
  ! If the optional parameter transpose is set to .True., a product with the
  ! transpose matrix is returned.

  Subroutine RB_Matvec(RB, x, y, transpose)
    Type( MC56_Data_Type ), Intent(In) :: RB
    Real( Kind = wp ), Dimension(RB%data%n), Intent(In) :: x
    Real( Kind = wp ), Dimension(RB%data%m), Intent(InOut) :: y
    Logical, Optional, Intent(In) :: transpose
    !
    Real( Kind = wp ) :: val
    Integer :: i, j, row
    Logical :: sym, transp
    !
    transp = .False.
    If( Present(transpose) ) transp = transpose
    sym = (RB%DATTYP(2:2) == 's')
    If( sym .And. transp ) transp = .False.
    !
    y = zero
    If( .Not. transp ) Then
       ! Matrix-vector product
       Do j = 1, RB%data%n
          Do i = RB%data%ptr(j), RB%data%ptr(j+1)-1
             row = RB%data%row(i)
             val = RB%data%val(i)
             y(row) = y(row) + val * x(j)
             If( sym .And. row /= j ) y(j) = y(j) + val * x(row)
          End Do
       End Do
    Else
       ! Transpose-matrix-vector product
       Do j = 1, RB%data%n
          Do i = RB%data%ptr(j), RB%data%ptr(j+1)-1
             row = RB%data%row(i)
             val = RB%data%val(i)
             y(j) = y(j) + val * x(row)
             If( sym .And. row /= j ) y(row) = y(row) + val * x(j)
          End Do
       End Do
    Endif
    !Write(stderr,*) x(1:5)
    !Write(stderr,*) y(1:5)
    Return
  End Subroutine RB_Matvec

  !=============================================================================

  ! Helper subroutine

  Subroutine RB_DisplayInfo(RB)
    Type( MC56_Data_Type ), Intent(In) :: RB
    Integer :: i
    Write(stderr,'(A8,A72)') ' Title: ', RB%TITLE
    Write(stderr,'(A8,A8)') ' Key  : ', RB%KEY
    Write(stderr,'(A8,A3)') ' Type : ', RB%DATTYP
    Write(stderr,'(A8,I5,A1,I5,A7,I6,A4)') ' Order (', RB%data%m, ',', &
         RB%data%n, ') with ', RB%data%ne, ' nnz'
    !
    If( RB%DATTYP(3:3) == 'a' ) Then
       Write(stderr,9999) ' ptr = [', (RB%data%ptr(i), i=1,5), ' ...]'
       Write(stderr,9999) ' row = [', (RB%data%row(i), i=1,5), ' ...]'
       If( RB%DATTYP(1:1) /= 'p' ) &
            Write(stderr,9998) ' val = [', (RB%data%val(i), i=1,5), ' ...]'
    Elseif( RB%DATTYP == 'rhs' .And. RB%ORGNIZ == 'd' ) Then
       Write(stderr,9998) ' rhs = [', (RB%data%val(i), i=1,5), ' ...]'
    End If
    !
9998 Format(A8,5(2X,D8.1),A)
9999 Format(A8,5(2X,I3),A)
    Return
  End Subroutine RB_DisplayInfo

End Module RutherfordBoeing
