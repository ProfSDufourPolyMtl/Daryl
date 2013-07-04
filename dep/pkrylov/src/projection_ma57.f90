Module PROJECTION_MA57
  !
  !  Store, factorize and perform operations with a projector in augmented
  !  matrix form
  !
  !       [ G   Bt ]
  !       [ B   0  ].
  !
  !  The projector is factorized by means of the HSL subroutine MA57 which
  !  requires to store the matrix in coordinate format. Duplicates, if any,
  !  will be summed by MA57.
  !
  !  This module currently assumes that G = I.
  !
  !  D. Orban, 2008.
  !  $Id: projection.f90 11 2009-01-15 23:31:24Z dpo $
  !
  Use PRECISION
  Use HSL_MA57_DOUBLE
  Use HSL_ZD11_double, Only : ZD11_type

  Implicit None

  Type, Public :: AugmentedMatrixProjector
     Integer :: nA                    ! Order of leading block
     Integer :: nrowB                 ! # of rows of divergence/constraint block
     Type( ZD11_TYPE ), Pointer :: Matrix => NULL()     ! Projection matrix
     Type( MA57_FACTORS ) :: factors  ! Symmetric indefinite factors L B Lt
     Type( MA57_CONTROL ) :: control  ! Control parameters
     Type( MA57_AINFO )   :: ainfo    ! Info flags from Analyze()
     Type( MA57_FINFO )   :: finfo    ! Info flags from Factorize()
     Type( MA57_SINFO )   :: sinfo    ! Info flags from Solve()
     Real :: analyze_time, factorize_time
     Logical :: orthogonal            ! True if leading block is identity
  End Type AugmentedMatrixProjector

  Contains

  !----------------------------------------------------------------------------
  !      Compute w = Pv, where P is the projection matrix
  !----------------------------------------------------------------------------

  Subroutine Proj_matvec( data, v, w )
    Implicit None
    Type( AugmentedMatrixProjector ), Intent( In ) :: data
    Real( Kind = pk_wp ), Dimension( data%Matrix%n ), Intent( In ) :: v
    Real( Kind = pk_wp ), Dimension( data%Matrix%n ), Intent( Out ) :: w
    !
    !     Local variables
    !
    Real( Kind = pk_wp ) :: val
    Integer :: i, j, k, nA, nnzB
    !
    nA = data%nA
    nnzB = data%Matrix%ne - nA
    If (data%orthogonal) Then
        Call DCOPY(nA, v, 1, w, 1)
    Else
        ! Leading block can only be diagonal for now
        Do k = 1, nA
            w(k) = data%Matrix%val(k) * v(k)
        End Do
    End If
    w(nA+1 : ) = zero
    Do k = 1, nnzB
       i = data%Matrix%row(nA + k) - nA     ! 1 <= itmp <= nrowB
       j = data%Matrix%col(nA + k)          ! 1 <= jtmp <= nA
       val = data%Matrix%val(nA + k)
       w(j) = w(j) + val * v(nA+i)
       w(nA+i) = w(nA+i) + val * v(j)
    End Do
  End Subroutine Proj_matvec

  !----------------------------------------------------------------------------
  !      Compute w = P*(u,v) where P is the projection matrix
  !----------------------------------------------------------------------------

  Subroutine Proj_matvec2( data, u, v, w )
    Implicit None
    Type( AugmentedMatrixProjector ), Intent( In ) :: data
    Real( Kind = pk_wp ), Dimension( data%nA ), Intent( In ) :: u
    Real( Kind = pk_wp ), Dimension( data%nrowB ), Intent( In ) :: v
    Real( Kind = pk_wp ), Dimension( data%Matrix%n ), Intent( Out ) :: w
    !
    !     Local variables
    !
    Real( Kind = pk_wp ) :: val
    Integer :: i, j, k, nA, nnzB
    !
    nA = data%nA
    nnzB = data%Matrix%ne - nA
    If (data%orthogonal) Then
        Call DCOPY(nA, u, 1, w, 1)
    Else
        ! Leading block can only be diagonal for now
        Do k = 1, nA
            w(k) = data%Matrix%val(k) * u(k)
        End Do
    End If
    w(nA+1 : ) = zero
    Do k = 1, nnzB
       i = data%Matrix%row(nA + k) - nA     ! 1 <= itmp <= nrowB
       j = data%Matrix%col(nA + k)          ! 1 <= jtmp <= nA
       val = data%Matrix%val(nA + k)
       w(j) = w(j) + val * v(i)
       w(nA+i) = w(nA+i) + val * u(j)
    End Do
  End Subroutine Proj_matvec2

  !----------------------------------------------------------------------------
  !     Initialize projection matrix
  !----------------------------------------------------------------------------

  Subroutine InitializeProjector( data, projMatrix, nA, nrowB, ierr )
    Implicit None
    Type( AugmentedMatrixProjector ), Intent( Inout ) :: data
    Type( ZD11_type ), Target, Intent( In ) :: projMatrix
    Integer, Intent( In ) :: nA, nrowB
    Integer, Intent( Out ) :: ierr
    !
    ierr = 0
    If( Associated(data%Matrix) ) Nullify(data%Matrix)
    data%Matrix => projMatrix
    data%nA = nA
    data%nrowB = nrowB
    data%orthogonal = .True.   ! Leading block is identity by default
    !
    !     Initialize/Analyze/Factorize projection matrix
    !
    Call MA57_INITIALIZE( data%factors, data%control )
    data%control%sp = stderr    ! Output stream for messages
    data%control%ldiag = 2      ! Verbose output
    data%control%ordering = 4   ! MeTiS ordering if possible
    Return
  End Subroutine InitializeProjector

  !----------------------------------------------------------------------------
  !     Factorize projection matrix
  !----------------------------------------------------------------------------

  Subroutine FactorizeProjector( data, ierr )
    Implicit None
    Integer, Intent( Out ) :: ierr
    Type( AugmentedMatrixProjector ), Intent( Inout ) :: data
    Real, Dimension( 2 ):: dt
    Real :: dtime
    !External :: dtime
    !
    !     Analyze projection matrix
    !
    data%analyze_time = dtime(dt)
    Call MA57_ANALYSE( data%Matrix, data%factors, data%control, data%ainfo )
    data%analyze_time = dtime(dt)
    ierr = data%ainfo%flag
    If( ierr < 0 ) Then
       Write(stderr, '(A,I2)') &
            'FactorizeProjector:: Return from MA57_ANALYSE with flag ', ierr
       Return
    End If
    !
    !     Factorize projection matrix
    !
    data%factorize_time = dtime(dt)
    Call MA57_FACTORIZE( data%Matrix, data%factors, data%control, data%finfo )
    data%factorize_time = dtime(dt)
    ierr = data%finfo%flag
    If( ierr < 0 ) Write(stderr, '(A,I3)') &
         'FactorizeProjector: Return from MA57_FACTORIZE with flag ', ierr
    Return
      WRITE(*,*) 3
  End Subroutine FactorizeProjector

  !----------------------------------------------------------------------------
  !     Compute the projection of a given vector
  !----------------------------------------------------------------------------

  Subroutine ProjectVector( data, vector, ierr )
    Implicit None
    Type( AugmentedMatrixProjector ), Intent( InOut ) :: data
    Real( Kind = pk_wp ), Dimension( data%Matrix%n ), Intent( InOut ) :: vector
    Integer, Intent( Out ) :: ierr
    !
    !   Solve linear system with projection matrix
    !
    Call MA57_SOLVE(data%Matrix, data%factors, vector, data%control, data%sinfo)
    ierr = data%sinfo%flag
    If( ierr /= 0 ) Write(stderr,'(A,I3)') &
         'ProjectVector: Error return from MA57_SOLVE with info = ', ierr
    !
    !   Perform iterative refinement if necessary
    !
    !Call MA57_SOLVE( data%Proj, data%factors, right, data%control, &
    !     data%sinfo, right2, nitref, 1)
    !If( data%sinfo%flag /= 0 ) Then
    !   Write(data%stderr,'(A,I3)') &
    !        'Error return from MA57_SOLVE with info = ', data%sinfo%flag
    !   ierr = data%sinfo%flag
    !   Return
    !Endif
    !Write(data%stderr,'(A,D7.1)') 'Condition number estimate:', data%sinfo%cond
    Return
  End Subroutine ProjectVector

  !----------------------------------------------------------------------------
  !     Deallocate projector data structure
  !----------------------------------------------------------------------------

  Subroutine FinalizeProjector( data, ierr )
    Implicit None
    Type( AugmentedMatrixProjector ), Intent( Inout ) :: data
    Integer, Intent( Out ) :: ierr

    Nullify(data%Matrix)

    Call MA57_FINALIZE( data%factors, data%control, ierr )
    If( ierr /= 0 ) Write(stderr, '(A,I3)' ) &
         'FinalizeProjector:: Error return from MA57_FINALIZE with flag ', ierr
    Return
  End Subroutine FinalizeProjector

End Module PROJECTION_MA57
