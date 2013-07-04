Module DOPBCGSTAB
  !
  !  Given an augmented system with a (possibly) unsymmetric (1,1) block,
  !     [ A  Bt ]
  !     [ B  0  ],
  !  the Projected Bi-CGSTAB method applies a Krylov iteration necessitating
  !  only matrix-vector products with A. No products with the transpose of A
  !  are required. Hence, A need not be supplied explicitly. Merely, a
  !  function able to form a matrix-vector product with A should be available.
  !  The method requires factorization of the "projection" matrix
  !     [ I  Bt ]
  !     [ B  0  ].
  !  Therefore, the matrix B must be available explicitly. In this module,
  !  the factorization is computed with the Harwell Subroutine Library
  !  package MA57. Only double precision is available.
  !
  !  D. Orban, 2007
  !  $Id: pbcgstab.f90 8 2008-06-25 09:39:47Z dpo $
  !
  Use PRECISION
  Use PROJECTION_MA57

  Implicit None

  Type, Public :: Pbcgstab_Data_Type
     Character(Len=15) :: name = 'PBCGSTAB-PROJ'
     Logical :: initialized, verbose
     Integer :: nA, nrowB, nnzA
     Integer :: nMatvecMax
     Real(Kind = pk_wp) :: atol, rtol
     Real(Kind = pk_wp), Dimension(:), Allocatable :: xfeas
     Real(Kind = pk_wp), Dimension(:), Allocatable :: x, y, p, r, r0, s
     Real(Kind = pk_wp), Dimension(:), Allocatable :: Pp, Ps, Ap, As
     Real(Kind = pk_wp) :: alpha, beta, omega
     Integer :: stdout, stderr
     !
     !   Temporary work arrays
     !
     Real(Kind = pk_wp), Dimension(:), Allocatable :: Btv, right
     !
     !   Pointers used for requesting matrix-vector products
     !
     Real(Kind = pk_wp), Dimension(:), Pointer :: xin => NULL()
     Real(Kind = pk_wp), Dimension(:), Pointer :: xout => NULL()
     !
     !   Pointers used to identify final solutions
     !
     Real(Kind = pk_wp), Dimension(:), Pointer :: velocity => NULL()
     Real(Kind = pk_wp), Dimension(:), Pointer :: pressure => NULL()
     !
     !   Structure for projection matrix
     !
     Type(AugmentedMatrixProjector) :: Proj
     !
     !   Statistics on the run and internal variables
     !
     Integer :: nMatvec
     Real(Kind = pk_wp) :: rr0, rr0_next, rr0_initial, r0Ap, sAs, AsPAs
     Real(Kind = pk_wp) :: scale_factor, max_res, rPr, feasRes, stopTol
     Real(Kind = pk_wp) :: residNorm, resid0Norm
     !
     !   Data for logging
     !
     Logical :: logging
     Integer :: fout
     Character(Len = 12) :: fname
  End Type Pbcgstab_Data_Type

  Contains

  !----------------------------------------------------------------------------
  !     Projected Bi-CGSTAB Method: Initialization
  !
  !     Argument   Type                Description                    Intent
  !     _______________________________________________________________________
  !     data       Pbcgstab_Data_Type  main data structure            Inout
  !     projMatrix ZD11_type           projection matrix              In
  !     nA         Integer             order of (1,1) block           In
  !     nrowB      Integer             number of rows of (2,1) block  In
  !     ierr       Integer             error code (/=0 if error)      Out
  !     _______________________________________________________________________
  !
  !     The projection matrix has the general form
  !
  !       [ G  Bt ]
  !       [ B  0  ]
  !
  !     where G is (nA,nA), Bt is the transpose of B. Typically, G = I.
  !
  !----------------------------------------------------------------------------

  Subroutine Pbcgstab_Initialize(data, projMatrix, nA, nrowB, ierr)
    Implicit None
    Type(Pbcgstab_Data_Type), Intent(InOut) :: data
    Type(ZD11_type),          Intent(In)    :: projMatrix
    Integer,                  Intent(In)    :: nA, nrowB
    Integer,                  Intent(Out)   :: ierr

    ierr = 0

    ! Allocate working arrays
    data%nA = nA
    data%nrowB = nrowB
    Allocate(data%x( data%nA))
    Allocate(data%p( data%nA))
    Allocate(data%r( data%nA))
    Allocate(data%r0( data%nA))
    Allocate(data%s( data%nA))
    Allocate(data%Pp(data%nA))
    Allocate(data%Ps(data%nA))
    Allocate(data%Ap(data%nA))
    Allocate(data%As(data%nA))
    Allocate(data%xfeas(data%nA))
    Allocate(data%y(data%nrowB))

    ! Temporary work arrays Btv and right will be allocated in Solve()

    ! Set up projection matrix
    Call InitializeProjector(data%Proj, projMatrix, nA, nrowB, ierr)
    If(ierr /= 0) Return
    Call FactorizeProjector(data%Proj, ierr)
    If(ierr /= 0) Return

    Nullify(data%xin) ; Nullify(data%xout)
    Nullify(data%velocity) ; Nullify(data%pressure)
    data%verbose = .True.

    ! Initialize constants
    data%alpha = zero
    data%beta  = zero
    data%omega = zero
    data%stdout = stdout
    data%stderr = stderr
    data%nMatvec = 0
    data%nMatvecMax = data%nA
    data%atol = ten**(-8)
    data%rtol = ten**(-6)
    data%residNorm = zero
    data%resid0Norm = zero
    data%rr0 = zero
    data%rr0_next = zero
    data%rr0_initial = zero
    data%r0Ap = zero
    data%sAs = zero
    data%AsPAs = zero
    data%stopTol = zero
    data%scale_factor = zero
    data%max_res = zero
    data%rPr = zero
    data%feasRes = zero
    data%initialized = .True.

    ! Logging
    data%logging = .False.
    data%fout = 61
    data%fname = 'pbcgstab.log'

  End Subroutine Pbcgstab_Initialize

  !----------------------------------------------------------------------------
  !     Projected Bi-CGSTAB Method: Main iteration
  !
  !     Solve the augmented system
  !
  !     [ A  Bt ] [x]   [b]
  !     [ B  0  ] [y] = [d]
  !
  !     where A is not symmetric, using a projected variant of the
  !     Bi-CGSTAB iterative method.
  !
  !     Argument   Type                Description                    Intent
  !     _______________________________________________________________________
  !     data       Pbcgstab_Data_Type  main data structure            Inout
  !     rhs        Real(Kind=pk_wp)    right-hand side vector         In
  !     status     Integer             callback status indicator      Inout
  !     ierr       Integer             error code (/=0 if error)      Out
  !     _______________________________________________________________________
  !
  !     Upon initial call, status must be set to 1. Upon re-entry, the value
  !     of status MUST NOT be changed.
  !
  !     Possible return values (ierr):
  !           0      success
  !           1      maximum number of matrix-vector products reached
  !           10     data was not properly initialized by Pbcgstab_Initialize()
  !
  !----------------------------------------------------------------------------

  Subroutine Pbcgstab_Solve(data, rhs, status, ierr)
    Implicit None
    !
    ! Input arguments
    !
    Type(Pbcgstab_Data_Type), Intent(InOut), Target :: data
    Real(Kind = pk_wp), Dimension(data%Proj%Matrix%n), Intent(In) :: rhs
    Integer, Intent(InOut) :: status
    Integer, Intent(Out) :: ierr
    !
    ! Local variables
    !
    Real(Kind = pk_wp), Dimension(:), Allocatable, Target, Save :: res
    Logical :: finished, breakdown
    Character(Len = 12) :: reason
    Real(Kind = pk_wp) :: DNRM2, DDOT
    External DNRM2, DDOT
    !
    ! Branch to different parts of the code depending on status
    !
    ierr = 0
    !Write(6,*) 'Entering Pbcgstab_Solve() with status = ', status
    If(status == 1) Goto 100     ! First call
    If(status == 2) Goto 200     ! Matvec
    If(status == 3) Goto 300     ! Matvec
    If(status == 4) Goto 400     ! Matvec
    If(status == 5) Goto 500     ! Matvec

100 Continue
    !
    ! Check that working space was allocated
    !
    If(.Not. data%initialized) Then
       Write(6,'(A)') 'Pbcgstab_Solve:: Please call Pbcgstab_Initialize first'
       ierr = 10
       Return
    End If
    Allocate(data%right(data%Proj%Matrix%n), Stat = ierr)
    If(ierr /= 0) Then
       Write(data%stderr,995) 'right', data%Proj%Matrix%n ; Return
    Endif
    Allocate(data%Btv(data%nA), Stat = ierr)
    If(ierr /= 0) Then
       Write(data%stderr,995) 'Btv', data%nA ; Return
    Endif
    !
    ! Open output file
    !
    If(data%logging) &
         Open(data%fout, File=data%fname, Form='FORMATTED', Status='UNKNOWN')
    !
    ! Find a feasible initial guess from the system
    !
    !  [ G  Bt ] [xfeas]   [0]
    !  [ B  0  ] [  w  ] = [d]
    !
    data%right(1:data%nA)  = zero
    Call DCOPY(data%nrowB, rhs(data%nA+1 :), 1, data%right(data%nA+1 :), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1 : data%nA), 1, data%xfeas(1 : data%nA), 1)
    !
    ! Check accuracy of feasibility phase
    !
    Allocate(res(data%Proj%Matrix%n), Stat = ierr)
    If(ierr /= 0) Then
       Write(data%stderr,995) 'res', data%Proj%Matrix%n ; Return
    Endif

    Call Proj_matvec(data%Proj, data%right, res)
    Call DAXPY(data%nrowB, -one, rhs(data%nA+1 :), 1, res(data%nA+1 :), 1)
    data%scale_factor = DNRM2(data%nA,data%xfeas,1) + &
                        DNRM2(data%nrowB,rhs(data%nA+1 :),1)
    data%max_res = Max(1.0D-6 * data%scale_factor, data%atol)
    data%feasRes = DNRM2(data%Proj%Matrix%n, res, 1)
!     If(data%feasRes > data%max_res) Then
!        Write(data%stdout,'(A,D7.1)') 'Large feasibility residual: ',data%feasRes
!        Write(data%stdout,'(A)') &
!             ' Factorization inaccurate or constraints inconsistent'
!     Else
!        Write(data%stdout,'(A,D7.1)') &
!             'Found an accurate feasible point to within ', data%feasRes
!     End If
    Deallocate(res)
    !
    ! Initialization: start with x0 = 0
    !
    data%x = zero
    !
    ! Request matrix-vector product A*xfeas
    !
    Allocate(res(data%nA))
    If(Associated(data%xin))  Nullify(data%xin)
    If(Associated(data%xout)) Nullify(data%xout)
    data%xin => data%xfeas ; data%xout => res
    status = 2 ; Return

200 Continue
    data%nMatvec = data%nMatvec + 1
    !
    ! We now iterate to solve the modified system
    !
    !  [ A   Bt ]   [ b - A*xfeas]
    !  [ B   0  ] = [      0     ]
    !
    Call DCOPY(data%nA, rhs(1:data%nA), 1, data%r(1:data%nA), 1) ! r = b
    Call DAXPY(data%nA, -one, res, 1, data%r(1:data%nA), 1)      ! r = b-A*xfeas
    Deallocate(res)
    !
    ! Compute fixed vector r0 = Proj(r).
    !
    data%right(data%nA+1 :) = zero
    Call DCOPY(data%nA, data%r(1 : data%nA), 1, data%right(1 : data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1 : data%nA), 1, data%r0, 1)
    !
    ! Retrieve second component multiplied by Bt. Here we save a matvec since
    !  Bt v = r - P(r)
    !
    Call DCOPY(data%nA, data%r, 1, data%Btv, 1)
    Call DAXPY(data%nA, -one, data%r0, 1, data%Btv, 1)
    Call DCOPY(data%nA, data%r, 1, data%p, 1)
    !
    ! We include a label at this point to allow ourselves to restart here
    ! with a different vector r0 when a breakdown occurs in the iteration.
    !
1   Continue
    data%rr0 = DDOT(data%nA,data%r,1,data%r0,1)
    data%rr0_initial = data%rr0
    data%residNorm = Sqrt(data%rr0)
    data%resid0Norm = data%residNorm
    data%stopTol = data%atol + data%rtol * data%resid0Norm
    finished = .False.
    breakdown = .False.
    If(data%verbose) Then
       Write(data%stdout, '(/,A7,4(2X,A9))') &
            'Matvec', 'Residual', '<r,r0>', 'alpha', 'omega'
    End If
    If(data%logging) Then
       Write(data%fout, '(A7,4(2X,A9))') &
            '#Matvec', 'Residual', '<r,r0>', 'alpha', 'omega'
    End If
    !
    ! Main loop
    !
10  Continue
    !
    ! 1. Compute projection of p
    !
    data%right(data%nA+1 :) = zero
    Call DCOPY(data%nA, data%p, 1, data%right(1 : data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1 : data%nA), 1, data%Pp, 1)
    !
    ! 2. Compute alpha and s
    !
    !    Request matrix-vector product with Pp
    data%xin => data%Pp ; data%xout => data%Ap
    status = 3 ; Return

300 Continue
    data%nMatvec = data%nMatvec + 1
    data%r0Ap = DDOT(data%nA, data%r0, 1, data%Ap, 1)
    If(data%r0Ap == zero) Then
       reason = 'Breakdown 1'
       !Goto 1
       breakdown = .True. ! ; ierr = -10
       Goto 20
    End If
    data%alpha = data%rr0/data%r0Ap
    Call DCOPY(data%nA, data%r, 1, data%s, 1)
    Call DAXPY(data%nA, -data%alpha, data%Ap, 1, data%s, 1)
    !
    ! 3. Compute the projection of s
    !
    data%right(data%nA+1 :) = zero
    Call DCOPY(data%nA, data%s, 1, data%right(1 : data%nA), 1)
    Call DAXPY(data%nA, -1.0d0, data%Btv, 1, data%right(1 : data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1 : data%nA), 1, data%Ps, 1)
    Call DCOPY(data%nA, data%s, 1, data%Btv, 1)
    Call DAXPY(data%nA, -1.0d0, data%Ps, 1, data%Btv, 1)  ! Btv = s - Ps
    !
    !    Obtain the 'preconditioned' residual norm: |Ps|^2 = <s, Ps>
    !
    data%residNorm = Sqrt(DDOT(data%nA, data%s, 1, data%Ps, 1))
    !
    ! 4. Test for termination based on s
    !
    If( (data%residNorm <= data%stopTol) .Or. &
         (data%nMatvec == data%nMatvecMax-1)) Then
       Call DAXPY(data%nA, data%alpha, data%Pp, 1, data%x, 1)
       If(data%residNorm <= data%stopTol) Then
          reason='s small'
       Else
          reason='matvec'
       Endif
       finished = .True.
       Goto 20
    End If
    !
    ! 5. Compute the projection of A * Proj(s)
    !
    !    Request matrix-vector product with Ps
    data%xin => data%Ps(1:data%nA) ; data%xout => data%As(1:data%nA)
    status = 4 ; Return

400 Continue
    data%nMatvec = data%nMatvec + 1
    data%right(data%nA+1 :) = zero
    Call DCOPY(data%nA, data%As, 1, data%right(1 : data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    !
    ! 6. Compute omega and move on
    !
    data%sAs = DDOT(data%nA, data%Ps, 1, data%As, 1)
    data%AsPAs = DDOT(data%nA, data%As, 1, data%right(1 : data%nA), 1)
    If(data%AsPAs == zero) Then
       reason = 'Breakdown 2'
       breakdown = .True. ! ; ierr = -11
       Goto 20
    End If
    data%omega = data%sAs/data%AsPAs
    Call DAXPY(data%nA, data%alpha, data%Pp, 1, data%x, 1)
    Call DAXPY(data%nA, data%omega, data%Ps, 1, data%x, 1)
    Call DCOPY(data%nA, data%s, 1, data%r, 1)
    !
    !   Check for breakdown
    !
    If(data%omega == zero) Then
       reason = 'Breakdown 3'
       breakdown = .True. ! ; ierr = -12
       Goto 20
    Endif
    Call DAXPY(data%nA, -data%omega, data%As, 1, data%r, 1)
    !
    !   See if max number of matvecs has been reached
    !
    If(data%nMatvec == data%nMatvecMax-1) Then
       finished = .True.
       reason='matvec'
       Goto 20
    End If
    data%rr0_next = DDOT(data%nA, data%r, 1, data%r0, 1)
    data%beta = (data%alpha/data%omega) * (data%rr0_next/data%rr0)
    data%rr0 = data%rr0_next
    Call DAXPY(data%nA, -data%omega, data%Ap, 1, data%p, 1)
    Call DSCAL(data%nA, data%beta, data%p, 1)
    Call DAXPY(data%nA, one, data%r, 1, data%p, 1)
    !
    ! 7. Test for termination based on r
    !
    If(Abs(data%rr0) < ten**(-6) * data%rr0_initial) Then
       ! See if r is orthogonal to its projection
       data%right(data%nA+1 :) = zero
       Call DCOPY(data%nA, data%r, 1, data%right(1 : data%nA), 1)
       Call ProjectVector(data%Proj, data%right, ierr)
       If(ierr /= 0) Return
       data%rPr = DDOT(data%nA, data%r, 1, data%right(1 : data%nA), 1)
       If(Sqrt(data%rPr) <= data%stopTol) Then
          finished = .True.
          reason = 'r small'
          Goto 20
       Endif
    End If
    !
    ! Display current iteration info
    !
    If(data%verbose) Then
       Write(data%stdout, '(I7,4(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%rr0, data%alpha, data%omega
    Endif
    If(data%logging) Then
       Write(data%fout, '(I7,4(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%rr0, data%alpha, data%omega
    Endif
    !
    ! Move on to next iteration
    !
    Goto 10
    !End Do
20  Continue
    !
    ! End of main loop: Display final message
    !
    If(data%verbose) Then
       Write(data%stdout, '(I7,4(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%rr0, data%alpha, data%omega
       Write(data%stdout, '(A,A)') 'Reason for termination: ', reason
    Endif
    If(data%logging) Then
       Write(data%fout, '(I7,4(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%rr0, data%alpha, data%omega
       Write(data%fout, '(A,A)') '#Reason for termination: ', reason
    Endif
    !
    ! Move to feasible set
    !
    Call DAXPY(data%nA, one, data%xfeas, 1, data%x, 1)
    !
    ! Recover second segment of solution, y, from the system
    !
    !  [ G  Bt ] [w]   [b - Ax]
    !  [ B  0  ] [y] = [  0   ]
    !
    ! Request matrix-vector product with x
    data%xin => data%x(1:data%nA) ; data%xout => data%right(1 : data%nA)
    status = 5 ; Return

500 Continue
    data%nMatvec = data%nMatvec + 1
    data%right(data%nA+1 :) = zero
    Call DAXPY(data%nA, -one, rhs(1:data%nA), 1, data%right(1:data%nA), 1)
    Call DSCAL(data%nA, -one, data%right(1 : data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nrowB, data%right(data%nA+1 :), 1, data%y, 1)

    If(Associated(data%velocity))  Nullify(data%velocity)
    If(Associated(data%pressure))  Nullify(data%pressure)
    data%velocity => data%x(1:data%nA)
    data%pressure => data%y(1:data%nrowB)
    If(data%nMatvec == data%nMatvecMax) ierr = 1
    If(breakdown) ierr = -10
    !
    ! Close output file
    !
    If(data%logging) Close(data%fout)
    !
    ! Clean up
    !
    Deallocate(data%right)
    Deallocate(data%Btv)
    status = 0
    Return
    !
    ! Non-executable statements
    !
995 Format(/, 'Pbcgstab_Solve:: Error allocating ', A15, '(', I5, ')')
  End Subroutine Pbcgstab_Solve

  !----------------------------------------------------------------------------
  !     Projected Bi-CGSTAB Method: Fetch solution vector
  !----------------------------------------------------------------------------

  Subroutine Pbcgstab_Fetch(data, sol)

    Type(Pbcgstab_Data_Type), Intent(In) :: data
    Real(Kind=pk_wp), Dimension(data%nA+data%nrowB), Intent(InOut) :: sol

    Call DCOPY(data%nA, data%x, 1, sol, 1)
    Call DCOPY(data%nrowB, data%y, 1, sol(data%nA+1:), 1)
    Return

  End Subroutine Pbcgstab_Fetch

  !----------------------------------------------------------------------------
  !     Projected Bi-CGSTAB Method: Finalize
  !----------------------------------------------------------------------------

  Subroutine Pbcgstab_Finalize(data)
    Implicit None
    Type(Pbcgstab_Data_Type), Intent(InOut) :: data
    Integer :: info

    If(Associated(data%xin))   Nullify(data%xin)
    If(Associated(data%xout))  Nullify(data%xout)

    If(Associated(data%velocity))  Nullify(data%velocity)
    If(Associated(data%pressure))  Nullify(data%pressure)

    ! Free allocated space
    If(Allocated(data%x))      Deallocate(data%x)
    If(Allocated(data%y))      Deallocate(data%y)
    If(Allocated(data%p))      Deallocate(data%p)
    If(Allocated(data%r))      Deallocate(data%r)
    If(Allocated(data%r0))     Deallocate(data%r0)
    If(Allocated(data%s))      Deallocate(data%s)
    If(Allocated(data%Pp))     Deallocate(data%Pp)
    If(Allocated(data%Ps))     Deallocate(data%Ps)
    If(Allocated(data%Ap))     Deallocate(data%Ap)
    If(Allocated(data%As))     Deallocate(data%As)
    If(Allocated(data%xfeas))  Deallocate(data%xfeas)

    Call FinalizeProjector(data%Proj, info)

    data%initialized = .False.

  End Subroutine Pbcgstab_Finalize

End Module DOPBCGSTAB
