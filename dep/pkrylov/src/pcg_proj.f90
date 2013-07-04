Module DOPCG
  !
  !  Given an augmented system with a symmetric (1,1) block A positive definite
  !  over the nullspace of B,
  !     [ A  Bt ]
  !     [ B  0  ],
  !  the Projected CG method applies a Krylov iteration necessitating
  !  only matrix-vector products with A. Hence, A need not be supplied
  !  explicitly. Merely, a function able to form a matrix-vector product with
  !  A should be available. The method requires factorization of the
  !  "projection" matrix
  !     [ I  Bt ]
  !     [ B  0  ].
  !  Therefore, the matrix B must be available explicitly. In this module,
  !  the factorization is computed with the Harwell Subroutine Library
  !  package MA57. Only double precision is available.
  !
  !  D. Orban, 2011.
  !  $Id:$
  !
  Use PRECISION
  Use PROJECTION_MA57

  Implicit None

  Type, Public :: Pcg_Data_Type
     Character(Len=15) :: name = 'PCG-PROJ'
     Logical :: initialized, verbose
     Integer :: nA, nrowB, nnzA
     Integer :: nMatvecMax
     Real(Kind = pk_wp) :: atol, rtol
     Real(Kind = pk_wp), Dimension(:), Allocatable :: xfeas
     Real(Kind = pk_wp), Dimension(:), Allocatable :: x, y, p, Pr, r
     Real(Kind = pk_wp), Dimension(:), Allocatable :: Ap
     Real(Kind = pk_wp) :: alpha, beta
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
     Real(Kind = pk_wp) :: rg, rg_next
     Real(Kind = pk_wp) :: scale_factor, max_res, pAp, feasRes, stopTol
     Real(Kind = pk_wp) :: residNorm, resid0Norm
     !
     !   Data for logging
     !
     Logical :: logging
     Integer :: fout
     Character(Len = 12) :: fname
  End Type Pcg_Data_Type

  Contains

  !----------------------------------------------------------------------------
  !     Projected CG Method: Initialization
  !
  !     Argument   Type                Description                    Intent
  !     _______________________________________________________________________
  !     data       Pcg_Data_Type       main data structure            Inout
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

  Subroutine Pcg_Initialize(data, projMatrix, nA, nrowB, ierr)
    Implicit None
    Type(Pcg_Data_Type), Intent(InOut) :: data
    Type(ZD11_type),     Intent(In)    :: projMatrix
    Integer,             Intent(In)    :: nA, nrowB
    Integer,             Intent(Out)   :: ierr

    ierr = 0

    ! Allocate working arrays
    data%nA = nA
    data%nrowB = nrowB
    Allocate(data%x(  data%nA))
    Allocate(data%r(  data%nA))
    Allocate(data%p(  data%nA))
    Allocate(data%Pr( data%nA))
    Allocate(data%Ap( data%nA))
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
    data%stdout = stdout
    data%stderr = stderr
    data%nMatvec = 0
    data%nMatvecMax = data%nA
    data%atol = ten**(-8)
    data%rtol = ten**(-6)
    data%residNorm = zero
    data%resid0Norm = zero
    data%rg = zero
    data%rg_next = zero
    data%stopTol = zero
    data%scale_factor = zero
    data%max_res = zero
    data%feasRes = zero
    data%initialized = .True.

    ! Logging
    data%logging = .False.
    data%fout = 61
    data%fname = 'pcg.log'

  End Subroutine Pcg_Initialize

  !----------------------------------------------------------------------------
  !     Projected CG Method: Main iteration
  !
  !     Solve the augmented system
  !
  !     [ A  Bt ] [x]   [b]
  !     [ B  0  ] [y] = [d]
  !
  !     where A is symmetric and positive definite over the nullspace of B,
  !     using a projected variant of the CG iterative method.
  !
  !     Argument   Type                Description                    Intent
  !     _______________________________________________________________________
  !     data       Pcg_Data_Type       main data structure            Inout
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
  !           10     data was not properly initialized by Pcg_Initialize()
  !
  !----------------------------------------------------------------------------

  Subroutine Pcg_Solve(data, rhs, status, ierr)
    Implicit None
    !
    ! Input arguments
    !
    Type(Pcg_Data_Type), Intent(InOut), Target :: data
    Real(Kind = pk_wp), Dimension(data%Proj%Matrix%n), Intent(In) :: rhs
    Integer, Intent(InOut) :: status
    Integer, Intent(Out) :: ierr
    !
    ! Local variables
    !
    Real(Kind = pk_wp), Dimension(:), Allocatable, Target, Save :: res
    Logical :: finished, breakdown
    Character(Len = 12) :: reason
    Integer :: nA, nrowB, k
    Real(Kind = pk_wp) :: DNRM2, DDOT
    External DNRM2, DDOT
    !
    ! Branch to different parts of the code depending on status
    !
    ierr = 0
    nA = data%nA ; nrowB = data%nrowB
    !Write(6,*) 'Entering Pcg_Solve() with status = ', status
    If(status == 1) Goto 100     ! First call
    If(status == 2) Goto 200     ! Matvec
    If(status == 3) Goto 300     ! Matvec
    If(status == 4) Goto 400     ! Matvec
    !
100 Continue
    !
    ! Check that work space was allocated
    !
    If(.Not. data%initialized) Then
       Write(6,'(A)') 'Pcg_Solve:: Please call Pcg_Initialize first'
       ierr = 10
       Return
    End If
    Allocate(data%right(data%Proj%Matrix%n), Stat = ierr)
    If(ierr /= 0) Then
       Write(data%stderr,995) 'right', data%Proj%Matrix%n ; Return
    Endif
    Allocate(data%Btv(nA), Stat = ierr)
    If(ierr /= 0) Then
       Write(data%stderr,995) 'Btv', nA ; Return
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
    data%right(1:nA)  = zero
    Call DCOPY(nrowB, rhs(nA+1:), 1, data%right(nA+1:), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(nA, data%right(1:nA), 1, data%xfeas(1:nA), 1)
    !
    ! Check accuracy of feasibility phase
    !
    Allocate(res(data%Proj%Matrix%n), Stat = ierr)
    If(ierr /= 0) Then
       Write(data%stderr,995) 'res', data%Proj%Matrix%n ; Return
    Endif

    Call Proj_matvec(data%Proj, data%right, res)
    Call DAXPY(nrowB, -one, rhs(nA+1:), 1, res(nA+1:), 1)
    data%scale_factor = DNRM2(nA,data%xfeas,1) + &
                        DNRM2(nrowB,rhs(nA+1 :),1)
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
    ! This just in
    !
!     Write(data%stdout,'(A,I5,A)') &
!         'In theory, convergence should occur in at most ', &
!         (data%nA - data%nrowB + 2), ' iterations...'
    !
    ! Request matrix-vector product A*xfeas
    !
    If(Associated(data%xin))  Nullify(data%xin)
    If(Associated(data%xout)) Nullify(data%xout)
    data%xin => data%xfeas ; data%xout => data%r(1:nA)
    status = 2 ; Return

200 Continue
    data%nMatvec = data%nMatvec + 1
    !
    ! We now iterate to solve the modified system
    !
    !  [ A   Bt ] [x]   [ b - A*xfeas ]
    !  [ B   0  ] [y] = [      0      ]
    !
    Call DAXPY(nA, -one, rhs(1:nA), 1, data%r, 1)      ! r = A*xfeas - b
    !Call DSCAL(nA, -one, data%r, 1)                    ! r = b - A*xfeas
    !
    ! Compute initial projected residual Pr = Proj(r).
    !
    data%right(nA+1:) = zero
    Call DCOPY(nA, data%r, 1, data%right(1:nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(nA, data%right(1:nA), 1, data%Pr, 1)
    ! Reset r <- Pr ???
    ! Call DCOPY(nA, data%Pr, 1, data%r, 1)
    ! If so, the following two lines can be deleted.
    !
    ! Retrieve second component multiplied by Bt. Here we save a matvec since
    !  Bt v = r - Pr
    !
    !Call DCOPY(nA, data%r, 1, data%Btv, 1)
    !Call DAXPY(nA, -one, data%Pr, 1, data%Btv, 1)

    data%rg = DDOT(nA, data%r, 1, data%Pr, 1)
    data%residNorm = Sqrt(data%rg)
    data%resid0Norm = data%residNorm
    data%stopTol = data%atol + data%rtol * data%resid0Norm
    finished = .False.
    breakdown = .False.
    If(data%verbose) Then
       Write(data%stdout, '(/,A7,2X,A21,2(2X,A9))') &
            'Matvec', 'Residual', '|Pr|', 'step'
    End If
    If(data%logging) Then
       Write(data%fout, '(A7,2X,A21,2(2X,A9))') &
            '#Matvec', 'Residual', '|Pr|', 'step'
    End If
    !
    ! Initialization: start with x = 0, p = -Pr.
    !
    data%x = zero !; data%p = zero ; data%q = zero
    Call DCOPY(nA, data%Pr, 1, data%p, 1)
    Call DSCAL(nA, -one, data%p, 1)
    !
    ! Main loop
    !
10  Continue
    !
    ! 1. Compute Ap = A*p.
    !
    If(Associated(data%xin))  Nullify(data%xin)
    If(Associated(data%xout)) Nullify(data%xout)
    data%xin => data%p ; data%xout => data%Ap
    status = 3 ; Return

300 Continue
    data%nMatvec = data%nMatvec + 1
    data%pAp = DDOT(nA, data%p, 1, data%Ap, 1)
    !
    ! 2. Check for second-order sufficiency.
    !
    If(data%pAp <= 0.0) Then
       reason = 'Not SOS'
       breakdown = .True.
       Goto 20
    Endif
    !
    ! 3. Compute step length and move on.
    !
    data%alpha = data%rg/data%pAp
    Call DAXPY(nA, data%alpha,  data%p, 1, data%x, 1)  ! x = x + alpha *  p
    Call DAXPY(nA, data%alpha, data%Ap, 1, data%r, 1)  ! r = r + alpha * Ap
    !
    ! 4. Compute projected residual Pr = Proj(r).
    !
    data%right(nA+1:) = zero
    Call DCOPY(nA, data%r, 1, data%right(1:nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(nA, data%right(1:nA), 1, data%Pr, 1)
    If (data%Proj%orthogonal) Then
        ! Btv = r - Pr
        Call DCOPY(nA, data%r, 1, data%Btv, 1)
        Call DAXPY(nA, -one, data%Pr, 1, data%Btv, 1)
    Else
        ! Btv = r - G * Pr
        Do k = 1, nA
            data%Btv(k) = - data%Proj%Matrix%val(k) * data%Pr(k)
        End Do
        Call DAXPY(nA, one, data%r, 1, data%Btv, 1)
    End If
    !
    ! 5. Update search direction and perform iterative semi-refinement.
    !
    data%rg_next = DDOT(nA, data%r, 1, data%Pr, 1)
    data%beta = data%rg_next / data%rg
    Call DSCAL(nA, data%beta, data%p, 1)
    Call DAXPY(nA, -one, data%Pr, 1, data%p, 1)  ! p = beta * p - Pr
    Call DAXPY(nA, -one, data%Btv, 1, data%r, 1) ! r = r - Bt * v
    data%rg = data%rg_next
    !
    ! 6. Test for termination
    !
    data%residNorm = Sqrt(data%rg)
    !
    ! Display current iteration info
    !
    If(data%verbose) Then
       Write(data%stdout, '(I7,2X,D21.15,2(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%rg, data%alpha
    Endif
    If(data%logging) Then
       Write(data%fout, '(I7,2X,D21.15,2(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%rg, data%alpha
    Endif
    If( (data%residNorm <= data%stopTol) .Or. &
         (data%nMatvec >= data%nMatvecMax-1)) Then
       If(data%residNorm <= data%stopTol) Then
          reason='r small'
       Else
          reason='matvec'
       Endif
       finished = .True.
       Goto 20
    End If
    !
    ! Move on to next iteration
    !
    Goto 10
20  Continue
    !
    ! End of main loop. Move to feasible set.
    !
    Call DAXPY(nA, one, data%xfeas, 1, data%x, 1)
    !
    ! Recover second segment of solution, y, from the system
    !
    !  [ G  Bt ] [w]   [b - Ax]
    !  [ B  0  ] [y] = [  0   ]
    !
    ! Request matrix-vector product with x
    data%xin => data%x(1:nA) ; data%xout => data%right(1 : nA)
    status = 4 ; Return

400 Continue
    data%nMatvec = data%nMatvec + 1
    data%right(nA+1 :) = zero
    Call DAXPY(nA, -one, rhs(1:nA), 1, data%right(1:nA), 1)
    Call DSCAL(nA, -one, data%right(1 : nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(nrowB, data%right(nA+1 :), 1, data%y, 1)

    If(Associated(data%velocity))  Nullify(data%velocity)
    If(Associated(data%pressure))  Nullify(data%pressure)
    data%velocity => data%x(1:nA)
    data%pressure => data%y(1:nrowB)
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
995 Format(/, 'Pcg_Solve:: Error allocating ', A15, '(', I5, ')')
  End Subroutine Pcg_Solve

  !----------------------------------------------------------------------------
  !     Projected CG Method: Fetch solution vector
  !----------------------------------------------------------------------------

  Subroutine Pcg_Fetch(data, sol)

    Type(Pcg_Data_Type), Intent(In) :: data
    Real(Kind=pk_wp), Dimension(data%nA+data%nrowB), Intent(InOut) :: sol

    Call DCOPY(data%nA, data%x, 1, sol, 1)
    Call DCOPY(data%nrowB, data%y, 1, sol(data%nA+1:), 1)
    Return

  End Subroutine Pcg_Fetch

  !----------------------------------------------------------------------------
  !     Projected CG Method: Finalize
  !----------------------------------------------------------------------------

  Subroutine Pcg_Finalize(data)
    Implicit None
    Type(Pcg_Data_Type), Intent(InOut) :: data
    Integer :: info

    If(Associated(data%xin))   Nullify(data%xin)
    If(Associated(data%xout))  Nullify(data%xout)

    If(Associated(data%velocity))  Nullify(data%velocity)
    If(Associated(data%pressure))  Nullify(data%pressure)

    ! Free allocated space
    If(Allocated(data%x))      Deallocate(data%x)
    If(Allocated(data%y))      Deallocate(data%y)
    If(Allocated(data%p))      Deallocate(data%p)
    If(Allocated(data%Pr))     Deallocate(data%Pr)
    If(Allocated(data%r))      Deallocate(data%r)
    If(Allocated(data%Ap))     Deallocate(data%Ap)
    If(Allocated(data%xfeas))  Deallocate(data%xfeas)

    Call FinalizeProjector(data%Proj, info)

    data%initialized = .False.

  End Subroutine Pcg_Finalize

End Module DOPCG
