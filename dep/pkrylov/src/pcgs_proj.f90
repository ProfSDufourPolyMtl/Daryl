Module DOPCGS
  !
  !  Given an augmented system with a (possibly) unsymmetric (1,1) block,
  !     [ A  Bt ]
  !     [ B  0  ],
  !  the Projected CGS method applies a Krylov iteration necessitating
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
  !  D. Orban, 2009
  !  $Id:$
  !
  Use PRECISION
  Use PROJECTION_MA57

  Implicit None

  Type, Public :: Pcgs_Data_Type
     Character(Len=15) :: name = 'PCGS-PROJ'
     Logical :: initialized, verbose
     Integer :: nA, nrowB, nnzA
     Integer :: nMatvecMax
     Real(Kind = pk_wp) :: atol, rtol
     Real(Kind = pk_wp), Dimension(:), Allocatable :: xfeas
     Real(Kind = pk_wp), Dimension(:), Allocatable :: x, y, p, q, r, r0, w
     Real(Kind = pk_wp), Dimension(:), Allocatable :: Aw
     Real(Kind = pk_wp) :: alpha, beta, sigma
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
     Real(Kind = pk_wp) :: rr0, rr0_next, rr0_initial
     Real(Kind = pk_wp) :: scale_factor, max_res, rPr, feasRes, stopTol
     Real(Kind = pk_wp) :: residNorm, resid0Norm
     !
     !   Data for logging
     !
     Logical :: logging
     Integer :: fout
     Character(Len = 12) :: fname
  End Type Pcgs_Data_Type

  Contains

  !----------------------------------------------------------------------------
  !     Projected CGS Method: Initialization
  !
  !     Argument   Type                Description                    Intent
  !     _______________________________________________________________________
  !     data       Pcgs_Data_Type      main data structure            Inout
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
  
  Subroutine Pcgs_Initialize(data, projMatrix, nA, nrowB, ierr)
    Implicit None
    Type(Pcgs_Data_Type), Intent(InOut) :: data
    Type(ZD11_type),      Intent(In)    :: projMatrix
    Integer,              Intent(In)    :: nA, nrowB
    Integer,              Intent(Out)   :: ierr

    ierr = 0

    ! Allocate working arrays
    data%nA = nA
    data%nrowB = nrowB
    Allocate(data%x( data%nA))
    Allocate(data%r( data%nA))
    Allocate(data%p( data%nA))
    Allocate(data%q( data%nA))
    Allocate(data%r0(data%nA))
    Allocate(data%w( data%nA))
    Allocate(data%Aw(data%nA))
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
    data%sigma = zero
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
    data%stopTol = zero
    data%scale_factor = zero
    data%max_res = zero
    data%feasRes = zero
    data%initialized = .True.

    ! Logging
    data%logging = .False.
    data%fout = 61
    data%fname = 'pcgs.log'

  End Subroutine Pcgs_Initialize

  !----------------------------------------------------------------------------
  !     Projected CGS Method: Main iteration
  !
  !     Solve the augmented system
  !
  !     [ A  Bt ] [x]   [b]
  !     [ B  0  ] [y] = [d]
  !
  !     where A is not symmetric, using a projected variant of the
  !     CGS iterative method.
  !
  !     Argument   Type                Description                    Intent
  !     _______________________________________________________________________
  !     data       Pcgs_Data_Type      main data structure            Inout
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
  !           10     data was not properly initialized by Pcgs_Initialize()
  !
  !----------------------------------------------------------------------------

  Subroutine Pcgs_Solve(data, rhs, status, ierr)
    Implicit None
    !
    ! Input arguments
    !
    Type(Pcgs_Data_Type), Intent(InOut), Target :: data
    Real(Kind = pk_wp), Dimension(data%Proj%Matrix%n), Intent(In) :: rhs
    Integer, Intent(InOut) :: status
    Integer, Intent(Out) :: ierr
    !
    ! Local variables
    !
    Real(Kind = pk_wp), Dimension(:), Allocatable, Target, Save :: res
    Logical :: finished, breakdown
    Character(Len = 12) :: reason
    Integer :: nA, nrowB
    Real(Kind = pk_wp) :: DNRM2, DDOT
    External DNRM2, DDOT
    !
    ! Branch to different parts of the code depending on status
    !
    ierr = 0
    nA = data%nA ; nrowB = data%nrowB
    !Write(6,*) 'Entering Pcgs_Solve() with status = ', status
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
       Write(6,'(A)') 'Pcgs_Solve:: Please call Pcgs_Initialize first'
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
    Call DSCAL(nA, -one, data%r, 1)                    ! r = b - A*xfeas
    !
    ! Compute fixed vector r0 = Proj(r).
    !
    data%right(nA+1:) = zero
    Call DCOPY(nA, data%r, 1, data%right(1:nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(nA, data%right(1:nA), 1, data%r0, 1)
    !
    ! Retrieve second component multiplied by Bt. Here we save a matvec since
    !  Bt v = r - P(r)
    !
    Call DCOPY(nA, data%r, 1, data%Btv, 1)
    Call DAXPY(nA, -one, data%r0, 1, data%Btv, 1)
    !
    ! We include a label at this point to allow ourselves to restart here
    ! with a different vector r0 when a breakdown occurs.
    !
1   Continue
    data%rr0 = one
    data%rr0_next = DDOT(nA, data%r, 1, data%r0, 1)
    data%residNorm = Sqrt(data%rr0_next)
    data%resid0Norm = data%residNorm
    data%stopTol = data%atol + data%rtol * data%resid0Norm
    finished = .False.
    breakdown = .False.
    If(data%verbose) Then
       Write(data%stdout, '(/,A7,2X,A21,2(2X,A9))') &
            'Matvec', 'Residual', '<r,r0>', 'sigma'
    End If
    If(data%logging) Then
       Write(data%fout, '(A7,2X,A21,2(2X,A9))') &
            '#Matvec', 'Residual', '<r,r0>', 'sigma'
    End If
    !
    ! Initialization: start with x0 = p0 = q0 = (0, 0, ..., 0)
    !
    data%x = zero ; data%p = zero ; data%q = zero
    !
    ! Main loop
    !
10  Continue
    !
    ! 1. Compute w = r + beta * q
    !
    If( data%rr0 == zero ) Then
       reason = 'Breakdown 1'
       !Goto 1
       breakdown = .True. ! ; ierr = -10
       Goto 20
    Endif
    data%beta = data%rr0_next / data%rr0
    data%rr0 = data%rr0_next
    Call DCOPY(nA, data%r, 1, data%w, 1)            ! w = r
    Call DAXPY(nA, data%beta, data%q, 1, data%w, 1) ! w = r + beta * q
    !
    ! 2. Compute p = w + beta * (q + beta * p) = w + beta * q + beta^2 * p
    !
    Call DSCAL(nA, data%beta * data%beta, data%p, 1)  ! p <- beta^2 * p
    Call DAXPY(nA, data%beta, data%q, 1, data%p, 1)   ! p <- p + beta * q
    Call DAXPY(nA, one, data%w, 1, data%p, 1)         ! p <- p + w
    !
    ! 3. Compute q = A * Proj(p)
    !
    data%right(nA+1:)  = zero
    Call DCOPY(nA, data%p, 1, data%right(1:nA), 1)
    Call DAXPY(nA, -one, data%Btv, 1, data%right(1:nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(nA, data%p, 1, data%Btv, 1)
    Call DAXPY(nA, -one, data%right(1:nA), 1, data%Btv, 1)
    data%xin => data%right(1:nA) ; data%xout => data%q
    status = 3 ; Return

300 Continue
    data%nMatvec = data%nMatvec + 1
    !
    ! 4. Compute q <- w - alpha * q
    !
    data%sigma = DDOT(nA, data%r0, 1, data%q, 1)
    If( data%sigma == zero ) Then
       reason = 'Breakdown 2'
       !Goto 1
       breakdown = .True. ! ; ierr = -10
       Goto 20
    Endif
    data%alpha = data%rr0 / data%sigma
    Call DSCAL(nA, -data%alpha, data%q, 1)            ! q =   - alpha * v
    Call DAXPY(nA, one, data%w, 1, data%q, 1)         ! q = w - alpha * v
    !
    ! 5. Compute wbar = Proj(w+q)
    !
    data%right(nA+1:)  = zero
    Call DCOPY(nA, data%q, 1, data%right(1:nA), 1)
    Call DAXPY(nA, one, data%w, 1, data%right(1:nA), 1)
    Call DAXPY(nA, -one, data%Btv, 1, data%right(1:nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(nA, data%q, 1, data%Btv, 1)
    Call DAXPY(nA, one, data%w, 1, data%Btv, 1)
    Call DAXPY(nA, -one, data%right(1:nA), 1, data%Btv, 1)
    !
    ! 6. Compute x = x + alpha * wbar  and  r = r - alpha * A * wbar
    !
    Call DAXPY(nA, data%alpha, data%right(1:nA), 1, data%x, 1)
    data%xin => data%right(1:nA) ; data%xout => data%Aw
    status = 4 ; Return

400 Continue
    data%nMatvec = data%nMatvec + 1
    Call DAXPY(nA, -data%alpha, data%Aw, 1, data%r, 1)
    data%rr0_next = DDOT(nA, data%r, 1, data%r0, 1)
    !
    ! 7. Test for termination
    !
    data%right(nA+1:)  = zero
    Call DCOPY(nA, data%r, 1, data%right(1:nA), 1)
    Call DAXPY(nA, -one, data%Btv, 1, data%right(1 : nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(nA, data%r, 1, data%Btv, 1)
    Call DAXPY(nA, -one, data%right(1:nA), 1, data%Btv, 1)
    data%residNorm = DNRM2(nA, data%right(1:nA), 1)
    !
    ! Display current iteration info
    !
    If(data%verbose) Then
       Write(data%stdout, '(I7,2X,D21.15,2(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%rr0, data%sigma
    Endif
    If(data%logging) Then
       Write(data%fout, '(I7,2X,D21.15,2(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%rr0, data%sigma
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
    status = 5 ; Return

500 Continue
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
995 Format(/, 'Pcgs_Solve:: Error allocating ', A15, '(', I5, ')')
  End Subroutine Pcgs_Solve

  !----------------------------------------------------------------------------
  !     Projected CGS Method: Fetch solution vector
  !----------------------------------------------------------------------------

  Subroutine Pcgs_Fetch(data, sol)

    Type(Pcgs_Data_Type), Intent(In) :: data
    Real(Kind=pk_wp), Dimension(data%nA+data%nrowB), Intent(InOut) :: sol

    Call DCOPY(data%nA, data%x, 1, sol, 1)
    Call DCOPY(data%nrowB, data%y, 1, sol(data%nA+1:), 1)
    Return

  End Subroutine Pcgs_Fetch

  !----------------------------------------------------------------------------
  !     Projected CGS Method: Finalize
  !----------------------------------------------------------------------------

  Subroutine Pcgs_Finalize(data)
    Implicit None
    Type(Pcgs_Data_Type), Intent(InOut) :: data
    Integer :: info

    If(Associated(data%xin))   Nullify(data%xin)
    If(Associated(data%xout))  Nullify(data%xout)

    If(Associated(data%velocity))  Nullify(data%velocity)
    If(Associated(data%pressure))  Nullify(data%pressure)

    ! Free allocated space
    If(Allocated(data%x))      Deallocate(data%x)
    If(Allocated(data%y))      Deallocate(data%y)
    If(Allocated(data%p))      Deallocate(data%p)
    If(Allocated(data%q))      Deallocate(data%q)
    If(Allocated(data%r))      Deallocate(data%r)
    If(Allocated(data%r0))     Deallocate(data%r0)
    If(Allocated(data%w))     Deallocate(data%w)
    If(Allocated(data%Aw))     Deallocate(data%Aw)
    If(Allocated(data%xfeas))  Deallocate(data%xfeas)

    Call FinalizeProjector(data%Proj, info)

    data%initialized = .False.

  End Subroutine Pcgs_Finalize

End Module DOPCGS
