Module DOPTFQMR
  !
  !  Given an augmented system with a (possibly) unsymmetric (1,1) block,
  !     [ A  Bt ]
  !     [ B  0  ],
  !  the Projected TFQMR method applies a Krylov iteration necessitating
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
  !  D. Orban, 2008
  !  $Id: ptfqmr.f90 8 2008-06-25 09:39:47Z dpo $
  !
  Use PRECISION
  Use PROJECTION_MA57

  Implicit None

  Type, Public :: Ptfqmr_Data_Type
     Character(Len=15) :: name = 'PTFQMR-PROJ'
     Logical :: initialized, verbose
     Integer :: nA, nrowB, nnzA
     Integer :: nMatvecMax
     Real(Kind = pk_wp) :: atol, rtol
     Real(Kind = pk_wp), Dimension(:), Allocatable :: xfeas, p
     Real(Kind = pk_wp), Dimension(:), Allocatable :: x, y, r, r0, w, v, d, yp
     Real(Kind = pk_wp), Dimension(:), Allocatable :: Py, Pw, s
     Real(Kind = pk_wp) :: tau, theta, eta, rho, alpha, c, beta, relax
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
     Real(Kind = pk_wp) :: rhop, stopTol, proj_w
     Real(Kind = pk_wp) :: residNorm, resid0Norm
     Real(Kind = pk_wp) :: DNRM2, DDOT, scale_factor, max_res, feasRes
     !
     !   Data for logging
     !
     Logical :: logging
     Integer :: fout
     Character(Len = 12) :: fname
  End Type Ptfqmr_Data_Type

  Contains

  !----------------------------------------------------------------------------
  !     Projected TFQMR Method: Initialization
  !
  !     Argument   Type                Description                    Intent
  !     _______________________________________________________________________
  !     data       Ptfqmr_Data_Type    main data structure            Inout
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
  
  Subroutine Ptfqmr_Initialize(data, projMatrix, nA, nrowB, ierr)
    Implicit None
    Type(Ptfqmr_Data_Type), Intent(InOut) :: data
    Type(ZD11_type),        Intent(In)    :: projMatrix
    Integer,                  Intent(In)    :: nA, nrowB
    Integer,                  Intent(Out)   :: ierr

    ierr = 0

    ! Allocate working arrays
    data%nA = nA
    data%nrowB = nrowB
    Allocate(data%x( data%nA))
    Allocate(data%y( data%nA))
    Allocate(data%r( data%nA))
    Allocate(data%r0(data%nA))
    Allocate(data%w( data%nA))
    Allocate(data%v( data%nA))
    Allocate(data%d( data%nA))
    Allocate(data%Py(data%nA))
    Allocate(data%Pw(data%nA))
    Allocate(data%s( data%nA))
    Allocate(data%xfeas(data%nA))
    Allocate(data%p(data%nrowB))   ! "Lagrange multipliers / pressure"

    ! Set up projection matrix
    Call InitializeProjector(data%Proj, projMatrix, nA, nrowB, ierr)
    If(ierr /= 0) Return
    Call FactorizeProjector(data%Proj, ierr)
    If(ierr /= 0) Return

    Nullify(data%xin) ; Nullify(data%xout)
    Nullify(data%velocity) ; Nullify(data%pressure)
    data%verbose = .True.

    ! Initialize constants
    data%tau   = zero
    data%theta = zero
    data%eta   = zero
    data%rho   = zero
    data%alpha = zero
    data%c     = zero
    data%beta  = zero
    data%relax = one      ! Factor by which to relax stopping criterion for tau
    data%stdout = stdout
    data%stderr = stderr
    data%nMatvec = 0
    data%nMatvecMax = 6*data%nA
    data%atol = ten**(-8)
    data%rtol = ten**(-6)
    data%residNorm = zero
    data%resid0Norm = zero
    data%initialized = .True.

    ! Logging
    data%logging = .False.
    data%fout = 61
    data%fname = 'ptfqmr.log'

  End Subroutine Ptfqmr_Initialize

  !----------------------------------------------------------------------------
  !     Projected TFQMR Method: Main iteration
  !
  !     Solve the augmented system
  !
  !     [ A  Bt ] [ x ]   [ b ]
  !     [ B  0  ] [ p ] = [ d ]
  !
  !     where A is not symmetric, using a projected variant of the
  !     TFQMR iterative method.
  !
  !     Argument   Type                Description                    Intent
  !     _______________________________________________________________________
  !     data       Ptfqmr_Data_Type    main data structure            Inout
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
  !           10     data was not properly initialized by Ptfqmr_Initialize()
  !
  !----------------------------------------------------------------------------

  Subroutine Ptfqmr_Solve(data, rhs, status, ierr)
    Implicit None
    !
    ! Input arguments
    !
    Type(Ptfqmr_Data_Type), Intent(InOut), Target :: data
    Real(Kind = pk_wp), Dimension(data%Proj%Matrix%n), Intent(In) :: rhs
    Integer, Intent(InOut) :: status
    Integer, Intent(Out) :: ierr
    !
    ! Local variables
    !
    Real(Kind = pk_wp), Dimension(:), Allocatable, Target, Save :: res
    Real(Kind = pk_wp) :: sigma
    Integer :: iter
    Logical :: finished
    Character(Len = 10) :: reason
    Real(Kind = pk_wp) :: DNRM2, DDOT, theta2
    External DNRM2, DDOT
    !
    ! Branch to different parts of the code depending on status
    !
    ierr = 0
    !Write(6,*) 'Entering Ptfqmr_Solve() with status = ', status
    If(status == 1) Goto 100     ! First call
    If(status == 2) Goto 200     ! Matvec
    If(status == 3) Goto 300     ! Matvec
    If(status == 4) Goto 400     ! Matvec
    If(status == 5) Goto 500     ! Matvec
    If(status == 6) Goto 600     ! Matvec

100 Continue
    !
    ! Check that work space was allocated
    !
    If(.Not. data%initialized) Then
       Write(6,'(A)') 'Ptfqmr_Solve:: Please call Ptfqmr_Initialize first'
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
    data%right(1:data%nA) = zero
    Call DCOPY(data%nrowB, rhs(data%nA+1 :), 1, data%right(data%nA+1 :), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1 : data%nA), 1, data%xfeas(1 : data%nA), 1)
    !
    ! Check accuracy of feasibility
    !
    Allocate(res(data%Proj%Matrix%n), Stat = ierr)
    If(ierr /= 0) Then
       Write(data%stderr,995) 'res', data%Proj%Matrix%n ; Return
    Endif

    Call Proj_matvec(data%Proj, data%right, res)
    Call DAXPY(data%nrowB, -one, rhs(data%nA+1 :), 1, res(data%nA+1 :), 1)
    data%scale_factor = DNRM2(data%nA, data%xfeas, 1) + &
         DNRM2(data%nrowB, rhs(data%nA+1 :), 1)
    data%max_res = Max(1.0D-6 * data%scale_factor, data%atol)
    data%feasRes = DNRM2(data%Proj%Matrix%n, res, 1)
!     If(data%feasRes > data%max_res) Then
!        Write(data%stdout,'(A)') 'Large feasibility residual...'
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
    iter = 0    ! Required to compute relaxed stopping test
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
    ! Fixed vector r0 = Proj(r).
    !
    data%right(data%nA+1 :) = zero
    Call DCOPY(data%nA, data%r(1 : data%nA), 1, data%right(1 : data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1 : data%nA), 1, data%r0(1 : data%nA), 1)
    !
    ! Retrieve second component multiplied by Bt. Here we save a matvec since
    !  Bt v = r - P(r)
    !
    Call DCOPY(data%nA, data%r, 1, data%Btv, 1)
    Call DAXPY(data%nA, -one, data%r0, 1, data%Btv, 1)
    !
    ! We include a label at this point to allow ourselves to restart here
    ! with a different vector r0 when a breakdown occurs in the iteration.
    !
1   Continue
    Call DCOPY(data%nA, data%r, 1, data%y, 1)
    Call DCOPY(data%nA, data%r, 1, data%w, 1)
    !
    ! Compute the projection of y and store in Py
    !
    data%right(data%nA :) = zero
    Call DCOPY(data%nA, data%y, 1, data%right(1 : data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1 : data%nA), 1, data%Py, 1)
    !
    ! Compute s = A Py
    !
    ! Request matrix-vector product with Py
    If(Associated(data%xin))  Nullify(data%xin)
    If(Associated(data%xout)) Nullify(data%xout)
    data%xin => data%Py ; data%xout => data%s
    status = 3 ; Return

300 Continue
    data%nMatvec = data%nMatvec + 1
    Call DCOPY(data%nA, data%s, 1, data%v, 1)
    data%d = zero
    ! theta = 0 and eta = 0 were already initialized in Ptfqmr_Initialize()
    data%rho = DDOT(data%nA, data%r0, 1, data%r, 1)
    data%tau = Sqrt(data%rho)
    data%residNorm = data%tau
    data%resid0Norm = data%residNorm
    data%stopTol = data%atol + data%rtol * data%resid0Norm
    finished = (data%residNorm <= data%stopTol)
    !
    ! Write header
    !
    If(data%verbose) Then
       Write(data%stdout, '(A7,5(2X,A9))') &
            'Matvec', 'Residual', 'tau', 'P(w)', 'alpha', 'rho'
    End If
    If(data%logging) Then
       Write(data%fout, '(A7,5(2X,A9))') &
            '#Matvec', 'Residual', 'tau', 'P(w)', 'alpha', 'rho'
    End If
    !
    ! Main loop
    !
    !Do While(.Not. finished)
10  Continue
    iter = iter + 1
    !
    ! 1. Compute alpha
    !
    sigma = DDOT(data%nA, data%r0, 1, data%v, 1)
    If(sigma == zero) Then
       finished = .True.
       ierr = -3
       reason = 'breakdown'
       Goto 20
    Endif
    data%alpha = data%rho / sigma
    !
    ! 2. Perform inner loop: First Round
    !
    ! w = w - alpha * s
    Call DAXPY(data%nA, -data%alpha, data%s, 1, data%w, 1)
    !
    !    2.1. Compute the projection of w ; right = [w - Btv, 0]
    !
    data%right(data%nA+1 :) = zero
    Call DCOPY(data%nA, data%w, 1, data%right(1: data%nA), 1)
    Call DAXPY(data%nA, -one, data%Btv, 1, data%right(1: data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1: data%nA), 1, data%Pw, 1)
    ! Btv = w - Pw
    Call DCOPY(data%nA, data%w, 1, data%Btv, 1)
    Call DAXPY(data%nA, -one, data%Pw, 1, data%Btv, 1)
    data%proj_w = Sqrt(DDOT(data%nA, data%w, 1, data%Pw, 1))  ! Assumes G = I
    If(data%alpha == zero) Then
       finished = .True.
       ierr = -1
       reason = 'breakdown'
       Goto 20 ! Breakdown!
    Endif
    !
    !    2.2. Update d before updating the constants
    !
    ! d = Py + (theta^2 * eta/alpha) * d
    theta2 = data%theta * data%theta
    Call DSCAL(data%nA, theta2 * data%eta / data%alpha, data%d, 1)
    Call DAXPY(data%nA, one, data%Py, 1, data%d, 1)
    data%theta = data%proj_w / data%tau
    theta2 = data%theta * data%theta
    data%c = 1/Sqrt(1 + theta2)
    data%tau = data%proj_w * data%c
    data%eta = data%c * data%c * data%alpha
    !
    !    2.3 Update x
    !
    ! x = x + eta * d
    Call DAXPY(data%nA, data%eta, data%d, 1, data%x, 1)
    !
    !    2.4 Check for termination (relaxed criterion for now)
    !
    data%residNorm = Sqrt(two*iter) * data%tau
    If(data%verbose) Then
       Write(data%stdout, '(I7,5(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%tau, data%alpha, data%rho
    End If
    If(data%logging) Then
       Write(data%fout, '(I7,5(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%tau, data%alpha, data%rho
    End If
    If( (data%residNorm <= data%relax * data%stopTol) .Or. &
                                !(proj_w <= data%relax * stopTol)         .Or. &
         (data%nMatvec > data%nMatvecMax)) Then
       finished = .True.
       reason = 'r small'
       If(data%nMatvec > data%nMatvecMax) Then
          ierr = 1
          reason = 'matvec'
       Endif
       Goto 20
    Endif
    !
    ! 3. Update y for second round
    !
    ! y = y - alpha * v
    Call DAXPY(data%nA, -data%alpha, data%v, 1, data%y, 1)
    !
    !    3.1. Compute the projection of y ; right = [y - Btv, 0]
    !
    data%right(data%nA+1 :) = zero
    Call DCOPY(data%nA, data%y, 1, data%right(1: data%nA), 1)
    Call DAXPY(data%nA, -one, data%Btv, 1, data%right(1: data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1: data%nA), 1, data%Py, 1)
    Call DCOPY(data%nA, data%y, 1, data%Btv, 1)
    Call DAXPY(data%nA, -one, data%Py, 1, data%Btv, 1)
    !
    !    3.2. Compute s = A Py
    !
    !         Request matrix-vector product with Py
    data%xin => data%Py(1:data%nA) ; data%xout => data%s(1:data%nA)
    status = 4 ; Return

400 Continue
    data%nMatvec = data%nMatvec + 1
    !
    ! 4. Perform inner loop: Second Round
    !
    ! w = w - alpha * s
    Call DAXPY(data%nA, -data%alpha, data%s, 1, data%w, 1)
    !
    !    4.1. Compute the projection of w ; right = [w - Btv, 0]
    !
    data%right(data%nA+1 :) = zero
    Call DCOPY(data%nA, data%w, 1, data%right(1: data%nA), 1)
    Call DAXPY(data%nA, -one, data%Btv, 1, data%right(1: data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1: data%nA), 1, data%Pw, 1)
    Call DCOPY(data%nA, data%w, 1, data%Btv, 1)
    Call DAXPY(data%nA, -one, data%Pw, 1, data%Btv, 1)
    data%proj_w = Sqrt(DDOT(data%nA, data%w, 1, data%Pw, 1))
    !
    !    4.2. Update d before updating the constants
    !
    ! d = Py + (theta^2 * eta/alpha) * d
    theta2 = data%theta * data%theta
    Call DSCAL(data%nA, theta2 * data%eta / data%alpha, data%d, 1)
    Call DAXPY(data%nA, one, data%Py, 1, data%d, 1)
    data%theta = data%proj_w / data%tau
    theta2 = data%theta * data%theta
    data%c = 1/Sqrt(1 + theta2)
    data%tau = data%proj_w * data%c
    data%eta = data%c * data%c * data%alpha
    !
    !    4.3 Update x
    !
    ! x = x + eta * d
    Call DAXPY(data%nA, data%eta, data%d, 1, data%x, 1)
    !
    !    4.4 Check for termination (relaxed criterion for now)
    !
    data%residNorm = Sqrt(two*iter + 1) * data%tau
    If(data%verbose) Then
       Write(data%stdout, '(I7,5(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%tau, data%proj_w,    &
            data%alpha, data%rho
    End If
    If(data%logging) Then
       Write(data%fout, '(I7,5(2X,D9.2))') &
            data%nMatvec, data%residNorm, data%tau, data%proj_w,    &
            data%alpha, data%rho
    End If
    If( (data%residNorm <= data%relax * data%stopTol) .Or. &
         !(proj_w <= data%relax * stopTol)         .Or. &
         (data%nMatvec > data%nMatvecMax)) Then
       finished = .True.
       reason = 'r small'
       If(data%nMatvec > data%nMatvecMax) Then
          ierr = 1
          reason = 'matvec'
       Endif
       Goto 20
    Endif
    If(data%rho == zero) Then
       finished = .True.
       ierr = -2
       reason = 'breakdown'
       Goto 20
    Endif
    !
    ! 5. Update rho, beta
    !
    data%rhop = DDOT(data%nA, data%r0, 1, data%w, 1)
    data%beta = data%rhop / data%rho
    data%rho = data%rhop
    !
    ! 6. Partial update of v (to avoid storing two vectors s1 and s2)
    !
    ! v = beta * (s + beta * v)
    Call DSCAL(data%nA, data%beta * data%beta, data%v, 1)
    Call DAXPY(data%nA, data%beta, data%s, 1, data%v, 1)
    !
    ! 7. Update y and compute its projection ; right = [y - Btv, 0]
    !
    ! y = w + beta * y
    Call DSCAL(data%nA, data%beta, data%y, 1)
    Call DAXPY(data%nA, one, data%w, 1, data%y, 1)
    data%right(data%nA+1 :) = zero
    Call DCOPY(data%nA, data%y, 1, data%right(1 : data%nA), 1)
    Call DAXPY(data%nA, -one, data%Btv, 1, data%right(1 : data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nA, data%right(1: data%nA), 1, data%Py, 1)
    Call DCOPY(data%nA, data%y, 1, data%Btv, 1)
    Call DAXPY(data%nA, -one, data%Py, 1, data%Btv, 1)
    !
    ! 8. Compute s = A Py
    !
    !    Request matrix-vector product with Py
    data%xin => data%Py(1:data%nA) ; data%xout => data%s(1:data%nA)
    status = 5 ; Return

500 Continue
    data%nMatvec = data%nMatvec + 1
    !
    ! 9. Complete update of v
    !
    ! v = s + v
    Call DAXPY(data%nA, one, data%s, 1, data%v, 1)
    If(data%nMatvec > data%nMatvecMax) Then
       ierr = 1
       finished = .True.
       reason = 'matvec'
    End If
    !
    ! Move on to next iteration
    !
    Goto 10
    !End Do
20  Continue
    !
    ! End of main loop: Display final message
    !
    If(data%verbose) &
         Write(data%stdout, '(A,A)') 'Reason for termination: ', reason
    If(data%logging) &
         Write(data%fout, '(A,A)') '#Reason for termination: ', reason
    !
    ! Move to feasible set
    !
    ! x = x + xfeas
    Call DAXPY(data%nA, one, data%xfeas, 1, data%x, 1)
    !
    ! Recover second segment of solution, y, from the system
    !
    !  [ G  Bt ] [ w ]   [b - Ax]
    !  [ B  0  ] [ p ] = [  0   ]
    !
    ! Request matrix-vector product with x
    data%xin => data%x(1:data%nA) ; data%xout => data%right(1 : data%nA)
    status = 6 ; Return

600 Continue
    data%nMatvec = data%nMatvec + 1
    data%right(data%nA+1 :) = zero
    Call DAXPY(data%nA, -one, rhs(1 : data%nA), 1, data%right(1 : data%nA), 1)
    Call DSCAL(data%nA, -one, data%right(1 : data%nA), 1)
    Call ProjectVector(data%Proj, data%right, ierr)
    If(ierr /= 0) Return
    Call DCOPY(data%nrowB, data%right(data%nA+1 :), 1, data%p, 1)

    If(Associated(data%velocity))  Nullify(data%velocity)
    If(Associated(data%pressure))  Nullify(data%pressure)
    data%velocity => data%x(1:data%nA)
    data%pressure => data%p(1:data%nrowB)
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
995 Format(/, 'Ptfqmr_Solve:: Error allocating ', A15, '(', I5, ')')
  End Subroutine Ptfqmr_Solve

  !----------------------------------------------------------------------------
  !     Projected TFQMR Method: Fetch solution vector
  !----------------------------------------------------------------------------

  Subroutine Ptfqmr_Fetch(data, sol)

    Type(Ptfqmr_Data_Type), Intent(In) :: data
    Real(Kind=pk_wp), Dimension(data%nA+data%nrowB), Intent(InOut) :: sol

    Call DCOPY(data%nA, data%x, 1, sol, 1)
    Call DCOPY(data%nrowB, data%p, 1, sol(data%nA+1:), 1)
    Return

  End Subroutine Ptfqmr_Fetch

  !----------------------------------------------------------------------------
  !     Projected TFQMR Method: Finalize
  !----------------------------------------------------------------------------

  Subroutine Ptfqmr_Finalize(data)

    Type(Ptfqmr_Data_Type), Intent(InOut) :: data
    Integer :: info

    If(Associated(data%xin))   Nullify(data%xin)
    If(Associated(data%xout))  Nullify(data%xout)

    If(Associated(data%velocity))  Nullify(data%velocity)
    If(Associated(data%pressure))  Nullify(data%pressure)

    ! Free allocated space
    If(Allocated(data%x))     Deallocate(data%x )
    If(Allocated(data%y))     Deallocate(data%y )
    If(Allocated(data%r))     Deallocate(data%r )
    If(Allocated(data%r0))    Deallocate(data%r0)
    If(Allocated(data%w))     Deallocate(data%w )
    If(Allocated(data%v))     Deallocate(data%v )
    If(Allocated(data%d))     Deallocate(data%d )
    If(Allocated(data%Py))    Deallocate(data%Py)
    If(Allocated(data%Pw))    Deallocate(data%Pw)
    If(Allocated(data%s))     Deallocate(data%s )
    If(Allocated(data%xfeas)) Deallocate(data%xfeas)
    If(Allocated(data%p))     Deallocate(data%p)

    Call FinalizeProjector(data%Proj, info)

    data%initialized = .False.

  End Subroutine Ptfqmr_Finalize

End Module DOPTFQMR
