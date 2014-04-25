      module NS3DViscoelasticMod
      use BlasAddonsMod
      use ElementMod     
      use ErrorMod
      use NodalInterpolationMod
      use ServiceFunctionMod

      implicit none 
      contains
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NSViscoelasticModelCheck
     &  (
     &  ModelType, eta, etaV, epsV, lambdaV, alphaV, correction, err
     &  )
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: ModelType
      double precision, dimension(2), intent(inout)   :: eta
      double precision, dimension(2), intent(inout)   :: etaV
      double precision, dimension(2), intent(inout)   :: lambdaV
      double precision, dimension(2), intent(inout)   :: epsV
      double precision, dimension(2), intent(inout)   :: alphaV
      logical, intent(inout)                          :: correction
      integer, intent(out)                            :: err

! VARIABLE
      logical                                         :: flag

      correction = .false.
      flag       = .false.

! ACQUISITION ET VERIFICATION DES PARAMETRES DU MODELE
      select case(trim(ModelType))
      case('MAXWELL')
         if(etaV(1)< 0.0d0)    flag = .true.
         if(etaV(2)< 0.0d0)    flag = .true.
         if(lambdaV(1)< 0.0d0) flag = .true.
         if(lambdaV(2)< 0.0d0) flag = .true.
         if(alphaV(1)< 0.0d0)  flag = .true.
         if(alphaV(2)< 0.0d0)  flag = .true.

         if(epsV(1) /= 0.0d0)then
          epsV(1) = 0.0d0
          correction = .true.
         endif
         if(epsV(2) /= 0.0d0)then
          epsV(2) = 0.0d0
          correction = .true.
         endif
         if(eta(1) /= 0.0d0)then
          eta(1)  = 0.0d0
          correction = .true.
         endif
         if(eta(2) /= 0.0d0)then
          eta(2)  = 0.0d0
          correction = .true.
         endif
         if(alphaV(1) /= 0.0d0)then
          alphaV(1)  = 0.0d0
          correction = .true.
         endif
         if(alphaV(2) /= 0.0d0)then
          alphaV(2)  = 0.0d0
          correction = .true.
         endif

      case('OLDROYD-B')
         if(etaV(1)< 0.0d0)    flag = .true.
         if(etaV(2)< 0.0d0)    flag = .true.
         if(lambdaV(1)< 0.0d0) flag = .true.
         if(lambdaV(2)< 0.0d0) flag = .true.
         if(alphaV(1)< 0.0d0)  flag = .true.
         if(alphaV(2)< 0.0d0)  flag = .true.

         if(epsV(1) /= 0.0d0)then
          epsV(1) = 0.0d0
          correction = .true.
         endif
         if(epsV(2) /= 0.0d0)then
          epsV(2) = 0.0d0
          correction = .true.
         endif
         if(alphaV(1) /= 0.0d0)then
          alphaV(1)  = 0.0d0
          correction = .true.
         endif
         if(alphaV(2) /= 0.0d0)then
          alphaV(2)  = 0.0d0
          correction = .true.
         endif

      case('PHAN-THIEN-TANNER')
         if(etaV(1)< 0.0d0)    flag = .true.
         if(etaV(2)< 0.0d0)    flag = .true.
         if(epsV(1) < 0.0d0)   flag = .true.
         if(epsV(2) < 0.0d0)   flag = .true.
         if(lambdaV(1)< 0.0d0) flag = .true.
         if(lambdaV(2)< 0.0d0) flag = .true.
         if(alphaV(1)< 0.0d0)  flag = .true.
         if(alphaV(2)< 0.0d0)  flag = .true.

         if(alphaV(1) /= 0.0d0)then
          alphaV(1)  = 0.0d0
          correction = .true.
         endif
         if(alphaV(2) /= 0.0d0)then
          alphaV(2)  = 0.0d0
          correction = .true.
         endif

      case('GEISEKUS')
         if(etaV(1)< 0.0d0)    flag = .true.
         if(etaV(2)< 0.0d0)    flag = .true.
         if(epsV(1) < 0.0d0)   flag = .true.
         if(epsV(2) < 0.0d0)   flag = .true.
         if(lambdaV(1)< 0.0d0) flag = .true.
         if(lambdaV(2)< 0.0d0) flag = .true.
         if(alphaV(1)< 0.0d0)  flag = .true.
         if(alphaV(2)< 0.0d0)  flag = .true.

         if(epsV(1) /= 0.0d0)then
          epsV(1) = 0.0d0
          correction = .true.
         endif
         if(epsV(2) /= 0.0d0)then
          epsV(2) = 0.0d0
          correction = .true.
         endif

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'NSViscoelasticModel1')
      end select

      if(flag)then 
        err = INVALID_ARG_ERR()
        call WriteErrMessage(err, 'NSViscoelasticModel2')
      endif

      err = OK()

      return
      end subroutine NSViscoelasticModelCheck
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine L2Projection
     & (
     & nbQuad3D, weight3D, V, nbPhiW, PhiW3D, coeff, err
     & )
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                                 :: nbQuad3D
      double precision, dimension(:),intent(in)           :: weight3D
      double precision, dimension(:),intent(in)           :: V
      integer, intent(in)                                 :: nbPhiW
      double precision, dimension(:,:),intent(in)         :: PhiW3D
      double precision, dimension(:),intent(inout)        :: coeff
      integer, intent(out)                                :: err

! VARIABLE
      double precision,dimension(:,:),pointer             :: projMat
      double precision,dimension(:),pointer               :: W1
      double precision,dimension(:), pointer              :: RHS
      integer                                             :: k
      integer                                             :: n

! ALLOCATION
      allocate(projMat(nbPhiW,nbPhiW), stat=err)
      if(err==0) allocate(W1(nbPhiW), stat=err)
      if(err==0) allocate(RHS(nbPhiW), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'L2Projection')
         return
      endif

! INITIALISATION
      do k = 1, nbPhiW
        call DZEROS(nbPhiW, projMat(1:nbPhiW,k))
      enddo
      call DZEROS(nbPhiW, coeff)
      call DZEROS(nbPhiW, RHS(1:nbPhiW))
! ON PROJETTE V SUR L'ESPACE DE W
! CONSTRUCTION DE Phi_iPhi_j
      do n = 1, nbPhiW
        call DZEROS(nbPhiW, W1(1:nbPhiW))
        do k = 1, nbQuad3D
          W1(1:nbPhiW) = W1(1:nbPhiW) + PhiW3D(n,k)*
     &        PhiW3D(1:nbPhiW,k)*weight3D(k)
          RHS(n) = RHS(n) + V(k)*PhiW3D(n,k)*weight3D(k)
        enddo

        projMat(1:nbPhiW, n) = W1(1:nbPhiW)
      enddo

! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE DROITE EST PLUS 
! PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
      do n = 1, nbPhiW
        if(abs(RHS(n)) < epsilon(1.0d0)) RHS(n) = 0.0d0
      enddo
! ATTENTION : ON NE CONSIDERE PAS LE JACOBIEN 3D PUIQUE ANALYTIQUEMENT
!             IL SE SIMPLIFIE

! RESOLUTION ET ACQUISITION DES COEFFICIENTS
      call DLUFACTORIZE(nbPhiW, projMat(1:nbPhiW,1:nbPhiW), err)
      call DLUSOLVE
     &     (
     &     nbPhiW,projMat(1:nbPhiW,1:nbPhiW),coeff(1:nbPhiW), 
     &     RHS(1:nbPhiW), err)

      if(associated(projMat)) deallocate(projMat)
      if(associated(W1))      deallocate(W1)
      if(associated(RHS))     deallocate(RHS)

      nullify(projMat)
      nullify(W1)
      nullify(RHS)

      err = OK()
      return
      end subroutine L2Projection
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function compute_ModelEC
     &           (
     &           model, eps, lambda, eta, alpha, W, err
     &           )
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                      :: model
      double precision, intent(in)                      :: eps
      double precision, intent(in)                      :: lambda
      double precision, intent(in)                      :: eta
      double precision, intent(in)                      :: alpha
      double precision, dimension(:,:), intent(in)      :: W
      integer, intent(out)                              :: err

! VARIABLE
      double precision                                  :: trace

! COMPUTE MODEL
      select case(trim(model))
      case('MAXWELL')
        compute_ModelEC = 1.0d0

      case('OLDROYD-B')
        compute_ModelEC = 1.0d0

      case('PHAN-THIEN-TANNER')
        trace = W(1,1) + W(2,2) + W(3,3)
        compute_ModelEC = 1.0d0 + (lambda*eps/eta)*trace

      case('GEISEKUS')
        compute_ModelEC = 1.0d0

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'NSViscoelasticModel1')
      end select

      err = OK()
      return
      end function compute_ModelEC
!======================================================================!
!                                                                      !
!======================================================================!
!       subroutine updateParameterVis
!      &           (
!      &           ED, PD, elNumbr, SOLSTAR, Fhat, Fhatk, nbPhiTij, 
!      &           nbQuad3D, nbQuad2D, FNI, FNI2D, lambdaVk1, epsVk1, 
!      &           etaVk1, alphaVk1, lambdaVk2, epsVk2, etaVk2, alphaVk2, 
!      &           lambdaVk1_2D, lambdaVk2_2D, err
!      &           )

! ! ARGUMENTS
!       type(ElementData), intent(in)                   :: ED
!       type(NSPhysicsData), intent(in)                 :: PD
!       integer, dimension(:), intent(in)               :: elNumbr
!       double precision, dimension(:), intent(in)      :: SOLSTAR
!       double precision, dimension(:), intent(in)      :: Fhat
!       double precision, dimension(:), intent(in)      :: Fhatk
!       integer, intent(in)                             :: nbPhiTij
!       integer, intent(in)                             :: nbQuad3D
!       integer, intent(in)                             :: nbQuad2D
!       type(NodalInterp), intent(inout)                :: FNI
!       type(NodalInterp), intent(inout)                :: FNI2D
!       double precision, dimension(:), intent(inout)   :: lambdaVk1
!       double precision, dimension(:), intent(inout)   :: epsVk1
!       double precision, dimension(:), intent(inout)   :: etaVk1
!       double precision, dimension(:), intent(inout)   :: alphaVk1 
!       double precision, dimension(:), intent(inout)   :: lambdaVk2
!       double precision, dimension(:), intent(inout)   :: epsVk2
!       double precision, dimension(:), intent(inout)   :: etaVk2 
!       double precision, dimension(:), intent(inout)   :: alphaVk2
!       double precision, dimension(:,:), intent(inout) :: lambdaVk1_2D
!       double precision, dimension(:), intent(inout)   :: lambdaVk2_2D
!       integer, intent(inout)                          :: err


!         call 
!      &   getElVarCoef(NSE%ED,'F',NSE%elNumbr,NSE%SOLSTAR,NSE%Fhat,err)
!          call InterpNI(NSE%FNI,NSE%FHat,NSE%FHatk,err)

! call NSVicosityElastic(NSE%PD, NSE%nbQuad3D, 1, NSE%etaVk1,err)
!          call NSVicosityElastic
!      &        (
!      &        NSE%PD, NSE%nbPhiTij, 1, NSE%etaVDDL1, err
!      &        )
!          call NSRelaxationTime(NSE%PD, NSE%nbQuad3D,1,NSE%lambdaVk1,err)
!          call NSRelaxationTime
!      &        (
!      &        NSE%PD, NSE%nbPhiTij, 1, NSE%lambdaVDDL1, err
!      &        )
!          call NSAdimParam(NSE%PD, NSE%nbQuad3D, 1, NSE%epsVk1, err)
!          call NSAdimParam
!      &        (
!      &        NSE%PD, NSE%nbPhiTij, 1, NSE%epsVDDL1, err
!      &        )

!      call NSVicosityElastic
!      &           (
!      &           NSE%PD, NSE%nbQuad3D, 2, NSE%etaVk2, err
!      &           )
!             call NSVicosityElastic
!      &        (
!      &        NSE%PD, NSE%nbPhiTij, 2, NSE%etaVDDL2, err
!      &        )
!             call NSRelaxationTime
!      &           (
!      &           NSE%PD, NSE%nbQuad3D, 2, NSE%lambdaVk2, err
!      &           )
!             call NSRelaxationTime
!      &        (
!      &        NSE%PD, NSE%nbPhiTij, 2, NSE%lambdaVDDL2, err
!      &        )
! !             call NSRelaxationTime
! !      &           (
! !      &           NSE%PD, NSE%nbQuad2D, 2, NSE%lambdaVk2_2D, err
! !      &           ) ! debug
!             call NSAdimParam
!      &           (
!      &           NSE%PD, NSE%nbQuad3D, 2, NSE%epsVk2, err
!      &           )
!             call NSAdimParam
!      &        (
!      &        NSE%PD, NSE%nbPhiTij, 2, NSE%epsVDDL2, err
!      &        )

! ! PRISE EN COMPTE DE LA PSEUDO-CONCENTRATION
!             call NSPseudoConcMerge
!      &           (
!      &           NSE%nbQuad3D, NSE%FHatk, NSE%etaVk1, NSE%etaVk2
!      &           )
!             call NSPseudoConcMerge
!      &           (
!      &           NSE%nbPhiTij, NSE%Fhat, NSE%etaVDDL1, NSE%etaVDDL2
!      &           )
!             call NSPseudoConcMerge
!      &           (
!      &           NSE%nbQuad3D, NSE%FHatk, NSE%lambdaVk1, NSE%lambdaVk2
!      &           )
!             call NSPseudoConcMerge
!      &           (
!      &           NSE%nbPhiTij, NSE%Fhat, NSE%lambdaVDDL1, NSE%lambdaVDDL2
!      &           )
!             call NSPseudoConcMerge
!      &           (
!      &           NSE%nbQuad3D, NSE%FHatk, NSE%epsVk1, NSE%epsVk2
!      &           ) 
!             call NSPseudoConcMerge
!      &           (
!      &           NSE%nbPhiTij, NSE%Fhat, NSE%epsVDDL1, NSE%epsVDDL2
!      &           )
!       end subroutine updateParameterVis
!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine computeC(W, eta, lambda, C, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)        :: W
      double precision, intent(in)                        :: eta
      double precision, intent(in)                        :: lambda
      double precision, dimension(:,:),intent(inout)      :: C
      integer, intent(out)                                :: err

! COMPUTE C
      C = (lambda/eta)*W
      C(1,1) = C(1,1) + 1.0d0
      C(2,2) = C(2,2) + 1.0d0
      C(3,3) = C(3,3) + 1.0d0

      err = OK()
      return
      end subroutine computeC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine computeS(R, Delta, S, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)        :: R 
      double precision, dimension(:),intent(in)           :: Delta
      double precision, dimension(:,:),intent(inout)      :: S
      integer, intent(out)                                :: err

! VARIABLE
      integer                                             :: i
      integer                                             :: j
      integer                                             :: k

! INITIALIZE S
      do i = 1, 3
        call DZEROS(3, S(i,1:3))
      enddo

! COMPUTE S = R*log(Delta)*R^t
      S(1,1) = R(1,1)*log(Delta(1))*R(1,1)+
     &         R(1,2)*log(Delta(2))*R(1,2)+
     &         R(1,3)*log(Delta(3))*R(1,3)
      S(1,2) = R(1,1)*log(Delta(1))*R(2,1)+
     &         R(1,2)*log(Delta(2))*R(2,2)+
     &         R(1,3)*log(Delta(3))*R(2,3)
      S(1,3) = R(1,1)*log(Delta(1))*R(3,1)+
     &         R(1,2)*log(Delta(2))*R(3,2)+
     &         R(1,3)*log(Delta(3))*R(3,3)
      S(2,1) = R(2,1)*log(Delta(1))*R(1,1)+
     &         R(2,2)*log(Delta(2))*R(1,2)+
     &         R(2,3)*log(Delta(3))*R(1,3)
      S(2,2) = R(2,1)*log(Delta(1))*R(2,1)+
     &         R(2,2)*log(Delta(2))*R(2,2)+
     &         R(2,3)*log(Delta(3))*R(2,3)
      S(2,3) = R(2,1)*log(Delta(1))*R(3,1)+
     &         R(2,2)*log(Delta(2))*R(3,2)+
     &         R(2,3)*log(Delta(3))*R(3,3)
      S(3,1) = R(3,1)*log(Delta(1))*R(1,1)+
     &         R(3,2)*log(Delta(2))*R(1,2)+
     &         R(3,3)*log(Delta(3))*R(1,3)
      S(3,2) = R(3,1)*log(Delta(1))*R(2,1)+
     &         R(3,2)*log(Delta(2))*R(2,2)+
     &         R(3,3)*log(Delta(3))*R(2,3)
      S(3,3) = R(3,1)*log(Delta(1))*R(3,1)+
     &         R(3,2)*log(Delta(2))*R(3,2)+
     &         R(3,3)*log(Delta(3))*R(3,3)

      err = OK()
      return
      end subroutine computeS
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine compute_DeltaDiff_InvDelta
     &           (
     &            Result, RGammaURt, R, Delta, eps, lambda, alpha, err
     &           )
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(inout)       :: Result
      double precision, dimension(:,:), intent(inout)     :: RGammaURt
      double precision, dimension(:,:), intent(in)        :: R 
      double precision, dimension(:),intent(in)           :: Delta
      double precision, intent(in)                        :: eps
      double precision, intent(in)                        :: lambda
      double precision, intent(in)                        :: alpha
      integer, intent(out)                                :: err

! VARIABLE
      integer                                             :: i
      integer                                             :: j
      integer                                             :: k
      integer                                             :: l
      integer                                             :: n
      integer                                             :: a
      double precision, dimension(3)                      :: f
      double precision, dimension(3,3)                    :: M

! ATTENTION : - BIEN QUE RESULT SOIT UN VECTEUR PAR DDL, IL FAUT LE 
!               CONSIDERER COMME UNE MATRICE DIAGONALE

! ON FIXE a = 0, CAR ON VEUT LA VERSION UPPER CONVECTED (A VERIFIER...)
      a = 0.0d0

! COMPUTE DELTA'*DELTA^-1
      call compute_Model
     &       (
     &        f, Delta(1:3), 'MAXWELL', eps, lambda, 
     &        alpha, err
     &       )

      do j = 1, 3
          Result(j) = 
     &               2.0d0*RGammaURt(j,j) + f(j)/Delta(j)
      enddo

      err = OK()
      return
      end subroutine compute_DeltaDiff_InvDelta
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine compute_OmegaLog_LogOmega
     &           (
     &            Result, RGammaURt, Delta, err
     &           )
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:,:),intent(inout)    :: Result
      double precision, dimension(:,:), intent(in)      :: RGammaURt
      double precision, dimension(:),intent(in)         :: Delta
      integer, intent(out)                              :: err

! VARIABLE
      integer                                             :: i
      integer                                             :: j
      integer                                             :: n
      integer                                             :: a
      double precision, parameter                         :: tol =1.0d-8

      a = 0.0d0

! INITIALIZE S
      do j = 1, 3
        call DZEROS(3, Result(1:3,j))
      enddo
        
      do i = 1, 3
        do j = 1, 3

          if(i/=j)then

            if(abs(Delta(i)-Delta(j))>tol)then
! 
                Result(i,j) = 
     &    ((log(Delta(j))-log(Delta(i)))/(Delta(j)-Delta(i)))*
     &    ( 
     &     (Delta(i)*RGammaURt(j,i)+Delta(j)*RGammaURt(i,j))  
     &    )

              else

                Result(i,j) =  (RGammaURt(i,j)+RGammaURt(j,i))

              endif

          else
              Result(i,j) = 0.0d0
          endif

        enddo
      enddo

      err = OK()
      return
      end subroutine compute_OmegaLog_LogOmega
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine computeRPR(Delta, OmeLog, R, err)
! ARGUMENT(S)
      double precision, dimension(:),intent(in)           :: Delta
      double precision, dimension(:,:),intent(inout)      :: OmeLog
      double precision, dimension(:,:), intent(in)        :: R
      integer, intent(out)                                :: err

! VARIABLES
      integer                                             :: i 
      integer                                             :: j
      integer                                             :: k
      integer                                             :: l
      integer                                             :: n
      double precision, dimension(3,3)                    :: M

! CALCUL DE DELTA'*DELTA^-1 + OMEGA_TILD*LOG(DELTA) + LOG(DELTA)*OMEGA_TILD
      OmeLog(1,1) = Delta(1)
      OmeLog(2,2) = Delta(2)
      OmeLog(3,3) = Delta(3)
      M(1,1) = OmeLog(1,1)
      M(1,2) = OmeLog(1,2)
      M(1,3) = OmeLog(1,3)
      M(2,1) = OmeLog(2,1)
      M(2,2) = OmeLog(2,2)
      M(2,3) = OmeLog(2,3)
      M(3,1) = OmeLog(3,1)
      M(3,2) = OmeLog(3,2)
      M(3,3) = OmeLog(3,3)
  
! CALCUL DE L1 = R*OmegaLog*R^t
      call computeRMRt(OmeLog, R, M, err)

      err = OK()
      return
      end subroutine computeRPR
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine computeTij(R, Delta, T, eta, lambda, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)        :: R 
      double precision, dimension(:),intent(in)           :: Delta
      double precision, dimension(:,:),intent(inout)      :: T
      double precision, intent(in)                        :: eta
      double precision, intent(in)                        :: lambda
      integer, intent(out)                                :: err

! VARIABLE
      integer                                             :: i
      integer                                             :: j
      integer                                             :: k

! INITIALIZE S
      do i = 1, 3
        call DZEROS(3, T(i,1:3))
      enddo
     
! COMPUTE T = R*exp(Delta)*R^t
      T(1,1) = R(1,1)*exp(Delta(1))*R(1,1)+
     &         R(1,2)*exp(Delta(2))*R(1,2)+
     &         R(1,3)*exp(Delta(3))*R(1,3) - 1.0d0
      T(1,2) = R(1,1)*exp(Delta(1))*R(2,1)+
     &         R(1,2)*exp(Delta(2))*R(2,2)+
     &         R(1,3)*exp(Delta(3))*R(2,3)
      T(1,3) = R(1,1)*exp(Delta(1))*R(3,1)+
     &         R(1,2)*exp(Delta(2))*R(3,2)+
     &         R(1,3)*exp(Delta(3))*R(3,3)
      T(2,1) = R(2,1)*exp(Delta(1))*R(1,1)+
     &         R(2,2)*exp(Delta(2))*R(1,2)+
     &         R(2,3)*exp(Delta(3))*R(1,3)
      T(2,2) = R(2,1)*exp(Delta(1))*R(2,1)+
     &         R(2,2)*exp(Delta(2))*R(2,2)+
     &         R(2,3)*exp(Delta(3))*R(2,3) - 1.0d0
      T(2,3) = R(2,1)*exp(Delta(1))*R(3,1)+
     &         R(2,2)*exp(Delta(2))*R(3,2)+
     &         R(2,3)*exp(Delta(3))*R(3,3)
      T(3,1) = R(3,1)*exp(Delta(1))*R(1,1)+
     &         R(3,2)*exp(Delta(2))*R(1,2)+
     &         R(3,3)*exp(Delta(3))*R(1,3)
      T(3,2) = R(3,1)*exp(Delta(1))*R(2,1)+
     &         R(3,2)*exp(Delta(2))*R(2,2)+
     &         R(3,3)*exp(Delta(3))*R(2,3)
      T(3,3) = R(3,1)*exp(Delta(1))*R(3,1)+
     &         R(3,2)*exp(Delta(2))*R(3,2)+
     &         R(3,3)*exp(Delta(3))*R(3,3) - 1.0d0

! APPLICATION DES PARAMETRES
      T = (eta/lambda)*T 

      err = OK()
      return
      end subroutine computeTij
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine compute_Model(f, Delta, model, eps, lambda, alpha, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(inout)     :: f
      double precision, dimension(:), intent(in)        :: Delta
      character(len=*), intent(in)                      :: model
      double precision, intent(in)                      :: eps
      double precision, intent(in)                      :: lambda
      double precision, intent(in)                      :: alpha
      integer, intent(out)                              :: err

! VARIABLE
      double precision                                  :: trace

! COMPUTE MODEL
      select case(trim(model))
      case('MAXWELL')
        f(1) = -(Delta(1) - 1.0d0)/lambda
        f(2) = -(Delta(2) - 1.0d0)/lambda
        f(3) = -(Delta(3) - 1.0d0)/lambda

      case('OLDROYD-B')
        f(1) = -(Delta(1) - 1.0d0)/lambda
        f(2) = -(Delta(2) - 1.0d0)/lambda
        f(3) = -(Delta(3) - 1.0d0)/lambda
      case('PHAN-THIEN-TANNER')
        trace = Delta(1) + Delta(2) + Delta(3)
        f(1) = -( 1.0d0 + eps*(trace-3.0d0)/lambda )*(Delta(1) - 1.0d0)
        f(2) = -( 1.0d0 + eps*(trace-3.0d0)/lambda )*(Delta(2) - 1.0d0)
        f(3) = -( 1.0d0 + eps*(trace-3.0d0)/lambda )*(Delta(2) - 1.0d0)

!         f(1) = -( exp(eps*(trace-3.0d0))/lambda )*(Delta(1) - 1.0d0)
!         f(2) = -( exp(eps*(trace-3.0d0))/lambda )*(Delta(2) - 1.0d0)
!         f(3) = -( exp(eps*(trace-3.0d0))/lambda )*(Delta(2) - 1.0d0)

      case('GIESEKUS')
        f(1) = 
     &     -( (1.0d0+alpha*(Delta(1)-1.0d0))/lambda )*(Delta(1) - 1.0d0)
        f(2) = 
     &     -( (1.0d0+alpha*(Delta(2)-1.0d0))/lambda )*(Delta(2) - 1.0d0)
        f(3) = 
     &     -( (1.0d0+alpha*(Delta(3)-1.0d0))/lambda )*(Delta(3) - 1.0d0)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'NSViscoelasticModel1')
      end select

      err = OK()
      return
      end subroutine compute_Model
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine computeRtMR(Result, R, M, err)
! ARGUMENT(S)
      double precision, dimension(:,:), intent(inout)   :: Result
      double precision, dimension(:,:), intent(in)      :: R
      double precision, dimension(:,:), intent(in)      :: M
      integer, intent(out)                              :: err

! VARIABLE
      integer                                             :: i
      integer                                             :: j
      integer                                             :: n
      double precision, dimension(3,3)                    :: WM

! CALCUL DE Result = R^t*M*R
        do j = 1, 3
          call DZEROS(3, WM(1:3,j))
        enddo

        WM(1,1) = R(1,1)*M(1,1)+R(2,1)*M(2,1)+
     &            R(3,1)*M(3,1)
        WM(1,2) = R(1,1)*M(1,2)+R(2,1)*M(2,2)+
     &            R(3,1)*M(3,2)
        WM(1,3) = R(1,1)*M(1,3)+R(2,1)*M(2,3)+
     &            R(3,1)*M(3,3)
        WM(2,1) = R(1,2)*M(1,1)+R(2,2)*M(2,1)+
     &            R(3,2)*M(3,1)
        WM(2,2) = R(1,2)*M(1,2)+R(2,2)*M(2,2)+
     &            R(3,2)*M(3,2)
        WM(2,3) = R(1,2)*M(1,3)+R(2,2)*M(2,3)+
     &            R(3,2)*M(3,3)
        WM(3,1) = R(1,3)*M(1,1)+R(2,3)*M(2,1)+
     &            R(3,3)*M(3,1)
        WM(3,2) = R(1,3)*M(1,2)+R(2,3)*M(2,2)+
     &            R(3,3)*M(3,2)
        WM(3,3) = R(1,3)*M(1,3)+R(2,3)*M(2,3)+
     &            R(3,3)*M(3,3)

        Result(1,1) = WM(1,1)*R(1,1) + WM(1,2)*R(2,1) + 
     &                  WM(1,3)*R(3,1)
        Result(1,2) = WM(1,1)*R(1,2) + WM(1,2)*R(2,2) + 
     &                  WM(1,3)*R(3,2)
        Result(1,3) = WM(1,1)*R(1,3) + WM(1,2)*R(2,3) + 
     &                  WM(1,3)*R(3,3)
        Result(2,1) = WM(2,1)*R(1,1) + WM(2,2)*R(2,1) + 
     &                  WM(2,3)*R(3,1)
        Result(2,2) = WM(2,1)*R(1,2) + WM(2,2)*R(2,2) + 
     &                  WM(2,3)*R(3,2)
        Result(2,3) = WM(2,1)*R(1,3) + WM(2,2)*R(2,3) + 
     &                  WM(2,3)*R(3,3)
        Result(3,1) = WM(3,1)*R(1,1) + WM(3,2)*R(2,1) + 
     &                  WM(3,3)*R(3,1)
        Result(3,2) = WM(3,1)*R(1,2) + WM(3,2)*R(2,2) + 
     &                  WM(3,3)*R(3,2)
        Result(3,3) = WM(3,1)*R(1,3) + WM(3,2)*R(2,3) + 
     &                  WM(3,3)*R(3,3)
!
      err = OK()
      end subroutine computeRtMR
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine computeRMRt(Result, R, M, err)
! ARGUMENT(S)
      double precision, dimension(:,:), intent(inout)     :: Result
      double precision, dimension(:,:), intent(in)        :: R ! efweewrew
      double precision, dimension(:,:), intent(in)        :: M !FASD
      integer, intent(out)                                :: err

! VARIABLE
      integer                                             :: i
      integer                                             :: j
      integer                                             :: n
      double precision, dimension(3,3)                    :: WM

! ! CALCUL DE Result = R*M*R^t
      do j = 1, 3
        call DZEROS(3, WM(1:3,j))
      enddo

      WM(1,1) = R(1,1)*M(1,1) + R(1,2)*M(2,1) + 
     &            R(1,3)*M(3,1)
      WM(1,2) = R(1,1)*M(1,2) + R(1,2)*M(2,2) + 
     &            R(1,3)*M(3,2)
      WM(1,3) = R(1,1)*M(1,3) + R(1,2)*M(2,3) + 
     &            R(1,3)*M(3,3)
      WM(2,1) = R(2,1)*M(1,1) + R(2,2)*M(2,1) + 
     &            R(2,3)*M(3,1)
      WM(2,2) = R(2,1)*M(1,2) + R(2,2)*M(2,2) + 
     &            R(2,3)*M(3,2)
      WM(2,3) = R(2,1)*M(1,3) + R(2,2)*M(2,3) + 
     &            R(2,3)*M(3,3)
      WM(3,1) = R(3,1)*M(1,1) + R(3,2)*M(2,1) + 
     &            R(3,3)*M(3,1)
      WM(3,2) = R(3,1)*M(1,2) + R(3,2)*M(2,2) + 
     &            R(3,3)*M(3,2)
      WM(3,3) = R(3,1)*M(1,3) + R(3,2)*M(2,3) + 
     &            R(3,3)*M(3,3)


      Result(1,1) = WM(1,1)*R(1,1)+WM(1,2)*R(1,2)+
     &                  WM(1,3)*R(1,3)
      Result(1,2) = WM(1,1)*R(2,1)+WM(1,2)*R(2,2)+
     &                  WM(1,3)*R(2,3)
      Result(1,3) = WM(1,1)*R(3,1)+WM(1,2)*R(3,2)+
     &                  WM(1,3)*R(3,3)
      Result(2,1) = WM(2,1)*R(1,1)+WM(2,2)*R(1,2)+
     &                  WM(2,3)*R(1,3)
      Result(2,2) = WM(2,1)*R(2,1)+WM(2,2)*R(2,2)+
     &                  WM(2,3)*R(2,3)
      Result(2,3) = WM(2,1)*R(3,1)+WM(2,2)*R(3,2)+
     &                  WM(2,3)*R(3,3)
      Result(3,1) = WM(3,1)*R(1,1)+WM(3,2)*R(1,2)+
     &                  WM(3,3)*R(1,3)
      Result(3,2) = WM(3,1)*R(2,1)+WM(3,2)*R(2,2)+
     &                  WM(3,3)*R(2,3)
      Result(3,3) = WM(3,1)*R(3,1)+WM(3,2)*R(3,2)+
     &                  WM(3,3)*R(3,3)

        
      err = OK()
      end subroutine computeRMRt
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine computeDiffS
     &           (
     &             D, Result, R, V, Grad, eps, lambda, alpha, err
     &           )
! ARGUMENT(S)
      integer, intent(in)                                 :: D
      double precision, dimension(:,:), intent(inout)     :: Result
      double precision, dimension(:,:), intent(in)        :: R
      double precision, dimension(:), intent(in)          :: V
      double precision, dimension(:,:), intent(in)        :: Grad
      double precision, intent(in)                        :: eps
      double precision, intent(in)                        :: lambda
      double precision, intent(in)                        :: alpha
      integer, intent(out)                                :: err

! VARIABLE
      integer                                            :: i
      integer                                            :: j
      integer                                            :: ii 
      integer                                            :: jj
      integer                                            :: n
      double precision, dimension(3)                     :: VP
      double precision, dimension(3,3)                   :: RtGradR
      double precision, parameter                        :: tol = 1.0d-8

! REFERENCE : KANE
      do i = 1 ,3 
        call DZEROS(3,Result(1:3,i))
        call DZEROS(3,RtGradR(1:3,i))
      enddo

      call computeRtMR(RtGradR, R, Grad, err)

      call compute_DeltaDiff_InvDelta
     &           (
     &            VP, RtGradR, R, V, eps, lambda, alpha, err
     &           )

      call compute_OmegaLog_LogOmega(Result, RtGradR, V, err)


      call computeRPR(VP, Result, R, err)


      err = OK()
      end subroutine computeDiffS
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine computeTij2Sij
     &           (
     &           NITij, e, nbDOF, DW, W, etaVDDL1, epsVDDL1,  
     &           lambdaVDDL1, alphaVDDL1, STemp, diffSTemp, nbQuad3D, 
     &           weight3D, PhiW3D, GradVk3D, err
     &           )
! ARGUMENTS
      type(NodalInterp), intent(in)                  :: NITij
      integer, intent(in)                            :: e
      integer, intent(in)                            :: nbDOF
      integer, intent(in)                            :: DW
      double precision, dimension(:,:,:), intent(in) :: W
      double precision, dimension(:), intent(in)     :: etaVDDL1
      double precision, dimension(:), intent(in)     :: epsVDDL1
      double precision, dimension(:), intent(in)     :: lambdaVDDL1
      double precision, dimension(:), intent(in)     :: alphaVDDL1
      double precision, dimension(:), intent(inout)  :: STemp
      double precision, dimension(:), intent(inout)  :: diffSTemp
      integer, intent(in)                            :: nbQuad3D
      double precision, dimension(:), intent(in)     :: weight3D
      double precision, dimension(:,:), intent(in)   :: PhiW3D
      double precision, dimension(:,:,:), intent(in) :: GradVk3D
      integer, intent(inout)                         :: err

! VARIABLES
      integer                                        :: i
      integer                                        :: j
      double precision, dimension(3,3)               :: M1
      double precision, dimension(10,10)             :: M2
      double precision, dimension(3)                 :: V
      double precision, dimension(:,:,:), pointer    :: S
      double precision, dimension(:,:,:), pointer    :: diffS
      double precision, dimension(:,:,:), pointer    :: diffSk
      double precision, dimension(:,:,:), pointer    :: gradV
      character(len=5)                               :: var

      allocate(S(3,3,DW), stat=err)
      if(err==0) allocate(diffS(3,3,DW), stat=err)
      if(err==0) allocate(gradV(3,3,DW), stat=err)
      if(err==0) allocate(diffSk(3,3,nbQuad3D), stat=err)
      if(err /= 0)then
        err = MEMORY_ERR()
        call WriteErrMessage
     &       (
     &       err, 'computeTij2Sij', 'memoire insuffiante'
     &       )
        return
      endif
! ON PROJETTE LE TERME SOURCE DANS L^2. 
! ICI, LE TERME SOURCE EST GRAD(U).
      do i = 1, 3
        do j = 1, 3
          call L2Projection
     &         (
     &          nbQuad3D, weight3D, GradVk3D(i,j,1:nbQuad3D), DW,  
     &          PhiW3D, gradV(i,j,1:DW), err
     &          )

        enddo
      enddo

      do i = 1, DW
        do j = 1, 3
          call DZEROS(3, M1(1:3,j))
          call DZEROS(3, S(1:3,j,i))
        enddo
! CACUL DE C
        call computeC
     &       (
     &        W(1:3,1:3,i), etaVDDL1(i), lambdaVDDL1(i),
     &        M1(1:3,1:3), err
     &       )

! CALCUL DES VALEURS ET VECTEURS PROPRES
        call DSYEV
     &     (
     &     'V', 'U', 3, M1(1:3,1:3), 3, V(1:3), M2(1:10,1:10), 10, err
     &     )

        if(err/=0)then
          err = FAILURE()
          call WriteErrMessage(err,'computeTij2Sij')
          return
        endif

        if(V(1)<=0.0d0 .or. V(2)<=0.0d0 .or. V(3)<=0.0d0)then
          err = FAILURE()
          call WriteErrMessage
     &               (
     &                err,  'Valeur propre <=0 dans computeTij2Sij'
     &               )
          return
        endif

! CALCUL DE S
        call computeS( M1(1:3,1:3), V(1:3), S(1:3,1:3,i), err )

      enddo


! ON INSERE DANS STemp
      do i = 1, 3
        do j = i, 3
          var = 'T'//itoaF95(i)
          var = trim(var)//itoaF95(j)
          call putElVarCoefSTemp(var,e,DW,nbDOF,STemp,S(i,j,1:DW),err)

        enddo
      enddo

      if(associated(S))      deallocate(S)
      if(associated(diffS))  deallocate(diffS)
      if(associated(diffSk)) deallocate(diffSk)
      if(associated(GradV))  deallocate(GradV)
      nullify(S)
      nullify(diffS)
      nullify(diffSk)
      nullify(GradV)
      end subroutine computeTij2Sij
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine computeSij2Tij
     &           (
     &           ED, DW, W, etaVDDL1, epsVDDL1, lambdaVDDL1, alphaVDDL1, 
     &           elNumbr, SOL, err
     &           )
! ARGUMENTS
      type(ElementData), intent(in)                  :: ED 
      integer, intent(in)                            :: DW
      double precision, dimension(:,:,:), intent(in) :: W
      double precision, dimension(:), intent(in)     :: etaVDDL1
      double precision, dimension(:), intent(in)     :: epsVDDL1
      double precision, dimension(:), intent(in)     :: lambdaVDDL1
      double precision, dimension(:), intent(in)     :: alphaVDDL1
      integer, dimension(:), intent(in)              :: elNumbr 
      double precision, dimension(:), intent(inout)  :: SOL
      integer, intent(inout)                         :: err

! VARIABLES
      integer                                        :: i
      integer                                        :: j
      double precision, dimension(3,3)               :: M1
      double precision, dimension(10,10)             :: M2
      double precision, dimension(3)                 :: V
      double precision, dimension(:,:,:), pointer    :: T
      character(len=5)                               :: var

      allocate(T(3,3,DW), stat=err)
      if(err /= 0)then
        err = MEMORY_ERR()
        call WriteErrMessage
     &       (
     &        err, 'computeSij2Tij','memoire insuffiante'
     &       )
        return
      endif

      do i = 1, DW
        do j = 1, 3
          call DZEROS(3, M1(1:3,j))
          call DZEROS(3, T(1:3,j,i))
        enddo
!           T(1:3,1:3,i) = W(1:3,1:3,i) ! DEBUG
! CALCUL DES VALEURS ET VECTEURS PROPRES DE S
        M1(1:3,1:3) = W(1:3,1:3,i)
        call DSYEV
     &     (
     &     'V', 'U', 3, M1(1:3,1:3), 3, V(1:3), M2(1:10,1:10), 10, err
     &     )

        if(err/=0)then
          err = FAILURE()
          call WriteErrMessage(err,'computeSij2Tij')
          return
        endif

! CALCUL DE S
        call computeTij
     &       (
     &        M1(1:3,1:3), V(1:3), T(1:3,1:3,i), etaVDDL1(i), 
     &        lambdaVDDL1(i), err
     &       )

        
      enddo

! ON INSERE DANS SOL
      do i = 1, 3
        do j = i, 3
          var = 'T'//itoaF95(i)
          var = trim(var)//itoaF95(j)
          call putElVarCoef
     &         (
     &          ED, var, elNumbr, SOL, T(i,j,1:DW), err
     &         )
!           call putElVarCoef
!      &         (
!      &          ED, var, elNumbr, SOL, W(i,j,1:DW), err
!      &         )         ! DEBUG
        enddo
      enddo

      if(associated(T)) deallocate(T)
      nullify(T)
      end subroutine computeSij2Tij
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine putElVarCoefSTemp(var,e,nbPhi,nbDOF,Vect,coeff,err)
      implicit none
! ARGUMENT(S)
      character(len=*), intent(in)                    :: var
      integer, intent(in)                             :: e
      integer, intent(in)                             :: nbPhi
      integer, intent(in)                             :: nbDOF
      double precision, dimension(:), intent(inout)   :: Vect
      double precision, dimension(:), intent(in)      :: coeff
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: LBND

! ATTENTION : ON PREND EN CONSIDERATION SEULEMENT LA NUMEROTATION DES 
!             DDL DE DG, i.e. QUE LA NUMEROTATION EST CONTINUE PAR 
!             VARIABLE. EX : [T11 T12 T13 T22 T23 T33]
!            
!             nbDOF EST LE NOMBRE DE DDL D'UN Tij
      select case(trim(var))
      case('T11')
        LBND = 0
      case('T12')
        LBND = nbDOF
      case('T13')
        LBND = 2*nbDOF
      case('T22')
        LBND = 3*nbDOF
      case('T23')
        LBND = 4*nbDOF
      case('T33')
        LBND = 5*nbDOF
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'putElVarCoefSTemp')
      end select

      j = nbPhi*(e-1)
      do i = 1, nbPhi
          Vect(LBND+j+i)  = coeff(i)
      enddo
      
      err = OK()
      return
      end subroutine putElVarCoefSTemp
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getElVarCoefSTemp(var,e,nbPhi,nbDOF,Vect,coeff,err)
      implicit none
! ARGUMENT(S)
      character(len=*), intent(in)                    :: var
      integer, intent(in)                             :: e
      integer, intent(in)                             :: nbPhi
      integer, intent(in)                             :: nbDOF
      double precision, dimension(:), intent(in)      :: Vect
      double precision, dimension(:), intent(inout)   :: coeff
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: LBND

! ATTENTION : ON PREND EN CONSIDERATION SEULEMENT LA NUMEROTATION DES 
!             DDL DE DG, i.e. QUE LA NUMEROTATION EST CONTINUE PAR 
!             VARIABLE. EX : [T11 T12 T13 T22 T23 T33]
!            
!             nbDOF EST LE NOMBRE DE DDL D'UN Tij
      select case(trim(var))
      case('T11')
        LBND = 0
      case('T12')
        LBND = nbDOF
      case('T13')
        LBND = 2*nbDOF
      case('T22')
        LBND = 3*nbDOF
      case('T23')
        LBND = 4*nbDOF
      case('T33')
        LBND = 5*nbDOF
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'putElVarCoefSTemp')
      end select

      j = nbPhi*(e-1)
      do i = 1, nbPhi
         coeff(i) = Vect(LBND+i+j)
      enddo
      
      err = OK()
      return
      end subroutine getElVarCoefSTemp
!======================================================================!
!                                                                      !
!======================================================================!
      end module NS3DViscoelasticMod