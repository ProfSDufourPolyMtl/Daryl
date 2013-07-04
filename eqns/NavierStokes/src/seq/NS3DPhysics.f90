      module PhysicsMod
      use ErrorMod
      use BlasAddonsMod
      use EvaluationMod

      implicit none 
!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type :: PhysicsData
      private
! DONNEES PHYSIQUES DU PROBLEME
! VISCOSITE
      character(len=16), dimension(2)           :: viscType     = ''
      double precision, dimension(2)            :: mu           = 0.0d0
      double precision, dimension(2)            :: eta          = 0.0d0
      double precision, dimension(2)            :: CYm          = 0.0d0
      double precision, dimension(2)            :: lambda       = 0.0d0
      double precision, dimension(2)            :: CYn          = 0.0d0

! DENSITE
      double precision, dimension(2)            :: rho          = 0.0d0

! CHALEUR SPECIFIQUE
      double precision, dimension(2)            :: Cv           = 0.0d0

! CONDUCTIVITE THERMIQUE
      double precision, dimension(2)            :: Ck           = 0.0d0

! GESTION D'INITIALISATION 
      logical                          :: INITIALIZED  =.false.
      end type PhysicsData
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PhysicsInitialize
     &  (
     &  PD, cviscType, dmu, deta, dCYm, dlambda, dCYn, drho, dCv, dCk, 
     &  err
     &  )
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      character(len=16), dimension(2), intent(in)     :: cviscType
      double precision, dimension(2), intent(in)      :: dmu         
      double precision, dimension(2), intent(in)      :: deta         
      double precision, dimension(2), intent(in)      :: dCYm         
      double precision, dimension(2), intent(in)      :: dlambda     
      double precision, dimension(2), intent(in)      :: dCYn         
      double precision, dimension(2), intent(in)      :: drho 
      double precision, dimension(2), intent(in)      :: dCv
      double precision, dimension(2), intent(in)      :: dCk
      integer, intent(out)                            :: err 

! INITIALISATION
      PD%viscType    = cviscType
      PD%mu          = dmu
      PD%eta         = deta
      PD%CYm         = dCYm
      PD%lambda      = dlambda
      PD%CYn         = dCYn
      PD%rho         = drho
      PD%Cv          = dCv
      PD%Ck          = dCk
      PD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine PhysicsInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isPhysicsInitialized(PD)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD

      isPhysicsInitialized = PD%INITIALIZED
      return
      end function isPhysicsInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PhysicsFinalize(PD, err)
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(out)                            :: err 

! INITIALISATION
      PD%viscType    = ''
      PD%mu          = 0.0d0
      PD%eta         = 0.0d0
      PD%CYm         = 0.0d0
      PD%lambda      = 0.0d0
      PD%CYn         = 0.0d0
      PD%rho         = 0.0d0
      PD%Cv          = 0.0d0
      PD%Ck          = 0.0d0
      PD%INITIALIZED = .false.

      err = OK()
      return
      end subroutine PhysicsFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Viscosity(PD, n, fluidNb, GammaUk, muk, err)
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(out)     :: muk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k     

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Viscosity')
         return
      endif

! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%viscType(fluidNb)))
      case('CONSTANT')
         do k = 1, n
            muk(k) = PD%mu(fluidNb)
         enddo
         err = OK()

      case('CARREAU-YASUDA')
         call CarrYasVisc(PD, n, fluidNb, GammaUk, muk, err)

      case('POWER_LAW')
         call PowerLawVisc(PD, n, fluidNb, GammaUk, muk, err)

      case default
         muk = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Viscosity')
        return
      end select

      return
      end subroutine Viscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DViscosity
     &  (
     &  PD, n, fluidNb, GradPhiU, nbPhiU, GammaUk, dmuk, dU, err
     &  )
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(out)   :: dmuk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DViscosity')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%viscType(fluidNb)))
      case('CONSTANT')
         dmuk(:,:) = 0.0d0
         err = OK()

      case('CARREAU-YASUDA')
         call DCarrYasVisc
     &   (
     &   PD, n, fluidNb, GradPhiU, nbPhiU, GammaUk, dmuk, dU, err
     &   )

      case('POWER_LAW')
         call DPowerLawVisc
     &   (
     &   PD, n, fluidNb, GradPhiU, nbPhiU, GammaUk, dmuk, dU, err
     &   )

      case default 
         dmuk = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DViscosity')
         return
      end select

      return
      end subroutine DViscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PowerLawVisc(PD, n, fluidNb, GammaUk, muk, err)
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(out)     :: muk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: GammaUkNorm

! INITIALISATION
      call DZEROS(n, muk)

! CALCUL DE LA VISCOSITE SELON LA LOI DE PUISSANCE
      do k = 1, n
         GammaUkNorm = DFRONORM(3, GammaUk(1:3,1:3,k))

         if(GammaUkNorm < epsilon(1.0d0))then
            GammaUkNorm = 1.0d-8
         endif

         if(PD%Cym(fluidNb) == 1.0d0) then
            muk(k)=PD%eta(fluidNb)
         else
            muk(k)=PD%eta(fluidNb)*GammaUkNorm**(PD%Cym(fluidNb)-1.0d0)
         endif
      enddo 

      err = OK()
      return
      end subroutine PowerLawVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DPowerLawVisc
     &  (
     &  PD, n, fluidNb, GradPhiU, nbPhiU, GammaUk, dmuk, dU, err
     &  )
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(out)   :: dmuk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k

      double precision                          :: invDu
      double precision                          :: GammaUkPdUnNorm
      double precision                          :: GammaUkMdUnNorm
      double precision, dimension(3,3)          :: GammaUkdUn

! INITIALISATION
      invDu = 0.5d0/dU
      do k= 1, n
         call DZEROS(3*nbPhiU, dmuk(:,k))
      enddo 

! CALCUL DE LA DERIVEE DE LA VISCOSITE DE LA LOI DE PUISSANCE
      if(PD%Cym(fluidNb) == 1.0d0) then
         err = OK()
         return
      endif

      do k = 1, n
         do i = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call shiftGammaVar
     &      (
     &      dU, GradPhiU, nbPhiU, GammaUk(1:3,1:3,k), i, k, 
     &      GammaUkdUn(1:3,1:3), err
     &      )

            GammaUkPdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON SHIFT A GAUCHE DE dU 
            call shiftGammaVar
     &      (
     &      -dU, GradPhiU, nbPhiU, GammaUk(1:3,1:3,k), i, k, 
     &      GammaUkdUn(1:3,1:3), err
     &      )

            GammaUkMdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

            if(GammaUkPdUnNorm < epsilon(1.0d0))then
               GammaUkPdUnNorm =  1.0d-8
            endif

            if(GammaUkMdUnNorm < epsilon(1.0d0))then
               GammaUkMdUnNorm =  1.0d-8
            endif

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
            dmuk(i,k) = 
     &      PD%eta(fluidNb)*invDu*
     &     (GammaUkPdUnNorm**(PD%Cym(fluidNb)-1.0d0) - 
     &      GammaUkMdUnNorm**(PD%Cym(fluidNb)-1.0d0))
         enddo 
      enddo 

      err = OK()
      return
      end subroutine DPowerLawVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CarrYasVisc(PD, n, fluidNb, GammaUk, muk, err)
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(out)     :: muk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: GammaUkNorm


! INITIALISATION
      call DZEROS(n, muk)

! CALCUL DE LA VISCOSITE SELON LE MODELE DE CARREAU-YASUDA
      do k = 1, n
         GammaUkNorm = DFRONORM(3, GammaUk(1:3,1:3,k))

         if(GammaUkNorm < epsilon(1.0d0))then
            GammaUkNorm = 1.0d-8
         endif

         if(PD%Cym(fluidNb) == 1.0d0) then
            muk(k) = PD%eta(fluidNb)
         else
            muk(k) = 
     &      PD%eta(fluidNb)*
     &      (1.0d0+ PD%lambda(fluidNb)**PD%Cyn(fluidNb)*
     &      GammaUkNorm**PD%Cyn(fluidNb))**
     &      ((PD%Cym(fluidNb)-1.0d0)/PD%Cyn(fluidNb))
         endif
      enddo

      err = OK()
      return
      end subroutine CarrYasVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DCarrYasVisc
     &  (
     &  PD, n, fluidNb, GradPhiU, nbPhiU, GammaUk, dmuk, dU, err
     &  )
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(out)   :: dmuk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k

      double precision                          :: invDu
      double precision                          :: GammaUkPdUnNorm
      double precision                          :: GammaUkMdUnNorm
      double precision, dimension(3,3)          :: GammaUkdUn

! INITIALISATION
      invDu = 0.5d0/dU

      do k= 1, n
         call DZEROS(3*nbPhiU, dmuk(:,k))
      enddo 

! CALCUL DE LA DERIVEE DE LA VISCOSITE DE LA LOI DE CARREAU-YASUDA
      if(PD%Cym(fluidNb) == 1.0d0) then
         err = OK()
         return
      endif

      do k = 1, n
          do i = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call shiftGammaVar
     &      (
     &      dU, GradPhiU, nbPhiU,
     &      GammaUk(1:3,1:3,k), i, k,GammaUkdUn(1:3,1:3),
     &      err
     &      )

            GammaUkPdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON SHIFT A GAUCHE DE dU 
            call shiftGammaVar
     &      (
     &      -dU, GradPhiU, nbPhiU, 
     &      GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3),
     &      err
     &      )

            GammaUkMdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

            if(GammaUkPdUnNorm < epsilon(1.0d0))then
               GammaUkPdUnNorm =  1.0d-8
            endif

            if(GammaUkMdUnNorm < epsilon(1.0d0))then
               GammaUkMdUnNorm =  1.0d-8
            endif

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
            dmuk(i,k) = 
     &      PD%eta(fluidNb)*invDu*
     &      ((1.0d0+(PD%lambda(fluidNb)*GammaUkPdUnNorm)**
     &      PD%Cyn(fluidNb))**((PD%Cym(fluidNb)-1.0d0)/PD%Cyn(fluidNb))- 
     &      (1.0d0+(PD%lambda(fluidNb)*GammaUkMdUnNorm)**
     &      PD%Cyn(fluidNb))**((PD%Cym(fluidNb)-1.0d0)/PD%Cyn(fluidNb)))
         enddo 
      enddo

      err = OK()
      return
      end subroutine DCarrYasVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Density(PD, n, fluidNb, rhok, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:), intent(out)     :: rhok
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         rhok(1:n) = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err, 'Density')
         return
      endif

! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      do k = 1, n
         rhok(k) = PD%rho(fluidNb)
      enddo

      err = OK()
      return 
      end subroutine Density
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function deltaRho(PD)
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD

         deltaRho = abs(PD%rho(1)-PD%rho(2))
         return
      end function deltaRho
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function AdimDeltaRho(PD)
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD

         AdimDeltaRho=abs(PD%rho(1)-PD%rho(2))/MAX(PD%rho(1),PD%rho(2))
         return
      end function AdimDeltaRho
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SpecificHeat(PD, n, fluidNb, Cvk, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:), intent(out)     :: Cvk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         Cvk(1:n) = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err, 'SpecificHeat')
         return
      endif

! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      do k = 1, n
         Cvk(k) = PD%Cv(fluidNb)
      enddo

      err = OK()
      return 
      end subroutine SpecificHeat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ThermalConductivity(PD, n, fluidNb, Ckk, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:), intent(out)     :: Ckk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         Ckk(1:n) = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err,'ThermalConductivity')
         return
      endif

! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      do k = 1, n
         Ckk(k) = PD%Ck(fluidNb)
      enddo

      err = OK()
      return 
      end subroutine ThermalConductivity
!======================================================================!
!                                                                      !
!======================================================================!
!       function SurfaceTension(PD, gamma, GradF, HesF, eps, GradFk)
!       implicit none 
! ! TYPAGE DE LA FONCTION 
!       type(PhysicsData), intent(inout)                :: PD
!       double precision, dimension(3)                  :: SurfaceTension
! 
! ! ARGUMENT(S)
!       double precision, intent(in)                          :: gamma
!       double precision, dimension(3), intent(in)            :: GradF
!       double precision, dimension(3,3), intent(in)          :: HesF
!       double precision                                      :: eps
!       double precision, dimension(3), intent(in), optional  :: GradFk
! 
! ! VARIABLE(S)
!       double precision                          :: kappa
! 
! ! EVALUATION
!       kappa = Curvature(PD,GradF, HesF, eps)
! 
!       if(.not. present(GradFk))then
!          SurfaceTension = gamma*kappa*GradF
!       else
!          SurfaceTension = gamma*kappa*GradFk
!       endif 
! 
!       return
!       end function SurfaceTension
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function Curvature(PD, GradF, HesF, eps)
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                      :: PD
      double precision, dimension(3), intent(in)            :: GradF
      double precision, dimension(3,3), intent(in)          :: HesF
      double precision                                      :: eps

! VARIABLE(S)
      integer                                   :: i 
      double precision                          :: normGradF
      double precision                          :: kappa
      double precision                          :: kappa0
      double precision                          :: kappa1
      double precision                          :: invNorm
      double precision                          :: kappaTh

! VIENT DE L'IMPLEMENTATION DE STEVEN DANS CADYF.
      double precision, parameter               :: TheMagicOne = 1.0d0

! EVALUATION DE LA COURBURE
      kappa0    = 0.0d0
      kappa1    = 0.0d0
! C'EST LA PLUS GRANDE COURBURE QU'IL EST POSSIBLE DE DEFINIR AVEC LA 
! PSEUDO CONCENTRATION.
      kappaTh   = ABS(2.0d0/eps) 

      normGradF = GradF(1)*GradF(1) +
     &            GradF(2)*GradF(2) +
     &            GradF(3)*GradF(3) 

      normGradF = DSQRT(normGradF)

      if(normGradF >= TheMagicOne)then
         do i = 1, 3
            kappa0 = kappa0 + HesF(i,i)
            kappa1 = kappa1 + GradF(i)*
     &                       (GradF(1)*HesF(i,1) + 
     &                        GradF(2)*HesF(i,2) + 
     &                        GradF(3)*HesF(i,3))
         enddo
         invNorm = 1.0d0/normGradF

         kappa = kappa0 - kappa1*(invNorm**2.0d0)
         if(ABS(kappa) < epsilon(1.0d0)) kappa = 0.0d0
         kappa = kappa*invNorm

! SI ON DEPASSE LA COURBURE MAXIMALE, ON DEPASSE LE CADRE DU MODELE
! NOTE : LE DEPASSEMENT A TENDANCE A CE PRODUIRE DANS LA COURBE 
! OU LA PSEUDO-CONCENTRATION DEVIENT 0 OU 1. C'EST POUR CETTE 
! RAISON QUE J'AI CHOISI 0.0D0.
         if(ABS(kappa) > kappaTh) kappa = 0.0d0 !sign(kappaTh, kappa)

         Curvature = -kappa
      else 
         Curvature = 0.0d0
      endif 

      return
      end function Curvature
!======================================================================!
!                                                                      !
!======================================================================!
!       function DSurfaceTension
!      &  (
!      &  PD,GradPhiF,HesPhiF,nbPhiF,gamma,GradF,HesF,n,k,dF,eps
!      &  )
!       implicit none 
! ! TYPAGE DE LA FONCTION 
!       type(PhysicsData), intent(inout)                :: PD
!       double precision, dimension(3)                  :: DSurfaceTension
! 
! ! ARGUMENT(S)
!       double precision, dimension(:,:,:), intent(in)        :: GradPhiF
!       double precision, dimension(:,:,:,:), intent(in)      :: HesPhiF
!       integer, intent(in)                                   :: nbPhiF
!       double precision, intent(in)                          :: gamma
!       double precision, dimension(3), intent(in)            :: GradF
!       double precision, dimension(3,3), intent(in)          :: HesF
!       integer, intent(in)                                   :: n
!       integer, intent(in)                                   :: k
!       double precision, intent(in)                          :: dF
!       double precision                                      :: eps
! 
! ! VARIABLE(S)
!       double precision, dimension(3)            :: GradFMdF
!       double precision, dimension(3)            :: GradFPdF
!       double precision, dimension(3,3)          :: HesFMdF
!       double precision, dimension(3,3)          :: HesFPdF
!       double precision, dimension(3)            :: SurfaceTensionPdF
!       double precision, dimension(3)            :: SurfaceTensionMdF
!       double precision                          :: kappa
!       integer                                   :: err
! 
! ! NOTE : 
! ! LA DERIVEE NUMERIQUE SUIVANTE NE TIENT PAS COMPTE DE LA RECONSTRUCTION
! ! DES DERIVEES DE LA PSEUDO-CONCENTRATION.
! 
! ! SHIFT A GAUCHE 
!       call shiftGradVar
!      &  (
!      &  -dF, GradPhiF, nbPhiF, GradF, n, k, GradFMdF,err
!      &  )
! 
!       call shiftHesVar
!      &  (
!      &  -dF, HesPhiF, nbPhiF, HesF, n, k, HesFMdF, err
!      &  )
! 
!       SurfaceTensionMdF = SurfaceTension(PD,gamma, GradFMdF, HesFMdF)
! 
! ! SHIFT A DROITE 
!       call shiftGradVar
!      &  (
!      &  dF, GradPhiF, nbPhiF, GradF, n, k, GradFPdF,err
!      &  )
! 
!       call shiftHesVar
!      &  (
!      &  dF, HesPhiF, nbPhiF, HesF, n, k, HesFPdF, err
!      &  )
! 
!       SurfaceTensionPdF = SurfaceTension(PD,gamma, GradFPdF, HesFPdF)
! 
! ! EVALUATION DE LA DERIVEE APPROXIMATIVE
!       DSurfaceTension = 0.5d0*(SurfaceTensionPdF - SurfaceTensionMdF)/dF
! 
! ! EN SUPPOSANT QUE LE COURBURE EST CONSTANTE PAR ELEMENT, LA DERIVEE
! ! EST MOINS VIOLENTE.
!       kappa = Curvature(PD,GradF, HesF, eps)
! 
!       DSurfaceTension = gamma*kappa*GradPhiF(n,:,k)
! 
!       return
!       end function DSurfaceTension
!======================================================================!
!                                                                      !
!======================================================================!
      end module PhysicsMod