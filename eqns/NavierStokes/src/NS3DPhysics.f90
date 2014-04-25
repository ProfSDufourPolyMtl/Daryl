      module NS3DPhysicsMod
      use ErrorMod
      use BlasAddonsMod
      use NodalInterpolationMod

      implicit none 
!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type :: NSPhysicsData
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

! VISCOELASTICITE
! VISCOSITE ELASTIQUE
      double precision, dimension(2)            :: etaV         = 0.0d0
! TEMPS DE RELAXATION DU FLUIDE
      double precision, dimension(2)            :: epsV         = 0.0d0
! PARAMETRE MATERIEL ADIMENSIONNEL
      double precision, dimension(2)            :: lambdaV      = 0.0d0
! PARAMETRE DE MOBILITE
      double precision, dimension(2)            :: alphaV       = 0.0d0

! GESTION D'INITIALISATION 
      logical                          :: INITIALIZED  =.false.
      end type NSPhysicsData
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                :: PowerLawVisc
      private                                :: DPowerLawVisc
      private                                :: CarrYasVisc
      private                                :: DCarrYasVisc
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSPhysicsInitialize
     &  (
     &  PD, cviscType, dmu, deta, dCYm, dlambda, dCYn, drho, dCv, dCk, 
     &  etaV, epsV, lambdaV, alphaV, err
     &  )
      implicit none 
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
      character(len=16), dimension(2), intent(in)     :: cviscType
      double precision, dimension(2), intent(in)      :: dmu         
      double precision, dimension(2), intent(in)      :: deta         
      double precision, dimension(2), intent(in)      :: dCYm         
      double precision, dimension(2), intent(in)      :: dlambda     
      double precision, dimension(2), intent(in)      :: dCYn         
      double precision, dimension(2), intent(in)      :: drho 
      double precision, dimension(2), intent(in)      :: dCv
      double precision, dimension(2), intent(in)      :: dCk
      double precision, dimension(2), intent(in)      :: etaV
      double precision, dimension(2), intent(in)      :: epsV
      double precision, dimension(2), intent(in)      :: lambdaV      
      double precision, dimension(2), intent(in)      :: alphaV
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
      PD%etaV        = etaV
      PD%epsV        = epsV
      PD%lambdaV     = lambdaV
      PD%alphaV      = alphaV
      PD%INITIALIZED = .true.
      
      err = OK()
      return
      end subroutine NSPhysicsInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isNSPhysicsInitialized(PD)
      implicit none
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD

      isNSPhysicsInitialized = PD%INITIALIZED
      return
      end function isNSPhysicsInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSPhysicsFinalize(PD, err)
      implicit none 
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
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
      PD%etaV        = 0.0d0
      PD%epsV        = 0.0d0
      PD%lambdaV     = 0.0d0
      PD%INITIALIZED = .false.

      err = OK()
      return
      end subroutine NSPhysicsFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSViscosity(PD, n, fluidNb, GammaUk, muk, err)
      implicit none 
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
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
      end subroutine NSViscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSDViscosity
     &  (
     &  PD, n, fluidNb, UNI, GammaUk, dmuk, dU, err
     &  )
      implicit none 
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      type(NodalInterp), intent(inout)                :: UNI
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
     &   PD, n, fluidNb, UNI, GammaUk, dmuk, dU, err
     &   )

      case('POWER_LAW')
         call DPowerLawVisc
     &   (
     &   PD, n, fluidNb, UNI, GammaUk, dmuk, dU, err
     &   )

      case default 
         dmuk = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DViscosity')
         return
      end select

      return
      end subroutine NSDViscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PowerLawVisc(PD, n, fluidNb, GammaUk, muk, err)
      implicit none 
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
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
     &  PD, n, fluidNb, UNI, GammaUk, dmuk, dU, err
     &  )
      implicit none 
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      type(NodalInterp), intent(inout)                :: UNI
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(out)   :: dmuk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: nbPhiU
      double precision                          :: invDu
      double precision                          :: GammaUkPdUnNorm
      double precision                          :: GammaUkMdUnNorm
      double precision, dimension(3,3)          :: GammaUkdUn

! INITIALISATION
      invDu = 0.5d0/dU
      do k= 1, n
         call DZEROS(3*nbPhiU, dmuk(:,k))
      enddo 
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiU = getNbNI(UNI)
      
! CALCUL DE LA DERIVEE DE LA VISCOSITE DE LA LOI DE PUISSANCE
      if(PD%Cym(fluidNb) == 1.0d0) then
         err = OK()
         return
      endif

      do k = 1, n
         do i = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )
            GammaUkPdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON SHIFT A GAUCHE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, -dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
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
      type(NSPhysicsData), intent(inout)              :: PD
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
     &  PD, n, fluidNb, UNI, GammaUk, dmuk, dU, err
     &  )
      implicit none 
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      type(NodalInterp), intent(inout)                :: UNI
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(out)   :: dmuk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: nbPhiU
      double precision                          :: invDu
      double precision                          :: GammaUkPdUnNorm
      double precision                          :: GammaUkMdUnNorm
      double precision, dimension(3,3)          :: GammaUkdUn

! INITIALISATION
      invDu = 0.5d0/dU
      
! RECUPERATION DU NOMBRE DE FONCTIONS D'INTERPOLATION
      nbPhiU = getNbNI(UNI)
      
!       do k= 1, n
!          call DZEROS(3*nbPhiU, dmuk(:,k))
!       enddo 
      
! CALCUL DE LA DERIVEE DE LA VISCOSITE DE LA LOI DE CARREAU-YASUDA
      if(PD%Cym(fluidNb) == 1.0d0) then
         err = OK()
         return
      endif

      do k = 1, n
          do i = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )     
            GammaUkPdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON SHIFT A GAUCHE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, -dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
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
      subroutine NSDensity(PD, n, fluidNb, rhok, err)
      implicit none
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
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
      end subroutine NSDensity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSVicosityElastic(PD, n, fluidNb, etaVk, err)
      implicit none
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:), intent(out)     :: etaVk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         etaVk(1:n) = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err, 'Viscosity elastic')
         return
      endif

! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      do k = 1, n
         etaVk(k) = PD%etaV(fluidNb)
      enddo

      err = OK()
      return 
      end subroutine NSVicosityElastic
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSRelaxationTime(PD, n, fluidNb, lambdaVk, err)
      implicit none
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:), intent(out)     :: lambdaVk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         lambdaVk(1:n) = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err, 'Relaxation time')
         return
      endif

! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      do k = 1, n
         lambdaVk(k) = PD%lambdaV(fluidNb)
      enddo

      err = OK()
      return 
      end subroutine NSRelaxationTime
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSAdimParam(PD, n, fluidNb, epsVk, err)
      implicit none
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:), intent(out)     :: epsVk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         epsVk(1:n) = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err, 'Adimensionnal parameter')
         return
      endif

! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      do k = 1, n
         epsVk(k) = PD%epsV(fluidNb)
      enddo

      err = OK()
      return 
      end subroutine NSAdimParam
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSAdimParamMobility(PD, n, fluidNb, alphaVk, err)
      implicit none
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: fluidNb
      double precision, dimension(:), intent(out)     :: alphaVk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         alphaVk(1:n) = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err, 'Adimensionnal parameter')
         return
      endif

! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      do k = 1, n
         alphaVk(k) = PD%alphaV(fluidNb)
      enddo

      err = OK()
      return 
      end subroutine NSAdimParamMobility
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSSpecificHeat(PD, n, fluidNb, Cvk, err)
      implicit none
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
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
      end subroutine NSSpecificHeat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSThermalConductivity(PD, n, fluidNb, Ckk, err)
      implicit none
! ARGUMENTS
      type(NSPhysicsData), intent(inout)              :: PD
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
      end subroutine NSThermalConductivity
!======================================================================!
!                                                                      !
!======================================================================!
!       function NSSurfaceTension(PD, gamma, GradF, HesF, eps, GradFk)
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
!       end function NSSurfaceTension
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NSCurvature(PD, GradF, HesF, eps)
      implicit none 
! ARGUMENTS
      type(NSPhysicsData), intent(inout)                    :: PD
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

         NSCurvature = -kappa
      else 
         NSCurvature = 0.0d0
      endif 

      return
      end function NSCurvature
!======================================================================!
!   non modifiee                                                       !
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
      end module NS3DPhysicsMod