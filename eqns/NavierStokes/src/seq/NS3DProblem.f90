      module CFDProblemMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use BlasAddonsMod
      use ElementMod
      use EvaluationMod
      use FittingMod
      use InterpolationMod
      use DataIOMod
      use LinearSolverMod
      use MatrixMod
      use MeshMod
      use QuadratureMod
      use TimeSchemeMod
      use TransformMod
      use UserDefineMod
      use ServiceFunctionMod
      use DerivativeRecoveryMod
      use PhysicsMod
      use MultiphaseMod
      use TurbulenceMod
      use CFDResiduMod

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
!       type, public :: CFDData 
      type :: CFDData 
      private
! ELEMENT DE REFERENCE
      type(ElementData), pointer                :: ED          => NULL()

! MAILLLAGE 
      type(MeshData), pointer                   :: MD          => NULL()

! PROPRIETES PHYSIQUES
      type(PhysicsData), pointer                :: PD          => NULL()

! SCHEMA EN TEMPS
      type(TimeSchemeData), pointer             :: TSD         => NULL()

! QUADRATURE
      type(QuadratureData), pointer             :: QD          => NULL()

! POUR LA DERIVATION NUMERIQUE 
      double precision                          :: dU           = 0.0d0

! DONNEES DU PROBLEME
      character(len=16)                         :: problem      = ''
      logical                                   :: thermic      =.false.
      logical                                   :: multiPhase   =.false.
 
! POINTS DE CONTROLS 
      double precision                          :: epsP         =1.0d-15
      double precision                          :: epsL         =1.0d-15
 
! TERMES DE FORCES 
      logical                                   :: isGravity    =.false.
      logical                                   :: isCentrifugal=.false.
      logical                                   :: isCoriolis   =.false.
      logical                                   :: isSurfTens   =.false.
      logical                                   :: isViscDiss   =.false.
      
! ADIMENSIONALISATION
      double precision, dimension(16)           :: AdimCoeff    = 1.0d0
      
! IMPRESSION      
      logical, dimension(12)                    :: OptVar       =.false.      

! VISCOTITE TURBULENTE 
! DONNEES POUR LA SIMULATION DES GRANDES ECHELLES (L.E.S.)
! ACTIVATION
      logical                                   :: LES          =.false.

! TYPE DE VISCOSITE TURBULENTE
      character(len=16)                         :: EddyType     = ''

! DIFFUSIVITE THERMIQUE TURBULENTE
! MODELE A PRANDTL CONSTANT (SUJET A AMELIORATION)
      double precision                          :: Prt          = 0.0d0

! VISCOSITE TURBULENTE
      double precision                          :: delta        = 0.0d0
      double precision, dimension(:), pointer   :: CD0          =>NULL()
      double precision, dimension(:), pointer   :: CD1          =>NULL()
      double precision, dimension(:), pointer   :: CDk          =>NULL()
      double precision                          :: alpha        = 0.0d0
      integer                                   :: CDLENGTH     = 0

      integer, dimension(:), pointer            :: elVertInd    =>NULL()
      double precision, dimension(:), pointer   :: CD           =>NULL()
      double precision, dimension(:,:), pointer :: PhiCD        =>NULL()
      integer                                   :: nbPhiCD      = 0
      integer                                   :: degCD        = 0
      character(len=16)                         :: CDPhiType    = ''

! DONNEES DES RESIDUS
      double precision,dimension(:,:,:),pointer :: HesFk        =>NULL()
      double precision,dimension(:,:,:),pointer :: GradUk       =>NULL()
      double precision,dimension(:,:,:),pointer :: GammaUk      =>NULL()
      double precision,dimension(:,:,:),pointer :: OmegaUk      =>NULL()
      double precision,dimension(:,:,:),pointer :: DForcek      =>NULL()

      double precision,dimension(:,:),pointer   :: dmuk1        =>NULL()
      double precision,dimension(:,:),pointer   :: dmuk2        =>NULL()
      double precision,dimension(:,:),pointer   :: dnuTurbk     =>NULL()
      double precision,dimension(:,:),pointer   :: daTurbk      =>NULL()
      double precision,dimension(:,:),pointer   :: Uk           =>NULL()
      double precision,dimension(:,:),pointer   :: UHalfk       =>NULL()
      double precision,dimension(:,:),pointer   :: DivGammaUk   =>NULL()
      double precision,dimension(:,:),pointer   :: Forcek       =>NULL()
      double precision,dimension(:,:),pointer   :: DUkDt        =>NULL()
      double precision,dimension(:,:),pointer   :: GradFk       =>NULL()
      double precision,dimension(:,:),pointer   :: GradTk       =>NULL()
      double precision,dimension(:,:),pointer   :: GradPk       =>NULL()

      double precision,dimension(:),pointer     :: dUdt         =>NULL()
      double precision,dimension(:),pointer     :: dFdt         =>NULL()
      double precision,dimension(:),pointer     :: dTdt         =>NULL()
      double precision,dimension(:),pointer     :: rhok1        =>NULL()
      double precision,dimension(:),pointer     :: rhok2        =>NULL()
      double precision,dimension(:),pointer     :: muk1         =>NULL()
      double precision,dimension(:),pointer     :: muk2         =>NULL()
      double precision,dimension(:),pointer     :: nuTurbk      =>NULL()
      double precision,dimension(:),pointer     :: Cvk1         =>NULL()
      double precision,dimension(:),pointer     :: Cvk2         =>NULL()
      double precision,dimension(:),pointer     :: Ckk1         =>NULL()
      double precision,dimension(:),pointer     :: Ckk2         =>NULL()
      double precision,dimension(:),pointer     :: aTurbk       =>NULL()
      double precision,dimension(:),pointer     :: Fk           =>NULL()
      double precision,dimension(:),pointer     :: FHatk        =>NULL()
      double precision,dimension(:),pointer     :: Tk           =>NULL()
      double precision,dimension(:),pointer     :: DivGradTk    =>NULL()
      double precision,dimension(:),pointer     :: dFkdt        =>NULL()
      double precision,dimension(:),pointer     :: dTkdt        =>NULL()
      
      double precision,dimension(:),pointer     :: ArhoMassU    =>NULL()
      double precision,dimension(:),pointer     :: ArhoConvU    =>NULL()
      double precision,dimension(:),pointer     :: AmuDiffU     =>NULL()
      double precision,dimension(:,:),pointer   :: AdmuDiffU    =>NULL()
      double precision,dimension(:),pointer     :: ArhoCvMassT  =>NULL()
      double precision,dimension(:),pointer     :: ArhoCvConvT  =>NULL()
      double precision,dimension(:),pointer     :: ACkDiffT     =>NULL()
      double precision,dimension(:,:),pointer   :: AdCkDiffT    =>NULL()
      double precision,dimension(:),pointer     :: AGravity     =>NULL()
      double precision,dimension(:),pointer     :: ACentrifugal =>NULL()
      double precision,dimension(:),pointer     :: ACoriolis    =>NULL()
      double precision,dimension(:),pointer     :: ASurfTens    =>NULL()
      double precision,dimension(:),pointer     :: AViscDiss    =>NULL()
      double precision,dimension(:,:),pointer   :: AdViscDiss   =>NULL()
      
      double precision,dimension(:,:),pointer   :: dCkk1        =>NULL()
      double precision,dimension(:,:),pointer   :: dCkk2        =>NULL()

      double precision                          :: Udt
      double precision                          :: Tdt
      double precision                          :: Fdt

      double precision,dimension(:,:),pointer   :: PhiP1        =>NULL()
      integer                                   :: nbPhiP1      = 0

      double precision,dimension(:,:),pointer   :: PhiP2        =>NULL()
      integer                                   :: nbPhiP2      = 0

      logical                                   :: UStabilize   =.false.
      logical                                   :: TStabilize   =.false.
      logical                                   :: FStabilize   =.false.
      logical                                   :: PStabilize   =.false.

      character(len=8)                          :: UstabType    ='SUPG'
      character(len=8)                          :: TstabType    ='SUPG'
      character(len=8)                          :: FstabType    ='SUPG'
      character(len=8)                          :: PstabType    ='PSPG'

! SYSTEME LOCAL
      double precision,dimension(:,:),pointer   :: elMat     => NULL()
      double precision, dimension(:), pointer   :: elRHS     => NULL()
      double precision, dimension(:), pointer   :: eldUTFP   => NULL()
      integer, dimension(:), pointer            :: elNumbr   => NULL()
      integer                                   :: elNb      = 0
      double precision,dimension(:,:),pointer   :: elVert    => NULL()
      integer, dimension(:), pointer            :: R         => NULL()
      integer, dimension(:), pointer            :: B         => NULL()

      double precision, dimension(3)            :: elDim     = 0.0d0
      double precision, dimension(3,3)          :: Bk        = 0.0d0

      double precision,dimension(:),pointer     :: U        => NULL()
      double precision,dimension(:),pointer     :: UHalf    => NULL()
      double precision,dimension(:),pointer     :: Ui       => NULL()
      double precision,dimension(:),pointer     :: Uii      => NULL()

      double precision,dimension(:),pointer     :: T        => NULL()
      double precision,dimension(:),pointer     :: Ti       => NULL()
      double precision,dimension(:),pointer     :: Tii      => NULL()

      double precision,dimension(:),pointer     :: F        => NULL()
      double precision,dimension(:),pointer     :: Fi       => NULL()
      double precision,dimension(:),pointer     :: Fii      => NULL()

      double precision,dimension(:),pointer     :: P        => NULL()
      
! INFORMATIONS
      double precision                          :: mass
      double precision, dimension(3)            :: vols

! INTERPOLATION
      integer                                   :: nbPhiU   = 0
      integer                                   :: nbPhiP   = 0
      integer                                   :: nbPhiT   = 0
      integer                                   :: nbPhiF   = 0

      double precision, dimension(:,:), pointer :: PhiU     => NULL()
      double precision, dimension(:,:), pointer :: PhiP     => NULL()
      double precision, dimension(:,:), pointer :: PhiT     => NULL()
      double precision, dimension(:,:), pointer :: PhiF     => NULL()

      double precision, dimension(:,:,:), pointer :: GradPhiU  => NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiP  => NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiT  => NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiF  => NULL()

      double precision, dimension(:,:,:), pointer ::BkGradPhiU => NULL()
      double precision, dimension(:,:,:), pointer ::BkGradPhiP => NULL()
      double precision, dimension(:,:,:), pointer ::BkGradPhiT => NULL()
      double precision, dimension(:,:,:), pointer ::BkGradPhiF => NULL()


      double precision,dimension(:,:,:,:),pointer::HesPhiU     => NULL()
      double precision,dimension(:,:,:,:),pointer::BkHesPhiU   => NULL()

      double precision,dimension(:,:,:,:),pointer::HesPhiT     => NULL()
      double precision,dimension(:,:,:,:),pointer::BkHesPhiT   => NULL()

      double precision,dimension(:,:,:,:),pointer::HesPhiF     => NULL()
      double precision,dimension(:,:,:,:),pointer::BkHesPhiF   => NULL()


! POUR LA TENSION SUPERFICIELLE 
! RECONSTRUCTION DES DERIVEES PREMIERE ER SECONDE DE F
      integer                                   :: nbKappa     = 0
      double precision                          :: gamma       = 1.0d0
      double precision, dimension(:), pointer   :: kappa       =>NULL()
      double precision, dimension(:,:), pointer :: CapForce    =>NULL()
      double precision, dimension(:,:), pointer :: CapForcek   =>NULL()
      double precision, dimension(:,:), pointer :: CapForceCoef=>NULL()
      
      character(len=8)                          :: RecType     = ''
      double precision,dimension(:,:),pointer   :: GradFHat    => NULL()
      double precision,dimension(:,:,:),pointer :: HesFHat     => NULL()
      double precision,dimension(:),pointer     :: FHat        => NULL()
      
! SURFACE LIBRE
      integer                                   :: maxIsoCoord = 0
      integer                                   :: nbIsoCoord  = 0
      double precision, dimension(:), pointer   :: signedDist  => NULL()
      double precision, dimension(:,:), pointer :: IsoCoord    => NULL()

! MISE-A-JOURS DE LA PSEUDO-CONCENTRATION
      integer                                   :: LEVEL       = 2
      double precision                          :: eps         = 0.1d0
      double precision                          :: FDIFFTOL    = 0.0d0
      double precision                          :: FDISP       = 0.0d0
      double precision, dimension(:), pointer   :: UTFPSTAR    => NULL()
      integer                                   :: NBUTFPSTAR  = 0
      
! INTEGRATION EN TEMPS
      logical                                   :: unsteady     =.false.
      character(len=8)                          :: NSTIMESCHEME = ''
      character(len=8)                          :: TRTIMESCHEME = ''
      
      character(len=8)                          :: NSTIMESCHEME0 = ''
      character(len=8)                          :: TRTIMESCHEME0 = ''

! POUR LE CONDENSATION STATIQUE     
      double precision,dimension(:,:,:),pointer :: SCEQNS      => NULL() 

! CONNECTION A LA QUADRATURE 3D
      integer                                   :: nbGauss3D    = 0
      double precision, dimension(:,:), pointer :: Gauss3D      =>NULL()
      double precision, dimension(:), pointer   :: Weight3D     =>NULL()
      double precision                          :: absJac3D     = 0

! CONNECTION A LA QUADRATURE 2D
      integer                                   :: nbGauss2D    = 0
      double precision, dimension(:,:), pointer :: Gauss2D      =>NULL()
      double precision, dimension(:), pointer   :: Weight2D     =>NULL()
      double precision                          :: absJac2D     = 0
      
! POINTS DE GAUSS SUR L'ELEMENT COURANT 
      double precision, dimension(:,:), pointer :: Gauss3DK     =>NULL()
      
! GESTION D'INITIALISATION
      logical                                   :: INITIALIZED  =.false.
      end type CFDData
           
!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
! FONCTIONS DE SERVICES INTERNES
      private                                   :: CFDAssemblySetup
      private                                   :: CtrlPtAssembly
      private                                   :: DirCndAssembly
      private                                   :: PerCndAssembly
      private                                   :: DebitAssembly
      private                                   :: CFDReadSolution

! SIMULATION DES GRANDES ECHELLES
      private                                   :: GermanoUpdate
      private                                   :: PiomelliUpdate 
      private                                   :: LESUpdate

! DEFINITION DES PROBLEMES DE LA DYNAMIQUE DES FLUIDES
      private                                   :: Stokes
      private                                   :: NavierStokes

! GESTION DE LA PSEUDO-CONCENTRATION
      private                                   :: FreeSurfInitialize
      private                                   :: FreeSurfLocalize
      private                                   :: FreeSurfUpdate
      private                                   :: CapForceLinFitting

! POINTS DE CONTROL
      private                                   :: CFDCtrlPtUpdate    

      contains

!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CFDInitialize
     &  (
     &  CFD, MD, ED, PD, TSD, QD, problem, thermic, multiPhase, 
     &  LEVEL, eps, FDIFFTOL, epsP, epsL, Gravity, Centrifugal,
     &  Coriolis, SurfTens, ViscDiss, gamma, RecType, viscType, mu, eta,
     &  CYm, lambda, CYn, LES, EddyType, Cs, delta, Prt, rho, Cv, Ck,
     &  AdimCoeff, Ustabilize, UstabType, Tstabilize, TstabType, 
     &  Fstabilize, FstabType, Pstabilize, PstabType, du, precdeg, 
     &  unsteady, NStimeScheme, TRtimeScheme, OptVar, ProjDim, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                    :: CFD 
      type(MeshData), pointer, intent(inout)          :: MD
      type(ElementData), pointer, intent(inout)       :: ED
      type(PhysicsData), pointer, intent(inout)       :: PD
      type(TimeSchemeData), pointer, intent(inout)    :: TSD
      type(QuadratureData), pointer, intent(inout)    :: QD
      character(len=16), intent(in)                   :: problem
      logical, intent(in)                             :: thermic
      logical, intent(in)                             :: multiPhase
      integer, intent(in)                             :: LEVEL
      double precision, intent(in)                    :: eps
      double precision, intent(in)                    :: FDIFFTOL
      double precision, intent(in)                    :: epsP
      double precision, intent(in)                    :: epsL
      logical, intent(in)                             :: Gravity
      logical, intent(in)                             :: Centrifugal
      logical, intent(in)                             :: Coriolis
      logical, intent(in)                             :: SurfTens
      logical, intent(in)                             :: ViscDiss
      double precision, intent(in)                    :: gamma
      character(len=8), intent(in)                    :: RecType
      character(len=16), dimension(2), intent(in)     :: viscType 
      double precision, dimension(2), intent(in)      :: mu         
      double precision, dimension(2), intent(in)      :: eta         
      double precision, dimension(2), intent(in)      :: CYm         
      double precision, dimension(2), intent(in)      :: lambda      
      double precision, dimension(2), intent(in)      :: CYn        
      logical, intent(in)                             :: LES
      character(len=16), intent(in)                   :: EddyType 
      double precision, intent(in)                    :: Cs          
      double precision, intent(in)                    :: delta      
      double precision, intent(in)                    :: Prt
      double precision, dimension(2), intent(in)      :: rho
      double precision, dimension(2), intent(in)      :: Cv
      double precision, dimension(2), intent(in)      :: Ck
      double precision, dimension(16), intent(in)     :: AdimCoeff
      logical, intent(in)                             :: Ustabilize
      character(len=8), intent(in)                    :: UstabType
      logical, intent(in)                             :: Tstabilize
      character(len=8), intent(in)                    :: TstabType
      logical, intent(in)                             :: Fstabilize
      character(len=8)                                :: FstabType
      logical, intent(in)                             :: Pstabilize
      character(len=8)                                :: PstabType
      double precision, intent(in)                    :: du
      integer, intent(in)                             :: precdeg
      logical, intent(in)                             :: unsteady
      character(len=8), intent(in)                    :: NStimeScheme
      character(len=8), intent(in)                    :: TRtimeScheme
      logical, dimension(12), intent(in)              :: OptVar
      integer, intent(out)                            :: ProjDim
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: degU
      integer                                   :: degT
      integer                                   :: degF
      integer                                   :: degP

      character(len=16)                         :: UPhiType
      character(len=16)                         :: TPhiType
      character(len=16)                         :: FPhiType
      character(len=16)                         :: PPhiType

      integer                                   :: UELDOF
      integer                                   :: TELDOF
      integer                                   :: FELDOF
      integer                                   :: PELDOF
      integer                                   :: ELDOF

      integer                                   :: UnbUnknown
      integer                                   :: TnbUnknown
      integer                                   :: FnbUnknown
      integer                                   :: PnbUnknown
      integer                                   :: LnbUnknown
      integer                                   :: DnbUnknown
      integer                                   :: PCnbUnknown
      integer                                   :: QnbUnknown
      integer                                   :: nbUnknown

      integer                                   :: UiNbNode
      integer                                   :: TnbNode
      integer                                   :: FnbNode
      integer                                   :: PnbNode

      integer                                   :: nbElement
      integer                                   :: nbNode
      integer                                   :: nbGeoNode
      integer                                   :: nbDOF

      integer                                   :: elNbVert

      double precision                          :: ti
      double precision                          :: tf
      
      integer                                   :: i

      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = ''      
      
! INITIALISATION
      from = 'CFDInitialize'

! VERIFICATION 
      if(CFD%INITIALIZED)then
         err = FAILURE()
         message = 'module deja initialise'
         call WriteErrMessage(err, from, message)
         return
      endif

! CONNECTION AU MAILLAGE 
      if(associated(MD))then 
         if(isMeshInitialized(MD))then 
            CFD%MD => MD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Maillage non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Maillage => NULL()')
      endif
      
! RECUPERATION DE DONNEES
      UnbUnknown  = getMeshVarNbUnknown(CFD%MD,'U',err)
      TnbUnknown  = getMeshVarNbUnknown(CFD%MD,'T',err)
      FnbUnknown  = getMeshVarNbUnknown(CFD%MD,'F',err)
      PnbUnknown  = getMeshVarNbUnknown(CFD%MD,'P',err)
      LnbUnknown  = getMeshVarNbUnknown(CFD%MD,'L',err)
      DnbUnknown  = getMeshVarNbUnknown(CFD%MD,'D',err)
      PCnbUnknown = getMeshVarNbUnknown(CFD%MD,'PC',err)
      QnbUnknown  = getMeshVarNbUnknown(CFD%MD,'Q',err)
      nbUnknown   = getMeshVarNbUnknown(CFD%MD,'',err)
      nbNode      = getMeshNbNode(CFD%MD,err)
      nbElement   = getMeshNbElement(CFD%MD,err)
      nbDOF       = getMeshNbDOF(CFD%MD,err)
      nbGeoNode   = getMeshNbGeoNode(CFD%MD, err)
      UinbNode    = getMeshVarNbNode(CFD%MD,'U',err)
      TnbNode     = getMeshVarNbNode(CFD%MD,'T',err)
      FnbNode     = getMeshVarNbNode(CFD%MD,'F',err)
      PnbNode     = getMeshVarNbNode(CFD%MD,'P',err)   
      
! TAILLE DE LA PROJECTION I.E. LA DIMENSION RANGEE DE B
! CETTE VALEUR SERT POUR LES METHODES PROJETEES ET POUR LE 
! PRECONDITIONNEUR PROJETE.
      ProjDim = PnbUnknown 

! NON TRAITEES, POUR LE MOMENT. IL Y A QUELQUES PORBLEMES A GERER
! AVANT D'ENVISAGER A AJOUTER CES QUANTITES... BONNE CHANCE!!!      
!       + LnbUnknown
!      &            + DnbUnknown + QnbUnknown
!      &            + PCnbUnknown      
      
! CONNECTION A L'ELEMENT DE REFERENCE
      if(associated(ED))then 
         if(isElementInitialized(ED))then 
            CFD%ED => ED
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Element non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Element => NULL()')
      endif

! RECUPERATION DES INFOS NECESSAIRES
      degU = getDegVar(CFD%ED,'U',err)
      degT = getDegVar(CFD%ED,'T',err)
      degF = getDegVar(CFD%ED,'F',err)
      degP = getDegVar(CFD%ED,'P',err)

      UPhiType = getVarPhiType(CFD%ED,'U',err)
      TPhiType = getVarPhiType(CFD%ED,'T',err)
      FPhiType = getVarPhiType(CFD%ED,'F',err)
      PPhiType = getVarPhiType(CFD%ED,'P',err)

      UELDOF = getVarELDOF(CFD%ED,'U',err)
      TELDOF = getVarELDOF(CFD%ED,'T',err)
      FELDOF = getVarELDOF(CFD%ED,'F',err)
      PELDOF = getVarELDOF(CFD%ED,'P',err)
      ELDOF  = getVarELDOF(CFD%ED,'',err)

      elNbVert = getElNbVert(CFD%ED,err)      

! CONNECTION A LA STRUCTURE DES DONNEES PHYSIQUES
      if(associated(PD))then 
         if(isPhysicsInitialized(PD))then 
            CFD%PD => PD
         else
            err     = FAILURE()
            message = 'Donnees physiques non initialisees'
            call WriteErrMessage(err, from, message)
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Donnees physiques => NULL()')
      endif
      
! CONNECTION A LA STRUCTURE D'INTEGRATION EN TEMPS
      if(associated(TSD))then 
         if(isTimeSchemeInitialized(TSD))then 
            CFD%TSD => TSD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Maillage non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Maillage => NULL()')
      endif
      
! CONNECTION AUX DONNEES D'INTEGRATION NUMERIQUE
      if(associated(QD))then 
         if(isQuadratureInitialized(QD))then 
            CFD%QD => QD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Quadrature non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Quadrature => NULL()')
      endif
      
! RECUPERATION DES INFOS NECESSAIRES
      CFD%nbGauss3D = getQuadNbPoint(CFD%QD, 3, err)
      call getQuadPoint(CFD%QD, 3, CFD%Gauss3D,err)
      call getQuadWeight(CFD%QD, 3, CFD%Weight3D,err)

      CFD%nbGauss2D = getQuadNbPoint(CFD%QD, 2, err)
      call getQuadPoint(CFD%QD, 2, CFD%Gauss2D,err)
      call getQuadWeight(CFD%QD, 2, CFD%Weight2D,err)

! PARAMETRE DU PROBLEME
      CFD%problem    = problem
      CFD%thermic    = thermic
      CFD%multiPhase = multiPhase
      
! POINTS DE CONTROLS
      CFD%epsP       = epsP
      CFD%epsL       = epsL
      
! TERMES DE FORCES      
      CFD%isGravity     = Gravity
      CFD%isCentrifugal = Centrifugal
      CFD%isCoriolis    = Coriolis
      CFD%isSurfTens    = SurfTens
      CFD%isViscDiss    = ViscDiss
      
! INTEGRATION EN TEMPS
      CFD%unsteady     = unsteady
      CFD%NSTIMESCHEME0 = NSTIMESCHEME
      CFD%TRTIMESCHEME0 = TRTIMESCHEME
      CFD%NSTIMESCHEME  = NSTIMESCHEME
      CFD%TRTIMESCHEME  = TRTIMESCHEME
      
! ADIMENSIONALISATION
      CFD%AdimCoeff = AdimCoeff
      
! IMPRESSION DES VARIABLES OPTIONNELLES
      CFD%OptVar(1)  = OptVar(1)
      CFD%OptVar(2)  = OptVar(2)
      CFD%OptVar(3)  = OptVar(3)  .and. LES
      CFD%OptVar(4)  = OptVar(4)  .and. thermic
      CFD%OptVar(5)  = OptVar(5)  .and. thermic
      CFD%OptVar(6)  = OptVar(6)  .and. thermic .and. LES
      CFD%OptVar(7)  = OptVar(7)  .and. multiPhase .and. SurfTens
      CFD%OptVar(8)  = OptVar(8)  .and. multiphase .and. SurfTens
      CFD%OptVar(9)  = OptVar(9)  
      CFD%OptVar(10) = OptVar(10) 
      CFD%OptVar(11) = OptVar(11) 
      CFD%OptVar(12) = OptVar(12) .and. isCtrlPt(CFD%MD)
      
      if(CFD%OptVar(1)) call AddMeshOptional(CFD%MD,'MU',err)
      if(CFD%OptVar(2)) call AddMeshOptional(CFD%MD,'RHO',err)
      if(CFD%OptVar(3)) call AddMeshOptional(CFD%MD,'NUT',err)
      if(CFD%OptVar(4)) call AddMeshOptional(CFD%MD,'CK',err)
      if(CFD%OptVar(5)) call AddMeshOptional(CFD%MD,'CV',err)
      if(CFD%OptVar(6)) call AddMeshOptional(CFD%MD,'AT',err)
      if(CFD%OptVar(7)) call AddMeshOptional(CFD%MD,'K',err)
      if(CFD%OptVar(8))then 
         call AddMeshOptional(CFD%MD,'CAP1',err)
         call AddMeshOptional(CFD%MD,'CAP2',err)
         call AddMeshOptional(CFD%MD,'CAP3',err)
      endif
      if(CFD%OptVar(9)) then 
         call AddMeshOptional(CFD%MD,'VORT1',err)
         call AddMeshOptional(CFD%MD,'VORT2',err)
         call AddMeshOptional(CFD%MD,'VORT3',err)
      endif       
      if(CFD%OptVar(10))then
         call AddMeshOptional(CFD%MD,'GRADS12',err)
         call AddMeshOptional(CFD%MD,'GRADS13',err)
         call AddMeshOptional(CFD%MD,'GRADS23',err)
      endif     
      if(CFD%OptVar(11)) call AddMeshOptional(CFD%MD,'DIV',err)
      
      if(CFD%OptVar(12)) call AddMeshOptional(CFD%MD,'CTRL',err)

! TENSION SUPERFICIELLE 
      CFD%gamma    = gamma
      CFD%RecType  = trim(RecType)

! MISE-A-JOURS DE LA PSEUDO-CONCENTRATION
      CFD%LEVEL       = LEVEL
      CFD%eps         = eps 
      CFD%FDIFFTOL    = FDIFFTOL
      CFD%FDISP       = 0.0d0

! SIMULATION DES GRANDES ECHELLES
! CAS DYNAMIQUE
      
      if(LES) then
! ALLOCATION
         CFD%CDPhiType = 'P1LAGR'
         CFD%CDLENGTH  = nbGeoNode
         CFD%degCD     = 1

         allocate(CFD%CD0(CFD%CDLENGTH), stat=err)
         if(err==0) allocate(CFD%CD1(CFD%CDLENGTH), stat=err)
         if(err==0) allocate(CFD%CDk(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%nuTurbk(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%dnuTurbk(ELDOF,CFD%nbGauss3D),stat=err)
         if(thermic)then
            if(err==0) allocate(CFD%aTurbk(CFD%nbGauss3D), stat=err)
            if(err==0) 
     &         allocate(CFD%daTurbk(ELDOF,CFD%nbGauss3D), stat=err)
         endif
         if(err==0) 
     &      call newPhi
     &      (
     &      CFD%Gauss3D, CFD%nbGauss3D, trim(CFD%CDPhiType), CFD%PhiCD, 
     &      CFD%nbPhiCD, err
     &      )
         if(err==0) allocate(CFD%CD(CFD%nbPhiCD), stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         CFD%LES       = LES
         CFD%EddyType  = EddyType
         CFD%delta     = delta
         CFD%Cd0       = Cs
         CFD%Cd1       = Cs
         CFD%Prt       = Prt
         CFD%alpha     = 2.0d0

! CAS SANS LES
      else
         CFD%LES       = LES
         CFD%EddyType  = EddyType
         CFD%delta     = 0.0d0
         CFD%Prt       = 1.0d0
         CFD%CDLENGTH  = 0
         CFD%degCD     = 0
         CFD%nbPhiCD   = 0
         CFD%alpha     = 0.0d0

         nullify(CFD%Cd0)
         nullify(CFD%Cd1)
         nullify(CFD%Cdk)
         nullify(CFD%PhiCD)
         nullify(CFD%CD)
         nullify(CFD%aTurbk)
         nullify(CFD%daTurbk)
         nullify(CFD%nuTurbk)
         nullify(CFD%dnuTurbk)
      endif

! STABILISATION DES EQUATIONS 
      CFD%UStabilize = UStabilize
      CFD%TStabilize = TStabilize
      CFD%FStabilize = FStabilize
      CFD%PStabilize = PStabilize

      CFD%UstabType  = UstabType
      CFD%TstabType  = TstabType
      CFD%FstabType  = FstabType
      CFD%PstabType  = PstabType

! DERIVATION DE GATEAUX
      CFD%dU = dU

! ALLOCATION DES TABLES NECESSAIRE POUR LA CONSTRUCTION DES RESIDUS
! CORRESPONANCE SYSTEME GLOBAL-LOCAL
      allocate(CFD%elVertInd(elNbVert), stat=err)
      if(err==0) allocate(CFD%elVert(3,elNbVert), stat=err)
      if(err==0) allocate(CFD%elNumbr(ELDOF), stat=err)


! POUR LA CONSTRUCTION DES RESIDUS
      if(err==0) allocate(CFD%Gauss3DK(3,CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%Forcek(3,CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%DForcek(3,ELDOF,CFD%nbGauss3D), stat=err)

! LES PROPRIETES PHYSIQUES DU FLUIDE 1
      if(err==0) allocate(CFD%rhok1(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%muk1(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%dmuk1(ELDOF,CFD%nbGauss3D), stat=err)

! LES PROPRIETES PHYSIQUES DU FLUIDE 2
      if(err==0) allocate(CFD%rhok2(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%muk2(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%dmuk2(ELDOF, CFD%nbGauss3D), stat=err)
      
! LES PROPRIETES PHYSIQUES GLOBALES
      if(err==0) allocate(CFD%ArhoMassU(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%ArhoConvU(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%AmuDiffU(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%AGravity(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%ACentrifugal(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%ACoriolis(CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%AdmuDiffU(ELDOF, CFD%nbGauss3D), stat=err) 

! POUR L'INTERPOLATION DES VARIABLES
! LA VITESSE
      if(err==0) allocate(CFD%DUDT(UELDOF), stat=err) 
      if(err==0) allocate(CFD%DUkDT(3,CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%U(UELDOF), stat=err)
      if(err==0) allocate(CFD%Ui(UELDOF), stat=err)
      if(err==0) allocate(CFD%Uii(UELDOF), stat=err)
      if(err==0) allocate(CFD%UHalf(UELDOF), stat=err)
      if(err==0) allocate(CFD%Uk(3,CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%UHalfk(3,CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%GradUk(3,3,CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%GammaUk(3,3,CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%OmegaUk(3,3,CFD%nbGauss3D), stat=err)
      if(err==0) allocate(CFD%DivGammaUk(3,CFD%nbGauss3D), stat=err)

      if(err==0) call newPhi
     &  (
     &  CFD%Gauss3D, CFD%nbGauss3D, UPhiType, CFD%PhiU, CFD%nbPhiU, err
     &  )

      if(err==0) call newGradPhi
     &  (
     &  CFD%Gauss3D, CFD%nbGauss3D, UPhiType, CFD%GradPhiU, CFD%nbPhiU, 
     &  err
     &  )

      if(err==0) call newGradPhi
     &  (
     &  CFD%Gauss3D, CFD%nbGauss3D, UPhiType, CFD%BkGradPhiU, 
     &  CFD%nbPhiU, err
     &  )

      if(err==0) call newHesPhi
     &  (
     &  CFD%Gauss3D, CFD%nbGauss3D, UPhiType, CFD%HesPhiU, CFD%nbPhiU, 
     &  err
     &  )

      if(err==0) call newHesPhi
     &  (
     &  CFD%Gauss3D, CFD%nbGauss3D, UPhiType, CFD%BkHesPhiU, CFD%nbPhiU, 
     &  err
     &  )

! LA TEMPERATURE
      if(thermic) then 
         if(err==0) allocate(CFD%DTDT(TELDOF), stat=err)
         if(err==0) allocate(CFD%DTkDT(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%DivGradTk(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%T(TELDOF), stat=err)
         if(err==0) allocate(CFD%Ti(TELDOF), stat=err)
         if(err==0) allocate(CFD%Tii(TELDOF), stat=err)
         if(err==0) allocate(CFD%Tk(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%GradTk(3,CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%Cvk1(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%Ckk1(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%Cvk2(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%Ckk2(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%dCkk1(ELDOF,CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%dCkk2(ELDOF,CFD%nbGauss3D), stat=err)                 
         if(err==0) allocate(CFD%ArhoCvMassT(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%ArhoCvConvT(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%ACkDiffT(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%AViscDiss(CFD%nbGauss3D), stat=err)
         if(err==0) 
     &   allocate(CFD%AdCkDiffT(ELDOF,CFD%nbGauss3D), stat=err)
         if(err==0) 
     &   allocate(CFD%AdViscDiss(ELDOF,CFD%nbGauss3D), stat=err)      

         if(err==0) call newPhi
     &     (
     &     CFD%Gauss3D, CFD%nbGauss3D, TPhiType, CFD%PhiT, CFD%nbPhiT, 
     &     err
     &     )

         if(err==0) call newGradPhi
     &   (
     &   CFD%Gauss3D, CFD%nbGauss3D, TPhiType, CFD%GradPhiT, CFD%nbPhiT, 
     &   err
     &   )

         if(err==0) call newGradPhi
     &   (
     &   CFD%Gauss3D, CFD%nbGauss3D, TPhiType, CFD%BkGradPhiT, 
     &   CFD%nbPhiT, err
     &   )

         if(err==0) call newHesPhi
     &   (
     &   CFD%Gauss3D, CFD%nbGauss3D, TPhiType,  CFD%HesPhiT, CFD%nbPhiT, 
     &   err
     &   )

         if(err==0) call newHesPhi
     &   (
     &   CFD%Gauss3D, CFD%nbGauss3D, TPhiType, CFD%BkHesPhiT, 
     &   CFD%nbPhiT, err
     &   )

      else
         CFD%nbPhiT = 0
      endif 

! LA PSEUDO-CONCENTRATION
      CFD%NBUTFPSTAR = 0
      CFD%nbKappa    = 0
      CFD%nbPhiF     = 0
      if(multiPhase) then 
         CFD%NBUTFPSTAR = nbDOF
         if(err==0) allocate(CFD%DFDT(FELDOF), stat=err)
         if(err==0) allocate(CFD%DFkDT(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%F(FELDOF), stat=err)
         if(err==0) allocate(CFD%FHat(FELDOF), stat=err)
         if(err==0) allocate(CFD%Fi(FELDOF), stat=err)
         if(err==0) allocate(CFD%Fii(FELDOF), stat=err)
         if(err==0) allocate(CFD%Fk(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%FHatk(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%GradFk(3,CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%HesFk(3,3,CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%UTFPSTAR(nbDOF), stat=err)
         if(err==0) allocate(CFD%ASurfTens(CFD%nbGauss3D), stat=err)
         if(err==0) allocate(CFD%SignedDist(nbNode), stat=err)
         
! PARI
         CFD%maxIsoCoord = nbNode
         if(err==0) allocate(CFD%ISOCoord(3,CFD%maxIsoCoord), stat=err)
         
         if(err==0) call newPhi
     &     (
     &     CFD%Gauss3D, CFD%nbGauss3D, 'P1LAGR', CFD%PhiP1, 
     &     CFD%nbPhiP1, err
     &     )

         if(err==0) call newPhi
     &     (
     &     CFD%Gauss3D, CFD%nbGauss3D, 'P2LAGR', CFD%PhiP2, CFD%nbPhiP2, 
     &     err
     &     )

         if(err==0) call newPhi
     &     (
     &     CFD%Gauss3D, CFD%nbGauss3D, FPhiType, CFD%PhiF, CFD%nbPhiF, 
     &     err
     &     )

         if(err==0) call newGradPhi
     &   (
     &   CFD%Gauss3D, CFD%nbGauss3D, FPhiType, CFD%GradPhiF, CFD%nbPhiF, 
     &   err
     &   )

         if(err==0) call newGradPhi
     &   (
     &   CFD%Gauss3D, CFD%nbGauss3D, FPhiType, CFD%BkGradPhiF, 
     &   CFD%nbPhiF, err
     &   )

         if(err==0) call newHesPhi
     &   (
     &   CFD%Gauss3D, CFD%nbGauss3D, FPhiType,  CFD%HesPhiF, CFD%nbPhiF, 
     &   err
     &   )

         if(err==0) call newHesPhi
     &   (
     &   CFD%Gauss3D, CFD%nbGauss3D, FPhiType,  CFD%BkHesPhiF, 
     &   CFD%nbPhiF, err
     &   )

         if(CFD%isSurfTens)then
! RECONSTRUCTION DU GRADIENT ET DU HESSIEN
            CFD%nbKappa = nbGeoNode
            if(err==0) allocate(CFD%kappa(nbGeoNode), stat=err)
            if(err==0) allocate(CFD%CapForce(3,nbGeoNode), stat=err)
            if(err==0) allocate(CFD%CapForcek(3,CFD%nbGauss3D),stat=err)
            if(err==0) allocate(CFD%GradFHat(3,nbGeoNode), stat=err)
            if(err==0) allocate(CFD%HesFHat(3,3,nbGeoNode), stat=err)
            if(err==0) allocate(CFD%CapForceCoef(3,ELDOF), stat=err)

            call DZEROS(nbGeoNode, CFD%kappa)
            call DZEROS(nbGeoNode, CFD%CapForce(1,:))
            call DZEROS(nbGeoNode, CFD%CapForce(2,:))
            call DZEROS(nbGeoNode, CFD%CapForce(3,:))
         endif
      endif 

! LA PRESSION
      if(err==0) allocate(CFD%P(PELDOF), stat=err)
      if(err==0) allocate(CFD%GradPk(3,CFD%nbGauss3D), stat=err)

      if(err==0) call newPhi
     &  (
     &  CFD%Gauss3D, CFD%nbGauss3D, PPhiType, CFD%PhiP, CFD%nbPhiP, err
     &  )

      if(err==0) call newGradPhi
     &  (
     &  CFD%Gauss3D, CFD%nbGauss3D, PPhiType, CFD%GradPhiP, CFD%nbPhiP, 
     &  err
     &  )

      if(err==0) call newGradPhi
     &  (
     &  CFD%Gauss3D, CFD%nbGauss3D, PPhiType, CFD%BkGradPhiP, 
     &  CFD%nbPhiP, err
     &  )

! LE SYSTEME ELEMENTAIRE
! LA MATRICE
      if(err==0) allocate(CFD%elMat(ELDOF,ELDOF), stat=err)

! LE MEMBRE DE DROITE
      if(err==0) allocate(CFD%elRHS(ELDOF), stat=err)

! LES VARIABLES
      if(err==0) allocate(CFD%eldUTFP(ELDOF), stat=err)
      if(err==0) allocate(CFD%R(ELDOF), stat=err)
      if(err==0) allocate(CFD%B(ELDOF), stat=err)

      do i = 1, ELDOF
         CFD%R(i) = i
      enddo

! DOIT ETRE A LA FIN DES ALLOCATION
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif 
! FIN DU BLOC D'ALLOCATION

! STRATEGIE INTERNE DE RESOLUITON
! CONDENSATION STATIQUE DES BULLES
      if(isStaticCond(CFD%ED,err))then
         i = getNbCondDOF(CFD%ED,err)
!          allocate(CFD%SCEQNS(idum, ELDOF-idum+1,nbElement), stat=err)
         allocate(CFD%SCEQNS(i, ELDOF-i+1,2), stat=err)
         if(err /= 0) then 
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err,from, message)
            return
         endif
         CFD%SCEQNS = 0.0d0
      endif
        
      CFD%INITIALIZED   = .true.     
     
      err = OK()
      return
      end subroutine CFDInitialize
 !======================================================================!
!                                                                      !
!======================================================================!
      logical function isCFDInitialize(CFD)
      implicit none
! ARGUMENT(S)
      type(CFDData), intent(in)                 :: CFD

      isCFDInitialize = CFD%INITIALIZED
      return
      end function isCFDInitialize     
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine CFDFinalize(CFD,err)
      implicit none
! ARGUMENT(S)
      type(CFDData), intent(inout)              :: CFD
      integer, intent(out)                      :: err


! VERIFICATION
      if(.not. CFD%INITIALIZED)then
         err = OK()
         return
      endif

      if(associated(CFD%elVertInd))    deallocate(CFD%elVertInd)
      if(associated(CFD%elVert))       deallocate(CFD%elVert)
      if(associated(CFD%Cd0))          deallocate(CFD%Cd0)
      if(associated(CFD%Cd1))          deallocate(CFD%Cd1)
      if(associated(CFD%Cdk))          deallocate(CFD%Cdk)
      if(associated(CFD%CD))           deallocate(CFD%CD)
      if(associated(CFD%Forcek))       deallocate(CFD%Forcek) 
      if(associated(CFD%DivGammaUk))   deallocate(CFD%DivGammaUk) 
      if(associated(CFD%DUDT))         deallocate(CFD%DUDT)
      if(associated(CFD%DFDT))         deallocate(CFD%DFDT) 
      if(associated(CFD%DTDT))         deallocate(CFD%DTDT) 
      if(associated(CFD%rhok1))        deallocate(CFD%rhok1) 
      if(associated(CFD%Cvk1))         deallocate(CFD%Cvk1) 
      if(associated(CFD%Ckk1))         deallocate(CFD%Ckk1) 
      if(associated(CFD%dCkk2))        deallocate(CFD%dCkk2)
      if(associated(CFD%GradUk))       deallocate(CFD%GradUk)
      if(associated(CFD%GammaUk))      deallocate(CFD%GammaUk) 
      if(associated(CFD%OmegaUk))      deallocate(CFD%OmegaUk) 
      if(associated(CFD%GradPk))       deallocate(CFD%GradPk) 
      if(associated(CFD%dmuk1))        deallocate(CFD%dmuk1) 
      if(associated(CFD%muk1))         deallocate(CFD%muk1)
      if(associated(CFD%Uk))           deallocate(CFD%Uk) 
      if(associated(CFD%DUkDt))        deallocate(CFD%DUkDt) 
      if(associated(CFD%DTkDT))        deallocate(CFD%DTkDT)
      if(associated(CFD%DFkDT))        deallocate(CFD%DFkDT) 
      if(associated(CFD%GradFk))       deallocate(CFD%GradFk)
      if(associated(CFD%GradTk))       deallocate(CFD%GradTk) 
      if(associated(CFD%Fk))           deallocate(CFD%Fk)
      if(associated(CFD%FHatk))        deallocate(CFD%FHatk)
      if(associated(CFD%dmuk2))        deallocate(CFD%dmuk2)
      if(associated(CFD%muk2))         deallocate(CFD%muk2)
      if(associated(CFD%rhok2))        deallocate(CFD%rhok2)
      if(associated(CFD%Cvk2))         deallocate(CFD%Cvk2) 
      if(associated(CFD%Ckk2))         deallocate(CFD%Ckk2)
      if(associated(CFD%Tk))           deallocate(CFD%Tk)
      if(associated(CFD%F))            deallocate(CFD%F)
      if(associated(CFD%FHat))         deallocate(CFD%FHat)
      if(associated(CFD%CapForce))     deallocate(CFD%CapForce)
      if(associated(CFD%CapForcek))    deallocate(CFD%CapForcek)
      if(associated(CFD%CapForceCoef)) deallocate(CFD%CapForceCoef)
      if(associated(CFD%Fi))           deallocate(CFD%Fi)
      if(associated(CFD%Fii))          deallocate(CFD%Fii)
      if(associated(CFD%T))            deallocate(CFD%T)
      if(associated(CFD%Ti))           deallocate(CFD%Ti)
      if(associated(CFD%Tii))          deallocate(CFD%Tii)
      if(associated(CFD%P))            deallocate(CFD%P)
      if(associated(CFD%Uii))          deallocate(CFD%Uii)
      if(associated(CFD%Ui))           deallocate(CFD%Ui)
      if(associated(CFD%UHalf))        deallocate(CFD%UHalf)
      if(associated(CFD%UHalfk))       deallocate(CFD%UHalfk)
      if(associated(CFD%U))            deallocate(CFD%U)
      if(associated(CFD%Gauss3DK))     deallocate(CFD%Gauss3DK)
      if(associated(CFD%elMat))        deallocate(CFD%elMat)
      if(associated(CFD%eldUTFP))      deallocate(CFD%eldUTFP)
      if(associated(CFD%R))            deallocate(CFD%R)
      if(associated(CFD%B))            deallocate(CFD%B)
      if(associated(CFD%SCEQNS))       deallocate(CFD%SCEQNS)
      if(associated(CFD%elRHS))        deallocate(CFD%elRHS)
      if(associated(CFD%elNumbr))      deallocate(CFD%elNumbr)
      if(associated(CFD%UTFPSTAR))     deallocate(CFD%UTFPSTAR)
      if(associated(CFD%GradFHat))     deallocate(CFD%GradFHat)
      if(associated(CFD%HesFHat))      deallocate(CFD%HesFHat)
      if(associated(CFD%HesFk))        deallocate(CFD%HesFk)
      if(associated(CFD%DForcek))      deallocate(CFD%DForcek)
      if(associated(CFD%nuTurbk))      deallocate(CFD%nuTurbk)
      if(associated(CFD%dnuTurbk))     deallocate(CFD%dnuTurbk)
      if(associated(CFD%aTurbk))       deallocate(CFD%aTurbk)
      if(associated(CFD%daTurbk))      deallocate(CFD%daTurbk)
      if(associated(CFD%DivGradTk))    deallocate(CFD%DivGradTk)
      if(associated(CFD%kappa))        deallocate(CFD%kappa)
      if(associated(CFD%ArhoMassU))    deallocate(CFD%ArhoMassU)
      if(associated(CFD%ArhoConvU))    deallocate(CFD%ArhoConvU)
      if(associated(CFD%AmuDiffU))     deallocate(CFD%AmuDiffU)
      if(associated(CFD%AdmuDiffU))    deallocate(CFD%AdmuDiffU)
      if(associated(CFD%ArhoCvMassT))  deallocate(CFD%ArhoCvMassT)
      if(associated(CFD%ArhoCvConvT))  deallocate(CFD%ArhoCvConvT)
      if(associated(CFD%ACkDiffT))     deallocate(CFD%ACkDiffT)
      if(associated(CFD%AdCkDiffT))    deallocate(CFD%AdCkDiffT)
      if(associated(CFD%AGravity))     deallocate(CFD%AGravity)
      if(associated(CFD%ACoriolis))    deallocate(CFD%ACoriolis)
      if(associated(CFD%ACentrifugal)) deallocate(CFD%ACentrifugal)
      if(associated(CFD%ASurfTens))    deallocate(CFD%ASurfTens)
      if(associated(CFD%AViscDiss))    deallocate(CFD%AViscDiss)
      if(associated(CFD%SignedDist))   deallocate(CFD%SignedDist)
      if(associated(CFD%ISOCoord))     deallocate(CFD%ISOCoord)
      
      call delPhi(CFD%PhiU, err)
      call delPhi(CFD%PhiT, err)
      call delPhi(CFD%PhiF, err)
      call delPhi(CFD%PhiP, err)
      call delPhi(CFD%PhiCD, err)
      call delPhi(CFD%PhiP1, err)
      call delPhi(CFD%PhiP2, err)

      call delGradPhi(CFD%GradPhiU, err)
      call delGradPhi(CFD%GradPhiT, err)
      call delGradPhi(CFD%GradPhiF, err)
      call delGradPhi(CFD%GradPhiP, err)

      call delGradPhi(CFD%BkGradPhiU, err)
      call delGradPhi(CFD%BkGradPhiT, err)
      call delGradPhi(CFD%BkGradPhiF, err)
      call delGradPhi(CFD%BkGradPhiP, err)

      call delHesPhi(CFD%HesPhiU, err)
      call delHesPhi(CFD%BkHesPhiU, err)
      call delHesPhi(CFD%HesPhiT, err)
      call delHesPhi(CFD%BkHesPhiT, err)
      call delHesPhi(CFD%HesPhiF, err)
      call delHesPhi(CFD%BkHesPhiF, err)

      nullify(CFD%Gauss3D)
      nullify(CFD%Weight3D)
      nullify(CFD%OmegaUk)
      nullify(CFD%GammaUk)
      nullify(CFD%GradUk)
      nullify(CFD%Ckk1)
      nullify(CFD%dCkk2)
      nullify(CFD%Cvk1)
      nullify(CFD%rhok1)
      nullify(CFD%DTDT)
      nullify(CFD%DUDT)
      nullify(CFD%DivGammaUk)
      nullify(CFD%CD)
      nullify(CFD%Cdk)
      nullify(CFD%Cd0)
      nullify(CFD%Cd1)
      nullify(CFD%elVert)
      nullify(CFD%elVertInd)
      nullify(CFD%Forcek)
      nullify(CFD%DFDT)
      nullify(CFD%GradPk)
      nullify(CFD%dmuk1)
      nullify(CFD%muk1)
      nullify(CFD%Uk)
      nullify(CFD%DUkDt)
      nullify(CFD%DTkDT)
      nullify(CFD%DFkDT)
      nullify(CFD%GradFk)
      nullify(CFD%GradTk)
      nullify(CFD%Fk)
      nullify(CFD%FHatk)
      nullify(CFD%dmuk2)
      nullify(CFD%muk2)
      nullify(CFD%rhok2)
      nullify(CFD%Cvk2)
      nullify(CFD%Ckk2)
      nullify(CFD%Tk)
      nullify(CFD%F)
      nullify(CFD%FHat)
      nullify(CFD%CapForce)
      nullify(CFD%CapForcek)
      nullify(CFD%CapForceCoef)
      nullify(CFD%Fi)
      nullify(CFD%Fii)
      nullify(CFD%T)
      nullify(CFD%Ti)
      nullify(CFD%Tii)
      nullify(CFD%P)
      nullify(CFD%Uii)
      nullify(CFD%Ui)
      nullify(CFD%UHalf)
      nullify(CFD%UHalfk)
      nullify(CFD%U)
      nullify(CFD%Gauss3DK)
      nullify(CFD%elMat)
      nullify(CFD%eldUTFP)
      nullify(CFD%R)
      nullify(CFD%B)
      nullify(CFD%SCEQNS)
      nullify(CFD%elRHS)
      nullify(CFD%elNumbr)
      nullify(CFD%UTFPSTAR)
      nullify(CFD%GradFHat)
      nullify(CFD%HesFHat)
      nullify(CFD%HesFk)
      nullify(CFD%DForcek)
      nullify(CFD%nuTurbk)
      nullify(CFD%dnuTurbk)
      nullify(CFD%aTurbk)
      nullify(CFD%daTurbk)
      nullify(CFD%DivGradTk)
      nullify(CFD%kappa)
      nullify(CFD%ArhoMassU)
      nullify(CFD%ArhoConvU)
      nullify(CFD%AmuDiffU)
      nullify(CFD%AdmuDiffU)
      nullify(CFD%ArhoCvMassT)
      nullify(CFD%ArhoCvConvT)
      nullify(CFD%ACkDiffT)
      nullify(CFD%AdCkDiffT)
      nullify(CFD%AGravity)
      nullify(CFD%ACoriolis)
      nullify(CFD%ACentrifugal)
      nullify(CFD%ASurfTens)
      nullify(CFD%AViscDiss)
      nullify(CFD%ISOCoord)
      nullify(CFD%SignedDist)
      nullify(CFD%MD)
      nullify(CFD%ED)
      nullify(CFD%PD)
      nullify(CFD%TSD)
      nullify(CFD%QD)

      CFD%INITIALIZED = .false.

      err = OK()
      return
      end subroutine CFDFinalize    
!======================================================================!
!                                                                      !
!======================================================================!

!                 GESTION DE LA PSEUDO-CONCENTRATION                   !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FreeSurfUpdate(CFD, UTFP, mode, err, lbypass)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                 :: CFD
      double precision, dimension(:), intent(inout):: UTFP
      integer, intent(in)                          :: mode
      integer, intent(out)                         :: err
      logical, optional, intent(in)                :: lbypass

! VARIABLE(S)
      integer                                   :: FnbNode
      integer                                   :: nbNode
      integer, dimension(:), pointer            :: FNumbr     =>NULL()
      double precision, dimension(:,:), pointer :: Coord      =>NULL()
      integer                                   :: nbUnknown
      integer                                   :: i 
      integer                                   :: D
      double precision                          :: z
      double precision                          :: iso
      logical                                   :: bypass
      double precision                          :: Fi
      double precision                          :: FDIFF
      double precision                          :: ti, tf
      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = ''       
      
! INITIALISATION
      from = 'FreeSurfUpdate'
      
      call cpu_time(time=tf)
! VERIFICATIONS
      if(mode < 0 .or. mode >1)then
         err = DOMAIN_ERR()
         message = 'mode < 0 ou mode >1'
         call WriteErrMessage(err,from, message)
         return
      endif 

! CONTOUNEMENT DE LA STRUCTURE DE CONTROLE DE LA MISE-A-JOUR
      bypass = .false.
      if(present(lbypass)) bypass = lbypass
! ON RECCUPERE LA TABLE NUMER DE LA PSEUDO-CONCENTRATION
      call getMeshVarNumbr(CFD%MD, 'F', FNumbr, err)
      call getMeshCoord(CFD%MD, coord, err)
      FnbNode  = getMeshVarNbNode(CFD%MD, 'F', err)
      nbNode   = getMeshNbNode(CFD%MD, err)

      iso = getPseudoConcISO()

! ON FAIT APPEL ANN POUR FAIRE LE TRAVAIL 
      call signed_dist
     &   (
     &   CFD%nbIsoCoord, CFD%IsoCoord, nbNode, coord, CFD%SignedDist, 
     &   err
     &   )
      if(err /= 0)then 
         err = FAILURE()
         call WriteErrMessage(err,from ,'signed_dist')
         return
      endif

! ENFIN L'INITIALISATION DE F, EN PRENANT SOIN DE NE PAS ECRASER
! LES CONDITIONS LIMITES ET INITIALES.
      nbUnknown = getMeshVarNbUnknown(CFD%MD,'',err)

! ANALYSE DE LA DEFORMATIONDE F
! L'ARGUMENT mode PERMET DE GERER LA MISE-A-JOUR DES CONDITIONS INITIALES
      FDIFF = 0.0d0
      do i = 1, FnbNode
         if(mode*FNumbr(i) <= nbUnknown)then
            Fi                = UTFP(FNumbr(i))
            z                 = Fi - iso
            z                 = sign(CFD%SignedDist(i), z)
            CFD%SignedDist(i) = PseudoConcentration(0,z,CFD%eps)
            FDIFF             = MAX(FDIFF, ABS(Fi - CFD%SignedDist(i)))
         endif
      enddo
      if(.not. bypass)then
         WRITE(IOS_STDOUT,'(a,E12.4)') "Diffusion de F      : ", FDIFF
      endif

! POSSIBILITE DE CHANGER LA TOLERANCE DYNAMIQUEMENT
      if((FDIFF > CFD%FDIFFTOL) .or. bypass)then
         if(.not. bypass) WRITE(IOS_STDOUT,'(A)') "Mise-a-jour de F"
         do i = 1, FnbNode
            if(mode*FNumbr(i) <= nbUnknown)then
               UTFP(FNumbr(i)) = CFD%SignedDist(i)
            endif
         enddo
      endif
            
      call cpu_time(time=tf)
      if(IOS_STATISTICS) 
     &  call runtime('Mise a jour de la surface libre', ti,tf)
     
      return
      end subroutine FreeSurfUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FreeSurfInitialize(CFD, UTFP, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)              :: CFD
      double precision, dimension(:), intent(in):: UTFP
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: FnbNode
      integer                                   :: nbNode
      integer, dimension(:), pointer            :: FNumbr     =>NULL()
      double precision, dimension(:,:), pointer :: Coord      =>NULL()
      integer                                   :: i 
      integer                                   :: j
      double precision                          :: z
      double precision                          :: iso
      double precision                          :: ti, tf

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = '' 
      
! INITIALISATION
      from = 'FreeSurfInitialize'
      
      call cpu_time(time=ti)
! ON RECCUPERE LA TABLE NUMER DE LA PSEUDO-CONCENTRATION
      call getMeshVarNumbr(CFD%MD, 'F', FNumbr, err)
      call getMeshCoord(CFD%MD, coord, err)
      FnbNode  = getMeshVarNbNode(CFD%MD, 'F', err)
      nbNode   = getMeshNbNode(CFD%MD, err)

      iso = getPseudoConcISO()

! ON FAIT APPEL ANN POUR FAIRE LE TRAVAIL 
      call signed_dist
     &   (
     &   CFD%nbIsoCoord, CFD%IsoCoord, nbNode, coord, CFD%SignedDist, 
     &   err
     &   )
      if(err /= 0)then 
         err = FAILURE()
         call WriteErrMessage(err,from ,'signed_dist')
         return
      endif

! ANALYSE DE LA DEFORMATIONDE F
! L'ARGUMENT mode PERMET DE GERER LA MISE-A-JOUR DES CONDITIONS INITIALES
      do i = 1, FnbNode
         j = FNumbr(i)
         z = UTFP(j) - iso
         z = sign(CFD%SignedDist(i), z)
         CFD%UTFPSTAR(j) = PseudoConcentration(0,z,CFD%eps)
      enddo
          
      call cpu_time(time=tf)
      if(IOS_STATISTICS) 
     &  call runtime('Initialisation de la surface libre', ti,tf)
     
      return
      end subroutine FreeSurfInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FreeSurfLocalize(CFD, UTFP, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)              :: CFD
      double precision, dimension(:), intent(in):: UTFP
      integer                                   :: err

! CONSTANTE(S)
      integer, parameter                        :: ISOFILE   = 19
      integer, parameter                        :: NODEFILE  = 23
      integer, parameter                        :: SCRATCHFILE = 22

! VARIABLE(S)
      character(len=16)                         :: ISOFilename  = ""

      integer                                   :: LBND
      integer                                   :: UBND

      double precision, dimension(:,:), pointer :: SCoord     =>NULL()
      integer                                   :: nbSNode
      integer, dimension(:,:), pointer          :: SConnect   =>NULL()
      integer                                   :: nbSElement 

      integer, dimension(:,:), pointer          :: elGraph
      integer                                   :: elNbEdge

      double precision, dimension(3)            :: ISOCoord

      integer                                   :: nbElement
      integer                                   :: nbNode

      type(EdgeGraph)                           :: G
      integer                                   :: nbEdge

      integer                                   :: e
      integer                                   :: k 
      integer                                   :: n 
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: v1
      integer                                   :: v2

      integer                                   :: nbPhiF
      integer                                   :: degF
      character(len=16)                         :: FPhiType
      double precision, dimension(:), pointer   :: PhiFi     =>NULL()
      double precision, dimension(:,:), pointer :: GradPhiF =>NULL()

      double precision, dimension(3)            :: xt
      double precision, dimension(3)            :: dxtdt
      double precision                          :: t
      double precision                          :: tol
      double precision                          :: Ft
      double precision                          :: Fv1
      double precision                          :: Fv2
      double precision, dimension(3)            :: GradF
      double precision                          :: dFtdt
      double precision                          :: ISO

      logical                                   :: ISOSUP
      logical                                   :: ISOINF
      double precision, dimension(3)            :: ddum
      double precision                          :: ti, tf
      double precision                          :: dist

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = '' 
      
! GESTION DU DEPASSEMENT DE MAXISOCOORD
      double precision, dimension(:,:), pointer :: ptrTmp       =>NULL()
      
! INITIALISATION
      from = 'FreeSurfLocalize'
      
      call cpu_time(time=ti)
! RECCUPERATION DE DONNEES SUR L'ELEMENT DE REFERENCE
      elNbEdge = getElNbEdge(CFD%ED, err)
      call getElEdgeGraph(CFD%ED, elGraph, err)

      FPhiType = getVarPhiType(CFD%ED,'F',err)
      degF  = getDegVar(CFD%ED, 'F', err)

      iso = getPseudoConcISO()
      
! RECUPERATION DE DONNEE DU MAILLAGE 
      nbNode = getMeshNbNode(CFD%MD, err)

! RAFFINEMENT DE L'ELEMENT DE REFERENCE
! ATTENTION : LE LEVEL DOIT ETRE 1 OU 2. SINON BOUM!!!!!
! IL FAUDRA AUGMENTER LA CAPACITE DE CFD%ISOCOORD...
      call RefineElement
     &  (
     &  CFD%ED, CFD%LEVEL, SCoord, nbSNode, SConnect, nbSElement,err
     &  )
      if(err /= 0) return

! CONSTRUCTION DU GRAPHE DU RAFFINEMENT
      call NewEdgeGraph(G, nbSNode, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
         return
      endif

      do e = 1, nbSElement
         do i = 1, elNbEdge
            v1 = SConnect(elGraph(1,i),e)
            v2 = SConnect(elGraph(2,i),e)

            call addEdge(G, v1, v2, err)
         enddo
      enddo

      nbEdge = getGraphNbEdge(G)

! FONCTIONS D'INTERPOLATION 
      call newPhi(FPhiType, PhiFi, nbPhiF, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
         return
      endif

      call newGradPhi(FPhiType, GradPhiF, nbPhif, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
         return
      endif


      CFD%nbISOCoord = 0
      tol = 1.0d1*epsilon(1.0d0)

! CALCUL DES POINTS TELS QUE F - ISO = 0.0D0
! HYPOTHESES:
!            1) F EST CONTINUE SUR CHAQUE ELEMENT.
!            2) EPS > TAILLE DES ELEMENTS PRES DE L'INTERFACE.
!            3) SI F /= CTE SUR UNE ARRETE (V1,V2) ET QU'IL EXISTE X SUR
!               CELLE-CI TEL QUE F(X) - 1/2 = 0, ALORS CE 0 EST UNIQUE 
!               ET DE MULTIPLICITE 1.
!

! PARCOURS DE TOUS LES ELEMENTS
      nbElement = getMeshNbElement(CFD%MD, err)

      do e = 1, nbElement
! ON VA CHERCHER LA NUMEROTATION LOCALE DE L'ELEMENT COURANT
         call getMeshElNumbr(CFD%MD,CFD%ED,e,CFD%elNumbr, err)

! ON VA CHERCHER LES SOMMETS DE L'ELEMENT COURANT
         call getMeshElVertex(CFD%MD,CFD%ED,e,CFD%elVert,err)

! POUR L'UTILISATION DU THEOREME DE LA VALEUR INTERMEDIAIRE
         ISOSUP = .false.
         ISOINF = .false.

! ACQUISITION DES COEFFICIENTS D'INTERPOLATION LOCAUX DE F
         call getElVarRange(CFD%ED, 'F', LBND, UBND, err)
         do i = LBND, UBND
            j = CFD%elNumbr(i)
            k = i - LBND + 1
            CFD%F(k) = UTFP(j)

! POUR L'UTILISATION DU THEOREME DE LA VALEUR INTERMEDIAIRE
            if(CFD%F(k) <= ISO + tol) ISOINF = .true.
            if(CFD%F(k) >= ISO - tol) ISOSUP = .true.
         enddo

! SI ON NE PEUT PAS UTILISER LE THEOREME DE LA VALEUR INTERMEDIAIRE
! POUR GARANTIR LA PRESENCE D'UN ZERO, ON REJETTE L'ELEMENT.
         if(ISOINF .and. ISOSUP)then
! INITIALISATION DU PARCOURS DU GRAPHE DU RAFFINEMENT
            call POPEdgeInit(G,err)

! LE PARCOURS PROPREMENT DIT
            do k = 1, nbEdge
               call POPEdge(G,v1,v2,err)
! SOMMET 1
               call evalPhi(SCoord(:,v1), FPhiType, PhiFi ,err)
               call evalVar(CFD%F, PhiFi, nbPhiF, Fv1, err)
               Fv1 = Fv1 - iso

               if(ABS(Fv1) <= tol)then
                  call El2ElK(SCoord(:,v1), CFD%elVert, ISOCoord,err)

                  if(CFD%nbISOCoord >= CFD%maxIsoCoord) then 
                     allocate(ptrTmp(3,CFD%maxIsoCoord+nbNode),stat=err)
                     if(err/=0)then
                        message = 'memoire insuffisante'
                        call WriteErrMessage(err,from, message)
                        return
                     endif
                     do i = 1, CFD%maxIsoCoord
                        ptrTmp(:,i) = CFD%IsoCoord(:,i)
                     enddo
                     deallocate(CFD%IsoCoord)
                     CFD%IsoCoord => ptrTmp
                     CFD%maxIsoCoord = CFD%maxIsoCoord+nbNode
                     nullify(ptrTmp)
                  endif 
 
! GESTION DES DOUBLONS, C'EST LOURD, MAIS JE N'AI PAS MIEUX POUR LE MOMENT. 
                  dist = 1.0d0
                  i = 0
                  do while(dist > tol .and. i < CFD%nbIsoCoord)
                     i = i + 1 
                     ddum(1) = abs(CFD%IsoCoord(1,i)-ISOCoord(1))
                     if(ddum(1)<=tol)then
                        ddum(2:3)=abs(CFD%IsoCoord(2:3,i)-ISOCoord(2:3))
                        dist = min(dist,maxval(ddum))
                     endif
                  enddo 
                  if(dist > tol)then
                     CFD%nbISOCoord = CFD%nbISOCoord + 1
                     CFD%IsoCoord(1:3, CFD%nbISOCoord) =
     &               (/ISOCoord(1), ISOCoord(2), ISOCoord(3)/)
                  endif
               endif 

! SOMMET 2
               call evalPhi(SCoord(:,v2), FPhiType, PhiFi ,err)
               call evalVar(CFD%F, PhiFi, nbPhiF, Fv2, err)
               Fv2 = Fv2 - iso

               if(ABS(Fv2) <= tol)then
                  call El2ElK(SCoord(:,v2), CFD%elVert, ISOCoord,err)

                  if(CFD%nbISOCoord >= CFD%maxIsoCoord) then 
                     allocate(ptrTmp(3,CFD%maxIsoCoord+nbNode),stat=err)
                     if(err/=0)then
                        message = 'memoire insuffisante'
                        call WriteErrMessage(err,from, message)
                        return
                     endif
                     do i = 1, CFD%maxIsoCoord
                        ptrTmp(:,i) = CFD%IsoCoord(:,i)
                     enddo
                     deallocate(CFD%IsoCoord)
                     CFD%IsoCoord => ptrTmp
                     CFD%maxIsoCoord = CFD%maxIsoCoord+nbNode
                     nullify(ptrTmp)
                  endif
                  
! GESTION DES DOUBLONS, C'EST LOURD, MAIS JE N'AI PAS MIEUX POUR LE MOMENT.
                  dist = 1.0d0
                  i = 0
                  do while(dist > tol .and. i < CFD%nbIsoCoord)
                     i = i + 1 
                     ddum(1) = abs(CFD%IsoCoord(1,i)-ISOCoord(1))
                     if(ddum(1)<=tol)then
                        ddum(2:3)=abs(CFD%IsoCoord(2:3,i)-ISOCoord(2:3))
                        dist = min(dist,maxval(ddum))
                     endif
                  enddo 
                  if(dist > tol)then
                     CFD%nbISOCoord = CFD%nbISOCoord + 1
                     CFD%IsoCoord(1:3, CFD%nbISOCoord) =
     &               (/ISOCoord(1), ISOCoord(2), ISOCoord(3)/)
                  endif
               endif 

! ON UTILISE LE THEOREME DE LA VALEUR INTERMEDIAIRE.
               if(MIN(Fv1,Fv2) < tol .and. MAX(Fv1,Fv2) > tol)then
! MINI NEWTON
! INITIALISATION
                  n     = 0
                  t     = 0.5d0
                  xt    = (1.0d0-t)*SCoord(:,v1) + SCoord(:,v2)*t
                  dxtdt = SCoord(:,v2) - SCoord(:,v1)

! EVALUATION DE Ft = F(xt) = F(t*v2 + (1-t)*v1)
                  call evalPhi(xt, FPhiType, PhiFi ,err)
                  call evalVar(CFD%F, PhiFi, nbPhiF, Ft, err)
                  Ft = Ft - ISO

                  do while(ABS(Ft) > tol .and. n <= 10 .and. 
     &                     0.0d0 < t     .and. t < 1.0d0    )
                     n = n + 1

! EVALUATION DE GradF = (dFdx, dFdy, dFdz)^T
                     call evalGradPhi
     &               (
     &               xt, FPhiType, GradPhiF, err
     &               )

                     call evalGradVar
     &               (
     &               CFD%F, GradPhiF, nbPhiF, GradF, err
     &               )


! EVALUATION DE dFtdt = <GradF, dxtdt> 
                     dFtdt = GradF(1)*dxtdt(1) +
     &                       GradF(2)*dxtdt(2) +
     &                       GradF(3)*dxtdt(3)

! PRECAUTION 
                     if(ABS(dFtdt) < 1.0d1*epsilon(1.0d0))then
                        dFtdt = sign(1.0d-8,dFtdt)
                     endif

! MISE-A-JOURS DE t 
                     t = t - Ft/dFtdt

! MISE-A-JOURS DE xt
                     xt = (1.0d0-t)*SCoord(:,v1) + SCoord(:,v2)*t

! EVALUATION DE Ft
                     call evalPhi(xt, FPhiType, PhiFi ,err)
                     call evalVar(CFD%F, PhiFi, nbPhiF, Ft, err)
                     Ft = Ft - iso
                  enddo

                  if(ABS(Ft) <= tol .and. t > 0.0d0 .and. t < 1.0d0)then
                     call El2ElK(xt, CFD%elVert, ISOCoord, err)

                     if(CFD%nbISOCoord >= CFD%maxIsoCoord) then 
                        allocate
     &                  (ptrTmp(3,CFD%maxIsoCoord+nbNode),stat=err)
                        if(err/=0)then
                           message = 'memoire insuffisante'
                           call WriteErrMessage(err,from, message)
                           return
                        endif
                        do i = 1, CFD%maxIsoCoord
                           ptrTmp(:,i) = CFD%IsoCoord(:,i)
                        enddo
                        deallocate(CFD%IsoCoord)
                        CFD%IsoCoord => ptrTmp
                        CFD%maxIsoCoord = CFD%maxIsoCoord+nbNode
                        nullify(ptrTmp)
                     endif

! GESTION DES DOUBLONS, C'EST LOURD, MAIS JE N'AI PAS MIEUX POUR LE MOMENT. 
                     dist = 1.0d0
                     i = 0
                     do while(dist > tol .and. i < CFD%nbIsoCoord)
                        i = i + 1 
                        ddum(1) = abs(CFD%IsoCoord(1,i)-ISOCoord(1))
                        if(ddum(1)<=tol)then
                           ddum(2:3)=
     &                     abs(CFD%IsoCoord(2:3,i)-ISOCoord(2:3))
                           dist = min(dist,maxval(ddum))
                        endif
                     enddo 
                     if(dist > tol)then
                        CFD%nbISOCoord = CFD%nbISOCoord + 1
                        CFD%IsoCoord(1:3, CFD%nbISOCoord) =
     &                  (/ISOCoord(1), ISOCoord(2), ISOCoord(3)/)
                     endif
                  endif
               endif
            enddo
         endif
      enddo       
      call cpu_time(time=tf)
      if(IOS_STATISTICS) 
     &  call runtime('Localisation de la surface libre', ti,tf)
     
! DESALLOCATION
      call delPhi(PhiFi, err)
      call delGradPhi(GradPhiF, err)

      call delEdgeGraph(G,err)

      deallocate(SCoord)
      nullify(SCoord)

      deallocate(SConnect)
      nullify(SConnect)

      return
      end subroutine FreeSurfLocalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CapForceLinFitting(CFD, UTFP, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)              :: CFD
      double precision, dimension(:), intent(in):: UTFP
      integer                                   :: err

! VARIABLE 
      double precision, dimension(:), pointer   :: Dist      => NULL()
      double precision, dimension(:,:), pointer :: SamplePt  => NULL()
      integer                                   :: nbElement
      integer                                   :: nbGeoNode
      integer                                   :: elNbVert
      integer                                   :: i
      integer                                   :: k
      integer                                   :: e
      double precision                          :: FBary
      double precision, dimension(3)            :: GradF
      double precision, dimension(3,3)          :: HesF
      double precision, dimension(:), pointer   :: Phi
      integer                                   :: deg
      integer                                   :: nbPhi
      character(len=16)                         :: PhiType
      double precision, dimension(3)            :: Barycenter
      double precision                          :: ISO
      integer                                   :: FnbNode
      integer, dimension(:), pointer            :: FNumbr     =>NULL()

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = ''  
      
! INITIALISATION
      from = 'CapForceLinFitting'
      
! CONSTRUCTION DE F
      call FreeSurfLocalize(CFD, UTFP, err)
      call FreeSurfInitialize(CFD, UTFP, err)
      
! SI IL N'Y A PAS DE TENSION SUPERFICIELLE
      if(.not. CFD%isSurfTens)then
         err = OK()
         return
      endif

! RECCUPERATION DES INFOS NECESSAIRES
      nbElement = getMeshNbElement(CFD%MD,err)
      nbGeoNode = getMeshNbGeoNode(CFD%MD,err)
      elNbVert  = getElNbVert(CFD%ED,err)
      deg       = getDegVar(CFD%ED,'F',err)
      PhiType   = getVarPhiType(CFD%ED,'F',err)
      ISO       = getPseudoConcISO()

! ON RECCUPERE LA TABLE NUMER DE LA PSEUDO-CONCENTRATION
      call getMeshVarNumbr(CFD%MD, 'F', FNumbr, err)
      FnbNode  = getMeshVarNbNode(CFD%MD, 'F', err)

! ALLOCATION 
      call newPhi(PhiType,Phi,nbPhi,err)
      if(err==0) allocate(Dist(nbElement), stat=err)
      if(err==0) allocate(SamplePt(3,nbElement),stat=err)
      if(err /= OK())then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
      endif

! EVALUATION DE PHI AU BARYCENTRE DE L'ELEMENT DE REFERENCE
      Barycenter = getElBarycenter(CFD%ED, err)
      call evalPhi(Barycenter,PhiType,Phi,err)
      
! LISTE DES POINTS D'ECHANTILLONNAGE
      do e = 1, nbElement
         call getMeshElVertex(CFD%MD, CFD%ED, e, CFD%elVert, err)
         call El2ElK(Barycenter, CFD%elVert, SamplePt(:,e), err)
      enddo 

! RECONSTRUCTION DES DERIVEES A PARTIRE DE F
      call LinearDerivativeRecovery
     & (
     & CFD%QD, CFD%MD,CFD%ED,'F',CFD%RecType,CFD%UTFPSTAR,
     & CFD%GradFHat, CFD%HesFHat, err
     & )

! ON PASSE EN LINEAIRE
      call delPhi(Phi,err)
      if(err==OK()) call newPhi('P1LAGR',Phi,nbPhi,err)
      if(err /= OK())then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
      endif
      call evalPhi(Barycenter,'P1LAGR',Phi,err)

! REGRESSION LINEAIRE DE LA COURBURE
      do e = 1, nbElement
         call getMeshElVertInd(CFD%MD, CFD%ED, e, CFD%elVertInd, err)
         GradF = 0.0d0
         HesF  = 0.0d0

! EVALUATION DES DERIVEES AU BARYCENTRE (A LA MAIN)
         do i = 1, nbPhi
            k = CFD%elVertInd(i)
            GradF = GradF + CFD%GradFHat(:,k)*Phi(i)
            HesF  = HesF  + CFD%HesFHat(:,:,k)*Phi(i)
         enddo

         Dist(e) = Curvature(CFD%PD, GradF,HesF,CFD%eps)
      enddo 

      call LinearRegression(CFD%MD,CFD%ED,Dist,SamplePt,CFD%kappa,err)

! EVALUATION DE LA FORCE CAPILLAIRE
      do i = 1, nbGeoNode
         CFD%CapForce(:,i) = 
     &   CFD%gamma*CFD%kappa(i)*CFD%GradFHat(:,i)*DeltaDirac()
      enddo


! LIBERATION DE LA MEMOIRE
      deallocate(Dist)
      nullify(Dist)

      deallocate(SamplePt)
      nullify(SamplePt)

      call delPhi(Phi,err)

      err = OK()
      return
      end subroutine CapForceLinFitting      
!======================================================================!
!                                                                      !
!======================================================================!

!                 SIMULATION DES GRANDES ECHELLES                      !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine LESUpdate(CFD, UTFP, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)              :: CFD
      double precision, dimension(:), intent(in):: UTFP
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. CFD%LES)then
         err = OK()
         return
      endif

! AIGUILLAGE
      select case(trim(CFD%EddyType))
      case('PIOMELLI')
         call PiomelliUpdate(CFD, UTFP, err)

      case('GERMANO')
         call GermanoUpdate(CFD, UTFP, err)

      end select

      err = OK()
      return
      end subroutine LESUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PiomelliUpdate(CFD, UTFP, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)              :: CFD
      double precision, dimension(:), intent(in):: UTFP
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer, dimension(:), pointer            :: elList       =>NULL()
      integer, dimension(:), pointer            :: nodePtr      =>NULL()

      double precision, dimension(3,3)          :: CBijHat 
      double precision, dimension(3,3)          :: UiUjHat
      double precision, dimension(3,3)          :: SijHat
      double precision, dimension(3)            :: UiHat

      double precision, dimension(:,:,:),pointer:: Sij          =>NULL()
      double precision, dimension(:,:), pointer :: Ui           =>NULL()

      double precision, dimension(3,3)          :: CBijHatTmp
      double precision, dimension(3,3)          :: UiUjHatTmp
      double precision, dimension(3,3)          :: SijHatTmp
      double precision, dimension(3)            :: UiHatTmp

      double precision                          :: delta0       = 0.0d0
      double precision                          :: delta1       = 0.0d0

      integer                                   :: e
      integer                                   :: k 
      integer                                   :: i
      integer                                   :: j
      integer                                   :: l
      integer                                   :: n
      integer                                   :: FIND
      integer                                   :: LIND
      integer                                   :: elNbVert
      integer                                   :: nbGeoNode
      double precision                          :: ti,tf

      double precision, parameter               :: lambda = 2.0d0
      double precision                          :: elVol
      double precision                          :: Volume
      double precision                          :: CDTMP
      double precision                          :: jac
      double precision                          :: SijNorm

! FONCTION
      double precision, external                :: DNRM2

! POUR RESPECTER LES NOTATIONS DU BOUQUIN DE SAGAUT
      Sij => CFD%GammaUk
      Ui  => CFD%Uk

! RECUPERATION DU GRAPHE DES VOISINS
      nbGeoNode = getMeshNbGeoNode(CFD%MD,err)
      call getMeshNodeElement(CFD%MD,nodePtr, elList, err)

! RECUPERATION DE DONNEES SUR L'ELEMENT DE REFERENCE
      elNbVert = getElNbVert(CFD%ED,err)

! SAUVEGARDE DES COEFFICIENTS
      call DCOPY(CFD%CDLENGTH, CFD%CD0, 1, CFD%CD1, 1)

! DEBUT DE L'OPERATION DE FILTRAGE
      write(IOS_STDOUT,'(a)') 'Mise-a-jours de la viscosite turbulente'
      write(IOS_STDOUT,'(a)') 'Allez prendre un cafe...'
      write(IOS_STDOUT,'(a)')
      write(IOS_STDOUT,'(a)')
      call cpu_time(time=ti)

      do n = 1, nbGeoNode
         FIND = nodePtr(n)
         LIND = nodePtr(n + 1) - 1

         CBijHat = 0.0d0
         UiUjHat = 0.0d0
         UiHat   = 0.0d0
         SijHat  = 0.0d0

         delta0    = CFD%delta
         delta1    = lambda*delta0
         Volume    = 0.0d0

! FILTRAGE AVEC LE FILTRE CHAPEAU GENERALISE
         do l = FIND, LIND
            e = elList(l)

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(CFD%MD, CFD%ED, e, CFD%elVert, err)
            call getMeshElVertInd(CFD%MD, CFD%ED, e, CFD%elVertInd, err)
            call getMeshElNumbr(CFD%MD, CFD%ED, e, CFD%elNumbr, err)

! PREPARATION DE LA CONVOLUTION
! ON CALCUL LA MATRICE DE CHANGEMENT DE BASE VERS L'ELEMENT DE REFERENCE
            call BkMat(CFD%elVert, CFD%Bk, jac, err)
            CFD%absJac3D = abs(jac)

! INITIALISATION DU CHAMP DE VITESSE LOCALE
! LES COEFFICIENTS D'INTERPOLATION
            call getElVarCoef(CFD%ED,'U',CFD%elNumbr,UTFP,CFD%U,err)

! INTERPOLATION DU GARDIENTS DE U
            call evalBkGradPhi
     &      (
     &      CFD%Bk, CFD%GradPhiU, CFD%nbPhiU, CFD%nbGauss3D, 
     &      CFD%BkGradPhiU, err
     &      )

! INTERPOLATION DE U
            call evalVar
     &      (
     &      CFD%U, CFD%PhiU, CFD%nbPhiU, Ui, err
     &      )

! INTERPOLATION DU TENSEUR DE DEFORMATION
            call evalGammaVar
     &      (
     &      CFD%U, CFD%BkGradPhiU, CFD%nbPhiU, Sij, err
     &      )

! CONSTRUCTION DE DES COEFFICIENTS DYNAMIQUES AUX POINTS DE GAUSS
! RECCUPERATION DES COEFFICIENTS D'INTERPOLATION
            do i = 1, CFD%nbPhiCD
               j = CFD%elVertInd(i)
               CFD%CD(i) = CFD%CD1(j)
            enddo

! INTERPOLATION DES COEFFICIENTS DYNAMIQUES
            call evalVar
     &      (
     &      CFD%CD, CFD%PhiCD, CFD%nbPhiCD, CFD%CDk, err
     &      )

! INITIALISATION
            CBijHatTmp = 0.0d0
            UiUjHatTmp = 0.0d0
            SijHatTmp  = 0.0d0
            UiHatTmp   = 0.0d0
            elVol      = 0.0d0

! CONVOLUTION BASEE SUR LE FILTRE CHAPEAU GENERALISE
            do k = 1, CFD%nbGauss3D
               SijNorm = DFRONORM(3, Sij(:,:,k))

               CBijHatTmp = CBijHatTmp + 
     &         2.0d0*Delta0**2.0d0*CFD%CDk(k)*
     &         SijNorm*Sij(:,:,k)*CFD%weight3D(k)

               do i = 1, 3
                  UiUjHatTmp(:,i) = UiUjHatTmp(:,i) +
     &            Ui(i,k)*Ui(:,k)*CFD%weight3D(k)
               enddo

               UiHatTmp = UiHatTmp + 
     &         Ui(:,k)*CFD%weight3D(k)

               SijHatTmp = SijHatTmp + 
     &         Sij(:,:,k)*CFD%weight3D(k)

               elVol = elVol + CFD%weight3D(k)
            enddo

            CBijHat = CBijHat + CBijHatTmp*CFD%absJac3D
            UiUjHat = UiUjHat + UiUjHatTmp*CFD%absJac3D
            UiHat   = UiHat   + UiHatTmp*CFD%absJac3D
            SijHat  = SijHat  + SijHatTmp*CFD%absJac3D
            Volume  = Volume  + elVol*CFD%absJac3D
         enddo

         CBijHat = -1.0d0*CBijHat/Volume
         UiUjHat = UiUjHat/Volume
         UiHat   = UiHat/Volume
         SijHat  = SijHat/Volume

         CFD%CD0(n) = Piomelli(Delta1,SijHat,UiUjHat,UiHat,CBijHat,err)
      enddo 

! MOYENNE TEMPORELLE
!       call DSCAL(nbGeoNode, 0.5d0, CFD%CD0, 1)
!       call DAXPY(nbGeoNode, 0.5d0, CFD%CD1, 1, CFD%CD0,1)

      do n = 1, nbGeoNode
! CALCUL DE LA MOYENNE
        elVol = 0.0d0
        CDTMP = 0.0d0

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(CFD%MD, CFD%ED, e, CFD%elVert, err)
            call getMeshElVertInd(CFD%MD, CFD%ED, e, CFD%elVertInd, err)
            jac   = ABS(Jacobian(CFD%elVert,err))
            elVol = elVol + jac

! CONSTRUCTION DE DES COEFFICIENTS DYNAMIQUES AUX POINTS DE GAUSS
! RECCUPERATION DES COEFFICIENTS D'INTERPOLATION
            do i = 1, CFD%nbPhiCD
               j = CFD%elVertInd(i)
               CFD%CD(i) = CFD%CD0(j)
            enddo

! INTERPOLATION DES COEFFICIENTS DYNAMIQUES
            call evalVar
     &      (
     &      CFD%CD, CFD%PhiCD, CFD%nbPhiCD, CFD%CDk, err
     &      )
            
!  INTEGRATION
            do k = 1, CFD%nbGauss3D 
               CDTMP = CDTMP + CFD%CDk(k)*CFD%Weight3D(k)*jac
               elVol = elVol + CFD%Weight3D(k)*jac
            enddo
         enddo
         CFD%CD1(n) = CDTMP/elVol
      enddo 
      call DCOPY(nbGeoNode, CFD%CD1, 1, CFD%CD0,1)

      call cpu_time(time=tf)
      if(IOS_STATISTICS) 
     &  call runtime('M-A-J de la "constante" dynamique', ti,tf)

      nullify(Sij)
      nullify(Ui)

      err = OK()
      return
      end subroutine PiomelliUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GermanoUpdate(CFD, UTFP, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)              :: CFD
      double precision, dimension(:), intent(in):: UTFP
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer, dimension(:), pointer            :: elList       =>NULL()
      integer, dimension(:), pointer            :: nodePtr      =>NULL()

      double precision, dimension(3,3)          :: BijHat 
      double precision, dimension(3,3)          :: UiUjHat
      double precision, dimension(3,3)          :: SijHat
      double precision, dimension(3)            :: UiHat

      double precision, dimension(:,:,:),pointer:: Sij          =>NULL()
      double precision, dimension(:,:), pointer :: Ui           =>NULL()

      double precision, dimension(3,3)          :: BijHatTmp
      double precision, dimension(3,3)          :: UiUjHatTmp
      double precision, dimension(3,3)          :: SijHatTmp
      double precision, dimension(3)            :: UiHatTmp

      double precision                          :: delta0       = 0.0d0
      double precision                          :: delta1       = 0.0d0
      double precision                          :: SijNorm      = 0.0d0

      integer                                   :: e
      integer                                   :: k 
      integer                                   :: i
      integer                                   :: j
      integer                                   :: l
      integer                                   :: n
      integer                                   :: FIND
      integer                                   :: LIND
      integer                                   :: maxDeg
      integer                                   :: elNbVert
      integer                                   :: nbGeoNode
      double precision                          :: ti,tf

      double precision, parameter               :: lambda = 2.0d0
      double precision                          :: elVol
      double precision                          :: Volume
      double precision                          :: CDTMP
      double precision                          :: jac

! FONCTION
      double precision, external                :: DNRM2


! POUR RESPECTER LES NOTATIONS DU BOUQUIN DE SAGAUT
      Sij => CFD%GammaUk
      Ui  => CFD%Uk

! RECUPERATION DU GRAPHE DES VOISINS
      nbGeoNode = getMeshNbGeoNode(CFD%MD,err)
      call getMeshNodeElement(CFD%MD,nodePtr, elList, err)

! RECUPERATION DE DONNEES SUR L'ELEMENT DE REFERENCE
      elNbVert = getElNbVert(CFD%ED,err)

! SAUVEGARDE DES COEFFICIENTS
      call DCOPY(CFD%CDLENGTH, CFD%CD0, 1, CFD%CD1, 1)

! DEBUT DE L'OPERATION DE FILTRAGE
      write(IOS_STDOUT,'(a)') 'Mise-a-jours de la viscosite turbulente'
      write(IOS_STDOUT,'(a)') 'Allez prendre un cafe...'
      write(IOS_STDOUT,'(a)')
      write(IOS_STDOUT,'(a)')
      call cpu_time(time=ti)

      do n = 1, nbGeoNode

         BijHat  = 0.0d0
         UiUjHat = 0.0d0
         UiHat   = 0.0d0
         SijHat  = 0.0d0

         FIND = nodePtr(n)
         LIND = nodePtr(n + 1) - 1

         delta0    = CFD%delta
         delta1    = lambda*delta0
         Volume    = 0.0d0

! FILTRAGE AVEC LE FILTRE CHAPEAU GENERALISE
         do l = FIND, LIND
            e = elList(l)

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(CFD%MD, CFD%ED, e, CFD%elVert, err)
            call getMeshElVertInd(CFD%MD, CFD%ED, e, CFD%elVertInd, err)
            call getMeshElNumbr(CFD%MD, CFD%ED, e, CFD%elNumbr, err)

! PREPARATION DE LA CONVOLUTION
! ON CALCUL LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(CFD%elVert, CFD%Bk, jac, err)
            CFD%absJac3D = abs(jac)

! INITIALISATION DU CHAMP DE VITESSE LOCALE
! LES COEFFICIENTS D'INTERPOLATION
            call getElVarCoef(CFD%ED,'U',CFD%elNumbr,UTFP,CFD%U,err)

! INTERPOLATION DES GRADIENTS DE U
            call evalBkGradPhi
     &      (
     &      CFD%Bk, CFD%GradPhiU, CFD%nbPhiU, CFD%nbGauss3D, 
     &      CFD%BkGradPhiU, err
     &      )

! INTERPOLATION DE U
            call evalVar(CFD%U, CFD%PhiU, CFD%nbPhiU, Ui ,err)

! INTERPOLATION DU TENSEUR DE DEFORMATION
            call evalGammaVar
     &      (
     &      CFD%U, CFD%BkGradPhiU, CFD%nbPhiU, Sij, err
     &      )


! INITIALISATION
            BijHatTmp  = 0.0d0
            UiUjHatTmp = 0.0d0
            SijHatTmp  = 0.0d0
            UiHatTmp   = 0.0d0
            elVol      = 0.0d0 

! CONVOLUTION BASEE SUR LE FILTRE CHAPEAU GENERALISE
            do k = 1, CFD%nbGauss3D
               SijNorm = DFRONORM(3, Sij(:,:,k))

               BijHatTmp = BijHatTmp + 
     &         2.0d0*Delta0**2.0d0*
     &         SijNorm*Sij(:,:,k)*CFD%weight3D(k)

               do i = 1, 3
                  UiUjHatTmp(:,i) = UiUjHatTmp(:,i) +
     &            Ui(i,k)*Ui(:,k)*CFD%weight3D(k)
               enddo

               UiHatTmp = UiHatTmp + 
     &         Ui(:,k)*CFD%weight3D(k)

               SijHatTmp = SijHatTmp + 
     &         Sij(:,:,k)*CFD%weight3D(k)

               elVol = elVol + CFD%weight3D(k)
            enddo

            BijHat  = BijHat  + BijHatTmp*CFD%absJac3D
            UiUjHat = UiUjHat + UiUjHatTmp*CFD%absJac3D
            UiHat   = UiHat   + UiHatTmp*CFD%absJac3D
            SijHat  = SijHat  + SijHatTmp*CFD%absJac3D
            Volume  = Volume  + elVol*CFD%absJac3D
         enddo

         BijHat  = -1.0d0*BijHat/Volume
         UiUjHat = UiUjHat/Volume
         UiHat   = UiHat/Volume
         SijHat  = SijHat/Volume

         CFD%CD0(n) = Germano(Delta1,SijHat,UiUjHat,UiHat,BijHat,err)
      enddo 

! MOYENNE TEMPORELLE
!       call DSCAL(nbGeoNode, 0.5d0, CFD%CD0, 1)
!       call DAXPY(nbGeoNode, 0.5d0, CFD%CD1, 1, CFD%CD0,1)

      do n = 1, nbGeoNode
! CALCUL DE LA MOYENNE
        elVol = 0.0d0
        CDTMP = 0.0d0

        do l = nodePtr(n), nodePtr(n+1) - 1
            e = elList(l)

! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(CFD%MD, CFD%ED, e, CFD%elVert, err)
            call getMeshElVertInd(CFD%MD, CFD%ED, e, CFD%elVertInd, err)
            jac   = ABS(Jacobian(CFD%elVert,err))
            elVol = elVol + jac

! CONSTRUCTION DE DES COEFFICIENTS DYNAMIQUES AUX POINTS DE GAUSS
! RECCUPERATION DES COEFFICIENTS D'INTERPOLATION
            do i = 1, CFD%nbPhiCD
               j = CFD%elVertInd(i)
               CFD%CD(i) = CFD%CD0(j)
            enddo

! INTERPOLATION DES COEFFICIENTS DYNAMIQUES
            call evalVar
     &      (
     &      CFD%CD, CFD%PhiCD, CFD%nbPhiCD, CFD%CDk, err
     &      )
            
!  INTEGRATION
            do k = 1, CFD%nbGauss3D
               CDTMP = CDTMP + CFD%CDk(k)*CFD%Weight3D(k)*jac
               elVol = elVol + CFD%Weight3D(k)*jac
            enddo
         enddo
         CFD%CD1(n) = CDTMP/elVol
      enddo 
      call DCOPY(nbGeoNode, CFD%CD1, 1, CFD%CD0,1)

      call cpu_time(time=tf)
      if(IOS_STATISTICS) 
     & call runtime('M-A-J de la "constante" dynamique', ti,tf)

      nullify(Sij)
      nullify(Ui)

      err = OK()
      return
      end subroutine GermanoUpdate      
!======================================================================!
!                                                                      !
!======================================================================!

!                 GESTION DES POINTS DE CONTROLE                       !

!======================================================================!
!                                                                      !
!======================================================================!
      logical function CFDCtrlPtUpdate(CFD, time, err)
      implicit none 
! ARGUMENTS
      type(CFDData), intent(inout)              :: CFD
      double precision, intent(in)              :: time
      integer, intent(out)                      :: err 


! MISE-A-JOURS DES POINTS DE CONTROLE DEFINISSANT LE DOMAINE FICTIF.
      CFDCtrlPtUpdate = MeshCtrlPtUpdate
     &  (
     &  CFD%MD, CFD%ED, time, err
     &  )

      err = OK()
      return
      end function CFDCtrlPtUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CtrlPtAssembly(CFD, UTFP, PERM, AMat, PMat, RHS, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                 :: CFD
      double precision, dimension(:), intent(in)   :: UTFP
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat      
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: e            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: pnumi        = 0
      integer                                   :: pnumj        = 0

      integer, dimension(:), pointer            :: CtrlPtEl    => NULL()
      integer, dimension(:), pointer            :: L1Numbr     => NULL()
      integer, dimension(:), pointer            :: L2Numbr     => NULL()
      integer, dimension(:), pointer            :: L3Numbr     => NULL()
      integer                                   :: LiNbNode
      
      double precision, dimension(:,:), pointer :: CtrlPtCoord => NULL()
      double precision, dimension(:,:), pointer :: CtrlPtVel   => NULL()      

      integer                                   :: AMatDim     = 0

      integer, dimension(:), pointer            :: PNumbr      => NULL()
      integer                                   :: PNbNode

      double precision, dimension(:), pointer   :: PhiU        => NULL()
      character(len=16)                         :: UPhiType
      integer                                   :: degU
      integer                                   :: nbPhiU
      integer                                   :: idum
      double precision, dimension(3)            :: Ustar
      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: xi


! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(CFD%MD,'',err)
      AMatDim    = getColDim (AMat)
      LiNbNode   = getMeshVarNbNode(CFD%MD, 'L', err)
      PNbNode    = getMeshVarNbNode(CFD%MD, 'P', err)

      call getMeshVarNumbr(CFD%MD, 'L1', L1Numbr, err)
      call getMeshVarNumbr(CFD%MD, 'L2', L2Numbr, err)
      call getMeshVarNumbr(CFD%MD, 'L3', L3Numbr, err)
      call getMeshVarNumbr(CFD%MD, 'P', PNumbr, err)
      call getMeshCtrlPtEl(CFD%MD, CtrlPtEl, err)
      call getMeshCtrlPtCoord(CFD%MD, CtrlPtCoord, err)
      call getMeshCtrlPtVel(CFD%MD, CtrlPtVel, err)

! ALLOCATION
      UPhiType = getVarPhiType(CFD%ED,'U',err)
      degU     = getDegVar(CFD%ED, 'U', err)

      call newPhi(UPhiType, PhiU, nbPhiU, err)

! DEBUT DE L'ASSEMBLAGE
      do m = 1, LiNbNode
         e = CtrlPtEl(m)
         x = CtrlPtCoord(1:3,m)
         Ustar = CtrlPtVel(1:3,m)

         if(isCtrlPtOn(CFD%MD,m))then
            call getMeshElNumbr(CFD%MD, CFD%ED, e, CFD%elNumbr, err)
            call getMeshElVertex(CFD%MD, CFD%ED, e, CFD%elVert, err)
            call elK2el(x, CFD%elVert, xi, err)
            call evalPhi(xi, UPhiType, PhiU, err)

! IMPOSITION DES CONDITIONS DE DIRICHLET AUX POINTS DE CONTROLES
            numi  = L1Numbr(m)
            pnumi = PERM(numi)
            RHS(pnumi) = RHS(pnumi) + Ustar(1)

            numi  = L2Numbr(m)
            pnumi = PERM(numi)
            RHS(pnumi) = RHS(pnumi) + Ustar(2)

            numi  = L3Numbr(m)
            pnumi = PERM(numi)
            RHS(pnumi) = RHS(pnumi) + Ustar(3)

! AJOUT DE KLU ET KLUT AU SYSTEME GLOBAL
            do n = 1, nbPhiU
! UL1
               numi  = L1Numbr(m)
               numj  = CFD%elNumbr(n)
               pnumi = PERM(numi)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)

                  call addMat(AMat, pnumi, pnumj, PhiU(n), err)
                  if(err /= OK()) stop
                  call addMat(AMat, pnumj, pnumi, PhiU(n), err)
                  if(err /= OK()) stop

                  RHS(pnumj) = RHS(pnumj)-UTFP(numi)*PhiU(n)
               endif
               RHS(pnumi) = RHS(pnumi) - UTFP(numj)*PhiU(n)

! VL2
               numi  = L2Numbr(m)
               numj  = CFD%elNumbr(n + nbPhiU)
               pnumi = PERM(numi)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)

                  call addMat(AMat, pnumi, pnumj, PhiU(n), err)
                  if(err /= OK()) stop
                  call addMat(AMat, pnumj, pnumi, PhiU(n), err)
                  if(err /= OK()) stop

                  RHS(pnumj) = RHS(pnumj)-UTFP(numi)*PhiU(n)
               endif
               RHS(pnumi) = RHS(pnumi) - UTFP(numj)*PhiU(n)

! WL3
               numi  = L3Numbr(m)
               numj  = CFD%elNumbr(n + 2*nbPhiU)
               pnumi = PERM(numi)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)

                  call addMat(AMat, pnumi, pnumj, PhiU(n), err)
                  if(err /= OK()) stop
                  call addMat(AMat, pnumj, pnumi, PhiU(n), err)
                  if(err /= OK()) stop

                  RHS(pnumj) = RHS(pnumj)-UTFP(numi)*PhiU(n)
               endif
               RHS(pnumi) = RHS(pnumi) - UTFP(numj)*PhiU(n)
            enddo

! PENALISATION
            numj  = L1Numbr(m) 
            pnumj = PERM(numj)

            call addMat(AMat, pnumj, pnumj, CFD%epsL, err)
            if(err /= OK()) stop

!                RHS(pnumj) = RHS(pnumj)-UTFP(numj)*CFD%epsL

            numj  = L2Numbr(m) 
            pnumj = PERM(numj)

            call addMat(AMat, pnumj, pnumj, CFD%epsL, err)
            if(err /= OK()) stop

!                RHS(pnumj) = RHS(pnumj)-UTFP(numj)*CFD%epsL

            numj  = L3Numbr(m) 
            pnumj = PERM(numj)

            call addMat(AMat, pnumj, pnumj, CFD%epsL, err)
            if(err /= OK()) stop

!                RHS(pnumj) = RHS(pnumj)-UTFP(numj)*CFD%epsL
         else
! POUR LES POINTS DE CONTROLES NON UTILISES
            numj  = L1Numbr(m) 
            pnumj = PERM(numj)
            call addMat(AMat, pnumj, pnumj, 1.0d0, err)
            if(err /= OK()) stop
            RHS(pnumj) = 0.0d0

            numj  = L2Numbr(m) 
            pnumj = PERM(numj)
            call addMat(AMat, pnumj, pnumj, 1.0d0, err)
            if(err /= OK()) stop
            RHS(pnumj) = 0.0d0

            numj  = L3Numbr(m) 
            pnumj = PERM(numj)
            call addMat(AMat, pnumj, pnumj, 1.0d0, err)
            if(err /= OK()) stop
            RHS(pnumj) = 0.0d0
         endif
      enddo 

! PENALISATION SUITE 
      do m = 1, PnbNode
         numj = PNumbr(m) 
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            call addMat(AMat, pnumj, pnumj, CFD%epsP, err)
            if(err /= OK()) stop

!              RHS(pnumj) = RHS(pnumj)-UTFP(numj)*CFD%epsP
         endif
      enddo

      call delPhi(PhiU, err)

      err = OK()
      return
      end subroutine CtrlPtAssembly
!======================================================================!
!                                                                      !
!======================================================================!

!                     SOUS ASSEMBLAGES DIVERS                          !

!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine DirCndAssembly(CFD,time,UTFP,PERM,AMat,PMat,RHS,err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                 :: CFD
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: UTFP
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i            = 0
!       integer                                   :: e            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: pnumi        = 0
      integer                                   :: pnumj        = 0

      integer, dimension(:), pointer            :: DNumbr      => NULL()
      integer                                   :: DNbNode 

      integer, dimension(:), pointer            :: UNumbr      => NULL()
      integer                                   :: UNbNode 

      integer, dimension(:), pointer            :: VNumbr      => NULL()
      integer                                   :: VNbNode 

      integer, dimension(:), pointer            :: WNumbr      => NULL()
      integer                                   :: WNbNode 
      
      double precision, dimension(:,:), pointer :: DirCndCoord => NULL()
      integer, dimension(:), pointer            :: DirCndTag   => NULL()
      integer, dimension(:), pointer            :: DirCndNodeNb=> NULL()

      integer                                   :: AMatDim     = 0

      integer                                   :: idum
      integer                                   :: tag
      integer                                   :: nodeNb
      double precision                          :: Q
      double precision, dimension(3)            :: Nx
      double precision, dimension(3)            :: x
      logical                                   :: LOZ


! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(CFD%MD,'',err)
      AMatDim = getColDim(AMat)

      DNbNode = getMeshVarNbNode(CFD%MD, 'D', err)
      call getMeshVarNumbr(CFD%MD, 'D', DNumbr, err)

      UNbNode = getMeshVarNbNode(CFD%MD, 'U', err)
      call getMeshVarNumbr(CFD%MD, 'U', UNumbr, err)

      VNbNode = getMeshVarNbNode(CFD%MD, 'V', err)
      call getMeshVarNumbr(CFD%MD, 'V', VNumbr, err)

      WNbNode = getMeshVarNbNode(CFD%MD, 'W', err)
      call getMeshVarNumbr(CFD%MD, 'W', WNumbr, err)
      
      call getMeshDirCndCoord(CFD%MD, DirCndCoord, err)
      call getMeshDirCndTag(CFD%MD, DirCndTag, err)
      call getMeshDirCndNodeNb(CFD%MD, DirCndNodeNb, err)

! ASSEMBLAGE
      do i = 1, DnbNode
         x      = DirCndCoord(1:3,i)
         tag    = DirCndTag(i)
         NodeNb = DirCndNodeNb(i)
         
! AQCUISITION DES PARAMETRES DE LA CONTRAINTE
         Q = DirectionalCondition(tag, x, time, Nx, idum)

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = DNumbr(i)
         pnumi = PERM(numi)
         RHS(pnumi) = RHS(pnumi) + Q

! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
         LOZ = .true.  ! POUR LA DETECTION DES LIGNES DE ZEROS

! COMPOSANTE U
         numj = UNumbr(nodeNb)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            if(nx(1)/=0.0D0) LOZ = .false.
            
            call addMat(AMat, pnumi, pnumj, nx(1), err)
            if(err /= OK()) stop
            
            call addMat(AMat, pnumj, pnumi, nx(1), err)
            if(err /= OK()) stop

            RHS(pnumj) = RHS(pnumj) - UTFP(numi)*nx(1)
         endif

         RHS(pnumi) = RHS(pnumi) - UTFP(numj)*nx(1)

! COMPOSANTE V
         numj = VNumbr(nodeNb)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            if(nx(2)/=0.0D0) LOZ = .false.
            
            call addMat(AMat, pnumi, pnumj, nx(2), err)
            if(err /= OK()) stop
            
            call addMat(AMat, pnumj, pnumi, nx(2), err)
            if(err /= OK()) stop

            RHS(pnumj) = RHS(pnumj) - UTFP(numi)*nx(2)            
         endif
         RHS(pnumi) = RHS(pnumi) - UTFP(numj)*nx(2)

! COMPOSANTE W
         numj = WNumbr(nodeNb)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            if(nx(3)/=0.0D0) LOZ = .false.
            
            call addMat(AMat, pnumi, pnumj, nx(3), err)
            if(err /= OK()) stop
            
            call addMat(AMat, pnumj, pnumi, nx(3), err)
            if(err /= OK()) stop

            RHS(pnumj) = RHS(pnumj) - UTFP(numi)*nx(3)            
         endif
         RHS(pnumi) = RHS(pnumi) - UTFP(numj)*nx(3)         

         if(LOZ)then
            call addMat(AMat, pnumi, pnumi, 1.0d0, err)
            if(err /= OK()) stop
            
            RHS(pnumi) = 0.0d0
         endif
      enddo 

      err = OK()
      return
      end subroutine DirCndAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PerCndAssembly(CFD, UTFP, PERM, AMat, PMat, RHS, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                 :: CFD
      double precision, dimension(:), intent(in)   :: UTFP
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: nodeNbx      = 0
      integer                                   :: nodeNbxt     = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: pnumi        = 0
      integer                                   :: pnumj        = 0

      integer, dimension(:), pointer            :: UPCNumbr    => NULL()
      integer                                   :: UPCNbNode 

      integer, dimension(:), pointer            :: VPCNumbr    => NULL()
      integer                                   :: VPCNbNode 

      integer, dimension(:), pointer            :: WPCNumbr    => NULL()
      integer                                   :: WPCNbNode 

      integer, dimension(:), pointer            :: TPCNumbr    => NULL()
      integer                                   :: TPCNbNode 

      integer, dimension(:), pointer            :: FPCNumbr    => NULL()
      integer                                   :: FPCNbNode 

      integer, dimension(:), pointer            :: PPCNumbr    => NULL()
      integer                                   :: PPCNbNode 

      integer, dimension(:), pointer            :: UNumbr      => NULL()
      integer                                   :: UNbNode 

      integer, dimension(:), pointer            :: VNumbr      => NULL()
      integer                                   :: VNbNode 

      integer, dimension(:), pointer            :: WNumbr      => NULL()
      integer                                   :: WNbNode 

      integer, dimension(:), pointer            :: TNumbr      => NULL()
      integer                                   :: TNbNode 

      integer, dimension(:), pointer            :: FNumbr      => NULL()
      integer                                   :: FNbNode 

      integer, dimension(:), pointer            :: PNumbr      => NULL()
      integer                                   :: PNbNode

      double precision, dimension(:,:), pointer :: coord       => NULL()
      
      integer, dimension(:,:), pointer          :: UPCData     => NULL()
      integer, dimension(:,:), pointer          :: TPCData     => NULL()
      integer, dimension(:,:), pointer          :: FPCData     => NULL()
      integer, dimension(:,:), pointer          :: PPCData     => NULL()

      integer                                   :: AMatDim     = 0

      logical                                   :: LOZ


! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(CFD%MD,'',err)
      AMatDim = getColDim(AMat)

      UPCNbNode = getMeshVarNbNode(CFD%MD, 'UPC', err)
      call getMeshVarNumbr(CFD%MD, 'UPC', UPCNumbr, err)

      VPCNbNode = getMeshVarNbNode(CFD%MD, 'VPC', err)
      call getMeshVarNumbr(CFD%MD, 'VPC', VPCNumbr, err)

      WPCNbNode = getMeshVarNbNode(CFD%MD, 'WPC', err)
      call getMeshVarNumbr(CFD%MD, 'WPC', WPCNumbr, err)

      TPCNbNode = getMeshVarNbNode(CFD%MD, 'TPC', err)
      call getMeshVarNumbr(CFD%MD, 'TPC', TPCNumbr, err)

      FPCNbNode = getMeshVarNbNode(CFD%MD, 'FPC', err)
      call getMeshVarNumbr(CFD%MD, 'FPC', FPCNumbr, err)

      PPCNbNode = getMeshVarNbNode(CFD%MD, 'PPC', err)
      call getMeshVarNumbr(CFD%MD, 'PPC', PPCNumbr, err)

      UNbNode = getMeshVarNbNode(CFD%MD, 'U', err)
      call getMeshVarNumbr(CFD%MD, 'U', UNumbr, err)

      VNbNode = getMeshVarNbNode(CFD%MD, 'V', err)
      call getMeshVarNumbr(CFD%MD, 'V', VNumbr, err)

      WNbNode = getMeshVarNbNode(CFD%MD, 'W', err)
      call getMeshVarNumbr(CFD%MD, 'W', WNumbr, err)

      TNbNode = getMeshVarNbNode(CFD%MD, 'T', err)
      call getMeshVarNumbr(CFD%MD, 'T', TNumbr, err)

      FNbNode = getMeshVarNbNode(CFD%MD, 'F', err)
      call getMeshVarNumbr(CFD%MD, 'F', FNumbr, err)

      PNbNode = getMeshVarNbNode(CFD%MD, 'P', err)
      call getMeshVarNumbr(CFD%MD, 'P', PNumbr, err)

      call getMeshCoord(CFD%MD, coord, err)
      
      call getVarPerCndData(CFD%MD, 'U', UPCData, err)
      call getVarPerCndData(CFD%MD, 'T', TPCData, err)
      call getVarPerCndData(CFD%MD, 'F', FPCData, err)
      call getVarPerCndData(CFD%MD, 'P', PPCData, err)

! COMPOSANTE U
      do i = 1, UPCnbNode
! LES POINTS POUR LES CONTRAINTES 
         nodeNbx  = UPCData(1,i)
         nodeNbxt = UPCData(2,i)

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = UPCNumbr(i)
         pnumi = PERM(numi)

! AJOUT DE PCDU ET PCDUT AU SYSTEME GLOBAL
         LOZ = .true.  ! POUR LA DETECTION DES LIGNES DE ZEROS

         numj  = UNumbr(nodeNbx)
         if(numj <= AMatDim)then
            LOZ = .false.
            pnumj  = PERM(numj)

            call addMat(AMat, pnumi, pnumj, 1.0d0, err)
            if(err /= OK()) stop
            
            call addMat(AMat, pnumj, pnumi, 1.0d0, err)
            if(err /= OK()) stop

            RHS(pnumj) = RHS(pnumj) - UTFP(numi)
         endif
         RHS(pnumi) = RHS(pnumi) - UTFP(numj)


         numj = UNumbr(nodeNbxt)
         if(numj <= AMatDim)then
            LOZ = .false.
            pnumj  = PERM(numj)

            call addMat(AMat, pnumi, pnumj, -1.0d0, err)
            if(err /= OK()) stop
            
            call addMat(AMat, pnumj, pnumi, -1.0d0, err)
            if(err /= OK()) stop

            RHS(pnumj) = RHS(pnumj) + UTFP(numi)
         endif
         RHS(pnumi) = RHS(pnumi) + UTFP(numj)

! PERTURBATION
         call addMat(AMat, pnumi, pnumi, 1.0d-15, err)
         if(err /= OK()) stop

! LIGNE DE ZEROS
         call addMat(AMat, pnumi, pnumi, 1.0d0, err)
         if(err /= OK()) stop
         RHS(pnumi) = 0.0d0
      enddo 
! -------------------------------------------------------------------- !
! COMPOSANTE V
      do i = 1, UPCnbNode
! LES POINTS POUR LES CONTRAINTES 
         nodeNbx  = UPCData(1,i)
         nodeNbxt = UPCData(2,i)

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = VPCNumbr(i)
         pnumi = PERM(numi)

! AJOUT DE PCDU ET PCDUT AU SYSTEME GLOBAL
         LOZ = .true.  ! POUR LA DETECTION DES LIGNES DE ZEROS

         numj  = VNumbr(nodeNbx)
         if(numj <= AMatDim)then
            LOZ = .false.
            pnumj  = PERM(numj)

            call addMat(AMat, pnumi, pnumj, 1.0d0, err)
            if(err /= OK()) stop
            
            call addMat(AMat, pnumj, pnumi, 1.0d0, err)
            if(err /= OK()) stop

            RHS(pnumj) = RHS(pnumj) - UTFP(numi)
         endif
         RHS(pnumi) = RHS(pnumi) - UTFP(numj)


         numj  = VNumbr(nodeNbxt)
         if(numj <= AMatDim)then
            LOZ = .false.
            pnumj  = PERM(numj)

            call addMat(AMat, pnumi, pnumj, -1.0d0, err)
            if(err /= OK()) stop
            
            call addMat(AMat, pnumj, pnumi, -1.0d0, err)
            if(err /= OK()) stop

            RHS(pnumj) = RHS(pnumj) + UTFP(numi)
         endif
         RHS(pnumi) = RHS(pnumi) + UTFP(numj)


! PERTURBATION
         call addMat(AMat, pnumi, pnumi, 1.0d-15, err)
         if(err /= OK()) stop


! LIGNE DE ZEROS
         call addMat(AMat, pnumi, pnumi, 1.0d0, err)
         if(err /= OK()) stop
         RHS(pnumi) = 0.0d0
      enddo 
! -------------------------------------------------------------------- !
! COMPOSANTE W
      do i = 1, UPCnbNode
! LES POINTS POUR LES CONTRAINTES 
         nodeNbx  = UPCData(1,i)
         nodeNbxt = UPCData(2,i)

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = WPCNumbr(i)
         pnumi = PERM(numi)

! AJOUT DE PCDU ET PCDUT AU SYSTEME GLOBAL
         LOZ = .true.  ! POUR LA DETECTION DES LIGNES DE ZEROS

         numj  = WNumbr(nodeNbx)
         if(numj <= AMatDim)then
            LOZ = .false.
            pnumj  = PERM(numj)

            call addMat(AMat, pnumi, pnumj, 1.0d0, err)
            if(err /= OK()) stop
            
            call addMat(AMat, pnumj, pnumi, 1.0d0, err)
            if(err /= OK()) stop

            RHS(pnumj) = RHS(pnumj) - UTFP(numi)
         endif
         RHS(pnumi) = RHS(pnumi) - UTFP(numj)


         numj  = WNumbr(nodeNbxt)
         if(numj <= AMatDim)then
            LOZ = .false.
            pnumj  = PERM(numj)
           
            call addMat(AMat, pnumi, pnumj, -1.0d0, err)
            if(err /= OK()) stop
            
            call addMat(AMat, pnumj, pnumi, -1.0d0, err)
            if(err /= OK()) stop

            RHS(pnumj) = RHS(pnumj) + UTFP(numi)
         endif
         RHS(pnumi) = RHS(pnumi) + UTFP(numj)

! PERTURBATION
         call addMat(AMat, pnumi, pnumi, 1.0d-15, err)
         if(err /= OK()) stop
         
! LIGNE DE ZEROS
         call addMat(AMat, pnumi, pnumi, 1.0d0, err)
         if(err /= OK()) stop
         RHS(pnumi) = 0.0d0
      enddo 
! -------------------------------------------------------------------- !
! COMPOSANTE T
      if(TPCnbNode > 0)then
         do i = 1, TPCnbNode
! LES POINTS POUR LES CONTRAINTES 
            nodeNbx  = TPCData(1,i)
            nodeNbxt = TPCData(2,i)

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
            numi  = TPCNumbr(i)
            pnumi = PERM(numi)

! AJOUT DE PCDU ET PCDUT AU SYSTEME GLOBAL
            LOZ = .true.  ! POUR LA DETECTION DES LIGNES DE ZEROS

            numj  = TNumbr(nodeNbx)
            if(numj <= AMatDim)then
               LOZ = .false.
               pnumj  = PERM(numj)

               call addMat(AMat, pnumi, pnumj, 1.0d0, err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, 1.0d0, err)
               if(err /= OK()) stop

               RHS(pnumj) = RHS(pnumj) - UTFP(numi)
            endif
            RHS(pnumi) = RHS(pnumi) - UTFP(numj)


            numj  = TNumbr(nodeNbxt)
            if(numj <= AMatDim)then
               LOZ = .false.
               pnumj  = PERM(numj)

               call addMat(AMat, pnumi, pnumj, -1.0d0, err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, -1.0d0, err)
               if(err /= OK()) stop
               
               RHS(pnumj) = RHS(pnumj) + UTFP(numi)
            endif
            RHS(pnumi) = RHS(pnumi) + UTFP(numj)

! PERTURBATION
            call addMat(AMat, pnumi, pnumi, 1.0d-15, err)
            if(err /= OK()) stop
            
! LIGNE DE ZEROS
            call addMat(AMat, pnumi, pnumi, 1.0d0, err)
            if(err /= OK()) stop
            RHS(pnumi) = 0.0d0
         enddo 
      endif

! -------------------------------------------------------------------- !
! COMPOSANTE F
      if(FPCnbNode > 0)then
         do i = 1, FPCnbNode
! LES POINTS POUR LES CONTRAINTES 
            nodeNbx  = FPCData(1,i)
            nodeNbxt = FPCData(2,i)

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
            numi  = FPCNumbr(i)
            pnumi = PERM(numi)

! AJOUT DE PCDU ET PCDUT AU SYSTEME GLOBAL
            LOZ = .true.  ! POUR LA DETECTION DES LIGNES DE ZEROS

            numj  = FNumbr(nodeNbx)
            if(numj <= AMatDim)then
               LOZ = .false.
               pnumj  = PERM(numj)

               call addMat(AMat, pnumi, pnumj, 1.0d0, err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, 1.0d0, err)
               if(err /= OK()) stop
               
               RHS(pnumj) = RHS(pnumj) - UTFP(numi)
            endif
            RHS(pnumi) = RHS(pnumi) - UTFP(numj)


            numj  = FNumbr(nodeNbxt)
            if(numj <= AMatDim)then
               LOZ = .false.
               pnumj  = PERM(numj)

               call addMat(AMat, pnumi, pnumj, -1.0d0, err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, -1.0d0, err)
               if(err /= OK()) stop
               
               RHS(pnumj) = RHS(pnumj) + UTFP(numi)
            endif
            RHS(pnumi) = RHS(pnumi) + UTFP(numj)

! PERTURBATION
            call addMat(AMat, pnumi, pnumi, 1.0d-15, err)
            if(err /= OK()) stop
            
! LIGNE DE ZEROS
            call addMat(AMat, pnumi, pnumi, 1.0d0, err)
            if(err /= OK()) stop
            RHS(pnumi) = 0.0d0
         enddo
      endif

! -------------------------------------------------------------------- !
! COMPOSANTE P
      if(PPCnbNode > 0)then
         do i = 1, PPCnbNode
! LES POINTS POUR LES CONTRAINTES 
            nodeNbx  = PPCData(1,i)
            nodeNbxt = PPCData(2,i)

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
            numi  = PPCNumbr(i)
            pnumi = PERM(numi)

! AJOUT DE PCDU ET PCDUT AU SYSTEME GLOBAL
            LOZ = .true.  ! POUR LA DETECTION DES LIGNES DE ZEROS

            numj  = PNumbr(nodeNbx)
            if(numj <= AMatDim)then
               LOZ = .false.
               pnumj  = PERM(numj)

               call addMat(AMat, pnumi, pnumj, 1.0d0, err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, 1.0d0, err)
               if(err /= OK()) stop
               
               RHS(pnumj) = RHS(pnumj) - UTFP(numi)
            endif
            RHS(pnumi) = RHS(pnumi) - UTFP(numj)


            numj  = PNumbr(nodeNbxt)
            if(numj <= AMatDim)then
               LOZ = .false.
               pnumj  = PERM(numj)

               call addMat(AMat, pnumi, pnumj, -1.0d0, err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, -1.0d0, err)
               if(err /= OK()) stop
               
               RHS(pnumj) = RHS(pnumj) + UTFP(numi)
            endif
            RHS(pnumi) = RHS(pnumi) + UTFP(numj)

! PERTURBATION
            call addMat(AMat, pnumi, pnumi, 1.0d-15, err)
            if(err /= OK()) stop
            
! LIGNE DE ZEROS
            call addMat(AMat, pnumi, pnumi, 1.0d0, err)
            if(err /= OK()) stop
            RHS(pnumi) = 0.0d0
         enddo 
      endif


      err = OK()
      return
      end subroutine PerCndAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DebitAssembly(CFD,time,UTFP,PERM,AMat,PMat,RHS,err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                 :: CFD
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: UTFP
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: e            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: pnumi        = 0
      integer                                   :: pnumj        = 0

      integer, dimension(5)                     :: QData       = 0
      integer, dimension(:), pointer            :: QNumbr      => NULL()
      integer                                   :: QNbNode     = 0 
      integer                                   :: QNbData     = 0

      integer                                   :: AMatDim     = 0
      
      integer, dimension(:,:), pointer          :: SurfElTag   => NULL()
      integer, dimension(:), pointer            :: QDataList   => NULL()

      double precision, dimension(:,:), pointer :: PhiU        => NULL()
      double precision, dimension(:,:), pointer :: Coord       => NULL()
      double precision, dimension(:,:), pointer :: Gauss2D3D   => NULL()
      double precision, dimension(:,:), pointer :: NxPhiU      => NULL()
      double precision, dimension(3,3)          :: triaVert
      double precision, dimension(3,4)          :: tetraVert
      double precision                          :: AreaJac
      character(len=16)                         :: UPhiType
      integer                                   :: degU
      integer                                   :: nbPhiU
      integer                                   :: tag
      integer                                   :: flag
      double precision                          :: Qx
      double precision, dimension(16)           :: Q
      double precision, dimension(3)            :: Nx

! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(CFD%MD,'',err)
      AMatDim    = getColDim(AMat)
      QNbNode    = getMeshVarNbNode(CFD%MD, 'Q', err)
      QNbData    = GetMeshQNbData(CFD%MD)

      call getMeshVarNumbr(CFD%MD, 'Q', QNumbr, err)
      call getMeshCoord(CFD%MD, Coord, err)
      
      call getMeshSurfElTag(CFD%MD, SurfElTag, err)
      call getMeshQData(CFD%MD, QDataList, err)

! ALLOCATION
      UPhiType = getVarPhiType(CFD%ED,'U',err)
      degU     = getDegVar(CFD%ED, 'U', err)

      allocate(Gauss2D3D(3,CFD%nbGauss2D), stat=err)
      if(err == 0) call newPhi
     &     (
     &     Gauss2D3D,CFD%nbGauss2D, UPhiType,PhiU,nbPhiU,err
     &     )
      if(err == 0) allocate(NxPhiU(nbPhiU,3), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DebitAssembly')
         return
      endif

      Q      = 0.0d0

      do m = 1, QNbData
! LECTURE DES DONNEES 
         QData = SurfElTag(1:5,QDataList(m))
         triaVert(:,1) = Coord(:,QData(1))
         triaVert(:,2) = Coord(:,QData(2))
         triaVert(:,3) = Coord(:,QData(3))
         e    = QData(4)
         tag  = QData(5)

! RECCUPERATION DES INFORMATIONS DE L'ELEMENT E
         call getMeshElNumbr(CFD%MD, CFD%ED, e, CFD%elNumbr, err)
         call getMeshElVertex(CFD%MD, CFD%ED, e, CFD%elVert, err)

! PREPARATION DE L'INTEGRATIONO
         tetraVert = CFD%elVert
         AreaJac   = AreaJacobian(triaVert)

! TRANSFERE DES POINTS DE GAUSS DU TRIANGLE DE REFERENCE DANS LE 
! TETRAEDRE DE REFERENCE ET EVALUATION DES FONCTIONS TESTS EN CES 
! POINTS.
         call coord2DCoord3D
     &   (
     &   CFD%Gauss2D, CFD%nbGauss2D, triaVert, tetraVert, Gauss2D3D, err
     &   )

         call evalPhi
     &   (
     &   Gauss2D3D, CFD%nbGauss2D, UPhiType, PhiU, err
     &   )

         Qx = Debit(tag, time, Nx, flag)
         Q(flag) = Qx

! INTEGRATION
         NxPhiU = 0.0d0
         do k = 1, CFD%nbGauss2D
            NxPhiU(1:nbPhiU,1) = NxPhiU(1:nbPhiU,1)
     &                         + Nx(1)*PhiU(1:nbPhiU,k)*CFD%Weight2D(k)

            NxPhiU(1:nbPhiU,2) = NxPhiU(1:nbPhiU,2)
     &                         + Nx(2)*PhiU(1:nbPhiU,k)*CFD%Weight2D(k)

            NxPhiU(1:nbPhiU,3) = NxPhiU(1:nbPhiU,3)
     &                         + Nx(3)*PhiU(1:nbPhiU,k)*CFD%Weight2D(k)
         enddo
         NxPhiU(1:nbPhiU,:) = NxPhiU(1:nbPhiU,:)*AreaJac 

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = QNumbr(flag)
         pnumi = PERM(numi)

! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
         do n = 1, nbPhiU
            do i = 1, 3
               numj  = CFD%elNumbr((i-1)*nbPhiU + n)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)

                  call addMat(AMat, pnumi, pnumj, NxPhiU(n,i), err)
                  if(err /= OK()) stop
                  
                  call addMat(AMat, pnumj, pnumi, NxPhiU(n,i), err)
                  if(err /= OK()) stop

                  RHS(pnumj) = RHS(pnumj) - UTFP(numi)*NxPhiU(n,i)
               endif
               RHS(pnumi) = RHS(pnumi) - UTFP(numj)*NxPhiU(n,i)
            enddo
         enddo         
      enddo 

      do m = 1, QNbNode
! IMPOSITION DES DEBITS
         numi  = QNumbr(m)
         pnumi = PERM(numi)
         RHS(pnumi) = RHS(pnumi) + Q(m)
      enddo

      deallocate(Gauss2D3D)
      nullify(Gauss2D3D)

      deallocate(NxPhiU)
      nullify(NxPhiU)

      call delPhi(PhiU, err)

      err = OK()
      return
      end subroutine DebitAssembly  
!======================================================================!
!                                                                      !
!======================================================================!

!                     DEFINITION DES PTOBLEMES                         !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CFDAssemblySetup
     &  (
     &  CFD, e, time, UTFP, UTFPi, UTFPii, PERM, diff, dUTFP, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                 :: CFD
      integer, intent(in)                          :: e
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: UTFP
      double precision, dimension(:), intent(in)   :: UTFPi
      double precision, dimension(:), intent(in)   :: UTFPii
      integer, dimension(:), intent(in)            :: PERM
      logical, intent(in)                          :: diff
      double precision, dimension(:), intent(inout):: dUTFP 
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: n
      integer                                   :: k
      integer                                   :: idum
      integer                                   :: LBND, UBND
      integer                                   :: UELDOF
      integer                                   :: FELDOF
      integer                                   :: ELDOF
      double precision                          :: jac
      integer                                   :: elNbVert
      double precision, dimension(3)            :: Omega
      
! COEFFICIENTS D'ADIMENSIONALISATION
      double precision, dimension(16)           :: A

! VERIFICATION
      if(.not. CFD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'CFDAssemblySetup')
         return
      endif 

! PREPARATION DES DONNEES DE CFD POUR LES CALCULS SUR LE E-IEME ELEMENT

! LBND = LOWER BOUND (LBOUND EST UN MOT RESERVE PAR LE LANGAGE) 
! UBND = UPPER BOUND (UBOUND EST UN MOT RESERVE PAR LE LANGAGE)

! ON VA CHERCHER LA NUMEROTATION LOCALE
      elNbVert = getElNbVert(CFD%ED,err)
      call getMeshElNumbr(CFD%MD,CFD%ED,e,CFD%elNumbr, err)
      call getMeshElVertex(CFD%MD,CFD%ED,e,CFD%elVert,err)
      call getMeshElVertInd(CFD%MD,CFD%ED,e,CFD%elVertInd,err)

      FELDOF = getVarELDOF(CFD%ED,'F',err)
      UELDOF = getVarELDOF(CFD%ED,'U',err)
      ELDOF  = getVarELDOF(CFD%ED,'',err)     

! LA MATRICE DE TRANSFORMATION DES DERIVEES
      call BkMat(CFD%elVert, CFD%Bk, jac, err)

! POUR L'INTEGRATION NUMERIQUE
      CFD%absJac3D = abs(jac)

! CALCULE DE LA TAILLE DE L'ELEMENT E
      call elDimension(CFD%ED, CFD%elVert, CFD%elDim, err)


!                     PREPARATION DES VARIABLES

!----------------------------------------------------------------------!
!                       LE CHAMP DE VITESSE

! LES COEFFICIENTS 
      call getElVarCoef(CFD%ED,'U',CFD%elNumbr,UTFP,CFD%U,err)

! CAS TRANSITOIRE
      if(CFD%unsteady)then
         call getElVarCoef(CFD%ED,'U',CFD%elNumbr,UTFPi,CFD%Ui,err)

         if(trim(CFD%NSTIMESCHEME) == 'BDF2' .or.
     &      trim(CFD%NSTIMESCHEME) == 'ABDF2')then
            call getElVarCoef
     &      (
     &      CFD%ED,'U',CFD%elNumbr,UTFPii,CFD%Uii,err
     &      )
         endif

! COEFFICIENTS DE LA DERIVEE NUMERIQUE EN TEMPS
         call getElVarRange(CFD%ED, 'U', LBND, UBND, err)
         N = UBND - LBND + 1
         call TimeDiff
     &   (
     &   CFD%TSD, N, CFD%U, CFD%Ui, CFD%Uii, CFD%NSTIMESCHEME, CFD%DUDT, 
     &   CFD%Udt, err
     &   )

! INTERPOLATION DE LA DERIVEE 
         call evalVar(CFD%dUdt,CFD%PhiU,CFD%nbPhiU,CFD%dUkdt,err)
      endif

! TRANSFORMATION DES DERIVEES 
      call evalBkGradPhi
     &  (
     &  CFD%Bk, CFD%GradPhiU, CFD%nbPhiU, CFD%nbGauss3D, 
     &  CFD%BkGradPhiU, err
     &  )

      call evalBkHesPhi
     &   (
     &   CFD%Bk, CFD%HesPhiU, CFD%nbPhiU, CFD%nbGauss3D, 
     &   CFD%BkHesPhiU, err
     &   )

! INTERPOLATION DE U EN TOUT POINT DE GAUSS
      call evalVar(CFD%U, CFD%PhiU, CFD%nbPhiU, CFD%Uk, err)

! INTERPOLATION DE GRADU EN TOUT POINT DE GAUSS
      call evalGradVar(CFD%U,CFD%BkGradPhiU,CFD%nbPhiU,CFD%GradUk,err)

! INTERPOLATION DE GAMMAU EN TOUT POINT DE GAUSS
      call evalGammaVar
     &  (
     &  CFD%U, CFD%BkGradPhiU, CFD%nbPhiU, CFD%GammaUk, err
     &  )

! INTERPOLATION DE OMEGA EN TOUT POINT DE GAUSS
      call evalOmegaVar
     &  (
     &  CFD%U, CFD%BkGradPhiU, CFD%nbPhiU, CFD%OmegaUk, err
     &  )

! INTERPOLATION DE DIVGAMMA
      call evalDivGammaVar
     &   (
     &   CFD%U, CFD%HesPhiU, CFD%nbPhiU, CFD%DivGammaUk,err
     &   )


!----------------------------------------------------------------------!
!                       LA TEMPERATURE 

      if(CFD%thermic) then
! LES COEFFICIENTS 
         call getElVarCoef(CFD%ED,'T',CFD%elNumbr,UTFP,CFD%T,err)

! CAS TRANSITOIRE
         if(CFD%unsteady)then
            call getElVarCoef
     &      (
     &      CFD%ED,'T',CFD%elNumbr,UTFPi,CFD%Ti,err
     &      )

            if(trim(CFD%NSTIMESCHEME) == 'BDF2' .or.
     &         trim(CFD%NSTIMESCHEME) == 'ABDF2')then
               call getElVarCoef
     &         (
     &         CFD%ED,'T',CFD%elNumbr,UTFPii,CFD%Tii,err
     &         )
            endif

! COEFFICIENTS DE LA DERIVEE NUMERIQUE EN TEMPS
            call getElVarRange(CFD%ED, 'T', LBND, UBND, err)
            N = UBND - LBND + 1
            call TimeDiff
     &      (
     &      CFD%TSD, N, CFD%T, CFD%Ti, CFD%Tii, CFD%NSTIMESCHEME, 
     &      CFD%DTDT, CFD%Tdt, err
     &      )

! INTERPOLATION DE LA DERIVEE 
            call evalVar(CFD%dTdt,CFD%PhiT,CFD%nbPhiT,CFD%dTkdt,err)
         endif

! TRANSFORMATION DES DERIVEES
         call evalBkGradPhi
     &   (
     &   CFD%Bk, CFD%GradPhiT, CFD%nbPhiT, CFD%nbGauss3D, 
     &   CFD%BkGradPhiT, err
     &   )

         call evalBkHesPhi
     &   (
     &   CFD%Bk, CFD%HesPhiT, CFD%nbPhiT, CFD%nbGauss3D, 
     &   CFD%BkHesPhiT, err
     &   )

! INTERPOLATION DE LA TEMPERATURE
         call evalVar(CFD%T, CFD%PhiT, CFD%nbPhiT, CFD%Tk, err)

! INTERPOLATION DU GRADIENT DE TEMPERATURE
         call evalGradVar
     &   (
     &   CFD%T, CFD%BkGradPhiT, CFD%nbPhiT, CFD%GradTk, err
     &   )

! INTERPOLATION DU LAPLACIEN 
         call evalDivGradVar
     &   (
     &   CFD%T, CFD%BkHesPhiT, CFD%nbPhiT, CFD%DivGradTk, err
     &   )
      endif


!----------------------------------------------------------------------!
!                       LA PSEUDO-CONCENTRATION

      if(CFD%multiPhase) then
! LES COEFFICIENTS
         call getElVarCoef(CFD%ED,'F',CFD%elNumbr,UTFP,CFD%F,err)
         call 
     &   getElVarCoef(CFD%ED,'F',CFD%elNumbr,CFD%UTFPSTAR,CFD%Fhat,err)

! SUPPORT POUR L'UTILISATION DE SCHEMAS DE TEMPS DIFFERENTS
! POUR NAVIER-Stokes ET L'EQUATION DE TRANSPORT
         call DCOPY(UELDOF, CFD%U, 1, CFD%UHalf,1)

! CALCUL DE LA MASSE (CE N'EST PAS UNE ERREUR, IL FAUT QUE 
! Fi CONTIENNE LES VALEURS DE F DANS LE CAS PERMANENT)
         call getElVarCoef(CFD%ED,'F',CFD%elNumbr,UTFP,CFD%Fi,err)

! CAS TRANSITOIRE
         if(CFD%unsteady)then
            call getElVarCoef
     &      (
     &      CFD%ED,'F',CFD%elNumbr,UTFPi,CFD%Fi,err
     &      )

            if(trim(CFD%TRTIMESCHEME) == 'BDF2' .or.
     &         trim(CFD%TRTIMESCHEME) == 'ABDF2')then
               call getElVarCoef
     &         (
     &         CFD%ED,'F',CFD%elNumbr,UTFPii,CFD%Fii,err
     &         )
            endif

! COEFFICIENTS DE LA DERIVEE NUMERIQUE EN TEMPS
            call getElVarRange(CFD%ED, 'F', LBND, UBND, err)
            N = UBND - LBND + 1
            call TimeDiff
     &      (
     &      CFD%TSD, N, CFD%F, CFD%Fi, CFD%Fii, CFD%TRTIMESCHEME, 
     &      CFD%dFdt, CFD%Fdt, err
     &      )

! ON POSE U_(N+1/2) = (U_(N+1) + U_N)/2
            if(trim(CFD%TRTIMESCHEME) == 'IMR'  .and.
     &         .not. trim(CFD%NSTIMESCHEME) /= 'IMR') then

               call DAXPY(UELDOF, 1.0d0, CFD%Ui, 1, CFD%UHalf,1)
               call DSCAL(UELDOF, 0.5d0, CFD%UHalf, 1)
            endif
! INTERPOLATION DE LA DERIVEE 
            call evalVar(CFD%dFdt,CFD%PhiF,CFD%nbPhiF,CFD%dFkdt,err)
         endif

! INTERPOLATION DE UHalfk
         call evalVar(CFD%UHalf,CFD%PhiU,CFD%nbPhiU,CFD%UHalfk,err)

! TRANSFORMATION DES DERIVEES
         call evalBkGradPhi
     &   (
     &   CFD%Bk, CFD%GradPhiF, CFD%nbPhiF, CFD%nbGauss3D, 
     &   CFD%BkGradPhiF, err
     &   )

! TENSION SUPERFICIELLE AVEC DERIVEES NON RECONSTRUITES
         call evalBkHesPhi
     &   (
     &   CFD%Bk, CFD%HesPhiF, CFD%nbPhiF, CFD%nbGauss3D, 
     &   CFD%BkHesPhiF, err
     &   )

! INTERPOLATION DE LA PSEUDO CONCENTRATION
         call evalVar(CFD%F, CFD%PhiF, CFD%nbPhiF, CFD%Fk, err)
         call evalVar(CFD%FHat, CFD%PhiF, CFD%nbPhiF, CFD%FHatk, err)

! INTERPOLATION DU GRADIENT DE LA PSEUDO CONCENTRATION
         if(CFD%isSurfTens)then
! LES COEFFICIENTS D'INTERPOLATION 
            do i = 1, elNbVert
               k = CFD%elVertInd(i)
               CFD%CapForceCoef(:,i) = CFD%CapForce(:,k)
            enddo 

! CALCUL DE LA FORCE CAPILLAIRE
            call evalGradVar
     &      (
     &      CFD%CapForceCoef, CFD%PhiP1, CFD%nbPhiP1, CFD%CapForcek, 
     &      err
     &      )
         endif

! INTERPOLATION DU GRADIENT DE LA PSEUDO CONCENTRATION
         call evalGradVar
     &   (
     &   CFD%F, CFD%BkGradPhiF, CFD%nbPhiF, CFD%GradFk, err
     &   )

! INTERPOLATION DU HESSIEN DE LA PSEUDO CONCENTRATION
         call evalHesVar
     &   (
     &   CFD%F, CFD%BkHesPhiF, CFD%nbPhiF, CFD%HesFk, err
     &   )

! NORMALISATION DE F AFIN D'EVITER DES PROPRIETES NON-PHYSIQUE.
! E.G. : DENSITE ET/OU VISCOSITE NEGATIVE
!          call PseudoConcNormalize(CFD%nbGauss3D, CFD%Fk)
      endif


!----------------------------------------------------------------------!
!                        LA PRESSION

! LES COEFFICIENTS
      call getElVarCoef(CFD%ED,'P',CFD%elNumbr,UTFP,CFD%P,err)

! TRANSFORMATION DES DERIVEES
      call evalBkGradPhi
     &  (
     &  CFD%Bk, CFD%GradPhiP, CFD%nbPhiP, CFD%nbGauss3D, 
     &  CFD%BkGradPhiP, err
     &  )

! INTERPOLATION DU GRADIENT DE PRESSION
       call evalGradVar
     &  (
     &  CFD%P, CFD%BkGradPhiP, CFD%nbPhiP, CFD%GradPk, err
     &  )

!----------------------------------------------------------------------!
!                       PRORIETES PHYSIQUES 

! FLUIDE 1
! EQUATION DU MOUVEMENT 
      call Density(CFD%PD, CFD%nbGauss3D, 1, CFD%rhok1, err)
      call Viscosity(CFD%PD,CFD%nbGauss3D,1,CFD%GammaUk,CFD%muk1,err)

      CFD%dmuk1 = 0.0d0
      if(diff)then
         call DViscosity
     &   (
     &   CFD%PD, CFD%nbGauss3D, 1, CFD%BkGradPhiU, CFD%nbPhiU,  
     &   CFD%GammaUk, CFD%dmuk1, CFD%dU, err
     &   )
      endif

! EQUATION D'ENERGIE
      if(CFD%thermic)then
         call SpecificHeat(CFD%PD, CFD%nbGauss3D, 1, CFD%Cvk1, err)
         call ThermalConductivity(CFD%PD,CFD%nbGauss3D,1,CFD%Ckk1,err)
      endif

! FLUIDE 2
      if(CFD%multiPhase) then
         call Density(CFD%PD, CFD%nbGauss3D, 2, CFD%rhok2, err)
         call Viscosity(CFD%PD,CFD%nbGauss3D,2,CFD%GammaUk,CFD%muk2,err)

! PRISE EN COMPTE DE LA PSEUDO-CONCENTRATION
         call 
     &   PseudoConcMerge(CFD%nbGauss3D,CFD%FHatk,CFD%rhok1,CFD%rhok2)
         call PseudoConcMerge(CFD%nbGauss3D,CFD%FHatk,CFD%muk1,CFD%muk2)

         CFD%dmuk2 = 0.0d0
         if(diff)then
            call DViscosity
     &      (
     &      CFD%PD, CFD%nbGauss3D, 2, CFD%BkGradPhiU, CFD%nbPhiU, 
     &      CFD%GammaUk, CFD%dmuk2, CFD%dU, err
     &      )

! PRISE EN COMPTE DE LA PSEUDO-CONCENTRATION
            do n = 1, 3*CFD%nbPhiU
               call PseudoConcMerge
     &         (
     &         CFD%nbGauss3D,CFD%FHatk,CFD%dmuk1(n,:),CFD%dmuk2(n,:)
     &         )
            enddo
         endif

! EQUATION D'ENERGIE
         if(CFD%thermic)then
            call SpecificHeat(CFD%PD, CFD%nbGauss3D, 2, CFD%Cvk2, err)
            call ThermalConductivity
     &      (
     &      CFD%PD, CFD%nbGauss3D, 2, CFD%Ckk2, err
     &      )

! PRISE EN COMPTE DE LA PSEUDO-CONCENTRATION
            call 
     &      PseudoConcMerge(CFD%nbGauss3D,CFD%FHatk,CFD%Cvk1,CFD%Cvk2)
            call 
     &      PseudoConcMerge(CFD%nbGauss3D,CFD%FHatk,CFD%Ckk1,CFD%Ckk2)
         endif
      endif

! SIMULATION DES GRANDES ECHELLES (L.E.S)
      if(CFD%LES)then
! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
         do i = 1, CFD%nbPhiCD
            j = CFD%elVertInd(i)
            CFD%CD(i) = CFD%CD0(j)
         enddo
         call evalVar(CFD%CD, CFD%PhiCD, CFD%nbPhiCD, CFD%CDk, err)

! CALCUL DE LA VISCOTITE TURBULENTE ET DE SA DERIVEE
         call EddyViscosity
     &   (
     &   CFD%EddyType, CFD%nbGauss3D, CFD%CDk, CFD%delta, CFD%GammaUk, 
     &   CFD%OmegaUk, CFD%nuTurbk, err
     &   )

         if(diff)then
            call DEddyViscosity
     &      (
     &      CFD%EddyType, CFD%nbGauss3D, CFD%CDk, CFD%delta, 
     &      CFD%GradPhiU, CFD%nbPhiU, CFD%GammaUk, CFD%OmegaUk, 
     &      CFD%dnuTurbk, CFD%dU, err
     &      )
         endif

! CALCUL DE LA DIFFUSIVITE THERMIQUE TURBULENTE ET DE SA DERIVEE
         if(CFD%thermic)then
            call EddyThermalDiffusivity
     &      (
     &      CFD%nuTurbk, CFD%Prt, CFD%aTurbk, err
     &      )
  
            if(diff)then
               call DEddyThermalDiffusivity
     &         (CFD%dnuTurbk,CFD%Prt,CFD%daTurbk,err)
            endif
         endif
      endif   
!----------------------------------------------------------------------
! APPLICATION DES COEFFICIENTS ADIMENSIONNELS
      do k = 1, CFD%nbGauss3D
! EQUATIONS DU MOUVEMENT
         CFD%ArhoMassU(k) = CFD%AdimCoeff(1)*CFD%rhok1(k)
         CFD%ArhoConvU(k) = CFD%AdimCoeff(2)*CFD%rhok1(k)
         
         if(CFD%LES)then
            CFD%AmuDiffU(k) = CFD%AdimCoeff(3)*CFD%muk1(k) + 
     &                     CFD%AdimCoeff(4)*CFD%rhok1(k)*CFD%nuTurbk(k)
            if(diff)then
               CFD%AdmuDiffU(:,k) = CFD%AdimCoeff(3)*CFD%dmuk1(:,k) + 
     &         CFD%AdimCoeff(4)*CFD%rhok1(k)*CFD%dnuTurbk(:,k)
            endif
         else
            CFD%AmuDiffU(k) = CFD%AdimCoeff(3)*CFD%muk1(k)
            CFD%AdmuDiffU(:,k) = CFD%AdimCoeff(3)*CFD%dmuk1(:,k)
         endif
   
! EQUATION D'ENERGIE
         if(CFD%thermic)then
            CFD%ArhoCvMassT(k)=CFD%AdimCoeff(6)*CFD%rhok1(k)*CFD%Cvk1(k)
            CFD%ArhoCvConvT(k)=CFD%AdimCoeff(7)*CFD%rhok1(k)*CFD%Cvk1(k)
            if(CFD%LES) then 
               CFD%ACkDiffT(k) = CFD%AdimCoeff(8)*CFD%Ckk1(k) + 
     &         CFD%AdimCoeff(9)*CFD%rhok1(k)*CFD%Cvk1(k)*CFD%aTurbk(k)
               if(diff)then
                  CFD%AdCkDiffT(:,k) = CFD%AdimCoeff(9)*CFD%rhok1(k)*
     &                                 CFD%Cvk1(k)*CFD%daTurbk(:,k)
               endif
            else
               CFD%ACkDiffT(k) = CFD%AdimCoeff(5)*CFD%Ckk1(k)
               CFD%AdCkDiffT(:,k) = 0.0d0
            endif
         endif      
      
         if(CFD%isGravity) 
     &      CFD%AGravity(k) = CFD%AdimCoeff(10)*CFD%rhok1(k)
         
         if(CFD%isCentrifugal) 
     &      CFD%ACentrifugal(k) = CFD%AdimCoeff(11)*CFD%rhok1(k)
      
         if(CFD%isCoriolis) 
     &      CFD%ACoriolis(k) = CFD%AdimCoeff(12)*CFD%rhok1(k)
         
         if(CFD%isSurfTens .and. CFD%multiPhase) 
     &      CFD%ASurfTens(k) = CFD%AdimCoeff(13)
      
         if(CFD%isViscDiss .and. CFD%thermic)then
            CFD%AViscDiss(k) = CFD%AdimCoeff(14)*CFD%muk1(k)
            CFD%AdViscDiss(:,k) = CFD%AdimCoeff(14)*CFD%dmuk1(:,k)
         endif
      enddo
      
!----------------------------------------------------------------------!
! LE TERME DE FORCE 

! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
      call coord2CoordK
     &  ( 
     &  CFD%Gauss3D, CFD%nbGauss3D, CFD%elVert, CFD%Gauss3DK, err
     &  )

! ELAVUATION DE LA FORCE EN TOUT POINT DE GAUSS
      CFD%Forcek  = 0.0d0
      CFD%DForcek = 0.0d0

      Omega       = AngularVelocity(time)

      do k = 1, CFD%nbGauss3D
! LA FORCE GRAVITATIONNELLE + LA FORCE DEFINIE PAR L'UTILISATEUR + FORCES INERTIELLES + FORCE CAPILLAIRE   
         CFD%Forcek(:,k) = 
     &   UsrDefForce(CFD%Gauss3DK(:,k), time, idum)

         if(CFD%isGravity) 
     &   CFD%Forcek(:,k) = CFD%Forcek(:,k) +
     &   CFD%AGravity*Gravity(time)
        
         if(CFD%isCentrifugal) 
     &   CFD%Forcek(:,k) = CFD%Forcek(:,k) -
     &   CFD%ACentrifugal*Centrifugal(Omega,CFD%Gauss3DK(:,k)) 
     
         if(CFD%isSurfTens .and. CFD%multiPhase)
     &   CFD%Forcek(:,k) = CFD%Forcek(:,k) + 
     &   CFD%ASurfTens*CFD%CapForcek(:,k)
      enddo

!----------------------------------------------------------------------!

! REMISE A ZERO DE LA MATRICE ET DU MEMBRE DE DROITE ELEMENTAIRE  
      do i = 1, ELDOF
         call DZEROS(ELDOF, CFD%elMat(1:ELDOF,i))
      enddo
      call DZEROS(ELDOF, CFD%elRHS)

! POUR LA RECCUPERATION DES BULLES
      if(isStaticCond(CFD%ED,err)) then
         idum = getMeshVarNbUnknown(CFD%MD,'',err)
         do i = 1, ELDOF
            j = CFD%elNumbr(i)
            if(j <= idum)then
               j = PERM(j)
               CFD%eldUTFP(i) = dUTFP(j)
            else
               CFD%eldUTFP(i) = 0.0d0
            endif
         enddo
      endif

      err = OK()
      return
      end subroutine CFDAssemblySetup
!======================================================================!
!                                                                      !
!======================================================================!
      function Centrifugal(Omega,r)
      implicit none 
! SORTIE
      double precision, dimension(3)            :: Centrifugal

! ARGUMENT(S)
      double precision, dimension(3),intent(in) :: Omega
      double precision, dimension(3),intent(in) :: r

! RETOUR RAPIDE
      if(MAXVAL(ABS(Omega)) == 0.0d0)then 
         Centrifugal = 0.0d0
         return
      endif

! RETOURNER LE VECTEUR FORCE (Omega x(Omega x R))
      Centrifugal(1) = Omega(2)*(Omega(1)*r(2)  - 
     &                           Omega(2)*r(1)) -
     &                 Omega(3)*(Omega(3)*r(1)  - 
     &                           Omega(1)*r(3)) 

      Centrifugal(2) = Omega(3)*(Omega(2)*r(3)  - 
     &                           Omega(3)*r(2)) -
     &                 Omega(1)*(Omega(1)*r(2)  - 
     &                           Omega(2)*r(1))

      Centrifugal(3) = Omega(1)*(Omega(3)*r(1)  - 
     &                           Omega(1)*r(3)) -
     &                 Omega(2)*(Omega(2)*r(3)  - 
     &                           Omega(3)*r(2))

      return
      end function Centrifugal  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  Stokes(CFD, time, buildmat, diff, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)              :: CFD
      double precision, intent(in)              :: time
      logical, intent(in)                       :: buildMat
      logical, intent(in)                       :: diff
      integer, intent(out)                      :: err

! VARIABLES
      double precision, dimension(3)            :: Omega
      double precision                          :: rhoAvr
      double precision                          :: muAvr
      double precision                          :: CkAvr
      double precision                          :: rhoCvAvr
      double precision                          :: nuStab
      double precision                          :: alphaStab
      double precision                          :: betaStab
      
! INITIALISATION 
! EQUATION DU MOUVEMENT      
      rhoAvr = WeightAverage(CFD%ArhoConvU, CFD%nbGauss3D, CFD%Weight3D)
      muAvr  = WeightAverage(CFD%AmuDiffU, CFD%nbGauss3D, CFD%Weight3D)
      nuStab = muAvr/rhoAvr
! EQUATION D'ENERGIE
      if(CFD%thermic)then
         CkAvr = WeightAverage(CFD%ACkDiffT, CFD%nbGauss3D,CFD%Weight3D)
         rhoCvAvr=
     &   WeightAverage(CFD%ArhoCvConvT, CFD%nbGauss3D, CFD%Weight3D)
         alphaStab = CkAvr/(rhoCvAvr)
      endif 
! EQUATION DE TRANSPORT
      betaStab  = 0.0d0
      

! CONSTRUCTION DE LA MATRICE ELEMENTAIRE DU PROBLEME DE Stokes 
! LE TERME DE PRESSION ET DE CONTINUITE
      call PressCont
     &  (
     &  CFD%ED, CFD%AdimCoeff(5), CFD%U, CFD%PhiU, CFD%BkGradPhiU, 
     &  CFD%nbPhiU, CFD%P, CFD%PhiP, CFD%nbPhiP, CFD%nbGauss3D, 
     &  CFD%Weight3D, CFD%absJac3D, buildmat, diff, CFD%elMat, 
     &  CFD%elRHS, err
     &  )

! LE TERME VISQUEUX
      call Viscous
     &  (
     &  CFD%ED, CFD%U, CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, CFD%Uk, 
     &  CFD%GradUk, CFD%GammaUk, CFD%AmuDiffU, CFD%AdmuDiffU,  
     &  CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat,  
     &  diff, CFD%elMat,CFD%elRHS, err
     &  )

! LE TERME DE FORCE
! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
      call Force
     &  (
     &  CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%Forcek, CFD%DForcek, 
     &  CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &  diff, CFD%elMat, CFD%elRHS, err
     &  )


! LA FORCE DE CORIOLIS
      if(CFD%isCoriolis)then
         Omega = AngularVelocity(time)
         call Coriolis
     &   (
     &   CFD%ED, CFD%U, CFD%PhiU, CFD%nbPhiU, Omega, CFD%ACoriolis, 
     &   CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &   diff, CFD%elMat, CFD%elRHS, err
     &   )
      endif

! LE TERME TRANSITOIRE
      if(CFD%unsteady) then
         call MassU
     &   (
     &   CFD%ED, CFD%dUdt, CFD%PhiU, CFD%nbPhiU, CFD%Udt, CFD%ArhoMassU, 
     &   CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &   diff, CFD%elMat, CFD%elRHS, err
     &   )
      endif

! STABILISATION DES EQUATIONS DU PROBLEME DE Stokes
      if(CFD%UStabilize)then
! TERME DE CONTINUITE (CONTRAINTE)
! GradDiv
         call GradDivStab
     &   (
     &   CFD%ED, CFD%AdimCoeff(5), CFD%U, CFD%BkGradPhiU, CFD%nbPhiU, 
     &   CFD%Uk, nuStab, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &   CFD%elDim, buildmat, diff, CFD%elMat, CFD%elRHS, err
     &   )

! TERME DE PRESSION
! PSPG
         call PSPGPress
     &   (
     &   CFD%ED, CFD%AdimCoeff(5), CFD%P, CFD%BkGradPhiP, CFD%nbPhiP, 
     &   CFD%Uk, nuStab, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &   CFD%elDim, buildmat, diff, CFD%elMat, CFD%elRHS, err
     &   )
! TERME VISQUEUX
! PSPG
         call PSPGViscous
     &   (
     &   CFD%ED, CFD%U, CFD%BkHesPhiU, CFD%nbPhiU, CFD%BkGradPhiP, 
     &   CFD%nbPhiP, CFD%Uk, CFD%AmuDiffU, nuStab, CFD%nbGauss3D, 
     &   CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, diff, 
     &   CFD%elMat, CFD%elRHS, err
     &   )

! TERME DE FORCE
! PSPG
         call PSPGForce
     &   (
     &   CFD%ED, CFD%BkGradPhiP, CFD%nbPhiP, CFD%Forcek, CFD%DForcek, 
     &   CFD%Uk, nuStab, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &   CFD%elDim, buildmat, diff, CFD%elMat, CFD%elRHS, err
     &   )

! TERME TRANSITOIRE
         if(CFD%unsteady)then
! PSPG      
            call PSPGMassU
     &      (
     &      CFD%ED, CFD%dUdt, CFD%PhiU, CFD%nbPhiU, CFD%BkGradPhiP, 
     &      CFD%nbPhiP, CFD%Uk, CFD%ArhoMassU, nuStab, CFD%nbGauss3D, 
     &      CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &      diff, CFD%Udt, CFD%elMat, CFD%elRHS, err
     &      )
         endif

! TERMES SUPPLEMENTAIRE POUR GALERKIN LEAST SQUARE ET DOUGLES-WANG
         if(trim(CFD%UStabType)=='GLS'.or.trim(CFD%UStabType)=='DW')then
! TERME DE PRESSION
! GLSDW
            call GLSDWPress
     &      (
     &      CFD%ED, CFD%AdimCoeff(5), CFD%BkHesPhiU, CFD%nbPhiU, CFD%P, 
     &      CFD%BkGradPhiP, CFD%nbPhiP, CFD%Uk, nuStab, CFD%nbGauss3D, 
     &      CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &      diff, CFD%elMat, CFD%elRHS, CFD%UStabType, err
     &      )
! TERME VISQUEUX
! GLSDW
            call GLSDWViscous
     &      (
     &      CFD%ED, CFD%U, CFD%BkHesPhiU, CFD%nbPhiU, CFD%Uk, 
     &      CFD%AmuDiffU, nuStab, CFD%nbGauss3D, CFD%Weight3D, 
     &      CFD%absJac3D, CFD%elDim, buildmat, diff, 
     &      CFD%UStabType, CFD%elMat, CFD%elRHS, err
     &      )
! TERME DE FORCE
! GLSDW
            call GLSDWForce
     &      (
     &      CFD%ED, CFD%BkHesPhiU, CFD%nbPhiU, CFD%Forcek, CFD%DForcek, 
     &      CFD%Uk, nuStab, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &      CFD%elDim, buildmat, diff, CFD%UStabType, 
     &      CFD% elMat, CFD%elRHS, err
     &      )

! TERME DE MASSE
! GLSDW
            if(CFD%unsteady)then
               call GLSDWMassU
     &         (
     &         CFD%ED, CFD%dUdt, CFD%PhiU, CFD%BkHesPhiU, CFD%nbPhiU, 
     &         CFD%Uk, CFD%ArhoMassU, nuStab, CFD%nbGauss3D, 
     &         CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &         diff, CFD%Udt, CFD%UstabType, CFD%elMat, CFD%elRHS, 
     &         err
     &         )
            endif 
         endif
      endif 

! L'EQUATION D'ENERGIE 
      if(CFD%thermic) then
! TERME DE CONVECTION
         call ConvectionT
     &   (
     &   CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%Uk, CFD%T, CFD%PhiT, 
     &   CFD%BkGradPhiT, CFD%nbPhiT, CFD%GradTk, CFD%ArhoCvConvT, 
     &   CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &   diff, CFD%elMat, CFD%elRHS, err
     &   )
! TERME DE DIFFUSION
         call DiffusionT
     &   (
     &   CFD%ED, CFD%nbPhiU, CFD%T, CFD%BkGradPhiT, CFD%nbPhiT, 
     &   CFD%GradTk, CFD%ACkDiffT, CFD%AdCkDiffT, CFD%nbGauss3D, 
     &   CFD%Weight3D, CFD%absJac3D, buildmat, diff, CFD%elMat, 
     &   CFD%elRHS, err
     &   )
! TERME DE DISSIPATION VISQUEUSE
         if(CFD%isViscDiss)then
            call ViscousDissipation
     &      (
     &      CFD%ED, CFD%BkGradPhiU, CFD%nbPhiU, CFD%PhiT, CFD%nbPhiT, 
     &      CFD%GammaUk, CFD%AViscDiss, CFD%AdViscDiss, CFD%nbGauss3D, 
     &      CFD%Weight3D, CFD%absJac3D, buildmat, diff, CFD%dU, 
     &      CFD%elMat, CFD%elRHS, err
     &      )
         endif

         if(CFD%unsteady)then 
! TERME DE MASSE
            call MassT
     &      (
     &      CFD%ED, CFD%dTdt, CFD%PhiT, CFD%nbPhiT, CFD%ArhoCvMassT, 
     &      CFD%Tdt, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &      buildmat, diff, CFD%elMat, CFD%elRHS, err
     &      )
         endif 

! STABILISATION DE L'EQUATION D'ENERGIE 
         if(CFD%TStabilize)then
! STABILISATION DU TERME DE CONVECTION
            call SUPGConvectionT
     &      (
     &      CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%T, CFD%BkGradPhiT, 
     &      CFD%nbPhiT, CFD%Uk, CFD%GradTk, CFD%ArhoCvMassT, 
     &      alphaStab, CFD%nbGauss3D, CFD%Weight3D, 
     &      CFD%absJac3D, CFD%elDim, buildmat, diff, CFD%dU, 
     &      CFD%elMat, CFD%elRHS, err
     &      )
! STABILISATION DU TERME DE DUFFISION
            call SUPGDiffusionT
     &      (
     &      CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%T, CFD%BkGradPhiT, 
     &      CFD%BkHesPhiT, CFD%nbPhiT, CFD%Uk, CFD%DivGradTk,  
     &      CFD%ACkDiffT, alphaStab, CFD%nbGauss3D, CFD%Weight3D, 
     &      CFD%absJac3D, CFD%elDim, buildmat, diff, CFD%dU, 
     &      CFD%elMat, CFD%elRHS, err
     &      )

! STABILISATION DU TERME DE DISSIPATION 
            if(CFD%isViscDiss)then
               call SUPGViscousDissipation
     &         (
     &         CFD%ED, CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, CFD%T, 
     &         CFD%BkGradPhiT, CFD%nbPhiT, CFD%Uk, CFD%GammaUk, 
     &         CFD%AViscDiss, alphaStab, CFD%nbGauss3D, CFD%Weight3D, 
     &         CFD%absJac3D, CFD%elDim, buildmat, diff, CFD%dU, 
     &         CFD%elMat, CFD%elRHS, err
     &         )
            endif

            if(CFD%unsteady)then
! STABILISATION DU TERME DE MASSE
               call SUPGMassT
     &         (
     &         CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%dTdt, CFD%PhiT, 
     &         CFD%BkGradPhiT, CFD%nbPhiT, CFD%Uk, CFD%dTkdt, 
     &         CFD%ArhoCvMassT, alphaStab, CFD%Tdt, CFD%nbGauss3D, 
     &         CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &         diff, CFD%dU, CFD%elMat, CFD%elRHS, err
     &         )
            endif 
         endif
      endif

! L'EQUATION DE TRANSPORT 
! ATTENTION : UHalf CONTIENT 0.5D0*(U+Ui) SI ON EST EN TRANSITOIRE
!             ET QUE SEULE L'EQUATION DE TRANSPORT UTILISE IMR. SI 
!             SE N'EST PAS LE CAS, ALORS UHalf = U.
      if(CFD%multiPhase) then
         call TransportF
     &   (
     &   CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%UHalfk, CFD%F, CFD%PhiF, 
     &   CFD%BkGradPhiF, CFD%nbPhiF, CFD%GradFk, CFD%nbGauss3D, 
     &   CFD%Weight3D, CFD%absJac3D, buildmat, diff, CFD%elMat, 
     &   CFD%elRHS, err
     &   )

         if(CFD%unsteady) then
            call MassF
     &      (
     &      CFD%ED, CFD%dFdt, CFD%PhiF, CFD%nbPhiF, CFD%Fdt, 
     &      CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &      diff, CFD%elMat, CFD%elRHS, err
     &      )
         endif

! STABILISATION DE L'EQUATION DE TRANSPORT
         if(CFD%FStabilize)then
            call SUPGTransportF
     &      (
     &      CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%F, CFD%BkGradPhiF, 
     &      CFD%nbPhiF, CFD%UHalfk, CFD%GradFk, CFD%nbGauss3D, 
     &      CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &      diff, CFD%dU, CFD%elMat, CFD%elRHS, err
     &      )

            if(CFD%unsteady)then
               call SUPGMassF
     &         (
     &         CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%dFdt, CFD%PhiF, 
     &         CFD%BkGradPhiF, CFD%nbPhiF, CFD%UHalfk, CFD%dFkdt, 
     &         CFD%Fdt, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D,  
     &         CFD%elDim,buildmat, diff, CFD%dU, CFD%elMat, 
     &         CFD%elRHS, err
     &         )
            endif
         endif 
      endif

      err = OK()
      return
      end subroutine Stokes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NavierStokes(CFD, time, buildmat, diff, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)              :: CFD
      double precision, intent(in)              :: time
      logical, intent(in)                       :: buildMat
      logical, intent(in)                       :: diff
      integer, intent(out)                      :: err
      
! VARIABLES
      double precision, dimension(3)            :: Omega    
      double precision                          :: rhoAvr
      double precision                          :: muAvr
      double precision                          :: CkAvr
      double precision                          :: rhoCvAvr
      double precision                          :: nuStab
      double precision                          :: alphaStab
      double precision                          :: betaStab
      
! INITIALISATION 
! EQUATION DU MOUVEMENT      
      rhoAvr = WeightAverage(CFD%ArhoConvU, CFD%nbGauss3D, CFD%Weight3D)
      muAvr  = WeightAverage(CFD%AmuDiffU, CFD%nbGauss3D, CFD%Weight3D)
      nuStab    = muAvr/rhoAvr
! EQUATION D'ENERGIE
      if(CFD%thermic)then
         CkAvr = WeightAverage(CFD%ACkDiffT, CFD%nbGauss3D,CFD%Weight3D)
         rhoCvAvr=
     &   WeightAverage(CFD%ArhoCvConvT, CFD%nbGauss3D, CFD%Weight3D)
         alphaStab = CkAvr/(rhoCvAvr)
      endif 
! EQUATION DE TRANSPORT
      betaStab  = 0.0d0

! CONSTRUCTION DE LA MATRICE ELEMENTAIRE DU PROBLEME DE NAVIER-Stokes
! LE TERME DE PRESSION ET DE CONTINUITE
      call PressCont
     &  (
     &  CFD%ED, CFD%AdimCoeff(5), CFD%U, CFD%PhiU, CFD%BkGradPhiU, 
     &  CFD%nbPhiU, CFD%P, CFD%PhiP, CFD%nbPhiP, CFD%nbGauss3D, 
     &  CFD%Weight3D, CFD%absJac3D, buildmat, diff, CFD%elMat, 
     &  CFD%elRHS, err
     &  )

! LE TERME DE CONVECTION 
      call ConvectionU
     &  (
     &  CFD%ED, CFD%U, CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, CFD%Uk, 
     &  CFD%GradUk, CFD%ArhoConvU, CFD%nbGauss3D, CFD%Weight3D, 
     &  CFD%absJac3D, buildmat, diff, CFD%elMat, CFD%elRHS, err
     &  )

! LE TERME VISQUEUX
      call Viscous
     &  (
     &  CFD%ED, CFD%U, CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, CFD%Uk, 
     &  CFD%GradUk, CFD%GammaUk, CFD%AmuDiffU, CFD%AdmuDiffU, 
     &  CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &  diff, CFD%elMat, CFD%elRHS, err
     &  )

! LE TERME DE FORCE
! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
      call Force
     &  (
     &  CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%Forcek, CFD%DForcek, 
     &  CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &  diff, CFD%elMat, CFD%elRHS, err
     &  )

! LA FORCE DE CORIOLIS
      if(CFD%isCoriolis)then
         Omega = AngularVelocity(time)
         call Coriolis
     &   (
     &   CFD%ED, CFD%U, CFD%PhiU, CFD%nbPhiU, Omega, CFD%ACoriolis, 
     &   CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &   diff, CFD%elMat, CFD%elRHS, err
     &   )
      endif

! LE TERME TRANSITOIRE
      if(CFD%unsteady) then
         call MassU
     &   (
     &   CFD%ED, CFD%dUdt, CFD%PhiU, CFD%nbPhiU, CFD%Udt, CFD%ArhoMassU, 
     &   CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &   diff, CFD%elMat, CFD%elRHS, err
     &   )
      endif


! STABILISATION DES EQUATIONS DU PROBLEME DE Stokes
      if(CFD%UStabilize)then
! TERME DE CONTINUITE (CONTRAINTE)
! GradDiv
         call GradDivStab
     &   (
     &   CFD%ED, CFD%AdimCoeff(5), CFD%U, CFD%BkGradPhiU, CFD%nbPhiU, 
     &   CFD%Uk, nuStab, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &   CFD%elDim, buildmat, diff, CFD%elMat, CFD%elRHS, err
     &   )

! LE TERME DE PRESSION 
! SUPG
      call SUPGPress
     &  (
     &  CFD%ED, CFD%AdimCoeff(5), CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, 
     &  CFD%P, CFD%BkGradPhiP, CFD%nbPhiP, CFD%Uk, CFD% GradPk, nuStab, 
     &  CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, CFD%elDim, 
     &  buildmat, diff, CFD%elMat, CFD%elRHS, err
     &  )

! LE TERME DE CONVECTION
! SUPG
      call SUPGConvectionU
     &  (
     &  CFD%ED, CFD%U, CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, CFD%Uk, 
     &  CFD%GradUk, CFD%ArhoConvU, nuStab, CFD%nbGauss3D, 
     &  CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, diff, 
     &  CFD%dU, CFD%elMat, CFD%elRHS, err
     &  )

! LE TERME VISQUEUX
! SUPG
      call SUPGViscous
     &  (
     &  CFD%ED, CFD%U, CFD%PhiU, CFD%BkGradPhiU, CFD%BkHesPhiU, 
     &  CFD%nbPhiU, CFD%Uk, CFD%DivGammaUk, CFD%AmuDiffU, nuStab, 
     &  CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, CFD%elDim, 
     &  buildmat, diff, CFD%elMat, CFD%elRHS, err
     &  )

! LE TERME DE FORCE
! SUPG
      call SUPGForce
     &  (
     &  CFD%ED, CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, CFD%Forcek, 
     &  CFD%DForcek, CFD%Uk, nuStab, CFD%nbGauss3D, CFD%Weight3D, 
     &  CFD%absJac3D, CFD%elDim, buildmat, diff, CFD%elMat, 
     &  CFD%elRHS, err
     &  )

! LE TERME TRANSITOIRE
! SUPG
      if(CFD%unsteady) then
         call SUPGMassU
     &   (
     &   CFD%ED, CFD%U, CFD%dUdt, CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, 
     &   CFD%Uk, CFD%dUkdt, CFD%ArhoMassU, nuStab, CFD%nbGauss3D, 
     &   CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, diff, 
     &   CFD%Udt, CFD%elMat, CFD%elRHS, err
     &   )
      endif

! TERME DE PRESSION
! PSPG
         call PSPGPress
     &   (
     &   CFD%ED, CFD%AdimCoeff(5), CFD%P, CFD%BkGradPhiP, CFD%nbPhiP, 
     &   CFD%Uk, nuStab, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &   CFD%elDim, buildmat, diff, CFD%elMat, CFD%elRHS, err
     &   )
! TERME DE CONVECTION
! PSPG
         call PSPGConvectionU
     &   (
     &   CFD%ED, CFD%U, CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, 
     &   CFD%BkGradPhiP, CFD%nbPhiP, CFD%Uk, CFD%GradUk, CFD%ArhoConvU, 
     &   nuStab, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, CFD%elDim, 
     &   buildmat, diff, CFD%dU, CFD%elMat, CFD%elRHS, err
     &   )

! TERME VISQUEUX
! PSPG
         call PSPGViscous
     &   (
     &   CFD%ED, CFD%U, CFD%BkHesPhiU, CFD%nbPhiU, CFD%BkGradPhiP, 
     &   CFD%nbPhiP, CFD%Uk, CFD%AmuDiffU, nuStab, CFD%nbGauss3D, 
     &   CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, diff, 
     &   CFD%elMat, CFD%elRHS, err
     &   )

! TERME DE FORCE
! PSPG
         call PSPGForce
     &   (
     &   CFD%ED, CFD%BkGradPhiP, CFD%nbPhiP, CFD%Forcek, CFD%DForcek, 
     &   CFD%Uk, nuStab, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &   CFD%elDim, buildmat, diff, CFD%elMat, CFD%elRHS, err
     &   )

! TERME TRANSITOIRE
         if(CFD%unsteady)then
! PSPG      
            call PSPGMassU
     &      (
     &      CFD%ED, CFD%dUdt, CFD%PhiU, CFD%nbPhiU, CFD%BkGradPhiP, 
     &      CFD%nbPhiP, CFD%Uk, CFD%ArhoMassU, nuStab, CFD%nbGauss3D, 
     &      CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &      diff, CFD%Udt, CFD%elMat, CFD%elRHS, err
     &      )
         endif

! TERMES SUPPLEMENTAIRE POUR GALERKIN LEAST SQUARE ET DOUGLES-WANG
         if(trim(CFD%UStabType)=='GLS'.or.trim(CFD%UStabType)=='DW')then
! TERME DE PRESSION
! GLSDW
            call GLSDWPress
     &      (
     &      CFD%ED, CFD%AdimCoeff(5), CFD%BkHesPhiU, CFD%nbPhiU, CFD%P, 
     &      CFD%BkGradPhiP, CFD%nbPhiP, CFD%Uk, nuStab, CFD%nbGauss3D, 
     &      CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &      diff, CFD%elMat, CFD%elRHS, CFD%UStabType, err
     &      )
! TERME CONVECTION
! GLSDW
            call GLSDWConvectionU
     &      (
     &      CFD%ED, CFD%U, CFD%PhiU, CFD%BkGradPhiU, CFD%BkHesPhiU, 
     &      CFD%nbPhiU, CFD%Uk, CFD%GradUk, CFD%ArhoConvU, nuStab, 
     &      CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, CFD%elDim, 
     &      buildmat, diff, CFD%UstabType, CFD%elMat, CFD%elRHS, 
     &      err
     &      )
! TERME VISQUEUX
! GLSDW
            call GLSDWViscous
     &      (
     &      CFD%ED, CFD%U, CFD%BkHesPhiU, CFD%nbPhiU, CFD%Uk, 
     &      CFD%AmuDiffU, nuStab, CFD%nbGauss3D, CFD%Weight3D, 
     &      CFD%absJac3D, CFD%elDim, buildmat, diff, 
     &      CFD%UStabType, CFD%elMat, CFD%elRHS, err
     &      )
! TERME DE FORCE
! GLSDW
            call GLSDWForce
     &      (
     &      CFD%ED, CFD%BkHesPhiU, CFD%nbPhiU, CFD%Forcek, CFD%DForcek, 
     &      CFD%Uk, nuStab, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &      CFD%elDim, buildmat, diff, CFD%UStabType, 
     &      CFD%elMat, CFD%elRHS, err
     &      )

! TERME DE MASSE
! GLSDW
            if(CFD%unsteady)then
               call GLSDWMassU
     &         (
     &         CFD%ED, CFD%dUdt, CFD%PhiU, CFD%BkHesPhiU, CFD%nbPhiU, 
     &         CFD%Uk, CFD%ArhoMassU, nuStab, CFD%nbGauss3D, 
     &         CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &         diff, CFD%Udt, CFD%UstabType, CFD%elMat, CFD%elRHS, 
     &         err
     &         )
            endif 
         endif
      endif 

! L'EQUATION D'ENERGIE 
      if(CFD%thermic) then
! TERME DE CONVECTION
         call ConvectionT
     &   (
     &   CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%Uk, CFD%T, CFD%PhiT, 
     &   CFD%BkGradPhiT, CFD%nbPhiT, CFD%GradTk, CFD%ArhoCvConvT, 
     &   CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &   diff, CFD%elMat, CFD%elRHS, err
     &   )
! TERME DE DIFFUSION
         call DiffusionT
     &   (
     &   CFD%ED, CFD%nbPhiU, CFD%T, CFD%BkGradPhiT, CFD%nbPhiT, 
     &   CFD%GradTk, CFD%ACkDiffT, CFD%AdCkDiffT, CFD%nbGauss3D, 
     &   CFD%Weight3D, CFD%absJac3D, buildmat, diff, CFD%elMat, 
     &   CFD%elRHS, err
     &   )
! TERME DE DISSIPATION VISQUEUSE
         if(CFD%isViscDiss)then
            call ViscousDissipation
     &      (
     &      CFD%ED, CFD%BkGradPhiU, CFD%nbPhiU, CFD%PhiT, CFD%nbPhiT, 
     &      CFD%GammaUk, CFD%AViscDiss, CFD%AdViscDiss, CFD%nbGauss3D, 
     &      CFD%Weight3D, CFD%absJac3D, buildmat, diff, CFD%dU, 
     &      CFD%elMat, CFD%elRHS, err
     &      )
         endif

         if(CFD%unsteady)then 
! TERME DE MASSE
            call MassT
     &      (
     &      CFD%ED, CFD%dTdt, CFD%PhiT, CFD%nbPhiT, CFD%ArhoCvMassT, 
     &      CFD%Tdt, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, 
     &      buildmat, diff, CFD%elMat, CFD%elRHS, err
     &      )
         endif 

! STABILISATION DE L'EQUATION D'ENERGIE 
         if(CFD%TStabilize)then
! STABILISATION DU TERME DE CONVECTION
            call SUPGConvectionT
     &      (
     &      CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%T, CFD%BkGradPhiT, 
     &      CFD%nbPhiT, CFD%Uk, CFD%GradTk, CFD%ArhoCvConvT, alphaStab, 
     &      CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, CFD%elDim, 
     &      buildmat, diff, CFD%dU, CFD%elMat, CFD%elRHS, err
     &      )
! STABILISATION DU TERME DE DUFFISION
            call SUPGDiffusionT
     &      (
     &      CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%T, CFD%BkGradPhiT, 
     &      CFD%BkHesPhiT, CFD%nbPhiT, CFD%Uk, CFD%DivGradTk, 
     &      CFD%ACkDiffT, alphaStab, CFD%nbGauss3D, CFD%Weight3D, 
     &      CFD%absJac3D, CFD%elDim, buildmat, diff, CFD%dU, 
     &      CFD%elMat, CFD%elRHS, err
     &      )

! STABILISATION DU TERME DE DISSIPATION 
            if(CFD%isViscDiss)then
               call SUPGViscousDissipation
     &         (
     &         CFD%ED, CFD%PhiU, CFD%BkGradPhiU, CFD%nbPhiU, CFD%T, 
     &         CFD%BkGradPhiT, CFD%nbPhiT, CFD%Uk, CFD%GammaUk, 
     &         CFD%AViscDiss, alphaStab, CFD%nbGauss3D, CFD%Weight3D, 
     &         CFD%absJac3D, CFD%elDim, buildmat, diff, CFD%dU, 
     &         CFD%elMat, CFD%elRHS, err
     &         )
            endif

            if(CFD%unsteady)then
! STABILISATION DU TERME DE MASSE
               call SUPGMassT
     &         (
     &         CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%dTdt, CFD%PhiT, 
     &         CFD%BkGradPhiT, CFD%nbPhiT, CFD%Uk, CFD%dTkdt,
     &         CFD%ArhoCvMassT, alphaStab, CFD%Tdt, CFD%nbGauss3D, 
     &         CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &         diff, CFD%dU, CFD%elMat, CFD%elRHS, err
     &         )
            endif 
         endif
      endif


! L'EQUATION DE TRANSPORT 
! ATTENTION : UHalf CONTIENT 0.5D0*(U+Ui) SI ON EST EN TRANSITOIRE
!             ET QUE SEULE L'EQUATION DE TRANSPORT UTILISE IMR. SI 
!             SE N'EST PAS LE CAS, ALORS UHalf = U.
      if(CFD%multiPhase) then
         call TransportF
     &   (
     &   CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%UHalfk, CFD%F, CFD%PhiF, 
     &   CFD%BkGradPhiF, CFD%nbPhiF, CFD%GradFk, CFD%nbGauss3D, 
     &   CFD%Weight3D, CFD%absJac3D, buildmat, diff, CFD%elMat, 
     &   CFD%elRHS, err
     &   )

         if(CFD%unsteady) then
            call MassF
     &      (
     &      CFD%ED, CFD%dFdt, CFD%PhiF, CFD%nbPhiF, CFD%Fdt, 
     &      CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D, buildmat, 
     &      diff, CFD%elMat, CFD%elRHS, err
     &      )
         endif

! STABILISATION DE L'EQUATION DE TRANSPORT
         if(CFD%FStabilize)then
            call SUPGTransportF
     &      (
     &      CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%F, CFD%BkGradPhiF, 
     &      CFD%nbPhiF, CFD%UHalfk, CFD%GradFk, CFD%nbGauss3D, 
     &      CFD%Weight3D, CFD%absJac3D, CFD%elDim, buildmat, 
     &      diff, CFD%dU, CFD%elMat, CFD%elRHS, err
     &      )

            if(CFD%unsteady)then
               call SUPGMassF
     &         (
     &         CFD%ED, CFD%PhiU, CFD%nbPhiU, CFD%dFdt, CFD%PhiF, 
     &         CFD%BkGradPhiF, CFD%nbPhiF, CFD%UHalfk, CFD%dFkdt, 
     &         CFD%Fdt, CFD%nbGauss3D, CFD%Weight3D, CFD%absJac3D,  
     &         CFD%elDim,buildmat, diff, CFD%dU, CFD%elMat, 
     &         CFD%elRHS, err
     &         )
            endif
         endif 
      endif

      err = OK()
      return
      end subroutine NavierStokes      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CFDAssembly
     &  (
     &  CFD, time, UTFP, UTFPi, UTFPii, pkrylov, Uzawa, RUzawa, diff, 
     &  buildMat, PERM, AMat, PMat, dUTFP, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                 :: CFD
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(inout):: UTFP
      double precision, dimension(:), intent(in)   :: UTFPi
      double precision, dimension(:), intent(in)   :: UTFPii
      logical, intent(in)                          :: pkrylov
      logical, intent(in)                          :: Uzawa
      double precision, intent(in)                 :: RUzawa
      logical, intent(in)                          :: diff
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: dUTFP
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES(S)
      integer                                   :: i            = 0
      integer                                   :: e            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0

! POUR LA CONDENSATION STATIQUE
      integer, dimension(:), pointer            :: R         => NULL()
      double precision, dimension(:), pointer   :: dB        => NULL()
      integer, dimension(:), pointer            :: B         => NULL()
      integer                                   :: nbB

      integer                                   :: AELDOF
      integer                                   :: BELDOF
      integer                                   :: ELDOF
      integer                                   :: AMatDim
      integer                                   :: PMatDim
      integer                                   :: nbUnknown
      integer                                   :: nbElement

!       double precision                          :: ti, tf
      integer                                   :: LBND, UBND

! POUR LES DOMAINES FICTIFS
      integer                                   :: degP

! POUR LE MOMENT, CETTE PATRICE EST STATIQUE.
! SI SA TAILLE S'AVERE INSUFFISANTE, IL FAUDRA VEILLER
! SOIT A AUGMENTER SA TAILLE OU A L'ALLOUER DYNAMIQUEMENT.
! NOTE : CHOISIR UNE PUISSANCE DE 2 SI POSSIBLE.
!        IL FAUT CONSIDERER CETTE MATRICE COMME UN WORKSPACE.
!        BREF, ON CHOISIT UNE TAILLE QUI PERMET DE GERER TOUS
!        LES ELEMENTS. IL NE FAUT PAS COMMENCER A MODIFIER CA 
!        A CHAQUE FOIS...

      integer                                   :: II
      integer                                   :: JJ
      double precision                          :: MF
      double precision                          :: ISO

      double precision, dimension(4)            :: RV
      integer                                   :: NN
      double precision                          :: P1

      call INIT_RANDOM_SEED()

! ACQUISITION D'INFORMATION 
! MODULE MESH
      nbElement  = getMeshNbElement(CFD%MD, err)
!       nbUnknown  = getMeshVarNbUnknown(CFD%MD,'',err)
      AMatDim = getColDim(AMat)
      PMatDim = 0
      if(pkrylov) PMatDim = getColDim(PMat)
      nbUnknown = MAX(AMatDim, PMatDim)

! MODULE ELEMENT
      ELDOF  = getVarELDOF(CFD%ED,'',err)
      BELDOF = getVarELDOF(CFD%ED,'P',err)
      AELDOF = ELDOF - BELDOF

      degP = getDegVar(CFD%ED,'P',err)

! VERIFICATION    
      IF(ELDOF > 128) THEN
         WRITE(IOS_STDOUT,'(A)') 
     & "LA MATRICE UZWMAT DE LA FONCTION CFDASSEMBLY EST"
         WRITE(IOS_STDOUT,'(A)') 
     & "DE DIMENSION INSUFFISANTE. VEILLEZ A L'AUGMENTER."
         STOP
      ENDIF

! INITIALISATION
      RHS   = 0.0d0

      if(buildMat) then
         call zerosMat(AMat)

         if(pkrylov)then
            call zerosMat(PMat)
         endif
      endif

! LA MASSE 
      CFD%mass = 0.0d0

! LES VOLUMES
      CFD%vols = 0.0d0

      ISO = getPseudoConcISO()

! ASSEMBLAGE
      do e = 1, nbElement
! INITIALISATION DES DONNES LOCALES
         call CFDAssemblySetup
     &   (
     &   CFD, e, time, UTFP, UTFPi, UTFPii, PERM, diff, dUTFP, err
     &   )

! CALCUL DE LA MASSE
         do i = 1, CFD%nbGauss3D
            CFD%mass=CFD%mass+CFD%rhok1(i)*CFD%Weight3D(i)*CFD%absJac3D
         enddo

! CALCUL DES VOLUMES A BRAS AVEC UN ALGORITHME D'INTEGRATION DE TYPE
! MONTE-CARLO. ON PEUT AMELIORER L'INTEGRALE EN AUGMENTANT NN.
         if(CFD%multiPhase)then
            NN = 1024
            MF = 0.0d0
            do i = 1, CFD%nbPhiF
               if(CFD%F(i) > ISO) MF = MF+1.0d0
            enddo
            if(MF < 1.0d0*CFD%nbPhiF .and. MF > 0.0d0)then
               do i = 1, NN 
                  call RANDOM_NUMBER(RV(2:4))
                  call DQSORT(RV,2,4)
   
                  RV(1)   = 0.0d0
                  RV(1:3) = RV(2:4)-RV(1:3)
                  RV(4)   = 1.0d0-RV(4)
   
                  P1 = sum(CFD%F(1:4)*RV(1:4))
                  if(P1 > ISO) MF = MF+1.0d0
               enddo
               MF = MF/(NN+CFD%nbPhiF)
            else
               MF = MF/CFD%nbPhiF
            endif

! VOLUME F < 0.5 APPROX
            CFD%vols(2) = CFD%vols(2) + (1.0d0-MF)*CFD%absJac3D/6.0d0
! VOLUME F > 0.5 APPROX
            CFD%vols(3) = CFD%vols(3) + MF*CFD%absJac3D/6.0d0
         endif
          
! VOLUME TOTAL
         CFD%vols(1) = CFD%vols(1) + CFD%absJac3D/6.0d0         

! POUR LA RECCUPERATION DE LA RPESSION POUR UZAWA
         if(Uzawa) call UzawaMethod(CFD, RUzawa, UTFP, dUTFP, err)

! CONSTRUCTION DU SYSTEME ELEMENTAIRE
         select case(trim(CFD%problem))
         case ('STOKES')
            call Stokes(CFD, time, buildmat, diff, err)

         case ('NAVIER-STOKES')
            call NavierStokes(CFD, time, buildmat, diff, err)

         case default 
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'CFDAssembly','Probleme inconnu')
            return
         end select

! COMDENSATION STATIQUE
! CFD%R est l'identite i.e. CFD%R(i) = i
         R => CFD%R 
         if(isStaticCond(CFD%ED,err)) then
            II   = getNbCondDOF(CFD%ED,err)
            JJ   = ELDOF - II + 1

            call ElMatStaticCond
     &      (
     &      CFD%ED, CFD%elmat, CFD%elRHS, ELDOF, AELDOF, BELDOF, R, dB, 
     &      B, nbB, CFD%SCEQNS(1:II,1:JJ,1), CFD%eldUTFP, err
     &      )

! MISE A JOUR DES DDL DES BULLES CONDENSEES
            do i = 1, nbB
               m = CFD%elNumbr(B(i))
               
               dUTFP(m) = dUTFP(m) + dB(i)
               UTFP(m)  = UTFP(m) + dB(i)
            enddo
         endif

! ON ASSEMBLE LE TOUT

! ASSEMBLAGE POUR LES METHODES PROJETEES
         if(buildMat .and. pkrylov) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, ELDOF
               numi = CFD%elNumbr(R(m))
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + CFD%elRHS(m)
                  do n = 1, AELDOF
                     numj = CFD%elNumbr(R(n))
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        if(isElMatNonZero(CFD%ED,m,n,err)) then
                           if(m <= AELDOF) then
                              call addMat
     &                        (
     &                        AMat, numi, numj, CFD%elMat(m,n), err
     &                        )
                           else
                              call addMat
     &                        (
     &                        PMat, numi, numj, CFD%elMat(m,n), err
     &                        )
                           endif
                           if(err/=OK()) STOP
                        endif 
                     endif 
                  enddo
               endif
            enddo

! ASSEMBLAGE POUR UZAWA DECOUPLE AVEC PRESSION DISCONTINUE
! DANS CE CAS, ON A SEULEMENT BESOIN D'ASSEMBLER A.
         elseif(buildMat .and. Uzawa) then
            do m = 1, ELDOF
               numi = CFD%elNumbr(R(m))
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + CFD%elRHS(m)
                  do n = 1, AELDOF
                     numj = CFD%elNumbr(R(n))
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        if(isElMatNonZero(CFD%ED,m,n,err)) then
                           if(m <= AELDOF) then
                              call addMat
     &                        (
     &                        AMat, numi, numj, CFD%elMat(m,n), err
     &                        )
                           endif
                           if(err/=OK()) STOP
                        endif 
                     endif 
                  enddo
               endif
            enddo

! ASSEMBLAGE POUR LES METHODES DIRECTES ET ITERATIVES NON-PROJETEES
         elseif(buildMat) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, ELDOF
               numi = CFD%elNumbr(R(m))
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + CFD%elRHS(m)
                  do n = 1, ELDOF
                     numj = CFD%elNumbr(R(n))
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        if(isElMatNonZero(CFD%ED,m,n,err)) then
                           call addMat
     &                     (
     &                     AMat, numi, numj, CFD%elMat(m,n), err
     &                     )
                           if(err /= OK()) STOP
                        endif 
                     endif 
                  enddo
               endif
            enddo

         else
! ICI ON ASSEMBLE SEULEMENT LE MEMBRE DE DROITE
            do m = 1, ELDOF
               numi = CFD%elNumbr(R(m))
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + CFD%elRHS(m)
               endif
            enddo
         endif
      enddo

! PROJECTION POUR LES METHODES PROJETEES
      if(pkrylov) then
         do i = 1, AMatDim
            call addMat(PMat, i, i, 1.0d0, err)
            if(err/=OK()) STOP
         enddo

         if(isMatStorage(AMat,'DCRS')  .or. 
     &      isMatStorage(AMat,'DCCS')) then
            do i = 1, AMatDim
               call addMat(AMat, i, i, 0.0d0, err)
               if(err/=OK()) STOP
            enddo
         endif

         if(isMatStorage(PMat,'DCRS')  .or. 
     &      isMatStorage(PMat,'DCCS')) then
            do i = AMatDim+1, PMatDim
               call addMat(PMat, i, i, 0.0d0, err)
               if(err/=OK()) STOP
            enddo
         endif
! POUR L'UTILISATION DE PRECONDITIONNEURS POUR LES METHODES ITERATIVES
      elseif(isMatStorage(AMat,'DCRS')   .or.
     &       isMatStorage(AMat,'DCCS')) then

         do i = 1, AMatDim
            call addMat(AMat, i, i, 0.0d0, err)
            if(err/=OK()) STOP
         enddo
      endif

! ASSEMBLAGE DES CONTRAINTES 
! CAS DES POINTS DE CONTROLES
      if(isCtrlPt(CFD%MD))then
         call CtrlPtAssembly(CFD,UTFP,PERM,AMat,PMat,RHS,err)
      endif

! CONTRAITES DE DIRICHET DIRECTIONELLES
      if(isDirCnd(CFD%MD))then
         call DirCndAssembly(CFD,time,UTFP,PERM,AMat,PMat,RHS,err)
      endif

! CONTRAITES DE PERIODICITE
      if(isPerCnd(CFD%MD))then
         call PerCndAssembly(CFD,UTFP,PERM,AMat,PMat,RHS,err)
      endif

! CONTRAITES DE DEBITS
      if(isDebit(CFD%MD))then
         call DebitAssembly(CFD,time,UTFP,PERM,AMat,PMat,RHS,err)
      endif

! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE 
! DROITE EST PLUS PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
      do i = 1, nbUnknown
         if(ABS(RHS(i)) <= epsilon(1.0d0)) RHS(i)=0.0d0
      enddo

      err = OK()
      return
      end subroutine CFDAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine UzawaMethod(CFD, RUzawa, UTFP, dUTFP, err)
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                 :: CFD
      double precision, intent(in)                 :: RUzawa
      double precision, dimension(:), intent(inout):: UTFP
      double precision, dimension(:), intent(inout):: dUTFP
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: ELDOF
      integer                                   :: AELDOF
      integer                                   :: BELDOF
      integer                                   :: degP
      integer                                   :: m
      integer                                   :: n
      integer                                   :: i
      integer                                   :: j
      integer                                   :: numi

! POUR LE MOMENT, CETTE PATRICE EST STATIQUE.
! SI SA TAILLE S'AVERE INSUFFISANTE, IL FAUDRA VEILLER
! SOIT A AUGMENTER SA TAILLE OU A L'ALLOUER DYNAMIQUEMENT.
! NOTE : CHOISIR UNE PUISSANCE DE 2 SI POSSIBLE.
!        IL FAUT CONSIDERER CETTE MATRICE COMME UN WORKSPACE.
!        BREF, ON CHOISIT UNE TAILLE QUI PERMET DE GERER TOUS
!        LES ELEMENTS. IL NE FAUT PAS COMMENCER A MODIFIER CA 
!        A CHAQUE FOIS...
      double precision, dimension(128,128)      :: UZWMAT
      double precision                          :: rBu


! MODULE ELEMENT
      ELDOF  = getVarELDOF(CFD%ED,'',err)
      BELDOF = getVarELDOF(CFD%ED,'P',err)
      AELDOF = ELDOF - BELDOF

      degP = getDegVar(CFD%ED,'P',err)

! VERIFICATION    
      IF(ELDOF > 128) THEN
         WRITE(IOS_STDOUT,'(A)') 
     & "LA MATRICE UZWMAT DE LA FONCTION CFDAssembly EST"
         WRITE(IOS_STDOUT,'(A)') 
     & "DE DIMENSION INSUFFISANTE. VEILLEZ A L'AUGMENTER."
         STOP
      ENDIF


      UZWMAT = 0.0d0
      call PressCont
     &  (
     &  CFD%ED, CFD%AdimCoeff(5), CFD%U, CFD%PhiU, CFD%BkGradPhiU, 
     &  CFD%nbPhiU, CFD%P, CFD%PhiP, CFD%nbPhiP, CFD%nbGauss3D, 
     &  CFD%Weight3D, CFD%absJac3D, .true., .false., CFD%elMat, 
     &  CFD%elRHS, err
     &  )

! PARTITIONNEMENT DE INDICES
      m = AELDOF + 1
      n = AELDOF + BELDOF

! CORRECTION DE LA PRESSION 
      do i = AELDOF + 1, AELDOF + BELDOF
         numi = CFD%elNumbr(i)
         rBu  = 0.0d0

         do j = 1, AELDOF
            rBu = rBu + Ruzawa*CFD%elMat(i,j)*CFD%U(j)
         enddo

         j = i - AELDOF
         dUTFP(numi) = dUTFP(numi) + rBu
         UTFP(numi)  = UTFP(numi)  + rBu
         CFD%P(j)    = UTFP(numi)
      enddo

! BtB = GRAD*DIVH
      call DGEMM
     &  (
     &  'N', 'N', AELDOF, AELDOF, BELDOF, 1.0d0,  
     &   CFD%elMat(1:AELDOF,m:n), AELDOF, CFD%elMat(m:n,1:AELDOF), 
     &   BELDOF, 0.0d0,  UZWMAT(1:AELDOF,1:AELDOF), AELDOF
     &  )

! REMISE A ZERO DU SYSTEME ELEMENTAIRE
      CFD%elMat = 0.0d0
      CFD%elRHS = 0.0d0

! AJOUT DE LA PENALITE A LA MATRICE ELEMENTAIRE
      do i = 1, AELDOF
         do j = 1, AELDOF
            CFD%elMat(i,j) = CFD%elMat(i,j) + Ruzawa*UZWMAT(i,j)
            CFD%elRHS(i)   = CFD%elRHS(i) - Ruzawa*UZWMAT(i,j)*CFD%U(j)
         enddo 
      enddo
      end subroutine UzawaMethod      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CFDWriteSolution
     &  (
     &  CFD, filename, maxTimeStep, iterNb, time, UTFP, err, restart
     &  )
      implicit none 
! ARGUMENT(S)
      type(CFDData), intent(inout)                    :: CFD
      character(len=*), intent(in)                    :: filename
      integer, intent(in)                             :: maxTimeStep
      integer, intent(in)                             :: iterNb
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(in)      :: UTFP
      integer, intent(out)                            :: err
      logical, optional                               :: restart
      

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: k 
      integer                                   :: e
      integer                                   :: nbElement
      integer                                   :: elNbVert
      double precision, dimension(:,:), pointer :: elcoord      =>NULL()
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      logical, dimension(:), pointer            :: CtrlPtHull   =>NULL()
      integer                                   :: nbOfZero     = 0
      integer                                   :: nbz
      integer                                   :: nbDOF
      integer                                   :: nbOpt
      integer                                   :: nbOptDOF
      double precision                          :: dt0
      double precision                          :: dt1
      double precision, dimension(:,:), pointer :: Psi          =>NULL()
      integer                                   :: nbPsi
      double precision                          :: jac
      integer                                   :: idum
      
! ATTENTION ICI J'UTILISE LE FAIT QUE JE SAIS QUE P1DISC A 4 FONCTIONS
! D'INTERPOLATION. CE N'EST PAS PROPRE COMME FACON DE FAIRE, MAIS CA 
! EVITE D'ALLOUER.
      double precision, dimension(10)           :: ProjMat
      double precision, dimension(4)            :: ProjVar
      double precision, dimension(4)            :: RHS
      double precision, dimension(4,4)          :: PsiVert
      double precision, dimension(4)            :: Coeff
      double precision                          :: a,b,c
 
! ALLOCATION
      call newPhi(CFD%Gauss3D,CFD%nbGauss3D,'P1DISC',Psi,nbPsi,err)

! INITIALISATION
      call getElCoord(CFD%ED,elCoord,err)
      PsiVert(1,1:4)   = 1.0d0
      PsiVert(2:4,1:4) = elCoord(1:3,1:4) - 0.25d0 
      
! ATTRIBUTION DU NOM DE FICHIER
      filename_ext = trim(filename)
      nbOfZero = FLOOR(LOG10(1.0d0*maxTimeStep))
      
      if(iterNb >= 0) then 
         filename_ext = trim(filename_ext)//'_'
      else 
         filename_ext = trim(filename_ext)//'_err_'
      endif
 
      if(iterNb == 0)then
         nbz = 0
      else
         nbz = FLOOR(LOG10(1.0d0*abs(iterNb)))
      endif

      if(nbOfZero /= 0 .and.  nbz < nbOfZero)then
         do i = 1, nbOfZero - nbz
            filename_ext = trim(filename_ext)//'0'
         enddo
      endif

! GESTION DU REDEMARRAGE
      idum = iterNb
      if(present(restart))then
         if(restart) idum = mod(iterNb,2)
      endif      
      filename_ext = trim(filename_ext)//trim(itoaF95(abs(idum))) 
      filename_ext = trim(filename_ext)//'.sol'
      
! ECRITURE DU FICHIER DE REDEMARRAGE
      if(present(restart))then 
         if(restart)then 
            write(IOS_STDOUT,'(a)') 
     &      "Ecriture de la solution de redemarrage"
         else
            write(IOS_STDOUT,'(a)') "Ecriture de la solution"
         endif
      else
         write(IOS_STDOUT,'(a)') "Ecriture de la solution"
      endif

      open(unit=IOS_SOL, file=trim(filename_ext), action='write')
      write(IOS_SOL, '(i0)')      iterNb
      
! LES DDLS
      nbDOF = getMeshNbDOF(CFD%MD, err)
      write(IOS_SOL, '(i0)') nbDOF
           
! GESTION DU REDEMARRAGE
      nbOptDOF = GetMeshNbOptDOF(CFD%MD)
      if(present(restart))then
         if(restart) nbOptDOF = 0
      endif
      write(IOS_SOL, '(i0)') nbOptDOF

! LES VARIABLES ESSENTIELLES 
      if(nbDOF > 0) then 
         do i = 1, nbDOF
           write(IOS_SOL,'(E23.16)') UTFP(i)
         enddo
      endif

! LES VARIABLES OPTIONNELLES
! GESTION DU REDEMARRAGE
      nbOpt = getMeshNbOptional(CFD%MD)
      if(present(restart))then
         if(restart) nbOpt = 0
      endif
     
      if(nbOpt > 0)then
! CONSTRUCTION DE LA MATRICE DE PROJECTION
         a       =  1.0d0/6.0d0
         b       =  1.0d0/160.d0
         c       = -1.0d0/480.0d0
        
         ProjMat = (/a, 0.0d0, b, 0.0d0, c, b, 0.0d0, c, c, b/)
         call DLLTFACTORIZE(4,ProjMat,err)
         
! RECUPERATION DE DONNEES         
         elNbVert  = getElNbVert(CFD%ED,err)
         nbElement = getMeshNbElement(CFD%MD, err)

! BOUCLE SUR LES /L/MENTS
         do e = 1, nbElement
! ON VA CHERCHER LA NUMEROTATION LOCALE
            call getMeshElNumbr(CFD%MD,CFD%ED,e,CFD%elNumbr, err)
            call getMeshElVertex(CFD%MD,CFD%ED,e,CFD%elVert,err)
            call getMeshElVertInd(CFD%MD,CFD%ED,e,CFD%elVertInd,err)  

! LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(CFD%elVert, CFD%Bk, jac, err)


!----------------------------------------------------------------------!
!                       LE CHAMP DE VITESSE

! LES COEFFICIENTS 
            call getElVarCoef(CFD%ED,'U',CFD%elNumbr,UTFP,CFD%U,err)

! TRANSFORMATION DES DERIVEES 
            call evalBkGradPhi
     &      (
     &      CFD%Bk, CFD%GradPhiU, CFD%nbPhiU, CFD%nbGauss3D, 
     &      CFD%BkGradPhiU, err
     &      )

! INTERPOLATION DE GRADU EN TOUT POINT DE GAUSS
            call evalGradVar
     &      (
     &      CFD%U,CFD%BkGradPhiU,CFD%nbPhiU,CFD%GradUk,err
     &      )

! INTERPOLATION DE GAMMAU EN TOUT POINT DE GAUSS
            call evalGammaVar
     &      (
     &      CFD%U, CFD%BkGradPhiU, CFD%nbPhiU, CFD%GammaUk, err
     &      )

! INTERPOLATION DE OMEGA EN TOUT POINT DE GAUSS
            call evalOmegaVar
     &      (
     &      CFD%U, CFD%BkGradPhiU, CFD%nbPhiU, CFD%OmegaUk, err
     &      )  
     
!----------------------------------------------------------------------!
!                       LA PSEUDO-CONCENTRATION

            if(CFD%multiPhase) then
! LES COEFFICIENTS
               call getElVarCoef
     &         (
     &         CFD%ED,'F',CFD%elNumbr,CFD%UTFPSTAR,CFD%Fhat,err
     &         )

! INTERPOLATION DE LA PSEUDO CONCENTRATION
               call evalVar(CFD%FHat,CFD%PhiF,CFD%nbPhiF,CFD%FHatk,err)
            endif     

         
! PROJECTION ET ECRITURE DES VARIABLES OPTIONNELLES
! LA VISCOSITE
            if(CFD%OptVar(1))then 
! FLUIDE 1
               call Viscosity
     &         (
     &         CFD%PD,CFD%nbGauss3D,1,CFD%GammaUk,CFD%muk1,err
     &         )

! FLUIDE 2
               if(CFD%multiPhase) then
                  call Viscosity
     &            (
     &            CFD%PD,CFD%nbGauss3D,2,CFD%GammaUk,CFD%muk1,err
     &            )
                  call PseudoConcMerge
     &            (
     &            CFD%nbGauss3D,CFD%FHatk,CFD%muk1,CFD%muk2
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &                     + CFD%muk1(k)*Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
            endif 
            
! LA DENSITE            
            if(CFD%OptVar(2))then 
! FLUIDE 1
               call Density(CFD%PD, CFD%nbGauss3D, 1, CFD%rhok1, err) 

! FLUIDE 2
               if(CFD%multiPhase) then
                  call Density(CFD%PD, CFD%nbGauss3D, 2, CFD%rhok2, err) 
                  call PseudoConcMerge
     &            (
     &            CFD%nbGauss3D,CFD%FHatk,CFD%rhok1,CFD%rhok2
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &                     + CFD%rhok1(k)*Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               ProjVar(1) = Coeff(1) 
     &                    - Coeff(2)*0.25d0 
     &                    - Coeff(3)*0.25d0 
     &                    - Coeff(4)*0.25d0
     
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
            endif             
            
! LA VISCOSITE TURBULENTE 
            if(CFD%OptVar(3))then 
! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
               do i = 1, CFD%nbPhiCD
                  j = CFD%elVertInd(i)
                  CFD%CD(i) = CFD%CD0(j)
               enddo
               call evalVar
     &         (
     &         CFD%CD, CFD%PhiCD, CFD%nbPhiCD, CFD%CDk, err
     &         )

! CALCUL DE LA VISCOTITE TURBULENTE
               call EddyViscosity
     &         (
     &         CFD%EddyType, CFD%nbGauss3D, CFD%CDk, CFD%delta,  
     &         CFD%GammaUk, CFD%OmegaUk, CFD%nuTurbk, err
     &         )
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &                     + CFD%nuTurbk(k)*Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
            endif                   

! CONDUCTIVITE THERMIQUE
            if(CFD%OptVar(4))then 
! FLUIDE 1
               call ThermalConductivity
     &         (
     &         CFD%PD,CFD%nbGauss3D,1,CFD%Ckk1,err
     &         )
               

! FLUIDE 2
               if(CFD%multiPhase) then
                  call ThermalConductivity
     &            (
     &            CFD%PD,CFD%nbGauss3D,2,CFD%Ckk2,err
     &            )
                  call PseudoConcMerge
     &            (
     &            CFD%nbGauss3D,CFD%FHatk,CFD%Ckk1,CFD%Ckk2
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &                     + CFD%Ckk1(k)*Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
            endif            
            
! CHALEUR SPECIFIQUE
            if(CFD%OptVar(5))then 
! FLUIDE 1
               call SpecificHeat
     &         (
     &         CFD%PD,CFD%nbGauss3D,1,CFD%Cvk1,err
     &         )
               

! FLUIDE 2
               if(CFD%multiPhase) then
                  call SpecificHeat
     &            (
     &            CFD%PD,CFD%nbGauss3D,2,CFD%Cvk2,err
     &            )
                  call PseudoConcMerge
     &            (
     &            CFD%nbGauss3D,CFD%FHatk,CFD%Cvk1,CFD%Cvk2
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &                     + CFD%Cvk1(k)*Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
            endif 
            
! LA DIFFUSIVITE THERMIQUE TURBULENTE 
            if(CFD%OptVar(6))then 
! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
               do i = 1, CFD%nbPhiCD
                  j = CFD%elVertInd(i)
                  CFD%CD(i) = CFD%CD0(j)
               enddo
               call evalVar
     &         (
     &         CFD%CD, CFD%PhiCD, CFD%nbPhiCD, CFD%CDk, err
     &         )

! CALCUL DE LA VISCOTITE TURBULENTE
               call EddyViscosity
     &         (
     &         CFD%EddyType, CFD%nbGauss3D, CFD%CDk, CFD%delta,  
     &         CFD%GammaUk, CFD%OmegaUk, CFD%nuTurbk, err
     &         )

! DIFFUSIVITE THERMIQUE TURBULENTE
               call EddyThermalDiffusivity
     &         (
     &         CFD%nuTurbk, CFD%Prt, CFD%aTurbk, err
     &         )
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &                     + CFD%aTurbk(k)*Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
            endif 
            
! LA COURBURE
            if(CFD%OptVar(7))then 
! INTERPOLATION DE LA COURBURE (J'UTILISE LA PREMIERE COMPOSANTE DU
! VECTEUR POUR FAIRE CA. CA EVITE D'ALLOUER....) 
               do i = 1, elNbVert
                  k = CFD%elVertInd(i)
                  CFD%CapForceCoef(1,i) = CFD%kappa(k)
               enddo 

! CALCUL DE LA COURBURE
               call evalVar
     &         (
     &         CFD%CapForceCoef(1,:), CFD%PhiP1, CFD%nbPhiP1, 
     &         CFD%CapForcek(1,:), err
     &         )             
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &          + CFD%CapForcek(1,k)*Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
            endif     
            
            
! LA FORCE CAPILLAIRE
            if(CFD%OptVar(8))then 
! INTERPOLATION DE LA FORCE CAPILLAIRE
               do i = 1, elNbVert
                  k = CFD%elVertInd(i)
                  CFD%CapForceCoef(:,i) = CFD%CapForce(:,k)
               enddo 

! CALCUL DE LA FORCE CAPILLAIRE
               call evalGradVar
     &         (
     &         CFD%CapForceCoef, CFD%PhiP1, CFD%nbPhiP1, CFD%CapForcek, 
     &         err
     &         )
                         
! INTEGRATION
               do i = 1,3 
                  RHS = 0.0d0
                  do k = 1,CFD%nbGauss3D
                     RHS(1:4) = RHS(1:4) 
     &             + CFD%CapForcek(i,k)*Psi(1:4,k)*CFD%Weight3D(k)
                  enddo
            
! PROJECTION            
                  call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
                  do j = 1,4
                     ProjVar(j) = Coeff(1)*PsiVert(1,j)
     &                          + Coeff(2)*PsiVert(2,j)
     &                          + Coeff(3)*PsiVert(3,j)
     &                          + Coeff(4)*PsiVert(4,j)
               
                     write(IOS_SOL, '(E23.16)') ProjVar(j)
                  enddo
               enddo
            endif  
            
! LA VORTICITE
            if(CFD%OptVar(9))then 
! COMPOSANTE 1            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &          + (CFD%gradUk(3,2,k)-CFD%gradUk(2,3,k))
     &          *  Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
               
! COMPOSANTE 2            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &          + (CFD%gradUk(1,3,k)-CFD%gradUk(3,1,k))
     &          *  Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
               
! COMPOSANTE 3            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &          + (CFD%gradUk(2,1,k)-CFD%gradUk(1,2,k))
     &          *  Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo                          
            endif                    
            
!  LE TENSEUR DU TAUX DES DEFORMATIONS
            if(CFD%OptVar(10))then 
! COMPOSANTE 12            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &          + 0.5d0*(CFD%gradUk(1,2,k)+CFD%gradUk(2,1,k))
     &          *  Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
               
! COMPOSANTE 13            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &          + 0.5d0*(CFD%gradUk(1,3,k)+CFD%gradUk(3,1,k))
     &          *  Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
               
! COMPOSANTE 23            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &          + 0.5d0*(CFD%gradUk(2,3,k)+CFD%gradUk(3,2,k))
     &          *  Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo                          
            endif  
            
!  LA DIVERGENCE
            if(CFD%OptVar(11))then            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,CFD%nbGauss3D
                  RHS(1:4) = RHS(1:4) 
     &          +(CFD%gradUk(1,1,k)+CFD%gradUk(2,2,k)+CFD%gradUk(3,3,k))
     &          * Psi(1:4,k)*CFD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               
                  write(IOS_SOL, '(E23.16)') ProjVar(i)
               enddo
            endif  
            
! L'ENVELOPPE DES POINTS DE CONTROL
            if(CFD%OptVar(12))then
               call getMeshCtrlPtHull(CFD%MD,CtrlPtHull,err)
               idum = getMeshNbGeoNode(CFD%MD,err)
! INTERPOLATION 
               idum = 0
               do i = 1, elNbVert
                  k = CFD%elVertInd(i)
                  if(CtrlPtHull(k))then
                     idum = idum + 1
                  endif
               enddo 

! EVALUATION 
               idum = idum/elNbVert
           
! ECRITURE       
               if(idum == 1)then
                  do i = 1,4
                     write(IOS_SOL, '(E23.16)') 1.0d0
                  enddo
               else
                  do i = 1,4
                     write(IOS_SOL, '(E23.16)') 0.0d0
                  enddo
               endif
            endif                            
         enddo         
      endif    

! AUTRES DONNEES NECESSAIRES AU REDEMARRAGE (NON LUES PAR LE POSTPROC)  
! RECUPERATION DES PAS DE TEMPS COURANTS   
      call getDT0DT1(CFD%TSD, dt0, dt1, err)

      write(IOS_SOL, '(E23.16)')  time
      write(IOS_SOL, '(E23.16)')  dt0
      write(IOS_SOL, '(E23.16)')  dt1
      write(IOS_SOL, '(E23.16)')  CFD%mass
      write(IOS_SOL, '(3E23.16)') CFD%vols
      write(IOS_SOL, '(E23.16)')  CFD%FDISP 
      
      write(IOS_SOL, '(i0)') CFD%CDLENGTH
      if(CFD%CDLENGTH > 0) then 
         do i = 1, CFD%CDLENGTH
           write(IOS_SOL, '(E23.16,1x,E23.16)') CFD%CD0(i), CFD%CD1(i)
         enddo
      endif            

      close(IOS_SOL)
      
      call delPhi(Psi,err)

      err = OK()
      return 
      end subroutine CFDWriteSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CFDReadSolution
     &  (
     &  CFD, filename, maxTimeStep, timeStep, time, dt0, dt1, 
     &  UTFP, UTFPi, UTFPii, RESTART, err
     &  )
! ARGUMENT(S)
      type(CFDData), intent(inout)                    :: CFD
      character(len=*), intent(in)                    :: filename
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: timeStep
      double precision, intent(inout)                 :: time
      double precision, intent(inout)                 :: dt0
      double precision, intent(inout)                 :: dt1
      double precision, dimension(:), intent(inout)   :: UTFP
      double precision, dimension(:), intent(inout)   :: UTFPi
      double precision, dimension(:), intent(inout)   :: UTFPii
      logical, intent(inout)                          :: RESTART
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: iterNb
      integer                                   :: nbUnknown
      integer                                   :: nbDOF
      integer                                   :: nbOptDOF
      double precision                          :: mass
      double precision, dimension(3)            :: vols
      double precision                          :: FDISP
      integer                                   :: CDLENGTH
      integer                                   :: idum
      integer                                   :: nbz
      integer                                   :: nbOfZero
      double precision                          :: ddum
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message

! INITIALISATION
      timeStep = 0
      from     = 'CFDReadSolution'
      message  = ''
      
! CHARGEMENT DE LA SOLUTION INITIALE OU DE REDEMARRAGE
      open(unit=IOS_SOL, file=trim(filename), action='read')
      read(IOS_SOL,*) iterNb
      
! VERIFICATION 
      restart = .false.
      if(iterNb < 0) then
         timeStep = 0
         close(IOS_SOL)
         err = OK()
         return
      endif
      
      read(IOS_SOL,*) nbDOF
      read(IOS_SOL,*) nbOptDOF
      
! VERIFICATION 
      if(nbDOF /= getMeshNbDOF(CFD%MD,err))then 
         err = FAILURE()
         call WriteErrMessage(err, from,'file nbDOF /= nbDOF')
         return
      endif
      
! LECTURE DES DONNEES     
      do i = 1, nbDOF
         read(IOS_SOL,*) UTFP(i)
      enddo  
      
 ! FICHIER DE SOLUTION ITINIAL (ON PEUT ARRETER ICI)
      if(iterNb == 0)then
         timeStep = 0
         err = OK()
         close(IOS_SOL) 
         return
      endif
      
! LECTURE DE DONNEES OPTIONNELLES
      do i = 1,nbOptDOF
         read(IOS_SOL,*) ddum
      enddo
      
! LECTURE DES AUTRES DONNEES NECESSAIRES AU REDEMARRAGE
      read(IOS_SOL,*) time
      read(IOS_SOL,*) dt0
      read(IOS_SOL,*) dt1
      read(IOS_SOL,*) mass
      read(IOS_SOL,*) vols
      read(IOS_SOL,*) FDISP
      read(IOS_SOL,*) CDLENGTH
   
! VERIFICATION 
      if(CDLENGTH /= CFD%CDLENGTH)then 
         err = FAILURE()
         call WriteErrMessage(err,from,'CDLENGTH')
         return
      endif      
      
      if(CDLENGTH > 0)then
         do i = 1, CDLENGTH
            read(IOS_SOL,*) CFD%CD0(i), CFD%CD1(i)
         enddo
      endif  
      
! C'EST UN FICHIER DE REDEMARRAGE      
      if(iterNb > 1 .and. CFD%unsteady)then
         timeStep = iterNb
         CFD%mass  = mass
         CFD%vols  = vols
         CFD%FDISP = FDISP         
         
! C'EST UN FICHIER DE REDEMARRAGE
         restart = .true.
         
! IDENTIFICATION DU PROCHAIN FICHIER A CONSULTER
         nbOfZero = FLOOR(LOG10(1.0d0*maxTimeStep))
         filename_ext = 'iter_'
         nbz = FLOOR(LOG10(1.0d0*abs(iterNb)))

         if(nbOfZero /= 0 .and.  nbz < nbOfZero)then
            do i = 1, nbOfZero - nbz
               filename_ext = trim(filename_ext)//'0'
            enddo
         endif
         
         idum = iterNb - 1
         if(idum < 0) idum = 0 
         filename_ext = trim(filename_ext)//trim(itoaF95(abs(idum))) 
         filename_ext = trim(filename_ext)//'.sol'
         
! CHARGEMENT DE LA SOLUTION INITIALE OU DE REDEMARRAGE
         open(unit=IOS_SOL, file=trim(filename_ext), action='read')
         read(IOS_SOL,*) iterNb 
         read(IOS_SOL,*) nbDOF
         read(IOS_SOL,*) nbOptDOF
      
! VERIFICATION 
         if(nbDOF /= getMeshNbDOF(CFD%MD,err))then 
            err = FAILURE()
            call 
     &      WriteErrMessage(err,from,'file nbDOF /= nbDOF')
            return
         endif
         
! LECTURE DES DONNEES     
         do i = 1, nbDOF
            read(IOS_SOL,*) UTFPi(i)
         enddo      
         close(IOS_SOL)          
         
! IDENTIFICATION DU PROCHAIN FICHIER A CONSULTER
         nbOfZero = FLOOR(LOG10(1.0d0*maxTimeStep))
         filename_ext = 'iter_'
         nbz = FLOOR(LOG10(1.0d0*abs(iterNb)))

         if(nbOfZero /= 0 .and.  nbz < nbOfZero)then
            do i = 1, nbOfZero - nbz
               filename_ext = trim(filename_ext)//'0'
            enddo
         endif
         
         idum = iterNb - 2
         if(idum < 0) idum = 0 
         filename_ext = trim(filename_ext)//trim(itoaF95(abs(idum))) 
         filename_ext = trim(filename_ext)//'.sol'
         
! CHARGEMENT DE LA SOLUTION INITIALE OU DE REDEMARRAGE
         open(unit=IOS_SOL, file=trim(filename_ext), action='read')
         read(IOS_SOL,*) iterNb
         read(IOS_SOL,*) nbDOF
         read(IOS_SOL,*) nbOptDOF
      
! VERIFICATION 
         if(nbDOF /= getMeshNbDOF(CFD%MD,err))then 
            err = FAILURE()
            call 
     &      WriteErrMessage(err,from,'file nbDOF /= nbDOF')
            return
         endif  
         
! LECTURE DES DONNEES     
         do i = 1, nbDOF
            read(IOS_SOL,*) UTFPii(i)
         enddo      
         close(IOS_SOL) 
      else
         err = FAILURE()
         message = 'Un redemarrage necessite au moins 3 fichiers *.sol.'
         call WriteErrMessage(err, from, message)
      endif        
      
      err = OK()
      return
      end subroutine CFDReadSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CFDSolutionInitialize
     &  (
     &  CFD, maxTimeStep, iterNb, time, dt0, dt1, UTFP, UTFPi, UTFPii, 
     &  RESTART, err
     &  )
      implicit none     
! ARGUMENT(S)
      type(CFDData), intent(inout)                    :: CFD
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: iterNb
      double precision, intent(inout)                 :: time
      double precision, intent(inout)                 :: dt0
      double precision, intent(inout)                 :: dt1
      double precision, dimension(:), intent(inout)   :: UTFP
      double precision, dimension(:), intent(inout)   :: UTFPi
      double precision, dimension(:), intent(inout)   :: UTFPii
      logical, intent(inout)                          :: RESTART
      integer, intent(out)                            :: err
      
! VARIABLES
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'CFDSolutionInitialize'
       
! CHARGEMENT DE LA SOLUITON INITIALE  
      call SetInitialSolution(CFD%MD, CFD%ED, UTFP, err)
      if(err /= 0) then
         err = FAILURE()
         message = 'SetInitialSolution'
         call WriteErrMessage(err,from, message)
         return
      endif     
 
! ON VERIFIE S'IL Y EN A UNE FOURINE DAN UN FICHIER ET ON ECRASE 
      call CFDReadSolution
     &  (
     &  CFD, 'Daryl.sol', maxTimeStep, iterNb, time, dt0, dt1, 
     &  UTFP, UTFPi, UTFPii, RESTART, err
     &  )     
      if(err /= 0) then
         err = FAILURE()
         message = 'CFDReadSolution'
         call WriteErrMessage(err,from, message)
         return
      endif 
      
      if(.not. RESTART)then      
! IMPOSITION DES CONDITIONS FRONTIERES
         call CFDBoundaryCondition(CFD, time, UTFP, err)
         if(err /= 0) then
            err = FAILURE()
            message = 'SetInitialSolution'
            call WriteErrMessage(err,from, message)
            return
         endif
   
! INITIALISATION DE LA PSEUDO-CONCENTRATION
         if(CFD%multiPhase)then
            call cpu_time(time=ti)
! ON FORCE LA MISE-A-JOUR INITIALE
            call FreeSurfLocalize(CFD, UTFP, err)
            call FreeSurfUpdate(CFD, UTFP, 0, err,.true.)
            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Initialisation de F', ti, tf)
     
     
            call cpu_time(time=ti)
            call CapForceLinFitting(CFD, UTFP, err)
            if(err /= OK()) then 
               err = FAILURE()
               call WriteErrMessage(err, from, 'Force capillaire')
               return
            endif

            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Reconstruction des derivees', ti, tf)     
         endif
      endif      
           
      err = OK()
      return
      end subroutine CFDSolutionInitialize
!======================================================================!
!                                                                      !
!======================================================================!            
      subroutine CFDBoundaryCondition(CFD, time, UTFP, err)
      implicit none     
! ARGUMENT(S)
      type(CFDData), intent(inout)                    :: CFD
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(inout)   :: UTFP
      integer, intent(out)                            :: err

 ! VARIABLES
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'CFDBoundaryCondition'
      
! IMPOSITION DES CONDITION DE DIRICHLET
      call DirichletUpdate(CFD%MD, CFD%ED, UTFP, time, err)
      if(err /= 0) then 
         err = FAILURE()
         message = 'DirichletUpdate'
         call WriteErrMessage(err,from, message)
         return
      endif
      
      err = OK()
      return
      end subroutine CFDBoundaryCondition     
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine CFDSolutionUpdate(CFD, UTFP, err)
      implicit none     
! ARGUMENT(S)
      type(CFDData), intent(inout)                    :: CFD
      double precision, dimension(:), intent(inout)   :: UTFP
      integer, intent(out)                            :: err

 ! VARIABLES
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'CFDSolutionUpdate'
      
! ON EFFECTUE LES MISE A JOURS NECESSAIRE
! RECONSTRUCTION DES DERIVEES DE LA PSEUDO-CONCENTRATION SI NECESSAIRE
      if(CFD%multiPhase)then
         call cpu_time(time=ti)

         call CapForceLinFitting(CFD, UTFP, err)
         if(err /= OK()) then 
            err = FAILURE()
            call WriteErrMessage(err, from, 'Force capillaire')
            return
         endif

         call cpu_time(time=tf)
         if(IOS_STATISTICS) 
     &   call runtime('Reconstruction des derivees', ti, tf)
      endif   
      
      err = OK()
      return
      end subroutine CFDSolutionUpdate   
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine CFDTimeStepInitialize
     &   (
     &   CFD, Dn, UTFP, UTFPi, UTFPii, UTFPp, err
     &   )
      implicit none 
! ARGUMENTS
      type(CFDData) , intent(inout)                :: CFD
      double precision, dimension(:), intent(inout):: Dn
      double precision, dimension(:), intent(inout):: UTFP
      double precision, dimension(:), intent(inout):: UTFPi
      double precision, dimension(:), intent(inout):: UTFPii
      double precision, dimension(:), intent(inout):: UTFPp
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: N
      integer                                   :: LBND
      integer                                   :: IBND
      integer                                   :: UBND
      integer                                   :: nbUnknown
      integer                                   :: nbDOF

      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message = ''     
      
! INITIALISATION
      from = 'CFDTimeStepInitialize'      
      
! RECCUPERATION DE DONNEES
      nbDOF     = getMeshNbDOF(CFD%MD, err)
      nbUnknown = getMeshVarNbUnknown(CFD%MD, '', err)    
      
! INITIALISATION DE UTFP 
      LBND = 1
      UBND = nbDOF
      N    = nbDOF
      call TimeSchemeUpdate
     &   (
     &   CFD%TSD, N, 0, CFD%NSTIMESCHEME, Dn, UTFPp, UTFP, UTFPi, 
     &   UTFPii, err
     &   )

! EQUATION DU MOUVEMENT DE TRANSPORT F
      if(CFD%multiPhase)then
         call TimeSchemeUpdate
     &   (
     &   CFD%TSD, N, 0, CFD%TRTIMESCHEME, Dn, UTFPp, UTFP, UTFPi, 
     &   UTFPii, err
     &   )
      endif
      
! DANS CES CAS, IL FAUT FAIRE UN PAS D'EULER
      if(trim(CFD%NSTIMESCHEME)=='BDF2' .or. 
     &   trim(CFD%NSTIMESCHEME)=='ABDF2')
     &   CFD%NSTIMESCHEME = 'EULER'
     
      if(trim(CFD%TRTIMESCHEME)=='BDF2' .or. 
     &   trim(CFD%TRTIMESCHEME)=='ABDF2')
     &   CFD%TRTIMESCHEME = 'EULER'      
      
      err = OK()
      return
      end subroutine  CFDTimeStepInitialize         
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine CFDTimeStepUpdate
     &   (
     &   CFD, time, timeStep, Dn, UTFP, UTFPi, UTFPii, UTFPp, 
     &   reallocMat, err
     &   )
      implicit none 
! ARGUMENTS
      type(CFDData) , intent(inout)                :: CFD
      double precision, intent(in)                 :: time
      integer, intent(in)                          :: timeStep
      double precision, dimension(:), intent(inout):: Dn
      double precision, dimension(:), intent(inout):: UTFP
      double precision, dimension(:), intent(inout):: UTFPi
      double precision, dimension(:), intent(inout):: UTFPii
      double precision, dimension(:), intent(inout):: UTFPp
      logical, intent(out)                         :: reallocMat
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: N
      integer                                   :: LBND
      integer                                   :: IBND
      integer                                   :: UBND
      integer                                   :: nbUnknown
      integer                                   :: nbDOF
      double precision                          :: ddum
      double precision                          :: ti, tf
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message = ''     
      
! INITIALISATION
      from = 'CFDTimeStepUpdate'   
      
! RECCUPERATION DE DONNEES
      nbDOF     = getMeshNbDOF(CFD%MD, err)
      nbUnknown = getMeshVarNbUnknown(CFD%MD, '', err)    
      
! MISE A JOURS DE LA PSEUDO-CONCENTRATION
      if(CFD%multiPhase)then
         call cpu_time(time=ti)
! ON FORCE LA MISE-A-JOUR INITIALE
         call FreeSurfLocalize(CFD, UTFP, err)
         call FreeSurfUpdate(CFD, UTFP, 1, err)
         call cpu_time(time=tf)
         if(IOS_STATISTICS) 
     &   call runtime('Initialisation de F', ti, tf)
      endif      
      
! MISE-A-JOUR DU PAS DE TEMPS
      call getMeshVarRange(CFD%MD,'U', LBND, UBND, err)
      N = UBND - LBND + 1

      if(trim(CFD%NSTIMESCHEME) == 'ABDF2' .and. N > 0) then
         call evalUp
     &   (
     &   CFD%TSD, N, UTFP(LBND:UBND), UTFPi(LBND:UBND), 
     &   UTFPii(LBND:UBND), UTFPp(LBND:UBND), err
     &   )

         if(timeStep > 1)then
            call TimeStepUpdate
     &      (
     &      CFD%TSD, N, Dn(LBND:UBND), UTFPp(LBND:UBND), 
     &      UTFP(LBND:UBND), err
     &      )
         endif
      endif      

! MISE A JOUR DE UTFP AUX TEMPS n+1, n et n-1
! VARIABLES U ET T
      call getMeshVarRange(CFD%MD,'U', LBND, IBND, err)
      call getMeshVarRange(CFD%MD,'T', IBND, UBND, err)
      N   = UBND - LBND + 1

      call TimeSchemeUpdate
     &  (
     &  CFD%TSD, N, timeStep, CFD%NSTIMESCHEME, Dn(LBND:UBND), 
     &  UTFPp(LBND:UBND), UTFP(LBND:UBND), UTFPi(LBND:UBND), 
     &  UTFPii(LBND:UBND), err
     &  )

! VARIABLE F
      if(CFD%multiPhase)then
         call getMeshVarRange(CFD%MD,'F', LBND, UBND, err)
         N = UBND - LBND + 1

         ddum = 0.0d0
         do i = LBND, UBND
            ddum = MAX(ddum, ABS(UTFP(i)-UTFPi(i)))
         enddo
         CFD%FDISP = CFD%FDISP + ddum          
         
         call TimeSchemeUpdate
     &   (
     &   CFD%TSD, N, timeStep, CFD%TRTIMESCHEME, Dn(LBND:UBND), 
     &   UTFPp(LBND:UBND), UTFP(LBND:UBND), UTFPi(LBND:UBND), 
     &   UTFPii(LBND:UBND), err
     &   )
      endif

! SI ON CONDENSE LES BULLES, IL FAUT METTRE A JOUR LES CONNUES.
! C'EST LA OU SE TROUVENT LES BULLES.
      if(isStaticCond(CFD%ED,err))then
         N = nbDOF - nbUnknown
         LBND = nbUnknown + 1
         UBND = nbDOF

         call DCOPY(N, UTFPi(LBND:UBND), 1, UTFPii(LBND:UBND), 1)
         call DCOPY(N, UTFP(LBND:UBND), 1, UTFPi(LBND:UBND), 1)
      endif

! MISE-A-JOURS DES DOMAINES FICTIFS
      reallocMat = .false.
      if(isCtrlPt(CFD%MD))then
         reallocMat = CFDCtrlPtUpdate(CFD, time, err)
      endif   
            
! MISE A JOURS DES COEFFICIENTS DYNAMIQUES
      if(CFD%LES)then
         call LESUpdate(CFD, UTFP, err)
      endif    
      
! A VENIR
! MISE A JOUR  DES CONDITIONS FRONTIERES
!       call CFDBoundaryCondition(CFD, time, UTFP, err)
!       if(err /= 0) then
!          err = FAILURE()
!          message = 'SetInitialSolution'
!          call WriteErrMessage(err,from, message)
!          return
!       endif   

! L'ITERATION D'EULER EST TERMINEE, ON REVIENT AU BON SCHEMA 
      CFD%NSTIMESCHEME = CFD%NSTIMESCHEME0
      CFD%TRTIMESCHEME = CFD%TRTIMESCHEME0
      
      err = OK()
      return
      end subroutine  CFDTimeStepUpdate
!======================================================================!
!                                                                      !
!======================================================================!       
      end module CFDProblemMod
      
      