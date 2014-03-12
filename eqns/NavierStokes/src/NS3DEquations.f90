      module NS3DEquationsMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use BlasAddonsMod
      use ElementMod
      use FittingMod
      use NodalInterpolationMod
      use LinearSolverMod
      use MatrixMod
      use MeshMod
      use QuadratureMod
      use TimeSchemeMod
      use TransformMod
      use UserDefineMod
      use ServiceFunctionMod
      use DerivativeRecoveryMod
      use NS3DPhysicsMod
      use NS3DDataIOMod
      use NS3DMultiphaseMod
      use NS3DTurbulenceMod
      use NS3DResiduMod
      use NS3DDGToolsMod

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
!       type, public :: NSEData 
      type :: NSEData 
      private
! ELEMENT DE REFERENCE
      type(ElementData), pointer                :: ED          => NULL()

! MAILLLAGE 
      type(MeshData), pointer                   :: MD          => NULL()

! PROPRIETES PHYSIQUES
      type(NSPhysicsData), pointer              :: PD          => NULL()

! QUADRATURE
      type(QuadratureData), pointer             :: QD          => NULL()
      
! RESIDUS
      type(NS3DResiduWorkspace)                 :: RW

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
      double precision, dimension(22)           :: AdimCoeff    = 1.0d0
      
! IMPRESSION      
      logical, dimension(12)                    :: OptVar       =.false.      

! VISCOSITE TURBULENTE 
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

      type(NodalInterp)                         :: CDNI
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

      double precision, dimension(:,:,:), pointer   :: Tijk     =>NULL()
      double precision,dimension(:,:,:,:),pointer   :: GradTijk =>NULL()
      double precision,dimension(:,:,:,:),pointer   :: HesTijk  =>NULL() 
      double precision, dimension(:,:,:), pointer   :: dTijdt   =>NULL() 
      double precision,dimension(:,:,:),pointer     :: DTijkDt  =>NULL()

      double precision,dimension(:),pointer     :: etaVk1       =>NULL()
      double precision,dimension(:),pointer     :: etaVk2       =>NULL()
      double precision,dimension(:),pointer     :: etaVDDL1     =>NULL()
      double precision,dimension(:),pointer     :: etaVDDL2     =>NULL()
      double precision,dimension(:),pointer     :: epsVk1       =>NULL()
      double precision,dimension(:),pointer     :: epsVk2       =>NULL()
      double precision,dimension(:),pointer     :: epsVDDL1     =>NULL()
      double precision,dimension(:),pointer     :: epsVDDL2     =>NULL()
      double precision,dimension(:),pointer     :: lambdaVk1    =>NULL()
      double precision,dimension(:),pointer     :: lambdaVk2    =>NULL()
      double precision,dimension(:),pointer     :: lambdaVDDL1  =>NULL()
      double precision,dimension(:),pointer     :: lambdaVDDL2  =>NULL()
      double precision,dimension(:),pointer     :: alphaVk1     =>NULL()
      double precision,dimension(:),pointer     :: alphaVk2     =>NULL()
      double precision,dimension(:),pointer     :: alphaVDDL1   =>NULL()
      double precision,dimension(:),pointer     :: alphaVDDL2   =>NULL()
      double precision,dimension(:,:),pointer   :: lambdaVk1_2D =>NULL() ! debug
      double precision,dimension(:),pointer     :: lambdaVk2_2D =>NULL() ! debug


      double precision,dimension(:,:),pointer   :: dmuk1        =>NULL()
      double precision,dimension(:,:),pointer   :: dmuk2        =>NULL()
      double precision,dimension(:,:),pointer   :: dnuTurbk     =>NULL()
      double precision,dimension(:,:),pointer   :: daTurbk      =>NULL()
      double precision,dimension(:,:),pointer   :: Uk           =>NULL()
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

! INTERPOLATION
! LE CHAMP DE VITESSE
      double precision,dimension(:),pointer     :: U        => NULL()

! INTERPOLANT NODAL  
      type(NodalInterp)                           :: UNI      
      integer                                     :: nbPhiU    = 0
      double precision, dimension(:,:), pointer   :: PhiU      => NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiU  => NULL()
      double precision, dimension(:,:,:), pointer ::BkGradPhiU => NULL()
      double precision,dimension(:,:,:,:),pointer ::HesPhiU    => NULL()
      double precision,dimension(:,:,:,:),pointer ::BkHesPhiU  => NULL()

! LA TEMPERATURE
      double precision,dimension(:),pointer     :: T        => NULL()
      
! INTERPOLANT NODAL
      type(NodalInterp)                           :: TNI 
      integer                                     :: nbPhiT    = 0
      double precision, dimension(:,:), pointer   :: PhiT      => NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiT  => NULL()
      double precision, dimension(:,:,:), pointer ::BkGradPhiT => NULL()
      double precision,dimension(:,:,:,:),pointer ::HesPhiT    => NULL()
      double precision,dimension(:,:,:,:),pointer ::BkHesPhiT  => NULL()
      
! LA CONCENTRATION
      double precision,dimension(:),pointer     :: F           => NULL()     
      logical                                   :: TrDG
      logical                                   :: isTrSL
      character(len=8)                          :: TrSLType

! INTERPOLANT NODAL
      type(NodalInterp)                           :: FNI    
      type(NodalInterp)                           :: FNI2D
      type(NodalInterp)                           :: UNI2D
      integer                                     :: nbPhiF    = 0
      double precision, dimension(:,:), pointer   :: PhiF      => NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiF  => NULL()
      double precision, dimension(:,:,:), pointer ::BkGradPhiF => NULL()
      double precision,dimension(:,:,:,:),pointer ::HesPhiF    => NULL()
      double precision,dimension(:,:,:,:),pointer ::BkHesPhiF  => NULL()

! LA PRESSION
      double precision,dimension(:),pointer       :: P         => NULL()

! INTERPOLANT NODAL
      type(NodalInterp)                           :: PNI 
      integer                                     :: nbPhiP    = 0
      double precision, dimension(:,:), pointer   :: PhiP      => NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiP  => NULL()
      double precision, dimension(:,:,:), pointer ::BkGradPhiP => NULL()

! VISCOELASTICITE
      double precision,dimension(:,:,:),pointer :: Tij         => NULL()
      logical                                   :: viscoelastic
      logical                                   :: isVisSL
      character(len=8)                          :: VisSLType
      character(len=32)                         :: VisForm
      character(len=18)                         :: VisModel

! INTERPOLANT NODAL  
      type(NodalInterp)                           :: TijNI    
      type(NodalInterp)                           :: TijNI2D
      integer                                     :: nbPhiTij  = 0
      double precision,dimension(:,:),pointer     :: PhiTij     =>NULL()
      double precision,dimension(:,:,:),pointer   :: GradPhiTij =>NULL()
      double precision,dimension(:,:,:),pointer   ::BkGradPhiTij=>NULL()
      double precision,dimension(:,:,:,:),pointer ::HesPhiTij   =>NULL()
      double precision,dimension(:,:,:,:),pointer ::BkHesPhiTij =>NULL()

! SYSTEME LOCAL
      double precision,dimension(:,:),pointer   :: elMat     => NULL()
      double precision, dimension(:), pointer   :: elRHS     => NULL()
      integer, dimension(:), pointer            :: elNumbr   => NULL()
      integer                                   :: elNb      = 0
      double precision,dimension(:,:),pointer   :: elVert    => NULL()
      integer, dimension(:), pointer            :: elVertInd => NULL()
      double precision, dimension(3)            :: elDim     = 0.0d0
      double precision, dimension(3,3)          :: Bk        = 0.0d0
      
! DG
      integer					                          :: elNbEdge
      integer 					                        :: elNbFace
      integer					                          :: elNbFaceVert
      integer					                          :: elNbVert
      integer, dimension(:,:), pointer          :: elFaceGraph => NULL()
      integer, dimension(:,:), pointer	        :: TagFace     => NULL()
      integer, dimension(:,:,:), pointer	      :: Neighbor    => NULL()
      integer, dimension(:,:), pointer          :: elEdgeGraph => NULL()
      type(NS3DDGWorkspace)                     :: DGW
      integer, dimension(2)                     :: DGindElCheck
      logical, dimension(:), pointer            :: DGElCheck
      integer, dimension(:), pointer            :: DGElRenum
      logical                                   :: isDG
      logical                                   :: GODG  
      double precision, dimension(:,:), pointer :: DBUF       =>NULL()
      
! INFORMATIONS
      double precision                          :: mass
      double precision, dimension(3)            :: vols


! POUR LA TENSION SUPERFICIELLE 
! RECONSTRUCTION DES DERIVEES PREMIERE ER SECONDE DE F
      type(NodalInterp)                         :: P1NI
      type(NodalInterp)                         :: P2NI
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
      double precision, dimension(:), pointer   :: SOLSTAR    => NULL()
      integer                                   :: NBSOLSTAR  = 0
      
! INTEGRATION EN TEMPS
      logical                                   :: unsteady     =.false.

! CONNECTION A LA QUADRATURE 3D
      integer                                   :: nbQuad3D     = 0
      double precision, dimension(:,:), pointer :: Quad3D       =>NULL()
      double precision, dimension(:), pointer   :: Weight3D     =>NULL()
      double precision                          :: absJac3D     = 0

! CONNECTION A LA QUADRATURE 2D
      integer                                   :: nbQuad2D     = 0
      double precision, dimension(:,:), pointer :: Quad2D       =>NULL()
      double precision, dimension(:), pointer   :: Weight2D     =>NULL()
      double precision                          :: absJac2D     = 0
      
! POINTS DE Quad SUR L'ELEMENT COURANT 
      double precision, dimension(:,:), pointer :: Quad3DK      =>NULL()
      
! GESTION D'INITIALISATION
      logical                                   :: INITIALIZED  =.false.
      end type NSEData
           
!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
! FONCTIONS DE SERVICES INTERNES
      private                                   :: NSEAssemblySetup
      private                                   :: CtrlPtAssembly
      private                                   :: DirCndAssembly
      private                                   :: DebitAssembly
      private                                   :: NSEReadSolution

! DEFINITION DES PROBLEMES DE LA DYNAMIQUE DES FLUIDES
      private                                   :: Stokes
      private                                   :: NavierStokes

! GESTION DE LA PSEUDO-CONCENTRATION
      private                                   :: FreeSurfInitialize
      private                                   :: FreeSurfLocalize
      private                                   :: FreeSurfUpdate
      private                                   :: CapForceLinFitting

! POINTS DE CONTROL
      private                                   :: NSECtrlPtUpdate  

      contains

!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSEInitialize
     &  (
     &  NSE, MD, ED, PD, QD, problem, thermic, multiPhase, 
     &  LEVEL, eps, FDIFFTOL, epsP, epsL, Gravity, Centrifugal,
     &  Coriolis, SurfTens, ViscDiss, gamma, RecType, viscType, mu, eta,
     &  CYm, lambda, etaV, epsV, lambdaV, alphaV, CYn, LES, EddyType,  
     &  Cs, delta, Prt, rho, Cv, Ck, AdimCoeff, Ustabilize, UstabType, 
     &  Tstabilize, TstabType, Fstabilize, FstabType, Pstabilize,  
     &  PstabType, du, precdeg, unsteady, OptVar, ProjDim, TrDG, isTrSL, 
     &  TrSLType, viscoelastic, isVisSL, VisSLType, VisModel, VisForm, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)                    :: NSE 
      type(MeshData), pointer, intent(inout)          :: MD
      type(ElementData), pointer, intent(inout)       :: ED
      type(NSPhysicsData), pointer, intent(inout)     :: PD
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
      double precision, dimension(2), intent(in)      :: etaV       
      double precision, dimension(2), intent(in)      :: epsV        
      double precision, dimension(2), intent(in)      :: lambdaV 
      double precision, dimension(2), intent(in)      :: alphaV   
      double precision, dimension(2), intent(in)      :: CYn        
      logical, intent(in)                             :: LES
      character(len=16), intent(in)                   :: EddyType 
      double precision, intent(in)                    :: Cs          
      double precision, intent(in)                    :: delta      
      double precision, intent(in)                    :: Prt
      double precision, dimension(2), intent(in)      :: rho
      double precision, dimension(2), intent(in)      :: Cv
      double precision, dimension(2), intent(in)      :: Ck
      double precision, dimension(22), intent(in)     :: AdimCoeff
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
      logical, dimension(12), intent(in)              :: OptVar
      integer, intent(out)                            :: ProjDim
      logical, intent(in)                             :: TrDG
      logical, intent(in)                             :: isTrSL
      character(len=8)                                :: TrSLType
      logical, intent(in)                             :: viscoelastic
      logical, intent(in)                             :: isVisSL
      character(len=8)                                :: VisSLType
      character(len=18)                               :: VisModel
      character(len=32)                               :: VisForm
      integer, intent(out)                            :: err

! VARIABLE(S)
      character(len=16)                         :: UPhiType
      character(len=16)                         :: TPhiType
      character(len=16)                         :: FPhiType
      character(len=16)                         :: PPhiType
      character(len=16)                         :: TijPhiType

      integer                                   :: nbNode
      integer                                   :: nbGeoNode
      integer                                   :: nbElement
      integer                                   :: nbDOF
      integer                                   :: ElDOF
      integer                                   :: elNbVert
      integer                                   :: UNBELDOF
      integer                                   :: FELDOF
      integer                                   :: TELDOF
      integer                                   :: PELDOF

      double precision                          :: ti
      double precision                          :: tf
      
      integer                                   :: i
      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = ''      
      
! INITIALISATION
      from = 'NSEInitialize'

! VERIFICATION 
      if(NSE%INITIALIZED)then
         err = FAILURE()
         message = 'module deja initialise'
         call WriteErrMessage(err, from, message)
         return
      endif

! CONNECTION AU MAILLAGE 
      if(associated(MD))then 
         if(isMeshInitialized(MD))then 
            NSE%MD => MD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Maillage non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Maillage => NULL()')
      endif

! RECUPERATION DE DONNEES
      nbNode      = getMeshNbNode(NSE%MD,err)
      nbDOF       = getMeshNbDOF(NSE%MD,err)
      nbGeoNode   = getMeshNbGeoNode(NSE%MD, err)
     
! TAILLE DE LA PROJECTION I.E. LA DIMENSION RANGEE DE B
! CETTE VALEUR SERT POUR LES METHODES PROJETEES ET POUR LE 
! PRECONDITIONNEUR PROJETE.
      ProjDim =  getMeshVarNbUnknown(NSE%MD,'P',err)

! CONNECTION A L'ELEMENT DE REFERENCE
      if(associated(ED))then 
         if(isElementInitialized(ED))then 
            NSE%ED => ED
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Element non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Element => NULL()')
      endif
      
! CONNECTION A L'ELEMENT DE REFERENCE
      if(associated(ED))then 
         if(isElementInitialized(ED))then 
            NSE%ED => ED
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Element non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Element => NULL()')
      endif

! CONNECTION A LA STRUCTURE DES DONNEES PHYSIQUES
      if(associated(PD))then 
         if(isNSPhysicsInitialized(PD))then 
            NSE%PD => PD
         else
            err     = FAILURE()
            message = 'Donnees physiques non initialisees'
            call WriteErrMessage(err, from, message)
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Donnees physiques => NULL()')
      endif
      
! CONNECTION AUX DONNEES D'INTEGRATION NUMERIQUE
      if(associated(QD))then 
         if(isQuadratureInitialized(QD))then 
            NSE%QD => QD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Quadrature non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Quadrature => NULL()')
      endif
      
! LES RESIDUS
      call NS3DResiduInitialize(NSE%RW,err)

! RECUPERATION DES INFOS NECESSAIRES
      NSE%nbQuad3D = getQuadNbPoint(NSE%QD, 3, err)
      call getQuadPoint(NSE%QD, 3, NSE%Quad3D,err)
      call getQuadWeight(NSE%QD, 3, NSE%Weight3D,err)

      NSE%nbQuad2D = getQuadNbPoint(NSE%QD, 2, err)
      call getQuadPoint(NSE%QD, 2, NSE%Quad2D,err)
      call getQuadWeight(NSE%QD, 2, NSE%Weight2D,err)

! INITIALISATION DES INTERPOLANTS
! ATTENTION : JE CONSIDERE QUE TOUTES LES COMPSANTES DE LA VITESSE ONT 
!             LE MEME INTERPOLANT
      if(getVarDOF(NSE%ED,'U1',err)>0)then
            UPhiType = getVarInterpType(NSE%ED,'U1',err)
            call newNI(NSE%UNI, NSE%Quad3D,NSE%nbQuad3D,UPhiType,err)
      end if

      if(getVarDOF(NSE%ED,'T',err)>0)then
            TPhiType = getVarInterpType(NSE%ED,'T',err)
            call newNI(NSE%TNI, NSE%Quad3D,NSE%nbQuad3D,TPhiType,err)
      end if

      if(getVarDOF(NSE%ED,'F',err)>0)then

            FPhiType = getVarInterpType(NSE%ED,'F',err)
            call newNI(NSE%FNI, NSE%Quad3D,NSE%nbQuad3D,FPhiType,err)
            if(TrDG)then
                  call newNI
     &            (
     &            NSE%FNI2D,NSE%Quad3D,NSE%nbQuad2D,FPhiType,err
     &            ) 

                  call newNI
     &            (
     &            NSE%UNI2D,NSE%Quad3D,NSE%nbQuad2D,UPhiType,err
     &            )

            endif
      end if

      if(getVarDOF(NSE%ED,'P',err)>0)then
            PPhiType = getVarInterpType(NSE%ED,'P',err)
            call newNI(NSE%PNI, NSE%Quad3D,NSE%nbQuad3D,PPhiType,err)
      end if

! ATTENTION : JE CONSIDERE QUE TOUTES LES COMPSANTES DU TENSEUR DES   
!             EXTRA-CONTRAINTES ONT LE MEME INTERPOLANT
      if(getVarDOF(NSE%ED,'T11',err)>0)then
            TijPhiType = getVarInterpType(NSE%ED,'T11',err)
            call newNI(NSE%TijNI,NSE%Quad3D,NSE%nbQuad3D,TijPhiType,err)
            call newNI
     &            (
     &            NSE%TijNI2D,NSE%Quad3D,NSE%nbQuad2D,TijPhiType,err
     &            )            
            if(.not. TrDG)then
                  call newNI
     &                  (
     &                  NSE%UNI2D,NSE%Quad3D,NSE%nbQuad2D,UPhiType,err
     &                  )
            endif
      end if

      
! PARAMETRE DU PROBLEME
      NSE%problem    = problem
      NSE%thermic    = thermic
      NSE%multiPhase = multiPhase
      
! POINTS DE CONTROLS
      NSE%epsP       = epsP
      NSE%epsL       = epsL
      
! TERMES DE FORCES      
      NSE%isGravity     = Gravity
      NSE%isCentrifugal = Centrifugal
      NSE%isCoriolis    = Coriolis
      NSE%isSurfTens    = SurfTens
      NSE%isViscDiss    = ViscDiss
      
! INTEGRATION EN TEMPS
      NSE%unsteady      = unsteady
      
! ADIMENSIONALISATION
      NSE%AdimCoeff = AdimCoeff

! Projection
      call newNI(NSE%P1NI,NSE%Quad3D,NSE%nbQuad3D,'P1LAGR',err)
      call newNI(NSE%P2NI,NSE%Quad3D,NSE%nbQuad3D,'P2LAGR',err)

! IMPRESSION DES VARIABLES OPTIONNELLES
      NSE%OptVar(1)  = OptVar(1)
      NSE%OptVar(2)  = OptVar(2)
      NSE%OptVar(3)  = OptVar(3)  .and. LES
      NSE%OptVar(4)  = OptVar(4)  .and. thermic
      NSE%OptVar(5)  = OptVar(5)  .and. thermic
      NSE%OptVar(6)  = OptVar(6)  .and. thermic .and. LES
      NSE%OptVar(7)  = OptVar(7)  .and. multiPhase .and. SurfTens
      NSE%OptVar(8)  = OptVar(8)  .and. multiphase .and. SurfTens
      NSE%OptVar(9)  = OptVar(9)  
      NSE%OptVar(10) = OptVar(10) 
      NSE%OptVar(11) = OptVar(11) 
      NSE%OptVar(12) = OptVar(12) .and. isCtrlPt(NSE%MD)
      
      if(NSE%OptVar(1)) call AddMeshOptional(NSE%MD,'MU',err)
      if(NSE%OptVar(2)) call AddMeshOptional(NSE%MD,'RHO',err)
      if(NSE%OptVar(3)) call AddMeshOptional(NSE%MD,'NUT',err)
      if(NSE%OptVar(4)) call AddMeshOptional(NSE%MD,'CK',err)
      if(NSE%OptVar(5)) call AddMeshOptional(NSE%MD,'CV',err)
      if(NSE%OptVar(6)) call AddMeshOptional(NSE%MD,'AT',err)
      if(NSE%OptVar(7)) call AddMeshOptional(NSE%MD,'K',err)
      if(NSE%OptVar(8))then 
         call AddMeshOptional(NSE%MD,'CAP1',err)
         call AddMeshOptional(NSE%MD,'CAP2',err)
         call AddMeshOptional(NSE%MD,'CAP3',err)
      endif
      if(NSE%OptVar(9)) then 
         call AddMeshOptional(NSE%MD,'VORT1',err)
         call AddMeshOptional(NSE%MD,'VORT2',err)
         call AddMeshOptional(NSE%MD,'VORT3',err)
      endif       
      if(NSE%OptVar(10))then
         call AddMeshOptional(NSE%MD,'GRADS12',err)
         call AddMeshOptional(NSE%MD,'GRADS13',err)
         call AddMeshOptional(NSE%MD,'GRADS23',err)
      endif     
      if(NSE%OptVar(11)) call AddMeshOptional(NSE%MD,'DIV',err)
      
      if(NSE%OptVar(12)) call AddMeshOptional(NSE%MD,'CTRL',err)

! TENSION SUPERFICIELLE 
      NSE%gamma    = gamma
      NSE%RecType  = trim(RecType)

! MISE-A-JOURS DE LA PSEUDO-CONCENTRATION
      NSE%LEVEL       = LEVEL
      NSE%eps         = eps 
      NSE%FDIFFTOL    = FDIFFTOL
      NSE%FDISP       = 0.0d0

! SIMULATION DES GRANDES ECHELLES
! CAS DYNAMIQUE
      
      if(LES) then
! ALLOCATION
         NSE%CDPhiType = 'P1LAGR'
         NSE%CDLENGTH  = getMeshNbGeoNode(NSE%MD, err)
         NSE%degCD     = 1

         allocate(NSE%CD0(NSE%CDLENGTH), stat=err)
         if(err==0) allocate(NSE%CD1(NSE%CDLENGTH), stat=err)
         if(err==0) allocate(NSE%CDk(NSE%nbQuad3D), stat=err)
         if(err==0) allocate(NSE%nuTurbk(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%dnuTurbk(MAXNBELDOF,MAXQUAD),stat=err)
         if(thermic)then
            if(err==0) allocate(NSE%aTurbk(MAXQUAD), stat=err)
            if(err==0) 
     &         allocate(NSE%daTurbk(MAXNBELDOF,MAXQUAD), stat=err)
         endif
         if(err==0) call newNI
     &      (
     &      NSE%CDNI,NSE%Quad3D,NSE%nbQuad3D,trim(NSE%CDPhiType),err
     &      )
         call getNI(NSE%CDNI, NSE%PhiCD, err)
         NSE%nbPhiCD = getNbNI(NSE%CDNI)

         if(err==0) allocate(NSE%CD(NSE%nbPhiCD), stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         NSE%LES       = LES
         NSE%EddyType  = EddyType
         NSE%delta     = delta
         NSE%Cd0       = Cs
         NSE%Cd1       = Cs
         NSE%Prt       = Prt
         NSE%alpha     = 2.0d0

! CAS SANS LES
      else
         NSE%LES       = LES
         NSE%EddyType  = EddyType
         NSE%delta     = 0.0d0
         NSE%Prt       = 1.0d0
         NSE%CDLENGTH  = 0
         NSE%degCD     = 0
         NSE%nbPhiCD   = 0
         NSE%alpha     = 0.0d0

         nullify(NSE%Cd0)
         nullify(NSE%Cd1)
         nullify(NSE%Cdk)
         nullify(NSE%PhiCD)
         nullify(NSE%CD)
         nullify(NSE%aTurbk)
         nullify(NSE%daTurbk)
         nullify(NSE%nuTurbk)
         nullify(NSE%dnuTurbk)
      endif

! STABILISATION DES EQUATIONS 
      NSE%UStabilize = UStabilize
      NSE%TStabilize = TStabilize
      NSE%FStabilize = FStabilize
      NSE%PStabilize = PStabilize

      NSE%UstabType  = UstabType
      NSE%TstabType  = TstabType
      NSE%FstabType  = FstabType
      NSE%PstabType  = PstabType

! GALERKIN DISCONTINUOUS
      NSE%GODG       = .false.
      NSE%TrDG       = TrDG
      NSE%isTrSL     = isTrSL
      NSE%TrSLType   = TrSLType

      NSE%viscoelastic = viscoelastic
      NSE%isVisSL      = isVisSL
      NSE%VisSLType    = VisSLType
      NSE%VisModel     = VisModel
      NSE%VisForm  = trim(VisForm)
      if(NSE%viscoelastic .OR. NSE%TrDG) NSE%isDG = .true.
      
      NSE%elNbEdge     = getElNbEdge(NSE%ED, err)
      NSE%elNbFace     = getElNbFace(NSE%ED, err)
      NSE%elNbFaceVert = getElNbFaceVert(NSE%ED, err)
      NSE%elNbVert     = getElNbVert(NSE%ED,err)
      call getElFaceGraph(NSE%ED, NSE%elFaceGraph, err)
      call getMeshTagFace(NSE%MD, NSE%TagFace, err)
      call getMeshNeighbor(NSE%MD, NSE%Neighbor, err)
      call getEledgeGraph(NSE%ED, NSE%elEdgeGraph, err)
      call NS3DDGInitialize(NSE%DGW, err)
      nbElement = getMeshNbElement(NSE%MD, err)
      if(err==0) allocate(NSE%DGElCheck(nbElement), stat=err)
      if(err==0) allocate(NSE%DGElRenum(nbElement), stat=err)
      if(err==0) allocate(NSE%DBUF(3,MAXQUAD), stat=err)


! DERIVATION DE GATEAUX
      NSE%dU       = dU
      UNBELDOF     = getVarNBELDOF(NSE%ED,'U1',err)
      TELDOF       = getVarNBELDOF(NSE%ED,'T',err)
      FELDOF       = getVarNBELDOF(NSE%ED,'F',err)
      PELDOF       = getVarNBELDOF(NSE%ED,'P',err)
      ELDOF        = getVarNBELDOF(NSE%ED,'',err)
      

! ALLOCATION DES TABLES NECESSAIRE POUR LA CONSTRUCTION DES RESIDUS
! CORRESPONANCE SYSTEME GLOBAL-LOCAL
      allocate(NSE%elVertInd(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%elVert(3,MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%elNumbr(MAXNBELDOF), stat=err)
  
! POUR LA CONSTRUCTION DES RESIDUS
      if(err==0) allocate(NSE%Quad3DK(3,MAXQUAD), stat=err)
      if(err==0) allocate(NSE%Forcek(3,MAXQUAD), stat=err)
      if(err==0) allocate(NSE%DForcek(3,MAXNBELDOF,MAXQUAD), stat=err)

! LES PROPRIETES PHYSIQUES DU FLUIDE 1
      if(err==0) allocate(NSE%rhok1(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%muk1(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%dmuk1(MAXNBELDOF,MAXQUAD), stat=err)
      if(err==0) allocate(NSE%etaVk1(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%etaVDDL1(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%epsVk1(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%epsVDDL1(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%lambdaVk1(MAXQUAD), stat=err) 
      if(err==0) allocate(NSE%lambdaVDDL1(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%alphaVk1(MAXQUAD), stat=err) 
      if(err==0) allocate(NSE%alphaVDDL1(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%lambdaVk1_2D(4,MAXQUAD), stat=err) 
      NSE%dmuk1 = 0.0d0
      
! LES PROPRIETES PHYSIQUES DU FLUIDE 2
      if(err==0) allocate(NSE%rhok2(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%muk2(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%dmuk2(MAXNBELDOF, MAXQUAD), stat=err)
      if(err==0) allocate(NSE%etaVk2(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%etaVDDL2(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%epsVk2(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%epsVDDL2(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%lambdaVk2(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%lambdaVDDL2(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%alphaVk2(MAXQUAD), stat=err) 
      if(err==0) allocate(NSE%alphaVDDL2(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%lambdaVk2_2D(MAXQUAD), stat=err)
      NSE%dmuk2 = 0.0d0
      
! LES PROPRIETES PHYSIQUES GLOBALES
      if(err==0) allocate(NSE%ArhoMassU(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%ArhoConvU(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%AmuDiffU(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%AGravity(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%ACentrifugal(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%ACoriolis(MAXQUAD), stat=err)
      if(err==0) allocate(NSE%AdmuDiffU(MAXNBELDOF, MAXQUAD), stat=err) 

! POUR L'INTERPOLATION DES VARIABLES
! LA VITESSE
      if(err==0) allocate(NSE%DUDT(MAXNBELDOF), stat=err) 
      if(err==0) allocate(NSE%DUkDT(3,MAXQUAD), stat=err)
      if(err==0) allocate(NSE%U(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%Uk(3,MAXQUAD), stat=err)
      if(err==0) allocate(NSE%GradUk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(NSE%GammaUk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(NSE%OmegaUk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(NSE%DivGammaUk(3,MAXQUAD), stat=err)

! LA TEMPERATURE
      NSE%nbPhiT = 0
      if(thermic)then
	 NSE%nbPhiT = getNbNI(NSE%TNI)

         if(err==0) allocate(NSE%DTDT(MAXNBELDOF), stat=err)
         if(err==0) allocate(NSE%DTkDT(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%DivGradTk(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%T(MAXNBELDOF), stat=err)
         if(err==0) allocate(NSE%Tk(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%GradTk(3,MAXQUAD), stat=err)
         if(err==0) allocate(NSE%Cvk1(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%Ckk1(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%Cvk2(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%Ckk2(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%dCkk1(ELDOF,MAXQUAD), stat=err)
         if(err==0) allocate(NSE%dCkk2(ELDOF,MAXQUAD), stat=err)                 
         if(err==0) allocate(NSE%ArhoCvMassT(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%ArhoCvConvT(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%ACkDiffT(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%AViscDiss(MAXQUAD), stat=err)
         if(err==0) 
     &   allocate(NSE%AdCkDiffT(ELDOF,MAXQUAD), stat=err)
         if(err==0) 
     &   allocate(NSE%AdViscDiss(ELDOF,MAXQUAD), stat=err)  
      endif

! LA PSEUDO-CONCENTRATION
      NSE%NBSOLSTAR = 0
      NSE%nbKappa    = 0
      NSE%nbPhiF     = 0
      if(multiPhase) then 
         NSE%nbPhiF     = getNbNI(NSE%FNI)
         if(err==0) allocate(NSE%DFDT(MAXNBELDOF), stat=err)
         if(err==0) allocate(NSE%DFkDT(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%F(MAXNBELDOF), stat=err)
         if(err==0) allocate(NSE%FHat(MAXNBELDOF), stat=err)
         if(err==0) allocate(NSE%Fk(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%FHatk(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%GradFk(3,MAXQUAD), stat=err)
         if(err==0) allocate(NSE%HesFk(3,3,MAXQUAD), stat=err)
         if(err==0) allocate(NSE%SOLSTAR(nbDOF), stat=err)
         if(err==0) allocate(NSE%ASurfTens(MAXQUAD), stat=err)
         if(err==0) allocate(NSE%SignedDist(nbNode), stat=err)

         NSE%NBSOLSTAR = nbDOF
         if(err==0) allocate(NSE%SOLSTAR(nbDOF), stat=err)
         if(err==0) allocate(NSE%SignedDist(nbNode), stat=err)

! PARI
         NSE%maxIsoCoord = nbNode
         if(err==0) allocate(NSE%ISOCoord(3,NSE%maxIsoCoord), stat=err)
         
         if(NSE%isSurfTens)then
! RECONSTRUCTION DU GRADIENT ET DU HESSIEN
            NSE%nbKappa = nbGeoNode
            if(err==0) allocate(NSE%kappa(nbGeoNode), stat=err)
            if(err==0) allocate(NSE%CapForce(3,nbGeoNode), stat=err)
            if(err==0) allocate(NSE%CapForcek(3,MAXQUAD),stat=err)
            if(err==0) allocate(NSE%GradFHat(3,nbGeoNode), stat=err)
            if(err==0) allocate(NSE%HesFHat(3,3,nbGeoNode), stat=err)
            if(err==0) allocate(NSE%CapForceCoef(3,MAXNBELDOF),stat=err)

            call DZEROS(nbGeoNode, NSE%kappa)
            call DZEROS(nbGeoNode, NSE%CapForce(1,:))
            call DZEROS(nbGeoNode, NSE%CapForce(2,:))
            call DZEROS(nbGeoNode, NSE%CapForce(3,:))
         endif
      endif 

! LA PRESSION
      if(err==0) allocate(NSE%P(MAXNBELDOF), stat=err)
      if(err==0) allocate(NSE%GradPk(3,MAXQUAD), stat=err)

! LA VISCOELASTICITE
      NSE%nbPhiTij = 0
      if(viscoelastic)then
         if(err==0) allocate(NSE%Tij(3,3,MAXNBELDOF), stat=err)
         if(err==0) allocate(NSE%Tijk(3,3,MAXQUAD), stat=err)
         if(err==0) allocate(NSE%GradTijk(3,3,3,MAXQUAD), stat=err)
         if(err==0) allocate(NSE%HesTijk(3,3,3,MAXQUAD), stat=err) ! pas sur pan toute
         if(err==0) allocate(NSE%DTijDT(3,3,MAXNBELDOF),stat=err) 
         if(err==0) allocate(NSE%DTijkDT(3,3,MAXQUAD), stat=err)
      endif

! LE SYSTEME ELEMENTAIRE
! LA MATRICE
      if(err==0) allocate(NSE%elMat(MAXNBELDOF,MAXNBELDOF), stat=err)

! LE MEMBRE DE DROITE
      if(err==0) allocate(NSE%elRHS(MAXNBELDOF), stat=err)

! DOIT ETRE A LA FIN DES ALLOCATION
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif 

! DOIT ETRE A LA FIN DES ALLOCATION
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif 
! FIN DU BLOC D'ALLOCATION
      NSE%INITIALIZED   = .true.     
     
      err = OK()
      return
      end subroutine NSEInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isNSEInitialize(NSE)
      implicit none
! ARGUMENT(S)
      type(NSEData), intent(in)                 :: NSE

      isNSEInitialize = NSE%INITIALIZED
      return
      end function isNSEInitialize     
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine NSEFinalize(NSE,err)
      implicit none
! ARGUMENT(S)
      type(NSEData), intent(inout)              :: NSE
      integer, intent(out)                      :: err


! VERIFICATION
      if(.not. NSE%INITIALIZED)then
         err = OK()
         return
      endif
      
      ! LES RESIDUS
      call NS3DResiduFinalize(NSE%RW,err)
      
      ! DG
      call NS3DDGFinalize(NSE%DGW, err)

      call delNI(NSE%CDNI,err)
      call delNI(NSE%UNI,err)
      call delNI(NSE%TNI,err)
      call delNI(NSE%FNI,err)
      call delNI(NSE%FNI2D,err)
      call delNI(NSE%UNI2D,err)
      call delNI(NSE%PNI,err)
      call delNI(NSE%P1NI,err)
      call delNI(NSE%P2NI,err)
      call delNI(NSE%TijNI,err)
      call delNI(NSE%TijNI2D,err)

      if(associated(NSE%Cd0))          deallocate(NSE%Cd0)
      if(associated(NSE%Cd1))          deallocate(NSE%Cd1)
      if(associated(NSE%Cdk))          deallocate(NSE%Cdk)
      if(associated(NSE%CD))           deallocate(NSE%CD)      
      if(associated(NSE%CapForce))     deallocate(NSE%CapForce)
      if(associated(NSE%CapForcek))    deallocate(NSE%CapForcek)
      if(associated(NSE%CapForceCoef)) deallocate(NSE%CapForceCoef)
      if(associated(NSE%SOLSTAR))     deallocate(NSE%SOLSTAR)
      if(associated(NSE%GradFHat))     deallocate(NSE%GradFHat)
      if(associated(NSE%HesFHat))      deallocate(NSE%HesFHat)
      if(associated(NSE%kappa))        deallocate(NSE%kappa)
      if(associated(NSE%SignedDist))   deallocate(NSE%SignedDist)
      if(associated(NSE%ISOCoord))     deallocate(NSE%ISOCoord)


      if(associated(NSE%elVertInd))    deallocate(NSE%elVertInd)
      if(associated(NSE%elVert))       deallocate(NSE%elVert)
      if(associated(NSE%Forcek))       deallocate(NSE%Forcek) 
      if(associated(NSE%DivGammaUk))   deallocate(NSE%DivGammaUk) 
      if(associated(NSE%DUDT))         deallocate(NSE%DUDT)
      if(associated(NSE%DFDT))         deallocate(NSE%DFDT) 
      if(associated(NSE%DTDT))         deallocate(NSE%DTDT) 
      if(associated(NSE%rhok1))        deallocate(NSE%rhok1) 
      if(associated(NSE%Cvk1))         deallocate(NSE%Cvk1) 
      if(associated(NSE%Ckk1))         deallocate(NSE%Ckk1) 
      if(associated(NSE%dCkk2))        deallocate(NSE%dCkk2)
      if(associated(NSE%GradUk))       deallocate(NSE%GradUk)
      if(associated(NSE%GammaUk))      deallocate(NSE%GammaUk) 
      if(associated(NSE%OmegaUk))      deallocate(NSE%OmegaUk) 
      if(associated(NSE%GradPk))       deallocate(NSE%GradPk) 
      if(associated(NSE%dmuk1))        deallocate(NSE%dmuk1) 
      if(associated(NSE%muk1))         deallocate(NSE%muk1)
      if(associated(NSE%Uk))           deallocate(NSE%Uk) 
      if(associated(NSE%DUkDt))        deallocate(NSE%DUkDt) 
      if(associated(NSE%DTkDT))        deallocate(NSE%DTkDT)
      if(associated(NSE%DFkDT))        deallocate(NSE%DFkDT) 
      if(associated(NSE%GradFk))       deallocate(NSE%GradFk)
      if(associated(NSE%GradTk))       deallocate(NSE%GradTk) 
      if(associated(NSE%Fk))           deallocate(NSE%Fk)
      if(associated(NSE%FHatk))        deallocate(NSE%FHatk)
      if(associated(NSE%dmuk2))        deallocate(NSE%dmuk2)
      if(associated(NSE%muk2))         deallocate(NSE%muk2)
      if(associated(NSE%rhok2))        deallocate(NSE%rhok2)
      if(associated(NSE%Cvk2))         deallocate(NSE%Cvk2) 
      if(associated(NSE%Ckk2))         deallocate(NSE%Ckk2)
      if(associated(NSE%Tk))           deallocate(NSE%Tk)
      if(associated(NSE%F))            deallocate(NSE%F)
      if(associated(NSE%FHat))         deallocate(NSE%FHat)
      if(associated(NSE%T))            deallocate(NSE%T)
      if(associated(NSE%P))            deallocate(NSE%P)
      if(associated(NSE%U))            deallocate(NSE%U)
      if(associated(NSE%elMat))        deallocate(NSE%elMat)
      if(associated(NSE%elRHS))        deallocate(NSE%elRHS)
      if(associated(NSE%elNumbr))      deallocate(NSE%elNumbr)
      if(associated(NSE%HesFk))        deallocate(NSE%HesFk)
      if(associated(NSE%DForcek))      deallocate(NSE%DForcek)
      if(associated(NSE%nuTurbk))      deallocate(NSE%nuTurbk)
      if(associated(NSE%dnuTurbk))     deallocate(NSE%dnuTurbk)
      if(associated(NSE%aTurbk))       deallocate(NSE%aTurbk)
      if(associated(NSE%daTurbk))      deallocate(NSE%daTurbk)
      if(associated(NSE%DivGradTk))    deallocate(NSE%DivGradTk)
      if(associated(NSE%ArhoMassU))    deallocate(NSE%ArhoMassU)
      if(associated(NSE%ArhoConvU))    deallocate(NSE%ArhoConvU)
      if(associated(NSE%AmuDiffU))     deallocate(NSE%AmuDiffU)
      if(associated(NSE%AdmuDiffU))    deallocate(NSE%AdmuDiffU)
      if(associated(NSE%ArhoCvMassT))  deallocate(NSE%ArhoCvMassT)
      if(associated(NSE%ArhoCvConvT))  deallocate(NSE%ArhoCvConvT)
      if(associated(NSE%ACkDiffT))     deallocate(NSE%ACkDiffT)
      if(associated(NSE%AdCkDiffT))    deallocate(NSE%AdCkDiffT)
      if(associated(NSE%AGravity))     deallocate(NSE%AGravity)
      if(associated(NSE%ACoriolis))    deallocate(NSE%ACoriolis)
      if(associated(NSE%ACentrifugal)) deallocate(NSE%ACentrifugal)
      if(associated(NSE%ASurfTens))    deallocate(NSE%ASurfTens)
      if(associated(NSE%AViscDiss))    deallocate(NSE%AViscDiss)
      if(associated(NSE%Quad3DK))      deallocate(NSE%Quad3DK)
      if(associated(NSE%DGElCheck))    deallocate(NSE%DGElCheck)
      if(associated(NSE%DGElRenum))    deallocate(NSE%DGElRenum)
      if(associated(NSE%DBUF))         deallocate(NSE%DBUF)

      if(associated(NSE%Tijk))         deallocate(NSE%Tijk)
      if(associated(NSE%GradTijk))     deallocate(NSE%GradTijk)
      if(associated(NSE%HesTijk))      deallocate(NSE%HesTijk)
      if(associated(NSE%dTijdt))       deallocate(NSE%dTijdt)
      if(associated(NSE%etaVk1))       deallocate(NSE%etaVk1) 
      if(associated(NSE%etaVDDL1))     deallocate(NSE%etaVDDL1)
      if(associated(NSE%epsVk1))       deallocate(NSE%epsVk1) 
      if(associated(NSE%epsVDDL1))     deallocate(NSE%epsVDDL1)
      if(associated(NSE%lambdaVk1))    deallocate(NSE%lambdaVk1)
      if(associated(NSE%lambdaVDDL1))  deallocate(NSE%lambdaVDDL1)
      if(associated(NSE%alphaVk1))     deallocate(NSE%alphaVk1)
      if(associated(NSE%alphaVDDL1))   deallocate(NSE%alphaVDDL1)
      if(associated(NSE%lambdaVk1_2D)) deallocate(NSE%lambdaVk1_2D) 
      if(associated(NSE%etaVk2))       deallocate(NSE%etaVk2) 
      if(associated(NSE%etaVDDL2))     deallocate(NSE%etaVDDL2)
      if(associated(NSE%epsVk2))       deallocate(NSE%epsVk2) 
      if(associated(NSE%epsVDDL2))     deallocate(NSE%epsVDDL2)
      if(associated(NSE%lambdaVk2))    deallocate(NSE%lambdaVk2) 
      if(associated(NSE%lambdaVDDL2))  deallocate(NSE%lambdaVDDL2)
      if(associated(NSE%alphaVk2))     deallocate(NSE%alphaVk2) 
      if(associated(NSE%alphaVDDL2))   deallocate(NSE%alphaVDDL2)
      if(associated(NSE%lambdaVk2_2D)) deallocate(NSE%lambdaVk2_2D)  

      nullify(NSE%Quad3DK)
      nullify(NSE%Quad2D)
      nullify(NSE%Weight2D)
      nullify(NSE%Quad3D)
      nullify(NSE%Weight3D)
      nullify(NSE%CD)
      nullify(NSE%Cdk)
      nullify(NSE%Cd0)
      nullify(NSE%Cd1)
      nullify(NSE%CapForce)
      nullify(NSE%CapForcek)
      nullify(NSE%CapForceCoef)      
      nullify(NSE%SOLSTAR)
      nullify(NSE%GradFHat)
      nullify(NSE%HesFHat)
      nullify(NSE%kappa)      
      nullify(NSE%ISOCoord)
      nullify(NSE%SignedDist)
      nullify(NSE%MD)
      nullify(NSE%ED)
      nullify(NSE%PD)
      nullify(NSE%QD)
      nullify(NSE%elFaceGraph)
      nullify(NSE%TagFace)
      nullify(NSE%Neighbor)
      nullify(NSE%elEdgeGraph)

      nullify(NSE%OmegaUk)
      nullify(NSE%GammaUk)
      nullify(NSE%GradUk)
      nullify(NSE%Ckk1)
      nullify(NSE%dCkk2)
      nullify(NSE%Cvk1)
      nullify(NSE%rhok1)
      nullify(NSE%DTDT)
      nullify(NSE%DUDT)
      nullify(NSE%DivGammaUk)
      nullify(NSE%elVert)
      nullify(NSE%elVertInd)
      nullify(NSE%Forcek)
      nullify(NSE%DFDT)
      nullify(NSE%GradPk)
      nullify(NSE%dmuk1)
      nullify(NSE%muk1)
      nullify(NSE%Uk)
      nullify(NSE%DUkDt)
      nullify(NSE%DTkDT)
      nullify(NSE%DFkDT)
      nullify(NSE%GradFk)
      nullify(NSE%GradTk)
      nullify(NSE%Fk)
      nullify(NSE%FHatk)
      nullify(NSE%dmuk2)
      nullify(NSE%muk2)
      nullify(NSE%rhok2)
      nullify(NSE%Cvk2)
      nullify(NSE%Ckk2)
      nullify(NSE%Tk)
      nullify(NSE%F)
      nullify(NSE%FHat)
      nullify(NSE%T)
      nullify(NSE%P)
      nullify(NSE%U)
      nullify(NSE%elMat)
      nullify(NSE%elRHS)
      nullify(NSE%elNumbr)
      nullify(NSE%HesFk)
      nullify(NSE%DForcek)
      nullify(NSE%nuTurbk)
      nullify(NSE%dnuTurbk)
      nullify(NSE%aTurbk)
      nullify(NSE%daTurbk)
      nullify(NSE%DivGradTk)
      nullify(NSE%ArhoMassU)
      nullify(NSE%ArhoConvU)
      nullify(NSE%AmuDiffU)
      nullify(NSE%AdmuDiffU)
      nullify(NSE%ArhoCvMassT)
      nullify(NSE%ArhoCvConvT)
      nullify(NSE%ACkDiffT)
      nullify(NSE%AdCkDiffT)
      nullify(NSE%AGravity)
      nullify(NSE%ACoriolis)
      nullify(NSE%ACentrifugal)
      nullify(NSE%ASurfTens)
      nullify(NSE%AViscDiss)
      nullify(NSE%DGElCheck)
      nullify(NSE%DGElRenum)
      nullify(NSE%DBUF)

      nullify(NSE%Tij)
      nullify(NSE%PhiTij)
      nullify(NSE%GradPhiTij)
      nullify(NSE%BkGradPhiTij)
      nullify(NSE%HesPhiTij)
      nullify(NSE%BkHesPhiTij)
      nullify(NSE%etaVk1)
      nullify(NSE%etaVDDL1)
      nullify(NSE%epsVk1)
      nullify(NSE%epsVDDL1)
      nullify(NSE%lambdaVk1)
      nullify(NSE%lambdaVDDL1)
      nullify(NSE%alphaVk1)
      nullify(NSE%alphaVDDL1)
      nullify(NSE%lambdaVk1_2D) 
      nullify(NSE%etaVk2) 
      nullify(NSE%etaVDDL2)
      nullify(NSE%epsVk2)
      nullify(NSE%epsVDDL2)
      nullify(NSE%lambdaVk2)
      nullify(NSE%lambdaVDDL2)
      nullify(NSE%alphaVk2)
      nullify(NSE%alphaVDDL2)
      nullify(NSE%lambdaVk2_2D) 

      NSE%INITIALIZED = .false.

      err = OK()
      return
      end subroutine NSEFinalize    
!======================================================================!
!                                                                      !
!======================================================================!

!                 GESTION DE LA PSEUDO-CONCENTRATION                   !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FreeSurfUpdate(NSE, SOL, mode, err, lbypass)
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)                 :: NSE
      double precision, dimension(:), intent(inout):: SOL
      integer, intent(in)                          :: mode
      integer, intent(out)                         :: err
      logical, optional, intent(in)                :: lbypass

! VARIABLE(S)
      integer                                   :: FnbDOF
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
      
      call cpu_time(time=ti)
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
      call getMeshVarNumbr(NSE%MD, 'F', FNumbr, err)

      FnbDOF  = getMeshVarNbDOF(NSE%MD, 'F', err)

! ON VERIFIE SI LA VARIABLE EST DISCONTINUE AU SENS DE DG
      if(isMeshVarDisc(NSE%MD,'F',err))then
            allocate(coord(3,FnbDOF),stat=err)
            call getMeshDCoord(NSE%MD, coord, err) 
! on prend pour acquis qu il y a autant de noeud que de DOF
            nbNode = FnbDOF 
      else
            call getMeshCoord(NSE%MD, coord, err)
            nbNode   = getMeshNbNode(NSE%MD, err)
      endif
      iso = getNSPseudoConcISO()
! ON FAIT APPEL ANN POUR FAIRE LE TRAVAIL 
      call signed_dist
     &   (
     &   NSE%nbIsoCoord, NSE%IsoCoord, nbNode, coord, NSE%SignedDist, 
     &   err
     &   )
      if(err /= 0)then 
         err = FAILURE()
         call WriteErrMessage(err,from ,'signed_dist')
         return
      endif

! ENFIN L'INITIALISATION DE F, EN PRENANT SOIN DE NE PAS ECRASER
! LES CONDITIONS LIMITES ET INITIALES.
      nbUnknown = getMeshVarNbUnknown(NSE%MD,'',err)

! ANALYSE DE LA DEFORMATIONDE F
! L'ARGUMENT mode PERMET DE GERER LA MISE-A-JOUR DES CONDITIONS INITIALES
      FDIFF = 0.0d0
      do i = 1, FnbDOF
            Fi                = SOL(FNumbr(i))
            z                 = Fi - iso
            z                 = sign(NSE%SignedDist(i), z)
            NSE%SignedDist(i) = NSPseudoConcentration(0,z,NSE%eps)
            FDIFF             = MAX(FDIFF, ABS(Fi - NSE%SignedDist(i)))
      enddo
      if(.not. bypass)then
         WRITE(IOS_STDOUT,'(a,E12.4)') "Diffusion de F      : ", FDIFF
      endif

! POSSIBILITE DE CHANGER LA TOLERANCE DYNAMIQUEMENT
      if(.not. NSE%TrDG)then
         if((FDIFF > NSE%FDIFFTOL) .or. bypass)then
            if(.not. bypass) WRITE(IOS_STDOUT,'(A)') "Mise-a-jour de F"
            do i = 1, FnbDOF
               if(mode*FNumbr(i) <= nbUnknown)then
                  SOL(FNumbr(i)) = NSE%SignedDist(i)
               endif
            enddo
         endif
      endif

      call cpu_time(time=tf)
      if(IOS_STATISTICS) 
     &  call runtime('Mise a jour de la surface libre', ti,tf)

      if(isMeshVarDisc(NSE%MD,'F',err))then
            if(associated(coord)) deallocate(coord)
            nullify(coord)
      endif

      return
      end subroutine FreeSurfUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FreeSurfInitialize(NSE, SOL, err)
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)              :: NSE
      double precision, dimension(:), intent(in):: SOL
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: FnbDOF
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
      call getMeshVarNumbr(NSE%MD, 'F', FNumbr, err)
      FnbDOF   = getMeshVarNbDOF(NSE%MD, 'F', err)

! ON VERIFIE SI LA VARIABLE EST DISCONTINUE AU SENS DE DG
      if(isMeshVarDisc(NSE%MD,'F',err))then
            allocate(coord(3,FnbDOF),stat=err)
            call getMeshDCoord(NSE%MD, coord, err) 
! on prend pour acquis qu il y a autant de noeud que de DOF             
            nbNode = FnbDOF 
      else
            call getMeshCoord(NSE%MD, coord, err)
            nbNode   = getMeshNbNode(NSE%MD, err)
      endif
      
      iso = getNSPseudoConcISO()

! ON FAIT APPEL ANN POUR FAIRE LE TRAVAIL 
      call signed_dist
     &   (
     &   NSE%nbIsoCoord, NSE%IsoCoord, nbNode, coord, NSE%SignedDist, 
     &   err
     &   )
      if(err /= 0)then 
         err = FAILURE()
         call WriteErrMessage(err,from ,'signed_dist')
         return
      endif

! ANALYSE DE LA DEFORMATIONDE F
! L'ARGUMENT mode PERMET DE GERER LA MISE-A-JOUR DES CONDITIONS INITIALES
      do i = 1, FnbDOF
         j = FNumbr(i)
         z = SOL(j) - iso
         z = sign(NSE%SignedDist(i), z)
         NSE%SOLSTAR(j) = NSPseudoConcentration(0,z,NSE%eps)
      enddo
          
      call cpu_time(time=tf)
      if(IOS_STATISTICS) 
     &  call runtime('Initialisation de la surface libre', ti,tf)

      if(isMeshVarDisc(NSE%MD,'F',err))then
            if(associated(coord)) deallocate(coord)
            nullify(coord)
      endif
      return
      end subroutine FreeSurfInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FreeSurfLocalize(NSE, SOL, err)
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)              :: NSE
      double precision, dimension(:), intent(in):: SOL
      integer                                   :: err

! CONSTANTE(S)
      integer, parameter                        :: ISOFILE   = 19
      integer, parameter                        :: NODEFILE  = 23
      integer, parameter                        :: SCRATCHFILE = 22

! VARIABLE(S)
      character(len=16)                         :: ISOFilename  = ""

      type(NodalInterp)                         :: FtNI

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

      double precision, dimension(3,2)          :: xt
      double precision, dimension(3)            :: dxtdt
      double precision                          :: t
      double precision                          :: tol
      double precision,dimension(2)             :: Ft
      double precision,dimension(2)             :: Fv1
      double precision,dimension(2)             :: Fv2
      double precision, dimension(3,2)          :: GradF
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
      elNbEdge = getElNbEdge(NSE%ED, err)
      call getElEdgeGraph(NSE%ED, elGraph, err)

      FPhiType = getNIType(NSE%FNI)
      degF  = getNIDeg(NSE%FNI)

      iso = getNSPseudoConcISO()
      
! RECUPERATION DE DONNEE DU MAILLAGE 
      nbNode = getMeshNbNode(NSE%MD, err)

! RAFFINEMENT DE L'ELEMENT DE REFERENCE
! ATTENTION : LE LEVEL DOIT ETRE 1 OU 2. SINON BOUM!!!!!
! IL FAUDRA AUGMENTER LA CAPACITE DE NSE%ISOCOORD...
      call RefineElement
     &  (
     &  NSE%ED, NSE%LEVEL, SCoord, nbSNode, SConnect, nbSElement,err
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
      call newNI(FtNI, SCoord(:,:), 1, FPhiType, err)


      NSE%nbISOCoord = 0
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
      nbElement = getMeshNbElement(NSE%MD, err)
      do e = 1, nbElement
! ON VA CHERCHER LA NUMEROTATION LOCALE DE L'ELEMENT COURANT
         call getMeshElNumbr(NSE%MD,e,NSE%elNumbr, err)

! ON VA CHERCHER LES SOMMETS DE L'ELEMENT COURANT
         call getMeshElVertex(NSE%MD,e,NSE%elVert,err)

! POUR L'UTILISATION DU THEOREME DE LA VALEUR INTERMEDIAIRE
         ISOSUP = .false.
         ISOINF = .false.

! ACQUISITION DES COEFFICIENTS D'INTERPOLATION LOCAUX DE F
         call getElVarRange(NSE%ED, 'F', LBND, UBND, err)
         do i = LBND, UBND
            j = NSE%elNumbr(i)
            k = i - LBND + 1
            NSE%F(k) = SOL(j)


! POUR L'UTILISATION DU THEOREME DE LA VALEUR INTERMEDIAIRE
            if(NSE%F(k) <= ISO + tol) ISOINF = .true.
            if(NSE%F(k) >= ISO - tol) ISOSUP = .true.
         enddo

! SI ON NE PEUT PAS UTILISER LE THEOREME DE LA VALEUR INTERMEDIAIRE
! POUR GARANTIR LA PRESENCE D'UN ZERO, ON REJETTE L'ELEMENT.
         if(ISOINF .and. ISOSUP)then
! INITIALISATION DU PARCOURS DU GRAPHE DU RAFFINEMENT
            call POPEdgeInit(G,err)
            FPhiType = getNIType(NSE%FNI)
! LE PARCOURS PROPREMENT DIT
            do k = 1, nbEdge
               call POPEdge(G,v1,v2,err)
! SOMMET 1
               xt(:,1) = SCoord(:,v1)

               call evalNI(FtNI, xt, 1, err)
               call InterpNI(FtNI, NSE%F,Fv1,err)
               Fv1(1) = Fv1(1) - iso

               if(ABS(Fv1(1)) <= tol)then
                  call El2ElK(SCoord(:,v1), NSE%elVert, ISOCoord,err)

                  if(NSE%nbISOCoord >= NSE%maxIsoCoord) then 
                     allocate(ptrTmp(3,NSE%maxIsoCoord+nbNode),stat=err)
                     if(err/=0)then
                        message = 'memoire insuffisante'
                        call WriteErrMessage(err,from, message)
                        return
                     endif
                     do i = 1, NSE%maxIsoCoord
                        ptrTmp(:,i) = NSE%IsoCoord(:,i)
                     enddo
                     deallocate(NSE%IsoCoord)
                     NSE%IsoCoord => ptrTmp
                     NSE%maxIsoCoord = NSE%maxIsoCoord+nbNode
                     nullify(ptrTmp)
                  endif 
 
! GESTION DES DOUBLONS, C'EST LOURD, MAIS JE N'AI PAS MIEUX POUR LE MOMENT. 
                  dist = 1.0d0
                  i = 0
                  do while(dist > tol .and. i < NSE%nbIsoCoord)
                     i = i + 1 
                     ddum(1) = abs(NSE%IsoCoord(1,i)-ISOCoord(1))
                     if(ddum(1)<=tol)then
                        ddum(2:3)=abs(NSE%IsoCoord(2:3,i)-ISOCoord(2:3))
                        dist = min(dist,maxval(ddum))
                     endif
                  enddo 
                  if(dist > tol)then
                     NSE%nbISOCoord = NSE%nbISOCoord + 1
                     NSE%IsoCoord(1:3, NSE%nbISOCoord) =
     &               (/ISOCoord(1), ISOCoord(2), ISOCoord(3)/)
                  endif
               endif 

! SOMMET 2
               xt(:,1) = SCoord(:,v2)
               call evalNI(FtNI, xt, 1, err)
               call InterpNI(FtNI, NSE%F,Fv2,err)
               Fv2(1) = Fv2(1) - iso

               if(ABS(Fv2(1)) <= tol)then
                  call El2ElK(SCoord(:,v2), NSE%elVert, ISOCoord,err)

                  if(NSE%nbISOCoord >= NSE%maxIsoCoord) then 
                     allocate(ptrTmp(3,NSE%maxIsoCoord+nbNode),stat=err)
                     if(err/=0)then
                        message = 'memoire insuffisante'
                        call WriteErrMessage(err,from, message)
                        return
                     endif
                     do i = 1, NSE%maxIsoCoord
                        ptrTmp(:,i) = NSE%IsoCoord(:,i)
                     enddo
                     deallocate(NSE%IsoCoord)
                     NSE%IsoCoord => ptrTmp
                     NSE%maxIsoCoord = NSE%maxIsoCoord+nbNode
                     nullify(ptrTmp)
                  endif
                  
! GESTION DES DOUBLONS, C'EST LOURD, MAIS JE N'AI PAS MIEUX POUR LE MOMENT.
                  dist = 1.0d0
                  i = 0
                  do while(dist > tol .and. i < NSE%nbIsoCoord)
                     i = i + 1 
                     ddum(1) = abs(NSE%IsoCoord(1,i)-ISOCoord(1))
                     if(ddum(1)<=tol)then
                        ddum(2:3)=abs(NSE%IsoCoord(2:3,i)-ISOCoord(2:3))
                        dist = min(dist,maxval(ddum))
                     endif
                  enddo 
                  if(dist > tol)then
                     NSE%nbISOCoord = NSE%nbISOCoord + 1
                     NSE%IsoCoord(1:3, NSE%nbISOCoord) =
     &               (/ISOCoord(1), ISOCoord(2), ISOCoord(3)/)
                  endif
               endif 

! ON UTILISE LE THEOREME DE LA VALEUR INTERMEDIAIRE.
               if(MIN(Fv1(1),Fv2(1))< tol .and. 
     &                          MAX(Fv1(1),Fv2(1))>tol)then
! MINI NEWTON
! INITIALISATION
                  n       = 0
                  t       = 0.5d0
                  xt(:,1) = (1.0d0-t)*SCoord(:,v1) + SCoord(:,v2)*t
                  dxtdt   = SCoord(:,v2) - SCoord(:,v1)

! EVALUATION DE Ft = F(xt) = F(t*v2 + (1-t)*v1)
                  call evalNI(FtNI, xt, 1, err)
                  call InterpNI(FtNI, NSE%F, Ft,err) 
                  Ft(1) = Ft(1) - ISO

                  do while(ABS(Ft(1)) > tol .and. n <= 10 .and. 
     &                     0.0d0 < t     .and. t < 1.0d0    )
                     n = n + 1

! EVALUATION DE GradF = (dFdx, dFdy, dFdz)^T
                     call EvalNIGrad(FtNI, xt, 1, err)
                     call InterpNIGrad(FtNI, NSE%F, GradF, err)

! EVALUATION DE dFtdt = <GradF, dxtdt> 
                     dFtdt = GradF(1,1)*dxtdt(1) +
     &                       GradF(2,1)*dxtdt(2) +
     &                       GradF(3,1)*dxtdt(3)

! PRECAUTION 
                     if(ABS(dFtdt) < 1.0d1*epsilon(1.0d0))then
                        dFtdt = sign(1.0d-8,dFtdt)
                     endif

! MISE-A-JOURS DE t 
                     t = t - Ft(1)/dFtdt

! MISE-A-JOURS DE xt
                     xt(:,1) = (1.0d0-t)*SCoord(:,v1) + SCoord(:,v2)*t

! EVALUATION DE Ft
                     call EvalNI(FtNI, xt, 1, err)
                     call InterpNI(FtNI, NSE%F,Ft,err)
                     Ft(1) = Ft(1) - iso
                  enddo

                  if(ABS(Ft(1)) <= tol .and. t > 0.0d0 .and. 
     &                         t < 1.0d0)then
                     call El2ElK(xt(:,1), NSE%elVert, ISOCoord, err)

                     if(NSE%nbISOCoord >= NSE%maxIsoCoord) then 
                        allocate
     &                  (ptrTmp(3,NSE%maxIsoCoord+nbNode),stat=err)
                        if(err/=0)then
                           message = 'memoire insuffisante'
                           call WriteErrMessage(err,from, message)
                           return
                        endif
                        do i = 1, NSE%maxIsoCoord
                           ptrTmp(:,i) = NSE%IsoCoord(:,i)
                        enddo
                        deallocate(NSE%IsoCoord)
                        NSE%IsoCoord => ptrTmp
                        NSE%maxIsoCoord = NSE%maxIsoCoord+nbNode
                        nullify(ptrTmp)
                     endif

! GESTION DES DOUBLONS, C'EST LOURD, MAIS JE N'AI PAS MIEUX POUR LE MOMENT. 
                     dist = 1.0d0
                     i = 0
                     do while(dist > tol .and. i < NSE%nbIsoCoord)
                        i = i + 1 
                        ddum(1) = abs(NSE%IsoCoord(1,i)-ISOCoord(1))
                        if(ddum(1)<=tol)then
                           ddum(2:3)=
     &                     abs(NSE%IsoCoord(2:3,i)-ISOCoord(2:3))
                           dist = min(dist,maxval(ddum))
                        endif
                     enddo 
                     if(dist > tol)then
                        NSE%nbISOCoord = NSE%nbISOCoord + 1
                        NSE%IsoCoord(1:3, NSE%nbISOCoord) =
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
      call delNI(FtNI,err)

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
      subroutine CapForceLinFitting(NSE, SOL, err)
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)              :: NSE
      double precision, dimension(:), intent(in):: SOL
      integer                                   :: err

! VARIABLE 
      double precision, dimension(:), pointer   :: Curv      => NULL()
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
      type(NodalInterp)                         :: CurvNI
      double precision, dimension(:,:), pointer :: Phi
      integer                                   :: nbPhi
      character(len=16)                         :: PhiType
      double precision, dimension(3,2)          :: points
      double precision                          :: ISO
      integer                                   :: FnbDOF
      integer, dimension(:), pointer            :: FNumbr     =>NULL()
      double precision, dimension(4)            :: CC
      

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = ''  
      
! INITIALISATION
      from = 'CapForceLinFitting'
      
! CONSTRUCTION DE F
      call FreeSurfLocalize(NSE, SOL, err)

      call FreeSurfInitialize(NSE, SOL, err)
      
! SI IL N'Y A PAS DE TENSION SUPERFICIELLE
      if(.not. NSE%isSurfTens)then
         err = OK()
         return
      endif

! RECCUPERATION DES INFOS NECESSAIRES
      nbElement = getMeshNbElement(NSE%MD,err)
      nbGeoNode = getMeshNbGeoNode(NSE%MD,err)
      elNbVert  = getElNbVert(NSE%ED,err)
      PhiType   = getNIType(NSE%FNI)
      ISO       = getNSPseudoConcISO()

! ON RECCUPERE LA TABLE NUMER DE LA PSEUDO-CONCENTRATION
      call getMeshVarNumbr(NSE%MD, 'F', FNumbr, err)
      FnbDOF  = getMeshVarNbDOF(NSE%MD, 'F', err)

! ALLOCATION 
      if(err==0) allocate(Curv(nbElement), stat=err)
      if(err==0) allocate(SamplePt(3,nbElement),stat=err)
      if(err /= OK())then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
      endif

! RECONSTRUCTION DES DERIVEES A PARTIR DE F
      call LinearDerivativeRecovery
     & (
     & NSE%QD, NSE%MD,NSE%ED,'F',NSE%RecType,NSE%SOLSTAR,
     & NSE%GradFHat, NSE%HesFHat, err
     & )

! ON PASSE EN LINEAIRE
! EVALUATION DE PHI AU BARYCENTRE DE L'ELEMENT DE REFERENCE
      points(:,1) = getElBarycenter(NSE%ED, err)
      if(err==OK()) call NewNI(CurvNI,points,1,'P1LAGR',err)
      if(err /= OK())then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
      endif
      nbPhi = getNbNI(CurvNI)

! REGRESSION LINEAIRE DE LA COURBURE
      do e = 1, nbElement
         call getMeshElVertInd(NSE%MD, e, NSE%elVertInd, err)
         GradF = 0.0d0
         HesF  = 0.0d0
         
! POINT D'ECHANTILLONNAGE SUR L'ELEMENT DE REFERENCE      
         call ConvexCombination(4,CC)
         points(1:3,1) = (/0.0d0,0.0d0,0.0d0/)*CC(1)
     &                 + (/1.0d0,0.0d0,0.0d0/)*CC(2)
     &                 + (/0.0d0,1.0d0,0.0d0/)*CC(3)
     &                 + (/0.0d0,0.0d0,1.0d0/)*CC(4)         

! PREPARATION DE L'INTERPOLANT     
         call evalNI(CurvNI, points, 1, err)
         call getNI(CurvNI, Phi, err)
         
! EVALUATION DES DERIVEES AU BARYCENTRE (A LA MAIN)
         do i = 1, nbPhi
            k = NSE%elVertInd(i)
            GradF = GradF + NSE%GradFHat(:,k)*Phi(i,1)
            HesF  = HesF  + NSE%HesFHat(:,:,k)*Phi(i,1)
         enddo

         Curv(e) = NSCurvature(NSE%PD, GradF, HesF, NSE%eps)

! POINT D'ECHANTILLONNAGE SUR L'ELEMENT COURANT
         call getMeshElVertex(NSE%MD, e, NSE%elVert, err)
         call El2ElK(points(:,1), NSE%elVert, SamplePt(:,e), err)   
      enddo 

      call LinearRegression(NSE%MD,NSE%ED,Curv,SamplePt,NSE%kappa,err)

! EVALUATION DE LA FORCE CAPILLAIRE
      do i = 1, nbGeoNode
         NSE%CapForce(:,i) = 
     &   NSE%gamma*NSE%kappa(i)*NSE%GradFHat(:,i)*NSDeltaDirac()
      enddo


! LIBERATION DE LA MEMOIRE
      deallocate(Curv)
      nullify(Curv)

      deallocate(SamplePt)
      nullify(SamplePt)

      call delNI(CurvNI,err)
      
      err = OK()
      return
      end subroutine CapForceLinFitting       
!======================================================================!
!                                                                      !
!======================================================================!

!                 GESTION DES POINTS DE CONTROLE                       !

!======================================================================!
!                                                                      !
!======================================================================!
      logical function NSECtrlPtUpdate(NSE, time, err)
      implicit none 
! ARGUMENTS
      type(NSEData), intent(inout)              :: NSE
      double precision, intent(in)              :: time
      integer, intent(out)                      :: err 


! MISE-A-JOURS DES POINTS DE CONTROLE DEFINISSANT LE DOMAINE FICTIF.
      NSECtrlPtUpdate = MeshCtrlPtUpdate(NSE%MD, time, err)

      err = OK()
      return
      end function NSECtrlPtUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CtrlPtAssembly
     &  (
     &  NSE, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)                 :: NSE
      double precision, dimension(:), intent(in)   :: SOL
      logical, intent(in)                          :: buildMat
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
      integer, dimension(:), pointer            :: C1Numbr     => NULL()
      integer, dimension(:), pointer            :: C2Numbr     => NULL()
      integer, dimension(:), pointer            :: C3Numbr     => NULL()
      integer                                   :: CNbDOF
      
      double precision, dimension(:,:), pointer :: CtrlPtCoord => NULL()
      double precision, dimension(:,:), pointer :: CtrlPtVel   => NULL()      

      integer                                   :: AMatDim     = 0

      integer, dimension(:), pointer            :: PNumbr      => NULL()
      integer                                   :: PnbDOF

      type(NodalInterp)                         :: UNI2D
      double precision, dimension(:), pointer   :: PhiU        => NULL()
      double precision, dimension(:,:), pointer   :: PhiUtemp  => NULL()
      character(len=16)                         :: UPhiType
      integer                                   :: degU
      integer                                   :: nbPhiU
      integer                                   :: idum
      double precision, dimension(3)            :: Ustar
      double precision, dimension(3)            :: x
      double precision, dimension(3,2)          :: xi

! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(NSE%MD,'',err)
      AMatDim    = getColDim (AMat)
      CNbDOF     = getMeshVarNbDOF(NSE%MD, 'C', err)
      PnbDOF    = getMeshVarNbDOF(NSE%MD, 'P', err)

      call getMeshVarNumbr(NSE%MD, 'C1', C1Numbr, err)
      call getMeshVarNumbr(NSE%MD, 'C2', C2Numbr, err)
      call getMeshVarNumbr(NSE%MD, 'C3', C3Numbr, err)
      call getMeshVarNumbr(NSE%MD, 'P', PNumbr, err)
      call getMeshCtrlPtEl(NSE%MD, CtrlPtEl, err)
      call getMeshCtrlPtCoord(NSE%MD, CtrlPtCoord, err)
      call getMeshCtrlPtVel(NSE%MD, CtrlPtVel, err)

! ALLOCATION
      UPhiType = getNIType(NSE%UNI)
      degU     = getNIDeg(NSE%UNI)
      nbPhiU   = getNbNI(NSE%UNI)

      call newNI(UNI2D,xi,1,UPhiType,err)
      call getNI(UNI2D,PhiUTemp,err)
      allocate(PhiU(size(PhiUTemp,1)),stat=err)
! DEBUT DE L'ASSEMBLAGE
      do m = 1, CNbDOF
         e = CtrlPtEl(m)
         x = CtrlPtCoord(1:3,m)
         Ustar = CtrlPtVel(1:3,m)

         if(isCtrlPtOn(NSE%MD,m))then
            call getMeshElNumbr(NSE%MD, e, NSE%elNumbr, err)
            call getMeshElVertex(NSE%MD, e, NSE%elVert, err)
            call elK2el(x, NSE%elVert, xi(:,1), err)
            call EvalNI(UNI2D,xi,1,err)
            call getNI(UNI2D,PhiUTemp,err)

            PhiU = PhiUTemp(:,1)

! IMPOSITION DES CONDITIONS DE DIRICHLET AUX POINTS DE CONTROLES
            numi  = C1Numbr(m)
            pnumi = PERM(numi)
            RHS(pnumi) = RHS(pnumi) + Ustar(1)

            numi  = C2Numbr(m)
            pnumi = PERM(numi)
            RHS(pnumi) = RHS(pnumi) + Ustar(2)

            numi  = C3Numbr(m)
            pnumi = PERM(numi)
            RHS(pnumi) = RHS(pnumi) + Ustar(3)

! AJOUT DE KLU ET KLUT AU SYSTEME GLOBAL
            do n = 1, nbPhiU
! UL1
               numi  = C1Numbr(m)
               numj  = NSE%elNumbr(n)
               pnumi = PERM(numi)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, PhiU(n), err)
                     if(err /= OK()) stop
                     call addMat(AMat, pnumj, pnumi, PhiU(n), err)
                     if(err /= OK()) stop
                  endif

                  RHS(pnumj) = RHS(pnumj)-SOL(numi)*PhiU(n)
               endif
               RHS(pnumi) = RHS(pnumi) - SOL(numj)*PhiU(n)

! VL2
               numi  = C2Numbr(m)
               numj  = NSE%elNumbr(n + nbPhiU)
               pnumi = PERM(numi)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, PhiU(n), err)
                     if(err /= OK()) stop
                     call addMat(AMat, pnumj, pnumi, PhiU(n), err)
                     if(err /= OK()) stop
                  endif

                  RHS(pnumj) = RHS(pnumj)-SOL(numi)*PhiU(n)
               endif
               RHS(pnumi) = RHS(pnumi) - SOL(numj)*PhiU(n)

! WL3
               numi  = C3Numbr(m)
               numj  = NSE%elNumbr(n + 2*nbPhiU)
               pnumi = PERM(numi)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, PhiU(n), err)
                     if(err /= OK()) stop
                     call addMat(AMat, pnumj, pnumi, PhiU(n), err)
                     if(err /= OK()) stop
                  endif

                  RHS(pnumj) = RHS(pnumj)-SOL(numi)*PhiU(n)
               endif
               RHS(pnumi) = RHS(pnumi) - SOL(numj)*PhiU(n)
            enddo

! PENALISATION
            numj  = C1Numbr(m) 
            pnumj = PERM(numj)

            if(buildMat)then 
               call addMat(AMat, pnumj, pnumj, NSE%epsL, err)
               if(err /= OK()) stop
            endif

!                RHS(pnumj) = RHS(pnumj)-SOL(numj)*NSE%epsL

            numj  = C2Numbr(m) 
            pnumj = PERM(numj)

            call addMat(AMat, pnumj, pnumj, NSE%epsL, err)
            if(err /= OK()) stop

!                RHS(pnumj) = RHS(pnumj)-SOL(numj)*NSE%epsL

            numj  = C3Numbr(m) 
            pnumj = PERM(numj)

            if(buildMat)then
               call addMat(AMat, pnumj, pnumj, NSE%epsL, err)
               if(err /= OK()) stop
            endif

!                RHS(pnumj) = RHS(pnumj)-SOL(numj)*NSE%epsL
         else
! POUR LES POINTS DE CONTROLES NON UTILISES
            numj  = C1Numbr(m) 
            pnumj = PERM(numj)
            if(buildMat)then
               call addMat(AMat, pnumj, pnumj, 1.0d0, err)
               if(err /= OK()) stop
            endif
            RHS(pnumj) = 0.0d0

            numj  = C2Numbr(m) 
            pnumj = PERM(numj)
            if(buildMat)then
               call addMat(AMat, pnumj, pnumj, 1.0d0, err)
               if(err /= OK()) stop
            endif
            RHS(pnumj) = 0.0d0

            numj  = C3Numbr(m) 
            pnumj = PERM(numj)
            if(buildMat)then
               call addMat(AMat, pnumj, pnumj, 1.0d0, err)
               if(err /= OK()) stop
            endif
            RHS(pnumj) = 0.0d0
         endif
      enddo 

! PENALISATION SUITE 
      do m = 1, PnbDOF
         numj = PNumbr(m) 
         if(numj <= AMatDim)then
            pnumj = PERM(numj)
            if(buildMat)then
               call addMat(AMat, pnumj, pnumj, NSE%epsP, err)
               if(err /= OK()) stop
            endif

!              RHS(pnumj) = RHS(pnumj)-SOL(numj)*NSE%epsP
         endif
      enddo

      call delNI(UNI2D, err)
      if(associated(PhiU)) deallocate(PhiU)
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
      subroutine DirCndAssembly
     &  (
     &  NSE, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)                 :: NSE
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      logical, intent(in)                          :: buildMat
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
      integer                                   :: DnbDOF 

      integer, dimension(:), pointer            :: U1numbr     => NULL()
      integer                                   :: U1nbDOF 

      integer, dimension(:), pointer            :: U2numbr     => NULL()
      integer                                   :: U2nbDOF 

      integer, dimension(:), pointer            :: U3numbr     => NULL()
      integer                                   :: U3nbDOF 
      
      double precision, dimension(:,:), pointer :: DirCndCoord => NULL()
      double precision, dimension(:,:), pointer :: DirCndNormal=> NULL()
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
!       nbUnknown  = getMeshVarNbUnknown(NSE%MD,'',err)
      AMatDim = getColDim(AMat)

      DnbDOF = getMeshVarNbDOF(NSE%MD, 'D', err)
      call getMeshVarNumbr(NSE%MD, 'D', DNumbr, err)

      U1nbDOF = getMeshVarNbDOF(NSE%MD, 'U1', err)
      call getMeshVarNumbr(NSE%MD, 'U1', U1numbr, err)

      U2nbDOF = getMeshVarNbDOF(NSE%MD, 'U2', err)
      call getMeshVarNumbr(NSE%MD, 'U2', U2numbr, err)

      U3nbDOF = getMeshVarNbDOF(NSE%MD, 'U3', err)
      call getMeshVarNumbr(NSE%MD, 'U3', U3numbr, err)
      
      call getMeshDirCndCoord(NSE%MD, DirCndCoord, err)
      call getMeshDirCndNormal(NSE%MD, DirCndNormal, err)
      call getMeshDirCndTag(NSE%MD, DirCndTag, err)
      call getMeshDirCndNodeNb(NSE%MD, DirCndNodeNb, err)

! ASSEMBLAGE
      do i = 1, DnbDOF
         x      = DirCndCoord(1:3,i)
         tag    = DirCndTag(i)
         NodeNb = DirCndNodeNb(i)
         Nx     = DirCndNormal(1:3,i)
         
! AQCUISITION DES PARAMETRES DE LA CONTRAINTE
         Q = DirectionalCondition(tag, x, time, Nx, idum)

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = DNumbr(i)
         pnumi = PERM(numi)
         RHS(pnumi) = RHS(pnumi) + Q

! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
         LOZ = .true.  ! POUR LA DETECTION DES LIGNES DE ZEROS

! COMPOSANTE U
         numj = U1numbr(nodeNb)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            if(nx(1)/=0.0D0) LOZ = .false.
            
            if(buildMat)then
               call addMat(AMat, pnumi, pnumj, nx(1), err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, nx(1), err)
               if(err /= OK()) stop
            endif 

            RHS(pnumj) = RHS(pnumj) - SOL(numi)*nx(1)
         endif

         RHS(pnumi) = RHS(pnumi) - SOL(numj)*nx(1)

! COMPOSANTE V
         numj = U2numbr(nodeNb)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            if(nx(2)/=0.0D0) LOZ = .false.
            
            if(buildMat)then
               call addMat(AMat, pnumi, pnumj, nx(2), err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, nx(2), err)
               if(err /= OK()) stop
            endif

            RHS(pnumj) = RHS(pnumj) - SOL(numi)*nx(2)            
         endif
         RHS(pnumi) = RHS(pnumi) - SOL(numj)*nx(2)

! COMPOSANTE W
         numj = U3numbr(nodeNb)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            if(nx(3)/=0.0D0) LOZ = .false.
            
            if(buildMat)then
               call addMat(AMat, pnumi, pnumj, nx(3), err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, nx(3), err)
               if(err /= OK()) stop
            endif

            RHS(pnumj) = RHS(pnumj) - SOL(numi)*nx(3)            
         endif
         RHS(pnumi) = RHS(pnumi) - SOL(numj)*nx(3)         

         if(LOZ)then
            if(buildMat)then
               call addMat(AMat, pnumi, pnumi, 1.0d0, err)
               if(err /= OK()) stop
            endif
            
            RHS(pnumi) = 0.0d0
         endif
      enddo 
      
      nullify(DirCndCoord)
      nullify(DirCndNodeNb)
      nullify(DirCndTag)
      nullify(DirCndNormal)

      err = OK()
      return
      end subroutine DirCndAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DebitAssembly
     &  (
     &  NSE, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)                 :: NSE
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      logical, intent(in)                          :: buildMat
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
      integer                                   :: idum

      integer, dimension(5)                     :: QData       = 0
      integer, dimension(:), pointer            :: QNumbr      => NULL()
      integer, dimension(:), pointer            :: QFlag       => NULL()
      integer                                   :: QNbNode     = 0 
      integer                                   :: QNbData     = 0

      integer                                   :: AMatDim     = 0
      
      integer, dimension(:,:), pointer          :: SurfElTag   => NULL()
      integer, dimension(:), pointer            :: QDataList   => NULL()

      double precision, dimension(:,:), pointer :: PhiU        => NULL()
      double precision, dimension(:,:), pointer :: Coord       => NULL()
      double precision, dimension(:,:), pointer :: Quad2D3D    => NULL()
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

      type(NodalInterp)                         :: UNI2D
! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(NSE%MD,'',err)
      AMatDim    = getColDim(AMat)
      QNbNode    = getMeshVarNbDOF(NSE%MD, 'Q', err)
      QNbData    = GetMeshDebitNbData(NSE%MD)

      call getMeshVarNumbr(NSE%MD, 'Q', QNumbr, err)
      call getMeshCoord(NSE%MD, Coord, err)
      
      call getMeshSurfElTag(NSE%MD, SurfElTag, err)
      call getMeshDebitData(NSE%MD, QDataList, err)
      call getMeshDebitFlag(NSE%MD, QFlag, err)

! ALLOCATION
      UPhiType = getNIType(NSE%UNI)
      nbPhiU   = getNbNi(NSE%UNI)

      allocate(Quad2D3D(3,NSE%nbQuad2D), stat=err)
      if(err == 0) call newNI(UNI2D,Quad2D3D,NSE%nbQuad2D,UPhiType, err) 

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
         flag = QFlag(m)

! RECCUPERATION DES INFORMATIONS DE L'ELEMENT E
         call getMeshElNumbr(NSE%MD, e, NSE%elNumbr, err)
         call getMeshElVertex(NSE%MD, e, NSE%elVert, err)

! PREPARATION DE L'INTEGRATION
         tetraVert = NSE%elVert(1:3,1:4)
         AreaJac   = AreaJacobian(triaVert)

! TRANSFERE DES POINTS DE GAUSS DU TRIANGLE DE REFERENCE DANS LE 
! TETRAEDRE DE REFERENCE ET EVALUATION DES FONCTIONS TESTS EN CES 
! POINTS.
         call coord2DCoord3D
     &   (
     &   NSE%Quad2D, NSE%nbQuad2D, triaVert, tetraVert, Quad2D3D, err
     &   )

         call evalNI(UNI2D, Quad2D3D, NSE%nbQuad2D, err)
         call getNI(UNI2D, PhiU, err)

         Qx = Debit(tag, time, Nx, idum)
         Q(flag) = Qx

! INTEGRATION
         NxPhiU = 0.0d0
         do k = 1, NSE%nbQuad2D
            NxPhiU(1:nbPhiU,1) = NxPhiU(1:nbPhiU,1)
     &                         + Nx(1)*PhiU(1:nbPhiU,k)*NSE%Weight2D(k)

            NxPhiU(1:nbPhiU,2) = NxPhiU(1:nbPhiU,2)
     &                         + Nx(2)*PhiU(1:nbPhiU,k)*NSE%Weight2D(k)

            NxPhiU(1:nbPhiU,3) = NxPhiU(1:nbPhiU,3)
     &                         + Nx(3)*PhiU(1:nbPhiU,k)*NSE%Weight2D(k)
         enddo
         NxPhiU(1:nbPhiU,:) = NxPhiU(1:nbPhiU,:)*AreaJac 

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = QNumbr(flag)
         pnumi = PERM(numi)

! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
         do n = 1, nbPhiU
            do i = 1, 3
               numj  = NSE%elNumbr((i-1)*nbPhiU + n)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)

                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, NxPhiU(n,i), err)
                     if(err /= OK()) stop
                     
                     call addMat(AMat, pnumj, pnumi, NxPhiU(n,i), err)
                     if(err /= OK()) stop
                  endif

                  RHS(pnumj) = RHS(pnumj) - SOL(numi)*NxPhiU(n,i)
               endif
               RHS(pnumi) = RHS(pnumi) - SOL(numj)*NxPhiU(n,i)
            enddo
         enddo         
      enddo 

      do m = 1, QNbNode
! IMPOSITION DES DEBITS
         numi  = QNumbr(m)
         pnumi = PERM(numi)
         RHS(pnumi) = RHS(pnumi) + Q(m)
      enddo

      deallocate(Quad2D3D)
      nullify(Quad2D3D)

      deallocate(NxPhiU)
      nullify(NxPhiU)

      call delNI(UNI2D, err)

      err = OK()
      return
      end subroutine DebitAssembly  
!======================================================================!
!                                                                      !
!======================================================================!

!                     DEFINITION DES PROBLEMES                         !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSEAssemblySetup
     &  (
     &  NSE, e, time, SOL, dSOLdt, SOLdt, PERM, diff, dSOL, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)                 :: NSE
      integer, intent(in)                          :: e
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      double precision, dimension(:), intent(in)   :: dSOLdt
      double precision                             :: SOLdt
      integer, dimension(:), intent(in)            :: PERM
      logical, intent(in)                          :: diff
      double precision, dimension(:), intent(inout):: dSOL 
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: n
      integer                                   :: k
      integer                                   :: p
      integer                                   :: idum
      integer                                   :: LBND, UBND
      integer                                   :: UNBELDOF
      integer                                   :: FELDOF
      integer                                   :: ELDOF
      double precision                          :: jac
      integer                                   :: elNbVert
      double precision, dimension(3)            :: Omega
      integer, dimension(6,4)                   :: FaceNod 
      double precision, dimension(3,3)          :: FaceVertCoord
      double precision, dimension(:,:), pointer :: elCoord

      
! COEFFICIENTS D'ADIMENSIONALISATION
      double precision, dimension(16)           :: A

! VERIFICATION
      if(.not. NSE%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'NSEAssemblySetup')
         return
      endif 

!     ON CONSTRUIT LA TABLE DE CORRESPONDANCE ENTRE LES FACES ET NOEUDS
      FaceNod(1:6,1) = (/1,2,3,5,6,7/)
      FaceNod(1:6,2) = (/1,2,4,5,8,9/)
      FaceNod(1:6,3) = (/2,3,4,6,9,10/)
      FaceNod(1:6,4) = (/1,3,4,8,7,10/)

! PREPARATION DES DONNEES DE NSE POUR LES CALCULS SUR LE E-IEME ELEMENT

! LBND = LOWER BOUND (LBOUND EST UN MOT RESERVE PAR LE LANGAGE) 
! UBND = UPPER BOUND (UBOUND EST UN MOT RESERVE PAR LE LANGAGE)

! ON VA CHERCHER LA NUMEROTATION LOCALE
      elNbVert = getElNbVert(NSE%ED,err)
      call getMeshElNumbr(NSE%MD,e,NSE%elNumbr, err)
      call getMeshElVertex(NSE%MD,e,NSE%elVert,err)
      call getMeshElVertInd(NSE%MD,e,NSE%elVertInd,err)
      call getElCoord(NSE%ED,elCoord,err)

      FELDOF = getVarNBELDOF(NSE%ED,'F',err)
      UNBELDOF = getVarNBELDOF(NSE%ED,'U1',err)
      ELDOF  = getVarNBELDOF(NSE%ED,'',err)
        

! LA MATRICE DE TRANSFORMATION DES DERIVEES
      call BkMat(NSE%elVert, NSE%Bk, jac, err)

! POUR L'INTEGRATION NUMERIQUE
      NSE%absJac3D = abs(jac)

! CALCULE DE LA TAILLE DE L'ELEMENT E
      call elDimension(NSE%ED, NSE%elVert, NSE%elDim, err)


!                     PREPARATION DES VARIABLES
!----------------------------------------------------------------------!
!                       LE CHAMP DE VITESSE
      if(getVarDOF(NSE%ED, 'U1', err)>0)then
            NSE%nbPhiU = getNbNI(NSE%UNI)

! LES COEFFICIENTS 
         i = 1
         j = NSE%nbPhiU
         call getElVarCoef(NSE%ED,'U1',NSE%elNumbr,SOL,NSE%U(i:j),err)
         
         i =   NSE%nbPhiU + 1
         j = 2*NSE%nbPhiU
         call getElVarCoef(NSE%ED,'U2',NSE%elNumbr,SOL,NSE%U(i:j),err)
         
         i = 2*NSE%nbPhiU + 1
         j = 3*NSE%nbPhiU
         call getElVarCoef(NSE%ED,'U3',NSE%elNumbr,SOL,NSE%U(i:j),err)

! TRANSFORMATION DES INTERPOLANTS
         call evalBkNIGrad(NSE%UNI, NSE%Bk, err)
         call evalBkNIHes(NSE%UNI, NSE%Bk, err)
         call getNI(NSE%UNI, NSE%PhiU, err)
         call getBkNIGrad(NSE%UNI, NSE%BkGradPhiU, err)
         call getBKNIHes(NSE%UNI, NSE%BkHesPhiU, err)


! CAS TRANSITOIRE
      if(NSE%unsteady)then
            i = 1
            j = NSE%nbPhiU
            call getElVarCoef
     &      (
     &      NSE%ED, 'U1', NSE%elNumbr, dSOLdt, NSE%DUDT(i:j), err
     &      )
         
            i =   NSE%nbPhiU + 1
            j = 2*NSE%nbPhiU
            call getElVarCoef
     &      (
     &      NSE%ED, 'U2', NSE%elNumbr, dSOLdt, NSE%DUDT(i:j), err
     &      )
         
            i = 2*NSE%nbPhiU + 1
            j = 3*NSE%nbPhiU
            call getElVarCoef
     &      (
     &      NSE%ED, 'U3', NSE%elNumbr, dSOLdt, NSE%DUDT(i:j), err
     &      )

! INTERPOLATION DE LA DERIVEE 
          call VectInterpNI(NSE%UNI,NSE%dUdt,NSE%dUkdt,err)
      endif
      
! INTERPOLATION DE U EN TOUT POINT DE GAUSS
      call VectInterpNI(NSE%UNI, NSE%U, NSE%Uk, err)


! INTERPOLATION DE GRADU EN TOUT POINT DE GAUSS
      call VectInterpBkNIGrad(NSE%UNI,NSE%U,NSE%GradUk,err)

! INTERPOLATION DE GAMMAU EN TOUT POINT DE GAUSS
      call VectInterpBkNIGamma(NSE%UNI,NSE%U,NSE%GammaUk,err)

! INTERPOLATION DE OMEGA EN TOUT POINT DE GAUSS
      call VectInterpBkNIOmega(NSE%UNI, NSE%U,NSE%OmegaUk,err)

! INTERPOLATION DE DIVGAMMA
      call VectInterpBkNIDivGamma(NSE%UNI, NSE%U, NSE%DivGammaUk, err)

      endif 
      
!----------------------------------------------------------------------!
!                       LA TEMPERATURE 

      if(getVarDOF(NSE%ED,'T',err)>0)then
         NSE%nbPhiT = getNbNI(NSE%TNI)
! LES COEFFICIENTS 
         call getElVarCoef(NSE%ED,'T',NSE%elNumbr,SOL,NSE%T,err)

! TRANSFORMATION DES INTERPOLANTS
         call evalBkNIGrad(NSE%TNI, NSE%Bk, err)
         call evalBkNIHes(NSE%TNI, NSE%Bk, err)
         call getNI(NSE%TNI, NSE%PhiT, err)
         call getBkNIGrad(NSE%TNI, NSE%BkGradPhiT, err)
         call getBKNIHes(NSE%TNI, NSE%BkHesPhiT, err)

! CAS TRANSITOIRE
         if(NSE%unsteady)then
            call getElVarCoef
     &      (
     &      NSE%ED,'T',NSE%elNumbr,dSOLdt,NSE%DTDT,err
     &      )


! INTERPOLATION DE LA DERIVEE 
            call InterpNI(NSE%TNI,NSE%dTdt,NSE%dTkdt,err)
         endif

! INTERPOLATION DE LA TEMPERATURE
         call InterpNI(NSE%TNI, NSE%T, NSE%Tk, err)

! INTERPOLATION DU GRADIENT DE TEMPERATURE
         call InterpBkNIGrad(NSE%TNI, NSE%T, NSE%GradTk, err)

! INTERPOLATION DU LAPLACIEN 
         call InterpBkNIDivGrad(NSE%TNI,NSE%T,NSE%DivGradTk,err)

      endif

!----------------------------------------------------------------------!
!                       LA PSEUDO-CONCENTRATION

      if(getVarDOF(NSE%ED,'F',err)>0)then
         NSE%nbPhiF = getNbNI(NSE%FNI)

! LES COEFFICIENTS
         call getElVarCoef(NSE%ED,'F',NSE%elNumbr,SOL,NSE%F,err)

         call 
     &   getElVarCoef(NSE%ED,'F',NSE%elNumbr,NSE%SOLSTAR,NSE%Fhat,err)

! TRANSFORMATION DES INTERPOLANTS
         call evalBkNIGrad(NSE%FNI, NSE%Bk, err)
         call evalBkNIHes(NSE%FNI, NSE%Bk, err)
         call getNI(NSE%FNI, NSE%PhiF, err)
         call getBkNIGrad(NSE%FNI, NSE%BkGradPhiF, err)
         
! TENSION SUPERFICIELLE AVEC DERIVEES NON RECONSTRUITES
         call getBKNIHes(NSE%FNI, NSE%BkHesPhiF, err)

! CAS TRANSITOIRE
         if(NSE%unsteady)then
            call getElVarCoef
     &      (
     &      NSE%ED,'F',NSE%elNumbr,dSOLdt,NSE%DFDT,err
     &      )
            
! INTERPOLATION DE LA DERIVEE 
            call InterpNI(NSE%FNI,NSE%dFdt,NSE%dFkdt,err)
         endif

! INTERPOLATION DE LA PSEUDO CONCENTRATION
         call InterpNI(NSE%FNI,NSE%F,NSE%Fk,err)
         call InterpNI(NSE%FNI,NSE%FHat,NSE%FHatk,err)

! INTERPOLATION DU GRADIENT DE LA PSEUDO CONCENTRATION
         if(NSE%isSurfTens)then
! LES COEFFICIENTS D'INTERPOLATION 
            do i = 1, elNbVert
               k = NSE%elVertInd(i)
               NSE%CapForceCoef(:,i) = NSE%CapForce(:,k)
            enddo 

! CALCUL DE LA FORCE CAPILLAIRE
            call InterpNI2(NSE%P1NI,NSE%CapForceCoef,NSE%CapForcek,err)
         endif

! INTERPOLATION DU GRADIENT DE LA PSEUDO CONCENTRATION
         call InterpBkNIGrad(NSE%FNI, NSE%F, NSE%GradFk, err)

! INTERPOLATION DU HESSIEN DE LA PSEUDO CONCENTRATION
         call InterpBkNIHes(NSE%FNI, NSE%F, NSE%HesFk, err)

! NORMALISATION DE F AFIN D'EVITER DES PROPRIETES NON-PHYSIQUE.
! E.G. : DENSITE ET/OU VISCOSITE NEGATIVE
!          call PseudoConcNormalize(NSE%nbQuad3D, NSE%Fk)
      endif

!----------------------------------------------------------------------!
!                        LA PRESSION
      if(getVarDOF(NSE%ED,'P',err)>0)then
         NSE%nbPhiP = getNbNI(NSE%PNI)
! LES COEFFICIENTS
         call getElVarCoef(NSE%ED,'P',NSE%elNumbr,SOL,NSE%P,err)
            
! TRANSFORMATION DES DERIVEES
         call evalBkNIGrad(NSE%PNI, NSE%Bk, err)
         call getNI(NSE%PNI, NSE%PhiP, err)
         call getBkNIGrad(NSE%PNI, NSE%BkGradPhiP, err)

! INTERPOLATION DU GRADIENT DE PRESSION
         call InterpBkNIGrad(NSE%PNI, NSE%P, NSE%GradPk, err)

      endif

!----------------------------------------------------------------------!
!                       LA VISCOELASTICITE
      if(getVarDOF(NSE%ED, 'T11', err)>0)then
            NSE%nbPhiTij = getNbNI(NSE%TijNI)

! LES COEFFICIENTS 
         i = 1
         j = NSE%nbPhiTij
         call getElVarCoef(
     &                     NSE%ED, 'T11', NSE%elNumbr, SOL,
     &                     NSE%Tij(1,1,i:j), err
     &                    )
         
         call getElVarCoef(
     &                     NSE%ED, 'T12', NSE%elNumbr, SOL,
     &                     NSE%Tij(1,2,i:j),err
     &                    )
         
         call getElVarCoef(
     &                     NSE%ED, 'T13', NSE%elNumbr, SOL,
     &                     NSE%Tij(1,3,i:j),err
     &                    )

         call getElVarCoef(
     &                     NSE%ED, 'T22', NSE%elNumbr, SOL, 
     &                     NSE%Tij(2,2,i:j),err
     &                    )

         call getElVarCoef(
     &                     NSE%ED, 'T23', NSE%elNumbr, SOL, 
     &                     NSE%Tij(2,3,i:j),err
     &                    )

         call getElVarCoef(
     &                     NSE%ED, 'T33', NSE%elNumbr, SOL,
     &                     NSE%Tij(3,3,i:j),err
     &                    )
! PAR SYMETRIE
         NSE%Tij(2,1,i:j) = NSE%Tij(1,2,i:j)
         NSE%Tij(3,1,i:j) = NSE%Tij(1,3,i:j)
         NSE%Tij(3,2,i:j) = NSE%Tij(2,3,i:j)

! TRANSFORMATION DES INTERPOLANTS
         call evalBkNIGrad(NSE%TijNI, NSE%Bk, err)
         call evalBkNIHes(NSE%TijNI, NSE%Bk, err)
         call getNI(NSE%TijNI, NSE%PhiTij, err)
         call getBkNIGrad(NSE%TijNI, NSE%BkGradPhiTij, err)
         call getBKNIHes(NSE%TijNI, NSE%BkHesPhiTij, err)

! CAS TRANSITOIRE
      if(NSE%unsteady)then
            i = 1
         j = NSE%nbPhiTij
         call getElVarCoef(
     &                     NSE%ED, 'T11', NSE%elNumbr, SOL,
     &                     NSE%dTijdt(1,1,i:j), err
     &                    )
         
         call getElVarCoef(
     &                     NSE%ED, 'T12', NSE%elNumbr, SOL,
     &                     NSE%dTijdt(1,2,i:j),err
     &                    )
         
         call getElVarCoef(
     &                     NSE%ED, 'T13', NSE%elNumbr, SOL,
     &                     NSE%dTijdt(1,3,i:j),err
     &                    )

         call getElVarCoef(
     &                     NSE%ED, 'T22', NSE%elNumbr, SOL, 
     &                     NSE%dTijdt(2,2,i:j),err
     &                    )

         call getElVarCoef(
     &                     NSE%ED, 'T23', NSE%elNumbr, SOL, 
     &                     NSE%dTijdt(2,3,i:j),err
     &                    )

         call getElVarCoef(
     &                     NSE%ED, 'T33', NSE%elNumbr, SOL,
     &                     NSE%dTijdt(3,3,i:j),err
     &                    )
! PAR SYMETRIE
         NSE%dTijdt(2,1,i:j) = NSE%dTijdt(1,2,i:j)
         NSE%dTijdt(3,1,i:j) = NSE%dTijdt(1,3,i:j)
         NSE%dTijdt(3,2,i:j) = NSE%dTijdt(2,3,i:j)

! INTERPOLATION DE LA DERIVEE 
          call TensInterpNI(NSE%UNI,NSE%dTijdt,NSE%dTijkdt,err)
      endif
      
! INTERPOLATION DE Tij EN TOUT POINT DE GAUSS
      call TensInterpNI(NSE%TijNI, NSE%Tij, NSE%Tijk, err)


! INTERPOLATION DE GRAD Tij EN TOUT POINT DE GAUSS
      call TensInterpBkNIGrad(NSE%TijNI,NSE%Tij,NSE%GradTijk,err)

      endif 

!----------------------------------------------------------------------!
!                       PRORIETES PHYSIQUES 

! FLUIDE 1
! EQUATION DU MOUVEMENT 
      call NSDensity(NSE%PD, NSE%nbQuad3D, 1, NSE%rhok1, err)
      call NSViscosity(NSE%PD,NSE%nbQuad3D,1,NSE%GammaUk,NSE%muk1,err)

!       NSE%dmuk1 = 0.0d0
      if(diff)then
         call NSDViscosity
     &   (
     &   NSE%PD, NSE%nbQuad3D, 1, NSE%UNI, 
     &   NSE%GammaUk, NSE%dmuk1, NSE%dU, err
     &   )
      endif

! EQUATION D'ENERGIE
      if(NSE%thermic)then
         call NSSpecificHeat(NSE%PD, NSE%nbQuad3D, 1, NSE%Cvk1, err)
         call NSThermalConductivity(NSE%PD,NSE%nbQuad3D,1,NSE%Ckk1,err)
      endif

! EQUATION VISCOELASTIQUE
      if(NSE%viscoelastic)then
         call NSVicosityElastic(NSE%PD, NSE%nbQuad3D, 1, NSE%etaVk1,err)
         call NSVicosityElastic
     &        (
     &        NSE%PD, NSE%nbPhiTij, 1, NSE%etaVDDL1, err
     &        )
         call NSRelaxationTime(NSE%PD, NSE%nbQuad3D,1,NSE%lambdaVk1,err)
         call NSRelaxationTime
     &        (
     &        NSE%PD, NSE%nbPhiTij, 1, NSE%lambdaVDDL1, err
     &        )
         call NSAdimParam(NSE%PD, NSE%nbQuad3D, 1, NSE%epsVk1, err)
         call NSAdimParam
     &        (
     &        NSE%PD, NSE%nbPhiTij, 1, NSE%epsVDDL1, err
     &        )

         call NSAdimParam(NSE%PD, NSE%nbQuad3D, 1, NSE%alphaVk1, err)
         call NSAdimParamMobility
     &        (
     &        NSE%PD, NSE%nbPhiTij, 1, NSE%alphaVDDL1, err
     &        )
         do i = 1, NSE%elNbFace  
          call NSRelaxationTime
     &        (
     &         NSE%PD, NSE%nbQuad2D, 1, 
     &         NSE%lambdaVk1_2D(i,1:NSE%nbQuad2D), err
     &        )
         enddo

      endif

! FLUIDE 2
      if(NSE%multiPhase) then
         call NSDensity(NSE%PD, NSE%nbQuad3D, 2, NSE%rhok2, err)
         call NSViscosity
     &   (
     &   NSE%PD,NSE%nbQuad3D,2,NSE%GammaUk,NSE%muk2,err
     &   )

! PRISE EN COMPTE DE LA PSEUDO-CONCENTRATION
         call 
     &   NSPseudoConcMerge(NSE%nbQuad3D,NSE%FHatk,NSE%rhok1,NSE%rhok2)
         call 
     &   NSPseudoConcMerge(NSE%nbQuad3D,NSE%FHatk,NSE%muk1,NSE%muk2)

!          NSE%dmuk2 = 0.0d0
         if(diff)then
            call NSDViscosity
     &      (
     &      NSE%PD, NSE%nbQuad3D, 2, NSE%UNI, 
     &      NSE%GammaUk, NSE%dmuk2, NSE%dU, err
     &      )

! PRISE EN COMPTE DE LA PSEUDO-CONCENTRATION
            do n = 1, 3*NSE%nbPhiU
               call NSPseudoConcMerge
     &         (
     &         NSE%nbQuad3D,NSE%FHatk,NSE%dmuk1(n,:),NSE%dmuk2(n,:)
     &         )
            enddo
         endif

! EQUATION D'ENERGIE
         if(NSE%thermic)then
            call NSSpecificHeat(NSE%PD, NSE%nbQuad3D, 2, NSE%Cvk2, err)
            call NSThermalConductivity
     &      (
     &      NSE%PD, NSE%nbQuad3D, 2, NSE%Ckk2, err
     &      )

! PRISE EN COMPTE DE LA PSEUDO-CONCENTRATION
            call 
     &      NSPseudoConcMerge(NSE%nbQuad3D,NSE%FHatk,NSE%Cvk1,NSE%Cvk2)
            call 
     &      NSPseudoConcMerge(NSE%nbQuad3D,NSE%FHatk,NSE%Ckk1,NSE%Ckk2)
         endif

! EQUATION VISCOELASTIQUE
         if(NSE%viscoelastic)then
            call NSVicosityElastic
     &           (
     &           NSE%PD, NSE%nbQuad3D, 2, NSE%etaVk2, err
     &           )
            call NSVicosityElastic
     &        (
     &        NSE%PD, NSE%nbPhiTij, 2, NSE%etaVDDL2, err
     &        )
            call NSRelaxationTime
     &           (
     &           NSE%PD, NSE%nbQuad3D, 2, NSE%lambdaVk2, err
     &           )
            call NSRelaxationTime
     &        (
     &        NSE%PD, NSE%nbPhiTij, 2, NSE%lambdaVDDL2, err
     &        )
            call NSAdimParam
     &           (
     &           NSE%PD, NSE%nbQuad3D, 2, NSE%epsVk2, err
     &           )
            call NSAdimParam
     &        (
     &        NSE%PD, NSE%nbPhiTij, 2, NSE%epsVDDL2, err
     &        )
            call NSRelaxationTime
     &             (
     &              NSE%PD, NSE%nbQuad2D, 2, NSE%lambdaVk2_2D, err
     &             )
            call NSAdimParam(NSE%PD, NSE%nbQuad3D, 1, NSE%alphaVk2, err)
            call NSAdimParamMobility
     &        (
     &        NSE%PD, NSE%nbPhiTij, 1, NSE%alphaVDDL2, err
     &        )
! PRISE EN COMPTE DE LA PSEUDO-CONCENTRATION
            call NSPseudoConcMerge
     &           (
     &           NSE%nbQuad3D, NSE%FHatk, NSE%etaVk1, NSE%etaVk2
     &           )
            call NSPseudoConcMerge
     &           (
     &           NSE%nbPhiTij, NSE%Fhat, NSE%etaVDDL1, NSE%etaVDDL2
     &           )
            call NSPseudoConcMerge
     &           (
     &           NSE%nbQuad3D, NSE%FHatk, NSE%lambdaVk1, NSE%lambdaVk2
     &           )
            call NSPseudoConcMerge
     &           (
     &           NSE%nbPhiTij, NSE%Fhat, NSE%lambdaVDDL1,NSE%lambdaVDDL2
     &           )
            call NSPseudoConcMerge
     &           (
     &           NSE%nbQuad3D, NSE%FHatk, NSE%epsVk1, NSE%epsVk2
     &           ) 
            call NSPseudoConcMerge
     &           (
     &           NSE%nbPhiTij, NSE%Fhat, NSE%epsVDDL1, NSE%epsVDDL2
     &           )
            call NSPseudoConcMerge
     &           (
     &           NSE%nbQuad3D, NSE%FHatk, NSE%alphaVk1, NSE%alphaVk2
     &           ) 
            call NSPseudoConcMerge
     &           (
     &           NSE%nbPhiTij, NSE%Fhat, NSE%alphaVDDL1, NSE%alphaVDDL2
     &           )

            do i = 1, NSE%elNbFace  
              do j = 1, NSE%elNbFaceVert
!   ON CHERCHE LES COORDONNEES DES SOMMETS DE LA FACE
                k = FaceNod(j,i)
                FaceVertCoord(1:3,j) = elCoord(1:3,k)
              enddo
              call coord2DCoord3D
     &            (
     &            NSE%Quad2D, NSE%nbQuad2D, FaceVertCoord, NSE%elVert, 
     &            NSE%dbuf(1:3,1:NSE%nbQuad2D), err
     &            )
              call evalNI
     &            (
     &             NSE%FNI2D, NSE%DBUF(1:3,1:NSE%nbQuad2D), 
     &             NSE%nbQuad2D, err
     &            )
              call InterpNI(NSE%FNI2D,NSE%FHat,NSE%FHatk,err)

              call NSPseudoConcMerge
     &           (
     &           NSE%nbQuad2D, NSE%FHatk, 
     &           NSE%lambdaVk1_2D(i,1:NSE%nbQuad2D), NSE%lambdaVk2_2D
     &           )

            enddo
! ON RETABLIT CE QU'IL AVAIT DANS FHatk
            call InterpNI(NSE%FNI,NSE%FHat,NSE%FHatk,err)

         endif
      endif

! SIMULATION DES GRANDES ECHELLES (L.E.S)
      if(NSE%LES)then
! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
         do i = 1, NSE%nbPhiCD
            j = NSE%elVertInd(i)
            NSE%CD(i) = NSE%CD0(j)
         enddo
         call InterpNI(NSE%CDNI,NSE%CD, NSE%CDk,err)

! CALCUL DE LA VISCOTITE TURBULENTE ET DE SA DERIVEE
         call NSEddyViscosity
     &   (
     &   NSE%EddyType, NSE%nbQuad3D, NSE%CDk, NSE%delta, NSE%GammaUk, 
     &   NSE%OmegaUk, NSE%nuTurbk, err
     &   )
         
         if(diff)then
            call NSDEddyViscosity
     &      (
     &      NSE%EddyType, NSE%nbQuad3D, NSE%CDk, NSE%delta, 
     &      NSE%UNI, NSE%GammaUk, NSE%OmegaUk, 
     &      NSE%dnuTurbk, NSE%dU, err
     &      )
         endif
         
! CALCUL DE LA DIFFUSIVITE THERMIQUE TURBULENTE ET DE SA DERIVEE
         if(NSE%thermic)then
            call NSEddyThermalDiffusivity
     &      (
     &      NSE%nuTurbk, NSE%Prt, NSE%aTurbk, err
     &      )
  
            if(diff)then
               call NSDEddyThermalDiffusivity
     &         (NSE%dnuTurbk,NSE%Prt,NSE%daTurbk,err)
            endif
         endif
         
      endif   
      
!----------------------------------------------------------------------
! APPLICATION DES COEFFICIENTS ADIMENSIONNELS
      do k = 1, NSE%nbQuad3D
! EQUATIONS DU MOUVEMENT
         NSE%ArhoMassU(k) = NSE%AdimCoeff(1)*NSE%rhok1(k)
         NSE%ArhoConvU(k) = NSE%AdimCoeff(2)*NSE%rhok1(k)
         
         if(NSE%LES)then
            NSE%AmuDiffU(k) = NSE%AdimCoeff(3)*NSE%muk1(k) + 
     &                     NSE%AdimCoeff(4)*NSE%rhok1(k)*NSE%nuTurbk(k)
            if(diff)then
               NSE%AdmuDiffU(:,k) = NSE%AdimCoeff(3)*NSE%dmuk1(:,k) + 
     &         NSE%AdimCoeff(4)*NSE%rhok1(k)*NSE%dnuTurbk(:,k)
            endif
         else
            NSE%AmuDiffU(k) = NSE%AdimCoeff(3)*NSE%muk1(k)
            NSE%AdmuDiffU(:,k) = NSE%AdimCoeff(3)*NSE%dmuk1(:,k)
         endif
   
! EQUATION D'ENERGIE
         if(NSE%thermic)then
            NSE%ArhoCvMassT(k)=NSE%AdimCoeff(6)*NSE%rhok1(k)*NSE%Cvk1(k)
            NSE%ArhoCvConvT(k)=NSE%AdimCoeff(7)*NSE%rhok1(k)*NSE%Cvk1(k)
            if(NSE%LES) then 
               NSE%ACkDiffT(k) = NSE%AdimCoeff(8)*NSE%Ckk1(k) + 
     &         NSE%AdimCoeff(9)*NSE%rhok1(k)*NSE%Cvk1(k)*NSE%aTurbk(k)
               if(diff)then
                  NSE%AdCkDiffT(:,k) = NSE%AdimCoeff(9)*NSE%rhok1(k)*
     &                                 NSE%Cvk1(k)*NSE%daTurbk(:,k)
               endif
            else
               NSE%ACkDiffT(k) = NSE%AdimCoeff(5)*NSE%Ckk1(k)
               NSE%AdCkDiffT(:,k) = 0.0d0
            endif
         endif      
      
         if(NSE%isGravity) 
     &      NSE%AGravity(k) = NSE%AdimCoeff(10)*NSE%rhok1(k)
         
         if(NSE%isCentrifugal) 
     &      NSE%ACentrifugal(k) = NSE%AdimCoeff(11)*NSE%rhok1(k)
      
         if(NSE%isCoriolis) 
     &      NSE%ACoriolis(k) = NSE%AdimCoeff(12)*NSE%rhok1(k)
         
         if(NSE%isSurfTens .and. NSE%multiPhase) 
     &      NSE%ASurfTens(k) = NSE%AdimCoeff(13)
      
         if(NSE%isViscDiss .and. NSE%thermic)then
            NSE%AViscDiss(k) = NSE%AdimCoeff(14)*NSE%muk1(k)
            NSE%AdViscDiss(:,k) = NSE%AdimCoeff(14)*NSE%dmuk1(:,k)
         endif
      enddo
      
!----------------------------------------------------------------------!
! LE TERME DE FORCE 

! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
      call coord2CoordK
     &  ( 
     &  NSE%Quad3D, NSE%nbQuad3D, NSE%elVert, NSE%Quad3DK, err
     &  )

! ELAVUATION DE LA FORCE EN TOUT POINT DE GAUSS
      NSE%Forcek(1:3,1:NSE%nbQuad3D)      = 0.0d0
      NSE%DForcek(1:3,1:3,1:NSE%nbQuad3D) = 0.0d0

      Omega       = AngularVelocity(time)

      do k = 1, NSE%nbQuad3D
! LA FORCE GRAVITATIONNELLE + LA FORCE DEFINIE PAR L'UTILISATEUR + FORCES INERTIELLES + FORCE CAPILLAIRE   
         NSE%Forcek(:,k) = 
     &   UsrDefForce(NSE%Quad3DK(:,k), time, idum)

         if(NSE%isGravity) 
     &   NSE%Forcek(:,k) = NSE%Forcek(:,k) +
     &   NSE%AGravity(k)*Gravity(time)
         if(NSE%isCentrifugal) 
     &   NSE%Forcek(:,k) = NSE%Forcek(:,k) -
     &   NSE%ACentrifugal(k)*Centrifugal(Omega,NSE%Quad3DK(:,k)) 
     
         if(NSE%isSurfTens .and. NSE%multiPhase)
     &   NSE%Forcek(:,k) = NSE%Forcek(:,k) + 
     &   NSE%ASurfTens(k)*NSE%CapForcek(:,k)
      enddo
      
!----------------------------------------------------------------------!

! REMISE A ZERO DE LA MATRICE ET DU MEMBRE DE DROITE ELEMENTAIRE  
      do i = 1, ELDOF
         call DZEROS(ELDOF, NSE%elMat(1:ELDOF,i))
      enddo
      call DZEROS(ELDOF, NSE%elRHS)

      err = OK()
      return
      end subroutine NSEAssemblySetup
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
      subroutine  Stokes
     &   (
     &   NSE, time, dt, SOL, buildmat, diff, err
     &   )
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)                :: NSE
      double precision, intent(in)                :: time  
      double precision, intent(in)                :: dt
      double precision,dimension(:),intent(inout) :: SOL
      logical, intent(in)                         :: buildMat
      logical, intent(in)                         :: diff
      integer, intent(out)                        :: err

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
      rhoAvr = WeightAverage(NSE%ArhoConvU, NSE%nbQuad3D, NSE%Weight3D)
      muAvr  = WeightAverage(NSE%AmuDiffU, NSE%nbQuad3D, NSE%Weight3D)
      nuStab = muAvr/rhoAvr
! EQUATION D'ENERGIE
      if(NSE%thermic)then
         CkAvr = WeightAverage(NSE%ACkDiffT, NSE%nbQuad3D,NSE%Weight3D)
         rhoCvAvr=
     &   WeightAverage(NSE%ArhoCvConvT, NSE%nbQuad3D, NSE%Weight3D)
         alphaStab = CkAvr/(rhoCvAvr)
      endif 
! EQUATION DE TRANSPORT
      betaStab  = 0.0d0

! CONSTRUCTION DE LA MATRICE ELEMENTAIRE DU PROBLEME DE Stokes 
! LE TERME DE PRESSION ET DE CONTINUITE
      call PressCont
     &  (
     &  NSE%RW, NSE%ED, NSE%AdimCoeff(5), NSE%U, NSE%PhiU, 
     &  NSE%BkGradPhiU, NSE%nbPhiU, NSE%P, NSE%PhiP, NSE%nbPhiP,  
     &  NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, diff, 
     &  NSE%elMat, NSE%elRHS, err
     &  )

! LE TERME VISQUEUX
      call Viscous
     &  (
     &  NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU,  
     &  NSE%Uk, NSE%GradUk, NSE%GammaUk, NSE%AmuDiffU, NSE%AdmuDiffU,  
     &  NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat,  
     &  diff, NSE%elMat,NSE%elRHS, err
     &  )

! LE TERME VISQUEUX VISCOELASTIQUE
      if(NSE%viscoelastic)then
         call ViscousViscoelasticAlpha
     &     (
     &  NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU,  
     &  NSE%Uk, NSE%GradUk, NSE%GammaUk, NSE%AmuDiffU, NSE%AdmuDiffU,  
     &  NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%etaVk1, buildmat,  
     &  diff, NSE%elMat,NSE%elRHS, err
     &     )
         call ViscousViscoelastic
     &     (
     &  NSE%RW, NSE%ED, NSE%TijNI, NSE%Tij, NSE%nbPhiTij, NSE%PhiTij,  
     &  NSE%U, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU, NSE%Uk, NSE%GradUk, 
     &  NSE%GammaUk, NSE%AmuDiffU, NSE%AdmuDiffU,NSE%nbQuad3D, 
     &  NSE%Weight3D, NSE%absJac3D, NSE%etaVk1, buildmat, diff, 
     &  NSE%elMat, NSE%elRHS, 
     &  err
     &     )
      endif

! LE TERME DE FORCE
! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
      call Force
     &  (
     &  NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%Forcek, NSE%DForcek, 
     &  NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, 
     &  diff, NSE%elMat, NSE%elRHS, err
     &  )


! LA FORCE DE CORIOLIS
      if(NSE%isCoriolis)then
         Omega = AngularVelocity(time)
         call Coriolis
     &   (
     &   NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%nbPhiU, Omega, 
     &   NSE%ACoriolis, NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D,
     &   buildmat, diff, NSE%elMat, NSE%elRHS, err
     &   )
      endif

! LE TERME TRANSITOIRE
      if(NSE%unsteady) then
         call MassU
     &   (
     &   NSE%RW, NSE%ED, NSE%dUdt, NSE%PhiU, NSE%nbPhiU, dt, 
     &   NSE%ArhoMassU, NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D,  
     &   buildmat, diff, NSE%elMat, NSE%elRHS, err
     &   )
      endif

! STABILISATION DES EQUATIONS DU PROBLEME DE Stokes
      if(NSE%UStabilize)then
! TERME DE CONTINUITE (CONTRAINTE)
! GradDiv
         call GradDivStab
     &   (
     &   NSE%RW, NSE%ED, NSE%AdimCoeff(5), NSE%U, NSE%BkGradPhiU, 
     &   NSE%nbPhiU,  NSE%Uk, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &   NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%elMat, NSE%elRHS, 
     &   err
     &   )

! TERME DE PRESSION
! PSPG
         call PSPGPress
     &   (
     &   NSE%RW, NSE%ED, NSE%AdimCoeff(5), NSE%P, NSE%BkGradPhiP, 
     &   NSE%nbPhiP, NSE%Uk, nuStab, NSE%nbQuad3D, NSE%Weight3D,  
     &   NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%elMat, NSE%elRHS, 
     &   err
     &   )
! TERME VISQUEUX
! PSPG
         call PSPGViscous
     &   (
     &   NSE%RW, NSE%ED, NSE%U, NSE%BkHesPhiU, NSE%nbPhiU, 
     &   NSE%BkGradPhiP, NSE%nbPhiP, NSE%Uk, NSE%AmuDiffU, nuStab,  
     &   NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, 
     &   diff, NSE%elMat, NSE%elRHS, err
     &   )

! TERME DE FORCE
! PSPG
         call PSPGForce
     &   (
     &   NSE%RW, NSE%ED, NSE%BkGradPhiP, NSE%nbPhiP, NSE%Forcek, 
     &   NSE%DForcek, NSE%Uk, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &   NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%elMat, NSE%elRHS, 
     &   err
     &   )

! TERME TRANSITOIRE
         if(NSE%unsteady)then
! PSPG      
            call PSPGMassU
     &      (
     &      NSE%RW, NSE%ED, NSE%dUdt, NSE%PhiU, NSE%nbPhiU, 
     &      NSE%BkGradPhiP, NSE%nbPhiP, NSE%Uk, NSE%ArhoMassU, nuStab, 
     &      NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, 
     &      buildmat, diff, dt, NSE%elMat, NSE%elRHS, err
     &      )
         endif

! TERMES SUPPLEMENTAIRE POUR GALERKIN LEAST SQUARE ET DOUGLES-WANG
         if(trim(NSE%UStabType)=='GLS'.or.trim(NSE%UStabType)=='DW')then
! TERME DE PRESSION
! GLSDW
            call GLSDWPress
     &      (
     &      NSE%RW, NSE%ED, NSE%AdimCoeff(5), NSE%BkHesPhiU, NSE%nbPhiU, 
     &      NSE%P, NSE%BkGradPhiP, NSE%nbPhiP, NSE%Uk, nuStab, 
     &      NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, 
     &      buildmat, diff, NSE%elMat, NSE%elRHS, NSE%UStabType, err
     &      )
! TERME VISQUEUX
! GLSDW
            call GLSDWViscous
     &      (
     &      NSE%RW, NSE%ED, NSE%U, NSE%BkHesPhiU, NSE%nbPhiU, NSE%Uk, 
     &      NSE%AmuDiffU, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, NSE%elDim, buildmat, diff, 
     &      NSE%UStabType, NSE%elMat, NSE%elRHS, err
     &      )
! TERME DE FORCE
! GLSDW
            call GLSDWForce
     &      (
     &      NSE%RW, NSE%ED, NSE%BkHesPhiU, NSE%nbPhiU, NSE%Forcek, 
     &      NSE%DForcek, NSE%Uk, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%UStabType, 
     &      NSE% elMat, NSE%elRHS, err
     &      )

! TERME DE MASSE
! GLSDW
            if(NSE%unsteady)then
               call GLSDWMassU
     &         (
     &         NSE%RW, NSE%ED, NSE%dUdt, NSE%PhiU, NSE%BkHesPhiU, 
     &         NSE%nbPhiU, NSE%Uk, NSE%ArhoMassU, nuStab, NSE%nbQuad3D, 
     &         NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, 
     &         diff, dt, NSE%UstabType, NSE%elMat, NSE%elRHS, 
     &         err
     &         )
            endif 
         endif
      endif 

! L'EQUATION D'ENERGIE 
      if(NSE%thermic) then
! TERME DE CONVECTION
         call ConvectionT
     &   (
     &   NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%Uk, NSE%T, NSE%PhiT, 
     &   NSE%BkGradPhiT, NSE%nbPhiT, NSE%GradTk, NSE%ArhoCvConvT, 
     &   NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, 
     &   diff, NSE%elMat, NSE%elRHS, err
     &   )
! TERME DE DIFFUSION
         call DiffusionT
     &   (
     &   NSE%RW, NSE%ED, NSE%nbPhiU, NSE%T, NSE%BkGradPhiT, NSE%nbPhiT, 
     &   NSE%GradTk, NSE%ACkDiffT, NSE%AdCkDiffT, NSE%nbQuad3D, 
     &   NSE%Weight3D, NSE%absJac3D, buildmat, diff, NSE%elMat, 
     &   NSE%elRHS, err
     &   )
! TERME DE DISSIPATION VISQUEUSE
         if(NSE%isViscDiss)then
            call ViscousDissipation
     &      (
     &      NSE%RW, NSE%ED, NSE%BkGradPhiU, NSE%nbPhiU, NSE%PhiT, 
     &      NSE%nbPhiT, NSE%GammaUk, NSE%AViscDiss, NSE%AdViscDiss, 
     &      NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, diff, 
     &      NSE%dU, NSE%elMat, NSE%elRHS, err
     &      )
         endif

         if(NSE%unsteady)then 
! TERME DE MASSE
            call MassT
     &      (
     &      NSE%RW, NSE%ED, NSE%dTdt, NSE%PhiT, NSE%nbPhiT, 
     &      NSE%ArhoCvMassT, dt, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, buildmat, diff, NSE%elMat, NSE%elRHS, err
     &      )
         endif 

! STABILISATION DE L'EQUATION D'ENERGIE 
         if(NSE%TStabilize)then
! STABILISATION DU TERME DE CONVECTION
            call SUPGConvectionT
     &      (
     &      NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%T, NSE%BkGradPhiT, 
     &      NSE%nbPhiT, NSE%Uk, NSE%GradTk, NSE%ArhoCvMassT, 
     &      alphaStab, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%dU, 
     &      NSE%elMat, NSE%elRHS, NSE%UNI, err
     &      )
! STABILISATION DU TERME DE DUFFISION
            call SUPGDiffusionT
     &      (
     &      NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%T, NSE%BkGradPhiT, 
     &      NSE%BkHesPhiT, NSE%nbPhiT, NSE%Uk, NSE%DivGradTk,  
     &      NSE%ACkDiffT, alphaStab, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%dU, 
     &      NSE%elMat, NSE%elRHS, err
     &      )

! STABILISATION DU TERME DE DISSIPATION 
            if(NSE%isViscDiss)then
               call SUPGViscousDissipation
     &         (
     &         NSE%RW, NSE%ED, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU,  
     &         NSE%T, NSE%BkGradPhiT, NSE%nbPhiT, NSE%Uk, NSE%GammaUk, 
     &         NSE%AViscDiss, alphaStab, NSE%nbQuad3D, NSE%Weight3D, 
     &         NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%dU, 
     &         NSE%elMat, NSE%elRHS, err
     &         )
            endif

            if(NSE%unsteady)then
! STABILISATION DU TERME DE MASSE
               call SUPGMassT
     &         (
     &         NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%dTdt, NSE%PhiT, 
     &         NSE%BkGradPhiT, NSE%nbPhiT, NSE%Uk, NSE%dTkdt, 
     &         NSE%ArhoCvMassT, alphaStab, dt, NSE%nbQuad3D, 
     &         NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, 
     &         diff, NSE%dU, NSE%elMat, NSE%elRHS, err
     &         )
            endif 
         endif
      endif

! L'EQUATION DE TRANSPORT 
      if(NSE%multiPhase) then
         if(.not. NSE%TrDG)then 
            call TransportF
     &      (
     &      NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%Uk, NSE%F,  
     &      NSE%PhiF, NSE%BkGradPhiF, NSE%nbPhiF, NSE%GradFk, 
     &      NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, diff, 
     &      NSE%elMat, NSE%elRHS, err
     &      )

            if(NSE%unsteady) then
                  call MassF
     &            (
     &            NSE%RW, NSE%ED, NSE%dFdt, NSE%PhiF, NSE%nbPhiF, dt, 
     &            NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, 
     &            diff, NSE%elMat, NSE%elRHS, err
     &            )
            endif
         endif
         
! STABILISATION DE L'EQUATION DE TRANSPORT
         if(NSE%FStabilize)then
            call SUPGTransportF
     &      (
     &      NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%F, NSE%BkGradPhiF, 
     &      NSE%nbPhiF, NSE%Uk, NSE%GradFk, NSE%nbQuad3D, 
     &      NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, 
     &      diff, NSE%dU, NSE%elMat, NSE%elRHS, NSE%UNI, err
     &      )

            if(NSE%unsteady)then
               call SUPGMassF
     &         (
     &         NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%dFdt, NSE%PhiF, 
     &         NSE%BkGradPhiF, NSE%nbPhiF, NSE%Uk, NSE%dFkdt, 
     &         dt, NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D,  
     &         NSE%elDim,buildmat, diff, NSE%dU, NSE%elMat, 
     &         NSE%elRHS, err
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
      subroutine NavierStokes(NSE, time, dt, buildmat, diff, err)
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)              :: NSE
      double precision, intent(in)              :: time
      double precision, intent(in)              :: dt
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
      rhoAvr = WeightAverage(NSE%ArhoConvU, NSE%nbQuad3D, NSE%Weight3D)
      muAvr  = WeightAverage(NSE%AmuDiffU, NSE%nbQuad3D, NSE%Weight3D)
      nuStab    = muAvr/rhoAvr
! EQUATION D'ENERGIE
      if(NSE%thermic)then
         CkAvr = WeightAverage(NSE%ACkDiffT, NSE%nbQuad3D,NSE%Weight3D)
         rhoCvAvr=
     &   WeightAverage(NSE%ArhoCvConvT, NSE%nbQuad3D, NSE%Weight3D)
         alphaStab = CkAvr/(rhoCvAvr)
      endif 
! EQUATION DE TRANSPORT
      betaStab  = 0.0d0

! CONSTRUCTION DE LA MATRICE ELEMENTAIRE DU PROBLEME DE NAVIER-Stokes
! LE TERME DE PRESSION ET DE CONTINUITE
      call PressCont
     &  (
     &  NSE%RW, NSE%ED, NSE%AdimCoeff(5), NSE%U, NSE%PhiU,  
     &  NSE%BkGradPhiU, NSE%nbPhiU, NSE%P, NSE%PhiP, NSE%nbPhiP, 
     &  NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, diff, 
     &  NSE%elMat, NSE%elRHS, err
     &  )

! LE TERME DE CONVECTION 
      call ConvectionU
     &  (
     &  NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU, 
     &  NSE%Uk, NSE%GradUk, NSE%ArhoConvU, NSE%nbQuad3D, NSE%Weight3D, 
     &  NSE%absJac3D, buildmat, diff, NSE%elMat, NSE%elRHS, err
     &  )

! LE TERME VISQUEUX
      call Viscous
     &  (
     &  NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU, 
     &  NSE%Uk, NSE%GradUk, NSE%GammaUk, NSE%AmuDiffU, NSE%AdmuDiffU, 
     &  NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, 
     &  diff, NSE%elMat, NSE%elRHS, err
     &  )

! LE TERME DE FORCE
! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
      call Force
     &  (
     &  NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%Forcek, NSE%DForcek, 
     &  NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, 
     &  diff, NSE%elMat, NSE%elRHS, err
     &  )

! LA FORCE DE CORIOLIS
      if(NSE%isCoriolis)then
         Omega = AngularVelocity(time)
         call Coriolis
     &   (
     &   NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%nbPhiU, Omega, 
     &   NSE%ACoriolis, NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D,  
     &   buildmat, diff, NSE%elMat, NSE%elRHS, err
     &   )
      endif

! LE TERME TRANSITOIRE
      if(NSE%unsteady) then
         call MassU
     &   (
     &   NSE%RW, NSE%ED, NSE%dUdt, NSE%PhiU, NSE%nbPhiU, dt, 
     &   NSE%ArhoMassU, NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, 
     &   buildmat, diff, NSE%elMat, NSE%elRHS, err
     &   )
      endif


! STABILISATION DES EQUATIONS DU PROBLEME DE Stokes
      if(NSE%UStabilize)then
! TERME DE CONTINUITE (CONTRAINTE)
! GradDiv
         call GradDivStab
     &   (
     &   NSE%RW, NSE%ED, NSE%AdimCoeff(5), NSE%U, NSE%BkGradPhiU, 
     &   NSE%nbPhiU, NSE%Uk, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &   NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%elMat, NSE%elRHS, 
     &   err
     &   )

! LE TERME DE PRESSION 
! SUPG
      call SUPGPress
     &  (
     &  NSE%RW, NSE%ED, NSE%AdimCoeff(5), NSE%PhiU, NSE%BkGradPhiU, 
     &  NSE%nbPhiU, NSE%P, NSE%BkGradPhiP, NSE%nbPhiP, NSE%Uk, 
     &  NSE% GradPk, nuStab, NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, 
     &  NSE%elDim, buildmat, diff, NSE%elMat, NSE%elRHS, err
     &  )

! LE TERME DE CONVECTION
! SUPG
      call SUPGConvectionU
     &  (
     &  NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU,  
     &  NSE%Uk, NSE%GradUk, NSE%ArhoConvU, nuStab, NSE%nbQuad3D, 
     &  NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, diff, 
     &  NSE%dU, NSE%elMat, NSE%elRHS, NSE%UNI, err
     &  )

! LE TERME VISQUEUX
! SUPG
      call SUPGViscous
     &  (
     &  NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%BkGradPhiU, NSE%BkHesPhiU, 
     &  NSE%nbPhiU, NSE%Uk, NSE%DivGammaUk, NSE%AmuDiffU, nuStab, 
     &  NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, 
     &  buildmat, diff, NSE%elMat, NSE%elRHS, err
     &  )

! LE TERME DE FORCE
! SUPG
      call SUPGForce
     &  (
     &  NSE%RW, NSE%ED, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU, 
     &  NSE%Forcek, NSE%DForcek, NSE%Uk, nuStab, NSE%nbQuad3D, 
     &  NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, diff, 
     &  NSE%elMat, NSE%elRHS, err
     &  )

! LE TERME TRANSITOIRE
! SUPG
      if(NSE%unsteady) then
         call SUPGMassU
     &   (
     &   NSE%RW, NSE%ED, NSE%U, NSE%dUdt, NSE%PhiU, NSE%BkGradPhiU,  
     &   NSE%nbPhiU, NSE%Uk, NSE%dUkdt, NSE%ArhoMassU, nuStab, 
     &   NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, 
     &   diff, dt, NSE%elMat, NSE%elRHS, err
     &   )
      endif

! TERME DE PRESSION
! PSPG
         call PSPGPress
     &   (
     &   NSE%RW, NSE%ED, NSE%AdimCoeff(5), NSE%P, NSE%BkGradPhiP, 
     &   NSE%nbPhiP, NSE%Uk, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &   NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%elMat, NSE%elRHS, 
     &   err
     &   )
! TERME DE CONVECTION
! PSPG
         call PSPGConvectionU
     &   (
     &   NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU, 
     &   NSE%BkGradPhiP, NSE%nbPhiP, NSE%Uk, NSE%GradUk, NSE%ArhoConvU, 
     &   nuStab, NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, 
     &   buildmat, diff, NSE%dU, NSE%elMat, NSE%elRHS, NSE%UNI, err
     &   )

! TERME VISQUEUX
! PSPG
         call PSPGViscous
     &   (
     &   NSE%RW, NSE%ED, NSE%U, NSE%BkHesPhiU, NSE%nbPhiU, 
     &   NSE%BkGradPhiP, NSE%nbPhiP, NSE%Uk, NSE%AmuDiffU, nuStab, 
     &   NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, 
     &   diff, NSE%elMat, NSE%elRHS, err
     &   )

! TERME DE FORCE
! PSPG
         call PSPGForce
     &   (
     &   NSE%RW, NSE%ED, NSE%BkGradPhiP, NSE%nbPhiP, NSE%Forcek, 
     &   NSE%DForcek, NSE%Uk, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &   NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%elMat, NSE%elRHS, 
     &   err
     &   )

! TERME TRANSITOIRE
         if(NSE%unsteady)then
! PSPG      
            call PSPGMassU
     &      (
     &      NSE%RW, NSE%ED, NSE%dUdt, NSE%PhiU, NSE%nbPhiU, 
     &      NSE%BkGradPhiP, NSE%nbPhiP, NSE%Uk, NSE%ArhoMassU, nuStab, 
     &      NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, 
     &      buildmat, diff, dt, NSE%elMat, NSE%elRHS, err
     &      )
         endif

! TERMES SUPPLEMENTAIRE POUR GALERKIN LEAST SQUARE ET DOUGLES-WANG
         if(trim(NSE%UStabType)=='GLS'.or.trim(NSE%UStabType)=='DW')then
! TERME DE PRESSION
! GLSDW
            call GLSDWPress
     &      (
     &      NSE%RW, NSE%ED, NSE%AdimCoeff(5), NSE%BkHesPhiU, NSE%nbPhiU, 
     &      NSE%P, NSE%BkGradPhiP, NSE%nbPhiP, NSE%Uk, nuStab, 
     &      NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, 
     &      buildmat, diff, NSE%elMat, NSE%elRHS, NSE%UStabType, err
     &      )
! TERME CONVECTION
! GLSDW
            call GLSDWConvectionU
     &      (
     &      NSE%RW, NSE%ED, NSE%U, NSE%PhiU, NSE%BkGradPhiU, 
     &      NSE%BkHesPhiU, NSE%nbPhiU, NSE%Uk, NSE%GradUk, 
     &      NSE%ArhoConvU, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%UstabType, 
     &      NSE%elMat, NSE%elRHS, err
     &      )
! TERME VISQUEUX
! GLSDW
            call GLSDWViscous
     &      (
     &      NSE%RW, NSE%ED, NSE%U, NSE%BkHesPhiU, NSE%nbPhiU, NSE%Uk, 
     &      NSE%AmuDiffU, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, NSE%elDim, buildmat, diff, 
     &      NSE%UStabType, NSE%elMat, NSE%elRHS, err
     &      )
! TERME DE FORCE
! GLSDW
            call GLSDWForce
     &      (
     &      NSE%RW, NSE%ED, NSE%BkHesPhiU, NSE%nbPhiU, NSE%Forcek, 
     &      NSE%DForcek, NSE%Uk, nuStab, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%UStabType, 
     &      NSE%elMat, NSE%elRHS, err
     &      )

! TERME DE MASSE
! GLSDW
            if(NSE%unsteady)then
               call GLSDWMassU
     &         (
     &         NSE%RW, NSE%ED, NSE%dUdt, NSE%PhiU, NSE%BkHesPhiU, 
     &         NSE%nbPhiU, NSE%Uk, NSE%ArhoMassU, nuStab, NSE%nbQuad3D, 
     &         NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, 
     &         diff, dt, NSE%UstabType, NSE%elMat, NSE%elRHS, 
     &         err
     &         )
            endif 
         endif
      endif 

! L'EQUATION D'ENERGIE 
      if(NSE%thermic) then
! TERME DE CONVECTION
         call ConvectionT
     &   (
     &   NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%Uk, NSE%T, NSE%PhiT, 
     &   NSE%BkGradPhiT, NSE%nbPhiT, NSE%GradTk, NSE%ArhoCvConvT, 
     &   NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, 
     &   diff, NSE%elMat, NSE%elRHS, err
     &   )
! TERME DE DIFFUSION
         call DiffusionT
     &   (
     &   NSE%RW, NSE%ED, NSE%nbPhiU, NSE%T, NSE%BkGradPhiT, NSE%nbPhiT, 
     &   NSE%GradTk, NSE%ACkDiffT, NSE%AdCkDiffT, NSE%nbQuad3D, 
     &   NSE%Weight3D, NSE%absJac3D, buildmat, diff, NSE%elMat, 
     &   NSE%elRHS, err
     &   )
! TERME DE DISSIPATION VISQUEUSE
         if(NSE%isViscDiss)then
            call ViscousDissipation
     &      (
     &      NSE%RW, NSE%ED, NSE%BkGradPhiU, NSE%nbPhiU, NSE%PhiT, 
     &      NSE%nbPhiT, NSE%GammaUk, NSE%AViscDiss, NSE%AdViscDiss, 
     &      NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, diff, 
     &      NSE%dU, NSE%elMat, NSE%elRHS, err
     &      )
         endif

         if(NSE%unsteady)then 
! TERME DE MASSE
            call MassT
     &      (
     &      NSE%RW, NSE%ED, NSE%dTdt, NSE%PhiT, NSE%nbPhiT, 
     &      NSE%ArhoCvMassT, dt, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, buildmat, diff, NSE%elMat, NSE%elRHS, err
     &      )
         endif 

! STABILISATION DE L'EQUATION D'ENERGIE 
         if(NSE%TStabilize)then
! STABILISATION DU TERME DE CONVECTION
            call SUPGConvectionT
     &      (
     &      NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%T, NSE%BkGradPhiT, 
     &      NSE%nbPhiT, NSE%Uk, NSE%GradTk, NSE%ArhoCvConvT, alphaStab, 
     &      NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, NSE%elDim, 
     &      buildmat, diff, NSE%dU, NSE%elMat, NSE%elRHS, NSE%UNI, err
     &      )
! STABILISATION DU TERME DE DUFFISION
            call SUPGDiffusionT
     &      (
     &      NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%T, NSE%BkGradPhiT, 
     &      NSE%BkHesPhiT, NSE%nbPhiT, NSE%Uk, NSE%DivGradTk, 
     &      NSE%ACkDiffT, alphaStab, NSE%nbQuad3D, NSE%Weight3D, 
     &      NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%dU, 
     &      NSE%elMat, NSE%elRHS, err
     &      )

! STABILISATION DU TERME DE DISSIPATION 
            if(NSE%isViscDiss)then
               call SUPGViscousDissipation
     &         (
     &         NSE%RW, NSE%ED, NSE%PhiU, NSE%BkGradPhiU, NSE%nbPhiU, 
     &         NSE%T, NSE%BkGradPhiT, NSE%nbPhiT, NSE%Uk, NSE%GammaUk, 
     &         NSE%AViscDiss, alphaStab, NSE%nbQuad3D, NSE%Weight3D, 
     &         NSE%absJac3D, NSE%elDim, buildmat, diff, NSE%dU, 
     &         NSE%elMat, NSE%elRHS, err
     &         )
            endif

            if(NSE%unsteady)then
! STABILISATION DU TERME DE MASSE
               call SUPGMassT
     &         (
     &         NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%dTdt, NSE%PhiT, 
     &         NSE%BkGradPhiT, NSE%nbPhiT, NSE%Uk, NSE%dTkdt,
     &         NSE%ArhoCvMassT, alphaStab, dt, NSE%nbQuad3D, 
     &         NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, 
     &         diff, NSE%dU, NSE%elMat, NSE%elRHS, err
     &         )
            endif 
         endif
      endif


! L'EQUATION DE TRANSPORT 
      if(NSE%multiPhase) then
         call TransportF
     &   (
     &   NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%Uk, NSE%F, NSE%PhiF, 
     &   NSE%BkGradPhiF, NSE%nbPhiF, NSE%GradFk, NSE%nbQuad3D, 
     &   NSE%Weight3D, NSE%absJac3D, buildmat, diff, NSE%elMat, 
     &   NSE%elRHS, err
     &   )

         if(NSE%unsteady) then
            call MassF
     &      (
     &      NSE%RW, NSE%ED, NSE%dFdt, NSE%PhiF, NSE%nbPhiF, dt, 
     &      NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D, buildmat, 
     &      diff, NSE%elMat, NSE%elRHS, err
     &      )
         endif

! STABILISATION DE L'EQUATION DE TRANSPORT
         if(NSE%FStabilize)then
            call SUPGTransportF
     &      (
     &      NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%F, NSE%BkGradPhiF, 
     &      NSE%nbPhiF, NSE%Uk, NSE%GradFk, NSE%nbQuad3D, 
     &      NSE%Weight3D, NSE%absJac3D, NSE%elDim, buildmat, 
     &      diff, NSE%dU, NSE%elMat, NSE%elRHS, NSE%UNI, err
     &      )

            if(NSE%unsteady)then
               call SUPGMassF
     &         (
     &         NSE%RW, NSE%ED, NSE%PhiU, NSE%nbPhiU, NSE%dFdt, NSE%PhiF, 
     &         NSE%BkGradPhiF, NSE%nbPhiF, NSE%Uk, NSE%dFkdt, 
     &         dt, NSE%nbQuad3D, NSE%Weight3D, NSE%absJac3D,  
     &         NSE%elDim,buildmat, diff, NSE%dU, NSE%elMat, 
     &         NSE%elRHS, err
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
      subroutine NSEAssembly
     &  (
     &  NSE, time, SOL, dSOLdt, SOLdt, pkrylov, diff, buildMat, PERM, 
     &  AMat, PMat, dSOL, RHS, DGResNRM2, DGdUNRM2, DGdUNRMINF, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)                 :: NSE
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(in)   :: dSOLdt
      double precision, intent(in)                 :: SOLdt
      logical, intent(in)                          :: pkrylov
      logical, intent(in)                          :: diff
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: dSOL
      double precision, dimension(:), intent(inout):: RHS
      double precision, intent(inout)              :: DGResNRM2
      double precision, intent(inout)              :: DGdUNRM2
      double precision, intent(inout)              :: DGdUNRMINF
      integer, intent(out)                         :: err

! VARIABLES(S)
      integer                                   :: i            = 0
      integer                                   :: e            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: k            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      double precision, dimension(:),pointer    :: SOLTemp      =>NULL()
      integer                                   :: nbDOF        = 0
      integer                                   :: iterNb       = 0
      double precision                          :: errRel       = 0.0d0
      double precision                          :: DGUNRM2      = 0.0d0

! POUR LA CONDENSATION STATIQUE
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
      nbElement  = getMeshNbElement(NSE%MD, err)
      AMatDim = getColDim(AMat)
      PMatDim = 0
      if(pkrylov) PMatDim = getColDim(PMat)
      nbUnknown = MAX(AMatDim, PMatDim)

! MODULE ELEMENT
      ELDOF  = getVarNBELDOF(NSE%ED,'',err)
      BELDOF = getVarNBELDOF(NSE%ED,'P',err)
      AELDOF = ELDOF - BELDOF

      degP = getNIDeg(NSE%PNI)

! INITIALISATION
      RHS   = 0.0d0

      if(buildMat) then
         call zerosMat(AMat)

         if(pkrylov)then
            call zerosMat(PMat)
         endif
      endif

! LA MASSE 
      NSE%mass = 0.0d0

! LES VOLUMES
      NSE%vols = 0.0d0

      ISO = getNSPseudoConcISO()

! SOLVEUR DG
! CETTE CONDITION NOUS ASSURE DE RESOUDRE POUR LA VITESSE UNE FOIS AVANT
! DE LANCER LES SOLVEURS DG. CA EVITE QUE LE SOLVEUR ROULE POUR RIEN A 
! L'INITIALISATION.
      if(NSE%GODG)then
            call NSEDGSOLVER
     &           (
     &            NSE, SOL, dSOL, dSOLdt, SOLdt, nbElement, time, diff,  
     &            PERM, DGResNRM2, DGdUNRM2, DGdUNRMINF, err
     &           )
      else
            NSE%GODG = .true.
            DGdUNRMINF = 0.0d0
            DGdUNRM2   = 0.0d0
            DGResNRM2  = 0.0d0
      endif

! ASSEMBLAGE
      do k = 1, nbElement

            e = k
! INITIALISATION DES DONNES LOCALES
         call NSEAssemblySetup
     &   (
     &   NSE, e, time, SOL, dSOLdt, SOLdt, PERM, diff, dSOL, err
     &   )

! CALCUL DE LA MASSE
         do i = 1, NSE%nbQuad3D
            NSE%mass=NSE%mass+NSE%rhok1(i)*NSE%Weight3D(i)*NSE%absJac3D
         enddo

! CALCUL DES VOLUMES A BRAS AVEC UN ALGORITHME D'INTEGRATION DE TYPE
! MONTE-CARLO. ON PEUT AMELIORER L'INTEGRALE EN AUGMENTANT NN.
         if(NSE%multiPhase)then
            NN = 1024
            MF = 0.0d0
            do i = 1, NSE%nbPhiF
               if(NSE%F(i) > ISO) MF = MF+1.0d0
            enddo
            if(MF < 1.0d0*NSE%nbPhiF .and. MF > 0.0d0)then
               do i = 1, NN 
                  call RANDOM_NUMBER(RV(2:4))
                  call DQSORT(RV,2,4)
   
                  RV(1)   = 0.0d0
                  RV(1:3) = RV(2:4)-RV(1:3)
                  RV(4)   = 1.0d0-RV(4)
   
                  P1 = sum(NSE%F(1:4)*RV(1:4))
                  if(P1 > ISO) MF = MF+1.0d0
               enddo
               MF = MF/(NN+NSE%nbPhiF)
            else
               MF = MF/NSE%nbPhiF
            endif

! VOLUME F < 0.5 APPROX
            NSE%vols(2) = NSE%vols(2) + (1.0d0-MF)*NSE%absJac3D/6.0d0
! VOLUME F > 0.5 APPROX
            NSE%vols(3) = NSE%vols(3) + MF*NSE%absJac3D/6.0d0
         endif
          
! VOLUME TOTAL
         NSE%vols(1) = NSE%vols(1) + NSE%absJac3D/6.0d0         

! CONSTRUCTION DU SYSTEME ELEMENTAIRE
         select case(trim(NSE%problem))
         case ('STOKES')
            call Stokes
     &      (
     &      NSE, time, SOLdt, SOL, buildmat, diff, err
     &      )

         case ('NAVIER-STOKES')
            call NavierStokes(NSE, time, SOLdt, buildmat, diff, err)

         case default 
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'NSEAssembly','Probleme inconnu')
            return
         end select
! ON ASSEMBLE LE TOUT

! ASSEMBLAGE POUR LES METHODES PROJETEES
         if(buildMat .and. pkrylov) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, ELDOF
               numi = NSE%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + NSE%elRHS(m)
                  do n = 1, AELDOF
                     numj = NSE%elNumbr(n)
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        if(isElMatNonZero(NSE%ED,m,n,err)) then
                           if(m <= AELDOF) then
                              call addMat
     &                        (
     &                        AMat, numi, numj, NSE%elMat(m,n), err
     &                        )
                           else
                              call addMat
     &                        (
     &                        PMat, numi, numj, NSE%elMat(m,n), err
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
               numi = NSE%elNumbr(m)

               if(numi <= nbUnknown) then 
                  numi = PERM(numi)

                  RHS(numi) = RHS(numi) + NSE%elRHS(m)
                  do n = 1, ELDOF
                     numj = NSE%elNumbr(n)

                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        if(isElMatNonZero(NSE%ED,m,n,err)) then
                           call addMat
     &                     (
     &                     AMat, numi, numj, NSE%elMat(m,n), err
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
               numi = NSE%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + NSE%elRHS(m)
               endif
            enddo
         endif

      enddo

! PROJECTION POUR LES METHODES PROJETEES
      if(buildMat)then
         if(pkrylov) then
            do i = 1, AMatDim
               call addMat(PMat, i, i, 1.0d0, err)
               if(err/=OK()) STOP
            enddo

            if(isMatStorage(AMat,'DCRS')  .or. 
     &         isMatStorage(AMat,'DCCS')) then
               do i = 1, AMatDim
                  call addMat(AMat, i, i, 0.0d0, err)
                  if(err/=OK()) STOP
               enddo
            endif

            if(isMatStorage(PMat,'DCRS')  .or. 
     &         isMatStorage(PMat,'DCCS')) then
               do i = AMatDim+1, PMatDim
                  call addMat(PMat, i, i, 0.0d0, err)
                  if(err/=OK()) STOP
               enddo
            endif
! POUR L'UTILISATION DE PRECONDITIONNEURS POUR LES METHODES ITERATIVES
         elseif(isMatStorage(AMat,'DCRS')   .or.
     &         isMatStorage(AMat,'DCCS')) then

            do i = 1, AMatDim
               call addMat(AMat, i, i, 0.0d0, err)
               if(err/=OK()) STOP
            enddo
         endif
      endif

! ASSEMBLAGE DES CONTRAINTES 
! CAS DES POINTS DE CONTROLES
      if(isCtrlPt(NSE%MD))then
         call CtrlPtAssembly(NSE,SOL,buildMat,PERM,AMat,PMat,RHS,err)
      endif
      
! CONTRAITES DE DIRICHET DIRECTIONELLES
      if(isDirCnd(NSE%MD))then
         call DirCndAssembly
     &   (
     &   NSE, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &   )
      endif

! CONTRAITES DE DEBITS
      if(isDebit(NSE%MD))then
         call DebitAssembly
     &   (
     &   NSE, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &   )
      endif

! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE 
! DROITE EST PLUS PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
      do i = 1, nbUnknown
         if(ABS(RHS(i)) <= epsilon(1.0d0)) RHS(i)=0.0d0
      enddo

      if(associated(SOLTemp)) deallocate(SOLTemp)
      nullify(SOLTemp)

      err = OK()
      return
      end subroutine NSEAssembly 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSEWriteSolution
     &  (
     &  NSE, TSD, filename, maxTimeStep, iterNb, time, SOL, err, restart
     &  )
      implicit none 
! ARGUMENT(S)
      type(NSEData), intent(inout)                    :: NSE
      type(TimeSchemeData), intent(in)                :: TSD      
      character(len=*), intent(in)                    :: filename
      integer, intent(in)                             :: maxTimeStep
      integer, intent(in)                             :: iterNb
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(in)      :: SOL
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
      double precision                          :: dt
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
      type(NodalInterp)                         :: PsiNI
! ALLOCATION
      call newNI(PsiNI, NSE%Quad3D, NSE%nbQuad3D,'P1DISC',err)
      call getNI(PSiNI,Psi,err)
! INITIALISATION
      call getElCoord(NSE%ED,elCoord,err)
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
      nbDOF = getMeshNbDOF(NSE%MD, err)
      write(IOS_SOL, '(i0)') nbDOF
           
! GESTION DU REDEMARRAGE
      nbOptDOF = GetMeshNbOptDOF(NSE%MD)
      if(present(restart))then
         if(restart) nbOptDOF = 0
      endif
      write(IOS_SOL, '(i0)') nbOptDOF

! LES VARIABLES ESSENTIELLES 
      if(nbDOF > 0) then 
         do i = 1, nbDOF
           write(IOS_SOL,'(E23.16)') SOL(i)
         enddo
      endif

! LES VARIABLES OPTIONNELLES
! GESTION DU REDEMARRAGE
      nbOpt = getMeshNbOptional(NSE%MD)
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
         elNbVert  = getElNbVert(NSE%ED,err)
         nbElement = getMeshNbElement(NSE%MD, err)

! BOUCLE SUR LES /L/MENTS
         do e = 1, nbElement
! ON VA CHERCHER LA NUMEROTATION LOCALE
            call getMeshElNumbr(NSE%MD,e,NSE%elNumbr, err)
            call getMeshElVertex(NSE%MD,e,NSE%elVert,err)
            call getMeshElVertInd(NSE%MD,e,NSE%elVertInd,err)  

! LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(NSE%elVert, NSE%Bk, jac, err)


!----------------------------------------------------------------------!
!                       LE CHAMP DE VITESSE
            if(getVarDOF(NSE%ED, 'U1', err) > 0)then
! LES COEFFICIENTS 
                  call getElVarCoef
     &            (
     &            NSE%ED,'U',NSE%elNumbr,SOL,NSE%U,err
     &            )

! TRANSFORMATION DES DERIVEES 
                  call evalBkNIGrad(NSE%UNI, NSE%Bk, err)
                  call getBkNIGrad(NSE%UNI, NSE%BkGradPhiU, err)

! INTERPOLATION DE GRADU EN TOUT POINT DE Quad
                  call VectInterpNIGrad
     &            (
     &            NSE%UNI, NSE%U, NSE%GradUk, err
     &            )

! INTERPOLATION DE GAMMAU EN TOUT POINT DE Quad
                  call VectInterpNIGamma
     &            (
     &            NSE%UNI, NSE%U, NSE%GammaUk,err
     &            )

! INTERPOLATION DE OMEGA EN TOUT POINT DE Quad
                  call VectInterpNIOmega
     &            (
     &            NSE%UNI, NSE%U, NSE%OmegaUk, err
     &            )
            end if
!----------------------------------------------------------------------!
!                       LA PSEUDO-CONCENTRATION

            if(NSE%multiPhase)then
! LES COEFFICIENTS
               call getElVarCoef
     &         (
     &         NSE%ED,'F',NSE%elNumbr,NSE%SOLSTAR,NSE%Fhat,err
     &         )

! INTERPOLATION DE LA PSEUDO CONCENTRATION
               call InterpNI(NSE%FNI, NSE%FHat, NSE%FHatk, err)
            endif     

         
! PROJECTION ET ECRITURE DES VARIABLES OPTIONNELLES
! LA VISCOSITE
            if(NSE%OptVar(1))then 
! FLUIDE 1
               call NSViscosity
     &         (
     &         NSE%PD,NSE%nbQuad3D,1,NSE%GammaUk,NSE%muk1,err
     &         )

! FLUIDE 2
               if(NSE%multiPhase) then
                  call NSViscosity
     &            (
     &            NSE%PD,NSE%nbQuad3D,2,NSE%GammaUk,NSE%muk2,err
     &            )
                  call NSPseudoConcMerge
     &            (
     &            NSE%nbQuad3D,NSE%FHatk,NSE%muk1,NSE%muk2
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + NSE%muk1(k)*Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(2))then 
! FLUIDE 1
               call NSDensity(NSE%PD, NSE%nbQuad3D, 1, NSE%rhok1, err) 

! FLUIDE 2
               if(NSE%multiPhase) then
                  call NSDensity(NSE%PD, NSE%nbQuad3D, 2, NSE%rhok2,err) 
                  call NSPseudoConcMerge
     &            (
     &            NSE%nbQuad3D,NSE%FHatk,NSE%rhok1,NSE%rhok2
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + NSE%rhok1(k)*Psi(1:4,k)*NSE%Weight3D(k)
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
            
! LA VISCOSITE TURBULENTE 
            if(NSE%OptVar(3))then 
! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
               do i = 1, NSE%nbPhiCD
                  j = NSE%elVertInd(i)
                  NSE%CD(i) = NSE%CD0(j)
               enddo

               call InterpNI(NSE%CDNI,NSE%CD,NSE%CDk,err)

! CALCUL DE LA VISCOTITE TURBULENTE
               call NSEddyViscosity
     &         (
     &         NSE%EddyType, NSE%nbQuad3D, NSE%CDk, NSE%delta,  
     &         NSE%GammaUk, NSE%OmegaUk, NSE%nuTurbk, err
     &         )
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + NSE%nuTurbk(k)*Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(4))then 
! FLUIDE 1
               call NSThermalConductivity
     &         (
     &         NSE%PD,NSE%nbQuad3D,1,NSE%Ckk1,err
     &         )
               

! FLUIDE 2
               if(NSE%multiPhase) then
                  call NSThermalConductivity
     &            (
     &            NSE%PD,NSE%nbQuad3D,2,NSE%Ckk2,err
     &            )
                  call NSPseudoConcMerge
     &            (
     &            NSE%nbQuad3D,NSE%FHatk,NSE%Ckk1,NSE%Ckk2
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + NSE%Ckk1(k)*Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(5))then 
! FLUIDE 1
               call NSSpecificHeat
     &         (
     &         NSE%PD,NSE%nbQuad3D,1,NSE%Cvk1,err
     &         )
               

! FLUIDE 2
               if(NSE%multiPhase) then
                  call NSSpecificHeat
     &            (
     &            NSE%PD,NSE%nbQuad3D,2,NSE%Cvk2,err
     &            )
                  call NSPseudoConcMerge
     &            (
     &            NSE%nbQuad3D,NSE%FHatk,NSE%Cvk1,NSE%Cvk2
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + NSE%Cvk1(k)*Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(6))then 
! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
               do i = 1, NSE%nbPhiCD
                  j = NSE%elVertInd(i)
                  NSE%CD(i) = NSE%CD0(j)
               enddo
               call InterpNI(NSE%CDNI,NSE%CD,NSE%CDk,err)

! CALCUL DE LA VISCOTITE TURBULENTE
               call NSEddyViscosity
     &         (
     &         NSE%EddyType, NSE%nbQuad3D, NSE%CDk, NSE%delta,  
     &         NSE%GammaUk, NSE%OmegaUk, NSE%nuTurbk, err
     &         )

! DIFFUSIVITE THERMIQUE TURBULENTE
               call NSEddyThermalDiffusivity
     &         (
     &         NSE%nuTurbk, NSE%Prt, NSE%aTurbk, err
     &         )
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + NSE%aTurbk(k)*Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(7))then 
! INTERPOLATION DE LA COURBURE (J'UTILISE LA PREMIERE COMPOSANTE DU
! VECTEUR POUR FAIRE CA. CA EVITE D'ALLOUER....) 
               do i = 1, elNbVert
                  k = NSE%elVertInd(i)
                  NSE%CapForceCoef(1,i) = NSE%kappa(k)
               enddo 

! CALCUL DE LA COURBURE
               call InterpNI
     &         (
     &         NSE%P1NI,NSE%CapForceCoef(1,:),NSE%CapForcek(1,:),err
     &         )        

! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + NSE%CapForcek(1,k)*Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(8))then 
! INTERPOLATION DE LA FORCE CAPILLAIRE
               do i = 1, elNbVert
                  k = NSE%elVertInd(i)
                  NSE%CapForceCoef(:,i) = NSE%CapForce(:,k)
               enddo 

! CALCUL DE LA FORCE CAPILLAIRE
               call InterpNI2
     &         (
     &         NSE%P1NI,NSE%CapForceCoef,NSE%CapForcek,err
     &         )
                         
! INTEGRATION
               do i = 1,3 
                  RHS = 0.0d0
                  do k = 1,NSE%nbQuad3D
                     RHS(1:4) = RHS(1:4) 
     &             + NSE%CapForcek(i,k)*Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(9))then 
! COMPOSANTE 1            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + (NSE%gradUk(3,2,k)-NSE%gradUk(2,3,k))
     &          *  Psi(1:4,k)*NSE%Weight3D(k)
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
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + (NSE%gradUk(1,3,k)-NSE%gradUk(3,1,k))
     &          *  Psi(1:4,k)*NSE%Weight3D(k)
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
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + (NSE%gradUk(2,1,k)-NSE%gradUk(1,2,k))
     &          *  Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(10))then 
! COMPOSANTE 12            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + 0.5d0*(NSE%gradUk(1,2,k)+NSE%gradUk(2,1,k))
     &          *  Psi(1:4,k)*NSE%Weight3D(k)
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
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + 0.5d0*(NSE%gradUk(1,3,k)+NSE%gradUk(3,1,k))
     &          *  Psi(1:4,k)*NSE%Weight3D(k)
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
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + 0.5d0*(NSE%gradUk(2,3,k)+NSE%gradUk(3,2,k))
     &          *  Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(11))then            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,NSE%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          +(NSE%gradUk(1,1,k)+NSE%gradUk(2,2,k)+NSE%gradUk(3,3,k))
     &          * Psi(1:4,k)*NSE%Weight3D(k)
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
            if(NSE%OptVar(12))then
               call getMeshCtrlPtHull(NSE%MD,CtrlPtHull,err)
               idum = getMeshNbGeoNode(NSE%MD,err)
! INTERPOLATION 
               idum = 0
               do i = 1, elNbVert
                  k = NSE%elVertInd(i)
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
      dt = getTimeStep(TSD, err)

      write(IOS_SOL, '(E23.16)')  time
      write(IOS_SOL, '(E23.16)')  dt
      write(IOS_SOL, '(E23.16)')  NSE%mass
      write(IOS_SOL, '(3E23.16)') NSE%vols
      write(IOS_SOL, '(E23.16)')  NSE%FDISP 
      
      write(IOS_SOL, '(i0)') NSE%CDLENGTH
      if(NSE%CDLENGTH > 0) then 
         do i = 1, NSE%CDLENGTH
           write(IOS_SOL, '(E23.16,1x,E23.16)') NSE%CD0(i), NSE%CD1(i)
         enddo
      endif            

      close(IOS_SOL)
      
! ECRITURE DE LA MASSE ET DU VOLUME 
      open
     &   (
     &   unit=IOS_MASS,file=trim(IOS_MASSFILE),action='write',
     &   position='append'
     &   )
      write(IOS_MASS, '(E23.16,1x,E23.16)') time, NSE%mass
      close(IOS_MASS)
      
      open
     &   (
     &   unit=IOS_VOL,file=trim(IOS_VOLFILE),action='write',
     &   position='append'
     &   )
      write(IOS_VOL, '(E23.16,1x,3E23.16)') time, NSE%vols
      close(IOS_VOL)
      
      call delNI(PsiNI,err)

      err = OK()
      return 
      end subroutine NSEWriteSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSEReadSolution
     &  (
     &  NSE, filename, maxTimeStep, timeStep, t, dt, SOL, RESTART, 
     &  err
     &  )
! ARGUMENT(S)
      type(NSEData), intent(inout)                    :: NSE
      character(len=*), intent(in)                    :: filename
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: timeStep
      double precision, dimension(:), intent(inout)   :: t
      double precision, intent(inout)                 :: dt
      type(DoublePointer), dimension(:), intent(inout):: SOL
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
      from     = 'NSEReadSolution'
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
      if(nbDOF /= getMeshNbDOF(NSE%MD,err))then 
         err = FAILURE()
         call WriteErrMessage(err, from,'file nbDOF /= nbDOF')
         return
      endif
      
! LECTURE DES DONNEES     
      do i = 1, nbDOF
         read(IOS_SOL,*) SOL(1)%DP(i)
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
      read(IOS_SOL,*) t(1)
      read(IOS_SOL,*) dt
      read(IOS_SOL,*) mass
      read(IOS_SOL,*) vols
      read(IOS_SOL,*) FDISP
      read(IOS_SOL,*) CDLENGTH
   
! VERIFICATION 
      if(CDLENGTH /= NSE%CDLENGTH)then 
         err = FAILURE()
         call WriteErrMessage(err,from,'CDLENGTH')
         return
      endif      
      
      if(CDLENGTH > 0)then
         do i = 1, CDLENGTH
            read(IOS_SOL,*) NSE%CD0(i), NSE%CD1(i)
         enddo
      endif  
      
! C'EST UN FICHIER DE REDEMARRAGE      
      if(iterNb > 1 .and. NSE%unsteady)then
         timeStep = iterNb
         NSE%mass  = mass
         NSE%vols  = vols
         NSE%FDISP = FDISP         
         
! C'EST UN FICHIER DE REDEMARRAGE
         restart = .true.
         
         do i = 1, MAXNBSOL
            call 
     &      NSEReadRestartSOL(NSE,iterNb,maxTimeStep,t(i),SOL(i)%DP,err) 
         enddo
    
      else
         err = FAILURE()
         message = 'Un redemarrage necessite au moins 2 fichiers *.sol.'
         call WriteErrMessage(err, from, message)
      endif        
      
      err = OK()
      return
      end subroutine NSEReadSolution
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NSEReadRestartSOL(NSE, iterNb, maxTimeStep, t,SOL, err)
      implicit none
! ARGUMENTS
      type(NSEData), intent(inout)                    :: NSE
      integer, intent(inout)                          :: iterNb
      integer, intent(in)                             :: maxTimeStep
      double precision, intent(inout)                 :: t
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i  
      integer                                   :: idum
      double precision                          :: ddum
      integer                                   :: nbDOF
      integer                                   :: nbOptDOF
      integer                                   :: nbz
      integer                                   :: nbOfZero
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message

! INITIALISATION
      from     = 'NSEReadSolution'
      message  = ''      
      
! IDENTIFICATION DU PROCHAIN FICHIER A CONSULTER
      nbOfZero = FLOOR(LOG10(1.0d0*maxTimeStep))
      filename_ext = 'iter_'
      nbz = 0
      if(iterNb/=0) nbz = FLOOR(LOG10(1.0d0*abs(iterNb)))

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
      if(nbDOF /= getMeshNbDOF(NSE%MD,err))then 
         err = FAILURE()
         call WriteErrMessage(err,from,'file nbDOF /= nbDOF')
         return
      endif  
         
! LECTURE DES DONNEES     
      do i = 1, nbDOF
         read(IOS_SOL,*) SOL(i)
      enddo      
         
! LECTURE DE DONNEES OPTIONNELLES
      do i = 1,nbOptDOF
         read(IOS_SOL,*) ddum
      enddo
      
! LECTURE DES AUTRES DONNEES NECESSAIRES AU REDEMARRAGE
      read(IOS_SOL,*) t
      
      close(IOS_SOL) 
      end subroutine NSEReadRestartSOL
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSESolutionInitialize
     &  (
     &  NSE, maxTimeStep, iterNb, t, dt, SOL, RESTART, err
     &  )
      implicit none     
! ARGUMENT(S)
      type(NSEData), intent(inout)                    :: NSE
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: iterNb
      double precision, dimension(:), intent(inout)   :: t
      double precision, intent(inout)                 :: dt
      type(DoublePointer), dimension(:), intent(inout):: SOL
      logical, intent(inout)                          :: RESTART
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: i
      integer                                         :: nbDOF
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''

      character(len=16)                               :: filename
      integer                                         :: c
   
! INITIALISATION
      from = 'NSESolutionInitialize'
       
! CHARGEMENT DE LA SOLUITON INITIALE  
      call SetInitialSolution(NSE%MD, SOL(1)%DP, err)
      if(err /= 0) then
         err = FAILURE()
         message = 'SetInitialSolution'
         call WriteErrMessage(err,from, message)
         return
      endif  
 
! ON VERIFIE S'IL Y EN A UNE FOURINE DAN UN FICHIER ET ON ECRASE 
      call NSEReadSolution
     &  (
     &  NSE, 'Daryl.sol', maxTimeStep, iterNb, t, dt, SOL, RESTART, 
     &  err
     &  )     
      if(err /= 0) then
         err = FAILURE()
         message = 'NSEReadSolution'
         call WriteErrMessage(err,from, message)
         return
      endif 
      
      if(.not. RESTART)then      
! IMPOSITION DES CONDITIONS FRONTIERES
         call NSEBoundaryCondition(NSE, 0.0d0, SOL(1)%DP, err)
         if(err /= 0) then
            err = FAILURE()
            message = 'SetInitialSolution'
            call WriteErrMessage(err,from, message)
            return
         endif
         
         nbDOF = getMeshNbDOF(NSE%MD,err)
         t     = -dt
         do i = 2, MAXNBSOL
            call DCOPY(nbDOF, SOL(1)%DP, 1, SOL(i)%DP, 1)
            t(i) = t(i-1) - dt
         enddo
      endif
! INITIALISATION DE LA PSEUDO-CONCENTRATION
      if(NSE%multiPhase)then
         call cpu_time(time=ti)
! ON FORCE LA MISE-A-JOUR INITIALE
         call FreeSurfLocalize(NSE, SOL(1)%DP, err)

         if(.not. RESTART) then 
            call FreeSurfUpdate(NSE, SOL(1)%DP, 0, err,.true.)
         else
            call FreeSurfUpdate(NSE, SOL(1)%DP, 1, err,.true.)
         endif


         call cpu_time(time=tf)
         if(IOS_STATISTICS) 
     &      call runtime('Initialisation de F', ti, tf) 
         call cpu_time(time=ti)
         call CapForceLinFitting(NSE, SOL(1)%DP, err)
         if(err /= OK()) then 
            err = FAILURE()
            call WriteErrMessage(err, from, 'Force capillaire')
            return
         endif

         call cpu_time(time=tf)
         if(IOS_STATISTICS) 
     &      call runtime('Reconstruction des derivees', ti, tf)     
      endif

      if(NSE%isDG)then
           call DGElRenumInit
     &           (
     &           NSE%MD, NSE%ED, NSE%DGindElCheck, NSE%DGElCheck, 
     &           NSE%DGElRenum, err
     &           )
      endif
           
      err = OK()
      return
      end subroutine NSESolutionInitialize
!======================================================================!
!                                                                      !
!======================================================================!            
      subroutine NSEBoundaryCondition(NSE, time, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(NSEData), intent(inout)                    :: NSE
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'NSEBoundaryCondition'
      
! IMPOSITION DES CONDITION DE DIRICHLET
      call DirichletUpdate(NSE%MD, SOL, time, err)
      if(err /= 0) then 
         err = FAILURE()
         message = 'DirichletUpdate'
         call WriteErrMessage(err,from, message)
         return
      endif
      
      err = OK()
      return
      end subroutine NSEBoundaryCondition     
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NSESolutionUpdate(NSE, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(NSEData), intent(inout)                    :: NSE
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'NSESolutionUpdate'
      
! ON EFFECTUE LES MISE A JOURS NECESSAIRE
! RECONSTRUCTION DES DERIVEES DE LA PSEUDO-CONCENTRATION SI NECESSAIRE
      if(NSE%multiPhase)then
         call cpu_time(time=ti)

         call CapForceLinFitting(NSE, SOL, err)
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
      end subroutine NSESolutionUpdate   
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NSETimeStepInitialize(NSE, SOL, dSOLdt, SOLdt, err)
      implicit none 
! ARGUMENTS
      type(NSEData) , intent(inout)                   :: NSE
      type(DoublePointer), dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(inout)   :: dSOLdt
      double precision                                :: SOLdt
      integer, intent(out)                            :: err

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message = ''     
      
! INITIALISATION
      from = 'NSETimeStepInitialize'      
      

      err = OK()
      return
      end subroutine  NSETimeStepInitialize         
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NSETimeStepUpdate
     &   (
     &   NSE,time,SOL,dSOLdt,realloc,err
     &   )
      implicit none 
! ARGUMENTS
      type(NSEData) , intent(inout)                   :: NSE
      double precision, intent(in)                    :: time
      type(DoublePointer), dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(inout)   :: dSOLdt
      logical, intent(out)                            :: realloc
      integer, intent(out)                            :: err

! VARIABLES
      double precision                          :: ti, tf
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message = ''     
      
! INITIALISATION
      from = 'NSETimeStepUpdate'    
      
! MISE A JOURS DE LA PSEUDO-CONCENTRATION
      if(NSE%multiPhase)then
         call cpu_time(time=ti)
! ON FORCE LA MISE-A-JOUR INITIALE
         call FreeSurfLocalize(NSE, SOL(1)%DP, err)
         call FreeSurfUpdate(NSE, SOL(1)%DP, 1, err)
         call cpu_time(time=tf)
         if(IOS_STATISTICS) 
     &   call runtime('Initialisation de F', ti, tf)
      endif      

! MISE-A-JOURS DES DOMAINES FICTIFS
      realloc = .false.
      if(isCtrlPt(NSE%MD))then
         realloc = NSECtrlPtUpdate(NSE, time, err)
      endif     
      
! A VENIR
! MISE A JOUR  DES CONDITIONS FRONTIERES
!       call NSEBoundaryCondition(NSE, time, SOL, err)
!       if(err /= 0) then
!          err = FAILURE()
!          message = 'SetInitialSolution'
!          call WriteErrMessage(err,from, message)
!          return
!       endif   

      err = OK()
      return
      end subroutine  NSETimeStepUpdate     
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NSEDGSOLVER
     &           (
     &           NSE, SOL, dSOL, dSOLdt, SOLdt, nbElement, time, diff, 
     &           PERM, DGResNRM2, DGdUNRM2, DGdUNRMINF, err
     &           )
      implicit none 
! ARGUMENTS
      type(NSEData) , intent(inout)                   :: NSE
      double precision, dimension(:), intent(inout)   :: SOL
      double precision, dimension(:), intent(inout)   :: dSOL
      double precision, dimension(:), intent(in)      :: dSOLdt
      double precision, intent(in)                    :: SOLdt
      integer, intent(in)                             :: nbElement
      double precision, intent(in)                    :: time
      logical, intent(in)                             :: diff
      integer, dimension(:), intent(in)               :: PERM
      double precision, intent(inout)                 :: DGResNRM2
      double precision, intent(inout)                 :: DGdUNRM2
      double precision, intent(inout)                 :: DGdUNRMINF
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i 
      integer                                   :: j 
      integer                                   :: k
      integer                                   :: e
      integer                                   :: iterNb
      integer                                   :: nbDOFTij
      double precision                          :: DGUNRM2   
      double precision                          :: errRel   
      double precision, dimension(:), pointer   :: STemp        =>NULL()
      double precision, dimension(:), pointer   :: diffSTemp    =>NULL() 
      character(len=5)                          :: var
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message = ''     
1001  format
     &  (
     &  'NbIter     ||duk||         ||RHS||         ||duk||inf'
     &  )
1002  format(i0,t10,e12.4,4x,e12.4,4x,e12.4)     
! INITIALISATION
      from = 'NSEDGSOLVER'      

      if(NSE%viscoelastic .and. NSE%VisForm=='LOG-CONFORMATION')then
! CHANGEMENT DE VARIABLE DE Tij A Sij
! ALLOCATION 
        nbDOFTij = getMeshVarNbDOF(NSE%MD, 'T11', err)
        allocate(STemp(6*nbDOFTij), stat=err)
        if(err==0) allocate(diffSTemp(6*nbDOFTij), stat=err)
        if(err /= 0)then
          err = MEMORY_ERR()
          message = 'memoire insuffisante'
          call WriteErrMessage(err, from, message)
          return
        endif
        call DZEROS(6*nbDOFTij, STemp)
        call DZEROS(6*nbDOFTij, diffSTemp)
        do k = 1, nbElement


          call NSEAssemblySetup
     &         (
     &          NSE, k, time, SOL, dSOLdt, SOLdt, PERM, diff, dSOL, err
     &         )

          call computeTij2Sij
     &         (
     &           NSE%TijNI, k, nbDOFTij, NSE%nbPhiTij, NSE%Tij,   
     &           NSE%etaVDDL1, NSE%epsVDDL1, NSE%lambdaVDDL1,   
     &           NSE%alphaVDDL1, STemp, diffSTemp, NSE%nbQuad3D, 
     &           NSE%weight3D, NSE%PhiTij, NSE%GradUk, err
     &         )

        enddo
      endif

! RESOLUTION DE DG
      if(NSE%isDG)then 
            iterNb     = 0
            DGdUNRM2   = 1.0d0
            DGdUNRMINF = 1.0d0
            DGUNRM2    = 1.0d0
            DGResNRM2  = 1.0d0
            errRel     = 1.0d0
            do while
     &             (
     &             errRel > 1.0d-6  .and.
     &             iterNb < 100
     &             ) 
!      &             DGdUNRM2 > 1.0d-6  .and.
!      &             iterNb < 100
!      &             ) 
                  DGdUNRM2   = 0.0d0
                  DGdUNRMINF = 0.0d0
                  DGUNRM2    = 0.0d0
                  DGResNRM2  = 0.0d0
                  do k = 1,nbElement
! VERIFICATION RENUMEROTATION
                        e = NSE%DGElRenum(k)
                        call DGElRenumCheck
     &                       (
     &                       k, nbElement, NSE%DGindElCheck,  
     &                       NSE%DGElCheck, NSE%DGElRenum, err
     &                       )
                        e = NSE%DGElRenum(k)
! INITIALISATION DES DONNES LOCALES
                        call NSEAssemblySetup
     &                       (
     &                       NSE, e, time, SOL, dSOLdt, SOLdt, PERM,  
     &                       diff, dSOL, err
     &                       )
                        if(NSE%viscoelastic)then
                         
                          call DGSolverViscoelastic
     &                        (
     &                 NSE%DGW, NSE%ED, NSE%MD, NSE%TijNI, e,  
     &                 NSE%elNumbr, NSE%elNbEdge, NSE%elEdgeGraph,   
     &                 NSE%elNbFace, NSE%elNbFaceVert, NSE%elNbVert,  
     &                 NSE%elFaceGraph,NSE%TagFace, NSE%elVert,   
     &                 NSE%elVertInd, NSE%Neighbor,NSE%nbPhiTij,  
     &                 NSE%nbPhiU, NSE%nbQuad3D, NSE%weight3D, 
     &                 NSE%absjac3D, NSE%nbQuad2D, NSE%weight2D, 
     &                 NSE%Quad2D, NSE%Tij, NSE%PhiTij, 
     &                 NSE%BkGradPhiTij, NSE%U, NSE%Uk, NSE%GradUk, 
     &                 NSE%GammaUk, NSE%TijNI2D, NSE%UNI2D, STemp,    
     &                 diffSTemp, SOL, NSE%unsteady, time, SOLdt,     
     &                 NSE%dTijdt, NSE%isVisSL, DGResNRM2, DGdUNRM2,    
     &                 DGdUNRMINF, DGUNRM2, NSE%DGindElCheck,   
     &                 NSE%DGElCheck, NSE%DGElRenum, NSE%etaVk1,   
     &                 NSE%epsVk1, NSE%lambdaVk1, NSE%alphaVk1,  
     &                 NSE%lambdaVk1_2D, NSE%etaVDDL1, NSE%epsVDDL1,  
     &                 NSE%lambdaVDDL1, NSE%alphaVDDL1, NSE%AdimCoeff, 
     &                 NSE%VisForm, NSE%VisModel, err, NSE%Quad3D
     &                        )
                       endif
                       
                        if(NSE%TrDG)then
                          call DGSolverTransport
     &                        (
     &                 NSE%DGW, NSE%ED, NSE%MD, e, NSE%elNumbr, 
     &                 NSE%elNbEdge, NSE%elEdgeGraph, NSE%elNbFace,  
     &                 NSE%elNbFaceVert, NSE%elNbVert, NSE%elFaceGraph,  
     &                 NSE%TagFace, NSE%elVert, NSE%elVertInd,  
     &                 NSE%Neighbor, NSE%nbPhiF, NSE%nbPhiU,  
     &                 NSE%nbQuad3D, NSE%weight3D, NSE%absjac3D,  
     &                 NSE%nbQuad2D, NSE%weight2D, NSE%Quad2D, NSE%F, 
     &                 NSE%PhiF, NSE%BkGradPhiF, NSE%U, NSE%Uk, 
     &                 NSE%GradUk, NSE%FNI2D, NSE%UNI2D, SOL, 
     &                 NSE%unsteady, time, SOLdt,  NSE%dFdt, NSE%isTrSL, 
     &                 DGResNRM2, DGdUNRM2, DGdUNRMINF, DGUNRM2,  
     &                 NSE%DGindElCheck, NSE%DGElCheck, NSE%DGElRenum, 
     &                 err, NSE%Quad3D
     &                        )
!                           if(NSE%multiphase)then
!                             call updateParameterVis
!      &                           (
!      &                           )
!                           endif
                       endif
                  enddo
                  iterNb = iterNb + 1
                  if(DGUNRM2==0.0d0) DGUNRM2 = 1.0d0
                  errRel = DGdUNRM2/DGUNRM2
!                   write(IOS_STDOUT,1001)
!             write(IOS_STDOUT,1002) iterNb,DGdUNRM2,DGResNRM2,DGdUNRMINF
!             write(IOS_STDOUT,*) errRel
            enddo

          
            call DGElRenumFinalize
     &           (
     &           NSE%DGindElCheck, NSE%DGElCheck, NSE%DGElRenum, err
     &           )
            write(IOS_STDOUT,*)
            write(IOS_STDOUT,'(a)') '     DG SOLVER'
            write(IOS_STDOUT,'(a)') '--------------------'
            write(IOS_STDOUT,1001)
            write(IOS_STDOUT,1002) iterNb,DGdUNRM2,DGResNRM2,DGdUNRMINF
            write(IOS_STDOUT,e12.4) 'Erreur Relative en NRM2 :', errRel
            write(IOS_STDOUT,*)

      endif
       
      if(NSE%viscoelastic .and. NSE%VisForm=='LOG-CONFORMATION')then
! CHANGEMENT DE VARIABLE DE Sij A Tij
        do k = 1, nbElement
          call NSEAssemblySetup
     &         (
     &          NSE, k, time, SOL, dSOLdt, SOLdt, PERM, diff, dSOL, err
     &         )
! LES COEFFICIENTS DE S 
          do i = 1, 3
            do j = i,3
              var = 'T'//itoaF95(i)
              var = trim(var)//itoaF95(j)
              call getElVarCoefSTemp
     &             (
     &              var,k,NSE%nbPhiTij,nbDOFTij,
     &              STemp, NSE%Tij(i,j,1:NSE%nbPhiTij),
     &              err
     &             )
            enddo
          enddo
! PAR SYMETRIE
          NSE%Tij(2,1,1:NSE%nbPhiTij) = NSE%Tij(1,2,1:NSE%nbPhiTij)
          NSE%Tij(3,1,1:NSE%nbPhiTij) = NSE%Tij(1,3,1:NSE%nbPhiTij)
          NSE%Tij(3,2,1:NSE%nbPhiTij) = NSE%Tij(2,3,1:NSE%nbPhiTij)
          call computeSij2Tij
     &         (
     &           NSE%ED, NSE%nbPhiTij, NSE%Tij, NSE%etaVDDL1,
     &           NSE%epsVDDL1, NSE%lambdaVDDL1, NSE%alphaVDDL1,  
     &           NSE%elNumbr, SOL,err
     &         )
        enddo
        if(associated(STemp))     deallocate(STemp)
        if(associated(diffSTemp)) deallocate(diffSTemp)
        nullify(STemp)
        nullify(diffSTemp)
      endif
      err = OK()
      return
      end subroutine NSEDGSOLVER     
!======================================================================!
!                                                                      !
!======================================================================! 
      end module NS3DEquationsMod
      
      