      module MX3DEquationsMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use BlasAddonsMod
      use ElementMod
      use NodalInterpolationMod
      use VectorialInterpolationMod
      use MatrixMod
      use MeshMod
      use QuadratureMod
      use TimeSchemeMod
      use TransformMod
      use UserDefineMod
      use ServiceFunctionMod
      use MX3DPhysicsMod
      use MX3DResiduMod

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
!       type, public :: MXEData 
      type :: MXEData 
      private
! ELEMENT DE REFERENCE
      type(ElementData), pointer                :: ED          => NULL()

! MAILLLAGE 
      type(MeshData), pointer                   :: MD          => NULL()

! PROPRIETES PHYSIQUES
      type(MXPhysicsData), pointer              :: PD          => NULL()

! SCHEMA EN TEMPS
      type(TimeSchemeData), pointer             :: TSD         => NULL()

! QUADRATURE
      type(QuadratureData), pointer             :: QD          => NULL()

! POUR LA DERIVATION NUMERIQUE 
      double precision                          :: dU           = 0.0d0

! DONNEES DU PROBLEME
      character(len=32)                         :: problem      = ''
      
! STABILISATION
      logical                                   :: mixed        =.false.
      logical                                   :: regularized  =.false.
      double precision                          :: rparam       = 0.0d0
      
! IMPRESSION      
!       logical, dimension(12)                    :: OptVar       =.false.      

! APPROCHE WORKSPACE (IL FAUT EVITER DE FAIE (:) ET FAIRE (N:M))
! PHYSIQUE   
      double precision,dimension(3,3,MAXQUAD)             :: muk          
      double precision,dimension(3,3,MAXQUAD)             :: rhok         
      double precision,dimension(3,3,MAXQUAD)             :: epsk     
      double precision,dimension(MAXNBELDOF,3,3,MAXQUAD)  :: dmuk         
      double precision,dimension(MAXNBELDOF,3,3,MAXQUAD)  :: drhok        
      double precision,dimension(MAXNBELDOF,3,3,MAXQUAD)  :: depsk        

! INTERPOLATION
! LE CHAMP MAGNETIQUE
      double precision,dimension(MAXNBELDOF)       :: H          
      double precision,dimension(MAXNBELDOF)       :: Hi         
      double precision,dimension(MAXNBELDOF)       :: Hii        
      
      double precision,dimension(3,MAXQUAD)        :: Hk         
      double precision,dimension(3,3,MAXQUAD)      :: GradHk     
      double precision,dimension(3,MAXQUAD)        :: CurlHk     
                 
      double precision                             :: Hdt
      double precision,dimension(MAXNBELDOF)       :: dHdt       
      double precision,dimension(3,MAXQUAD)        :: dHkdt

! INTERPOLANT VECTORIEL
      type(VectInterp)                            :: HVI      
      integer                                     :: nbPsiH     = 0

      double precision, dimension(:,:,:), pointer :: PsiH       =>NULL()
      double precision, dimension(:,:,:), pointer :: BkPsiH     =>NULL()
      
      double precision, dimension(:,:,:), pointer :: CurlPsiH   =>NULL()
      double precision, dimension(:,:,:), pointer :: BkCurlPsiH =>NULL()

      double precision,dimension(:,:,:,:),pointer :: GradPsiH   =>NULL()
      double precision,dimension(:,:,:,:),pointer :: BkGradPsiH =>NULL()
      
! INTERPOLANT NODALE 
      type(NodalInterp)                           :: HNI      
      integer                                     :: nbPhiH     = 0

      double precision, dimension(:,:), pointer   :: PhiH       =>NULL()
      double precision,dimension(:,:,:),pointer   :: GradPhiH   =>NULL()
      double precision,dimension(:,:,:),pointer   :: BkGradPhiH =>NULL()

! LES MULTIPLICATEURS DE LAGRANGE
      double precision,dimension(MAXNBELDOF)      :: L 
      
      type(NodalInterp)                           :: LNI      
      integer                                     :: nbPhiL     = 0

      double precision, dimension(:,:), pointer   :: PhiL       =>NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiL   =>NULL()
      double precision,dimension(:,:,:),pointer   :: BkGradPhiL =>NULL()          
      
! SYSTEME LOCAL
      integer                                            :: NBELDOF
      double precision, dimension(MAXNBELDOF,MAXNBELDOF) :: elMat
      double precision, dimension(MAXNBELDOF)            :: elRHS
      integer, dimension(MAXNBELDOF)                     :: elnumbr

      integer                                      :: elNbVert  = 0
      double precision, dimension(3,MAXNBELDOF)    :: elVert    = 0.0d0
      integer, dimension(MAXNBELDOF)               :: elVertInd = 0
      integer                                      :: elNbEdge  = 0
      double precision, dimension(MAXNBELDOF)      :: elEdgeSign
      
      
      double precision, dimension(3)            :: elDim     = 0.0d0
      double precision, dimension(3,3)          :: Bk        = 0.0d0      
      
! INTEGRATION EN TEMPS
      logical                                   :: unsteady     =.false.
      character(len=8)                          :: TIMESCHEME   = ''     
      character(len=8)                          :: TIMESCHEME0  = ''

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
      
! CONNECTION A LA QUADRATURE 1D
      integer                                   :: nbQuad1D     = 0
      double precision, dimension(:,:), pointer :: Quad1D       =>NULL()
      double precision, dimension(:), pointer   :: Weight1D     =>NULL()
      double precision                          :: absJac1D     = 0      
      
! POINTS DE Quad SUR L'ELEMENT COURANT 
      double precision, dimension(3,MAXQUAD)    :: Quad3DK
      
! GESTION D'INITIALISATION
      logical                                   :: INITIALIZED  =.false.
      end type MXEData
           
!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
! ! FONCTIONS DE SERVICES INTERNES
!       private                                   :: MXEAssemblySetup
!       private                                   :: MXEReadSolution
! 
! ! DEFINITION DES PROBLEMES DE LA DYNAMIQUE DES FLUIDES
!       private                                   :: VectEddyCurrent

      contains
      

!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEInitialize
     &  (
     &  MXE, MD, ED, PD, TSD, QD, problem, du, precdeg, unsteady, 
     &  mixed, regularized, rparam, TimeScheme, ProjDim, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE 
      type(MeshData), pointer, intent(inout)          :: MD
      type(ElementData), pointer, intent(inout)       :: ED
      type(MXPhysicsData), pointer, intent(inout)     :: PD
      type(TimeSchemeData), pointer, intent(inout)    :: TSD
      type(QuadratureData), pointer, intent(inout)    :: QD
      character(len=*), intent(in)                    :: problem
      double precision, intent(in)                    :: du
      integer, intent(in)                             :: precdeg
      logical, intent(in)                             :: unsteady
      logical, intent(in)                             :: mixed
      logical, intent(in)                             :: regularized
      double precision, intent(in)                    :: rparam
      character(len=*), intent(in)                    :: TimeScheme
      integer, intent(out)                            :: ProjDim
      integer, intent(out)                            :: err

! VARIABLE(S)
      character(len=16)                         :: HPsiType
      character(len=16)                         :: HPhiType
      character(len=16)                         :: LPhiType  
      integer                                   :: material
      integer                                   :: nbElement
      logical, dimension(:), pointer            :: tocheck     => NULL()
      
      character(len=16)                         :: PQType
      double precision, dimension(MAXPARAM)     :: PQParam
      

      double precision                          :: ti
      double precision                          :: tf
      
      integer                                   :: i

      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = ''      
      
! INITIALISATION
      from = 'MXEInitialize'

! VERIFICATION 
      if(MXE%INITIALIZED)then
         err = FAILURE()
         message = 'module deja initialise'
         call WriteErrMessage(err, from, message)
         return
      endif

! CONNECTION AU MAILLAGE 
      if(associated(MD))then 
         if(isMeshInitialized(MD))then 
            MXE%MD => MD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Maillage non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Maillage => NULL()')
      endif
      
! TAILLE DE LA PROJECTION 
      ProjDim     = getMeshVarNbUnknown(MXE%MD,'L',err)
 
      
! CONNECTION A L'ELEMENT DE REFERENCE
      if(associated(ED))then 
         if(isElementInitialized(ED))then 
            MXE%ED => ED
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
         if(isMXPhysicsInitialized(PD))then 
            MXE%PD => PD
         else
            err     = FAILURE()
            message = 'Donnees physiques non initialisees'
            call WriteErrMessage(err, from, message)
         endif

! INITIALISATION DES MATERIAUX
         nbElement = getMeshNbElement(MD,err)
         i = getMeshNbMaterial(MD,err)
         allocate(tocheck(i), stat=err)
         if(err/=0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
         tocheck = .true.
         
         do i = 1, nbElement
            material   = getMeshMaterial(MD,i,err)
            if(tocheck(material))then
               tocheck(material) = .false.
! LA PERMEABILITE
               call PhysicalQuantity('MU',material,PQType,PQParam)
               call MXPhysicsSet(PD,'MU',material,PQType,PQParam,err)
               
! LA RESISTIVITE
               call PhysicalQuantity('RHO',material,PQType,PQParam)
               call MXPhysicsSet(PD,'RHO',material,PQType,PQParam,err)
               
! LA PERMITIVITE
               call PhysicalQuantity('EPS',material,PQType,PQParam)
               call MXPhysicsSet(PD,'EPS',material,PQType,PQParam,err)                              
            endif
         enddo 
         
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Donnees physiques => NULL()')
      endif
      
! CONNECTION A LA STRUCTURE D'INTEGRATION EN TEMPS
      if(associated(TSD))then 
         if(isTimeSchemeInitialized(TSD))then 
            MXE%TSD => TSD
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
            MXE%QD => QD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Quadrature non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Quadrature => NULL()')
      endif
      
! RECUPERATION DES INFOS NECESSAIRES
      MXE%nbQuad3D = getQuadNbPoint(MXE%QD, 3, err)
      call getQuadPoint(MXE%QD, 3, MXE%Quad3D,err)
      call getQuadWeight(MXE%QD, 3, MXE%Weight3D,err)

      MXE%nbQuad2D = getQuadNbPoint(MXE%QD, 2, err)
      call getQuadPoint(MXE%QD, 2, MXE%Quad2D,err)
      call getQuadWeight(MXE%QD, 2, MXE%Weight2D,err)
      
      MXE%nbQuad1D = getQuadNbPoint(MXE%QD, 1, err)
      call getQuadPoint(MXE%QD, 1, MXE%Quad1D,err)
      call getQuadWeight(MXE%QD, 1, MXE%Weight1D,err)

! PARAMETRE DU PROBLEME
      MXE%problem    = problem
      
! INTEGRATION EN TEMPS
      MXE%unsteady      = unsteady
      MXE%TIMESCHEME0   = TIMESCHEME
      MXE%TIMESCHEME    = TIMESCHEME
      
! STABILISATION
      MXE%mixed         = mixed
      MXE%regularized   = regularized
      MXE%rparam        = rparam
      
! ADIMENSIONALISATION
!       MXE%AdimCoeff = 1.0d0
      
! IMPRESSION DES VARIABLES OPTIONNELLES
!       MXE%OptVar = .false.
 
! DERIVATION DE GATEAUX
      MXE%dU = dU

! ALLOCATION DES TABLES NECESSAIRE POUR LA CONSTRUCTION DES RESIDUS
! CORRESPONANCE SYSTEME GLOBAL-LOCAL
      MXE%elNbVert = getElNbVert(MXE%ED,err) 
      MXE%elNbEdge = getElNbEdge(MXE%ED,err)
      MXE%NBELDOF  = getVarNBELDOF(MXE%ED,'',err)
          
! INITIALISATION DES INTERPOLANTs
      if(getVarDOF(MXE%ED,'H',err) > 0)then 
         HPsiType = getVarInterpType(MXE%ED,'H',err)      
         call newVI(MXE%HVI, MXE%Quad3D, MXE%nbQuad3D, HPsiType, err)
      endif
      
! INITIALISATION DE L'INTERPOLANT
      if(getVarDOF(MXE%ED,'H1',err) > 0)then 
         HPhiType = getVarInterpType(MXE%ED,'H1',err)
         call newNI(MXE%HNI, MXE%Quad3D, MXE%nbQuad3D, HPhiType, err) 
      endif

! INITIALISATION DE L'INTERPOLANT
      if(getVarDOF(MXE%ED,'L',err) > 0)then 
         LPhiType = getVarInterpType(MXE%ED,'L',err)
         call newNI(MXE%LNI, MXE%Quad3D, MXE%nbQuad3D, LPhiType, err)
      endif

! DOIT ETRE A LA FIN DES ALLOCATION
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif 
     
      MXE%INITIALIZED   = .true.     
     
      err = OK()
      return
      end subroutine MXEInitialize
 !======================================================================!
!                                                                      !
!======================================================================!
      logical function isMXEInitialize(MXE)
      implicit none
! ARGUMENT(S)
      type(MXEData), intent(in)                 :: MXE

      isMXEInitialize = MXE%INITIALIZED
      return
      end function isMXEInitialize     
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine MXEFinalize(MXE,err)
      implicit none
! ARGUMENT(S)
      type(MXEData), intent(inout)              :: MXE
      integer, intent(out)                      :: err


! VERIFICATION
      if(.not. MXE%INITIALIZED)then
         err = OK()
         return
      endif
      
      call delVI(MXE%HVI, err)
      call delNI(MXE%LNI, err)
      call delNI(MXE%HNI, err)
      
      nullify(MXE%ED)
      nullify(MXE%MD)
      nullify(MXE%PD)
      nullify(MXE%TSD)
      nullify(MXE%QD)
      
      nullify(MXE%Quad3D)
      nullify(MXE%Weight3D)
      nullify(MXE%Quad2D)
      nullify(MXE%Weight2D)
      nullify(MXE%Quad1D)
      nullify(MXE%Weight1D)

      nullify(MXE%PsiH) 
      nullify(MXE%BkPsiH)      
      nullify(MXE%GradPsiH)
      nullify(MXE%BkGradPsiH)
      nullify(MXE%CurlPsiH)
      nullify(MXE%BkCurlPsiH)
      
      nullify(MXE%GradPhiL)
      nullify(MXE%BkGradPhiL)
      
      nullify(MXE%PhiH)
      nullify(MXE%GradPhiH)
      nullify(MXE%BkGradPhiH)
      
      MXE%INITIALIZED = .false.

      err = OK()
      return
      end subroutine MXEFinalize    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NodalDebitAssembly(MXE,time,SOL,PERM,AMat,PMat,RHS,err)
      implicit none 
! ARGHMENT(S)
      type(MXEData), intent(inout)                 :: MXE
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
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
      integer, dimension(:), pointer            :: Qnumbr      => NULL()
      integer                                   :: QNbNode     = 0 
      integer                                   :: QNbData     = 0

      integer                                   :: AMatDim     = 0
      
      integer, dimension(:,:), pointer          :: SurfElTag   => NULL()
      integer, dimension(:), pointer            :: QDataList   => NULL()

      type(NodalInterp)                         :: HNI
      double precision,dimension(:,:,:),pointer :: BkGradPhiH  => NULL()
      double precision, dimension(:,:), pointer :: Coord       => NULL()
      double precision, dimension(:,:), pointer :: Quad2D3D    => NULL()
      double precision, dimension(:,:), pointer :: NxCurlH     => NULL()
      double precision, dimension(3,3)          :: triaVert
      double precision, dimension(3,4)          :: tetraVert
      double precision                          :: AreaJac
      character(len=16)                         :: HPhiType
      integer                                   :: nbPhiH
      integer                                   :: tag
      integer                                   :: flag
      double precision                          :: Qx
      double precision, dimension(16)           :: Q
      double precision, dimension(3)            :: Nx
      double precision                          :: jac

! CE N'EST PAS SHPER SEXY, MAIS C'EST LA MEILLEHRE IDEE QHE J'AI POHR 
! LE MOMENT.

! AJout DES TERMES LIES AHX MHLTIPLICATEHRS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCHPERATION DE DONNEES DH MAILLAGE
!       nbHnknown  = getMeshVarNbHnknown(MXE%MD,'',err)
      AMatDim    = getColDim(AMat)
      QNbNode    = getMeshVarNbDOF(MXE%MD, 'Q', err)
      QNbData    = GetMeshDebitNbData(MXE%MD)

      call getMeshVarnumbr(MXE%MD, 'Q', Qnumbr, err)
      call getMeshCoord(MXE%MD, Coord, err)
      
      call getMeshSurfElTag(MXE%MD, SurfElTag, err)
      call getMeshDebitData(MXE%MD, QDataList, err)

! ALLOCATION
      HPhiType = getVarInterpType(MXE%ED,'H1',err)

      allocate(Quad2D3D(3,MXE%nbQuad2D), stat=err)
      if(err==0) call newNI(HNI, Quad2D3D, MXE%nbQuad2D, HPhiType, err)
      nbPhiH = getNbNi(HNI)
      if(err == 0) allocate(NxCurlH(nbPhiH,3), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DebitAssembly')
         return
      endif


      Q      = 0.0d0

      do m = 1, QNbData
! LECTHRE DES DONNEES 
         QData = SurfElTag(1:5,QDataList(m))
         triaVert(:,1) = Coord(:,QData(1))
         triaVert(:,2) = Coord(:,QData(2))
         triaVert(:,3) = Coord(:,QData(3))
         e    = QData(4)
         tag  = QData(5)

! RECCHPERATION DES INFORMATIONS DE L'ELEMENT E
         call getMeshElnumbr(MXE%MD, e, MXE%elnumbr, err)
         call getMeshElVertex(MXE%MD, e, MXE%elVert, err)
         call BkMat(MXE%elVert, MXE%Bk, jac, err)

! PREPARATION DE L'INTEGRATIONO
         tetraVert = MXE%elVert(:,1:4)
         AreaJac   = AreaJacobian(triaVert)

! TRANSFERE DES POINTS DE QHad DH TRIANGLE DE REFERENCE DANS LE 
! TETRAEDRE DE REFERENCE ET EVALHATION DES FONCTIONS TESTS EN CES 
! POINTS.
         call coord2DCoord3D
     &   (
     &   MXE%Quad2D, MXE%nbQuad2D, triaVert, tetraVert, Quad2D3D, err
     &   )
         call evalNIGrad(HNI, Quad2D3D, MXE%nbQuad2D, err)
         call evalBkNIGrad(MXE%HNI, MXE%Bk, err)
         call getBkNIGrad(MXE%HNI, BkGradPhiH, err)
         
         Qx = Debit(tag, time, Nx, flag)
         Q(flag) = Qx

! INTEGRATION
         NxCurlH = 0.0d0
         do k = 1, MXE%nbQuad2D
            NxCurlH(1:nbPhiH,1) = NxCurlH(1:nbPhiH,1)
     &                         + (Nx(2)*BkGradPhiH(1:nbPhiH,3,k)
     &                         -  Nx(3)*BkGradPhiH(1:nbPhiH,2,k))
     &                          *MXE%Weight2D(k)

            NxCurlH(1:nbPhiH,2) = NxCurlH(1:nbPhiH,2)
     &                         + (Nx(1)*BkGradPhiH(1:nbPhiH,3,k)
     &                         -  Nx(3)*BkGradPhiH(1:nbPhiH,1,k))
     &                          *MXE%Weight2D(k)

            NxCurlH(1:nbPhiH,3) = NxCurlH(1:nbPhiH,3)
     &                         + (Nx(1)*BkGradPhiH(1:nbPhiH,2,k)
     &                         -  Nx(2)*BkGradPhiH(1:nbPhiH,1,k))
     &                          *MXE%Weight2D(k)
         enddo
         NxCurlH(1:nbPhiH,:) = NxCurlH(1:nbPhiH,:)*AreaJac 

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = Qnumbr(flag)
         pnumi = PERM(numi)

! AJout DE KDH ET KDHT AH SYSTEME GLOBAL
         do n = 1, nbPhiH
            do i = 1, 3
               numj  = MXE%elnumbr((i-1)*nbPhiH + n)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)

                  call addMat(AMat, pnumi, pnumj, NxCurlH(n,i), err)
                  if(err /= OK()) stop
                  
                  call addMat(AMat, pnumj, pnumi, NxCurlH(n,i), err)
                  if(err /= OK()) stop

                  RHS(pnumj) = RHS(pnumj) - SOL(numi)*NxCurlH(n,i)
               endif
               RHS(pnumi) = RHS(pnumi) - SOL(numj)*NxCurlH(n,i)
            enddo
         enddo         
      enddo 

      do m = 1, QNbNode
! IMPOSITION DES DEBITS
         numi  = Qnumbr(m)
         pnumi = PERM(numi)
         RHS(pnumi) = RHS(pnumi) + Q(m)
      enddo

      deallocate(Quad2D3D)
      nullify(Quad2D3D)

      deallocate(NxCurlH)
      nullify(NxCurlH)

      call delNI(HNI, err)

      err = OK()
      return
      end subroutine NodalDebitAssembly  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectDebitAssembly(MXE,time,SOL,PERM,AMat,PMat,RHS,err)
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                 :: MXE
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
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

      type(VectInterp)                          :: HVI
      double precision,dimension(:,:,:),pointer :: BkCurlPsiH  => NULL()
      double precision, dimension(:,:), pointer :: Coord       => NULL()
      double precision, dimension(:,:), pointer :: Quad2D3D    => NULL()
      double precision, dimension(:), pointer   :: NxCurlH     => NULL()
      double precision, dimension(3,3)          :: triaVert
      double precision, dimension(3,4)          :: tetraVert
      double precision                          :: AreaJac
      double precision                          :: jac
      character(len=16)                         :: HPsiType
      integer                                   :: nbPsiH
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
!       nbUnknown  = getMeshVarNbUnknown(MXE%MD,'',err)
      AMatDim    = getColDim(AMat)
      QNbNode    = getMeshVarNbDOF(MXE%MD, 'Q', err)
      QNbData    = GetMeshDebitNbData(MXE%MD)

      call getMeshVarNumbr(MXE%MD, 'Q', QNumbr, err)
      call getMeshCoord(MXE%MD, Coord, err)
      
      call getMeshSurfElTag(MXE%MD, SurfElTag, err)
      call getMeshDebitData(MXE%MD, QDataList, err)

! ALLOCATION
      HPsiType = getVarInterpType(MXE%ED,'H',err)

      allocate(Quad2D3D(3,MXE%nbQuad2D), stat=err)
      if(err==0) call newVI(HVI, Quad2D3D, MXE%nbQuad2D, HPsiType, err)
      nbPsiH = getNbVI(HVI)
      
      if(err == 0) allocate(NxCurlH(nbPsiH), stat=err)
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
         call getMeshElNumbr(MXE%MD, e, MXE%elNumbr, err)
         call getMeshElVertex(MXE%MD, e, MXE%elVert, err)
         call getMeshElVertInd(MXE%MD,e,MXE%elVertInd,err)
         
! LA MATRICE DE TRANSFORMATION DES DERIVEES
         call BkMat(MXE%elVert, MXE%Bk, jac, err)
! PREPARATION DE L'INTEGRATIONO
         tetraVert = MXE%elVert(1:3,1:4)
         AreaJac   = AreaJacobian(triaVert)

! TRANSFERE DES POINTS DE Quad DU TRIANGLE DE REFERENCE DANS LE 
! TETRAEDRE DE REFERENCE ET EVALUATION DES FONCTIONS TESTS EN CES 
! POINTS.
         call coord2DCoord3D
     &   (
     &   MXE%Quad2D, MXE%nbQuad2D, triaVert, tetraVert, Quad2D3D, err
     &   )
         call evalVICurl(HVI, Quad2D3D, MXE%nbQuad2D, err)
         
! TRANSFORMATION DES INTERPOLANTS
         MXE%elEdgeSign(1:MXE%elNbEdge) = 
     &   EdgeVectSign(MXE%ED,MXE%elVertInd)
     
         call evalBkVICurl(MXE%HVI, MXE%Bk, MXE%elEdgeSign, err)
         call getBkVICurl(MXE%HVI, BkCurlPsiH, err)        
         
         Qx = Debit(tag, time, Nx, flag)
         Q(flag) = Qx
! INTEGRATION
         NxCurlH = 0.0d0
         do k = 1, MXE%nbQuad2D
            NxCurlH(1:nbPsiH) = NxCurlH(1:nbPsiH)
     &                       + (Nx(1)*BkCurlPsiH(1:nbPsiH,1,k)
     &                       +  Nx(2)*BkCurlPsiH(1:nbPsiH,2,k)
     &                       +  Nx(3)*BkCurlPsiH(1:nbPsiH,3,k))
     &                       * MXE%Weight2D(k)
         enddo
         NxCurlH(1:nbPsiH) = NxCurlH(1:nbPsiH)*AreaJac
                  
! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = QNumbr(flag)
         pnumi = PERM(numi)

! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
         do n = 1, nbPsiH
            numj  = MXE%elNumbr(n)

            if(numj <= AMatDim)then
               pnumj = PERM(numj)

               call addMat(AMat, pnumi, pnumj, NxCurlH(n), err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, NxCurlH(n), err)
               if(err /= OK()) stop

               RHS(pnumj) = RHS(pnumj) - SOL(numi)*NxCurlH(n)
            endif
            RHS(pnumi) = RHS(pnumi) - SOL(numj)*NxCurlH(n)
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

      deallocate(NxCurlH)
      nullify(NxCurlH)

      call delVI(HVI, err)

      err = OK()

      return
      end subroutine VectDebitAssembly  
!======================================================================!
!                                                                      !
!======================================================================!
!       subroutine VectCurrentAssembly(MXE,time,SOL,PERM,AMat,RHS,err)
!       implicit none 
! ! ARGUMENT(S)
!       type(MXEData), intent(inout)                 :: MXE
!       double precision, intent(in)                 :: time
!       double precision, dimension(:), intent(in)   :: SOL
!       integer, dimension(:), intent(in)            :: PERM
!       type(Matrix), intent(inout)                  :: AMat
!       double precision, dimension(:), intent(inout):: RHS
!       integer, intent(out)                         :: err
! 
! ! VARIABLES
!       integer                                   :: i            = 0
!       integer                                   :: e            = 0
!       integer                                   :: k            = 0
!       integer                                   :: m            = 0
!       integer                                   :: n            = 0
!       integer                                   :: numi         = 0
!       integer                                   :: numj         = 0
!       integer                                   :: pnumi        = 0
!       integer                                   :: pnumj        = 0
! 
!       integer, dimension(5)                     :: IData       = 0
!       integer, dimension(:), pointer            :: INumbr      => NULL()
!       integer                                   :: INbNode     = 0 
!       integer                                   :: INbData     = 0
! 
!       integer                                   :: AMatDim     = 0
!       
!       integer, dimension(:,:), pointer          :: SurfElTag   => NULL()
!       integer, dimension(:), pointer            :: IDataList   => NULL()
! 
!       type(VectInterp)                          :: HVI
!       double precision,dimension(:,:,:),pointer :: BkCurlPsiH  => NULL()
!       double precision, dimension(:,:), pointer :: Coord       => NULL()
!       double precision, dimension(:,:), pointer :: Quad2D3D    => NULL()
!       double precision, dimension(:), pointer   :: NxCurlH      => NULL()
!       double precision, dimension(3,3)          :: triaVert
!       double precision, dimension(3,4)          :: tetraVert
!       double precision, dimension(3)            :: vect
!       double precision, dimension(3)            :: normal
!       double precision                          :: AreaJac
!       double precision                          :: jac
!       character(len=16)                         :: HPsiType
!       integer                                   :: nbPsiH
!       integer                                   :: tag
!       integer                                   :: flag
!       double precision                          :: Ic
!       double precision, dimension(3)            :: Nx
! 
! ! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE IUE J'AI POUR 
! ! LE MOMENT.
! 
! ! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! ! GLOBALE.
! 
! ! RECCUPERATION DE DONNEES DU MAILLAGE
! !       nbUnknown  = getMeshVarNbUnknown(MXE%MD,'',err)
!       AMatDim    = getColDim(AMat)
!       INbNode    = getMeshVarNbDOF(MXE%MD, 'I', err)
!       INbData    = GetMeshCurrentNbData(MXE%MD)
! 
!       call getMeshVarNumbr(MXE%MD, 'I', INumbr, err)
!       call getMeshCoord(MXE%MD, Coord, err)
!       
!       call getMeshSurfElTag(MXE%MD, SurfElTag, err)
!       call getMeshCurrentData(MXE%MD, IDataList, err)
! 
! ! ALLOCATION
!       HPsiType = getVarInterpType(MXE%ED,'H',err)
! 
!       allocate(Quad2D3D(3,MXE%nbQuad2D), stat=err)
!       if(err==0) call newVI(HVI, Quad2D3D, MXE%nbQuad2D, HPsiType, err)
!       nbPsiH = getNbVI(HVI)
!       
!       if(err == 0) allocate(NxCurlH(nbPsiH), stat=err)
!       if(err/=0)then
!          err = MEMORY_ERR()
!          call WriteErrMessage(err, 'CurrentAssembly')
!          return
!       endif
! 
!       do m = 1, INbData
! ! LECTURE DES DONNEES 
!          IData = SurfElTag(1:5,IDataList(m))
!          triaVert(:,1) = Coord(:,IData(1))
!          triaVert(:,2) = Coord(:,IData(2))
!          triaVert(:,3) = Coord(:,IData(3))
!          e    = IData(4)
!          tag  = IData(5)
! 
! ! RECCUPERATION DES INFORMATIONS DE L'ELEMENT E
!          call getMeshElNumbr(MXE%MD, e, MXE%elNumbr, err)
!          call getMeshElVertex(MXE%MD, e, MXE%elVert, err)
!          call getMeshElVertInd(MXE%MD,e,MXE%elVertInd,err)
!          
! ! LA MATRICE DE TRANSFORMATION DES DERIVEES
!          call BkMat(MXE%elVert, MXE%Bk, jac, err)
! ! PREPARATION DE L'INTEGRATIONO
!          tetraVert = MXE%elVert(1:3,1:4)
!          AreaJac   = AreaJacobian(triaVert)
! 
! ! TRANSFERE DES POINTS DE Quad DU TRIANGLE DE REFERENCE DANS LE 
! ! TETRAEDRE DE REFERENCE ET EVALUATION DES FONCTIONS TESTS EN CES 
! ! POINTS.
!          call coord2DCoord3D
!      &   (
!      &   MXE%Quad2D, MXE%nbQuad2D, triaVert, tetraVert, Quad2D3D, err
!      &   )
!          call evalVICurl(HVI, Quad2D3D, MXE%nbQuad2D, err)
!          
! ! TRANSFORMATION DES INTERPOLANTS
!          MXE%elEdgeSign(1:MXE%elNbEdge) = 
!      &   EdgeVectSign(MXE%ED,MXE%elVertInd)
!      
!          call evalBkVICurl(MXE%HVI, MXE%Bk, MXE%elEdgeSign, err)
!          call getBkVICurl(MXE%HVI, BkCurlPsiH, err)        
!          
!          Ix = Current(tag, time, Nx, flag)
!          I(flag) = Ix
! ! INTEGRATION
!          NxCurlH = 0.0d0
!          do k = 1, MXE%nbQuad2D
!             NxCurlH(1:nbPsiH) = NxCurlH(1:nbPsiH)
!      &                       + (Nx(1)*BkCurlPsiH(1:nbPsiH,1,k)
!      &                       +  Nx(2)*BkCurlPsiH(1:nbPsiH,2,k)
!      &                       +  Nx(3)*BkCurlPsiH(1:nbPsiH,3,k))
!      &                       * MXE%Weight2D(k)
!          enddo
!          NxCurlH(1:nbPsiH) = NxCurlH(1:nbPsiH)*AreaJac
!                   
! ! IMPOSITION DES CONDITIONS DIRECTIONNELLES
!          numi  = INumbr(flag)
!          pnumi = PERM(numi)
! 
! ! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
!          do n = 1, nbPsiH
!             numj  = MXE%elNumbr(n)
! 
!             if(numj <= AMatDim)then
!                pnumj = PERM(numj)
! 
!                call addMat(AMat, pnumi, pnumj, NxCurlH(n), err)
!                if(err /= OK()) stop
!                
!                call addMat(AMat, pnumj, pnumi, NxCurlH(n), err)
!                if(err /= OK()) stop
! 
!                RHS(pnumj) = RHS(pnumj) - SOL(numi)*NxCurlH(n)
!             endif
!             RHS(pnumi) = RHS(pnumi) - SOL(numj)*NxCurlH(n)
!          enddo 
!          ! IMPOSITION DES CurrentS
!          numi  = INumbr(m)
!          pnumi = PERM(numi)
!          RHS(pnumi) = RHS(pnumi) + I(m)        
!       enddo 
! 
!       deallocate(Quad2D3D)
!       nullify(Quad2D3D)
! 
!       deallocate(NxCurlH)
!       nullify(NxCurlH)
! 
!       call delVI(HVI, err)
! 
!       err = OK()
! 
!       return
!       end subroutine VectCurrentAssembly  
!======================================================================!
!                                                                      !
!======================================================================!

!                     DEFINITION DES PTOBLEMES                         !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEAssemblySetup
     &  (
     &  MXE, e, time, SOL, SOLi, SOLii, PERM, diff, dSOL, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                 :: MXE
      integer, intent(in)                          :: e
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      double precision, dimension(:), intent(in)   :: SOLi
      double precision, dimension(:), intent(in)   :: SOLii
      integer, dimension(:), intent(in)            :: PERM
      logical, intent(in)                          :: diff
      double precision, dimension(:), intent(inout):: dSOL 
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: n
      integer                                   :: k
      integer                                   :: material
      integer                                   :: idum
      integer                                   :: LBND, UBND
      integer                                   :: HNBELDOF
      integer                                   :: HiNBELDOF
      integer                                   :: LNBELDOF
      integer                                   :: NBELDOF
      double precision                          :: jac
      
! COEFFICIENTS D'ADIMENSIONALISATION
      double precision, dimension(16)           :: A

! VERIFICATION
      if(.not. MXE%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'MXEAssemblySetup')
         return
      endif 

! PREPARATION DES DONNEES DE MXE POUR LES CALCULS SUR LE E-IEME ELEMENT

! LBND = LOWER BOUND (LBOUND EST UN MOT RESERVE PAR LE LANGAGE) 
! UBND = UPPER BOUND (UBOUND EST UN MOT RESERVE PAR LE LANGAGE)

! ON VA CHERCHER LA NUMEROTATION LOCALE
      call getMeshElNumbr(MXE%MD,e,MXE%elNumbr, err)
      call getMeshElVertex(MXE%MD,e,MXE%elVert,err)
      call getMeshElVertInd(MXE%MD,e,MXE%elVertInd,err)
      
      NBELDOF  = getVarNBELDOF(MXE%ED,'',err)   

! LA MATRICE DE TRANSFORMATION DES DERIVEES
      call BkMat(MXE%elVert, MXE%Bk, jac, err)

! POUR L'INTEGRATION NUMERIQUE
      MXE%absJac3D = abs(jac)

! CALCULE DE LA TAILLE DE L'ELEMENT E
      call elDimension(MXE%ED, MXE%elVert, MXE%elDim, err)

!                     PREPARATION DES VARIABLES

!----------------------------------------------------------------------!
!                       LE CHAMP MAGNETIQUE (VECTORIEL)
      if(getVarDOF(MXE%ED, 'H', err) > 0)then      
! L'ORIENTATION DES ARRETES
         MXE%elEdgeSign(1:MXE%elNbEdge) = 
     &   EdgeVectSign(MXE%ED,MXE%elVertInd)

! NOMBRE DE DDL
         HNBELDOF = getVarNBELDOF(MXE%ED,'H',err)
! LES COEFFICIENTS 
         call getElVarCoef(MXE%ED,'H',MXE%elNumbr,SOL,MXE%H,err)

! TRANSFORMATION DES INTERPOLANTS
         call evalBkVI(MXE%HVI, MXE%Bk, MXE%elEdgeSign, err)
!       call evalBkVIGrad(MXE%HVI, MXE%Bk, MXE%elEdgeSign, err)
         call evalBkVICurl(MXE%HVI, MXE%Bk, MXE%elEdgeSign, err)

         call getBkVI(MXE%HVI, MXE%BkPsiH, err)
!       call getBkVIGrad(MXE%HVI, MXE%BkGradPsiH, err)
         call getBkVICurl(MXE%HVI, MXE%BkCurlPsiH, err)

         MXE%nbPsiH = getNbVI(MXE%HVI)

! CAS TRANSITOIRE
         if(MXE%unsteady)then
            call getElVarCoef(MXE%ED,'H',MXE%elNumbr,SOLi,MXE%Hi,err)

            if(trim(MXE%TIMESCHEME) == 'BDF2' .or.
     &         trim(MXE%TIMESCHEME) == 'ABDF2')then
               call getElVarCoef
     &         (
     &         MXE%ED,'H',MXE%elNumbr,SOLii,MXE%Hii,err
     &         )
            endif

! COEFFICIENTS DE LA DERIVEE NUMERIQUE EN TEMPS
            call TimeDiff
     &      (
     &      MXE%TSD, HNBELDOF, MXE%H, MXE%Hi, MXE%Hii, MXE%TIMESCHEME, 
     &      MXE%DHDT, MXE%Hdt, err
     &      )

! INTERPOLATION DE LA DERIVEE 
            call InterpBkVI(MXE%HVI,MXE%dHdt,MXE%dHkdt,err)
         endif

! INTERPOLATION DE h EN TOUT POINT DE Quad
         call InterpBkVI(MXE%HVI, MXE%H, MXE%Hk, err)

! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
         call InterpBkVICurl(MXE%HVI,MXE%H,MXE%CurlHk,err)
      endif
      
!----------------------------------------------------------------------!
!                       LE CHAMP MAGNETIQUE (NODALE)
      if(getVarDOF(MXE%ED, 'H1', err) > 0)then  
         HNBELDOF = getVarNBELDOF(MXE%ED,'H1',err)
         MXE%nbPhiH = getNbNI(MXE%HNI)
         
! LES COEFFICIENTS 
         i = 1
         j = MXE%nbPhiH
         call getElVarCoef(MXE%ED,'H1',MXE%elNumbr,SOL,MXE%H(i:j),err)
         
         i =   MXE%nbPhiH + 1
         j = 2*MXE%nbPhiH
         call getElVarCoef(MXE%ED,'H2',MXE%elNumbr,SOL,MXE%H(i:j),err)
         
         i = 2*MXE%nbPhiH + 1
         j = 3*MXE%nbPhiH
         call getElVarCoef(MXE%ED,'H3',MXE%elNumbr,SOL,MXE%H(i:j),err)


! TRANSFORMATION DES INTERPOLANTS
         call evalBkNIGrad(MXE%HNI, MXE%Bk, err)
         call getNI(MXE%HNI, MXE%PhiH, err)
         call getBkNIGrad(MXE%HNI, MXE%BkGradPhiH, err)

! CAS TRANSITOIRE
         if(MXE%unsteady)then
            i = 1
            j = MXE%nbPhiH
            call getElVarCoef
     &      (
     &      MXE%ED, 'H1', MXE%elNumbr, SOLi, MXE%Hi(i:j), err
     &      )
         
            i =   MXE%nbPhiH + 1
            j = 2*MXE%nbPhiH
            call getElVarCoef
     &      (
     &      MXE%ED, 'H2', MXE%elNumbr, SOLi, MXE%Hi(i:j), err
     &      )
         
            i = 2*MXE%nbPhiH + 1
            j = 3*MXE%nbPhiH
            call getElVarCoef
     &      (
     &      MXE%ED, 'H3', MXE%elNumbr, SOLi, MXE%Hi(i:j), err
     &      )

            if(trim(MXE%TIMESCHEME) == 'BDF2' .or.
     &         trim(MXE%TIMESCHEME) == 'ABDF2')then
               i = 1
               j = MXE%nbPhiH
               call getElVarCoef
     &         (
     &         MXE%ED, 'H1', MXE%elNumbr, SOLii, MXE%Hii(i:j), err
     &         )
         
               i =   MXE%nbPhiH + 1
               j = 2*MXE%nbPhiH
               call getElVarCoef
     &         (
     &         MXE%ED, 'H2', MXE%elNumbr, SOLii, MXE%Hii(i:j), err
     &         )
         
               i = 2*MXE%nbPhiH + 1
               j = 3*MXE%nbPhiH
               call getElVarCoef
     &         (
     &         MXE%ED, 'H3', MXE%elNumbr, SOLii, MXE%Hii(i:j), err
     &         )
            endif

! COEFFICIENTS DE LA DERIVEE NUMERIQUE EN TEMPS
            call TimeDiff
     &      (
     &      MXE%TSD, 3*MXE%nbPhiH, MXE%H, MXE%Hi, MXE%Hii, 
     &      MXE%TIMESCHEME, MXE%DHDT, MXE%Hdt, err
     &      )

! INTERPOLATION DE LA DERIVEE 
            call VectInterpNI(MXE%HNI,MXE%dHdt,MXE%dHkdt,err)
         endif

! INTERPOLATION DE h EN TOUT POINT DE Quad
         call VectInterpNI(MXE%HNI, MXE%H, MXE%Hk, err)

! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
         call VectInterpBkNIGrad(MXE%HNI, MXE%H, MXE%GradHk, err)            
      endif
      
!----------------------------------------------------------------------!
!                   LES MULTIPLICATEURS DE LAGRANGE
      if(getVarDOF(MXE%ED, 'L', err) > 0)then           
         LNBELDOF = getVarNBELDOF(MXE%ED,'L',err)
! LES COEFFICIENTS 
         call getElVarCoef(MXE%ED,'L',MXE%elNumbr,SOL,MXE%L,err)

! TRANSFORMATION DES INTERPOLANTS
         call getNI(MXE%LNI, MXE%PhiL, err)
         call evalBkNIGrad(MXE%LNI, MXE%Bk, err)
         call getBkNIGrad(MXE%LNI, MXE%BkGradPhiL, err)
         MXE%nbPhiL = getNbNI(MXE%LNI)
      endif      

!----------------------------------------------------------------------!
!                       PRORIETES PHYSIQUES 

      material = getMeshMaterial(MXE%MD,e,err)

      call MXPermeability(MXE%PD, material, MXE%nbQuad3D, MXE%muk, err)
      call MXResistivity(MXE%PD,material, MXE%nbQuad3D, MXE%rhok,err)

      if(diff)then
         idum = MAX(MXE%nbPsiH, MXE%nbPhiH)
         call MXDPermeability
     &   (
     &   MXE%PD, material, idum, MXE%nbQuad3D, MXE%dmuk, MXE%dU, err
     &   )
         call MXDResistivity
     &   (
     &   MXE%PD, material, idum, MXE%nbQuad3D, MXE%drhok, MXE%dU, err
     &   )
      endif

! !----------------------------------------------------------------------!
! ! LE TERME DE FORCE 
! 
! ! EVALUATION DES POINTS DE Quad SUR L'ELEMENT COURANT
!       call coord2CoordK
!      &  ( 
!      &  MXE%Quad3D, MXE%nbQuad3D, MXE%elVert, MXE%Quad3DK, err
!      &  )

!----------------------------------------------------------------------!

! REMISE A ZERO DE LA MATRICE ET DU MEMBRE DE DROITE ELEMENTAIRE  
      do i = 1, NBELDOF
         call DZEROS(NBELDOF, MXE%elMat(1:NBELDOF,i))
      enddo
      call DZEROS(NBELDOF, MXE%elRHS)

      err = OK()
      return
      end subroutine MXEAssemblySetup
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  VectEddyCurrent(MXE, time, buildmat, diff, err)
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)              :: MXE
      double precision, intent(in)              :: time
      logical, intent(in)                       :: buildMat
      logical, intent(in)                       :: diff
      integer, intent(out)                      :: err


! CONSTRUCTION DE LA MATRICE ELEMENTAIRE 
      call VectCurlCurlH
     &  (
     &  MXE%ED, MXE%H, MXE%BkCurlPsiH, MXE%CurlHk, MXE%nbPsiH, MXE%rhok, 
     &  MXE%drhok, MXE%nbQuad3D, MXE%Weight3D, MXE%absJac3D, 
     &  buildMat, diff, MXE%elMat, MXE%elRHS, err
     &  )
     
! STABILISATIONS
      if(MXE%mixed)then
         call VectMixedH
     &   (
     &   MXE%ED, MXE%H, MXE%BkPsiH, MXE%Hk, MXE%nbPsiH, MXE%L, 
     &   MXE%BkGradPhiL, MXE%nbPhiL, MXE%muk, MXE%dmuk,  MXE%nbQuad3D,  
     &   MXE%Weight3D, MXE%absJac3D, buildMat, diff, MXE%elMat, 
     &   MXE%elRHS, err
     &   )
      endif
      
      if(MXE%regularized)then
         call VectRegularizedH
     &   (
     &   MXE%ED, MXE%H, MXE%BkPsiH, MXE%nbPsiH, MXE%rparam, 
     &   MXE%nbQuad3D, MXE%Weight3D, MXE%absJac3D, buildMat, diff, 
     &   MXE%elMat, MXE%elRHS, err
     &   )
      endif

! LE TERME TRANSITOIRE
      if(MXE%unsteady) then
         call VectMassH
     &   (
     &   MXE%ED, MXE%dHdt, MXE%BkPsiH, MXE%dHkdt, MXE%nbPsiH, MXE%Hdt, 
     &   MXE%muk, MXE%dmuk, MXE%nbQuad3D, MXE%Weight3D, MXE%absJac3D, 
     &   buildMat, diff, MXE%elMat, MXE%elRHS, err
     &   )      
      endif

      err = OK()
      return
      end subroutine VectEddyCurrent
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  NodalEddyCurrent(MXE, time, buildmat, diff, err)
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)              :: MXE
      double precision, intent(in)              :: time
      logical, intent(in)                       :: buildMat
      logical, intent(in)                       :: diff
      integer, intent(out)                      :: err


! CONSTRUCTION DE LA MATRICE ELEMENTAIRE 
      call NodalCurlCurlH
     &  (
     &  MXE%ED, MXE%H, MXE%BkGradPhiH, MXE%GradHk, MXE%nbPhiH, MXE%rhok, 
     &  MXE%drhok, MXE%nbQuad3D, MXE%weight3D, MXE%absJac3D, buildMat, 
     &  diff, MXE%elMat, MXE%elRHS, err
     &  )
     
! STABILISATIONS
      if(MXE%mixed)then
         call NodalMixedH
     &   (
     &   MXE%ED, MXE%H, MXE%PhiH, MXE%Hk, MXE%nbPhiH, MXE%L, 
     &   MXE%BkGradPhiL, MXE%nbPhiL, MXE%muk, MXE%dmuk, MXE%nbQuad3D, 
     &   MXE%weight3D, MXE%absJac3D, buildMat, diff, MXE%elMat, 
     &   MXE%elRHS, err
     &   )
      endif
      
      if(MXE%regularized)then
         call NodalRegularizedH
     &   (
     &   MXE%ED, MXE%H, MXE%PhiH, MXE%nbPhiH, MXE%rparam, MXE%nbQuad3D, 
     &   MXE%weight3D, MXE%absJac3D, buildMat, diff, MXE%elMat, 
     &   MXE%elRHS, err
     &   )
      endif

! LE TERME TRANSITOIRE
      if(MXE%unsteady) then
         call NodalMassH
     &   (
     &   MXE%ED, MXE%dHdt, MXE%PhiH, MXE%DHkDt, MXE%nbPhiH, MXE%Hdt, 
     &   MXE%muk, MXE%dmuk, MXE%nbQuad3D, MXE%weight3D, MXE%absJac3D, 
     &   buildMat, diff, MXE%elMat, MXE%elRHS, err
     &   )   
      endif
      
!       call WriteElMat(MXE%Elmat, MXE%NBELDOF, 'mat')
!       stop

      err = OK()
      return
      end subroutine NodalEddyCurrent
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEAssembly
     &  (
     &  MXE, time, SOL, SOLi, SOLii, pkrylov, diff, buildMat, PERM, 
     &  AMat, PMat, dSOL, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                 :: MXE
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(in)   :: SOLi
      double precision, dimension(:), intent(in)   :: SOLii
      logical, intent(in)                          :: pkrylov
      logical, intent(in)                          :: diff
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: dSOL
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES(S)
      integer                                   :: i            = 0
      integer                                   :: e            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0

      integer                                   :: LNBELDOF
      integer                                   :: ANBELDOF
      integer                                   :: NBELDOF
      integer                                   :: nbUnknown
      integer                                   :: nbElement

!       double precision                          :: ti, tf
      integer                                   :: LBND, UBND

! ACQUISITION D'INFORMATION 
! MODULE MESH
      nbElement = getMeshNbElement(MXE%MD, err)
      nbUnknown = getColDim(AMat)

      if(pkrylov) nbUnknown = getColDim(PMat)

! MODULE ELEMENT
      NBELDOF  = getVarNBELDOF(MXE%ED,'',err)
      LNBELDOF = getVarNBELDOF(MXE%ED,'L',err)
      ANBELDOF = NBELDOF - LNBELDOF 

! INITIALISATION
      RHS   = 0.0d0

      if(buildMat) then
         call zerosMat(AMat)
      endif

! ASSEMBLAGE
      do e = 1, nbElement
! INITIALISATION DES DONNES LOCALES
         call MXEAssemblySetup
     &   (
     &   MXE, e, time, SOL, SOLi, SOLii, PERM, diff, dSOL, err
     &   )  

! CONSTRUCTION DU SYSTEME ELEMENTAIRE
         select case(trim(MXE%problem))
         case ('VECT_EDDY_CURRENT')
            call VectEddyCurrent(MXE, time, buildmat, diff, err)
            
         case ('NODAL_EDDY_CURRENT')   
            call NodalEddyCurrent(MXE, time, buildmat, diff, err)

         case default 
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'MXEAssembly','Probleme inconnu')
            return
         end select

! ON ASSEMBLE LE TOUT
! ASSEMBLAGE POUR LES METHODES PROJETEES
         if(buildMat .and. pkrylov) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, NBELDOF
               numi = MXE%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + MXE%elRHS(m)
                  do n = 1, ANBELDOF
                     numj = MXE%elNumbr(n)
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        if(m <= ANBELDOF) then
                           call addMat
     &                     (
     &                     AMat, numi, numj, MXE%elMat(m,n), err
     &                     )
                        else
                           call addMat
     &                     (
     &                     PMat, numi, numj, MXE%elMat(m,n), err
     &                     )
                        endif
                        if(err/=OK()) STOP
                     endif 
                  enddo
               endif
            enddo
! ASSEMBLAGE POUR LES METHODES DIRECTES ET ITERATIVES
         elseif(buildMat) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, NBELDOF
               numi = MXE%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + MXE%elRHS(m)
                  do n = 1, NBELDOF
                     numj = MXE%elNumbr(n)
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        call addMat
     &                  (
     &                  AMat, numi, numj, MXE%elMat(m,n), err
     &                  )
                        if(err /= OK()) STOP
                     endif 
                  enddo
               endif
            enddo

         else
! ICI ON ASSEMBLE SEULEMENT LE MEMBRE DE DROITE
            do m = 1, NBELDOF
               numi = MXE%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + MXE%elRHS(m)
               endif
            enddo
         endif
      enddo
      
! ! POUR L'UTILISATION DE PRECONDITIONNEURS POUR LES METHODES ITERATIVES
!       if(isMatStorage(AMat,'DCRS') .or. isMatStorage(AMat,'DCCS')) then
! 
!          do i = 1, nbUnknown
!             call addMat(AMat, i, i, 0.0d0, err)
!             if(err/=OK()) STOP
!          enddo
!       endif
      
! PROJECTION POUR LES METHODES PROJETEES
      if(pkrylov) then
         nbUnknown = getColDim(AMat)
         do i = 1, nbUnknown
            call addMat(PMat, i, i, 1.0d0, err)
            if(err/=OK()) STOP
         enddo

         if(isMatStorage(AMat,'DCRS').or.isMatStorage(AMat,'DCCS'))then
            do i = 1, nbUnknown
               call addMat(AMat, i, i, 0.0d0, err)
               if(err/=OK()) STOP
            enddo
         endif

         if(isMatStorage(PMat,'DCRS').or.isMatStorage(PMat,'DCCS'))then
            nbUnknown = getColDim(PMat)
            do i = 1, nbUnknown
               call addMat(PMat, i, i, 0.0d0, err)
               if(err/=OK()) STOP
            enddo
         endif
! POUR L'UTILISATION DE PRECONDITIONNEURS POUR LES METHODES ITERATIVES
      elseif(isMatStorage(AMat,'DCRS').or.isMatStorage(AMat,'DCCS'))then
         nbUnknown = getColDim(AMat)
         do i = 1, nbUnknown
            call addMat(AMat, i, i, 0.0d0, err)
            if(err/=OK()) STOP
         enddo
      endif

CONTRAITES DE DEBITS
      if(isDebit(MXE%MD))then
         select case(trim(MXE%problem))
         case ('VECT_EDDY_CURRENT')
            call VectDebitAssembly(MXE,time,SOL,PERM,AMat,PMat,RHS,err)
            
         case ('NODAL_EDDY_CURRENT')   
            call NodalDebitAssembly(MXE,time,SOL,PERM,AMat,PMat,RHS,err)
         end select
      endif

! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE 
! DROITE EST PLUS PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
!       do i = 1, nbUnknown
!          if(ABS(RHS(i)) <= 1.0d-30) RHS(i)=0.0d0
!       enddo

      err = OK()
      return
      end subroutine MXEAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEWriteSolution
     &  (
     &  MXE, filename, maxTimeStep, iterNb, time, SOL, err, restart
     &  )
      implicit none 
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE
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
      integer                                   :: nbOfZero     = 0
      integer                                   :: nbz
      integer                                   :: nbDOF
      integer                                   :: nbOpt
      integer                                   :: nbOptDOF
      double precision                          :: dt0
      double precision                          :: dt1
!       double precision, dimension(:,:), pointer :: Psi          =>NULL()
!       integer                                   :: nbPsi
!       double precision                          :: jac
      integer                                   :: idum
      
! ATTENTION ICI J'UTILISE LE FAIT QUE JE SAIS QUE P1DISC A 4 FONCTIONS
! D'INTERPOLATION. CE N'EST PAS PROPRE COMME FACON DE FAIRE, MAIS CA 
! EVITE D'ALLOUER.
!       double precision, dimension(10)           :: ProjMat
!       double precision, dimension(4)            :: ProjVar
!       double precision, dimension(4)            :: RHS
!       double precision, dimension(4,4)          :: PsiVert
!       double precision, dimension(4)            :: Coeff
!       double precision                          :: a,b,c
 
! ALLOCATION
!       call newPhi(MXE%Quad3D,MXE%nbQuad3D,'P1DISC',Psi,nbPsi,err)

! INITIALISATION
!       call getElCoord(MXE%ED,elCoord,err)
!       PsiVert(1,1:4)   = 1.0d0
!       PsiVert(2:4,1:4) = elCoord(1:3,1:4) - 0.25d0 
      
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
      nbDOF = getMeshNbDOF(MXE%MD, err)
      write(IOS_SOL, '(i0)') nbDOF
           
! GESTION DU REDEMARRAGE
      nbOptDOF = GetMeshNbOptDOF(MXE%MD)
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
      nbOpt = getMeshNbOptional(MXE%MD)
      if(present(restart))then
         if(restart) nbOpt = 0
      endif
     
!       if(nbOpt > 0)then
! ! CONSTRUCTION DE LA MATRICE DE PROJECTION
!          a       =  1.0d0/6.0d0
!          b       =  1.0d0/160.d0
!          c       = -1.0d0/480.0d0
!         
!          ProjMat = (/a, 0.0d0, b, 0.0d0, c, b, 0.0d0, c, c, b/)
!          call DLLTFACTORIZE(4,ProjMat,err)
!          
! ! RECUPERATION DE DONNEES         
!          elNbVert  = getElNbVert(MXE%ED,err)
!          nbElement = getMeshNbElement(MXE%MD, err)
! 
! ! BOUCLE SUR LES /L/MENTS
!          do e = 1, nbElement
! ! ON VA CHERCHER LA NUMEROTATION LOCALE
!             call getMeshElNumbr(MXE%MD,MXE%ED,e,MXE%elNumbr, err)
!             call getMeshElVertex(MXE%MD,MXE%ED,e,MXE%elVert,err)
!             call getMeshElVertInd(MXE%MD,MXE%ED,e,MXE%elVertInd,err)  
! 
! ! LA MATRICE DE TRANSFORMATION DES DERIVEES
!             call BkMat(MXE%elVert, MXE%Bk, jac, err)
! 
! 
! !----------------------------------------------------------------------!
! !                       LE CHAMP DE VITESSE
! 
! ! LES COEFFICIENTS 
!             call getElVarCoef(MXE%ED,'U',MXE%elNumbr,SOL,MXE%U,err)
! 
! ! TRANSFORMATION DES DERIVEES 
!             call evalBkGradPhi
!      &      (
!      &      MXE%Bk, MXE%GradPhiU, MXE%nbPhiU, MXE%nbQuad3D, 
!      &      MXE%BkGradPhiU, err
!      &      )
! 
! ! INTERPOLATION DE GRADU EN TOUT POINT DE Quad
!             call evalGradVar
!      &      (
!      &      MXE%U,MXE%BkGradPhiU,MXE%nbPhiU,MXE%GradUk,err
!      &      )
! 
! ! INTERPOLATION DE GAMMAU EN TOUT POINT DE Quad
!             call evalGammaVar
!      &      (
!      &      MXE%U, MXE%BkGradPhiU, MXE%nbPhiU, MXE%GammaUk, err
!      &      )
! 
! ! INTERPOLATION DE OMEGA EN TOUT POINT DE Quad
!             call evalOmegaVar
!      &      (
!      &      MXE%U, MXE%BkGradPhiU, MXE%nbPhiU, MXE%OmegaUk, err
!      &      )  
!      
! !----------------------------------------------------------------------!
! !                       LA PSEUDO-CONCENTRATION
! 
!             if(MXE%multiPhase) then
! ! LES COEFFICIENTS
!                call getElVarCoef
!      &         (
!      &         MXE%ED,'F',MXE%elNumbr,MXE%SOLSTAR,MXE%Fhat,err
!      &         )
! 
! ! INTERPOLATION DE LA PSEUDO CONCENTRATION
!                call evalVar(MXE%FHat,MXE%PhiF,MXE%nbPhiF,MXE%FHatk,err)
!             endif     
! 
!          
! ! PROJECTION ET ECRITURE DES VARIABLES OPTIONNELLES
! ! LA VISCOSITE
!             if(MXE%OptVar(1))then 
! ! FLUIDE 1
!                call Viscosity
!      &         (
!      &         MXE%PD,MXE%nbQuad3D,1,MXE%GammaUk,MXE%muk1,err
!      &         )
! 
! ! FLUIDE 2
!                if(MXE%multiPhase) then
!                   call Viscosity
!      &            (
!      &            MXE%PD,MXE%nbQuad3D,2,MXE%GammaUk,MXE%muk1,err
!      &            )
!                   call PseudoConcMerge
!      &            (
!      &            MXE%nbQuad3D,MXE%FHatk,MXE%muk1,MXE%muk2
!      &            )
!                endif
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + MXE%muk1(k)*Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!                
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!             endif 
!             
! ! LA DENSITE            
!             if(MXE%OptVar(2))then 
! ! FLUIDE 1
!                call Density(MXE%PD, MXE%nbQuad3D, 1, MXE%rhok1, err) 
! 
! ! FLUIDE 2
!                if(MXE%multiPhase) then
!                   call Density(MXE%PD, MXE%nbQuad3D, 2, MXE%rhok2, err) 
!                   call PseudoConcMerge
!      &            (
!      &            MXE%nbQuad3D,MXE%FHatk,MXE%rhok1,MXE%rhok2
!      &            )
!                endif
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + MXE%rhok1(k)*Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!                ProjVar(1) = Coeff(1) 
!      &                    - Coeff(2)*0.25d0 
!      &                    - Coeff(3)*0.25d0 
!      &                    - Coeff(4)*0.25d0
!      
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!             endif             
!             
! ! LA VISCOSITE TURBULENTE 
!             if(MXE%OptVar(3))then 
! ! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
!                do i = 1, MXE%nbPhiCD
!                   j = MXE%elVertInd(i)
!                   MXE%CD(i) = MXE%CD0(j)
!                enddo
!                call evalVar
!      &         (
!      &         MXE%CD, MXE%PhiCD, MXE%nbPhiCD, MXE%CDk, err
!      &         )
! 
! ! CALCUL DE LA VISCOTITE TURBULENTE
!                call EddyViscosity
!      &         (
!      &         MXE%EddyType, MXE%nbQuad3D, MXE%CDk, MXE%delta,  
!      &         MXE%GammaUk, MXE%OmegaUk, MXE%nuTurbk, err
!      &         )
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + MXE%nuTurbk(k)*Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!             endif                   
! 
! ! CONDUCTIVITE THERMIQUE
!             if(MXE%OptVar(4))then 
! ! FLUIDE 1
!                call ThermalConductivity
!      &         (
!      &         MXE%PD,MXE%nbQuad3D,1,MXE%Ckk1,err
!      &         )
!                
! 
! ! FLUIDE 2
!                if(MXE%multiPhase) then
!                   call ThermalConductivity
!      &            (
!      &            MXE%PD,MXE%nbQuad3D,2,MXE%Ckk2,err
!      &            )
!                   call PseudoConcMerge
!      &            (
!      &            MXE%nbQuad3D,MXE%FHatk,MXE%Ckk1,MXE%Ckk2
!      &            )
!                endif
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + MXE%Ckk1(k)*Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!             endif            
!             
! ! CHALEUR SPECIFIQUE
!             if(MXE%OptVar(5))then 
! ! FLUIDE 1
!                call SpecificHeat
!      &         (
!      &         MXE%PD,MXE%nbQuad3D,1,MXE%Cvk1,err
!      &         )
!                
! 
! ! FLUIDE 2
!                if(MXE%multiPhase) then
!                   call SpecificHeat
!      &            (
!      &            MXE%PD,MXE%nbQuad3D,2,MXE%Cvk2,err
!      &            )
!                   call PseudoConcMerge
!      &            (
!      &            MXE%nbQuad3D,MXE%FHatk,MXE%Cvk1,MXE%Cvk2
!      &            )
!                endif
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + MXE%Cvk1(k)*Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!             endif 
!             
! ! LA DIFFUSIVITE THERMIQUE TURBULENTE 
!             if(MXE%OptVar(6))then 
! ! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
!                do i = 1, MXE%nbPhiCD
!                   j = MXE%elVertInd(i)
!                   MXE%CD(i) = MXE%CD0(j)
!                enddo
!                call evalVar
!      &         (
!      &         MXE%CD, MXE%PhiCD, MXE%nbPhiCD, MXE%CDk, err
!      &         )
! 
! ! CALCUL DE LA VISCOTITE TURBULENTE
!                call EddyViscosity
!      &         (
!      &         MXE%EddyType, MXE%nbQuad3D, MXE%CDk, MXE%delta,  
!      &         MXE%GammaUk, MXE%OmegaUk, MXE%nuTurbk, err
!      &         )
! 
! ! DIFFUSIVITE THERMIQUE TURBULENTE
!                call EddyThermalDiffusivity
!      &         (
!      &         MXE%nuTurbk, MXE%Prt, MXE%aTurbk, err
!      &         )
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + MXE%aTurbk(k)*Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!             endif 
!             
! ! LA COURBURE
!             if(MXE%OptVar(7))then 
! ! INTERPOLATION DE LA COURBURE (J'UTILISE LA PREMIERE COMPOSANTE DU
! ! VECTEUR POUR FAIRE CA. CA EVITE D'ALLOUER....) 
!                do i = 1, elNbVert
!                   k = MXE%elVertInd(i)
!                   MXE%CapForceCoef(1,i) = MXE%kappa(k)
!                enddo 
! 
! ! CALCUL DE LA COURBURE
!                call evalVar
!      &         (
!      &         MXE%CapForceCoef(1,:), MXE%PhiP1, MXE%nbPhiP1, 
!      &         MXE%CapForcek(1,:), err
!      &         )             
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + MXE%CapForcek(1,k)*Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!             endif     
!             
!             
! ! LA FORCE CAPILLAIRE
!             if(MXE%OptVar(8))then 
! ! INTERPOLATION DE LA FORCE CAPILLAIRE
!                do i = 1, elNbVert
!                   k = MXE%elVertInd(i)
!                   MXE%CapForceCoef(:,i) = MXE%CapForce(:,k)
!                enddo 
! 
! ! CALCUL DE LA FORCE CAPILLAIRE
!                call evalGradVar
!      &         (
!      &         MXE%CapForceCoef, MXE%PhiP1, MXE%nbPhiP1, MXE%CapForcek, 
!      &         err
!      &         )
!                          
! ! INTEGRATION
!                do i = 1,3 
!                   RHS = 0.0d0
!                   do k = 1,MXE%nbQuad3D
!                      RHS(1:4) = RHS(1:4) 
!      &             + MXE%CapForcek(i,k)*Psi(1:4,k)*MXE%Weight3D(k)
!                   enddo
!             
! ! PROJECTION            
!                   call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                   do j = 1,4
!                      ProjVar(j) = Coeff(1)*PsiVert(1,j)
!      &                          + Coeff(2)*PsiVert(2,j)
!      &                          + Coeff(3)*PsiVert(3,j)
!      &                          + Coeff(4)*PsiVert(4,j)
!                
!                      write(IOS_SOL, '(E23.16)') ProjVar(j)
!                   enddo
!                enddo
!             endif  
!             
! ! LA VORTICITE
!             if(MXE%OptVar(9))then 
! ! COMPOSANTE 1            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + (MXE%gradUk(3,2,k)-MXE%gradUk(2,3,k))
!      &          *  Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!                
! ! COMPOSANTE 2            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + (MXE%gradUk(1,3,k)-MXE%gradUk(3,1,k))
!      &          *  Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!                
! ! COMPOSANTE 3            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + (MXE%gradUk(2,1,k)-MXE%gradUk(1,2,k))
!      &          *  Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo                          
!             endif                    
!             
! !  LE TENSEUR DU TAUX DES DEFORMATIONS
!             if(MXE%OptVar(10))then 
! ! COMPOSANTE 12            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + 0.5d0*(MXE%gradUk(1,2,k)+MXE%gradUk(2,1,k))
!      &          *  Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!                
! ! COMPOSANTE 13            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + 0.5d0*(MXE%gradUk(1,3,k)+MXE%gradUk(3,1,k))
!      &          *  Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!                
! ! COMPOSANTE 23            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + 0.5d0*(MXE%gradUk(2,3,k)+MXE%gradUk(3,2,k))
!      &          *  Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo                          
!             endif  
!             
! !  LA DIVERGENCE
!             if(MXE%OptVar(11))then            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,MXE%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          +(MXE%gradUk(1,1,k)+MXE%gradUk(2,2,k)+MXE%gradUk(3,3,k))
!      &          * Psi(1:4,k)*MXE%Weight3D(k)
!                enddo
!             
! ! PROJECTION            
!                call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
!             
! ! ECRITURE            
!                do i = 1,4
!                   ProjVar(i) = Coeff(1)*PsiVert(1,i)
!      &                       + Coeff(2)*PsiVert(2,i)
!      &                       + Coeff(3)*PsiVert(3,i)
!      &                       + Coeff(4)*PsiVert(4,i)
!                
!                   write(IOS_SOL, '(E23.16)') ProjVar(i)
!                enddo
!             endif  
!             
! ! L'ENVELOPPE DES POINTS DE CONTROL
!             if(MXE%OptVar(12))then
!                call getMeshCtrlPtHull(MXE%MD,CtrlPtHull,err)
!                idum = getMeshNbGeoNode(MXE%MD,err)
! ! INTERPOLATION 
!                idum = 0
!                do i = 1, elNbVert
!                   k = MXE%elVertInd(i)
!                   if(CtrlPtHull(k))then
!                      idum = idum + 1
!                   endif
!                enddo 
! 
! ! EVALUATION 
!                idum = idum/elNbVert
!            
! ! ECRITURE       
!                if(idum == 1)then
!                   do i = 1,4
!                      write(IOS_SOL, '(E23.16)') 1.0d0
!                   enddo
!                else
!                   do i = 1,4
!                      write(IOS_SOL, '(E23.16)') 0.0d0
!                   enddo
!                endif
!             endif                            
!          enddo         
!       endif    

! AUTRES DONNEES NECESSAIRES AU REDEMARRAGE (NON LUES PAR LE POSTPROC)  
! RECUPERATION DES PAS DE TEMPS COURANTS   
      call getDT0DT1(MXE%TSD, dt0, dt1, err)

      write(IOS_SOL, '(E23.16)')  time
      write(IOS_SOL, '(E23.16)')  dt0
      write(IOS_SOL, '(E23.16)')  dt1
      
      close(IOS_SOL)
      
!       call delPhi(Psi,err)

      err = OK()
      return 
      end subroutine MXEWriteSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXEReadSolution
     &  (
     &  MXE, filename, maxTimeStep, timeStep, time, dt0, dt1, 
     &  SOL, SOLi, SOLii, RESTART, err
     &  )
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE
      character(len=*), intent(in)                    :: filename
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: timeStep
      double precision, intent(inout)                 :: time
      double precision, intent(inout)                 :: dt0
      double precision, intent(inout)                 :: dt1
      double precision, dimension(:), intent(inout)   :: SOL
      double precision, dimension(:), intent(inout)   :: SOLi
      double precision, dimension(:), intent(inout)   :: SOLii
      logical, intent(inout)                          :: RESTART
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: iterNb
      integer                                   :: nbUnknown
      integer                                   :: nbDOF
      integer                                   :: nbOptDOF
      integer                                   :: idum
      integer                                   :: nbz
      integer                                   :: nbOfZero
      double precision                          :: ddum
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message

! INITIALISATION
      timeStep = 0
      from     = 'MXEReadSolution'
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
      if(nbDOF /= getMeshNbDOF(MXE%MD,err))then 
         err = FAILURE()
         call WriteErrMessage(err, from,'file nbDOF /= nbDOF')
         return
      endif
      
! LECTURE DES DONNEES     
      do i = 1, nbDOF
         read(IOS_SOL,*) SOL(i)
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
      
! C'EST UN FICHIER DE REDEMARRAGE      
      if(iterNb > 1 .and. MXE%unsteady)then
         timeStep = iterNb
         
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
         if(nbDOF /= getMeshNbDOF(MXE%MD,err))then 
            err = FAILURE()
            call 
     &      WriteErrMessage(err,from,'file nbDOF /= nbDOF')
            return
         endif
         
! LECTURE DES DONNEES     
         do i = 1, nbDOF
            read(IOS_SOL,*) SOLi(i)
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
         if(nbDOF /= getMeshNbDOF(MXE%MD,err))then 
            err = FAILURE()
            call 
     &      WriteErrMessage(err,from,'file nbDOF /= nbDOF')
            return
         endif  
         
! LECTURE DES DONNEES     
         do i = 1, nbDOF
            read(IOS_SOL,*) SOLii(i)
         enddo      
         close(IOS_SOL) 
      else
         err = FAILURE()
         message = 'Un redemarrage necessite au moins 3 fichiers *.sol.'
         call WriteErrMessage(err, from, message)
      endif        
      
      err = OK()
      return
      end subroutine MXEReadSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXESolutionInitialize
     &  (
     &  MXE, maxTimeStep, iterNb, time, dt0, dt1, SOL, SOLi, SOLii, 
     &  RESTART, err
     &  )
      implicit none     
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: iterNb
      double precision, intent(inout)                 :: time
      double precision, intent(inout)                 :: dt0
      double precision, intent(inout)                 :: dt1
      double precision, dimension(:), intent(inout)   :: SOL
      double precision, dimension(:), intent(inout)   :: SOLi
      double precision, dimension(:), intent(inout)   :: SOLii
      logical, intent(inout)                          :: RESTART
      integer, intent(out)                            :: err
      
! VARIABLES
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'MXESolutionInitialize'
       
! CHARGEMENT DE LA SOLUITON INITIALE  
      call SetInitialSolution(MXE%MD, SOL, err)
      if(err /= 0) then
         err = FAILURE()
         message = 'SetInitialSolution'
         call WriteErrMessage(err,from, message)
         return
      endif     
 
! ON VERIFIE S'IL Y EN A UNE FOURINE DAN UN FICHIER ET ON ECRASE 
      call MXEReadSolution
     &  (
     &  MXE, 'GECNL.sol', maxTimeStep, iterNb, time, dt0, dt1, 
     &  SOL, SOLi, SOLii, RESTART, err
     &  )     
      if(err /= 0) then
         err = FAILURE()
         message = 'MXEReadSolution'
         call WriteErrMessage(err,from, message)
         return
      endif 
      
      if(.not. RESTART)then      
! IMPOSITION DES CONDITIONS FRONTIERES
         call MXEBoundaryCondition(MXE, time, SOL, err)
         if(err /= 0) then
            err = FAILURE()
            message = 'SetInitialSolution'
            call WriteErrMessage(err,from, message)
            return
         endif
      endif      
           
      err = OK()
      return
      end subroutine MXESolutionInitialize
!======================================================================!
!                                                                      !
!======================================================================!            
      subroutine MXEBoundaryCondition(MXE, time, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'MXEBoundaryCondition'
      
! IMPOSITION DES CONDITION DE DIRICHLET
      call DirichletUpdate(MXE%MD, SOL, time, err)
      if(err /= 0) then 
         err = FAILURE()
         message = 'DirichletUpdate'
         call WriteErrMessage(err,from, message)
         return
      endif
      
      err = OK()
      return
      end subroutine MXEBoundaryCondition     
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine MXESolutionUpdate(MXE, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(MXEData), intent(inout)                    :: MXE
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'MXESolutionUpdate'
      
      err = OK()
      return
      end subroutine MXESolutionUpdate   
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine MXETimeStepInitialize
     &   (
     &   MXE, Dn, SOL, SOLi, SOLii, SOLp, err
     &   )
      implicit none 
! ARGUMENTS
      type(MXEData) , intent(inout)                :: MXE
      double precision, dimension(:), intent(inout):: Dn
      double precision, dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(inout):: SOLi
      double precision, dimension(:), intent(inout):: SOLii
      double precision, dimension(:), intent(inout):: SOLp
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
      from = 'MXETimeStepInitialize'      
      
! RECCUPERATION DE DONNEES
      nbDOF     = getMeshNbDOF(MXE%MD, err)
      nbUnknown = getMeshVarNbUnknown(MXE%MD, '', err)    
      
! INITIALISATION DE SOL 
      LBND = 1
      UBND = nbDOF
      N    = nbDOF
      call TimeSchemeUpdate
     &   (
     &   MXE%TSD, N, 0, MXE%TIMESCHEME, Dn, SOLp, SOL, SOLi, 
     &   SOLii, err
     &   )
      
! DANS CES CAS, IL FAUT FAIRE UN PAS D'EULER
      if(trim(MXE%TIMESCHEME)=='BDF2' .or. 
     &   trim(MXE%TIMESCHEME)=='ABDF2')
     &   MXE%TIMESCHEME = 'EULER'
      
      err = OK()
      return
      end subroutine  MXETimeStepInitialize         
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine MXETimeStepUpdate
     &   (
     &   MXE, time, timeStep, Dn, SOL, SOLi, SOLii, SOLp, 
     &   reallocMat, err
     &   )
      implicit none 
! ARGUMENTS
      type(MXEData) , intent(inout)                :: MXE
      double precision, intent(in)                 :: time
      integer, intent(in)                          :: timeStep
      double precision, dimension(:), intent(inout):: Dn
      double precision, dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(inout):: SOLi
      double precision, dimension(:), intent(inout):: SOLii
      double precision, dimension(:), intent(inout):: SOLp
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
      from = 'MXETimeStepUpdate'   
      
! RECCUPERATION DE DONNEES
      nbDOF     = getMeshNbDOF(MXE%MD, err)
      nbUnknown = getMeshVarNbUnknown(MXE%MD, '', err)         
      
! MISE-A-JOUR DU PAS DE TEMPS
      if(getVarDOF(MXE%ED,'H',err) > 0)then
         call getMeshVarRange(MXE%MD,'H', LBND, UBND, err)
         
      elseif(getVarDOF(MXE%ED,'H1',err) > 0)then
         call getMeshVarRange(MXE%MD,'H1', LBND, UBND, err)
      endif
      
      N = UBND - LBND + 1

      if(trim(MXE%TIMESCHEME) == 'ABDF2' .and. N > 0) then
         call evalUp
     &   (
     &   MXE%TSD, N, SOL(LBND:UBND), SOLi(LBND:UBND), 
     &   SOLii(LBND:UBND), SOLp(LBND:UBND), err
     &   )

         if(timeStep > 1)then
            call TimeStepUpdate
     &      (
     &      MXE%TSD, N, Dn(LBND:UBND), SOLp(LBND:UBND), 
     &      SOL(LBND:UBND), err
     &      )
         endif
      endif      

! MISE A JOUR DE SOL AUX TEMPS n+1, n et n-1
      if(getVarDOF(MXE%ED,'H',err) > 0)then
      call getMeshVarRange(MXE%MD,'H', LBND, UBND, err)
         
      elseif(getVarDOF(MXE%ED,'H1',err) > 0)then
         call getMeshVarRange(MXE%MD,'H1', LBND, UBND, err)
      endif
      
      N = UBND - LBND + 1

      call TimeSchemeUpdate
     &  (
     &  MXE%TSD, N, timeStep, MXE%TIMESCHEME, Dn(LBND:UBND), 
     &  SOLp(LBND:UBND), SOL(LBND:UBND), SOLi(LBND:UBND), 
     &  SOLii(LBND:UBND), err
     &  )

! MISE-A-JOURS 
      reallocMat = .false.
   
      
! A VENIR
! MISE A JOUR  DES CONDITIONS FRONTIERES
!       call MXEBoundaryCondition(MXE, time, SOL, err)
!       if(err /= 0) then
!          err = FAILURE()
!          message = 'SetInitialSolution'
!          call WriteErrMessage(err,from, message)
!          return
!       endif   

! L'ITERATION D'EULER EST TERMINEE, ON REVIENT AU BON SCHEMA 
      MXE%TIMESCHEME = MXE%TIMESCHEME0
      
      err = OK()
      return
      end subroutine  MXETimeStepUpdate
!======================================================================!
!                                                                      !
!======================================================================!       
      end module MX3DEquationsMod