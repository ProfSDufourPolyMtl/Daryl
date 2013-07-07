      module MaxwellEquationsMod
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
      use MaxwellPhysicsMod
      use MaxwellResiduMod

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
!       type, public :: CEMData 
      type :: CEMData 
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
      end type CEMData
           
!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
! ! FONCTIONS DE SERVICES INTERNES
!       private                                   :: CEMAssemblySetup
!       private                                   :: CEMReadSolution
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
      subroutine CEMInitialize
     &  (
     &  CEM, MD, ED, PD, TSD, QD, problem, du, precdeg, unsteady, 
     &  mixed, regularized, rparam, TimeScheme, ProjDim, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(CEMData), intent(inout)                    :: CEM 
      type(MeshData), pointer, intent(inout)          :: MD
      type(ElementData), pointer, intent(inout)       :: ED
      type(PhysicsData), pointer, intent(inout)       :: PD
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

      double precision                          :: ti
      double precision                          :: tf
      
      integer                                   :: i

      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = ''      
      
! INITIALISATION
      from = 'CEMInitialize'

! VERIFICATION 
      if(CEM%INITIALIZED)then
         err = FAILURE()
         message = 'module deja initialise'
         call WriteErrMessage(err, from, message)
         return
      endif

! CONNECTION AU MAILLAGE 
      if(associated(MD))then 
         if(isMeshInitialized(MD))then 
            CEM%MD => MD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Maillage non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Maillage => NULL()')
      endif
      
! TAILLE DE LA PROJECTION 
      ProjDim     = getMeshVarNbUnknown(CEM%MD,'L',err)
 
      
! CONNECTION A L'ELEMENT DE REFERENCE
      if(associated(ED))then 
         if(isElementInitialized(ED))then 
            CEM%ED => ED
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
         if(isPhysicsInitialized(PD))then 
            CEM%PD => PD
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
            CEM%TSD => TSD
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
            CEM%QD => QD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Quadrature non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Quadrature => NULL()')
      endif
      
! RECUPERATION DES INFOS NECESSAIRES
      CEM%nbQuad3D = getQuadNbPoint(CEM%QD, 3, err)
      call getQuadPoint(CEM%QD, 3, CEM%Quad3D,err)
      call getQuadWeight(CEM%QD, 3, CEM%Weight3D,err)

      CEM%nbQuad2D = getQuadNbPoint(CEM%QD, 2, err)
      call getQuadPoint(CEM%QD, 2, CEM%Quad2D,err)
      call getQuadWeight(CEM%QD, 2, CEM%Weight2D,err)
      
      CEM%nbQuad1D = getQuadNbPoint(CEM%QD, 1, err)
      call getQuadPoint(CEM%QD, 1, CEM%Quad1D,err)
      call getQuadWeight(CEM%QD, 1, CEM%Weight1D,err)

! PARAMETRE DU PROBLEME
      CEM%problem    = problem
      
! INTEGRATION EN TEMPS
      CEM%unsteady      = unsteady
      CEM%TIMESCHEME0   = TIMESCHEME
      CEM%TIMESCHEME    = TIMESCHEME
      
! STABILISATION
      CEM%mixed         = mixed
      CEM%regularized   = regularized
      CEM%rparam        = rparam
      
! ADIMENSIONALISATION
!       CEM%AdimCoeff = 1.0d0
      
! IMPRESSION DES VARIABLES OPTIONNELLES
!       CEM%OptVar = .false.
 
! DERIVATION DE GATEAUX
      CEM%dU = dU

! ALLOCATION DES TABLES NECESSAIRE POUR LA CONSTRUCTION DES RESIDUS
! CORRESPONANCE SYSTEME GLOBAL-LOCAL
      CEM%elNbVert = getElNbVert(CEM%ED,err) 
      CEM%elNbEdge = getElNbEdge(CEM%ED,err)
      CEM%NBELDOF  = getVarNBELDOF(CEM%ED,'',err)
          
! INITIALISATION DES INTERPOLANTs
      if(getVarDOF(CEM%ED,'H',err) > 0)then 
         HPsiType = getVarInterpType(CEM%ED,'H',err)      
         call newVI(CEM%HVI, CEM%Quad3D, CEM%nbQuad3D, HPsiType, err)
      endif
      
! INITIALISATION DE L'INTERPOLANT
      if(getVarDOF(CEM%ED,'H1',err) > 0)then 
         HPhiType = getVarInterpType(CEM%ED,'H1',err)
         call newNI(CEM%HNI, CEM%Quad3D, CEM%nbQuad3D, HPhiType, err) 
      endif

! INITIALISATION DE L'INTERPOLANT
      if(getVarDOF(CEM%ED,'L',err) > 0)then 
         LPhiType = getVarInterpType(CEM%ED,'L',err)
         call newNI(CEM%LNI, CEM%Quad3D, CEM%nbQuad3D, LPhiType, err)
      endif

! DOIT ETRE A LA FIN DES ALLOCATION
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif 
     
      CEM%INITIALIZED   = .true.     
     
      err = OK()
      return
      end subroutine CEMInitialize
 !======================================================================!
!                                                                      !
!======================================================================!
      logical function isCEMInitialize(CEM)
      implicit none
! ARGUMENT(S)
      type(CEMData), intent(in)                 :: CEM

      isCEMInitialize = CEM%INITIALIZED
      return
      end function isCEMInitialize     
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine CEMFinalize(CEM,err)
      implicit none
! ARGUMENT(S)
      type(CEMData), intent(inout)              :: CEM
      integer, intent(out)                      :: err


! VERIFICATION
      if(.not. CEM%INITIALIZED)then
         err = OK()
         return
      endif
      
      call delVI(CEM%HVI, err)
      call delNI(CEM%LNI, err)
      call delNI(CEM%HNI, err)
      
      nullify(CEM%ED)
      nullify(CEM%MD)
      nullify(CEM%PD)
      nullify(CEM%TSD)
      nullify(CEM%QD)
      
      nullify(CEM%Quad3D)
      nullify(CEM%Weight3D)
      nullify(CEM%Quad2D)
      nullify(CEM%Weight2D)
      nullify(CEM%Quad1D)
      nullify(CEM%Weight1D)

      nullify(CEM%PsiH) 
      nullify(CEM%BkPsiH)      
      nullify(CEM%GradPsiH)
      nullify(CEM%BkGradPsiH)
      nullify(CEM%CurlPsiH)
      nullify(CEM%BkCurlPsiH)
      
      nullify(CEM%GradPhiL)
      nullify(CEM%BkGradPhiL)
      
      nullify(CEM%PhiH)
      nullify(CEM%GradPhiH)
      nullify(CEM%BkGradPhiH)
      
      CEM%INITIALIZED = .false.

      err = OK()
      return
      end subroutine CEMFinalize    
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine DebitAssembly(CEM,time,SOL,PERM,AMat,PMat,RHS,err)
!       implicit none 
! ! ARGUMENT(S)
!       type(CEMData), intent(inout)                 :: CEM
!       double precision, intent(in)                 :: time
!       double precision, dimension(:), intent(in)   :: SOL
!       integer, dimension(:), intent(in)            :: PERM
!       type(Matrix), intent(inout)                  :: AMat
!       type(Matrix), intent(inout)                  :: PMat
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
!       integer, dimension(5)                     :: QData       = 0
!       integer, dimension(:), pointer            :: QNumbr      => NULL()
!       integer                                   :: QNbNode     = 0 
!       integer                                   :: QNbData     = 0
! 
!       integer                                   :: AMatDim     = 0
!       
!       integer, dimension(:,:), pointer          :: SurfElTag   => NULL()
!       integer, dimension(:), pointer            :: QDataList   => NULL()
! 
!       double precision, dimension(:,:), pointer :: PhiU        => NULL()
!       double precision, dimension(:,:), pointer :: Coord       => NULL()
!       double precision, dimension(:,:), pointer :: Quad2D3D   => NULL()
!       double precision, dimension(:,:), pointer :: NxPhiU      => NULL()
!       double precision, dimension(3,3)          :: triaVert
!       double precision, dimension(3,4)          :: tetraVert
!       double precision                          :: AreaJac
!       character(len=16)                         :: UPhiType
!       integer                                   :: degU
!       integer                                   :: nbPhiU
!       integer                                   :: tag
!       integer                                   :: flag
!       double precision                          :: Qx
!       double precision, dimension(16)           :: Q
!       double precision, dimension(3)            :: Nx
! 
! ! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE QUE J'AI POUR 
! ! LE MOMENT.
! 
! ! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! ! GLOBALE.
! 
! ! RECCUPERATION DE DONNEES DU MAILLAGE
! !       nbUnknown  = getMeshVarNbUnknown(CEM%MD,'',err)
!       AMatDim    = getColDim(AMat)
!       QNbNode    = getMeshVarNbNode(CEM%MD, 'Q', err)
!       QNbData    = GetMeshQNbData(CEM%MD)
! 
!       call getMeshVarNumbr(CEM%MD, 'Q', QNumbr, err)
!       call getMeshCoord(CEM%MD, Coord, err)
!       
!       call getMeshSurfElTag(CEM%MD, SurfElTag, err)
!       call getMeshQData(CEM%MD, QDataList, err)
! 
! ! ALLOCATION
!       UPhiType = getVarPhiType(CEM%ED,'U',err)
!       degU     = getDegVar(CEM%ED, 'U', err)
! 
!       allocate(Quad2D3D(3,CEM%nbQuad2D), stat=err)
!       if(err == 0) call newPhi
!      &     (
!      &     Quad2D3D,CEM%nbQuad2D, UPhiType,PhiU,nbPhiU,err
!      &     )
!       if(err == 0) allocate(NxPhiU(nbPhiU,3), stat=err)
!       if(err/=0)then
!          err = MEMORY_ERR()
!          call WriteErrMessage(err, 'DebitAssembly')
!          return
!       endif
! 
!       Q      = 0.0d0
! 
!       do m = 1, QNbData
! ! LECTURE DES DONNEES 
!          QData = SurfElTag(1:5,QDataList(m))
!          triaVert(:,1) = Coord(:,QData(1))
!          triaVert(:,2) = Coord(:,QData(2))
!          triaVert(:,3) = Coord(:,QData(3))
!          e    = QData(4)
!          tag  = QData(5)
! 
! ! RECCUPERATION DES INFORMATIONS DE L'ELEMENT E
!          call getMeshElNumbr(CEM%MD, CEM%ED, e, CEM%elNumbr, err)
!          call getMeshElVertex(CEM%MD, CEM%ED, e, CEM%elVert, err)
! 
! ! PREPARATION DE L'INTEGRATIONO
!          tetraVert = CEM%elVert
!          AreaJac   = AreaJacobian(triaVert)
! 
! ! TRANSFERE DES POINTS DE Quad DU TRIANGLE DE REFERENCE DANS LE 
! ! TETRAEDRE DE REFERENCE ET EVALUATION DES FONCTIONS TESTS EN CES 
! ! POINTS.
!          call coord2DCoord3D
!      &   (
!      &   CEM%Quad2D, CEM%nbQuad2D, triaVert, tetraVert, Quad2D3D, err
!      &   )
! 
!          call evalPhi
!      &   (
!      &   Quad2D3D, CEM%nbQuad2D, UPhiType, PhiU, err
!      &   )
! 
!          Qx = Debit(tag, time, Nx, flag)
!          Q(flag) = Qx
! 
! ! INTEGRATION
!          NxPhiU = 0.0d0
!          do k = 1, CEM%nbQuad2D
!             NxPhiU(1:nbPhiU,1) = NxPhiU(1:nbPhiU,1)
!      &                         + Nx(1)*PhiU(1:nbPhiU,k)*CEM%Weight2D(k)
! 
!             NxPhiU(1:nbPhiU,2) = NxPhiU(1:nbPhiU,2)
!      &                         + Nx(2)*PhiU(1:nbPhiU,k)*CEM%Weight2D(k)
! 
!             NxPhiU(1:nbPhiU,3) = NxPhiU(1:nbPhiU,3)
!      &                         + Nx(3)*PhiU(1:nbPhiU,k)*CEM%Weight2D(k)
!          enddo
!          NxPhiU(1:nbPhiU,:) = NxPhiU(1:nbPhiU,:)*AreaJac 
! 
! ! IMPOSITION DES CONDITIONS DIRECTIONNELLES
!          numi  = QNumbr(flag)
!          pnumi = PERM(numi)
! 
! ! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
!          do n = 1, nbPhiU
!             do i = 1, 3
!                numj  = CEM%elNumbr((i-1)*nbPhiU + n)
! 
!                if(numj <= AMatDim)then
!                   pnumj = PERM(numj)
! 
!                   call addMat(AMat, pnumi, pnumj, NxPhiU(n,i), err)
!                   if(err /= OK()) stop
!                   
!                   call addMat(AMat, pnumj, pnumi, NxPhiU(n,i), err)
!                   if(err /= OK()) stop
! 
!                   RHS(pnumj) = RHS(pnumj) - SOL(numi)*NxPhiU(n,i)
!                endif
!                RHS(pnumi) = RHS(pnumi) - SOL(numj)*NxPhiU(n,i)
!             enddo
!          enddo         
!       enddo 
! 
!       do m = 1, QNbNode
! ! IMPOSITION DES DEBITS
!          numi  = QNumbr(m)
!          pnumi = PERM(numi)
!          RHS(pnumi) = RHS(pnumi) + Q(m)
!       enddo
! 
!       deallocate(Quad2D3D)
!       nullify(Quad2D3D)
! 
!       deallocate(NxPhiU)
!       nullify(NxPhiU)
! 
!       call delPhi(PhiU, err)
! 
!       err = OK()
!       return
!       end subroutine DebitAssembly  
!======================================================================!
!                                                                      !
!======================================================================!

!                     DEFINITION DES PTOBLEMES                         !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CEMAssemblySetup
     &  (
     &  CEM, e, time, SOL, SOLi, SOLii, PERM, diff, dSOL, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(CEMData), intent(inout)                 :: CEM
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
      if(.not. CEM%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'CEMAssemblySetup')
         return
      endif 

! PREPARATION DES DONNEES DE CEM POUR LES CALCULS SUR LE E-IEME ELEMENT

! LBND = LOWER BOUND (LBOUND EST UN MOT RESERVE PAR LE LANGAGE) 
! UBND = UPPER BOUND (UBOUND EST UN MOT RESERVE PAR LE LANGAGE)

! ON VA CHERCHER LA NUMEROTATION LOCALE
      call getMeshElNumbr(CEM%MD,e,CEM%elNumbr, err)
      call getMeshElVertex(CEM%MD,e,CEM%elVert,err)
      call getMeshElVertInd(CEM%MD,e,CEM%elVertInd,err)
      
      NBELDOF  = getVarNBELDOF(CEM%ED,'',err)     

! LA MATRICE DE TRANSFORMATION DES DERIVEES
      call BkMat(CEM%elVert, CEM%Bk, jac, err)

! POUR L'INTEGRATION NUMERIQUE
      CEM%absJac3D = abs(jac)

! CALCULE DE LA TAILLE DE L'ELEMENT E
      call elDimension(CEM%ED, CEM%elVert, CEM%elDim, err)

!                     PREPARATION DES VARIABLES

!----------------------------------------------------------------------!
!                       LE CHAMP MAGNETIQUE (VECTORIEL)
      if(getVarDOF(CEM%ED, 'H', err) > 0)then      
! L'ORIENTATION DES ARRETES
         CEM%elEdgeSign(1:CEM%elNbEdge) = 
     &   EdgeVectSign(CEM%ED,CEM%elVertInd)

! NOMBRE DE DDL
         HNBELDOF = getVarNBELDOF(CEM%ED,'H',err)
! LES COEFFICIENTS 
         call getElVarCoef(CEM%ED,'H',CEM%elNumbr,SOL,CEM%H,err)

! TRANSFORMATION DES INTERPOLANTS
         call evalBkVI(CEM%HVI, CEM%Bk, CEM%elEdgeSign, err)
!       call evalBkVIGrad(CEM%HVI, CEM%Bk, CEM%elEdgeSign, err)
         call evalBkVICurl(CEM%HVI, CEM%Bk, CEM%elEdgeSign, err)

         call getBkVI(CEM%HVI, CEM%BkPsiH, err)
!       call getBkVIGrad(CEM%HVI, CEM%BkGradPsiH, err)
         call getBkVICurl(CEM%HVI, CEM%BkCurlPsiH, err)

         CEM%nbPsiH = getNbVI(CEM%HVI)

! CAS TRANSITOIRE
         if(CEM%unsteady)then
            call getElVarCoef(CEM%ED,'H',CEM%elNumbr,SOLi,CEM%Hi,err)

            if(trim(CEM%TIMESCHEME) == 'BDF2' .or.
     &         trim(CEM%TIMESCHEME) == 'ABDF2')then
               call getElVarCoef
     &         (
     &         CEM%ED,'H',CEM%elNumbr,SOLii,CEM%Hii,err
     &         )
            endif

! COEFFICIENTS DE LA DERIVEE NUMERIQUE EN TEMPS
            call TimeDiff
     &      (
     &      CEM%TSD, HNBELDOF, CEM%H, CEM%Hi, CEM%Hii, CEM%TIMESCHEME, 
     &      CEM%DHDT, CEM%Hdt, err
     &      )

! INTERPOLATION DE LA DERIVEE 
            call InterpBkVI(CEM%HVI,CEM%dHdt,CEM%dHkdt,err)
         endif

! INTERPOLATION DE h EN TOUT POINT DE Quad
         call InterpBkVI(CEM%HVI, CEM%H, CEM%Hk, err)

! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
         call InterpBkVICurl(CEM%HVI,CEM%H,CEM%CurlHk,err)
      endif
      
!----------------------------------------------------------------------!
!                       LE CHAMP MAGNETIQUE (NODALE)
      if(getVarDOF(CEM%ED, 'H1', err) > 0)then  
         HNBELDOF = getVarNBELDOF(CEM%ED,'H1',err)
         CEM%nbPhiH = getNbNI(CEM%HNI)
         
! LES COEFFICIENTS 
         i = 1
         j = CEM%nbPhiH
         call getElVarCoef(CEM%ED,'H1',CEM%elNumbr,SOL,CEM%H(i:j),err)
         
         i =   CEM%nbPhiH + 1
         j = 2*CEM%nbPhiH
         call getElVarCoef(CEM%ED,'H2',CEM%elNumbr,SOL,CEM%H(i:j),err)
         
         i = 2*CEM%nbPhiH + 1
         j = 3*CEM%nbPhiH
         call getElVarCoef(CEM%ED,'H3',CEM%elNumbr,SOL,CEM%H(i:j),err)


! TRANSFORMATION DES INTERPOLANTS
         call evalBkNIGrad(CEM%HNI, CEM%Bk, err)
         call getNI(CEM%HNI, CEM%PhiH, err)
         call getBkNIGrad(CEM%HNI, CEM%BkGradPhiH, err)

! CAS TRANSITOIRE
         if(CEM%unsteady)then
            i = 1
            j = CEM%nbPhiH
            call getElVarCoef
     &      (
     &      CEM%ED, 'H1', CEM%elNumbr, SOLi, CEM%Hi(i:j), err
     &      )
         
            i =   CEM%nbPhiH + 1
            j = 2*CEM%nbPhiH
            call getElVarCoef
     &      (
     &      CEM%ED, 'H2', CEM%elNumbr, SOLi, CEM%Hi(i:j), err
     &      )
         
            i = 2*CEM%nbPhiH + 1
            j = 3*CEM%nbPhiH
            call getElVarCoef
     &      (
     &      CEM%ED, 'H3', CEM%elNumbr, SOLi, CEM%Hi(i:j), err
     &      )

            if(trim(CEM%TIMESCHEME) == 'BDF2' .or.
     &         trim(CEM%TIMESCHEME) == 'ABDF2')then
               i = 1
               j = CEM%nbPhiH
               call getElVarCoef
     &         (
     &         CEM%ED, 'H1', CEM%elNumbr, SOLii, CEM%Hii(i:j), err
     &         )
         
               i =   CEM%nbPhiH + 1
               j = 2*CEM%nbPhiH
               call getElVarCoef
     &         (
     &         CEM%ED, 'H2', CEM%elNumbr, SOLii, CEM%Hii(i:j), err
     &         )
         
               i = 2*CEM%nbPhiH + 1
               j = 3*CEM%nbPhiH
               call getElVarCoef
     &         (
     &         CEM%ED, 'H3', CEM%elNumbr, SOLii, CEM%Hii(i:j), err
     &         )
            endif

! COEFFICIENTS DE LA DERIVEE NUMERIQUE EN TEMPS
            call TimeDiff
     &      (
     &      CEM%TSD, 3*CEM%nbPhiH, CEM%H, CEM%Hi, CEM%Hii, 
     &      CEM%TIMESCHEME, CEM%DHDT, CEM%Hdt, err
     &      )

! INTERPOLATION DE LA DERIVEE 
            call VectInterpNI(CEM%HNI,CEM%dHdt,CEM%dHkdt,err)
         endif

! INTERPOLATION DE h EN TOUT POINT DE Quad
         call VectInterpNI(CEM%HNI, CEM%H, CEM%Hk, err)

! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
         call VectInterpBkNIGrad(CEM%HNI, CEM%H, CEM%GradHk, err)            
      endif
      
!----------------------------------------------------------------------!
!                   LES MULTIPLICATEURS DE LAGRANGE
      if(getVarDOF(CEM%ED, 'L', err) > 0)then           
         LNBELDOF = getVarNBELDOF(CEM%ED,'L',err)
! LES COEFFICIENTS 
         call getElVarCoef(CEM%ED,'L',CEM%elNumbr,SOL,CEM%L,err)

! TRANSFORMATION DES INTERPOLANTS
         call getNI(CEM%LNI, CEM%PhiL, err)
         call evalBkNIGrad(CEM%LNI, CEM%Bk, err)
         call getBkNIGrad(CEM%LNI, CEM%BkGradPhiL, err)
         CEM%nbPhiL = getNbNI(CEM%LNI)
      endif      

!----------------------------------------------------------------------!
!                       PRORIETES PHYSIQUES 

! 
      call Permeability(CEM%PD, CEM%nbQuad3D, CEM%muk, err)
      call Resistivity(CEM%PD,CEM%nbQuad3D, CEM%rhok,err)

      if(diff)then
         idum = MAX(CEM%nbPsiH, CEM%nbPhiH)
         call DPermeability
     &   (
     &   CEM%PD, idum, CEM%nbQuad3D, CEM%dmuk, CEM%dU, err
     &   )
         call DResistivity
     &   (
     &   CEM%PD, idum, CEM%nbQuad3D, CEM%drhok, CEM%dU, err
     &   )
      endif

      ! !----------------------------------------------------------------------!
! ! LE TERME DE FORCE 
! 
! ! EVALUATION DES POINTS DE Quad SUR L'ELEMENT COURANT
!       call coord2CoordK
!      &  ( 
!      &  CEM%Quad3D, CEM%nbQuad3D, CEM%elVert, CEM%Quad3DK, err
!      &  )

!----------------------------------------------------------------------!

! REMISE A ZERO DE LA MATRICE ET DU MEMBRE DE DROITE ELEMENTAIRE  
      do i = 1, NBELDOF
         call DZEROS(NBELDOF, CEM%elMat(1:NBELDOF,i))
      enddo
      call DZEROS(NBELDOF, CEM%elRHS)

      err = OK()
      return
      end subroutine CEMAssemblySetup
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  VectEddyCurrent(CEM, time, buildmat, diff, err)
      implicit none 
! ARGUMENT(S)
      type(CEMData), intent(inout)              :: CEM
      double precision, intent(in)              :: time
      logical, intent(in)                       :: buildMat
      logical, intent(in)                       :: diff
      integer, intent(out)                      :: err


! CONSTRUCTION DE LA MATRICE ELEMENTAIRE 
      call VectCurlCurlH
     &  (
     &  CEM%ED, CEM%H, CEM%BkCurlPsiH, CEM%CurlHk, CEM%nbPsiH, CEM%rhok, 
     &  CEM%drhok, CEM%nbQuad3D, CEM%Weight3D, CEM%absJac3D, 
     &  buildMat, diff, CEM%elMat, CEM%elRHS, err
     &  )
     
! STABILISATIONS
      if(CEM%mixed)then
         call VectMixedH
     &   (
     &   CEM%ED, CEM%H, CEM%BkPsiH, CEM%Hk, CEM%nbPsiH, CEM%L, 
     &   CEM%BkGradPhiL, CEM%nbPhiL, CEM%muk, CEM%dmuk,  CEM%nbQuad3D,  
     &   CEM%Weight3D, CEM%absJac3D, buildMat, diff, CEM%elMat, 
     &   CEM%elRHS, err
     &   )
      endif
      
      if(CEM%regularized)then
         call VectRegularizedH
     &   (
     &   CEM%ED, CEM%H, CEM%BkPsiH, CEM%nbPsiH, CEM%rparam, 
     &   CEM%nbQuad3D, CEM%Weight3D, CEM%absJac3D, buildMat, diff, 
     &   CEM%elMat, CEM%elRHS, err
     &   )
      endif

! LE TERME TRANSITOIRE
      if(CEM%unsteady) then
         call VectMassH
     &   (
     &   CEM%ED, CEM%dHdt, CEM%BkPsiH, CEM%dHkdt, CEM%nbPsiH, CEM%Hdt, 
     &   CEM%muk, CEM%dmuk, CEM%nbQuad3D, CEM%Weight3D, CEM%absJac3D, 
     &   buildMat, diff, CEM%elMat, CEM%elRHS, err
     &   )      
      endif

      err = OK()
      return
      end subroutine VectEddyCurrent
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine  NodalEddyCurrent(CEM, time, buildmat, diff, err)
      implicit none 
! ARGUMENT(S)
      type(CEMData), intent(inout)              :: CEM
      double precision, intent(in)              :: time
      logical, intent(in)                       :: buildMat
      logical, intent(in)                       :: diff
      integer, intent(out)                      :: err


! CONSTRUCTION DE LA MATRICE ELEMENTAIRE 
      call NodalCurlCurlH
     &  (
     &  CEM%ED, CEM%H, CEM%BkGradPhiH, CEM%GradHk, CEM%nbPhiH, CEM%rhok, 
     &  CEM%drhok, CEM%nbQuad3D, CEM%weight3D, CEM%absJac3D, buildMat, 
     &  diff, CEM%elMat, CEM%elRHS, err
     &  )
     
! STABILISATIONS
      if(CEM%mixed)then
         call NodalMixedH
     &   (
     &   CEM%ED, CEM%H, CEM%PhiH, CEM%Hk, CEM%nbPhiH, CEM%L, 
     &   CEM%BkGradPhiL, CEM%nbPhiL, CEM%muk, CEM%dmuk, CEM%nbQuad3D, 
     &   CEM%weight3D, CEM%absJac3D, buildMat, diff, CEM%elMat, 
     &   CEM%elRHS, err
     &   )
      endif
      
      if(CEM%regularized)then
         call NodalRegularizedH
     &   (
     &   CEM%ED, CEM%H, CEM%PhiH, CEM%nbPhiH, CEM%rparam, CEM%nbQuad3D, 
     &   CEM%weight3D, CEM%absJac3D, buildMat, diff, CEM%elMat, 
     &   CEM%elRHS, err
     &   )
      endif

! LE TERME TRANSITOIRE
      if(CEM%unsteady) then
         call NodalMassH
     &   (
     &   CEM%ED, CEM%dHdt, CEM%PhiH, CEM%DHkDt, CEM%nbPhiH, CEM%Hdt, 
     &   CEM%muk, CEM%dmuk, CEM%nbQuad3D, CEM%weight3D, CEM%absJac3D, 
     &   buildMat, diff, CEM%elMat, CEM%elRHS, err
     &   )   
      endif
      
!       call WriteElMat(CEM%Elmat, CEM%NBELDOF, 'mat')
!       stop

      err = OK()
      return
      end subroutine NodalEddyCurrent
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CEMAssembly
     &  (
     &  CEM, time, SOL, SOLi, SOLii, pkrylov, diff, buildMat, PERM, 
     &  AMat, PMat, dSOL, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(CEMData), intent(inout)                 :: CEM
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
      nbElement = getMeshNbElement(CEM%MD, err)
      nbUnknown = getColDim(AMat)

      if(pkrylov) nbUnknown = getColDim(PMat)

! MODULE ELEMENT
      NBELDOF  = getVarNBELDOF(CEM%ED,'',err)
      LNBELDOF = getVarNBELDOF(CEM%ED,'L',err)
      ANBELDOF = NBELDOF - LNBELDOF 

! INITIALISATION
      RHS   = 0.0d0

      if(buildMat) then
         call zerosMat(AMat)
      endif

! ASSEMBLAGE
      do e = 1, nbElement
! INITIALISATION DES DONNES LOCALES
         call CEMAssemblySetup
     &   (
     &   CEM, e, time, SOL, SOLi, SOLii, PERM, diff, dSOL, err
     &   )  

! CONSTRUCTION DU SYSTEME ELEMENTAIRE
         select case(trim(CEM%problem))
         case ('VECT_EDDY_CURRENT')
            call VectEddyCurrent(CEM, time, buildmat, diff, err)
            
         case ('NODAL_EDDY_CURRENT')   
            call NodalEddyCurrent(CEM, time, buildmat, diff, err)

         case default 
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'CEMAssembly','Probleme inconnu')
            return
         end select

! ON ASSEMBLE LE TOUT
! ASSEMBLAGE POUR LES METHODES PROJETEES
         if(buildMat .and. pkrylov) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, NBELDOF
               numi = CEM%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + CEM%elRHS(m)
                  do n = 1, ANBELDOF
                     numj = CEM%elNumbr(n)
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        if(m <= ANBELDOF) then
                           call addMat
     &                     (
     &                     AMat, numi, numj, CEM%elMat(m,n), err
     &                     )
                        else
                           call addMat
     &                     (
     &                     PMat, numi, numj, CEM%elMat(m,n), err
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
               numi = CEM%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + CEM%elRHS(m)
                  do n = 1, NBELDOF
                     numj = CEM%elNumbr(n)
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        call addMat
     &                  (
     &                  AMat, numi, numj, CEM%elMat(m,n), err
     &                  )
                        if(err /= OK()) STOP
                     endif 
                  enddo
               endif
            enddo

         else
! ICI ON ASSEMBLE SEULEMENT LE MEMBRE DE DROITE
            do m = 1, NBELDOF
               numi = CEM%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + CEM%elRHS(m)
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

! CONTRAITES DE PERIODICITE
!       if(isPerCnd(CEM%MD))then
!          call PerCndAssembly(CEM,SOL,PERM,AMat,PMat,RHS,err)
!       endif

! CONTRAITES DE DEBITS
!       if(isDebit(CEM%MD))then
!          call DebitAssembly(CEM,time,SOL,PERM,AMat,PMat,RHS,err)
!       endif

! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE 
! DROITE EST PLUS PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
      do i = 1, nbUnknown
         if(ABS(RHS(i)) <= epsilon(1.0d0)) RHS(i)=0.0d0
      enddo

      err = OK()
      return
      end subroutine CEMAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CEMWriteSolution
     &  (
     &  CEM, filename, maxTimeStep, iterNb, time, SOL, err, restart
     &  )
      implicit none 
! ARGUMENT(S)
      type(CEMData), intent(inout)                    :: CEM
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
!       call newPhi(CEM%Quad3D,CEM%nbQuad3D,'P1DISC',Psi,nbPsi,err)

! INITIALISATION
!       call getElCoord(CEM%ED,elCoord,err)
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
      nbDOF = getMeshNbDOF(CEM%MD, err)
      write(IOS_SOL, '(i0)') nbDOF
           
! GESTION DU REDEMARRAGE
      nbOptDOF = GetMeshNbOptDOF(CEM%MD)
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
      nbOpt = getMeshNbOptional(CEM%MD)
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
!          elNbVert  = getElNbVert(CEM%ED,err)
!          nbElement = getMeshNbElement(CEM%MD, err)
! 
! ! BOUCLE SUR LES /L/MENTS
!          do e = 1, nbElement
! ! ON VA CHERCHER LA NUMEROTATION LOCALE
!             call getMeshElNumbr(CEM%MD,CEM%ED,e,CEM%elNumbr, err)
!             call getMeshElVertex(CEM%MD,CEM%ED,e,CEM%elVert,err)
!             call getMeshElVertInd(CEM%MD,CEM%ED,e,CEM%elVertInd,err)  
! 
! ! LA MATRICE DE TRANSFORMATION DES DERIVEES
!             call BkMat(CEM%elVert, CEM%Bk, jac, err)
! 
! 
! !----------------------------------------------------------------------!
! !                       LE CHAMP DE VITESSE
! 
! ! LES COEFFICIENTS 
!             call getElVarCoef(CEM%ED,'U',CEM%elNumbr,SOL,CEM%U,err)
! 
! ! TRANSFORMATION DES DERIVEES 
!             call evalBkGradPhi
!      &      (
!      &      CEM%Bk, CEM%GradPhiU, CEM%nbPhiU, CEM%nbQuad3D, 
!      &      CEM%BkGradPhiU, err
!      &      )
! 
! ! INTERPOLATION DE GRADU EN TOUT POINT DE Quad
!             call evalGradVar
!      &      (
!      &      CEM%U,CEM%BkGradPhiU,CEM%nbPhiU,CEM%GradUk,err
!      &      )
! 
! ! INTERPOLATION DE GAMMAU EN TOUT POINT DE Quad
!             call evalGammaVar
!      &      (
!      &      CEM%U, CEM%BkGradPhiU, CEM%nbPhiU, CEM%GammaUk, err
!      &      )
! 
! ! INTERPOLATION DE OMEGA EN TOUT POINT DE Quad
!             call evalOmegaVar
!      &      (
!      &      CEM%U, CEM%BkGradPhiU, CEM%nbPhiU, CEM%OmegaUk, err
!      &      )  
!      
! !----------------------------------------------------------------------!
! !                       LA PSEUDO-CONCENTRATION
! 
!             if(CEM%multiPhase) then
! ! LES COEFFICIENTS
!                call getElVarCoef
!      &         (
!      &         CEM%ED,'F',CEM%elNumbr,CEM%SOLSTAR,CEM%Fhat,err
!      &         )
! 
! ! INTERPOLATION DE LA PSEUDO CONCENTRATION
!                call evalVar(CEM%FHat,CEM%PhiF,CEM%nbPhiF,CEM%FHatk,err)
!             endif     
! 
!          
! ! PROJECTION ET ECRITURE DES VARIABLES OPTIONNELLES
! ! LA VISCOSITE
!             if(CEM%OptVar(1))then 
! ! FLUIDE 1
!                call Viscosity
!      &         (
!      &         CEM%PD,CEM%nbQuad3D,1,CEM%GammaUk,CEM%muk1,err
!      &         )
! 
! ! FLUIDE 2
!                if(CEM%multiPhase) then
!                   call Viscosity
!      &            (
!      &            CEM%PD,CEM%nbQuad3D,2,CEM%GammaUk,CEM%muk1,err
!      &            )
!                   call PseudoConcMerge
!      &            (
!      &            CEM%nbQuad3D,CEM%FHatk,CEM%muk1,CEM%muk2
!      &            )
!                endif
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + CEM%muk1(k)*Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(2))then 
! ! FLUIDE 1
!                call Density(CEM%PD, CEM%nbQuad3D, 1, CEM%rhok1, err) 
! 
! ! FLUIDE 2
!                if(CEM%multiPhase) then
!                   call Density(CEM%PD, CEM%nbQuad3D, 2, CEM%rhok2, err) 
!                   call PseudoConcMerge
!      &            (
!      &            CEM%nbQuad3D,CEM%FHatk,CEM%rhok1,CEM%rhok2
!      &            )
!                endif
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + CEM%rhok1(k)*Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(3))then 
! ! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
!                do i = 1, CEM%nbPhiCD
!                   j = CEM%elVertInd(i)
!                   CEM%CD(i) = CEM%CD0(j)
!                enddo
!                call evalVar
!      &         (
!      &         CEM%CD, CEM%PhiCD, CEM%nbPhiCD, CEM%CDk, err
!      &         )
! 
! ! CALCUL DE LA VISCOTITE TURBULENTE
!                call EddyViscosity
!      &         (
!      &         CEM%EddyType, CEM%nbQuad3D, CEM%CDk, CEM%delta,  
!      &         CEM%GammaUk, CEM%OmegaUk, CEM%nuTurbk, err
!      &         )
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + CEM%nuTurbk(k)*Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(4))then 
! ! FLUIDE 1
!                call ThermalConductivity
!      &         (
!      &         CEM%PD,CEM%nbQuad3D,1,CEM%Ckk1,err
!      &         )
!                
! 
! ! FLUIDE 2
!                if(CEM%multiPhase) then
!                   call ThermalConductivity
!      &            (
!      &            CEM%PD,CEM%nbQuad3D,2,CEM%Ckk2,err
!      &            )
!                   call PseudoConcMerge
!      &            (
!      &            CEM%nbQuad3D,CEM%FHatk,CEM%Ckk1,CEM%Ckk2
!      &            )
!                endif
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + CEM%Ckk1(k)*Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(5))then 
! ! FLUIDE 1
!                call SpecificHeat
!      &         (
!      &         CEM%PD,CEM%nbQuad3D,1,CEM%Cvk1,err
!      &         )
!                
! 
! ! FLUIDE 2
!                if(CEM%multiPhase) then
!                   call SpecificHeat
!      &            (
!      &            CEM%PD,CEM%nbQuad3D,2,CEM%Cvk2,err
!      &            )
!                   call PseudoConcMerge
!      &            (
!      &            CEM%nbQuad3D,CEM%FHatk,CEM%Cvk1,CEM%Cvk2
!      &            )
!                endif
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + CEM%Cvk1(k)*Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(6))then 
! ! INTERPOLATION DES COEFFICIENTS DE LA VISCOTITE TURBULENTE.
!                do i = 1, CEM%nbPhiCD
!                   j = CEM%elVertInd(i)
!                   CEM%CD(i) = CEM%CD0(j)
!                enddo
!                call evalVar
!      &         (
!      &         CEM%CD, CEM%PhiCD, CEM%nbPhiCD, CEM%CDk, err
!      &         )
! 
! ! CALCUL DE LA VISCOTITE TURBULENTE
!                call EddyViscosity
!      &         (
!      &         CEM%EddyType, CEM%nbQuad3D, CEM%CDk, CEM%delta,  
!      &         CEM%GammaUk, CEM%OmegaUk, CEM%nuTurbk, err
!      &         )
! 
! ! DIFFUSIVITE THERMIQUE TURBULENTE
!                call EddyThermalDiffusivity
!      &         (
!      &         CEM%nuTurbk, CEM%Prt, CEM%aTurbk, err
!      &         )
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &                     + CEM%aTurbk(k)*Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(7))then 
! ! INTERPOLATION DE LA COURBURE (J'UTILISE LA PREMIERE COMPOSANTE DU
! ! VECTEUR POUR FAIRE CA. CA EVITE D'ALLOUER....) 
!                do i = 1, elNbVert
!                   k = CEM%elVertInd(i)
!                   CEM%CapForceCoef(1,i) = CEM%kappa(k)
!                enddo 
! 
! ! CALCUL DE LA COURBURE
!                call evalVar
!      &         (
!      &         CEM%CapForceCoef(1,:), CEM%PhiP1, CEM%nbPhiP1, 
!      &         CEM%CapForcek(1,:), err
!      &         )             
!             
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + CEM%CapForcek(1,k)*Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(8))then 
! ! INTERPOLATION DE LA FORCE CAPILLAIRE
!                do i = 1, elNbVert
!                   k = CEM%elVertInd(i)
!                   CEM%CapForceCoef(:,i) = CEM%CapForce(:,k)
!                enddo 
! 
! ! CALCUL DE LA FORCE CAPILLAIRE
!                call evalGradVar
!      &         (
!      &         CEM%CapForceCoef, CEM%PhiP1, CEM%nbPhiP1, CEM%CapForcek, 
!      &         err
!      &         )
!                          
! ! INTEGRATION
!                do i = 1,3 
!                   RHS = 0.0d0
!                   do k = 1,CEM%nbQuad3D
!                      RHS(1:4) = RHS(1:4) 
!      &             + CEM%CapForcek(i,k)*Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(9))then 
! ! COMPOSANTE 1            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + (CEM%gradUk(3,2,k)-CEM%gradUk(2,3,k))
!      &          *  Psi(1:4,k)*CEM%Weight3D(k)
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
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + (CEM%gradUk(1,3,k)-CEM%gradUk(3,1,k))
!      &          *  Psi(1:4,k)*CEM%Weight3D(k)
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
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + (CEM%gradUk(2,1,k)-CEM%gradUk(1,2,k))
!      &          *  Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(10))then 
! ! COMPOSANTE 12            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + 0.5d0*(CEM%gradUk(1,2,k)+CEM%gradUk(2,1,k))
!      &          *  Psi(1:4,k)*CEM%Weight3D(k)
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
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + 0.5d0*(CEM%gradUk(1,3,k)+CEM%gradUk(3,1,k))
!      &          *  Psi(1:4,k)*CEM%Weight3D(k)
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
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          + 0.5d0*(CEM%gradUk(2,3,k)+CEM%gradUk(3,2,k))
!      &          *  Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(11))then            
! ! INTEGRATION
!                RHS = 0.0d0
!                do k = 1,CEM%nbQuad3D
!                   RHS(1:4) = RHS(1:4) 
!      &          +(CEM%gradUk(1,1,k)+CEM%gradUk(2,2,k)+CEM%gradUk(3,3,k))
!      &          * Psi(1:4,k)*CEM%Weight3D(k)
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
!             if(CEM%OptVar(12))then
!                call getMeshCtrlPtHull(CEM%MD,CtrlPtHull,err)
!                idum = getMeshNbGeoNode(CEM%MD,err)
! ! INTERPOLATION 
!                idum = 0
!                do i = 1, elNbVert
!                   k = CEM%elVertInd(i)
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
      call getDT0DT1(CEM%TSD, dt0, dt1, err)

      write(IOS_SOL, '(E23.16)')  time
      write(IOS_SOL, '(E23.16)')  dt0
      write(IOS_SOL, '(E23.16)')  dt1
      
      close(IOS_SOL)
      
!       call delPhi(Psi,err)

      err = OK()
      return 
      end subroutine CEMWriteSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CEMReadSolution
     &  (
     &  CEM, filename, maxTimeStep, timeStep, time, dt0, dt1, 
     &  SOL, SOLi, SOLii, RESTART, err
     &  )
! ARGUMENT(S)
      type(CEMData), intent(inout)                    :: CEM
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
      from     = 'CEMReadSolution'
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
      if(nbDOF /= getMeshNbDOF(CEM%MD,err))then 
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
      if(iterNb > 1 .and. CEM%unsteady)then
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
         if(nbDOF /= getMeshNbDOF(CEM%MD,err))then 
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
         if(nbDOF /= getMeshNbDOF(CEM%MD,err))then 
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
      end subroutine CEMReadSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CEMSolutionInitialize
     &  (
     &  CEM, maxTimeStep, iterNb, time, dt0, dt1, SOL, SOLi, SOLii, 
     &  RESTART, err
     &  )
      implicit none     
! ARGUMENT(S)
      type(CEMData), intent(inout)                    :: CEM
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
      from = 'CEMSolutionInitialize'
       
! CHARGEMENT DE LA SOLUITON INITIALE  
      call SetInitialSolution(CEM%MD, SOL, err)
      if(err /= 0) then
         err = FAILURE()
         message = 'SetInitialSolution'
         call WriteErrMessage(err,from, message)
         return
      endif     
 
! ON VERIFIE S'IL Y EN A UNE FOURINE DAN UN FICHIER ET ON ECRASE 
      call CEMReadSolution
     &  (
     &  CEM, 'GECNL.sol', maxTimeStep, iterNb, time, dt0, dt1, 
     &  SOL, SOLi, SOLii, RESTART, err
     &  )     
      if(err /= 0) then
         err = FAILURE()
         message = 'CEMReadSolution'
         call WriteErrMessage(err,from, message)
         return
      endif 
      
      if(.not. RESTART)then      
! IMPOSITION DES CONDITIONS FRONTIERES
         call CEMBoundaryCondition(CEM, time, SOL, err)
         if(err /= 0) then
            err = FAILURE()
            message = 'SetInitialSolution'
            call WriteErrMessage(err,from, message)
            return
         endif
      endif      
           
      err = OK()
      return
      end subroutine CEMSolutionInitialize
!======================================================================!
!                                                                      !
!======================================================================!            
      subroutine CEMBoundaryCondition(CEM, time, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(CEMData), intent(inout)                    :: CEM
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'CEMBoundaryCondition'
      
! IMPOSITION DES CONDITION DE DIRICHLET
      call DirichletUpdate(CEM%MD, SOL, time, err)
      if(err /= 0) then 
         err = FAILURE()
         message = 'DirichletUpdate'
         call WriteErrMessage(err,from, message)
         return
      endif
      
      err = OK()
      return
      end subroutine CEMBoundaryCondition     
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine CEMSolutionUpdate(CEM, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(CEMData), intent(inout)                    :: CEM
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'CEMSolutionUpdate'
      
      err = OK()
      return
      end subroutine CEMSolutionUpdate   
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine CEMTimeStepInitialize
     &   (
     &   CEM, Dn, SOL, SOLi, SOLii, SOLp, err
     &   )
      implicit none 
! ARGUMENTS
      type(CEMData) , intent(inout)                :: CEM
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
      from = 'CEMTimeStepInitialize'      
      
! RECCUPERATION DE DONNEES
      nbDOF     = getMeshNbDOF(CEM%MD, err)
      nbUnknown = getMeshVarNbUnknown(CEM%MD, '', err)    
      
! INITIALISATION DE SOL 
      LBND = 1
      UBND = nbDOF
      N    = nbDOF
      call TimeSchemeUpdate
     &   (
     &   CEM%TSD, N, 0, CEM%TIMESCHEME, Dn, SOLp, SOL, SOLi, 
     &   SOLii, err
     &   )
      
! DANS CES CAS, IL FAUT FAIRE UN PAS D'EULER
      if(trim(CEM%TIMESCHEME)=='BDF2' .or. 
     &   trim(CEM%TIMESCHEME)=='ABDF2')
     &   CEM%TIMESCHEME = 'EULER'
      
      err = OK()
      return
      end subroutine  CEMTimeStepInitialize         
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine CEMTimeStepUpdate
     &   (
     &   CEM, time, timeStep, Dn, SOL, SOLi, SOLii, SOLp, 
     &   reallocMat, err
     &   )
      implicit none 
! ARGUMENTS
      type(CEMData) , intent(inout)                :: CEM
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
      from = 'CEMTimeStepUpdate'   
      
! RECCUPERATION DE DONNEES
      nbDOF     = getMeshNbDOF(CEM%MD, err)
      nbUnknown = getMeshVarNbUnknown(CEM%MD, '', err)         
      
! MISE-A-JOUR DU PAS DE TEMPS
      if(getVarDOF(CEM%ED,'H',err) > 0)then
         call getMeshVarRange(CEM%MD,'H', LBND, UBND, err)
         
      elseif(getVarDOF(CEM%ED,'H1',err) > 0)then
         call getMeshVarRange(CEM%MD,'H1', LBND, UBND, err)
      endif
      
      N = UBND - LBND + 1

      if(trim(CEM%TIMESCHEME) == 'ABDF2' .and. N > 0) then
         call evalUp
     &   (
     &   CEM%TSD, N, SOL(LBND:UBND), SOLi(LBND:UBND), 
     &   SOLii(LBND:UBND), SOLp(LBND:UBND), err
     &   )

         if(timeStep > 1)then
            call TimeStepUpdate
     &      (
     &      CEM%TSD, N, Dn(LBND:UBND), SOLp(LBND:UBND), 
     &      SOL(LBND:UBND), err
     &      )
         endif
      endif      

! MISE A JOUR DE SOL AUX TEMPS n+1, n et n-1
      if(getVarDOF(CEM%ED,'H',err) > 0)then
      call getMeshVarRange(CEM%MD,'H', LBND, UBND, err)
         
      elseif(getVarDOF(CEM%ED,'H1',err) > 0)then
         call getMeshVarRange(CEM%MD,'H1', LBND, UBND, err)
      endif
      
      N = UBND - LBND + 1

      call TimeSchemeUpdate
     &  (
     &  CEM%TSD, N, timeStep, CEM%TIMESCHEME, Dn(LBND:UBND), 
     &  SOLp(LBND:UBND), SOL(LBND:UBND), SOLi(LBND:UBND), 
     &  SOLii(LBND:UBND), err
     &  )

! MISE-A-JOURS 
      reallocMat = .false.
   
      
! A VENIR
! MISE A JOUR  DES CONDITIONS FRONTIERES
!       call CEMBoundaryCondition(CEM, time, SOL, err)
!       if(err /= 0) then
!          err = FAILURE()
!          message = 'SetInitialSolution'
!          call WriteErrMessage(err,from, message)
!          return
!       endif   

! L'ITERATION D'EULER EST TERMINEE, ON REVIENT AU BON SCHEMA 
      CEM%TIMESCHEME = CEM%TIMESCHEME0
      
      err = OK()
      return
      end subroutine  CEMTimeStepUpdate
!======================================================================!
!                                                                      !
!======================================================================!       
      end module MaxwellEquationsMod