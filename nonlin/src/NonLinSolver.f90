      module NonLinSolverMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use BlasAddonsMod
      use ElementMod
      use FittingMod
      use LinearSolverMod
      use MatrixMod
      use MeshMod
      use QuadratureMod
      use TimeSchemeMod
      use TransformMod
      use UserDefineMod
      use ServiceFunctionMod
      use MX3DEquationsMod
      use MX3DPhysicsMod
      use MX3DDataIOMod
      use NS3DEquationsMod
      use NS3DPhysicsMod
      use NS3DDataIOMod
      

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! CONSTANTES/VARIABLES                                                 !
!======================================================================!
      double precision, parameter, private      :: DIVTOL       = 1.0d90 ! debug
      integer, parameter, private               :: CONVERGENCE  = 100
      integer, parameter, private               :: DIVERGENCE   = 101
      integer, parameter, private               :: GOON         = 102
      integer, parameter, private               :: STATIONARY   = 103

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!   
      type :: NLSData
      private   
! EQUATIONS A RESOUDRE PAR LE SOLVEUR ELEMENTS FINIS
      character(len=8)                          :: equation    = ''
      
! NOYAUX (TRONC COMMUN)
      type(ElementData), pointer                :: ED          => NULL()
      type(MeshData), pointer                   :: MD          => NULL()
      type(QuadratureData), pointer             :: QD          => NULL()
      type(TimeSchemeData), pointer             :: TSD         => NULL()   
 
! EQUATION DE NAVIER-STOKES
      type(NSEData), pointer                    :: NSE         => NULL()
      type(NSPhysicsData), pointer              :: NSPD        => NULL()
      
! EQUATIONS DE MAXWELL
      type(MXEData), pointer                    :: MXE         => NULL()
      type(MXPhysicsData), pointer              :: MXPD        => NULL()
      
! REDEMARRAGE 
      logical                                   :: RESTART      =.false.

! DONNEES DU PROBLEME
! DONNEES POUR L'INTEGRATION TEMPORELLE
      double precision                          :: time         = 0.0d0
      double precision                          :: EndTime      = 0.0d0
      double precision                          :: dt           = 0.0d0
      logical                                   :: unsteady     =.false.
      integer                                   :: timeStep     = 0
      integer                                   :: maxTimeStep  = 0
      
! DONNEES DU SOLVER
! INTERRUPTEURS
      logical                                   :: buildMat  =.false.
      logical                                   :: diff      =.false.
      
! DONNEES POUR LA RESOLUTION 
! LINEAIRE
      logical                                   :: krylov    =.false.
      logical                                   :: pkrylov   =.false.
      character(len=16)                         :: solver    = ''
      logical                                   :: LPrecond  =.false.
      character(len=8)                          :: LPType    =''
      logical                                   :: RPrecond  =.false.
      character(len=8)                          :: RPType    =''
      integer                                   :: Maxfil    = 0
      integer                                   :: ProjDim   = 0
      double precision                          :: aTol      = 0.0d0
      double precision                          :: rTol      = 0.0d0
      double precision                          :: maxTol    = 0.0d0
      logical                                   :: isDG      = .false.
      logical                                   :: isSL      = .false.
      double precision                          :: DGResNRM2   = 0.0d0
!       double precision                          :: DGResNRMINF = 0.0d0
      double precision                          :: DGdSNRM2    = 0.0d0
      double precision                          :: DGdUNRMINF  = 0.0d0

! NON-LINEAIRE
      integer                                   :: maxPicard = 0
      integer                                   :: maxNewton = 0
      double precision                          :: duTol     = 0.0d0
      double precision                          :: resTol    = 0.0d0    
      
! SYSTEME GLOBAL
      integer                                   :: nbUnknown   = 0
      integer                                   :: nbDGUnknown = 0
      type(Matrix)                              :: AMat
      type(Matrix)                              :: PMat
!       type(Matrix)                              :: DGMat   ! DG 
      
      integer                                   :: nbDOF       = 0
      double precision                          :: SOLdt       = 1.0d0
      integer                                   :: nbSOL       = 8
      type(DoublePointer),dimension(MAXNBSOL)   :: SOL         
      double precision, dimension(MAXNBSOL)     :: t           = 0.0d0
      double precision, dimension(:), pointer   :: dSOLdt      => NULL()
      double precision, dimension(:), pointer   :: dSOL        => NULL()
      double precision, dimension(:), pointer   :: RHS         => NULL()

! REORDONNEMENT DES INDICES
      logical                                   :: reordering   =.false. 
      integer, dimension(:), pointer            :: PERM        => NULL()
      character(len=8)                          :: ALGO         = ''
      
! GESTION DE L'INITIALISATION
      logical                                   :: INITIALIZED = .false.
      
      end type NLSData

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
      private                                   :: NLSAssembly
      private                                   :: StatusOfConvergence
      private                                   :: NLSNonLinearSolve
      private                                   :: NLSSolveUnsteady
      private                                   :: NLSSolutionInitialize
      private                                   :: NLSSolutionUpdate
      private                                   :: NLSTimeStepInitialize
      private                                   :: NLSTimeStepUpdate
      private                                   :: NLSWriteSolution

      contains
      
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!


!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine NLSInitialize(NLS, err)
      implicit none 
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err
      
! VARIABLES COMMUNES
      character(len=8)                          :: equation
      character(len=8)                          :: elType
      character(len=32)                         :: problem
      character(len=32)                         :: buffer
      logical                                   :: thermic
      logical                                   :: unsteady
      character(len=16)                         :: solver
      logical                                   :: krylov
      logical                                   :: pkrylov
      logical                                   :: LPrecond
      character(len=8)                          :: LPType
      logical                                   :: RPrecond
      character(len=8)                          :: RPType
      logical                                   :: Reordering
      integer                                   :: Maxfil
      double precision                          :: atol
      double precision                          :: rtol
      double precision                          :: maxTol
      integer                                   :: maxPicard
      integer                                   :: maxNewton
      double precision                          :: duTol
      double precision                          :: resTol
      double precision                          :: du
      integer                                   :: precdeg
      logical                                   :: adapt
      integer                                   :: order
      double precision                          :: dt
      double precision                          :: ratio0
      double precision                          :: dtRtol
      double precision                          :: dtAtol
      integer                                   :: maxTimeStep
      character(len=8)                          :: TimeScheme
      integer                                   :: ProjDim
      character(len=8)                          :: cdum
      integer                                   :: i
      double precision                          :: ti, tf
      
! VARIABLES NAVIER-STOKES            
      integer                                   :: NSLEVEL
      double precision                          :: NSeps
      double precision                          :: NSFDIFFTOL
      double precision                          :: NSepsP
      double precision                          :: NSepsL
      logical                                   :: NSGravity
      logical                                   :: NSCentrifugal
      logical                                   :: NSCoriolis
      logical                                   :: NSSurfTens
      logical                                   :: NSViscDiss
      double precision                          :: NSgamma
      character(len=8)                          :: NSRecType
      character(len=16), dimension(2)           :: NSviscType 
      double precision, dimension(2)            :: NSmu         
      double precision, dimension(2)            :: NSeta         
      double precision, dimension(2)            :: NSCYm         
      double precision, dimension(2)            :: NSlambda      
      double precision, dimension(2)            :: NSCYn        
      logical                                   :: NSLES
      character(len=16)                         :: NSEddyType 
      double precision                          :: NSCs          
      double precision                          :: NSdelta      
      double precision                          :: NSPrt
      double precision, dimension(2)            :: NSrho
      double precision, dimension(2)            :: NSCv
      double precision, dimension(2)            :: NSCk
      double precision, dimension(16)           :: NSAdimCoeff
      logical                                   :: NSUstabilize
      character(len=8)                          :: NSUstabType
      logical                                   :: NSTstabilize
      character(len=8)                          :: NSTstabType
      logical                                   :: NSFstabilize
      character(len=8)                          :: NSFstabType
      logical                                   :: NSPstabilize
      character(len=8)                          :: NSPstabType      
      logical                                   :: NSmultiPhase
      logical, dimension(12)                    :: NSOptVar  
      logical                                   :: NSTrDG
      logical                                   :: isNSTrSL
      character(len=8)                          :: NSTrSLType
      logical                                   :: NSviscoelastic 
      logical                                   :: isNSVisSL
      character(len=8)                          :: NSVisSLType 
      integer                                   :: nbUnknowni  
      integer                                   :: nbDOFi
!       logical                                   :: isDG = .false.
      
! VARIABLES MAXWELL  
      logical                                   :: MXmixed
      logical                                   :: MXregularized
      double precision                          :: MXeps
      logical, dimension(12)                    :: MXOptVar 
      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''

      from = 'NLSInitialize'
      
! VERIFICATION 
      if(NLS%INITIALIZED)then
         err = FAILURE()
         message = 'module deja initialise'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      write(IOS_STDOUT,*)
      write(IOS_STDOUT,*)
      write(IOS_STDOUT,*)
      write(IOS_STDOUT,'(a)')
     &   ' ___________________________________________________________ '
      write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
      write(IOS_STDOUT,'(a)') 
     &   '|                INITIALISATION DU SOLVEUR                  |'
      write(IOS_STDOUT,'(a)')
     &   '|___________________________________________________________|'
      write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
      write(IOS_STDOUT,'(a)') 
     &   "| Lecture du fichier data                                   |"
     
! ON VA VOIR DE QUELLES EQUATIONS IL S'AGIT
      open(unit=IOS_DATA, file=trim(IOS_DATAFILE), action='read')
      rewind(IOS_DATA)
      read(IOS_DATA,*) NLS%equation
      rewind(IOS_DATA)
      close(IOS_DATA)
      
! ACQUISITION DES DONNEES DU PROBLEME A RESOUDRE
      select case(trim(NLS%equation))     
      case('NSE')
         call NSReadDataFile
     &   (
     &   elType, problem, thermic, unsteady, NSmultiPhase, NSLEVEL, 
     &   NSeps, NSFDIFFTOL, NSepsP, NSepsL, NSGravity, NSCentrifugal, 
     &   NSCoriolis, NSSurfTens, NSViscDiss, NSgamma, NSRecType, 
     &   NSviscType, NSmu, NSeta, NSCYm, NSlambda, NSCYn, NSLES, 
     &   NSEddyType, NSCs, NSdelta, NSPrt, NSrho, NSCv, NSCk, 
     &   NSAdimCoeff, NSUstabilize, NSUstabType, NSTstabilize, 
     &   NSTstabType, NSFstabilize, NSFstabType, NSPstabilize, 
     &   NSPstabType, krylov, pkrylov, solver, LPrecond, LPType, 
     &   RPrecond, RPType, Reordering, Maxfil, atol, rtol, maxTol, 
     &   maxPicard, maxNewton, duTol, resTol, du, precdeg, TimeScheme, 
     &   order, adapt, dt, ratio0, dtRtol, dtAtol, maxTimeStep, 
     &   NSOptVar, NSTrDG, isNSTrSL, NSTrSLType, NSviscoelastic, 
     &   isNSVisSL, NSVisSLType, err
     &   )
! ALLOCATION ET INITIALISATION DES MODULES
         write(IOS_STDOUT,'(a)') 
     &   "| Initialisation des modules internes                       |"
           
! MODULE DE LA PHYSIQUE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Proprietes physiques                                 |"
     
         allocate(NLS%NSPD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
     
         call NSPhysicsInitialize
     &   (
     &   NLS%NSPD, NSviscType, NSmu, NSeta, NSCYm, NSlambda, NSCYn, 
     &   NSrho, NSCv, NSCk, err
     &   )
         if(err /= 0) stop   
 
! ACQUISITION DE DONNEES PROVENANT DE DIFFERENTS MODULES
! MODULE DE QUADRATURE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en espace                                |"
     
         allocate(NLS%QD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
         
         call QuadratureInitialize(NLS%QD, precdeg, err)
         if(err /= 0) stop 
         
! MODULE ELEMENT 
         write(IOS_STDOUT,'(a)') 
     &   "|    - Element de reference                                 |"
         allocate(NLS%ED, stat=err)
         
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         call ElementInitialize
     &   (
     &   NLS%ED, elType, NLS%equation, .false., thermic, NSmultiphase, 
     &   NSTrDG, err
     &   )
         if(err /= 0) stop

! MODULE DE MAILLAGE
         write(IOS_STDOUT,'(a)') 
     &   "|    - Maillage                                             |"
     
         allocate(NLS%MD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
         if(NSTrDG .or. NSviscoelastic) NLS%isDG = .true.
         if(isNSTrSL .or. isNSVisSL) NLS%isSL = .true.

         call meshInitialize(NLS%MD, NLS%ED, NLS%QD, NLS%isDG, err)
         if(err /= 0) stop

! MODULE DE LA DYNAMIQUE DES FLUIDES    
         write(IOS_STDOUT,'(a)') 
     &   "|    - Dynamique des fluides                                |" 
      
         allocate(NLS%NSE, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         call NSEInitialize
     &   (
     &   NLS%NSE, NLS%MD, NLS%ED, NLS%NSPD, NLS%QD, problem, 
     &   thermic, NSmultiPhase, NSLEVEL, NSeps, NSFDIFFTOL, NSepsP, 
     &   NSepsL, NSGravity, NSCentrifugal,NSCoriolis, NSSurfTens, 
     &   NSViscDiss, NSgamma, NSRecType, NSviscType, NSmu, NSeta,NSCYm, 
     &   NSlambda, NSCYn, NSLES, NSEddyType, NSCs, NSdelta, NSPrt, 
     &   NSrho, NSCv, NSCk, NSAdimCoeff, NSUstabilize, NSUstabType, 
     &   NSTstabilize, NSTstabType, NSFstabilize, NSFstabType, 
     &   NSPstabilize, NSPstabType, du, precdeg, unsteady, NSOptVar, 
     &   ProjDim, NSTrDG, isNSTrSL, NSTrSLType, NSviscoelastic,
     &   isNSVisSL, NSVisSLType, err
     &   )
         if(err /= 0) stop
         
! MODULE D'INTEGRATION EN TEMPS
         write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en temps                                 |"
     
         allocate(NLS%TSD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
      
          
         NLS%nbUnknown = getMeshNbDOF(NLS%MD, err)
         call TimeSchemeInitialize
     &   (
     &   NLS%TSD, TimeScheme, order, adapt, dt, ratio0, dtRtol, dtAtol, 
     &   NLS%nbUnknown, err
     &   )          
         if(err /= 0) stop  
     
      case('MXE')    

        call MXReadDataFile
     &  (
     &  equation, elType, problem, thermic, unsteady, MXmixed, 
     &  MXregularized, MXeps, solver, krylov, pkrylov, LPrecond,  
     &  LPType, RPrecond, RPType, Reordering, Maxfil, atol, rtol,maxTol, 
     &  maxPicard, maxNewton, duTol, resTol, du, precdeg, TimeScheme, 
     &  order, adapt, dt, ratio0, dtRtol, dtAtol, maxTimeStep, MXOptVar, 
     &  err
     &  )
     
      if(err /= 0)then 
         err = FAILURE()
         message = 'Erreur de lecture du fichier *.data.'
         call WriteErrMessage(err, from, message)
         return
      endif           
      
! ALLOCATION ET INITIALISATION DES MODULES
      write(IOS_STDOUT,'(a)') 
     &   "| Initialisation des modules internes                       |" 
 
! ACQUISITION DE DONNEES PROVENANT DE DIFFERENTS MODULES
! MODULE DE QUADRATURE
      write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en espace                                |"
     
      allocate(NLS%QD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      call QuadratureInitialize(NLS%QD, precdeg, err)
      if(err /= 0) stop 
      
! MODULE ELEMENT 
      write(IOS_STDOUT,'(a)') 
     &   "|    - Element de reference                                 |"
      allocate(NLS%ED, stat=err)
      
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      call ElementInitialize
     & (
     & NLS%ED,elType,equation,MXmixed,thermic,.false.,.false., err
     & )
      if(err /= 0) stop
      
! MODULE DE MAILLAGE
      write(IOS_STDOUT,'(a)') 
     &   "|    - Maillage                                             |"
     
      allocate(NLS%MD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      call meshInitialize(NLS%MD, NLS%ED, NLS%QD, .false., err)
      if(err /= 0) stop
      
! MODULE DE LA PHYSIQUE
      write(IOS_STDOUT,'(a)') 
     &   "|    - Proprietes physiques                                 |"
     
      allocate(NLS%MXPD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
     
      i = getMeshNbMaterial(NLS%MD,err)      
      call MXPhysicsInitialize(NLS%MXPD, i, err)
      if(err /= 0) stop          

! MODULE D'ELECTRO-MAGNETISME 
         write(IOS_STDOUT,'(a)') 
     &   "|    - Electro-magnetisme                                   |" 
      
         allocate(NLS%MXE, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif

         call MXEInitialize
     &   (
     &   NLS%MXE, NLS%MD, NLS%ED, NLS%MXPD, NLS%QD, 
     &   problem, du, precdeg, unsteady, MXmixed, MXregularized,  
     &   MXeps, MXOptVar, ProjDim, err
     &   )
         if(err /= 0) stop
         
! MODULE D'INTEGRATION EN TEMPS
         write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en temps                                 |"
     
         allocate(NLS%TSD, stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            message = 'memoire insuffisante'
            call WriteErrMessage(err, from, message)
            return
         endif
      
         NLS%nbUnknown = getMeshNbDOF(NLS%MD, err)         
         call TimeSchemeInitialize
     &   (
     &   NLS%TSD, TimeScheme, order, adapt, dt, ratio0, dtRtol, dtAtol, 
     &   NLS%nbUnknown, err
     &   )          
         if(err /= 0) stop             
         
      end select
     
! COPIE DES DONNES 
      NLS%unsteady       = unsteady
      NLS%solver         = solver
      NLS%krylov         = krylov
      NLS%pkrylov        = pkrylov
      NLS%LPrecond       = LPrecond
      NLS%LPType         = LPType
      NLS%RPrecond       = RPrecond
      NLS%RPType         = RPType
      NLS%Reordering     = Reordering
      NLS%Maxfil         = Maxfil
      NLS%atol           = atol
      NLS%rtol           = rtol
      NLS%maxTol         = maxTol
      NLS%maxPicard      = maxPicard
      NLS%maxNewton      = maxNewton
      NLS%duTol          = duTol
      NLS%resTol         = resTol
      NLS%EndTime        = maxTimeStep*dt
      NLS%maxTimeStep    = maxTimeStep + 1
      NLS%ProjDim        = 0
      NLS%time           = 0.0d0   
      
! CORRECTIONS
      if(adapt)       NLS%maxTimeStep = 1000000000
      if(NLS%pkrylov) NLS%ProjDim     = ProjDim

! ALLOCATION DES COMPOSANTES DU SYSTEME LINEAIRE GLOBAL    
      NLS%nbDOF     = getMeshNbDOF(NLS%MD, err)
      NLS%nbUnknown = getMeshVarNbUnknown(NLS%MD,'', err)

! ON EN ALLOUE PLUS QUE NECESSAIRE, MAIS CA SIMPLIFIE LA GESTION.
      do i = 1, NLS%nbSOL
         if(err == 0) allocate(NLS%SOL(i)%DP(NLS%nbDOF), stat=err)
      enddo 
      if(err == 0) allocate(NLS%dSOLdt(NLS%nbDOF), stat=err)
      if(err == 0) allocate(NLS%dSOL(NLS%nbDOF), stat=err)   
      if(err == 0) allocate(NLS%RHS(NLS%nbUnknown), stat=err)
      if(err == 0) allocate(NLS%PERM(NLS%nbUnknown), stat=err)
!       endif
      
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! REDUCTION DE LA LARGEUR DE BANDE 
!       if(NLS%isDG)then
!         do i = 1, nbUnknowni
!            NLS%PERM(i)  = i
!         enddo  
!       else
         do i = 1, NLS%nbUnknown 
            NLS%PERM(i)  = i
         enddo  
!       endif

      NLS%INITIALIZED  =.true.  
      
! ECRITUDE DE LA PARTIE STATIQUE DE LA SORTIE GENERIQUE DE DARYL   
      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture de la table des coordonnees                 |'
      call WriteCoord(NLS%MD,'./sol/iter',err)

      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture de la table de connectivite                 |'      
      call WriteConnect(NLS%MD,'./sol/iter',err)
 
      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture des variables                               |'
      call WriteVariable(NLS%MD,'./sol/iter',err)        
      
      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture du fichier Daryl.log                        |'    
! ECRIRE LES DONNEES ET LES STATS DANS LE FICHIER DARYL.LOG
      select case(trim(NLS%equation))
      case('NSE')
         call NSWriteDataLog
     &   (
     &   NLS%MD, elType, problem, thermic, unsteady, NSmultiPhase, 
     &   NSLEVEL, NSeps, NSFDIFFTOL, NSepsP, NSepsL, NSGravity, 
     &   NSCentrifugal, NSCoriolis, NSSurfTens, NSViscDiss, NSgamma, 
     &   NSRecType, NSviscType, NSmu, NSeta, NSCYm, NSlambda, NSCYn, 
     &   NSLES, NSEddyType, NSCs, NSdelta, NSPrt, NSrho, NSCv, NSCk, 
     &   NSAdimCoeff, NSUstabilize, NSUstabType, NSTstabilize, 
     &   NSTstabType, NSFstabilize, NSFstabType, NSPstabilize, 
     &   NSPstabType, krylov, pkrylov, solver, LPrecond, LPType, 
     &   RPrecond, RPType, Reordering, Maxfil, atol, rtol, maxTol, 
     &   maxPicard, maxNewton, duTol, resTol, du, precdeg, TimeScheme,
     &   order, adapt, dt, ratio0, dtRtol, dtAtol, maxTimeStep, 
     &   NSOptVar, err
     &   )
      case('MXE')
         call MXWriteDataLog
     &   (
     &   NLS%MD, equation, elType, problem, thermic, unsteady, MXmixed, 
     &   MXregularized, MXeps, solver, krylov, pkrylov, LPrecond, 
     &   LPType, RPrecond, RPType, Reordering, Maxfil, atol, rtol,  
     &   maxTol, maxPicard, maxNewton, duTol, resTol, du, precdeg, 
     &   TimeScheme, order, adapt, dt, ratio0, dtRtol, dtAtol, 
     &   maxTimeStep, MXOptVar, err
     &   )

      end select
     
      write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
      write(IOS_STDOUT,'(a)') 
     &   '|___________________________________________________________|'

      err = OK()
      return
      end subroutine NLSInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isNLSInitialized(NLS)
      implicit none 
! ARGUMENT
      type(NLSData), intent(in)                 :: NLS
      
      isNLSInitialized = NLS%INITIALIZED
      return 
      end function isNLSInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSFinalize(NLS, err)
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 
      
! VARIABLES 
      integer                                   :: i 
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION 
      from    = 'NLSFinalize'
      message = ''
      
! APPEL DES DESTRUCTEURS DES MODULES
      select case(trim(NLS%equation))
      case('NSE')
         call NSEFinalize(NLS%NSE,err)
         call NSPhysicsFinalize(NLS%NSPD,err)
         
      case('MXE')
         call MXEFinalize(NLS%MXE,err)
         call MXPhysicsFinalize(NLS%MXPD,err)
               
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return         
      end select
      
      call QuadratureFinalize(NLS%QD,err)
      call TimeSchemeFinalize(NLS%TSD,err)
      call MeshFinalize(NLS%MD,err)
      call ElementFinalize(NLS%ED,err)

! DESALLOCATION LOCALE
      if(associated(NLS%QD))        deallocate(NLS%QD)
      if(associated(NLS%TSD))       deallocate(NLS%TSD)
      if(associated(NLS%MXE))       deallocate(NLS%MXE)
      if(associated(NLS%MXPD))      deallocate(NLS%MXPD)
      if(associated(NLS%NSE))       deallocate(NLS%NSE)
      if(associated(NLS%NSPD))      deallocate(NLS%NSPD)
      if(associated(NLS%MD))        deallocate(NLS%MD)
      if(associated(NLS%ED))        deallocate(NLS%ED)
      if(associated(NLS%dSOLdt))    deallocate(NLS%dSOLdt)
      if(associated(NLS%dSOL))      deallocate(NLS%dSOL)
      if(associated(NLS%RHS))       deallocate(NLS%RHS)
      if(associated(NLS%PERM))      deallocate(NLS%PERM)
      
      
      nullify(NLS%QD)
      nullify(NLS%TSD)
      nullify(NLS%NSE)
      nullify(NLS%NSPD)
      nullify(NLS%MXE)
      nullify(NLS%MXPD)
      nullify(NLS%MD)
      nullify(NLS%ED)
      nullify(NLS%dSOLdt)
      nullify(NLS%dSOL)
      nullify(NLS%RHS)
      nullify(NLS%PERM)
      
      do i = 1, NLS%nbSOL
         deallocate(NLS%SOL(i)%DP)
         nullify(NLS%SOL(i)%DP)
      enddo

      call delMat(NLS%AMat,err)
      call delMat(NLS%PMat,err)
      
      NLS%INITIALIZED = .false.
      
      err = OK()
      return
      end subroutine NLSFinalize     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSAssembly(NLS,err)
      implicit none 
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSAssembly'
      message = ''

! CALCUL DE LA DERIVEE
      if(NLS%unsteady) call TimeSchemeDiff
     &   (
     &   NLS%TSD, NLS%SOL, NLS%dSOLdt, NLS%SOLdt, err
     &   )
      
! AIGUILLAGE 
      select case(trim(NLS%equation))
      case('NSE')
         call NSEAssembly
     &   (
     &   NLS%NSE, NLS%time, NLS%SOL(1)%DP, NLS%dSOLdt, NLS%SOLdt,
     &   NLS%pkrylov, NLS%diff, NLS%buildMat, NLS%PERM, NLS%AMat,  
     &   NLS%PMat, NLS%dSOL, NLS%RHS, NLS%DGResNRM2, NLS%DGdSNRM2, 
     &   NLS%DGdUNRMINF, err
     &   )      
     
      case('MXE')
         call MXEAssembly
     &   (
     &   NLS%MXE, NLS%time, NLS%SOL(1)%DP, NLS%dSOLdt, NLS%SOLdt,
     &   NLS%pkrylov, NLS%diff, NLS%buildMat, NLS%PERM, NLS%AMat,  
     &   NLS%PMat, NLS%dSOL, NLS%RHS, err
     &   )
      case default
         err = INVALID_ARG_ERR()
         message = 'Option d''assemblage inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
         
      err = OK()
      return
      end subroutine NLSAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolve(NLS, err)
      implicit none 
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err

! VARIABLE(S)
      double precision                          :: ti
      double precision                          :: tf
      integer                                   :: MatDim
      character(len=8)                          :: cdum
!       integer                                   :: DGnbUnknown

! VERIFICATION
      if(.not. NLS%INITIALIZED ) then
         err = FAILURE()
         call WriteErrMessage(err,'NLSSolve')
         return
      endif

! LANMXEENT DE LA SIMULATION
      write(IOS_STDOUT,'(a)')
     &   ' ___________________________________________________________ '
      write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
      write(IOS_STDOUT,'(a)') 
     &   '|                        RESOLUTION                         |'
      write(IOS_STDOUT,'(a)')
     &   '|___________________________________________________________|'
     
     
! INITIALISATION
!       write(IOS_STDOUT,'(a)') 
!      &   "  -Solution initiale"
      call NLSSolutionInitialize(NLS,err)
! REDUCTION DE LA LARGEUR DE BANDE
      if(NLS%reordering)then              
!          write(IOS_STDOUT,'(a)') 
!      &   "  -Reordonnement des indices"
! OPTION DE RENUMEROTATION A LA COMPILATION
!          NLS%ALGO = 'METIS'
         NLS%ALGO = 'SLOAN'
!          NLS%ALGO = 'RCM'
         cdum = 'DCRS'
         if(trim(NLS%ALGO) /= 'METIS') cdum = 'DCCS'
         
! ALLOCATION DES MATRICES TEMPORAIRES
         if(NLS%pkrylov) then
!             if(NLS%isDG)then
!               MatDim = NLS%nbUnknown - NLS%nbDGUnknown - NLS%ProjDim
!               if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

!               MatDim = NLS%nbUnknown - NLS%nbDGUnknown
!               if(err==0) call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)              
!             else
            MatDim = NLS%nbUnknown - NLS%ProjDim
            if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

            MatDim = NLS%nbUnknown
            if(err==0) call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
!             endif

!          elseif(NLS%isDG)then
! !             DGnbUnknown = getMeshVarNbDOF(NLS%MD, 'F', err)
!             MatDim = NLS%nbUnknown - NLS%nbDGUnknown
!             if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

         else
            MatDim = NLS%nbUnknown
            if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
         endif
         
! IL FAUT MALHEUREUSEMENT ASSEMBLER 2 FOIS...         
         call NLSAssembly(NLS, err)         
     
! RENUMEROTATION
         call cpu_time(time=ti)
         call ReduceBandwidth(NLS%AMat, NLS%ALGO, NLS%PERM, err)
         call cpu_time(time=tf)
         if(IOS_STATISTICS)then 
            call runtime('Reordonnement des indices', ti, tf)
         endif
         if(err /= 0) then 
            err = FAILURE()
            call WriteErrMessage(err,'NLSSolve')
            return
         endif

! DESALLOCATION
         call delMat(NLS%AMat, err)
         call delMat(NLS%PMat, err)
      endif

      cdum = 'DCRS'
      if(trim(NLS%solver)=='UMF') cdum = 'DCCS'
!       if(NLS%pkrylov) then
!          MatDim = NLS%nbUnknown - NLS%ProjDim
!          if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

!          MatDim = NLS%nbUnknown        
!          if(err==0) call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)

!       else
!          MatDim = NLS%nbUnknown        
!          if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
!       endif
      if(NLS%pkrylov) then
!         if(NLS%isDG)then
!           MatDim = NLS%nbUnknown - NLS%nbDGUnknown - NLS%ProjDim
!           if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

!           MatDim = NLS%nbUnknown - NLS%nbDGUnknown
!           if(err==0) call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)              
!         else
        MatDim = NLS%nbUnknown - NLS%ProjDim
        if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

        MatDim = NLS%nbUnknown
        if(err==0) call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
!         endif

!       elseif(NLS%isDG)then
! !             DGnbUnknown = getMeshVarNbDOF(NLS%MD, 'F', err)
!         MatDim = NLS%nbUnknown - NLS%nbDGUnknown
!         if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

      else
        MatDim = NLS%nbUnknown
        if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
      endif

! RESOLUTION
      if(NLS%timeStep == 0) then 
         call NLSWriteSolution(NLS, './sol/iter', err)

         NLS%timeStep = 1
         NLS%time     = getTime(NLS%TSD,err)
      else
         call NLSWriteSolution(NLS, './sol/iter_rst', err)
      endif

      if(NLS%unsteady) then
         call NLSSolveUnsteady(NLS, err)
         if(err /= OK()) return

      else
         write(IOS_STDOUT,*)

         call cpu_time(time=ti)
         call NLSNonLinearSolve(NLS, err)
         call cpu_time(time=tf)
         if(IOS_STATISTICS) 
     &   call runtime('Resolution  non-lineaire', ti, tf)

         if( err == CONVERGENCE .or. err == STATIONARY) then
            call NLSWriteSolution(NLS, './sol/iter', err)

         else
            call NLSWriteSolution(NLS, './sol/error', err)
            err = FAILURE()
            call WriteErrMessage(err,'NLSSolve')
            return
         endif

         write(IOS_STDOUT,*)
      endif 

      err = OK()
      return
      end subroutine NLSSolve;
!======================================================================!
!                                                                      !
!======================================================================!     
      integer function StatusOfConvergence
     &  (
     &   NLS, errReldU, dUNRMINF, ResNRM2, iterNb, maxIter
     &  )
      implicit none
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      double precision, intent(in)              :: errReldU
      double precision, intent(in)              :: dUNRMINF
      double precision, intent(in)              :: ResNRM2
      integer, intent(in)                       :: iterNb
      integer, intent(in)                       :: maxIter

! FONSTIONS
      logical                                   :: ISNAN

! VERIFICATION DE L'ETAT DE CONVERGENCE
!       if(NLS%isSL)then
!         if (errReldU <= NLS%duTol .and. iterNb <= maxIter)then
! !dUNRMINF <= 10.0d0*duTol .and. 
!           write(IOS_STDOUT,'(a)')
!      &   '============================================================='
!           write(IOS_STDOUT,'(a)') 
!      &   '               CONVERGENCE DES ITERATIONS :-)                '
!           write(IOS_STDOUT,'(a)')
!      &   '============================================================='

!          StatusOfConvergence = CONVERGENCE
!          return
!         endif 

!       else
        if (errReldU <= NLS%duTol .and. ResNRM2 <= NLS%resTol .and. 
     &      iterNb <= maxIter)then
!dUNRMINF <= 10.0d0*duTol .and. 
          write(IOS_STDOUT,'(a)')
     &   '============================================================='
          write(IOS_STDOUT,'(a)') 
     &   '               CONVERGENCE DES ITERATIONS :-)                '
          write(IOS_STDOUT,'(a)')
     &   '============================================================='

          StatusOfConvergence = CONVERGENCE
          return
        endif 
!       endif

      if( errReldU >= DIVTOL .or. ResNRM2 >= DIVTOL .or.
     &    ISNAN(errReldU) .or. ISNAN(ResNRM2)) then
         write(IOS_STDOUT,'(a)')
     &   '============================================================='
         write(IOS_STDOUT,'(a)') 
     &   '               DIVERGENCE DES ITERATIONS :-(                 '
         write(IOS_STDOUT,'(a)')
     &   '============================================================='

         StatusOfConvergence = DIVERGENCE
         return
      endif 


      StatusOfConvergence = GOON
      return 
      end function StatusOfConvergence
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSNonLinearSolve(NLS, err)
      implicit none 
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: iterNb
      integer                                   :: SOC 

      double precision                          :: SNRM2
      double precision                          :: dSNRM2
      double precision                          :: dUNRMINF 
      double precision                          :: errRel
      double precision                          :: ResNRM2
      double precision                          :: Res0NRM2
      double precision                          :: resRel
      double precision                          :: ti
      double precision                          :: tf

      integer                                   :: m
      integer                                   :: RESTART
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      character(len=16)                         :: filename ! Debug
      integer                                   :: a
! FONCTION(S)
      double precision                          :: DNRM2
      external                                  :: DNRM2

! INITIALISATION
1000  format
     &  (
     &  'iter     ||duk||      ||duk||/||uk||  ||RHS||      ||duk||inf'
     &  )
1001  format(i0,t8,e12.4,1x,e12.4,4x,e12.4,1x,e12.4)

      from    = 'NLSNonLinearSolve'
      message = ''

!======================================================================!
!                          INITIALISATION                              !
!======================================================================!
      write(IOS_STDOUT,'(a)') 'Initialisation'
      write(IOS_STDOUT,'(a)') '--------------'

      iterNb      = 0
      NLS%buildMat = .true.

      if(NLS%maxPicard > 0) then 
         NLS%diff = .false.
      else
         NLS%diff = .true.
      endif

! ASSEMBLAGE INITIAL
      call cpu_time(time=ti)
      NLS%dSOL = 0.0d0
      call NLSAssembly(NLS, err)
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, from, 'Assemblage')
         return
      endif

!       call WriteMat(NLS%AMat,'AMAT')
      call cpu_time(time=tf)
      if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)

! CALCUL DES ERREURS ABSOLUES ET RELATIVE INITIALES
      dSNRM2   = 0.0d0
      dUNRMINF = 0.0d0
      ResNRM2  = DNRM2(NLS%nbUnknown, NLS%RHS, 1)
      if(NLS%isDG)then
!         ResNRM2 = DNRM2
!      &           ((NLS%nbUnknown-NLS%nbDGUnknown), NLS%RHS, 1)
        ResNRM2 = sqrt(NLS%DGResNRM2**2.0d0+ResNRM2**2.0d0)
!               if(ResNRMINF<NLS%DGResNRMINF) ResNRMINF = NLS%DGResNRMINF
        NLS%DGResNRM2   = 0.0d0
        dSNRM2   = sqrt(NLS%DGdSNRM2**2.0d0+dSNRM2**2.0d0)
        if(dUNRMINF<NLS%DGdUNRMINF) dUNRMINF = NLS%DGdUNRMINF
!       else
!         ResNRM2  = DNRM2(NLS%nbUnknown, NLS%RHS, 1)
      endif

      Res0NRM2 = ResNRM2
      SNRM2    = DNRM2(NLS%nbUnknown, NLS%SOL(1)%DP, 1)

      resRel = ResNRM2
      if(Res0NRM2 > 1.0d-12) resRel = resRel/Res0NRM2

      errRel = dSNRM2
      if(SNRM2 > NLS%duTol) errRel = dSNRM2/SNRM2


! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
      write(IOS_STDOUT,1000)
      write(IOS_STDOUT,1001) iterNb, dSNRM2, errRel, ResNRM2, dUNRMINF

      SOC = StatusOfConvergence
     &  (
     &   NLS, errRel, dUNRMINF, ResNRM2, iterNb, 
     &   NLS%maxPicard + NLS%maxNewton
     &  )

      if(SOC == CONVERGENCE)then
         err = STATIONARY
         return
      elseif(SOC /= GOON) then
         err = DIVERGENCE
         return
      endif
!       stop ! debug
!       NLS%maxPicard = 0 ! debug
!======================================================================!
!                          BOUCLE DE PICARD                            !
!======================================================================!
      if(NLS%maxPicard > 0) then
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'Iterations de Picard'
         write(IOS_STDOUT,'(a)') '--------------------'
         write(IOS_STDOUT,1000)

         do while(SOC == GOON .and. iterNb < NLS%maxPicard)
! RESOLUTION DU SYSTEME GLOBAL
            call cpu_time(time=ti)
            
            NLS%dSOL = 0.0d0
            call LinSolve
     &      (
     &      NLS%AMat, NLS%PMat, NLS%dSOL, NLS%RHS, NLS%aTol,
     &      NLS%maxTol, NLS%LPrecond, NLS%LPType, NLS%RPrecond, 
     &      NLS%RPType, NLS%Maxfil, NLS%solver, NLS%pkrylov, 
     &      NLS%krylov, err
     &      )
!             filename = 'RHS'
!             open(unit=IOS_VAR, file=trim(filename), action='write')
!             do a = 1, size(NLS%RHS) ! Debug
!               write(IOS_VAR,'(E23.16)') NLS%RHS(a)
!             end do 

!             close(IOS_VAR) ! debug

!             NLS%RHS = 0.0d0!debug
!             call WriteMat(NLS%Amat,'A1') !debug
!             call WriteVect(NLS%RHS,'b1')
!             call WriteMat(NLS%PMat,'P1')
!             stop ! debug
!             if(NLS%isDG)then
!               NLS%dSOLUTP = 0.0d0
!               call LinSolve
!      &        (
!      &        NLS%AMat, NLS%PMat, NLS%dSOLUTP, NLS%RHS, NLS%aTol,
!      &        NLS%maxTol, NLS%LPrecond, NLS%LPType, NLS%RPrecond, 
!      &        NLS%RPType, NLS%Maxfil, NLS%solver, NLS%pkrylov, 
!      &        NLS%krylov, err
!      &        )
! !           CONCATENATION
!               call NSEdSOLUpdate(NLS%NSE,NLS%dSOL,NLS%dSOLUTP,err) 
!             else
!               NLS%dSOL = 0.0d0
!               call LinSolve
!      &        (
!      &        NLS%AMat, NLS%PMat, NLS%dSOL, NLS%RHS, NLS%aTol,
!      &        NLS%maxTol, NLS%LPrecond, NLS%LPType, NLS%RPrecond, 
!      &        NLS%RPType, NLS%Maxfil, NLS%solver, NLS%pkrylov, 
!      &        NLS%krylov, err
!      &        )
!             endif

            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'linsolve')
               return
            endif

            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Resolution lineaire', ti, tf)

! MISE-A-JOUR DE LA SOLUTION
            call NLSSolutionUpdate(NLS,err)

! A LA DERNIERE ITERATION PREPARE LA BOUCLE DE NEWTON SI NECESSAIRE
            if(iterNb == NLS%maxPicard -1 .and. NLS%maxNewton > 0) then 
               NLS%diff = .true.
            endif 

! ASSEMBLAGE
            call cpu_time(time=ti)
            call NLSAssembly(NLS, err)
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'Assemblage')
               return
            endif
            call cpu_time(time=tf)
            if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)

! CALCUL DES ERREURS ABSOLUES ET RELATIVE
            dSNRM2   = DNRM2(NLS%nbDOF, NLS%dSOL, 1)
            dUNRMINF = DNRMINF(NLS%nbDOF, NLS%dSOL)
            SNRM2    = DNRM2(NLS%nbUnknown, NLS%SOL(1)%DP, 1)
            ResNRM2  = DNRM2(NLS%nbUnknown, NLS%RHS, 1)
            if(NLS%isDG)then
!               ResNRM2 = DNRM2
!      &                 ((NLS%nbUnknown-NLS%nbDGUnknown), NLS%RHS, 1)
              ResNRM2 = sqrt(NLS%DGResNRM2**2.0d0+ResNRM2**2.0d0)
              dSNRM2   = sqrt(NLS%DGdSNRM2**2.0d0+dSNRM2**2.0d0)
              if(dUNRMINF<NLS%DGdUNRMINF) dUNRMINF = NLS%DGdUNRMINF
!               if(ResNRMINF<NLS%DGResNRMINF) ResNRMINF = NLS%DGResNRMINF
              NLS%DGResNRM2   = 0.0d0
!               NLS%DGResNRMINF = 0.0d0
              NLS%DGdSNRM2    = 0.0d0
              NLS%DGdUNRMINF  = 0.0d0

            else
              ResNRM2  = DNRM2(NLS%nbUnknown, NLS%RHS, 1)
            endif
!             ResNRM2  = DNRM2(NLS%nbUnknown, NLS%RHS, 1)

            resRel = ResNRM2
            if(Res0NRM2 > 1.0d-12) resRel = resRel/Res0NRM2

            errRel = dSNRM2
            if(SNRM2 > NLS%duTol) errRel = dSNRM2/SNRM2
            
            iterNb = iterNb + 1

! ECRITURE DES ERREURS ABSOLUES ET DE L'ERREUR RELATIVE
            write(IOS_STDOUT,1001) 
     &      iterNb, dSNRM2, errRel, ResNRM2, dUNRMINF

! VERIFICATION DE L'ETAT DE CONVERGENCE
            SOC = StatusOfConvergence
     &      (
     &      NLS, errRel, dUNRMINF, ResNRM2, iterNb, NLS%maxPicard
     &      )
         enddo

         if(SOC == CONVERGENCE)then
            err = CONVERGENCE
            return
         elseif(SOC /= GOON) then
            err = DIVERGENCE
            return
         endif
      endif

!       NLS%maxNewton = 0 ! debug
!======================================================================!
!                          BOUCLE DE NEWTON                            !
!======================================================================!
      if(NLS%maxNewton > 0) then 
         iterNb     = 0
         NLS%diff    = .true.
         NLS%buildMat= .true.

         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'Iterations de Newton'
         write(IOS_STDOUT,'(a)') '--------------------'
         write(IOS_STDOUT,1000)

         do while(SOC == GOON .and. iterNb < NLS%maxNewton)
! RESOLUTION DU SYSTEME GLOBAL
            call cpu_time(time=ti)
            
!             if(NLS%isDG)then
!               NLS%dSOLUTP = 0.0d0
!               call LinSolve
!      &        (
!      &        NLS%AMat, NLS%PMat, NLS%dSOLUTP, NLS%RHS, NLS%aTol,
!      &        NLS%maxTol, NLS%LPrecond, NLS%LPType, NLS%RPrecond, 
!      &        NLS%RPType, NLS%Maxfil, NLS%solver, NLS%pkrylov, 
!      &        NLS%krylov, err
!      &        )
! !           CONCATENATION
!               call NSEdSOLUpdate(NLS%NSE,NLS%dSOL,NLS%dSOLUTP,err) 
!             else
              NLS%dSOL = 0.0d0
              call LinSolve
     &        (
     &        NLS%AMat, NLS%PMat, NLS%dSOL, NLS%RHS, NLS%aTol,
     &        NLS%maxTol, NLS%LPrecond, NLS%LPType, NLS%RPrecond, 
     &        NLS%RPType, NLS%Maxfil, NLS%solver, NLS%pkrylov, 
     &        NLS%krylov, err
     &        )
!             endif
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'linsolve')
               return
            endif

            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Resolution lineaire', ti, tf)

! MISE-A-JOUR DE LA SOLUTION
            call NLSSolutionUpdate(NLS,err)

! ASSEMBLAGE DU SYSTEME GLOBALE POUR UK
            call cpu_time(time=ti)
            call NLSAssembly(NLS, err)
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'Assemblage')
               return
            endif
            call cpu_time(time=tf)
            if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)
            
! CALCUL DES ERREURS ABSOLUES ET RELATIVE
            dSNRM2   = DNRM2(NLS%nbDOF, NLS%dSOL, 1)
            dUNRMINF = DNRMINF(NLS%nbDOF, NLS%dSOL)
            SNRM2    = DNRM2(NLS%nbUnknown, NLS%SOL(1)%DP, 1)
            ResNRM2  = DNRM2(NLS%nbUnknown, NLS%RHS, 1)
            if(NLS%isDG)then
!               ResNRM2 = DNRM2
!      &                 ((NLS%nbUnknown-NLS%nbDGUnknown), NLS%RHS, 1)
              ResNRM2 = sqrt(NLS%DGResNRM2**2.0d0+ResNRM2**2.0d0)
              dSNRM2   = sqrt(NLS%DGdSNRM2**2.0d0+dSNRM2**2.0d0)
              if(dUNRMINF<NLS%DGdUNRMINF) dUNRMINF = NLS%DGdUNRMINF
!               if(ResNRMINF<NLS%DGResNRMINF) ResNRMINF = NLS%DGResNRMINF
              NLS%DGResNRM2   = 0.0d0
!               NLS%DGResNRMINF = 0.0d0
              NLS%DGdSNRM2    = 0.0d0
              NLS%DGdUNRMINF  = 0.0d0
!             else
!               ResNRM2  = DNRM2(NLS%nbUnknown, NLS%RHS, 1)
            endif

            resRel = ResNRM2
            if(Res0NRM2 > 1.0d-12) resRel = resRel/Res0NRM2

            errRel = dSNRM2
            if(SNRM2 > NLS%duTol) errRel = dSNRM2/SNRM2
            
            iterNb = iterNb + 1

! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
            write(IOS_STDOUT,1001) 
     &      iterNb, dSNRM2, errRel, ResNRM2, dUNRMINF
            SOC = StatusOfConvergence
     &      (
     &       NLS, errRel, dUNRMINF,  ResNRM2, iterNb, NLS%maxNewton
     &      )
         enddo

         if(SOC == CONVERGENCE)then
            err = CONVERGENCE
            return
         elseif(SOC /= GOON) then
            err = DIVERGENCE
            return
         endif
      endif

      write(IOS_STDOUT,'(a)')
     &   '============================================================='
      write(IOS_STDOUT,'(a)') 
     &   "               MAXIMUM D'ITERATIONS ATTEINT :-O              "
      write(IOS_STDOUT,'(a)')
     &   '============================================================='

      err = DIVERGENCE
      return
      end subroutine NLSNonLinearSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolveUnsteady(NLS, err)
      implicit none 
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err

! VARIABLES
      double precision                          :: ti, tf
      double precision                          :: dt
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
      DOUBLE PRECISION, DIMENSION(6)            :: XI,YI,W
      INTEGER                                   :: I, J, N
      double precision                          :: en
      double precision                          :: yn
      double precision                          :: time
      
 ! FONCTION(S)
      double precision, external                :: DDOT
      double precision, external                :: DNRM2     

      from = 'NLSNLSSolveUnsteady'
      message = ''
      
! INITIALISATION
      if(.not. NLS%RESTART) call NLSTimeStepInitialize(NLS, err)
      time = getTime(NLS%TSD, err)
      

! BOUCLE TRANSITOIRE
      do while (err == OK() .and. 
     &          NLS%timeStep <= NLS%maxTimeStep .and. 
     &          time <=  NLS%EndTime + 1.0d-4*getTimeStep(NLS%TSD, err))
         if(.not. NLS%RESTART)then


            write(IOS_STDOUT,*)
            write(IOS_STDOUT,*)
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
            write(IOS_STDOUT,'(a,i0)')
     &      'PAS DE TEMPS :  ', NLS%timeStep
            write(IOS_STDOUT,'(a,e11.4)')
     &      'TEMPS        : ', time
            write(IOS_STDOUT,'(a)') 
     &   '============================================================='
! RESOLUTION 
            call cpu_time(time=ti)
            call NLSNonLinearSolve(NLS, err)
            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Resolution  non-lineaire', ti, tf)      
     
         else
            err = CONVERGENCE
         endif
         
         if(err == CONVERGENCE) then
! TEMPORAIRE 
! CALCUL DU DEPLAMXEENT DE F
            if(.not. NLS%RESTART)then
! ECRITURE DE LA SOLUTION
               call NLSWriteSolution(NLS, './sol/iter', err)
            else
               NLS%RESTART = .false.
            endif
               
! APPEL DE LA MISE A JOUR 
            call NLSTimeStepUpdate(NLS, err)

! INCREMENTATION DU PAS DE TEMPS
            NLS%timeStep = NLS%timeStep + 1
            time         = getTime(NLS%TSD, err)

            err = OK()

! SI ON A ATTEINT L'ETAT STATIONNAIRE
         elseif(err == STATIONARY)then
            if(NLS%timeStep > 1)then 
               write(IOS_STDOUT,'(a)')
     &         "Etat stationnaire atteint, fin des iterations."
            endif

            call NLSWriteSolution(NLS, './sol/iter', err)
            err = OK()
            return

         else
! ECRITURE DE LA SOLUTION ERRONEE
            call NLSWriteSolution(NLS, './sol/error', err)
            
            err = FAILURE()
            call WriteErrMessage(err,'NLSSolveUnsteady')
            return
         endif 
      enddo

      return
      end subroutine NLSSolveUnsteady
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolutionInitialize(NLS,err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 

! VARIABLES
      integer                                   :: i
      double precision                          :: dt
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSSolutionInitialize'
      message = ''
      
! AIGUILLAGE 
      dt = getTimeStep(NLS%TSD,err)
      select case(trim(NLS%equation))
      case('NSE')
         call NSESolutionInitialize
     &   (
     &   NLS%NSE, NLS%maxTimeStep, NLS%timeStep, NLS%t, dt, NLS%SOL, 
     &   NLS%RESTART, err
     &   )
     
         if(NLS%RESTART)then 
            call setTimeStep(NLS%TSD, dt, err)
         endif 
         if(err /= 0) return
         
      case('MXE')
         call MXESolutionInitialize
     &   (
     &   NLS%MXE, NLS%maxTimeStep, NLS%timeStep, NLS%t, dt, NLS%SOL, 
     &   NLS%RESTART, err
     &   )
     
         if(NLS%RESTART)then 
            call setTimeStep(NLS%TSD, dt, err)
         endif 
         if(err /= 0) return
         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de solution initiale inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
      
      call TimeSchemeSetup(NLS%TSD,NLS%SOL,NLS%t,err)
      NLS%time = getTime(NLS%TSD,err)
               
      err = OK()
      return
      end subroutine NLSSolutionInitialize     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolutionUpdate(NLS,err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSSolutionUpdate'
      message = ''
      
! AJOUT DE LA CORRECTION 
      call DAPERMXPY(NLS%nbUnknown,1.d0,NLS%PERM,NLS%dSOL,NLS%SOL(1)%DP)
      
! AIGUILLAGE 
      select case(trim(NLS%equation))
       case('NSE')
         call NSESolutionUpdate(NLS%NSE, NLS%SOL(1)%DP, err)
         if(err /= 0) return
      
      case('MXE')
         call MXESolutionUpdate(NLS%MXE, NLS%SOL(1)%DP, err)
         if(err /= 0) return
         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de solution initiale inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
         
      err = OK()
      return
      end subroutine NLSSolutionUpdate      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSTimeStepInitialize(NLS,err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSTimeStepInitialize'
      message = ''
         
! AIGUILLAGE 
      select case(trim(NLS%equation))
      case('NSE')
         call NSETimeStepInitialize
     &   (
     &   NLS%NSE, NLS%SOL, NLS%dSOLdt, NLS%SOLdt, err
     &   )
         if(err /= 0) return
         
      case('MXE')
         call MXETimeStepInitialize
     &   (
     &   NLS%MXE, NLS%SOL, NLS%dSOLdt, NLS%SOLdt, err
     &   )
         if(err /= 0) return
         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de mise a jours inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
         
      err = OK()
      return
      end subroutine NLSTimeStepInitialize       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSTimeStepUpdate(NLS,err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=8)                          :: cdum
      integer                                   :: MatDim  
      logical                                   :: reallocMat
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSTimeStepUpdate'
      message = ''

! MISES A JOUR DES SOLUTIONS
! INITIALISATION DE SOL 
      call TimeSchemeUpdate(NLS%TSD, NLS%SOL(1)%DP, NLS%time, err)
      NLS%time = getTime(NLS%TSD,err)
!       WRITE(*,'(a,e13.6)') "t        = ", NLS%time
          
! AIGUILLAGE 
      select case(trim(NLS%equation))
      case('NSE')
         call NSETimeStepUpdate
     &   (
     &   NLS%NSE, NLS%time, NLS%SOL, NLS%dSOLdt, reallocMat, err
     &   )

! REALLOCATION DES MATRICES SI NECESSAIRES
         if(reallocMat)then 
            cdum = 'DCRS'
            if(trim(NLS%solver)=='UMF') cdum = 'DCCS'
!             if(NLS%pkrylov) then
!                call delMat(NLS%AMat,err)
            
!                MatDim = NLS%nbUnknown - NLS%ProjDim
!                if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

!                MatDim = NLS%nbUnknown
!                if(NLS%pkrylov)then
!                   call delMat(NLS%PMat,err)
!                   if(err==0) 
!      &            call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
!                endif

!             else
!                MatDim = NLS%nbUnknown
!                call delMat(NLS%AMat,err)
!                if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
!             endif  
              call delMat(NLS%AMat,err)
              if(NLS%pkrylov) then
                call delMat(NLS%PMat,err)
!                 if(NLS%isDG)then
!                   MatDim = NLS%nbUnknown - NLS%nbDGUnknown - NLS%ProjDim
!                   if(err==0) call 
!      &                         newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

!                   MatDim = NLS%nbUnknown - NLS%nbDGUnknown
!                   if(err==0) call 
!      &                         newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)              
!                 else
                  MatDim = NLS%nbUnknown - NLS%ProjDim
                  if(err==0) call 
     &                         newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

                  MatDim = NLS%nbUnknown
                  if(err==0) call 
     &                         newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
!                 endif

!               elseif(NLS%isDG)then
!     !             DGnbUnknown = getMeshVarNbDOF(NLS%MD, 'F', err)
!                 MatDim = NLS%nbUnknown - NLS%nbDGUnknown
!                 if(err==0) call 
!      &                         newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

              else
                MatDim = NLS%nbUnknown
                if(err==0) call 
     &                         newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
              endif      
         endif 
         if(err /= 0) return
         
      case('MXE')
         call MXETimeStepUpdate
     &   (
     &   NLS%MXE, NLS%time, NLS%SOL, NLS%dSOLdt, reallocMat, err
     &   )

! REALLOCATION DES MATRICES SI NECESSAIRES
         if(reallocMat)then 
            cdum = 'DCRS'
            if(trim(NLS%solver)=='UMF') cdum = 'DCCS'
            if(NLS%pkrylov) then
               call delMat(NLS%AMat,err)
            
               MatDim = NLS%nbUnknown - NLS%ProjDim
               if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

               MatDim = NLS%nbUnknown
               if(NLS%pkrylov)then
                  call delMat(NLS%PMat,err)
                  if(err==0) 
     &            call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
               endif

            else
               MatDim = NLS%nbUnknown
               call delMat(NLS%AMat,err)
               if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
            endif        
         endif 
         if(err /= 0) return
         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de mise a jours inexistante'
         call WriteErrMessage(err, from, message)
         return         
      end select
         
      err = OK()
      return
      end subroutine NLSTimeStepUpdate         
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NLSWriteSolution(NLS, filename, err)
      implicit none 
! ARGUMENTS
      type(NLSData)                             :: NLS
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from    = 'NLSWriteSolution'
      message = ''

! AIGUILLAGE 
      select case(trim(NLS%equation))
      case('NSE')
         call NSEWriteSolution
     &   (
     &   NLS%NSE, NLS%TSD, trim(filename), NLS%maxTimeStep, 
     &   NLS%timeStep, NLS%time, NLS%SOL(1)%DP, err
     &   )
         if(err /= 0) return
         
      case('MXE')
         call MXEWriteSolution
     &   (
     &   NLS%MXE, NLS%TSD, trim(filename), NLS%maxTimeStep, 
     &   NLS%timeStep, NLS%time, NLS%SOL(1)%DP, err
     &   )
         if(err /= 0) return
         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de mise a jours inexistante'
         call WriteErrMessage(err, from, message)
         return         
      end select
         
      err = OK()
      return 
      end subroutine NLSWriteSolution
!======================================================================!
!                                                                      !
!======================================================================!            
      end module NonLinSolverMod   
     