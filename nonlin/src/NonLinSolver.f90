      module FEMSolverMod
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
      use MX3DResiduMod
      use MX3DDataIOMod

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! CONSTANTES/VARIABLES                                                 !
!======================================================================!
      double precision, parameter, private      :: DIVTOL       = 1.0d20
      integer, parameter, private               :: CONVERGENCE  = 100
      integer, parameter, private               :: DIVERGENCE   = 101
      integer, parameter, private               :: GOON         = 102
      integer, parameter, private               :: STATIONARY   = 103

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!   
      type :: FEMData
      private   
! VERSION DU SOLVEUR ELEMENTS FINIS
      character(len=8)                          :: version     = ''
      
! PROBLEME DE DYNAMIQUE DES FLUIDES  
      type(MXEData), pointer                    :: MXE         => NULL()
      type(ElementData), pointer                :: ED          => NULL()
      type(MeshData), pointer                   :: MD          => NULL()
      type(QuadratureData), pointer             :: QD          => NULL()
      type(MXPhysicsData), pointer              :: PD          => NULL()
      type(TimeSchemeData), pointer             :: TSD         => NULL()
      
! REDEMARRAGE 
      logical                                   :: RESTART      =.false.

! DONNEES DU PROBLEME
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

! NON-LINEAIRE
      integer                                   :: maxPicard = 0
      integer                                   :: maxNewton = 0
      double precision                          :: duTol     = 0.0d0
      double precision                          :: resTol    = 0.0d0    
      
! SYSTEME GLOBAL
      integer                                   :: nbUnknown   = 0
      type(Matrix)                              :: AMat
      type(Matrix)                              :: PMat
      
      integer                                   :: nbDOF       = 0
      double precision, dimension(:), pointer   :: SOL         => NULL()
      double precision, dimension(:), pointer   :: SOLi        => NULL()
      double precision, dimension(:), pointer   :: SOLii       => NULL()
      double precision, dimension(:), pointer   :: dSOL        => NULL()
      double precision, dimension(:), pointer   :: SOLp        => NULL()
      double precision, dimension(:), pointer   :: RHS         => NULL()
      double precision,dimension(:),pointer     :: Dn          => NULL()

! REORDONNEMENT DES INDICES
      logical                                   :: reordering   =.false. 
      integer, dimension(:), pointer            :: PERM        => NULL()
      character(len=8)                          :: ALGO         = ''

! DONNEES POUR L'INTEGRATION TEMPORELLE
      double precision                          :: time         = 0.0d0
      
! GESTION DE L'INITIALISATION
      logical                                   :: INITIALIZED  =.false.
      
      end type FEMData

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
      private                                   :: FEMAssembly
      private                                   :: StatusOfConvergence
      private                                   :: FEMNonLinearSolve
      private                                   :: FEMSolveUnsteady
      private                                   :: FEMSolutionInitialize
      private                                   :: FEMSolutionUpdate
      private                                   :: FEMTimeStepInitialize
      private                                   :: FEMTimeStepUpdate
      private                                   :: FEMWriteSolution

      contains
      
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!


!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine FEMInitialize(FEM, err)
      implicit none 
! ARGUMENTS
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err
      
! VARIABLES
      character(len=8)                          :: elType
      character(len=32)                         :: problem
      logical                                   :: unsteady
      character(len=8)                          :: muType
      double precision                          :: mu
      character(len=8)                          :: rhoType
      double precision                          :: rho
      character(len=8)                          :: epsType
      double precision                          :: eps
      logical                                   :: mixed
      logical                                   :: regularized
      logical                                   :: thermic
      logical                                   :: multiPhase
      logical                                   :: DG
      double precision                          :: rparam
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
      double precision                          :: dt0
      double precision                          :: dt1
      double precision                          :: dtTol
      integer                                   :: maxTimeStep
      character(len=8)                          :: TimeScheme
      integer                                   :: ProjDim
      character(len=8)                          :: cdum
      integer                                   :: i
      double precision                          :: ti, tf
      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      
      from = 'FEMInitialize'
      
! VERIFICATION 
      if(FEM%INITIALIZED)then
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
      
! ACQUISITION DES DONNEES DU PROBLEME A RESOUDRE
!       call ReadDataFile
!      &  (
!      &  elType, problem, thermic, unsteady, multiPhase, 
!      &  LEVEL, eps, FDIFFTOL, epsP, epsL, Gravity, Centrifugal,
!      &  Coriolis, SurfTens, ViscDiss, gamma, RecType, viscType, mu, eta,
!      &  CYm, lambda, CYn, LES, EddyType, Cs, delta, Prt, rho, Cv, Ck,
!      &  AdimCoeff, Ustabilize, UstabType, Tstabilize, TstabType, 
!      &  Fstabilize, FstabType, Pstabilize, PstabType, krylov, pkrylov, 
!      &  uzawa, Ruzawa, solver, LPrecond, LPType, RPrecond, RPType, 
!      &  Reordering, Maxfil, atol, rtol, maxTol, maxPicard, maxNewton, 
!      &  duTol, resTol, du, precdeg, NSTIMESCHEME, TRTIMESCHEME, dt0, 
!      &  dt1, dtTol, maxTimeStep, OptVar, err
!      &  )

!       elType         = 'P1BP1'
!       problem        = 'NODAL_EDDY_CURRENT'
      elType         = 'N1P1'
      problem        = 'VECT_EDDY_CURRENT'
      unsteady       = .TRUE.
      muType         = 'CONSTANT'
      mu             = 1.0D0
      rhoType        = 'CONSTANT'
      rho            = 1.0D0
      epsType        = 'CONSTANT'
      eps            = 1.0D0
      mixed          = .FALSE.
      regularized    = .FALSE.
      thermic        = .FALSE.
      multiphase     = .FALSE.
      DG             = .FALSE.
      rparam         = 1.0D-6
      solver         = 'PMINRES'
      krylov         = .FALSE.
      pkrylov        = .TRUE.
      LPrecond       = .FALSE.
      LPType         = 'ILUO'
      RPrecond       = .FALSE.
      RPType         = 'ILUO'
      Reordering     = .FALSE.
      Maxfil         = 5
      atol           = 1.0D-7
      rtol           = 1.0D-6
      maxTol         = 1.0D-8
      maxPicard      = 20 
      maxNewton      = 10
      duTol          = 1.0D-5
      resTol         = 1.0D-5
      du             = 1.0D-6
      precdeg        = 4
      dt0            = 0.1D10
      dt1            = 0.1D10
      dtTol          = 0.1D0
      maxTimeStep    = 5
      TimeScheme     = 'EULER'
      ProjDim        = 0

!      
!       if(err /= 0)then 
!          err = FAILURE()
!          message = 'Erreur de lecture du fichier *.data.'
!          call WriteErrMessage(err, from, message)
!          return
!       endif           
      
! ALLOCATION ET INITIALISATION DES MODULES
      write(IOS_STDOUT,'(a)') 
     &   "| Initialisation des modules internes                       |"
           
! MODULE DE LA PHYSIQUE
      write(IOS_STDOUT,'(a)') 
     &   "|    - Proprietes physiques                                 |"
     
      allocate(FEM%PD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
     
      call MXPhysicsInitialize
     &  (
     &  FEM%PD, muType, mu, rhoType, rho, epsType, eps, err
     &  )
      if(err /= 0) stop   
      
 
! MODULE D'INTEGRATION EN TEMPS
      write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en temps                                 |"
     
      allocate(FEM%TSD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
     
      call TimeSchemeInitialize(FEM%TSD, dt0, dt1, dtTol, err)
      if(err /= 0) stop      
 
! ACQUISITION DE DONNEES PROVENANT DE DIFFERENTS MODULES
! MODULE DE QUADRATURE
      write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en espace                                |"
     
      allocate(FEM%QD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      call QuadratureInitialize(FEM%QD, precdeg, err)
      if(err /= 0) stop 
      
! MODULE ELEMENT 
      write(IOS_STDOUT,'(a)') 
     &   "|    - Element de reference                                 |"
      allocate(FEM%ED, stat=err)
      
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      call ElementInitialize
     & (
     & FEM%ED, elType, problem, mixed, thermic, multiphase, DG, err
     & )
      if(err /= 0) stop
      
! MODULE DE MAILLAGE
      write(IOS_STDOUT,'(a)') 
     &   "|    - Maillage                                             |"
     
      allocate(FEM%MD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      call meshInitialize(FEM%MD, FEM%ED, FEM%QD, err)
      if(err /= 0) stop
          
! YANN MEING, C'EST ICI QUE CA COMMENCE...
      FEM%version = 'MXE'

! MODULE DE LA DYNAMIQUE DES FLUIDES    
      write(IOS_STDOUT,'(a)') 
     &   "|    - Dynamique des fluides                                |" 
      
      allocate(FEM%MXE, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif


      call MXEInitialize
     &  (
     &  FEM%MXE, FEM%MD, FEM%ED, FEM%PD, FEM%TSD, FEM%QD, 
     &  problem, du, precdeg, unsteady, mixed, regularized, rparam, 
     &  TimeScheme, ProjDim, err
     &  )
      if(err /= 0) stop
       
! COPIE DES DONNES 
!       FEM%elType         = elType
!       FEM%problem        = problem
      FEM%unsteady       = unsteady
!       FEM%muType         = muType
!       FEM%mu             = mu
!       FEM%rhoType        = rhoType
!       FEM%rho            = rho
!       FEM%epsType        = epsType
!       FEM%eps            = eps
!       FEM%mixed          = mixed
!       FEM%regularized    = regularized
      FEM%solver         = solver
      FEM%krylov         = krylov
      FEM%pkrylov        = pkrylov
      FEM%LPrecond       = LPrecond
      FEM%LPType         = LPType
      FEM%RPrecond       = RPrecond
      FEM%RPType         = RPType
      FEM%Reordering     = Reordering
      FEM%Maxfil         = Maxfil
      FEM%atol           = atol
      FEM%rtol           = rtol
      FEM%maxTol         = maxTol
      FEM%maxPicard      = maxPicard
      FEM%maxNewton      = maxNewton
      FEM%duTol          = duTol
      FEM%resTol         = resTol
!       FEM%du             = du
!       FEM%precdeg        = precdeg
!       FEM%dt0            = dt0
!       FEM%dt1            = dt1
!       FEM%dtTol          = dtTol
      FEM%maxTimeStep    = maxTimeStep
!       FEM%TimeScheme     = TimeScheme
      FEM%ProjDim        = 0
      FEM%time           = 0.0d0
      
! CORRECTION 
      if(FEM%pkrylov) FEM%ProjDim = ProjDim

! ALLOCATION DES COMPOSANTES DU SYSTEME LINEAIRE GLOBAL    
      FEM%nbDOF     = getMeshNbDOF(FEM%MD, err)
      FEM%nbUnknown = getMeshVarNbUnknown(FEM%MD,'', err)

! ON EN ALLOUE UN PEU PLUS QUE NECESSAIRE, MAIS CA SIMPLIFIE LA GESTION.
      if(err == 0) allocate(FEM%SOL(FEM%nbDOF), stat=err)
      if(err == 0) allocate(FEM%SOLi(FEM%nbDOF), stat=err)
      if(err == 0) allocate(FEM%SOLii(FEM%nbDOF), stat=err)
      if(err == 0) allocate(FEM%dSOL(FEM%nbDOF), stat=err)
      if(err == 0) allocate(FEM%SOLp(FEM%nbDOF), stat=err)
      if(err == 0) allocate(FEM%Dn(FEM%nbDOF), stat=err)     
      if(err == 0) allocate(FEM%RHS(FEM%nbUnknown), stat=err)
      if(err == 0) allocate(FEM%PERM(FEM%nbUnknown), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! REDUCTION DE LA LARGEUR DE BANDE 
      do i = 1, FEM%nbUnknown 
         FEM%PERM(i)  = i
      enddo  


      FEM%INITIALIZED  =.true.  
      
! ECRITUDE DE LA PARTIE STATIQUE DE LA SORTIE GENERIQUE DE DARYL   
      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture de la table des coordonnees                 |'
      call WriteCoord(FEM%MD,'iter',err)

      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture de la table de connectivite                 |'      
      call WriteConnect(FEM%MD,'iter',err)
 
      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture des variables                               |'
      call WriteVariable(FEM%MD,'iter',err)        
      
      write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture du fichier Daryl.log                        |'    
! ECRIRE LES DONNEES ET LES STATS DANS LE FICHIER DARYL.LOG
!       call WriteDataLog
!      &  (
!      &  FEM%MD, elType, problem, thermic, unsteady, multiPhase, 
!      &  LEVEL, eps, FDIFFTOL, epsP, epsL, Gravity, Centrifugal,
!      &  Coriolis, SurfTens, ViscDiss, gamma, RecType, viscType, mu, eta,
!      &  CYm, lambda, CYn, LES, EddyType, Cs, delta, Prt, rho, Cv, Ck,
!      &  AdimCoeff, Ustabilize, UstabType, Tstabilize, TstabType, 
!      &  Fstabilize, FstabType, Pstabilize, PstabType, krylov, pkrylov, 
!      &  uzawa, Ruzawa, solver, LPrecond, LPType, RPrecond, RPType, 
!      &  Reordering, Maxfil, atol, rtol, maxTol, maxPicard, maxNewton, 
!      &  duTol, resTol, du, precdeg, NStimeScheme, TRtimeScheme, dt0, 
!      &  dt1, dtTol, maxTimeStep, OptVar, err
!      &  )
     
      write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
      write(IOS_STDOUT,'(a)') 
     &   '|___________________________________________________________|'
     
      err = OK()
      return
      end subroutine FEMInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isFEMInitialized(FEM)
      implicit none 
! ARGUMENT
      type(FEMData), intent(in)                 :: FEM
      
      isFEMInitialized = FEM%INITIALIZED
      return 
      end function isFEMInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FEMFinalize(FEM, err)
! ARGUMENTS
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err 
      
! VARIABLES 
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION 
      from    = 'FEMFinalize'
      message = ''
      
! APPEL DES DESTRUCTEURS DES MODULES
      call MXEFinalize(FEM%MXE,err)
      call QuadratureFinalize(FEM%QD,err)
      call TimeSchemeFinalize(FEM%TSD,err)
      call MXPhysicsFinalize(FEM%PD,err)
      call MeshFinalize(FEM%MD,err)
      call ElementFinalize(FEM%ED,err)

! DESALLOCATION LOCALE
      deallocate(FEM%MXE)
      deallocate(FEM%QD)
      deallocate(FEM%TSD)
      deallocate(FEM%PD)
      deallocate(FEM%MD)
      deallocate(FEM%ED)
      deallocate(FEM%SOL)
      deallocate(FEM%SOLi)
      deallocate(FEM%SOLii)
      deallocate(FEM%dSOL)
      deallocate(FEM%SOLp)
      deallocate(FEM%Dn)
      deallocate(FEM%RHS)
      deallocate(FEM%PERM)
      
      nullify(FEM%MXE)
      nullify(FEM%QD)
      nullify(FEM%TSD)
      nullify(FEM%PD)
      nullify(FEM%MD)
      nullify(FEM%ED)
      nullify(FEM%SOL)
      nullify(FEM%SOLi)
      nullify(FEM%SOLii)
      nullify(FEM%dSOL)
      nullify(FEM%SOLp)
      nullify(FEM%Dn)
      nullify(FEM%RHS)
      nullify(FEM%PERM)

      call delMat(FEM%AMat,err)
      call delMat(FEM%PMat,err)
      
      err = OK()
      return
      end subroutine FEMFinalize     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FEMAssembly(FEM,err)
      implicit none 
! ARGUMENTS
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'FEMAssembly'
      message = ''
      
! AIGUILLAGE 
      select case(trim(FEM%version))
      case('MXE')
         call MXEAssembly
     &   (
     &   FEM%MXE, FEM%time, FEM%SOL, FEM%SOLi, FEM%SOLii, FEM%pkrylov, 
     &   FEM%diff, FEM%buildMat, FEM%PERM, FEM%AMat, FEM%PMat,FEM%dSOL, 
     &   FEM%RHS, err
     &   )
      case default
         err = INVALID_ARG_ERR()
         message = 'Option d''assebblage inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
         
      err = OK()
      return
      end subroutine FEMAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FEMSolve(FEM, err)
      implicit none 
! ARGUMENT(S)
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err

! VARIABLE(S)
      double precision                          :: ti
      double precision                          :: tf
      integer                                   :: MatDim
      character(len=8)                          :: cdum

! VERIFICATION
      if(.not. FEM%INITIALIZED ) then
         err = FAILURE()
         call WriteErrMessage(err,'FEMSolve')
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
      call FEMSolutionInitialize(FEM,err)

! REDUCTION DE LA LARGEUR DE BANDE
      if(FEM%reordering)then              
!          write(IOS_STDOUT,'(a)') 
!      &   "  -Reordonnement des indices"

! OPTION DE RENUMEROTATION A LA COMPILATION
!          FEM%ALGO = 'METIS'
!          FEM%ALGO = 'SLOAN'
         FEM%ALGO = 'RCM'
         cdum = 'DCRS'
         if(trim(FEM%ALGO) /= 'METIS') cdum = 'DCCS'
         
! ALLOCATION DES MATRICES TEMPORAIRES
         if(FEM%pkrylov) then
            MatDim = FEM%nbUnknown - FEM%ProjDim
            if(err==0) call newMat(FEM%AMat,MatDim,MatDim,1,cdum,err)

            MatDim = FEM%nbUnknown
            if(err==0) call newMat(FEM%PMat,MatDim,MatDim,1,cdum,err)

         else
            MatDim = FEM%nbUnknown
            if(err==0) call newMat(FEM%AMat,MatDim,MatDim,1,cdum,err)
         endif
         
! IL FAUT MALHEUREUSEMENT ASSEMBLER 2 FOIS...         
         call FEMAssembly(FEM, err)         
     
! RENUMEROTATION
         call cpu_time(time=ti)
         call ReduceBandwidth(FEM%AMat, FEM%ALGO, FEM%PERM, err)
         call cpu_time(time=tf)
         if(IOS_STATISTICS)then 
            call runtime('Reordonnement des indices', ti, tf)
         endif
         if(err /= 0) then 
            err = FAILURE()
            call WriteErrMessage(err,'FEMSolve')
            return
         endif

! DESALLOCATION
         call delMat(FEM%AMat, err)
         call delMat(FEM%PMat, err)
      endif

      cdum = 'DCRS'
      if(trim(FEM%solver)=='UMF') cdum = 'DCCS'
      if(FEM%pkrylov) then
         MatDim = FEM%nbUnknown - FEM%ProjDim
         if(err==0) call newMat(FEM%AMat,MatDim,MatDim,1,cdum,err)

         MatDim = FEM%nbUnknown        
         if(err==0) call newMat(FEM%PMat,MatDim,MatDim,1,cdum,err)

      else
         MatDim = FEM%nbUnknown        
         if(err==0) call newMat(FEM%AMat,MatDim,MatDim,1,cdum,err)
      endif

! RESOLUTION
      if(FEM%timeStep == 0) then 
         call FEMWriteSolution(FEM, 'iter', err)
       
         FEM%timeStep = 1
         FEM%time     = 0.0d0
      endif

      if(FEM%unsteady) then
         call FEMSolveUnsteady(FEM, err)
         if(err /= OK()) return

      else
         write(IOS_STDOUT,*)

         call cpu_time(time=ti)
         call FEMNonLinearSolve(FEM, err)
         call cpu_time(time=tf)
         if(IOS_STATISTICS) 
     &   call runtime('Resolution  non-lineaire', ti, tf)

         if( err == CONVERGENCE .or. err == STATIONARY) then
            call FEMWriteSolution(FEM, 'iter', err)

         else
            call FEMWriteSolution(FEM, 'error', err)
            err = FAILURE()
            call WriteErrMessage(err,'FEMSolve')
            return
         endif

         write(IOS_STDOUT,*)
      endif 

      err = OK()
      return
      end subroutine FEMSolve;
!======================================================================!
!                                                                      !
!======================================================================!     
      integer function StatusOfConvergence
     &  (
     &   FEM, errReldU, dUNRMINF, ResNRM2, iterNb, maxIter
     &  )
      implicit none
! ARGUMENT(S)
      type(FEMData), intent(inout)              :: FEM
      double precision, intent(in)              :: errReldU
      double precision, intent(in)              :: dUNRMINF
      double precision, intent(in)              :: ResNRM2
      integer, intent(in)                       :: iterNb
      integer, intent(in)                       :: maxIter

! FONSTIONS
      logical                                   :: ISNAN

! VERIFICATION DE L'ETAT DE CONVERGENCE
      if (errReldU <= FEM%duTol .and. ResNRM2 <= FEM%resTol .and. 
     &    iterNb <= maxIter)then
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
      subroutine FEMNonLinearSolve(FEM, err)
      implicit none 
! ARGUMENT(S)
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: iterNb
      integer                                   :: SOC 

      double precision                          :: UNRM2
      double precision                          :: dUNRM2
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

! FONCTION(S)
      double precision                          :: DNRM2
      external                                  :: DNRM2

! INITIALISATION
1000  format
     &  (
     &  'iter     ||duk||      ||duk||/||uk||  ||RHS||      ||duk||inf'
     &  )
1001  format(i0,t8,e12.4,1x,e12.4,4x,e12.4,1x,e12.4)

      from    = 'FEMNonLinearSolve'
      message = ''

!======================================================================!
!                          INITIALISATION                              !
!======================================================================!
      write(IOS_STDOUT,'(a)') 'Initialisation'
      write(IOS_STDOUT,'(a)') '--------------'

      iterNb      = 0
      FEM%buildMat = .true.

      if(FEM%maxPicard > 0) then 
         FEM%diff = .false.
      else
         FEM%diff = .true.
      endif

! ASSEMBLAGE INITIAL
      call cpu_time(time=ti)
      FEM%dSOL = 0.0d0
      call FEMAssembly(FEM, err)
      if(err /= OK())then
         err = FAILURE()
         call WriteErrMessage(err, from, 'Assemblage')
         return
      endif
!       call WriteMat(FEM%AMat,'AMAT')
      call cpu_time(time=tf)
      if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)

! CALCUL DES ERREURS ABSOLUES ET RELATIVE INITIALES
      dUNRM2   = 0.0d0
      dUNRMINF = 0.0d0
      ResNRM2  = DNRM2(FEM%nbUnknown, FEM%RHS, 1)
      Res0NRM2 = ResNRM2
      UNRM2    = DNRM2(FEM%nbUnknown, FEM%SOL, 1)

      resRel = ResNRM2
      if(Res0NRM2 /= 0.0d0) resRel = resRel/Res0NRM2

      errRel = dUNRM2
      if(UNRM2 /= 0.0d0) errRel = dUNRM2/UNRM2


! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
      write(IOS_STDOUT,1000)
      write(IOS_STDOUT,1001) iterNb, dUNRM2, errRel, ResNRM2, dUNRMINF

      SOC = StatusOfConvergence
     &  (
     &   FEM, errRel, dUNRMINF, ResNRM2, iterNb, 
     &   FEM%maxPicard + FEM%maxNewton
     &  )

      if(SOC == CONVERGENCE)then
         err = STATIONARY
         return
      elseif(SOC /= GOON) then
         err = DIVERGENCE
         return
      endif

!======================================================================!
!                          BOUCLE DE PICARD                            !
!======================================================================!
      if(FEM%maxPicard > 0) then
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'Iterations de Picard'
         write(IOS_STDOUT,'(a)') '--------------------'
         write(IOS_STDOUT,1000)

         do while(SOC == GOON .and. iterNb < FEM%maxPicard)
! RESOLUTION DU SYSTEME GLOBAL
            call cpu_time(time=ti)

            FEM%dSOL = 0.0d0
            call LinSolve
     &      (
     &      FEM%AMat, FEM%PMat, FEM%dSOL, FEM%RHS, FEM%aTol,
     &      FEM%maxTol, FEM%LPrecond, FEM%LPType, FEM%RPrecond, 
     &      FEM%RPType, FEM%Maxfil, FEM%solver, FEM%pkrylov, 
     &      FEM%krylov, err
     &      )
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'linsolve')
               return
            endif

            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Resolution lineaire', ti, tf)

! MISE-A-JOUR DE LA SOLUTION
            call FEMSolutionUpdate(FEM,err)

! A LA DERNIERE ITERATION PREPARE LA BOUCLE DE NEWTON SI NECESSAIRE
            if(iterNb == FEM%maxPicard -1 .and. FEM%maxNewton > 0) then 
               FEM%diff = .true.
            endif 

! ASSEMBLAGE
            call cpu_time(time=ti)
            call FEMAssembly(FEM, err)
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'Assemblage')
               return
            endif
            call cpu_time(time=tf)
            if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)

! CALCUL DES ERREURS ABSOLUES ET RELATIVE
            dUNRM2   = DNRM2(FEM%nbDOF, FEM%dSOL, 1)
            dUNRMINF = DNRMINF(FEM%nbDOF, FEM%dSOL)
            UNRM2    = DNRM2(FEM%nbUnknown, FEM%SOL, 1)
            ResNRM2  = DNRM2(FEM%nbUnknown, FEM%RHS, 1)

            resRel = ResNRM2
            if(Res0NRM2 /= 0.0d0) resRel = resRel/Res0NRM2

            errRel = dUNRM2
            if(UNRM2 /= 0.0d0) errRel = dUNRM2/UNRM2
            
            iterNb = iterNb + 1

! ECRITURE DES ERREURS ABSOLUES ET DE L'ERREUR RELATIVE
            write(IOS_STDOUT,1001) 
     &      iterNb, dUNRM2, errRel, ResNRM2, dUNRMINF

! VERIFICATION DE L'ETAT DE CONVERGENCE
            SOC = StatusOfConvergence
     &      (
     &      FEM, errRel, dUNRMINF, ResNRM2, iterNb, FEM%maxPicard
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

!======================================================================!
!                          BOUCLE DE NEWTON                            !
!======================================================================!
      if(FEM%maxNewton > 0) then 
         iterNb     = 0
         FEM%diff    = .true.
         FEM%buildMat= .true.

         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)') 'Iterations de Newton'
         write(IOS_STDOUT,'(a)') '--------------------'
         write(IOS_STDOUT,1000)

         do while(SOC == GOON .and. iterNb < FEM%maxNewton)
! RESOLUTION DU SYSTEME GLOBAL
            call cpu_time(time=ti)

            FEM%dSOL = 0.0d0
            call LinSolve
     &      (
     &      FEM%AMat, FEM%PMat, FEM%dSOL, FEM%RHS, FEM%aTol,
     &      FEM%maxTol, FEM%LPrecond, FEM%LPType, FEM%RPrecond, 
     &      FEM%RPType, FEM%Maxfil, FEM%solver, FEM%pkrylov, 
     &      FEM%krylov, err
     &      )
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'linsolve')
               return
            endif

            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Resolution lineaire', ti, tf)



! MISE-A-JOUR DE LA SOLUTION
            call FEMSolutionUpdate(FEM,err)

! ASSEMBLAGE DU SYSTEME GLOBALE POUR UK
            call cpu_time(time=ti)
            call FEMAssembly(FEM, err)
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'Assemblage')
               return
            endif
            call cpu_time(time=tf)
            if(IOS_STATISTICS) call runtime('Assemblage', ti, tf)
            
! CALCUL DES ERREURS ABSOLUES ET RELATIVE
            dUNRM2   = DNRM2(FEM%nbDOF, FEM%dSOL, 1)
            dUNRMINF = DNRMINF(FEM%nbDOF, FEM%dSOL)
            UNRM2    = DNRM2(FEM%nbUnknown, FEM%SOL, 1)
            ResNRM2  = DNRM2(FEM%nbUnknown, FEM%RHS, 1)
            
            resRel = ResNRM2
            if(Res0NRM2 /= 0.0d0) resRel = resRel/Res0NRM2

            errRel = dUNRM2
            if(UNRM2 /= 0.0d0) errRel = dUNRM2/UNRM2
            
            iterNb = iterNb + 1

! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
            write(IOS_STDOUT,1001) 
     &      iterNb, dUNRM2, errRel, ResNRM2, dUNRMINF
            SOC = StatusOfConvergence
     &      (
     &       FEM, errRel, dUNRMINF,  ResNRM2, iterNb, FEM%maxNewton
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
      end subroutine FEMNonLinearSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FEMSolveUnsteady(FEM, err)
      implicit none 
! ARGUMENT(S)
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err

! VARIABLES
      double precision                          :: ti, tf
      double precision                          :: dt0
      double precision                          :: dt1      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      

      from = 'FEMFEMSolveUnsteady'
      message = ''
      
! INITIALISATION
      if(.not. FEM%RESTART) call FEMTimeStepInitialize(FEM, err)

! BOUCLE TRANSITOIRE
      do while (err == OK() .and. FEM%timeStep <= FEM%maxTimeStep)
         if(.not. FEM%RESTART)then


            write(IOS_STDOUT,*)
            write(IOS_STDOUT,*)
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
            write(IOS_STDOUT,'(a,i0)')
     &      'PAS DE TEMPS : ', FEM%timeStep
            write(IOS_STDOUT,'(a)') 
     &   '============================================================='

! RESOLUTION 
            call cpu_time(time=ti)
            call FEMNonLinearSolve(FEM, err)
            call cpu_time(time=tf)
            if(IOS_STATISTICS) 
     &      call runtime('Resolution  non-lineaire', ti, tf)
         else
            err = CONVERGENCE
         endif

         if(err == CONVERGENCE) then
! TEMPORAIRE 
! CALCUL DU DEPLAMXEENT DE F
            if(.not. FEM%RESTART)then
! RECCUPERATION DU PAS DE TEMPS COURANT
               call getDT0DT1(FEM%TSD, dt0, dt1, err)

! MISE-A-JOUR DU TEMPS
               FEM%time   = FEM%time + dt1
            
! ECRITURE DE LA SOLUTION
               call FEMWriteSolution(FEM, 'iter', err)
            else
               FEM%RESTART = .false.
            endif
               
! APPEL DE LA MISE A JOUR 
            call FEMTimeStepUpdate(FEM, err)

! INCREMENTATION DU PAS DE TEMPS
            FEM%timeStep = FEM%timeStep + 1

            err = OK()

! SI ON A ATTEINT L'ETAT STATIONNAIRE
         elseif(err == STATIONARY)then
            if(FEM%timeStep > 1)then 
               write(IOS_STDOUT,'(a)')
     &         "Etat stationnaire atteint, fin des iterations."
            endif

            call FEMWriteSolution(FEM, 'iter', err)
            err = OK()
            return

         else
! ECRITURE DE LA SOLUTION ERRONEE
            call FEMWriteSolution(FEM, 'error', err)
            
            err = FAILURE()
            call WriteErrMessage(err,'FEMSolveUnsteady')
            return
         endif 
      enddo

      return
      end subroutine FEMSolveUnsteady
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FEMSolutionInitialize(FEM,err)
      implicit none
! ARGUMENTS
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err 

! VARIABLES
      double precision                          :: dt0
      double precision                          :: dt1
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'FEMSolutionInitialize'
      message = ''
      
! AIGUILLAGE 
      select case(trim(FEM%version))
      case('MXE')
         call MXESolutionInitialize
     &   (
     &   FEM%MXE, FEM%maxTimeStep, FEM%timeStep, FEM%time, dt0, dt1, 
     &   FEM%SOL, FEM%SOLi, FEM%SOLii, FEM%RESTART, err
     &   )
     
         if(FEM%RESTART)then 
            call setDT0DT1(FEM%TSD, dt0, dt1, err)
         endif 
         if(err /= 0) return
         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de solution initiale inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
         
      err = OK()
      return
      end subroutine FEMSolutionInitialize     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FEMSolutionUpdate(FEM,err)
      implicit none
! ARGUMENTS
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'FEMSolutionUpdate'
      message = ''
      
! AJOUT DE LA CORRECTION 
      call DAPERMXPY(FEM%nbUnknown,1.0d0,FEM%PERM,FEM%dSOL,FEM%SOL)
      
! AIGUILLAGE 
      select case(trim(FEM%version))
      case('MXE')
         call MXESolutionUpdate(FEM%MXE, FEM%SOL, err)
         if(err /= 0) return
         
      case default
         err = INVALID_ARG_ERR()
         message = 'Option de solution initiale inexistante'
         call WriteErrMessage(err, from, message)
         return
         
      end select
         
      err = OK()
      return
      end subroutine FEMSolutionUpdate      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FEMTimeStepInitialize(FEM,err)
      implicit none
! ARGUMENTS
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'FEMTimeStepInitialize'
      message = ''
      
! AIGUILLAGE 
      select case(trim(FEM%version))
      case('MXE')
         call MXETimeStepInitialize
     &   (
     &   FEM%MXE, FEM%Dn, FEM%SOL, FEM%SOLi, FEM%SOLii, FEM%SOLp, 
     &   err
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
      end subroutine FEMTimeStepInitialize       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FEMTimeStepUpdate(FEM,err)
      implicit none
! ARGUMENTS
      type(FEMData), intent(inout)              :: FEM
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=8)                          :: cdum
      integer                                   :: MatDim  
      logical                                   :: reallocMat
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'FEMTimeStepUpdate'
      message = ''
      
! AIGUILLAGE 
      select case(trim(FEM%version))
      case('MXE')
         call MXETimeStepUpdate
     &   (
     &   FEM%MXE, FEM%time, FEM%timeStep, FEM%Dn, FEM%SOL, FEM%SOLi, 
     &   FEM%SOLii, FEM%SOLp, reallocMat, err
     &   )

! REALLOCATION DES MATRICES SI NECESSAIRES
         if(reallocMat)then 
            cdum = 'DCRS'
            if(trim(FEM%solver)=='UMF') cdum = 'DCCS'
            if(FEM%pkrylov) then
               call delMat(FEM%AMat,err)
            
               MatDim = FEM%nbUnknown - FEM%ProjDim
               if(err==0) call newMat(FEM%AMat,MatDim,MatDim,1,cdum,err)

               MatDim = FEM%nbUnknown
               if(FEM%pkrylov)then
                  call delMat(FEM%PMat,err)
                  if(err==0) 
     &            call newMat(FEM%PMat,MatDim,MatDim,1,cdum,err)
               endif

            else
               MatDim = FEM%nbUnknown
               call delMat(FEM%AMat,err)
               if(err==0) call newMat(FEM%AMat,MatDim,MatDim,1,cdum,err)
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
      end subroutine FEMTimeStepUpdate         
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine FEMWriteSolution(FEM, filename, err)
      implicit none 
! ARGUMENTS
      type(FEMData)                             :: FEM
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from    = 'FEMWriteSolution'
      message = ''

! AIGUILLAGE 
      select case(trim(FEM%version))
      case('MXE')
         call MXEWriteSolution
     &   (
     &   FEM%MXE, trim(filename), FEM%maxTimeStep, FEM%timeStep, 
     &   FEM%time, FEM%SOL, err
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
      end subroutine FEMWriteSolution
!======================================================================!
!                                                                      !
!======================================================================!            
      end module FEMSolverMod   
     