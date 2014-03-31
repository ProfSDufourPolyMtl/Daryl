      module NS3DDataIOMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use NS3DViscoelasticMod
      use IOStreamMod
      use ConstantMod
      use ErrorMod
      use ElementMod
      use MeshMod
      use ServiceFunctionMod
      use TimeSchemeMod
      use UserDefineMod
      implicit none
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!


!======================================================================!
! GESTION DES ENTREES SORTIES                                          !
!======================================================================!
      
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
      subroutine NSReadDataFile
     &  (
     &  elType, problem, thermic, unsteady, multiPhase, 
     &  LEVEL, eps, FDIFFTOL, epsP, epsL, Gravity, Centrifugal,
     &  Coriolis, SurfTens, ViscDiss, gamma, RecType, viscType, mu, eta,
     &  CYm, lambda, etaV, epsV, lambdaV, alphaV, CYn, LES, EddyType,  
     &  Cs, delta, Prt, rho, Cv, Ck, AdimCoeff, Ustabilize, UstabType,  
     &  Tstabilize, TstabType, Fstabilize, FstabType, Pstabilize,
     &  PstabType, krylov, pkrylov, solver, LPrecond, LPType, RPrecond,  
     &  RPType, Reordering, Maxfil, atol, rtol, maxTol, maxPicard,  
     &  maxNewton, SolTol, resTol, du, precdeg, TimeScheme, order, 
     &  adapt, WithRestart, dt, ratio0, dtRtol, dtAtol, maxTimeStep, 
     &  OptVar, TrDG, isTrSL, TrSLType, viscoelastic, visModel, visForm, 
     &  isVisSL, VisSLType, SolTolDG, resTolDG, maxIterDG, err
     &  )
      implicit none 
! ARGUMENT(S)
      character(len=16), intent(out)                  :: elType
      character(len=16), intent(out)                  :: problem
      logical, intent(out)                            :: thermic
      logical, intent(out)                            :: unsteady
      logical, intent(out)                            :: multiPhase
      integer, intent(out)                            :: LEVEL
      double precision, intent(out)                   :: eps
      double precision, intent(out)                   :: FDIFFTOL
      double precision, intent(out)                   :: epsP
      double precision, intent(out)                   :: epsL
      logical, intent(out)                            :: Gravity
      logical, intent(out)                            :: Centrifugal
      logical, intent(out)                            :: Coriolis
      logical, intent(out)                            :: SurfTens
      logical, intent(out)                            :: ViscDiss
      double precision, intent(out)                   :: gamma
      character(len=8), intent(out)                   :: RecType
      character(len=16), dimension(2), intent(out)    :: viscType 
      double precision, dimension(2), intent(out)     :: mu         
      double precision, dimension(2), intent(out)     :: eta         
      double precision, dimension(2), intent(out)     :: CYm         
      double precision, dimension(2), intent(out)     :: lambda      
      double precision, dimension(2), intent(out)     :: etaV
      double precision, dimension(2), intent(out)     :: epsV
      double precision, dimension(2), intent(out)     :: lambdaV
      double precision, dimension(2), intent(out)     :: alphaV
      double precision, dimension(2), intent(out)     :: CYn     
      logical, intent(out)                            :: LES
      character(len=16), intent(out)                  :: EddyType 
      double precision, intent(out)                   :: Cs          
      double precision, intent(out)                   :: delta      
      double precision, intent(out)                   :: Prt
      double precision, dimension(2), intent(out)     :: rho
      double precision, dimension(2), intent(out)     :: Cv
      double precision, dimension(2), intent(out)     :: Ck
      double precision, dimension(22), intent(out)    :: AdimCoeff
      logical, intent(out)                            :: Ustabilize
      character(len=8), intent(out)                   :: UstabType
      logical, intent(out)                            :: Tstabilize
      character(len=8), intent(out)                   :: TstabType
      logical, intent(out)                            :: Fstabilize
      character(len=8)                                :: FstabType
      logical, intent(out)                            :: Pstabilize
      character(len=8)                                :: PstabType
      character(len=16), intent(out)                  :: solver
      logical, intent(out)                            :: krylov
      logical, intent(out)                            :: pkrylov
      logical, intent(out)                            :: LPrecond
      character(len=8), intent(out)                   :: LPType
      logical, intent(out)                            :: RPrecond
      character(len=8), intent(out)                   :: RPType
      logical, intent(out)                            :: Reordering
      integer, intent(out)                            :: Maxfil
      double precision, intent(out)                   :: atol
      double precision, intent(out)                   :: rtol
      double precision, intent(out)                   :: maxTol
      integer, intent(out)                            :: maxPicard
      integer, intent(out)                            :: maxNewton
      double precision, intent(out)                   :: SolTol
      double precision, intent(out)                   :: resTol
      double precision, intent(out)                   :: du
      integer, intent(out)                            :: precdeg
      character(len=8), intent(out)                   :: TimeScheme
      integer, intent(out)                            :: order
      logical, intent(out)                            :: adapt
      logical, intent(out)                            :: WithRestart
      double precision, intent(out)                   :: dt
      double precision, intent(out)                   :: ratio0
      double precision, intent(out)                   :: dtRtol
      double precision, intent(out)                   :: dtAtol
      integer, intent(out)                            :: maxTimeStep
      logical, dimension(12), intent(out)             :: OptVar
      logical, intent(out)                            :: TrDG
      logical, intent(out)                            :: isTrSL
      character(len=8)                                :: TrSLType
      logical, intent(out)                            :: viscoelastic
      character(len=18), intent(out)                  :: visModel
      character(len=32), intent(out)                  :: visForm
      logical, intent(out)                            :: isVisSL
      character(len=8)                                :: VisSLType
      double precision, intent(inout)                 :: SolTolDG
      double precision, intent(inout)                 :: resTolDG 
      integer, intent(inout)                          :: maxIterDG
      integer, intent(out)                            :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''
      
! INITIALISATION      
      AdimCoeff = 1.0d0

! LECTURE DU FICHIER *.DATA
      open(unit=IOS_DATA, file=IOS_DATAFILE, action='read')
  
      read(IOS_DATA, *) buffer
      read(IOS_DATA, *) elType
      read(IOS_DATA, *) problem
      read(IOS_DATA, *) thermic
      read(IOS_DATA, *) unsteady
      read(IOS_DATA, *) multiphase
      read(IOS_DATA, *) LEVEL
      read(IOS_DATA, *) eps
      read(IOS_DATA, *) FDIFFTOL
      read(IOS_DATA, *) epsP
      read(IOS_DATA, *) epsL
      read(IOS_DATA, *) Gravity
      read(IOS_DATA, *) Centrifugal
      read(IOS_DATA, *) Coriolis
      read(IOS_DATA, *) SurfTens
      read(IOS_DATA, *) ViscDiss
      read(IOS_DATA, *) gamma
      read(IOS_DATA, *) RecType
      read(IOS_DATA, *) viscType(1)
      read(IOS_DATA, *) mu(1)
      read(IOS_DATA, *) eta(1)
      read(IOS_DATA, *) CYm(1)
      read(IOS_DATA, *) CYn(1)
      read(IOS_DATA, *) lambda(1)
      read(IOS_DATA, *) etaV(1)
      read(IOS_DATA, *) epsV(1)
      read(IOS_DATA, *) lambdaV(1)
      read(IOS_DATA, *) viscType(2)
      read(IOS_DATA, *) mu(2)
      read(IOS_DATA, *) eta(2)
      read(IOS_DATA, *) CYm(2)
      read(IOS_DATA, *) CYn(2)
      read(IOS_DATA, *) lambda(2)
      read(IOS_DATA, *) etaV(2)
      read(IOS_DATA, *) epsV(2)
      read(IOS_DATA, *) lambdaV(2)
      read(IOS_DATA, *) LES
      read(IOS_DATA, *) EddyType
      read(IOS_DATA, *) Cs
      read(IOS_DATA, *) delta
      read(IOS_DATA, *) Prt
      read(IOS_DATA, *) rho(1)
      read(IOS_DATA, *) rho(2)
      read(IOS_DATA, *) Cv(1)
      read(IOS_DATA, *) Cv(2)
      read(IOS_DATA, *) Ck(1)
      read(IOS_DATA, *) Ck(2)
      read(IOS_DATA, *) AdimCoeff(1)
      read(IOS_DATA, *) AdimCoeff(2)
      read(IOS_DATA, *) AdimCoeff(3)
      read(IOS_DATA, *) AdimCoeff(4)
      read(IOS_DATA, *) AdimCoeff(5)
      read(IOS_DATA, *) AdimCoeff(6)
      read(IOS_DATA, *) AdimCoeff(7)
      read(IOS_DATA, *) AdimCoeff(8)
      read(IOS_DATA, *) AdimCoeff(9)
      read(IOS_DATA, *) AdimCoeff(10)
      read(IOS_DATA, *) AdimCoeff(11)
      read(IOS_DATA, *) AdimCoeff(12)
      read(IOS_DATA, *) AdimCoeff(13)
      read(IOS_DATA, *) AdimCoeff(14)
      read(IOS_DATA, *) AdimCoeff(15)
      read(IOS_DATA, *) AdimCoeff(16)
      read(IOS_DATA, *) AdimCoeff(17)
      read(IOS_DATA, *) AdimCoeff(18)
      read(IOS_DATA, *) AdimCoeff(19)
      read(IOS_DATA, *) AdimCoeff(20)
      read(IOS_DATA, *) UStabilize
      read(IOS_DATA, *) UStabType
      read(IOS_DATA, *) TStabilize
      read(IOS_DATA, *) TStabType
      read(IOS_DATA, *) FStabilize
      read(IOS_DATA, *) FStabType
      read(IOS_DATA, *) PStabilize
      read(IOS_DATA, *) PStabType
      read(IOS_DATA, *) solver
      read(IOS_DATA, *) krylov
      read(IOS_DATA, *) pkrylov
      read(IOS_DATA, *) LPrecond
      read(IOS_DATA, *) LPType
      read(IOS_DATA, *) RPrecond
      read(IOS_DATA, *) RPType
      read(IOS_DATA, *) reordering
      read(IOS_DATA, *) Maxfil
      read(IOS_DATA, *) atol
      read(IOS_DATA, *) rtol
      read(IOS_DATA, *) maxTol
      read(IOS_DATA, *) maxPicard
      read(IOS_DATA, *) maxNewton
      read(IOS_DATA, *) SolTol
      read(IOS_DATA, *) resTol
      read(IOS_DATA, *) du
      read(IOS_DATA, *) precdeg
      read(IOS_DATA, *) TimeScheme
      read(IOS_DATA, *) order
      read(IOS_DATA, *) adapt
      read(IOS_DATA, *) WithRestart
      read(IOS_DATA, *) dt
      read(IOS_DATA, *) ratio0
      read(IOS_DATA, *) dtRtol
      read(IOS_DATA, *) dtAtol
      read(IOS_DATA, *) maxTimeStep
      read(IOS_DATA, *) OptVar(1)
      read(IOS_DATA, *) OptVar(2)
      read(IOS_DATA, *) OptVar(3)
      read(IOS_DATA, *) OptVar(4)
      read(IOS_DATA, *) OptVar(5)
      read(IOS_DATA, *) OptVar(6)
      read(IOS_DATA, *) OptVar(7)
      read(IOS_DATA, *) OptVar(8)
      read(IOS_DATA, *) OptVar(9)
      read(IOS_DATA, *) OptVar(10)
      read(IOS_DATA, *) OptVar(11)
      read(IOS_DATA, *) OptVar(12)
      read(IOS_DATA, *) TrDG
      read(IOS_DATA, *) isTrSL
      read(IOS_DATA, *) TrSLType
      read(IOS_DATA, *) viscoelastic
      read(IOS_DATA, *) visModel
      read(IOS_DATA, *) visForm
      read(IOS_DATA, *) isVisSL
      read(IOS_DATA, *) VisSLType
      read(IOS_DATA, *) alphaV(1)
      read(IOS_DATA, *) alphaV(2)
      read(IOS_DATA, *) AdimCoeff(21)
      read(IOS_DATA, *) AdimCoeff(22)
      read(IOS_DATA, *) SolTolDG
      read(IOS_DATA, *) resTolDG 
      read(IOS_DATA, *) maxIterDG

      close(IOS_DATA)

! VERIFICATION DES DONNEES, CA ARRETE SAUVAGEMENT LE CODE POUR CERTAINES
! INCOHERENCES DANS LES DONNEES.
      call NSDataCheckOut
     &  (
     &  elType, problem, thermic, unsteady, multiPhase, 
     &  LEVEL, eps, FDIFFTOL, epsP, epsL, Gravity, Centrifugal,
     &  Coriolis, SurfTens, ViscDiss, gamma, RecType, viscType, mu, eta,
     &  CYm, lambda, etaV, epsV, lambdaV, alphaV, CYn, LES, EddyType,  
     &  Cs, delta, Prt, rho, Cv, Ck, AdimCoeff, Ustabilize, UstabType,  
     &  Tstabilize, TstabType, Fstabilize, FstabType, Pstabilize,  
     &  PstabType, krylov, pkrylov, solver, LPrecond, LPType, RPrecond, 
     &  RPType, Reordering, Maxfil, atol, rtol, maxTol, maxPicard, 
     &  maxNewton, SolTol, resTol, du, precdeg, TimeScheme, order,  
     &  adapt, WithRestart, dt, ratio0, dtRtol, dtAtol, maxTimeStep, 
     &  OptVar, TrDG, isTrSL, TrSLType, viscoelastic, visModel, visForm, 
     &  isVisSL, VisSLType, SolTolDG, resTolDG, maxIterDG, err
     &  )
     
      err = OK()
      return
      end subroutine NSReadDataFile
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSDataCheckOut
     &  (
     &  elType, problem, thermic, unsteady, multiPhase, 
     &  LEVEL, eps, FDIFFTOL, epsP, epsL, Gravity, Centrifugal,
     &  Coriolis, SurfTens, ViscDiss, gamma, RecType, viscType, mu, eta,
     &  CYm, lambda, etaV, epsV, lambdaV, alphaV, CYn, LES, EddyType, 
     &  Cs, delta, Prt, rho, Cv, Ck, AdimCoeff, Ustabilize, UstabType, 
     &  Tstabilize, TstabType, Fstabilize, FstabType, Pstabilize, 
     &  PstabType, krylov, pkrylov, solver, LPrecond, LPType, RPrecond, 
     &  RPType, Reordering, Maxfil, atol, rtol, maxTol, maxPicard, 
     &  maxNewton, SolTol, resTol, du, precdeg, TimeScheme, order, 
     &  adapt, WithRestart, dt, ratio0, dtRtol, dtAtol, maxTimeStep,  
     &  OptVar, TrDG, isTrSL, TrSLType, viscoelastic, visModel, visForm, 
     &  isVisSL, VisSLType, SOLTOLDG, resTolDG, maxIterDG, err
     &  )
      implicit none 
! ARGUMENT(S)
      character(len=16), intent(in)                   :: elType
      character(len=16), intent(in)                   :: problem
      logical, intent(in)                             :: thermic
      logical, intent(in)                             :: unsteady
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
      double precision, dimension(2), intent(inout)   :: eta         
      double precision, dimension(2), intent(in)      :: CYm         
      double precision, dimension(2), intent(in)      :: lambda      
      double precision, dimension(2), intent(out)     :: etaV
      double precision, dimension(2), intent(out)     :: epsV
      double precision, dimension(2), intent(out)     :: lambdaV 
      double precision, dimension(2), intent(out)     :: alphaV     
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
      character(len=16), intent(in)                   :: solver
      logical, intent(in)                             :: krylov
      logical, intent(in)                             :: pkrylov
      logical, intent(in)                             :: LPrecond
      character(len=8), intent(in)                    :: LPType
      logical, intent(in)                             :: RPrecond
      character(len=8), intent(in)                    :: RPType
      logical, intent(in)                             :: Reordering
      integer, intent(in)                             :: Maxfil
      double precision, intent(in)                    :: atol
      double precision, intent(in)                    :: rtol
      double precision, intent(in)                    :: maxTol
      integer, intent(in)                             :: maxPicard
      integer, intent(in)                             :: maxNewton
      double precision, intent(in)                    :: SolTol
      double precision, intent(in)                    :: resTol
      double precision, intent(in)                    :: du
      integer, intent(in)                             :: precdeg
      character(len=8), intent(in)                    :: TimeScheme
      integer, intent(in)                             :: order
      logical, intent(in)                             :: adapt
      logical, intent(in)                             :: WithRestart
      double precision, intent(in)                    :: dt
      double precision, intent(in)                    :: ratio0
      double precision, intent(in)                    :: dtRtol
      double precision, intent(in)                    :: dtAtol
      integer, intent(inout)                          :: maxTimeStep
      logical, dimension(12), intent(in)              :: OptVar
      logical, intent(in)                             :: TrDG
      logical, intent(in)                             :: isTrSL
      character(len=8), intent(in)                    :: TrSLType
      logical, intent(in)                             :: viscoelastic
      character(len=18), intent(in)		                :: visModel
      character(len=32), intent(in)		                :: visForm
      logical, intent(in)                             :: isVisSL
      character(len=8)                                :: VisSLType
      double precision, intent(in)                    :: SOLTOLDG
      double precision, intent(in)                    :: resTolDG 
      integer, intent(in)                             :: maxIterDG
      integer, intent(out)                            :: err

      
! VARIABLES
      integer                                         :: tag
      logical                                         :: isCtrlPt
      logical                                         :: isDirCnd
      logical                                         :: isPerCnd
      logical                                         :: isDebit
      logical                                         :: isCnd
      double precision, dimension(3)                  :: x
      double precision, dimension(3)                  :: xT
      double precision, dimension(3)                  :: N
      double precision                                :: ddum
      integer                                         :: flag
      logical                                         :: correction
      
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message      
      
! INITIALISATION 
      from    = 'DataCheckOut'
      message = '' 
      
      isCtrlPt   = .false.
      isDirCnd   = .false.
      isPerCnd   = .false.
      isDebit    = .false.
      isCnd      = .false.
      correction = .false.
      x          = 0.0d0
      N          = 1.0d0
      flag       = 0
      tag        = 0 
    
! J'AI MIS LES PRINCIPAUX CAS, IL VA SANS DIRE QU'IL FAUDRA CERTAINEMENT
! AJOUTER D'AUTRE TEST.

! VERIFICATION DE LA COHERENCE DES DONNEES 
! CE N'EST PAS PROPRE, MAIS... CA EVITE DE DEMARRER QQC QUI NE 
! FONCTIONNERA PAS. 
      do while(tag < 1000 .and. (.not. isCnd))
         tag = tag + 1
         
         flag = 0
         ddum = DirectionalCondition(tag, x, 0.0d0, N, flag)
         isDirCnd = (flag > 0)
     
         flag = 0
         call PeriodicCondition(tag, x, xT, flag)
         isPerCnd = (flag > 0)
     
         flag = 0
         ddum = Debit(tag, 0.0d0, N, flag)
         isDebit = (flag > 0)
         
         flag = NbControlPoint()
         isCtrlPt = (flag > 0)
         
         isCnd = (isDirCnd .or. isPerCnd .or. isDebit .or. isCtrlPt)
      enddo 
     
      if(isCnd .and. (pkrylov))then 
         write(IOS_STDOUT,'(a)') 
         write(IOS_STDOUT,'(a)') 
     & 'Les conditions directionnelles, periodiques, de Debit et les'
         write(IOS_STDOUT,'(a)') 
     & 'points de controles sont incompatibles avec les methodes'
         write(IOS_STDOUT,'(a)') 
     & 'iteratives projetees.'    
         write(IOS_STDOUT,'(a)') 'Too bad!'
         write(IOS_STDOUT,'(a)') 
        stop
      endif
            
      if((Ustabilize .or. Pstabilize) .and. pkrylov)then
         write(IOS_STDOUT,'(a)') 
         write(IOS_STDOUT,'(a)') 
     & 'Les methodes krylovs projetees sont incompatibles avec PSPG.'
         write(IOS_STDOUT,'(a)') 'Too bad!'
         write(IOS_STDOUT,'(a)') 
        stop
      endif

      if(LES .and. ViscDiss)then
         write(IOS_STDOUT,'(a)') 
         write(IOS_STDOUT,'(a)') 
     & 'La dissipation visqueuse est incompatible avec les L.E.S.'
         write(IOS_STDOUT,'(a)') 'Too bad!'
         write(IOS_STDOUT,'(a)') 
        stop
      endif
      
      if(TrDG .and. Fstabilize)then
         write(IOS_STDOUT,'(a)')
         write(IOS_STDOUT,'(a)')
     & 'SUPG est incompatible avec DG'
         write(IOS_STDOUT,'(a)') 'Make your choice!'
         write(IOS_STDOUT,'(a)')
        stop
      endif

      if(viscoelastic .and. (trim(elType) /= 'P2P-P1-P2-P1-P2') .and. 
     &  (trim(elType) /= 'P2-P1-P2-P1-P1') .and. 
     &  (trim(elType) /= 'P2-P1-P1-P1-P1') .and. 
     &  (trim(elType) /= 'P2P-P1-P1-P1-P2'))then
         write(IOS_STDOUT,'(a)')
         write(IOS_STDOUT,'(a)')
     & 'Seul les elements Taylor-Hood et Crouzeix-Raviart sont valides'
         write(IOS_STDOUT,'(a)') 'pour la viscoelasticite!'
         write(IOS_STDOUT,'(a)') 'Make your choice!'
         write(IOS_STDOUT,'(a)')
        stop
      endif

! VERIFICATION DU MODELE VISCOELASTIQUE
      if(viscoelastic)then
        call NSViscoelasticModelCheck
     &        (
     &        visModel, eta, etaV, epsV, lambdaV, alphaV, correction, 
     &        err
     &        )
      endif

      
! MISES EN GARDE
!       if(correction)then
!          write(IOS_STDOUT,'(a)') 
!          write(IOS_STDOUT,'(a)') 
!      & 'ATTENTION : Il y a un parametre du modele viscoelastique qui a '
!          write(IOS_STDOUT,'(a)') 
!      & '            ete corrige. Assurez vous que les nombres          '
!         write(IOS_STDOUT,'(a)') 
!      & '            adimensionnels sont consistents avec le modele.    '
!       endif
! 
!       if(Coriolis)then 
!          write(IOS_STDOUT,'(a)') 
!          write(IOS_STDOUT,'(a)') 
!      & 'ATTENTION : La gestion de la force de Coriolis est partielle.'
!          write(IOS_STDOUT,'(a)') 
!      & '            Il y a du travail a faire...'
!       endif
!      
!       if(Centrifugal)then
!          write(IOS_STDOUT,'(a)') 
!          write(IOS_STDOUT,'(a)') 
!      & 'ATTENTION : La gestion de la force centrifuge est partielle.'
!          write(IOS_STDOUT,'(a)') 
!      & '            Il y a du travail a faire...'
!       endif
!      
!       if(SurfTens)then
!          write(IOS_STDOUT,'(a)') 
!          write(IOS_STDOUT,'(a)') 
!      & 'ATTENTION : Les iterations de Newton ne tiennent pas compte de '
!          write(IOS_STDOUT,'(a)') 
!      & '            la force capillaire, il faut coder sa derivee...'
!          write(IOS_STDOUT,'(a)') 
!      & '            Il y a du travail a faire...'
!       endif
!      
!       if(ViscDiss)then 
!          write(IOS_STDOUT,'(a)') 
!          write(IOS_STDOUT,'(a)') 
!      & 'ATTENTION : La dissipation visqueuse est geree partiellement.'     
!          write(IOS_STDOUT,'(a)') 
!      & '            Il y a du travail a faire...'
!       endif 

      if(.not. unsteady)then
         maxTimeStep = 1
      endif
           
      err = OK()
      return
      end subroutine NSDataCheckOut
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSWriteDataLog
     &  (
     &  MD, elType, problem, thermic, unsteady, multiPhase, 
     &  LEVEL, eps, FDIFFTOL, epsP, epsL, Gravity, Centrifugal,
     &  Coriolis, SurfTens, ViscDiss, gamma, RecType, viscType, mu, eta,
     &  CYm, lambda, etaV, epsV, lambdaV, alphaV, CYn, LES, EddyType, 
     &  Cs, delta, Prt, rho, Cv, Ck, AdimCoeff, Ustabilize, UstabType,  
     &  Tstabilize, TstabType, Fstabilize, FstabType, Pstabilize, 
     &  PstabType, krylov, pkrylov, solver, LPrecond, LPType, RPrecond,  
     &  RPType, Reordering, Maxfil, atol, rtol, maxTol, maxPicard, 
     &  maxNewton, SolTol, resTol, du, precdeg, TimeScheme, order,  
     &  adapt, WithRestart, dt, ratio0, dtRtol, dtAtol, maxTimeStep, 
     &  OptVar, TrDG, isTrSL, TrSLType, viscoelastic, visModel, visForm, 
     &  isVisSL, VisSLType, SolTolDG, resTolDG, maxIterDG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      character(len=16), intent(in)                   :: elType
      character(len=16), intent(in)                   :: problem
      logical, intent(in)                             :: thermic
      logical, intent(in)                             :: unsteady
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
      double precision, dimension(2), intent(out)     :: etaV
      double precision, dimension(2), intent(out)     :: epsV
      double precision, dimension(2), intent(out)     :: lambdaV  
      double precision, dimension(2), intent(out)     :: alphaV  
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
      character(len=16), intent(in)                   :: solver
      logical, intent(in)                             :: krylov
      logical, intent(in)                             :: pkrylov
      logical, intent(in)                             :: LPrecond
      character(len=8), intent(in)                    :: LPType
      logical, intent(in)                             :: RPrecond
      character(len=8), intent(in)                    :: RPType
      logical, intent(in)                             :: Reordering
      integer, intent(in)                             :: Maxfil
      double precision, intent(in)                    :: atol
      double precision, intent(in)                    :: rtol
      double precision, intent(in)                    :: maxTol
      integer, intent(in)                             :: maxPicard
      integer, intent(in)                             :: maxNewton
      double precision, intent(in)                    :: SolTol
      double precision, intent(in)                    :: resTol
      double precision, intent(in)                    :: du
      integer, intent(in)                             :: precdeg
      character(len=8), intent(in)                    :: TimeScheme
      integer, intent(in)                             :: order
      logical, intent(in)                             :: adapt 
      logical, intent(in)                             :: WithRestart
      double precision, intent(in)                    :: dt
      double precision, intent(in)                    :: ratio0
      double precision, intent(in)                    :: dtRtol
      double precision, intent(in)                    :: dtAtol
      integer, intent(in)                             :: maxTimeStep
      logical, dimension(11), intent(in)              :: OptVar
      logical, intent(in)                             :: TrDG
      logical, intent(in)                             :: isTrSL
      character(len=8), intent(in)                    :: TrSLType
      logical, intent(in)                             :: viscoelastic
      character(len=18), intent(in)                   :: visModel
      character(len=16), intent(in)                   :: visForm
      logical, intent(in)                             :: isVisSL
      character(len=8)                                :: VisSLType
      double precision, intent(in)                    :: SolTolDG
      double precision, intent(in)                    :: resTolDG 
      integer, intent(in)                             :: maxIterDG
      integer, intent(out)                            :: err  


! VARIABLE(S) 
      integer                                   :: nbElement  
      integer                                   :: nbNode           
      integer                                   :: nbUnknown
      integer                                   :: UnbUnknown
      integer                                   :: PnbUnknown
      integer                                   :: TnbUnknown
      integer                                   :: FnbUnknown
      integer                                   :: LnbUnknown
      integer                                   :: DnbUnknown
      integer                                   :: PCnbUnknown
      integer                                   :: QnbUnknown
      integer                                   :: nbDOF
      
      character(len=16)                         :: on_off = ''
      character(len=16), parameter              :: on  = 'OUI'
      character(len=16), parameter              :: off = 'NON'

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE MESH
      nbElement   = getMeshNbElement(MD,err) 
      nbNode      = getMeshNbNode(MD,err) 
      nbUnknown   = getMeshVarNbUnknown(MD,'',err)
      UnbUnknown  = getMeshVarNbUnknown(MD,'U1',err)
      UnbUnknown  = UnbUnknown + getMeshVarNbUnknown(MD,'U2',err)
      UnbUnknown  = UnbUnknown + getMeshVarNbUnknown(MD,'U3',err)
      TnbUnknown  = getMeshVarNbUnknown(MD,'T',err)
      FnbUnknown  = getMeshVarNbUnknown(MD,'F',err)
      PnbUnknown  = getMeshVarNbUnknown(MD,'P',err)
      LnbUnknown  = getMeshVarNbUnknown(MD,'L',err)
      QnbUnknown  = getMeshVarNbUnknown(MD,'Q',err)
      DnbUnknown  = getMeshVarNbUnknown(MD,'D',err)
      nbDOF       = getMeshNbDOF(MD,err)

! IMPRESSION A L'ECRAN DES DONNEES RECUEILLIES
      open(unit=IOS_LOG, file=IOS_LOGFILE, action='write')
      write(IOS_LOG,'(a)')
     &   ' ___________________________________________________________ '
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      write(IOS_LOG,'(a)') 
     &   '|                   DONNEES DU PROBLEME                     |'
      write(IOS_LOG,'(a)')
     &   '|___________________________________________________________|'
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'

      write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Probleme                     : ", problem,               "|"
 
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type d'element               : ", elType,                "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      write(IOS_LOG,'(a)') 
     &   "| LES EQUATIONS                                             |"
     
      write(IOS_LOG,'(a)') 
     &   '| -------------                                             |'
     
      write(IOS_LOG,'(a)') 
     &   "| Equations du mouvement       :  OUI                       |"
     
      write(IOS_LOG,'(a)') 
     &   "| Equations de continuite      :  OUI                       |"    
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Stabilisation en vitesse     : ",boolToChar(Ustabilize), "|"
     
       write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de stabilisation        : ", trim(UstabType),       "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Stabilisation en pression    : ",boolToChar(Pstabilize), "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de stabilisation        : ", trim(PstabType),       "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
 
      on_off = off
      if(thermic) on_off = on
      
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Equation d'energie           : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Stabilisation en temperature : ",boolToChar(Tstabilize), "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de stabilisation        : ", trim(TstabType),       "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      on_off = off
      if(multiPhase) on_off = on
      
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Equation de transport        : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Stabilisation en temp.       : ",boolToChar(Fstabilize), "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de stabilisation        : ", trim(FstabType),       "|"

      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Galerkin discontinu          : ", boolToChar(TrDG),      "|"

      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Limiteur de pente            : ", boolToChar(isTrSL),    "|"

      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de limiteur de pente    : ", trim(TrSLType),        "|"

      write(IOS_LOG,'(a)') 
     &   '|                                                           |'

      if(viscoelastic) on_off = on
      
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Equations viscoelastiques    : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Modele                       : ", trim(visModel),        "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Formulation                  : ", trim(visForm),         "|"

      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Galerkin discontinu          : ", boolToChar(.true.),    "|"

      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Limiteur de pente            : ", boolToChar(isVisSL),   "|"

      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de limiteur de pente    : ", trim(VisSLType),       "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      write(IOS_LOG,'(a)') 
     &   "| FORCES APPLIQUEES                                         |"
     
      write(IOS_LOG,'(a)') 
     &   '| -----------------                                         |'
     
      on_off = off
      if(Gravity) on_off = on      
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Force gravitationnelle       : ", trim(on_off),          "|"
 
      on_off = off
      if(Centrifugal) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Force centrifuge             : ", trim(on_off),          "|"
     
      on_off = off
      if(Coriolis) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Force de coriolis            : ", trim(on_off),          "|"
          
      on_off = off
      if(ViscDiss) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Dissipation visqueuse        : ", trim(on_off),          "|"
     
      on_off = off
      if(SurfTens) on_off = on 
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Force capillaire             : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      write(IOS_LOG,'(a)') 
     &   "| INTEGRATION EN TEMPS                                      |" 
     
      write(IOS_LOG,'(a)') 
     &   '| --------------------                                      |'
     
      on_off = off
      if(unsteady) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Mode transitoire             : ", trim(on_off),          "|"
      
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Schema d'integration         : ",trim(timeScheme),       "|"
     
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Ordre                        : ", order,                 "|"
     
      on_off = off
      if(adapt) on_off = on
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Adaptation                   : ", trim(on_off),          "|"
     
      on_off = off
      if(WithRestart) on_off = on
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Redemarrage                  : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Pas de temps                 : ", dt,                    "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Ratio initial                : ", ratio0,                "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance relative           : ", dtRtol,                "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance absolue            : ", dtAtol,                "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre de pas de temps       : ", maxTimeStep,           "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
         
      write(IOS_LOG,'(a)') 
     &   "| PROPRIETES PHYSIQUES                                      |" 
     
      write(IOS_LOG,'(a)') 
     &   '| --------------------                                      |'
         
      write(IOS_LOG,'(a)') 
     &   "| Premier fluide                                            |"
     
      write(IOS_LOG,'(a)') 
     &   '| --------------                                            |'

      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Modele de viscosite          : ", viscType(1),           "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Viscosite                    : ", mu(1),                 "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Eta                          : ", eta(1),                "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| CYm                          : ", CYm(1),                "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Lambda                       : ", lambda(1),             "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Eta viscoelastique           : ", etaV(1),               "|"
      
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Eps - parametre adimensionnel: ", epsV(1),               "|"
      
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Lambda - temps de relaxation : ", lambdaV(1),            "|"
      
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Alpha - parametre de mobilite: ", alphaV(1),             "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| CYn                          : ", CYn(1),                "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Densite                      : ", rho(1),                "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Chaleur specifique           : ",  Cv(1),                "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Conductivite thermique       : ",  Ck(1),                "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      write(IOS_LOG,'(a)') 
     &   "| Second fluide                                             |"
     
      write(IOS_LOG,'(a)') 
     &   '| -------------                                             |'
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Modele de viscosite          : ", viscType(2),           "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Viscosite                    : ", mu(2),                 "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Eta                          : ", eta(2),                "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| CYm                          : ", CYm(2),                "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Lambda                       : ", lambda(2),             "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Eta viscoelastique           : ", etaV(2),               "|"
      
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Eps - parametre adimensionnel: ", epsV(2),               "|"
      
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Lambda - temps de relaxation : ", lambdaV(2),            "|"
      
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Alpha - parametre de mobilite: ", alphaV(2),             "|"
 
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| CYn                          : ", CYn(2),                "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Densite                      : ", rho(2),                "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Chaleur specifique           : ",  Cv(2),                "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Conductivite thermique       : ",  Ck(2),                "|"
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
         
      write(IOS_LOG,'(a)') 
     &   "| OPTION PARTICULIERES                                      |"
     
      write(IOS_LOG,'(a)') 
     &   '| --------------------                                      |'
      
      write(IOS_LOG,'(a)') 
     &   '| Pseudo-concentration / tension superficielle              |'
     
      write(IOS_LOG,'(a)') 
     &   '| --------------------------------------------              |'
     
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Niveau de rafinement         : ",  LEVEL,                "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Largeur de la transition     : ",  eps,                  "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Diffusion maximale           : ",  FDIFFTOL,             "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Reconstruction des derivees  : ",  trim(RecType),        "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Coefficient de tension sup.  : ",  gamma,                "|"   
     
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      
      write(IOS_LOG,'(a)') 
     &   '| Turbulence                                                |'
     
      write(IOS_LOG,'(a)') 
     &   '| ----------                                                |'
     
      on_off = off
      if(LES) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Modele L.E.S.                : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Viscosite turbulente         : ", trim(EddyType),        "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Constante du modele          : ", Cs,                    "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Largeur du filtre            : ", delta,                 "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Nombre de Prantl turbulent   : ", Prt,                   "|"
     
         
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
         
      write(IOS_LOG,'(a)') 
     &   "| COEFFICIENTS ADIMENSIONNELS                               |"
     
      write(IOS_LOG,'(a)') 
     &   '| ---------------------------                               |'
          
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| rho dUdt                     : ", AdimCoeff(1),          "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)')    
     &   "| rho (U grad) U               : ", AdimCoeff(2),          "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| mu div(grad(U))              : ", AdimCoeff(3),          "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| mu_t div(grad(U))            : ", AdimCoeff(4),          "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| grad(P) et div(U)            : ", AdimCoeff(5),          "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| rho Cv dTdt                  : ", AdimCoeff(6),          "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| rho Cv U grad(T)             : ", AdimCoeff(7),          "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Ck div(grad(T))              : ", AdimCoeff(8),          "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Ck_t div(grad(T))            : ", AdimCoeff(9),          "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| gravite                      : ", AdimCoeff(10),         "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force centrifuge             : ", AdimCoeff(11),         "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force de Coriolis            : ", AdimCoeff(12),         "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force capillaire             : ", AdimCoeff(13),         "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| dissipation visqueuse        : ", AdimCoeff(14),         "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| dT_ijdt                      : ", AdimCoeff(15),         "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| T_ij                         : ", AdimCoeff(16),         "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| lambda (U grad) T_ij         : ", AdimCoeff(17),         "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| lambda div(U) T_ij           : ", AdimCoeff(18),         "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| lambda T_ij grad(U)^t        : ", AdimCoeff(19),         "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| eta (grad(U)+grad(U)^t)      : ", AdimCoeff(20),         "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| (alpha lambda)/eta T_ij^2    : ", AdimCoeff(21),         "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| exponential PTT              : ", AdimCoeff(22),         "|"
          
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
         
      write(IOS_LOG,'(a)') 
     &   "| OPTIONS DE RESOLUTION                                     |"
     
      write(IOS_LOG,'(a)') 
     &   '| ---------------------                                     |'
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Solveur                      : ", solver,                "|"  

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance absolue            : ", atol ,                 "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance maximale           : ", maxTol,                "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Iterations de Picard         : ", maxPicard,             "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')  
     &   "| Iterations de Newton         : ", maxNewton,             "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||duk||/||uk|| : ", SolTol,                "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||RHS||        : ", resTol,                "|"


         
      write(IOS_LOG,'(a)') 
     &   "| DG SOLVEURS                                               |"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||duk||/||uk|| : ", SolTolDG,              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||RHS||        : ", resTolDG,              "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Iterations de Picard         : ", maxIterDG,             "|"
     
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      on_off = off
      if(LPrecond) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Precondisionneur a gauche    : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de preconditionneur     : ", LPType,                "|"
     
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Maximum d'element par ligne  : ", Maxfil,                "|"   
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      
      on_off = off
      if(RPrecond) on_off = on    
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Precondisionneur a droite    : ", trim(on_off),          "|"
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de preconditionneur     : ", RPType,                "|"
     
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Maximum d'element par ligne  : ", Maxfil,                "|"   
         
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      write(IOS_LOG,'(a)') 
     &   "| Points de controls                                        |"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| epsP                         : ", epsP,                  "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| epsL                         : ", epsL,                  "|"
    
      write(IOS_LOG,'(a)') 
     &   "|                                                           |"

      write(IOS_LOG,'(a)') 
     &   "| QUELQUES STATISTIQUES                                     |"
     
      write(IOS_LOG,'(a)') 
     &   '| ---------------------                                     |'
      
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre d'elements            : ", nbElement,             "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre de noeuds total       : ", nbNode,                "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre de degres de liberte  : ", nbDOF,                 "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues           : ", nbUnknown,             "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues U         : ", UnbUnknown,            "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues T         : ", TnbUnknown,            "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues F         : ", FnbUnknown,            "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues P         : ", PnbUnknown,            "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues L         : ", LnbUnknown,            "|"

!       write(IOS_LOG,'(a,1x,i0,t61,a)')
!      &   "| Nombre d'inconnues D         : ", DnbUnknown,            "|"

!       write(IOS_LOG,'(a,1x,i0,t61,a)')
!      &   "| Nombre d'inconnues PC        : ", PCnbUnknown,           "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues Q         : ", QnbUnknown,            "|"

      write(IOS_LOG,'(a)')
     &   '|___________________________________________________________|'
      write(IOS_LOG,*)
      write(IOS_LOG,*)
      write(IOS_LOG,*)
      
      close(IOS_LOG)

      err = OK()
      return
      end subroutine NSWriteDataLog
!======================================================================!
!                                                                      !
!======================================================================!
      end module NS3DDataIOMod
