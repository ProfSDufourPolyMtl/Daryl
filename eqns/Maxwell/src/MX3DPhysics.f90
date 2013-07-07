      module MX3DPhysicsMod
      use ErrorMod
      use BlasAddonsMod

      implicit none 
!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type :: MXPhysicsData
      private
! DONNEES PHYSIQUES DU PROBLEME
! PERMEABILITE
      character(len=16)                         :: muType       = ''
      double precision                          :: mu           = 0.0d0
      
! DENSITE DE CHARGE
      character(len=16)                         :: rhoType      = ''
      double precision                          :: rho          = 0.0d0

! PERMITIVITE  
      character(len=16)                         :: epsType      = '' 
      double precision                          :: eps          = 0.0d0


! GESTION D'INITIALISATION 
      logical                                   :: INITIALIZED  =.false.
      end type MXPhysicsData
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
      subroutine MXPhysicsInitialize
     &  (
     &  PD, muType, mu, rhoType, rho, epsType, eps, err
     &  )
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)        :: PD
      character(len=*), intent(in)              :: muType
      double precision, intent(in)              :: mu
      character(len=*), intent(in)              :: rhoType
      double precision, intent(in)              :: rho
      character(len=*), intent(in)              :: epsType
      double precision, intent(in)              :: eps
      integer, intent(out)                      :: err
      
! INITIALISATION
      PD%muType      = muType
      PD%mu          = mu
      PD%rhoType     = rhoType 
      PD%rho         = rho
      PD%epsType     = epsType
      PD%eps         = eps     
      PD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine MXPhysicsInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMXPhysicsInitialized(PD)
      implicit none
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD

      isMXPhysicsInitialized = PD%INITIALIZED
      return
      end function isMXPhysicsInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPhysicsFinalize(PD, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(out)                            :: err 

! INITIALISATION
      PD%muType      = ''
      PD%mu          = 0.0d0
      PD%rhoType     = '' 
      PD%rho         = 0.0d0
      PD%epsType     = ''
      PD%eps         = 0.0d0
      PD%INITIALIZED = .false.     

      err = OK()
      return
      end subroutine MXPhysicsFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPermeability(PD, n, muk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      double precision, dimension(:,:,:), intent(out) :: muk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k     

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Permeability')
         return
      endif

! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%muType))
      case('CONSTANT')
         do k = 1, n
            muk(1,1,k) = PD%mu
            muk(2,1,k) = 0.0d0
            muk(3,1,k) = 0.0d0
            
            muk(1,2,k) = 0.0d0
            muk(2,2,k) = PD%mu
            muk(3,2,k) = 0.0d0            
            
            muk(1,3,k) = 0.0d0
            muk(2,3,k) = 0.0d0
            muk(3,3,k) = PD%mu           
         enddo
         err = OK()

      case default
         muk(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'MXPermeability')
        return
      end select

      return
      end subroutine MXPermeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DMXPermeability(PD, m, n, dmuk, dU, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      double precision, dimension(:,:,:,:), intent(out)  :: dmuk
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DMXPermeability')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%muType))
      case('CONSTANT')
         dmuk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

      case default 
         dmuk(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DMXPermeability')
         return
      end select

      return
      end subroutine DMXPermeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXResistivity(PD, n, rhok, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      double precision, dimension(:,:,:), intent(out) :: rhok
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k     

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'MXResistivity')
         return
      endif

! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%rhoType))
      case('CONSTANT')
         do k = 1, n
            rhok(1,1,k) = PD%rho
            rhok(2,1,k) = 0.0d0
            rhok(3,1,k) = 0.0d0
            
            rhok(1,2,k) = 0.0d0
            rhok(2,2,k) = PD%rho
            rhok(3,2,k) = 0.0d0            
            
            rhok(1,3,k) = 0.0d0
            rhok(2,3,k) = 0.0d0
            rhok(3,3,k) = PD%rho           
         enddo
         err = OK()

      case default
         rhok(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'MXResistivity')
        return
      end select

      return
      end subroutine MXResistivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DMXResistivity(PD, m, n, drhok, dU, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      double precision, dimension(:,:,:,:), intent(out)  :: drhok
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DMXResistivity')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%rhoType))
      case('CONSTANT')
         drhok(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

      case default 
         drhok(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DMXResistivity')
         return
      end select

      return
      end subroutine DMXResistivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPermitivity(PD, n, epsk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: n
      double precision, dimension(:,:,:), intent(out) :: epsk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k     

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'MXPermitivity')
         return
      endif

! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%epsType))
      case('CONSTANT')
         do k = 1, n
            epsk(1,1,k) = PD%eps
            epsk(2,1,k) = 0.0d0
            epsk(3,1,k) = 0.0d0
            
            epsk(1,2,k) = 0.0d0
            epsk(2,2,k) = PD%eps
            epsk(3,2,k) = 0.0d0            
            
            epsk(1,3,k) = 0.0d0
            epsk(2,3,k) = 0.0d0
            epsk(3,3,k) = PD%eps           
         enddo
         err = OK()

      case default
         epsk(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'MXPermitivity')
        return
      end select

      return
      end subroutine MXPermitivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DMXPermitivity(PD, m, n, depsk, dU, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      double precision, dimension(:,:,:,:), intent(out)  :: depsk
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DMXPermitivity')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%epsType))
      case('CONSTANT')
         depsk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

      case default 
         depsk(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DMXPermitivity')
         return
      end select

      return
      end subroutine DMXPermitivity
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DPhysicsMod