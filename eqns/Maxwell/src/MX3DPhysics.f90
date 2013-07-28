      module MX3DPhysicsMod
      use ErrorMod
      use BlasAddonsMod
      
      implicit none 
      integer, parameter                        :: MAXPARAM     = 16

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type, private :: PhysicalQuantity
      character(len=16)                         :: PQType
      double precision, dimension(MAXPARAM)     :: PQParam
      end type PhysicalQuantity
!======================================================================!
!                                                                      !
!======================================================================!
      type :: MXPhysicsData
      private
! DONNEES PHYSIQUES DU PROBLEME
! NOMBRE DE MATERIAUX MAX
      integer                                         :: nbMaterial
      
! PERMEABILITE
      type(PhysicalQuantity), dimension(:), pointer   :: mu    => NULL()
      
! DENSITE DE CHARGE
      type(PhysicalQuantity), dimension(:), pointer   :: rho   => NULL()

! PERMITIVITE  
      type(PhysicalQuantity), dimension(:), pointer   :: eps   => NULL()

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
      subroutine MXPhysicsInitialize(PD, nbMaterial, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)        :: PD
      integer, intent(in)                       :: nbMaterial
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: material 
      
! ALLOCATION 
      allocate(PD%mu(nbMaterial+1), stat=err)
      if(err==0) allocate(PD%rho(nbMaterial+1), stat=err)
      if(err==0) allocate(PD%eps(nbMaterial+1), stat=err)
      if(err /=0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'MXPhysicsInitialize')
         return
      endif
      PD%nbMaterial = nbMaterial
      
! INITIALISATION
      do material = 1, PD%nbMaterial
         PD%mu(material)%PQType               = 'CONSTANT'
         PD%mu(material)%PQParam(1:MAXPARAM)  = 1.0d0
         PD%rho(material)%PQType              = 'CONSTANT'
         PD%rho(material)%PQParam(1:MAXPARAM) = 1.0d0
         PD%eps(material)%PQType              = 'CONSTANT'
         PD%eps(material)%PQParam(1:MAXPARAM) = 1.0d0 
      enddo 
      PD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine MXPhysicsInitialize
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine MXPhysicsSet(PD, name, material, PQType , PQParam, err)
      implicit none 
! ARGUMENT
      type(MXPhysicsData), intent(inout)        :: PD
      character(len=*), intent(in)              :: name
      integer, intent(in)                       :: material
      character(len=*), intent(in)              :: PQType
      double precision, dimension(:), intent(in):: PQParam
      integer, intent(out)                      :: err                     
      
! VERIFICATION
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! CORPS DE LA FONCTION      
      select case(trim(name))
      case('MU')         
         PD%mu(material)%PQType               = trim(PQType)
         PD%mu(material)%PQParam(1:MAXPARAM)  = PQParam(1:MAXPARAM)
   
      case('RHO')
         PD%rho(material)%PQType              = trim(PQType)
         PD%rho(material)%PQParam(1:MAXPARAM) = PQParam(1:MAXPARAM)
      
      case('EPS')
         PD%eps(material)%PQType              = trim(PQType)
         PD%eps(material)%PQParam(1:MAXPARAM) = PQParam(1:MAXPARAM)
         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
      end select
         
      err = OK()
      return 
      end subroutine MXPhysicsSet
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
      
! FINALISATION 
      deallocate(PD%mu)
      deallocate(PD%rho)
      deallocate(PD%eps)
      
      nullify(PD%mu)
      nullify(PD%rho)
      nullify(PD%eps)
      
      PD%nbMaterial = 0
      
      PD%INITIALIZED = .false.     

      err = OK()
      return
      end subroutine MXPhysicsFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPermeability(PD, material, n, muk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: material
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
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif
      
! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%mu(material)%PQType))
      case('CONSTANT')
         do k = 1, n
            muk(1,1,k) = PD%mu(material)%PQParam(1)
            muk(2,1,k) = 0.0d0
            muk(3,1,k) = 0.0d0
            
            muk(1,2,k) = 0.0d0
            muk(2,2,k) = PD%mu(material)%PQParam(1)
            muk(3,2,k) = 0.0d0            
            
            muk(1,3,k) = 0.0d0
            muk(2,3,k) = 0.0d0
            muk(3,3,k) = PD%mu(material)%PQParam(1)          
         enddo
         err = OK()

      case default
         muk(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Permeability')
        return
      end select

      return
      end subroutine MXPermeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDPermeability(PD, material, m, n, dmuk, dU, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      double precision, dimension(:,:,:,:), intent(out)  :: dmuk
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DPermeability')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%mu(material)%PQType))
      case('CONSTANT')
         dmuk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

      case default 
         dmuk(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DPermeability')
         return
      end select

      return
      end subroutine MXDPermeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXResistivity(PD, material, n, rhok, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: material
      integer, intent(in)                             :: n
      double precision, dimension(:,:,:), intent(out) :: rhok
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k     

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Resistivity')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%rho(material)%PQType))
      case('CONSTANT')
         do k = 1, n
            rhok(1,1,k) = PD%rho(material)%PQParam(1)
            rhok(2,1,k) = 0.0d0
            rhok(3,1,k) = 0.0d0
            
            rhok(1,2,k) = 0.0d0
            rhok(2,2,k) = PD%rho(material)%PQParam(1)
            rhok(3,2,k) = 0.0d0            
            
            rhok(1,3,k) = 0.0d0
            rhok(2,3,k) = 0.0d0
            rhok(3,3,k) = PD%rho(material)%PQParam(1)           
         enddo
         err = OK()

      case default
         rhok(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Resistivity')
        return
      end select

      return
      end subroutine MXResistivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDResistivity(PD, material, m, n, drhok, dU, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      double precision, dimension(:,:,:,:), intent(out)  :: drhok
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DResistivity')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%rho(material)%PQType))
      case('CONSTANT')
         drhok(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

      case default 
         drhok(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DResistivity')
         return
      end select

      return
      end subroutine MXDResistivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXPermitivity(PD, material, n, epsk, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)              :: PD
      integer, intent(in)                             :: material
      integer, intent(in)                             :: n
      double precision, dimension(:,:,:), intent(out) :: epsk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k     

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'Permitivity')
         return
      endif
      
      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%eps(material)%PQType))
      case('CONSTANT')
         do k = 1, n
            epsk(1,1,k) = PD%eps(material)%PQParam(1)
            epsk(2,1,k) = 0.0d0
            epsk(3,1,k) = 0.0d0
            
            epsk(1,2,k) = 0.0d0
            epsk(2,2,k) = PD%eps(material)%PQParam(1)
            epsk(3,2,k) = 0.0d0            
            
            epsk(1,3,k) = 0.0d0
            epsk(2,3,k) = 0.0d0
            epsk(3,3,k) = PD%eps(material)%PQParam(1)           
         enddo
         err = OK()

      case default
         epsk(1:3,1:3,1:n) = 0.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Permitivity')
        return
      end select

      return
      end subroutine MXPermitivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MXDPermitivity(PD, material, m, n, depsk, dU, err)
      implicit none 
! ARGUMENTS
      type(MXPhysicsData), intent(inout)                 :: PD
      integer, intent(in)                                :: material
      integer, intent(in)                                :: m
      integer, intent(in)                                :: n
      double precision, dimension(:,:,:,:), intent(out)  :: depsk
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'DPermitivity')
         return
      endif

      if(material > PD%nbMaterial)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'MXPhysicsSet')
         return
      endif

! EVALUATION DE LA VISCOSITE
      select case(trim(PD%eps(material)%PQType))
      case('CONSTANT')
         depsk(1:m,1:3,1:3,1:n) = 0.0d0
         err = OK()

      case default 
         depsk(1:m,1:3,1:3,1:n) = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DPermitivity')
         return
      end select

      return
      end subroutine MXDPermitivity
!======================================================================!
!                                                                      !
!======================================================================!
      end module MX3DPhysicsMod