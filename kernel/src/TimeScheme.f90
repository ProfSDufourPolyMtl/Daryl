      module TimeSchemeMod
      use ErrorMod
      use BlasAddonsMod
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! DONNEES GLOBALES PRIVEES DU MODULE                                   !
!======================================================================!
! LA STRUCTURE EST CONSIDEREE COMME ETANT UN SINGLETON
      type :: TimeSchemeData
      character(len=8), private                 :: NORMTYPE     ='WEIRD'
      double precision, private                 :: DT0          = 0.1d0
      double precision, private                 :: DT1          = 0.1d0
      double precision, private                 :: DT           = 0.1d0
      double precision, private                 :: DTTOL        = 0.1d0
      double precision, private                 :: U0           = 1.0d0

      double precision, private                 :: DTTOLSUM     = 0.0d0
      integer, private                          :: NBDTTOL      = 0.0d0

! GESTION D'INITIALISATION
      logical, private                          :: INITIALIZED  =.false.
      end type TimeSchemeData

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
      private                                   :: ABDF2Norm

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemeInitialize(TSD, ddt0, ddt1, ddtTol, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)       :: TSD
      double precision,intent(in)               :: ddt0
      double precision,intent(in)               :: ddt1
      double precision,intent(in)               :: ddtTol
      integer, intent(out)                      :: err

! VERIFICATION 
      if(TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'TimeIntInitialize')
         return
      endif

      if(ddt0 <= 0.0d0 .or. ddt1 <=0.0d0 .or. ddtTol <= 0.0d0) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TimeSchemeInitialize')
         return
      endif

! INITIALISATION
      TSD%DT0   = ddt0
      TSD%DT1   = ddt1
      TSD%DT    = ddt0
      TSD%DTTOL = ddtTol

      TSD%DTTOLSUM = 0.0D0
      TSD%NBDTTOL  = 0

      TSD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine TimeSchemeInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isTimeSchemeInitialized(TSD)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)       :: TSD

      isTimeSchemeInitialized = TSD%INITIALIZED
      return
      end function isTimeSchemeInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemeFinalize(TSD, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)       :: TSD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. TSD%INITIALIZED) then
         err = OK()
         return
      endif 

      TSD%INITIALIZED = .false.
      err = OK()
      return
      end subroutine TimeSchemeFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeDiff
     &  (
     &  TSD, N, G, Gi, Gii, Giii, Giv, TimeScheme, dGdt, ddt, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)             :: TSD
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(in)      :: G
      double precision, dimension(:), intent(in)      :: Gi
      double precision, dimension(:), intent(in)      :: Gii
      double precision, dimension(:), intent(in)      :: Giii
      double precision, dimension(:), intent(in)      :: Giv
      character(len=*), intent(in)                    :: TimeScheme
      double precision, dimension(:), intent(out)     :: dGdt
      double precision, intent(out)                   :: ddt
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      double precision                          :: invDT
      double precision                          :: dt0dt1
      double precision                          :: dt1dt0
      double precision                          :: alpha
      double precision                          :: beta

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         dGdt = 0.0d0
         ddt  = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err,'TimeDiff')
         return
      endif

      if(N <= 0)then
         dGdt = 0.0d0
         ddt  = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err,'TimeDiff')
         return
      endif

! APPLICATION DU SHEMA D'INTEGRATION EN TEMPS
      select case(trim(TimeScheme))
      case('EULER')
         ddt   = TSD%DT
         invDT = 1.0d0/ddt

         call DCOPY(N, G, 1, DGDT, 1)
         call DAXPY(N, -1.0d0, Gi, 1, DGDT, 1)
         call DSCAL(N, invDT, DGDT, 1)

         err   = OK()

      case('IMR')
         ddt   = TSD%DT/2.0d0
         invDT = 1.0d0/ddt

         call DCOPY(N, G, 1, DGDT, 1)
         call DAXPY(N, -1.0d0, Gi, 1, DGDT, 1)
         call DSCAL(N, invDT, DGDT, 1)

         err   = OK()

      case('BDF2')
         ddt   = 2.0d0*TSD%DT/3.0d0
         invDT = 1.0d0/ddt
         alpha = 4.0d0/3.0d0
         beta  = 1.0d0/3.0d0

         call DCOPY(N, G, 1, DGDT, 1)
         call DAXPY(N, -alpha, Gi, 1, DGDT, 1)
         call DAXPY(N, beta, Gii, 1, DGDT, 1)
         call DSCAL(N, invDT, DGDT, 1)

         err   = OK()
         
      case('BDF3')
         ddt   = 6.0d0*TSD%DT/11.0d0
         invDT = 1.0d0/ddt

         call DCOPY(N, G, 1, DGDT, 1)
         call DAXPY(N, -18.0d0/11.0d0, Gi, 1, DGDT, 1)
         call DAXPY(N,   9.0d0/11.0d0, Gii, 1, DGDT, 1)
         call DAXPY(N,  -2.0d0/11.0d0, Giii, 1, DGDT, 1)
         call DSCAL(N, invDT, DGDT, 1)

         err   = OK()         
         
      case('BDF4')
         ddt   = 12.0d0*TSD%DT/25.0d0
         invDT = 1.0d0/ddt

         call DCOPY(N, G, 1, DGDT, 1)
         call DAXPY(N, -48.0d0/25.0d0, Gi, 1, DGDT, 1)
         call DAXPY(N,  36.0d0/25.0d0, Gii, 1, DGDT, 1)
         call DAXPY(N, -16.0d0/25.0d0, Giii, 1, DGDT, 1)
         call DAXPY(N,   3.0d0/25.0d0, Giv, 1, DGDT, 1)
         call DSCAL(N, invDT, DGDT, 1)

         err   = OK()

      case('ABDF2')
         dt0dt1 = TSD%DT0/TSD%DT1
         dt1dt0 = TSD%DT1/TSD%DT0
         ddt    = TSD%DT0+TSD%DT1
         ddt    = ddt/(2.0D0 + dt0dt1)
         invDT  = 1.0d0/ddt
         alpha  = (2.0d0 + dt0dt1 + dt1dt0)/(2.0D0 + dt0dt1)
         beta   = dt1dt0/(2.0D0 + dt0dt1)

         call DCOPY(N, G, 1, DGDT, 1)
         call DAXPY(N, -alpha, Gi, 1, DGDT, 1)
         call DAXPY(N, beta, Gii, 1, DGDT, 1)
         call DSCAL(N, invDT, DGDT, 1)

         err   = OK()

      case default 
         DGDT = 0.0d0
         ddt  = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err,'TimeDiff')
      end select

      err = OK()
      return
      end subroutine TimeDiff
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalUp(TSD, N, U, Ui, Uii, Uiii, Uiv, Up, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)             :: TSD
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:), intent(in)      :: Ui
      double precision, dimension(:), intent(in)      :: Uii
      double precision, dimension(:), intent(in)      :: Uiii
      double precision, dimension(:), intent(in)      :: Uiv
      double precision, dimension(:), intent(out)     :: Up
      integer, intent(out)                            :: err

! VARIABLE(S) 
      double precision                          :: ddum
      double precision                          :: alpha 
      double precision                          :: beta
      double precision                          :: gamma

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         Up = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err,'evalUp')
         stop
      endif

! CALCUL DE Up POUR BDF2 ADAPTATIF
      call TimeDiff(TSD,N,U,Ui,Uii,Uiii,Uiv,'ABDF2',Up,ddum,err)
      if(err /= OK()) return
      
      alpha = (1.0d0 + TSD%DT1/TSD%DT0)*TSD%DT1
      beta  = (TSD%DT1/TSD%DT0)**2.0d0
      gamma = 1.0d0 - (TSD%DT1/TSD%DT0)**2.0d0

      call DSCAL(N, alpha, Up, 1)
      call DAXPY(N, beta, Ui, 1, Up, 1)
      call DAXPY(N, gamma, U, 1, Up, 1)


      err = OK()
      return
      end subroutine evalUp
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeStepUpdate(TSD, N, Dn, Up, U, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)             :: TSD
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(inout)   :: Dn
      double precision, dimension(:), intent(in)      :: Up
      double precision, dimension(:), intent(in)      :: U
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision                          :: dt0dt1
      double precision                          :: dt1dt0
      double precision                          :: normDn
      double precision                          :: alpha

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'TimeStepUpdate')
         return
      endif

      if(N <= 0)then
         err = FAILURE()
         call WriteErrMessage(err,'TimeStepUpdate')
         return
      endif

! CALCUL DE Up POUR BDF2 ADAPTATIF
      dt0dt1 = TSD%DT0/TSD%DT1
      dt1dt0 = TSD%DT1/TSD%DT0
      alpha  = (1.0d0+dt0dt1)/(2.0d0+dt0dt1+2.0d0*dt1dt0)

      call DCOPY(N, U, 1, Dn, 1)
      call DAXPY(N, -1.0d0, Up, 1, Dn, 1)
      call DSCAL(N, alpha, Dn, 1)

!       normDn = ABDF2Norm(TSD, N, Dn, U, err)


! ON MET A JOURS SEULEMENT SI C'EST NECESSAIRE
      if(normDn > epsilon(1.0d0) .and. TSD%DTTOL > epsilon(1.0d0))then
         TSD%DT0 = TSD%DT1
         TSD%DT1 = TSD%DT0*(TSD%DTTOL/normDn)**(1.0d0/3.0d0)
      endif

! ON VEUT EVITER D'AVOIR UN DT TROP PROCHE DE 0.
!          if(DT1 < MINDT) DT1 = MINDT
!          if(DT1 > MAXDT) DT1 = MAXDT

      TSD%DT  = TSD%DT1

      err = OK()
      return
      end subroutine TimeStepUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function ABDF2Norm(TSD, N, Dn, U, err)
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)             :: TSD
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(in)      :: Dn
      double precision, dimension(:), intent(in)      :: U
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0

! FONCTION
      double precision                          :: DNRM2
      external                                  :: DNRM2

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'ABDF2Norm')
         return
      endif

! CALCUL DE LA NORME 
      select case(trim(TSD%NORMTYPE))
      case('WEIRD')
         ABDF2Norm = 0.0d0
         TSD%U0 = DNRMINF(N,U)
         TSD%U0 = MAX(TSD%U0, 1.0d-8)

         do i =1, N
            ABDF2Norm = ABDF2Norm + (Dn(i)/(ABS(U(i)) + TSD%U0))**2.0d0
         enddo
         ABDF2Norm = SQRT(ABDF2Norm/N)
         err = OK()

      case('STD')
         ABDF2Norm = DNRM2(N, Dn, 1)
         err = OK()

      case default
         ABDF2Norm = 1.0d0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'ABDF2Norm')

      end select

      return 
      end function ABDF2Norm
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getDT0DT1(TSD, ddt0, ddt1, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(in)          :: TSD
      double precision, intent(out)             :: ddt0
      double precision, intent(out)             :: ddt1
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         ddt0 = 0.0d0
         ddt1 = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err,'getDT0DT1')
         return
      endif

      ddt0 = TSD%DT0
      ddt1 = TSD%DT1 

      err = OK()
      return 
      end subroutine getDT0DT1
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine setDT0DT1(TSD, ddt0, ddt1, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)       :: TSD
      double precision, intent(in)              :: ddt0
      double precision, intent(in)              :: ddt1
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'setDT0DT1')
         return
      endif

      if(ddt0 <= 0.0d0 .or. ddt1 <= 0.0d0) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'setDT0DT1')
         return
      endif

      TSD%DT0 = ddt0
      TSD%DT1 = ddt1 

      err = OK()
      return 
      end subroutine setDT0DT1
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemeUpdate
     &  (
     &  TSD, N, timeStep, TimeScheme, Dn, Gp, G, Gi, Gii, Giii, Giv, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)             :: TSD
      integer, intent(in)                             :: N
      integer, intent(in)                             :: timeStep
      character(len=*), intent(in)                    :: TimeScheme
      double precision, dimension(:), intent(inout)   :: Dn
      double precision, dimension(:), intent(inout)   :: Gp
      double precision, dimension(:), intent(inout)   :: G
      double precision, dimension(:), intent(inout)   :: Gi
      double precision, dimension(:), intent(inout)   :: Gii
      double precision, dimension(:), intent(inout)   :: Giii
      double precision, dimension(:), intent(inout)   :: Giv
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'TimeSchemeUpdate1')
         return
      endif

      if(N <= 0)then
         err = FAILURE()
         call WriteErrMessage(err,'TimeSchemeUpdate2')
         return
      endif

! INITIALISATION DES VECTEUR G, Gi, Gii SELON LE SCHEMA EN TEMPS
      if(timeStep == 0) then
         call DCOPY(N ,G, 1, Gi,1)

         if(trim(TimeScheme)=='BDF2' .or. trim(TimeScheme)=='ABDF2'.or.
     &      trim(TimeScheme)=='BDF3' .or. trim(TimeScheme)=='BDF4')then
            call DCOPY(N ,Gi, 1, Gii, 1)
         endif 
         
         if(trim(TimeScheme)=='BDF3' .or. trim(TimeScheme)=='BDF4')then 
            call DCOPY(N ,Gii, 1, Giii, 1)
         endif        
         
         if(trim(TimeScheme)=='BDF4')then 
            call DCOPY(N ,Giii, 1, Giv, 1)
         endif

      else
! MISE A JOUR DES VECTEUR G, Gi, Gii SELON LE SCHEMA EN TEMPS
         select case(trim(TimeScheme))
         case('EULER')
            call DCOPY(N ,G, 1, Gi, 1)

         case('IMR')
            call DSCAL(N, 2.0d0, G, 1)
            call DAXPY(N, -1.0d0, Gi, 1, G, 1)
            call DCOPY(N ,G, 1, Gi, 1)

         case('BDF2')
            call DCOPY(N ,Gi, 1, Gii, 1)
            call DCOPY(N ,G, 1, Gi, 1)
            
         case('BDF3')
            call DCOPY(N ,Gii, 1, Giii, 1)
            call DCOPY(N ,Gi, 1, Gii, 1)
            call DCOPY(N ,G, 1, Gi, 1)   

         case('BDF4')
            call DCOPY(N ,Giii, 1, Giv, 1)
            call DCOPY(N ,Gii, 1, Giii, 1)
            call DCOPY(N ,Gi, 1, Gii, 1)
            call DCOPY(N ,G, 1, Gi, 1)   

         case('ABDF2')
            call DCOPY(N ,Gi, 1, Gii, 1)
            call DCOPY(N ,G, 1, Gi, 1)
         end select
      endif

      err = OK()
      return
      end subroutine TimeSchemeUpdate
 !======================================================================!
!                                                                      !
!======================================================================!  
      subroutine SwitchTimeScheme(TIMESCHEME0, TIMESCHEME, timeStep)
      implicit none 
! ARGUMENTS
      character(len=*), intent(in)           :: TIMESCHEME0
      character(len=*), intent(inout)        :: TIMESCHEME
      integer, intent(in)                    :: timeStep
      
! CORPS DE LA FONCTION 
      if(timeStep == 0)then 
         TIMESCHEME = 'EULER'
         if(trim(TIMESCHEME0) == 'IMR') TIMESCHEME = 'IMR'
                
      elseif(trim(TIMESCHEME0) /= trim(TIMESCHEME))then 
         select case(trim(TIMESCHEME))
         case('EULER')
            if(timeStep >= 1 .and. trim(TIMESCHEME0) == 'ABDF2')then
               TIMESCHEME = 'ABDF2'
               
            elseif(timeStep >= 1 .and. 
     &            (trim(TIMESCHEME0) == 'BDF2' .or. 
     &             trim(TIMESCHEME0) == 'BDF3' .or. 
     &             trim(TIMESCHEME0) == 'BDF4'))then     
               TIMESCHEME = 'BDF2'
            endif
            
         case('BDF2')
            if(timeStep >= 2 .and. 
     &            (trim(TIMESCHEME0) == 'BDF3' .or. 
     &             trim(TIMESCHEME0) == 'BDF4'))then     
               TIMESCHEME = 'BDF3'
            endif
         
         case('BDF3')
            if(timeStep >= 3 .and. trim(TIMESCHEME0) == 'BDF4')then     
               TIMESCHEME = 'BDF4'
            endif        
         end select
      endif
      
!       WRITE(*,*) timeStep, TIMESCHEME, TIMESCHEME0
      
      return
      end subroutine SwitchTimeScheme      
!======================================================================!
!                                                                      !
!======================================================================!
      end module TimeSchemeMod