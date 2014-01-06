      module NS3DViscoelasticMod
      use ErrorMod
      use BlasAddonsMod
      implicit none 
      contains
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NSViscoelasticModelCheck
     &  (
     &  ModelType, eta, etaV, epsV, lambdaV, correction, err
     &  )
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: ModelType
      double precision, dimension(2), intent(inout)   :: eta
      double precision, dimension(2), intent(inout)   :: etaV
      double precision, dimension(2), intent(inout)   :: lambdaV
      double precision, dimension(2), intent(inout)   :: epsV
      logical, intent(inout)                          :: correction
      integer, intent(out)                            :: err

! VARIABLE
      logical                                         :: flag

      correction = .false.
      flag       = .false.

! ACQUISITION ET VERIFICATION DES PARAMETRES DU MODELE
      select case(trim(ModelType))
      case('MAXWELL')
         if(etaV(1)< 0.0d0)    flag = .true.
         if(etaV(2)< 0.0d0)    flag = .true.
         if(lambdaV(1)< 0.0d0) flag = .true.
         if(lambdaV(2)< 0.0d0) flag = .true.

         if(epsV(1) /= 0.0d0)then
          epsV(1) = 0.0d0
          correction = .true.
         endif
         if(epsV(2) /= 0.0d0)then
          epsV(2) = 0.0d0
          correction = .true.
         endif
         if(eta(1) /= 0.0d0)then
          eta(1)  = 0.0d0
          correction = .true.
         endif
         if(eta(2) /= 0.0d0)then
          eta(2)  = 0.0d0
          correction = .true.
         endif

      case('OLDROYD-B')
         if(etaV(1)< 0.0d0)    flag = .true.
         if(etaV(2)< 0.0d0)    flag = .true.
         if(lambdaV(1)< 0.0d0) flag = .true.
         if(lambdaV(2)< 0.0d0) flag = .true.

         if(epsV(1) /= 0.0d0)then
          epsV(1) = 0.0d0
          correction = .true.
         endif
         if(epsV(2) /= 0.0d0)then
          epsV(2) = 0.0d0
          correction = .true.
         endif


      case('PHAN-THIEN-TANNER')
         if(etaV(1)< 0.0d0)    flag = .true.
         if(etaV(2)< 0.0d0)    flag = .true.
         if(epsV(1) < 0.0d0)   flag = .true.
         if(epsV(2) < 0.0d0)   flag = .true.
         if(lambdaV(1)< 0.0d0) flag = .true.
         if(lambdaV(2)< 0.0d0) flag = .true.
         

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'NSViscoelasticModel1')
      end select

      if(flag)then 
        err = INVALID_ARG_ERR()
        call WriteErrMessage(err, 'NSViscoelasticModel2')
      endif

      err = OK()

      return
      end subroutine NSViscoelasticModelCheck
!======================================================================!
!                                                                      !
!======================================================================!
      end module NS3DViscoelasticMod