      module NS3DResiduMod
      use ErrorMod
      use BlasAddonsMod
      use ElementMod
      use MeshMod ! DG
      use QuadratureMod
      use NodalInterpolationMod
      use NS3DViscoelasticMod
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
      character(len=8), parameter, private      :: TAUTYPE = 'OPTIMAL'
!      character(len=8), parameter, private      :: TAUTYPE = 'SHAKIB'
!      character(len=8), parameter, private      :: TAUTYPE = 'SHAKIB2'
!      character(len=8), parameter, private      :: TAUTYPE = 'DBLASYMP'
!      character(len=8), parameter, private      :: TAUTYPE = 'CRITIC'

!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: NS3DResiduWorkspace
      private
         double precision,dimension(:),pointer       :: RESIDU  =>NULL()
         double precision,dimension(:,:),pointer     :: VRESIDU =>NULL()
         double precision,dimension(:,:),pointer     :: DVRESIDU=>NULL()
         double precision,dimension(:,:),pointer     :: ETA     =>NULL()
         double precision,dimension(:,:,:),pointer   :: GRADETA =>NULL()
         double precision,dimension(:,:,:,:),pointer :: HESETA  =>NULL()
         double precision,dimension(:), pointer      :: TAU     =>NULL()
         double precision,dimension(:,:,:), pointer  :: d       =>NULL() 
         double precision,dimension(:,:,:), pointer  :: dk      =>NULL()       
         
         logical  :: INITIALIZED = .false.
      end type NS3DResiduWorkspace
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                :: evalTau
      private                                :: evalDelta
      private                                :: evalOmega
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NS3DResiduInitialize(RW,err)
      implicit none 
! ARGUMENT
      type(NS3DResiduWorkspace), intent(inout)  :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(RW%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage(err,'NS3DResiduInitialize')
         return
      endif
      
! CORPS DE LA FONCTION 
      allocate(RW%RESIDU(MAXNBELDOF),stat=err)
      if(err==0) allocate(RW%VRESIDU(MAXNBELDOF,3),stat=err)
      if(err==0) allocate(RW%DVRESIDU(MAXNBELDOF,MAXQUAD),stat=err)
      if(err==0) allocate(RW%ETA(MAXVARDOF,MAXQUAD),stat=err)
      if(err==0) allocate(RW%GRADETA(MAXVARDOF,3,MAXQUAD),stat=err)
      if(err==0) allocate(RW%HESETA(MAXVARDOF,3,3,MAXQUAD),stat=err)
      if(err==0) allocate(RW%TAU(MAXQUAD),stat=err)
      if(err==0) allocate(RW%d(3,3,MAXVARDOF), stat=err)
      if(err==0) allocate(RW%dk(3,3,MAXQUAD), stat=err)
      
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'NS3DResiduInitialize')
         return
      endif

      RW%INITIALIZED = .true.
      err = OK()
      return 
      end subroutine NS3DResiduInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NS3DResiduFinalize(RW,err)
      implicit none 
! ARGUMENT
      type(NS3DResiduWorkspace), intent(inout)  :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(.not. RW%INITIALIZED)then 
         err = OK()
         return
      endif
      
! CORPS DE LA FONCTION 
      deallocate(RW%RESIDU)
      deallocate(RW%VRESIDU)
      deallocate(RW%DVRESIDU)
      deallocate(RW%ETA)
      deallocate(RW%GRADETA)
      deallocate(RW%HESETA)
      deallocate(RW%TAU)
      deallocate(RW%d)
      deallocate(RW%dk)
      
      nullify(RW%RESIDU)
      nullify(RW%VRESIDU)
      nullify(RW%DVRESIDU)
      nullify(RW%ETA)
      nullify(RW%GRADETA)
      nullify(RW%HESETA)
      nullify(RW%TAU)
      nullify(RW%d)
      nullify(RW%dk)
     
      RW%INITIALIZED = .false.
      err = OK()
      return 
      end subroutine NS3DResiduFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PressCont
     &  (
     &  RW, ED, A, U, PhiU, GradPhiU, nbPhiU, P, PhiP, nbPhiP, nbGauss, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:,:), intent(in)    :: PhiP
      integer, intent(in)                             :: nbPhiP
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: l            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0


! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)

! CALCUL DU RW%RESIDU DE PRESSION ET DE CONTINUITE
      do l = 1, nbPhiP
         call DZEROS(3*nbPhiU, RW%RESIDU(1:3*nbPhiU))
! INTEGRATION
         do i = 1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            do k = 1, nbGauss
! RW%RESIDU i
               RW%RESIDU(FINDEX:LINDEX) =
     &         RW%RESIDU(FINDEX:LINDEX) +
     &         PhiP(l,k)*GradPhiU(:,i,k)*weight(k)
            enddo
         enddo
         RW%RESIDU(1:3*nbPhiU) = 
     &   RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A

         CINDEX = POffset + l
         FINDEX = 1
         LINDEX = 3*nbPhiU

         if(buildMat) then
            elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
     &                                  - RW%RESIDU(1:3*nbPhiU)
! SYMETRIE
            elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
     &                                  - RW%RESIDU(1:3*nbPhiU)
         endif 

         elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                        + RW%RESIDU(1:3*nbPhiU)*P(l)
! SYMETRIE
         do n = 1, 3*nbPhiU
            elRHS(CINDEX) = elRHS(CINDEX) + RW%RESIDU(n)*U(n)
         enddo
      enddo

      err = OK()
      return
      end subroutine PressCont
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ConvectionU
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, rhok, nbGauss,  
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: rhok
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! CALCUL dU RW%RESIDU DE CONVECTION EN U
! RW%RESIDU  (U.grad)PhiUn*PhiUm
      do n = 1, nbPhiU
         call DZEROS(nbPhiU,RW%RESIDU(1:nbPhiU))

         do k = 1, nbGauss
! RW%RESIDU
            RW%RESIDU(1:nbPhiU) = 
     &      RW%RESIDU(1:nbPhiU) + 
     &      ( Uk(1,k)*GradPhiU(n,1,k) +
     &        Uk(2,k)*GradPhiU(n,2,k) +
     &        Uk(3,k)*GradPhiU(n,3,k)
     &      )*weight(k)*rhok(k)*PhiU(:,k)
         enddo
         RW%RESIDU(1:nbPhiU)=RW%RESIDU(1:nbPhiU)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiU)
            endif

            elRHS(FINDEX:LINDEX) =
     &      elRHS(FINDEX:LINDEX) -
     &      RW%RESIDU(1:nbPhiU)*U(CINDEX)
         enddo
      enddo


! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      call DConvectionU
     &  (
     &  RW, ED, PhiU, nbPhiU, GradUk, rhok, nbGauss, weight, jac,  
     &  buildMat, diff, elMat, err
     &  ) 

      err = OK()
      return
      end subroutine ConvectionU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DConvectionU
     &  (
     &  RW, ED, PhiU, nbPhiU, GradUk, rhok, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: rhok
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX

! RW%RESIDU (gradj(Ui))PhiUn*PhiUm
      do n = 1, nbPhiU
         do i = 1, 3
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU, i))
         enddo 

! INTEGRATION
         do k = 1, nbGauss
! RW%RESIDU i 
            do j = 1, 3
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = (i-1)*nbPhiU + nbPhiU

                  RW%VRESIDU(FINDEX:LINDEX, j) =
     &            RW%VRESIDU(FINDEX:LINDEX, j) +
     &            rhok(k)*GradUk(i,j,k)*weight(k)*PhiU(n,k)*PhiU(:,k)
               enddo
            enddo 
         enddo
         RW%VRESIDU(1:3*nbPhiU,1:3) =
     &   RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

         do j = 1, 3
            CINDEX = (j-1)*nbPhiU + n

            elMat(1:3*nbPhiU, CINDEX) =
     &      elMat(1:3*nbPhiU, CINDEX) +
     &      RW%VRESIDU(1:3*nbPhiU, j)
         enddo
      enddo

      err = OK()
      return
      end subroutine DConvectionU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Viscous
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, GammaUk, muk, 
     &  dmuk, nbGauss, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: muk
      double precision, dimension(:,:), intent(in)    :: dmuk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! CONSTRUCTION dU TERME VISQUEUX
      do n = 1, nbPhiU
         do i=1, 3
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,i))
         enddo

         do k= 1, nbGauss
! A11
            RW%VRESIDU(1:nbPhiU,1) =
     &      RW%VRESIDU(1:nbPhiU,1) +
     &      (2.0d0*GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*muk(k)

! A21
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,1) =
     &      RW%VRESIDU(FINDEX:LINDEX,1) +
     &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,1,k)*
     &      weight(k)*muk(k)

! A31
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,1) =
     &      RW%VRESIDU(FINDEX:LINDEX,1) +
     &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,1,k)*
     &      weight(k)*muk(k)

! A12
            RW%VRESIDU(1:nbPhiU,2) =
     &      RW%VRESIDU(1:nbPhiU,2) +
     &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,2,k)*
     &      weight(k)*muk(k)

! A22
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,2) =
     &      RW%VRESIDU(FINDEX:LINDEX,2) +
     &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &       2.0d0*GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*muk(k)

! A32
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,2) =
     &      RW%VRESIDU(FINDEX:LINDEX,2) +
     &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,2,k)*
     &      weight(k)*muk(k)

! A13
            RW%VRESIDU(1:nbPhiU,3) =
     &      RW%VRESIDU(1:nbPhiU,3) +
     &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,3,k)*
     &      weight(k)*muk(k)

! A23
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,3) =
     &      RW%VRESIDU(FINDEX:LINDEX,3) +
     &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,3,k)*
     &      weight(k)*muk(k)

! A33
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,3) =
     &      RW%VRESIDU(FINDEX:LINDEX,3) +
     &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &       2.0d0*GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*muk(k)
         enddo
         RW%VRESIDU(1:3*nbPhiU,1:3) =
     &   RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

         if(buildMat) then
            do i =1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(1:3*nbPhiU,CINDEX) = 
     &         elMat(1:3*nbPhiU,CINDEX) + 
     &         RW%VRESIDU(1:3*nbPhiU,i)
            enddo
         endif 

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            elRHS(1:3*nbPhiU) = 
     &      elRHS(1:3*nbPhiU) - 
     &      RW%VRESIDU(1:3*nbPhiU,i)*U(CINDEX)
        enddo
      enddo

! TERME A AJOUTER POUR LA DERIVEE NUMERIQUE
      call DViscous
     &  (
     &  RW, ED, GradPhiU, nbPhiU, GammaUk, dmuk, nbGauss, weight, jac,  
     &  buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine Viscous
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ViscousViscoelasticAlpha
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, GammaUk, muk, 
     &  dmuk, nbGauss, weight, jac, etaV, buildMat, diff, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: muk
      double precision, dimension(:,:), intent(in)    :: dmuk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: etaV
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! ATTENTION : PAR DEFAUT, LE CHOIX DE ALPHA EST LA VISCOSITE ELASTIQUE 
!             QUI SEMBLE LE PARAMETRE OPTIMAL POUR LA VITESSE DE 
!             CONVERGENCE (GUENETTE ET FORTIN, 1994)

! CONSTRUCTION dU TERME VISQUEUX
      do n = 1, nbPhiU
         do i=1, 3
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,i))
         enddo

         do k= 1, nbGauss
! A11
            RW%VRESIDU(1:nbPhiU,1) =
     &      RW%VRESIDU(1:nbPhiU,1) +
     &      (2.0d0*GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*etaV(k)

! A21
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,1) =
     &      RW%VRESIDU(FINDEX:LINDEX,1) +
     &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,1,k)*
     &      weight(k)*etaV(k)

! A31
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,1) =
     &      RW%VRESIDU(FINDEX:LINDEX,1) +
     &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,1,k)*
     &      weight(k)*etaV(k)

! A12
            RW%VRESIDU(1:nbPhiU,2) =
     &      RW%VRESIDU(1:nbPhiU,2) +
     &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,2,k)*
     &      weight(k)*etaV(k)

! A22
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,2) =
     &      RW%VRESIDU(FINDEX:LINDEX,2) +
     &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &       2.0d0*GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*etaV(k)

! A32
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,2) =
     &      RW%VRESIDU(FINDEX:LINDEX,2) +
     &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,2,k)*
     &      weight(k)*etaV(k)

! A13
            RW%VRESIDU(1:nbPhiU,3) =
     &      RW%VRESIDU(1:nbPhiU,3) +
     &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,3,k)*
     &      weight(k)*etaV(k)

! A23
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,3) =
     &      RW%VRESIDU(FINDEX:LINDEX,3) +
     &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,3,k)*
     &      weight(k)*etaV(k)

! A33
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,3) =
     &      RW%VRESIDU(FINDEX:LINDEX,3) +
     &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &       2.0d0*GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*etaV(k)
         enddo
         RW%VRESIDU(1:3*nbPhiU,1:3) =
     &   RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

         if(buildMat) then
            do i =1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(1:3*nbPhiU,CINDEX) = 
     &         elMat(1:3*nbPhiU,CINDEX) + 
     &         RW%VRESIDU(1:3*nbPhiU,i)
            enddo
         endif 

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            elRHS(1:3*nbPhiU) = 
     &      elRHS(1:3*nbPhiU) - 
     &      RW%VRESIDU(1:3*nbPhiU,i)*U(CINDEX)
        enddo
      enddo

! TERME A AJOUTER POUR LA DERIVEE NUMERIQUE
      call DViscousAlpha
     &  (
     &  RW, ED, GradPhiU, nbPhiU, GammaUk, dmuk, nbGauss, weight, jac,  
     &  etaV, buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine ViscousViscoelasticAlpha
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ViscousViscoelastic
     &  (
     &  RW, ED, NITij, Tij, nbPhiTij, PhiTij3D, U, PhiU, GradPhiU,  
     &  nbPhiU, Uk, GradUk, GammaUk, muk, dmuk, nbGauss, weight, jac, 
     &  etaV, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      type(NodalInterp), intent(in)                   :: NITij
      double precision, dimension(:,:,:), intent(in)  :: Tij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:), intent(in)    :: PhiTij3D
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: muk
      double precision, dimension(:,:), intent(in)    :: dmuk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: etaV
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      character(len=16)                         :: type     
      logical                                   :: ISNAN

! ATTENTION : PAR DEFAUT, LE CHOIX DE ALPHA EST LA VISCOSITE ELASTIQUE 
!             QUI SEMBLE LE PARAMETRE OPTIMAL POUR LA VITESSE DE 
!             CONVERGENCE (GUENETTE ET FORTIN, 1994)
      type = 'L2P'

! PROJECTION DE GAMMA(U) : TENSEUR DU TAUX DE DEFORMATION
      do i = 1, 3
        do j = 1, 3
          call L2Projection
     &         (
     &          nbGauss, weight, GammaUk(i,j,1:nbGauss), nbPhiTij,  
     &          PhiTij3D, RW%d(i,j,1:nbPhiTij), err
     &         )      
        enddo
      enddo
      call TensInterpNI(NITij, RW%d, RW%dk, err)
           
      call DZEROS(nbPhiU, RW%RESIDU(1:nbPhiU))

! CONSTRUCTION dU TERME VISQUEUX
      do n = 1, nbPhiU
            do k= 1, nbGauss 
! POUR U1
              RW%RESIDU(n) = RW%RESIDU(n) +
     &                     (
     &          (Tij(1,1,k)-2.0d0*etaV(k)*RW%dk(1,1,k))*GradPhiU(n,1,k)+
     &          (Tij(1,2,k)-2.0d0*etaV(k)*RW%dk(1,2,k))*GradPhiU(n,2,k)+
     &          (Tij(1,3,k)-2.0d0*etaV(k)*RW%dk(1,3,k))*GradPhiU(n,3,k)
     &                     )*weight(k)
! POUR U2
              RW%RESIDU(n+nbPhiU) = RW%RESIDU(n+nbPhiU) +
     &                     (
     &          (Tij(2,1,k)-2.0d0*etaV(k)*RW%dk(2,1,k))*GradPhiU(n,1,k)+
     &          (Tij(2,2,k)-2.0d0*etaV(k)*RW%dk(2,2,k))*GradPhiU(n,2,k)+
     &          (Tij(2,3,k)-2.0d0*etaV(k)*RW%dk(2,3,k))*GradPhiU(n,3,k)
     &                     )*weight(k)
! POUR U3
              RW%RESIDU(n+2*nbPhiU) = RW%RESIDU(n+2*nbPhiU) +
     &                     (
     &          (Tij(3,1,k)-2.0d0*etaV(k)*RW%dk(3,1,k))*GradPhiU(n,1,k)+
     &          (Tij(3,2,k)-2.0d0*etaV(k)*RW%dk(3,2,k))*GradPhiU(n,2,k)+
     &          (Tij(3,3,k)-2.0d0*etaV(k)*RW%dk(3,3,k))*GradPhiU(n,3,k)
     &                     )*weight(k)
            enddo

            RW%RESIDU(n)          = RW%RESIDU(n)*ABS(jac)
            RW%RESIDU(n+nbPhiU)   = RW%RESIDU(n+nbPhiU)*ABS(jac)
            RW%RESIDU(n+2*nbPhiU) = RW%RESIDU(n+2*nbPhiU) *ABS(jac)

       enddo
! TERME A AJOUTER POUR LA DERIVEE NUMERIQUE
!       call DViscous
!      &  (
!      &  RW, ED, GradPhiU, nbPhiU, GammaUk, dmuk, nbGauss, weight, jac,  
!      &  buildMat, diff, elMat, err
!      &  )

      err = OK()
      return
      end subroutine ViscousViscoelastic
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DViscous
     &  (
     &  RW, ED, GradPhiU, nbPhiU, GammaUk, dmuk, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(in)    :: dmuk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0

      double precision                          :: norm1

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! VERIFICATION DE DMUK
      norm1 = 0.0d0
      do n = 1, 3*nbPhiU
         do k = 1, nbGauss
            norm1 = norm1 + ABS(dmuk(n,k))
         enddo 
      enddo 

      if(norm1 == 0.0d0)then 
         err = OK()
         return
      endif 

! INITIALISATION DE gammaUij*GradPhiU POUR TOUT LES 
! POINTS DE Gauss3D. NOTE: gammaUij(k) = gammaUji(k)


! INITIALISATION DE gammaUij*GradPhiU POUR TOUT LES 
! POINTS DE Gauss3D. NOTE: gammaUij(k) = gammaUji(k)
      do k = 1, nbGauss
         call DZEROS(3*nbPhiU, RW%DVRESIDU(1:3*nbPhiU,k))
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RW%DVRESIDU(FINDEX:LINDEX,k) = 
     &      GammaUk(1,i,k)*GradPhiU(1:nbPhiU,1,k) +
     &      GammaUk(2,i,k)*GradPhiU(1:nbPhiU,2,k) +
     &      GammaUk(3,i,k)*GradPhiU(1:nbPhiU,3,k)
         enddo
      enddo

! CONSTRUCTION DU TERME ADDITIONNEL POUR LA DERIVEE DU TERME VISQUEUX
      do n = 1, 3*nbPhiU
         call DZEROS(3*nbPhiU, RW%RESIDU(1:3*nbPhiU))

! INTEGRATION
         do k = 1, nbGauss
            RW%RESIDU(1:3*nbPhiU) = 
     &      RW%RESIDU(1:3*nbPhiU) +
     &      2.0d0*dmuk(n,k)*weight(k)*
     &      RW%DVRESIDU(1:3*nbPhiU,k)
         enddo
         RW%RESIDU(1:3*nbPhiU) = 
     &   RW%RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         elMat(1:3*nbPhiU,n) = 
     &   elMat(1:3*nbPhiU,n) + 
     &   RW%RESIDU(1:3*nbPhiU)
      enddo

      err = OK()
      return
      end subroutine DViscous
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DViscousAlpha
     &  (
     &  RW, ED, GradPhiU, nbPhiU, GammaUk, dmuk, nbGauss, weight, jac, 
     &  etaV, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(in)    :: dmuk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: etaV
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0

      double precision                          :: norm1

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! VERIFICATION DE DMUK
      norm1 = 0.0d0
      do n = 1, 3*nbPhiU
         do k = 1, nbGauss
            norm1 = norm1 + ABS(dmuk(n,k))
         enddo 
      enddo 

      if(norm1 == 0.0d0)then 
         err = OK()
         return
      endif 

! INITIALISATION DE gammaUij*GradPhiU POUR TOUT LES 
! POINTS DE Gauss3D. NOTE: gammaUij(k) = gammaUji(k)


! INITIALISATION DE gammaUij*GradPhiU POUR TOUT LES 
! POINTS DE Gauss3D. NOTE: gammaUij(k) = gammaUji(k)
      do k = 1, nbGauss
         call DZEROS(3*nbPhiU, RW%DVRESIDU(1:3*nbPhiU,k))
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RW%DVRESIDU(FINDEX:LINDEX,k) = 
     &      GammaUk(1,i,k)*GradPhiU(1:nbPhiU,1,k) +
     &      GammaUk(2,i,k)*GradPhiU(1:nbPhiU,2,k) +
     &      GammaUk(3,i,k)*GradPhiU(1:nbPhiU,3,k)
         enddo
      enddo

! CONSTRUCTION DU TERME ADDITIONNEL POUR LA DERIVEE DU TERME VISQUEUX
      do n = 1, 3*nbPhiU
         call DZEROS(3*nbPhiU, RW%RESIDU(1:3*nbPhiU))

! INTEGRATION
         do k = 1, nbGauss
            RW%RESIDU(1:3*nbPhiU) = 
     &      RW%RESIDU(1:3*nbPhiU) +
     &      2.0d0*dmuk(n,k)*weight(k)*
     &      RW%DVRESIDU(1:3*nbPhiU,k)*etaV(k)
         enddo
         RW%RESIDU(1:3*nbPhiU) = 
     &   RW%RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         elMat(1:3*nbPhiU,n) = 
     &   elMat(1:3*nbPhiU,n) + 
     &   RW%RESIDU(1:3*nbPhiU)
      enddo

      err = OK()
      return
      end subroutine DViscousAlpha
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MassU
     &  (
     &  RW, ED, dUdt, PhiU, nbPhiU, invdt, rhok, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dUdt
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, intent(in)                    :: invdt
      double precision, dimension(:), intent(in)      :: rhok
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiU
         call DZEROS(nbPhiU, RW%RESIDU(1:nbPhiU))

         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiU) =
     &      RW%RESIDU(1:nbPhiU) +
     &      rhok(k)*PhiU(n,k)*weight(k)*PhiU(1:nbPhiU,k) 
         enddo 
         RW%RESIDU(1:nbPhiU)=RW%RESIDU(1:nbPhiU)*ABS(jac)

         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiU)*invdt
            endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      RW%RESIDU(1:nbPhiU)*dUdt(CINDEX)
         enddo
      enddo 

      err = OK()
      return
      end subroutine MassU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Coriolis
     &  (
     &  RW, ED, U, PhiU, nbPhiU, Omega, rhok, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: Omega
      double precision, dimension(:), intent(in)      :: rhok
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! RETOUR RAPIDE
      if(MAXVAL(ABS(Omega)) == 0.0d0)then 
         err = OK()
         return
      endif

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiU
         call DZEROS(nbPhiU, RW%RESIDU(1:nbPhiU))

         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiU) =
     &      RW%RESIDU(1:nbPhiU) +
     &      rhok(k)*PhiU(n,k)*PhiU(1:nbPhiU,k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiU)=RW%RESIDU(1:nbPhiU)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            CINDEX = n
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)

            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)

				CINDEX = nbPhiU + n
				FINDEX = 1
				LINDEX = nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)

				FINDEX = 2*nbPhiU + 1
				LINDEX = 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)

				CINDEX = 2*nbPhiU + n
				FINDEX = 1
				LINDEX = nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)

				FINDEX = nbPhiU + 1
				LINDEX = nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
			CINDEX = n
			FINDEX = nbPhiU + 1
			LINDEX = nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			FINDEX = 2*nbPhiU + 1
			LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			CINDEX = nbPhiU + n
			FINDEX = 1
			LINDEX = nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			FINDEX = 2*nbPhiU + 1
			LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			CINDEX = 2*nbPhiU + n
			FINDEX = 1
			LINDEX = nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			FINDEX = 2*nbPhiU + 1
			LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)*U(CINDEX)
      enddo 

      err = OK()
      return
      end subroutine Coriolis
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TransportF
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, F, PhiF, GradPhiF, nbPhiF, GradFk, 
     &  nbGauss, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: GradFk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: FOffset      = 0

! INITIALISATION
      FOffset = getElVarOffset(ED,'F',err)

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

! INTEGRATION
         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiF) = 
     &      RW%RESIDU(1:nbPhiF) +
     &      (Uk(1,k)*GradPhiF(n,1,k) + 
     &       Uk(2,k)*GradPhiF(n,2,k) +
     &       Uk(3,k)*GradPhiF(n,3,k) 
     &      )*weight(k)*PhiF(1:nbPhiF,k)
         enddo
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiF)*F(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      call DTransportF
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, nbGauss, weight,  
     &  jac, buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine TransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DTransportF
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, nbGauss, weight,  
     &  jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: GradFk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: FOffset      = 0

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! INITIALISATION
      FOffset = getElVarOffset(ED,'F',err)

! CALCUL dU RW%RESIDU DE LA DERIVEE DE L'EQUATION DE TRANSPORT
! D(U*Gard(F)*PhiF)/dU
      FINDEX = FOffset + 1
      LINDEX = FOffset + nbPhiF

      do n = 1, nbPhiU
         call DZEROS(nbPhiF, RW%VRESIDU(1:nbPhiF,1))
         call DZEROS(nbPhiF, RW%VRESIDU(1:nbPhiF,2))
         call DZEROS(nbPhiF, RW%VRESIDU(1:nbPhiF,3))
! INTEGRATION
         do k = 1, nbGauss
!RW%RESIDU i
            do i =1, 3
               RW%VRESIDU(1:nbPhiF,i) = 
     &         RW%VRESIDU(1:nbPhiF,i) +
     &         GradFk(i,k)*PhiU(n,k)*weight(k)*
     &         PhiF(1:nbPhiF,k)
            enddo
         enddo
         RW%VRESIDU(1:nbPhiF,1:3) = 
     &   RW%VRESIDU(1:nbPhiF,1:3)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%VRESIDU(1:nbPhiF,i)
         enddo
      enddo

      err = OK()
      return
      end subroutine DTransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MassF
     &  (
     &  RW, ED, dFdt, PhiF, nbPhiF, invdt, nbGauss, weight, jac,
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, dimension(:,:), intent(in)    :: PhiF
      integer, intent(in)                             :: nbPhiF
      double precision, intent(in)                    :: invdt
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: FOffset      = 0

! INITIALISATION
      FOffset = getElVarOffset(ED,'F',err)

! CONSTRUCTION dU TERME DE MASSE
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiF) =
     &      RW%RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*weight(k)*
     &      PhiF(1:nbPhiF,k)
         enddo 
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiF)*invdt
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiF)*dFdt(n)
      enddo

      err = OK()
      return
      end subroutine MassF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ConvectionT
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, T, PhiT, GradPhiT, nbPhiT, GradTk, 
     &  rhoCvk, nbGauss, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:), intent(in)    :: PhiT
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: rhoCvk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(T)*PhiT
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT) +
     &      (Uk(1,k)*GradPhiT(n,1,k) + 
     &       Uk(2,k)*GradPhiT(n,2,k) +
     &       Uk(3,k)*GradPhiT(n,3,k)
     &      )*weight(k)*rhoCvk(k)*PhiT(1:nbPhiT,k)
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      call DConvectionT
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiT, nbPhiT, GradTk, rhoCvk, nbGauss, 
     &  weight, jac, buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine ConvectionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DiffusionT
     &  (
     &  RW, ED, nbPhiU, T, GradPhiT, nbPhiT, GradTk, Ckk, dCkk, nbGauss, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: Ckk
      double precision, dimension(:,:), intent(in)    :: dCkk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CALCUL DU RW%RESIDU DU TERME DE DISSIPATION Gard(T)*GRAD(PhiT)
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT) +
     &      (GradPhiT(n,1,k)*GradPhiT(1:nbPhiT,1,k) + 
     &       GradPhiT(n,2,k)*GradPhiT(1:nbPhiT,2,k) +
     &       GradPhiT(n,3,k)*GradPhiT(1:nbPhiT,3,k)
     &      )*weight(k)*Ckk(k)
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME LINEAIRE, PAS DE TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAUX
      call DDiffusionT
     &  (
     &  RW, ED, nbPhiU, GradPhiT, nbPhiT, GradTk, dCkk, nbGauss, weight,  
     &  jac, buildMat, diff, elMat, err
     &  )
      err = OK()
      return
      end subroutine DiffusionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DDiffusionT
     &  (
     &  RW, ED, nbPhiU, GradPhiT, nbPhiT, GradTk, dCkk, nbGauss, weight,  
     &  jac, buildMat, diff, elMat,err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:,:), intent(in)    :: dCkk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      double precision                          :: norm1

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then 
         err = OK()
         return
      endif

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! VERIFICATION DE DCKK
      norm1 = 0.0d0
      do n = 1, 3*nbPhiU
         do k = 1, nbGauss
            norm1 = norm1 + ABS(dCkk(n,k))
         enddo 
      enddo 

      if(norm1 == 0.0d0)then 
         err = OK()
         return
      endif 

! CALCUL DU RW%RESIDU DU TERME DE DISSIPATION Gard(T)*GRAD(PhiT)
      do n = 1, 3*nbPhiU
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT) +
     &      (GradTk(1,k)*GradPhiT(1:nbPhiT,1,k) + 
     &       GradTk(2,k)*GradPhiT(1:nbPhiT,2,k) +
     &       GradTk(3,k)*GradPhiT(1:nbPhiT,3,k)
     &      )*weight(k)*dCkk(n,k)
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         endif
      enddo

      err = OK()
      return
      end subroutine DDiffusionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DConvectionT
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiT, nbPhiT, GradTk, rhoCvk, nbGauss, 
     &  weight, jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: rhoCvk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

! VERIFICATION 
      if((.not. buildMat) .or. (.not. diff))then 
         err = OK()
         return
      endif

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CALCUL DU RW%RESIDU DE LA DERIVEE DU TERME DE CONVECTION
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,1))
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,2))
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,3))
! INTEGRATION
         do k = 1, nbGauss
!RW%RESIDU i
            do i =1, 3
               RW%VRESIDU(1:nbPhiT,i) = 
     &         RW%VRESIDU(1:nbPhiT,i) +
     &         GradTk(i,k)*PhiU(n,k)*
     &         weight(k)*PhiT(1:nbPhiT,k)*rhoCvk(k)
            enddo
         enddo
         RW%VRESIDU(1:nbPhiT,1:3) = 
     &   RW%VRESIDU(1:nbPhiT,1:3)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%VRESIDU(1:nbPhiT,i)
         enddo
      enddo

      err = OK()
      return
      end subroutine DConvectionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ViscousDissipation
     &  (
     &  RW, ED, GradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, muk, dmuk, 
     &  nbGauss, weight, jac, buildMat, diff, dU, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: muk
      double precision, dimension(:,:), intent(in)    :: dmuk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: TOffset      = 0
      double precision                          :: GammaUijGammaUij

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CALCUL DU RW%RESIDU DE LA DISSIPATION VISQUEUSE
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

      call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))
      do k = 1, nbGauss
         GammaUijGammaUij = 0.0d0

         do i = 1, 3
            GammaUijGammaUij = GammaUijGammaUij 
     &                       + GammaUk(1,i,k)*GammaUk(1,i,k)
     &                       + GammaUk(2,i,k)*GammaUk(2,i,k)
     &                       + GammaUk(3,i,k)*GammaUk(3,i,k)
         enddo 
         
         RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT) 
     &                    + 2.0d0*muk(k)*GammaUijGammaUij
     &                    * PhiT(1:nbPhiT,k)*weight(k)
      enddo 
      RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)*ABS(jac)

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RW%RESIDU(1:nbPhiT)

! DERIVEE DE GATEAUX
      call DViscousDissipation
     &  (
     &  RW, ED, GradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, muk, dmuk,  
     &  nbGauss, weight, jac, buildMat, diff, dU, elMat, elRHS, err
     &  )

      err = OK()
      return
      end subroutine ViscousDissipation
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DViscousDissipation
     &  (
     &  RW, ED, GradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, muk, dmuk, 
     &  nbGauss, weight, jac, buildMat, diff, dU, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: muk
      double precision, dimension(:,:), intent(in)    :: dmuk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

! VERIFICATION 
      if((.not. buildMat) .or. (.not. diff))then 
         err = OK()
         return
      endif

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CALCUL DU RW%RESIDU DE LA DERIVEE DU TERME DE CONVECTION
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

! EVALUATION
      RW%ETA(1,1:nbGauss)                  = 0.0d0
      RW%GRADETA(1:3*nbPhiU,1:3,1:nbGauss) = 0.0d0

! CONSTRUCTION DE GAMMAUIJ:GAMMAPHIUIJ ET DE GAMMAUIJ:GAMMAUIJ.
      do i = 1, 3
         RW%ETA(1,1:nbGauss)= RW%ETA(1,1:nbGauss)
     &                   + GammaUk(1,i,1:nbGauss)*GammaUk(1,i,1:nbGauss)
     &                   + GammaUk(2,i,1:nbGauss)*GammaUk(2,i,1:nbGauss)
     &                   + GammaUk(3,i,1:nbGauss)*GammaUk(3,i,1:nbGauss)

         do k = 1, nbGauss
            RW%GRADETA(1:nbPhiU,i,k) = 
     &      RW%GRADETA(1:nbPhiU,i,k) +
     &      GammaUk(i,1,k)*GradPhiU(1:nbPhiU,1,k) +
     &      GammaUk(i,2,k)*GradPhiU(1:nbPhiU,2,k) + 
     &      GammaUk(i,3,k)*GradPhiU(1:nbPhiU,3,k)
         enddo
      enddo

! CALCUL DU RW%RESIDU DE LA DERIVEE DE GATEAU DE LA DISSIPATION VISQUEUSE
      do n = 1,nbPhiU
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,1))
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,2))
         call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,3))

         do k = 1, nbGauss
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n 
               RW%VRESIDU(1:nbPhiT,i) = 
     &         RW%VRESIDU(1:nbPhiT,i) +
     &         (2.0d0*dmuk(CINDEX,k)*RW%ETA(1,k) +
     &          4.0d0*muk(k)*RW%GRADETA(n,i,k))  *
     &          PhiT(1:nbPhiT,k)*weight(k)
            enddo
         enddo 
         RW%VRESIDU(1:nbPhiT,1:3) = RW%VRESIDU(1:nbPhiT,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) - 
     &      RW%VRESIDU(1:nbPhiT,i)
         enddo
      enddo 

      err = OK()
      return
      end subroutine DViscousDissipation
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MassT
     &  (
     &  RW, ED, dTdt, PhiT, nbPhiT, rhoCvk, invdt, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dTdt
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:), intent(in)      :: rhoCvk
      double precision, intent(in)                    :: invdt
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CONSTRUCTION dU TERME DE MASSE
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiT) =
     &      RW%RESIDU(1:nbPhiT) +
     &      rhoCvk(k)*PhiT(n,k)*weight(k)*PhiT(1:nbPhiT,k)
         enddo 
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         CINDEX = TOffset + n
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiT)*invdt
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiT)*dTdt(n)
      enddo

      err = OK()
      return
      end subroutine MassT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Force
     &  (
     &  RW, ED, PhiU, nbPhiU, Forcek, DForcek, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:,:,:), intent(in)  :: DForcek
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF = getVarNBELDOF(ED,'', err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbGauss
         norm1 = norm1 
     &         + ABS(Forcek(1,k))
     &         + ABS(Forcek(2,k))
     &         + ABS(Forcek(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:3*nbPhiU) = 0.0d0

      do k = 1, nbGauss
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RW%RESIDU(FINDEX:LINDEX) = 
     &      RW%RESIDU(FINDEX:LINDEX) +
     &      Forcek(i,k)*weight(k)*PhiU(1:nbPhiU,k)
         enddo
      enddo
      RW%RESIDU(1:3*nbPhiU) = RW%RESIDU(1:3*nbPhiU)*ABS(jac)
      elRHS(1:3*nbPhiU)  = elRHS(1:3*nbPhiU) 
     &                   + RW%RESIDU(1:3*nbPhiU)

!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(nbGauss,DForcek(1,n,1:nbGauss))
            normInf = normInf + DNRMINF(nbGauss,DForcek(2,n,1:nbGauss))
            normInf = normInf + DNRMINF(nbGauss,DForcek(3,n,1:nbGauss))

            if(normInf > 0.0d0)then
               RW%RESIDU(1:3*nbPhiU) = 0.0d0
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = i*nbPhiU
                  do k = 1, nbGauss
                     RW%RESIDU(FINDEX:LINDEX) = 
     &               RW%RESIDU(FINDEX:LINDEX) +
     &               DForcek(i,n,k)*PhiU(1:nbPhiU,k)*weight(k)
                  enddo 
               enddo 
               RW%RESIDU(1:3*nbPhiU)  = RW%RESIDU(1:3*nbPhiU)*ABS(jac)
               elMat(1:3*nbPhiU,n) = elMat(1:3*nbPhiU,n) 
     &                             - RW%RESIDU(1:3*nbPhiU)
            endif
         enddo 
      endif 
      err = OK()
      return
      end subroutine Force
!======================================================================!
!                                                                      !
!======================================================================!


!----------------------------------------------------------------------!
!                     RW%RESIDUS DE STABILISATION                         !
!----------------------------------------------------------------------!


!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGPress
     &  (
     &  RW, ED, A, PhiU, GradPhiU, nbPhiU, P, GradPhiP, nbPhiP, Uk,  
     &  GradPk, nu, nbGauss, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:,:,:), intent(in)  :: GradPhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:), intent(in)    :: GradPk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: l            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0

! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)
      enddo 

! CONSTRUCTION DU BLOC DE STABILISATION POUR RW%TAU(U*GRAD)PHIU
      do l = 1, nbPhiP
         call DZEROS(3*nbPhiU, RW%RESIDU(1:3*nbPhiU))

         do k = 1, nbGauss
            do i = 1, 3
               FINDEX = (i-1)*nbPhiU + 1
               LINDEX = i*nbPhiU
! RW%RESIDU i
               RW%RESIDU(FINDEX:LINDEX) =
     &         RW%RESIDU(FINDEX:LINDEX) +
     &         GradPhiP(l,i,k)*RW%TAU(k)*RW%ETA(1:nbPhiU,k)*weight(k)
            enddo 
         enddo
         RW%RESIDU(1:3*nbPhiU) = 
     &   RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A

         CINDEX = POffset + l
         FINDEX = 1
         LINDEX = 3*nbPhiU

         if(buildMat) then
            elMat(FINDEX:LINDEX,CINDEX) =
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:3*nbPhiU)
         endif 

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:3*nbPhiU) * P(l)
      enddo 

! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(diff .and. buildMat)then
         do n = 1, nbPhiU
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,3))
! INTEGRATION
            do k = 1, nbGauss
               RW%TAU = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)

               do i = 1, 3
                  do j = 1 ,3 
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX = j*nbPhiU
                     RW%VRESIDU(FINDEX:LINDEX,i) = 
     &               RW%VRESIDU(FINDEX:LINDEX,i) +
     &               GradPk(j,k)*PhiU(n,k)*
     &               GradPhiU(1:nbPhiU,i,k)*
     &               RW%TAU(k)*weight(k)
                  enddo
               enddo 
            enddo
            RW%VRESIDU(1:3*nbPhiU,:) = 
     &      RW%VRESIDU(1:3*nbPhiU,:)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(1:3*nbPhiU, CINDEX) = 
     &         elMat(1:3*nbPhiU, CINDEX) +
     &         RW%VRESIDU(1:3*nbPhiU,i)
            enddo
         enddo
      endif

      err = OK()
      return
      end subroutine SUPGPress
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GLSDWPress
     &  (
     &  RW, ED, A, HESETAU, nbPhiU, P, GradPhiP, nbPhiP, Uk, nu,  
     &  nbGauss, weight, jac, elDim, buildMat, diff, elMat, elRHS, 
     &  DWGLS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:,:,:,:), intent(in):: HESETAU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:,:,:), intent(in)  :: GradPhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      character(len=*), intent(in)                    :: DWGLS
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: l            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0

! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)

! PREPARATION DE DivGradPhiU
      RW%HESETA(1:nbPhiU,1:3,1:3,1:nbGauss)=
     & HESETAU(1:nbPhiU,1:3,1:3,1:nbGauss)

      RW%ETA(1:nbPhiU,1:nbGauss) = RW%HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         RW%HESETA(1:nbPhiU,i,i,1:nbGauss) = 
     &   RW%HESETA(1:nbPhiU,i,i,1:nbGauss) + RW%ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! LE TERME DE STABILISATION 
      do l = 1, nbPhiP 
         call DZEROS(3*nbPhiU, RW%RESIDU(1:3*nbPhiU))

          do k = 1, nbGauss
            do i = 1, 3
               FINDEX = (i-1)*nbPhiU + 1
               LINDEX =     i*nbPhiU

               RW%RESIDU(FINDEX:LINDEX) = 
     &         RW%RESIDU(FINDEX:LINDEX) +
     &         RW%TAU(k)*nu*weight(k)*
     &         (GradPhiP(l,1,k)*
     &          RW%HESETA(1:nbPhiU,1,i,k)+
     &          GradPhiP(l,2,k)*
     &          RW%HESETA(1:nbPhiU,2,i,k)+
     &          GradPhiP(l,3,k)*
     &          RW%HESETA(1:nbPhiU,3,i,k))
            enddo
         enddo 
         RW%RESIDU(1:3*nbPhiU) = 
     &   RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A

! AJOUT AU SYSTEME ELEMENTAIRE
         FINDEX = 1
         LINDEX = 3*nbPhiU
         CINDEX = POffset + l

         if(trim(DWGLS) == 'DW')then 
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) -
     &         RW%RESIDU(FINDEX:LINDEX)
            endif

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &      RW%RESIDU(FINDEX:LINDEX)*P(l)
         else
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(FINDEX:LINDEX)
            endif

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) -
     &      RW%RESIDU(FINDEX:LINDEX)*P(l)
         endif
      enddo

      err = OK()
      return
      end subroutine GLSDWPress
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PSPGPress
     &  (
     &  RW, ED, A, P, GradPhiP, nbPhiP, Uk, nu, nbGauss, weight, jac, 
     &  elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:,:,:), intent(in)  :: GradPhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: l            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0

! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! CONSTRUCTION DU BLOC DE STABILISATION POUR -RW%TAU*GRAD(PHIP)
      FINDEX = POffset + 1
      LINDEX = POffset + nbPhiP
      do l = 1, nbPhiP
         call DZEROS(nbPhiP, RW%RESIDU(1:nbPhiP))

         do k = 1, nbGauss
! RW%RESIDU i
            RW%RESIDU(1:nbPhiP) =
     &      RW%RESIDU(1:nbPhiP) +
     &      (GradPhiP(l,1,k)*GradPhiP(1:nbPhiP,1,k) + 
     &       GradPhiP(l,2,k)*GradPhiP(1:nbPhiP,2,k) + 
     &       GradPhiP(l,3,k)*GradPhiP(1:nbPhiP,3,k))*
     &       RW%TAU(k)*weight(k) 
         enddo
         RW%RESIDU(1:nbPhiP)=RW%RESIDU(1:nbPhiP)*ABS(jac)*A

         CINDEX = POffset + l

         if(buildMat) then
            elMat(FINDEX:LINDEX,CINDEX) =
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      RW%RESIDU(1:nbPhiP)
         endif 

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) +
     &   RW%RESIDU(1:nbPhiP) * P(l)
      enddo 

      err = OK()
      return
      end subroutine PSPGPress
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GradDivStab
     &  (
     &  RW, ED, A, U, GradPhiU, nbPhiU, Uk, nu, nbGauss, weight, jac,  
     &  elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! INITIALISATION

! EVALUATION DE DELTA
      do k = 1, nbGauss
         RW%TAU(k) = evalDelta(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! CONSTRUCTION DU BLOC DE STABILISATION GRAD-DIV
      do n = 1, nbPhiU
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,3))
! INTEGRATION
         do k = 1, nbGauss
            do i = 1, 3
               do j =1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX = j*nbPhiU

                  RW%VRESIDU(FINDEX:LINDEX,i) = 
     &            RW%VRESIDU(FINDEX:LINDEX,i) +
     &            RW%TAU(k)*GradPhiU(n,i,k)*
     &            GradPhiU(1:nbPhiU,j,k)*weight(k)
               enddo
            enddo 
         enddo 
         RW%VRESIDU(1:3*nbPhiU,:) = 
     &   RW%VRESIDU(1:3*nbPhiU,:)*ABS(jac)*A

         FINDEX = 1
         LINDEX = 3*nbPhiU

         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(buildMat)then
               elmat(FINDEX:LINDEX,CINDEX) = 
     &         elmat(FINDEX:LINDEX,CINDEX) +
     &         RW%VRESIDU(FINDEX:LINDEX,i)
            endif 

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) -
     &      RW%VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
         enddo
      enddo 

      err = OK()
      return
      end subroutine GradDivStab
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGConvectionU
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, rhok, nu,  
     &  nbGauss, weight,jac, elDim, buildMat, diff, dU, elMat, elRHS, 
     &  UNI, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: rhok
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      type(NodalInterp), intent(in)                   :: UNI
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

      double precision                          :: invdU        = 0.0d0


      double precision, dimension(3,3)          :: GradUkpdUn   = 0.0d0
      double precision, dimension(3,3)          :: GradUkmdUn   = 0.0d0

      double precision, dimension(3)            :: UkpdUn       = 0.0d0
      double precision, dimension(3)            :: UkmdUn       = 0.0d0

! INITIALISATION
      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION AVEC RW%TAU*(U.GRAD)PHIU
      do n = 1, nbPhiU
         call DZEROS(nbPhiU,RW%RESIDU(1:nbPhiU))

         do k = 1, nbGauss
! RW%RESIDU
            RW%RESIDU(1:nbPhiU) = 
     &      RW%RESIDU(1:nbPhiU) +
     &      RW%ETA(n,k)*RW%ETA(1:nbPhiU,k)*RW%TAU(k)*weight(k)*rhok(k)
         enddo
         RW%RESIDU(1:nbPhiU)=RW%RESIDU(1:nbPhiU)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX =     i*nbPhiU

            if(buildMat .and. .not. diff)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiU)
            endif

            elRHS(FINDEX:LINDEX) =
     &      elRHS(FINDEX:LINDEX) -
     &      RW%RESIDU(1:nbPhiU)*U(CINDEX)
         enddo
      enddo

! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff) then
         invdU = 1.0d0/dU

! DERIVEE NUMERIQUE DU TERME AVEC RW%TAU(U.GRAD)U
         do n = 1, 3*nbPhiU
            call DZEROS(3*nbPhiU,RW%RESIDU(1:3*nbPhiU))
            do k = 1, nbGauss
! VARIATION A DROITE DU GRADIENT
               call VectShiftNIGrad
     &         (
     &         UNI, dU, GradUk(1:3,1:3,k), n, k, GradUkpdUn, err
     &         )
 
! VARIATION A GAUCHE DU GRADIENT
               call VectShiftNIGrad
     &         (
     &         UNI, -dU, GradUk(1:3,1:3,k), n, k, GradUkmdUn, err
     &         )

! VARIATION A DROITE DE U
               call VectShiftNI
     &         (
     &         UNI, dU, Uk(1:3,k), n, k, UkpdUn, err
     &         )

! VARIATION A GAUCHE DE U
               call VectShiftNI
     &         (
     &         UNI, -dU, Uk(1:3,k), n, k, UkmdUn, err
     &         )

! RW%RESIDU
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = i*nbPhiU

                  RW%RESIDU(FINDEX:LINDEX) = 
     &            RW%RESIDU(FINDEX:LINDEX) + 
     &            ((UkpdUn(1)*GradUkpdUn(i,1) +
     &              UkpdUn(2)*GradUkpdUn(i,2) +
     &              UkpdUn(3)*GradUkpdUn(i,3)
     &             )*
     &             (UkpdUn(1)*GradPhiU(1:nbPhiU,1,k) +
     &              UkpdUn(2)*GradPhiU(1:nbPhiU,2,k) +
     &              UkpdUn(3)*GradPhiU(1:nbPhiU,3,k)
     &             ) -
     &             (UkmdUn(1)*GradUkmdUn(i,1) +
     &              UkmdUn(2)*GradUkmdUn(i,2) +
     &              UkmdUn(3)*GradUkmdUn(i,3)
     &             )*
     &             (UkmdUn(1)*GradPhiU(1:nbPhiU,1,k) +
     &              UkmdUn(2)*GradPhiU(1:nbPhiU,2,k) +
     &              UkmdUn(3)*GradPhiU(1:nbPhiU,3,k)
     &             ))*
     &            RW%TAU(k)*weight(k)*rhok(k)*0.5d0*invdU
               enddo 
            enddo
            RW%RESIDU(1:3*nbPhiU) = 
     &      RW%RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
            elMat(1:3*nbPhiU,n) = 
     &      elMat(1:3*nbPhiU,n) +
     &      RW%RESIDU(1:3*nbPhiU)
         enddo
      endif

      err = OK()
      return
      end subroutine SUPGConvectionU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GLSDWConvectionU
     &  (
     &  RW, ED, U, PhiU, GradPhiU, HESETAU, nbPhiU, Uk, GradUk, rhok,   
     &  nu, nbGauss, weight,jac, elDim, buildMat, diff, DWGLS, elMat,  
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      double precision, dimension(:,:,:,:), intent(in):: HESETAU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: rhok
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      character(len=*), intent(in)                    :: DWGLS
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! INITIALISATION

! PREPARATION DE DivGradPhiU
      RW%HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HESETAU(1:nbPhiU,1:3,1:3,1:nbGauss)

      RW%ETA(1:nbPhiU,1:nbGauss) = RW%HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         RW%HESETA(1:nbPhiU,i,i,1:nbGauss) = 
     &   RW%HESETA(1:nbPhiU,i,i,1:nbGauss) + RW%ETA(1:nbPhiU,1:nbGauss)
      enddo

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION
      do n = 1, nbPhiU 
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,3))

         do k = 1, nbGauss
! Aji
            do i = 1, 3
               do j = 1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX =     j*nbPhiU

                  RW%VRESIDU(FINDEX:LINDEX,i) = 
     &            RW%VRESIDU(FINDEX:LINDEX,i) +
     &            RW%TAU(k)*rhok(k)*nu*weight(k)*RW%ETA(n,k)*
     &            RW%HESETA(1:nbPhiU,j,i,k)
               enddo
            enddo
         enddo 
         RW%VRESIDU(1:3*nbPhiU,1:3) = 
     &   RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
         FINDEX = 1
         LINDEX = 3*nbPhiU
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(trim(DWGLS) == 'DW')then 
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) -
     &            RW%VRESIDU(FINDEX:LINDEX,i)
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) +
     &         RW%VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
            else
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) +
     &            RW%VRESIDU(FINDEX:LINDEX,i)
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
            endif
         enddo
      enddo

! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
         do n = 1, nbPhiU 
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,3))

            do k = 1, nbGauss
! Aji
               do i = 1, 3
                  do j = 1, 3
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX =     j*nbPhiU

                     RW%VRESIDU(FINDEX:LINDEX,i) = 
     &               RW%VRESIDU(FINDEX:LINDEX,i) +
     &               RW%TAU(k)*nu*rhok(k)*
     &               weight(k)*PhiU(n,k)*
     &               (GradUk(1,i,k)*
     &                RW%HESETA(1:nbPhiU,j,1,k) +
     &                GradUk(2,i,k)*
     &                RW%HESETA(1:nbPhiU,j,2,k) +
     &                GradUk(3,i,k)*
     &                RW%HESETA(1:nbPhiU,j,3,k))
                  enddo
               enddo
            enddo 
            RW%VRESIDU(1:3*nbPhiU,1:3) = 
     &      RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
            FINDEX = 1
            LINDEX = 3*nbPhiU
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               if(trim(DWGLS) == 'DW')then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) -
     &            RW%VRESIDU(FINDEX:LINDEX,i)
               else
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) +
     &            RW%VRESIDU(FINDEX:LINDEX,i)
               endif
            enddo
         enddo
      endif

      err = OK()
      return
      end subroutine GLSDWConvectionU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PSPGConvectionU
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, GradPhiP, nbPhiP, Uk, GradUk, 
     &  rhok, nu, nbGauss, weight,jac, elDim, buildMat, diff, dU, 
     &  elMat, elRHS, UNI, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: rhok
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      type(NodalInterp), intent(in)                   :: UNI
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0

      double precision                          :: invdU        = 0.0d0

      double precision, dimension(3,3)          :: GradUkpdUn   = 0.0d0
      double precision, dimension(3,3)          :: GradUkmdUn   = 0.0d0

      double precision, dimension(3)            :: UkpdUn       = 0.0d0
      double precision, dimension(3)            :: UkmdUn       = 0.0d0

! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION AVEC -RW%TAU*(GRAD(PHIP))
      do n = 1, nbPhiU
         do i = 1, 3
            call DZEROS(nbPhiP,RW%RESIDU(1:nbPhiP))

            do k = 1, nbGauss
! RW%RESIDU
               RW%RESIDU(1:nbPhiP) = 
     &         RW%RESIDU(1:nbPhiP) + 
     &         RW%ETA(n,k)*GradPhiP(1:nbPhiU,i,k)*
     &         RW%TAU(k)*weight(k)*rhok(k)
            enddo
            RW%RESIDU(1:nbPhiP) = 
     &      RW%RESIDU(1:nbPhiP)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = POffset + 1
            LINDEX = POffset + nbPhiP

            if(buildMat .and. .not. diff)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) -
     &         RW%RESIDU(1:nbPhiP)
            endif

            elRHS(FINDEX:LINDEX) =
     &      elRHS(FINDEX:LINDEX) +
     &      RW%RESIDU(1:nbPhiP)*U(CINDEX)
         enddo
      enddo


! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff) then
         invdU = 1.0d0/dU

! DERIVEE NUMERIQUE DU TERME AVEC -RW%TAU(GRAD(P))
         do n = 1, 3*nbPhiU
            call DZEROS(nbPhiP,RW%RESIDU(1:nbPhiP))

            do k = 1, nbGauss
! VARIATION A DROITE DU GRADIENT
               call VectShiftNIGrad
     &         (
     &         UNI, dU, GradUk(1:3,1:3,k), n, k, GradUkpdUn, err
     &         )
 
! VARIATION A GAUCHE DU GRADIENT
               call VectShiftNIGrad
     &         (
     &         UNI, -dU, GradUk(1:3,1:3,k), n, k, GradUkmdUn, err
     &         )

! VARIATION A DROITE DE U
               call VectShiftNI
     &         (
     &         UNI, dU, Uk(1:3,k), n, k, UkpdUn, err
     &         )

! VARIATION A GAUCHE DE U
               call VectShiftNI
     &         (
     &         UNI, -dU, Uk(1:3,k), n, k, UkmdUn, err
     &         )

! RW%RESIDU
               do i = 1, 3
                  RW%RESIDU(1:nbPhiP) = 
     &            RW%RESIDU(1:nbPhiP) + 
     &            ((UkpdUn(1)*GradUkpdUn(i,1) +
     &              UkpdUn(2)*GradUkpdUn(i,2) +
     &              UkpdUn(3)*GradUkpdUn(i,3)
     &             )-
     &             (UkmdUn(1)*GradUkmdUn(i,1) +
     &              UkmdUn(2)*GradUkmdUn(i,2) +
     &              UkmdUn(3)*GradUkmdUn(i,3)
     &             ))*GradPhiP(1:nbPhiP,i,k)*
     &            RW%TAU(k)*weight(k)*rhok(k)*0.5d0*invdU
               enddo
            enddo
            RW%RESIDU(1:nbPhiP) = 
     &      RW%RESIDU(1:nbPhiP)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
            FINDEX = POffset + 1
            LINDEX = POffset + nbPhiP

            elMat(FINDEX:LINDEX,n) = 
     &      elMat(FINDEX:LINDEX,n) -
     &      RW%RESIDU(1:nbPhiP)
         enddo
      endif

      err = OK()
      return
      end subroutine PSPGConvectionU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGViscous
     &  (
     &  RW, ED, U, PhiU, GradPhiU, HESETAU, nbPhiU, Uk, DivGammaUk, muk, 
     &  nu, nbGauss, weight,jac, elDim, buildMat, diff, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      double precision, dimension(:,:,:,:), intent(in):: HESETAU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:), intent(in)    :: DivGammaUk
      double precision, dimension(:), intent(in)      :: muk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! INITIALISATION


! PREPARATION DE DivGradPhiU
      RW%HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HESETAU(1:nbPhiU,1:3,1:3,1:nbGauss)

      RW%ETA(1:nbPhiU,1:nbGauss) = RW%HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         RW%HESETA(1:nbPhiU,i,i,1:nbGauss) = 
     &   RW%HESETA(1:nbPhiU,i,i,1:nbGauss) + RW%ETA(1:nbPhiU,1:nbGauss)
      enddo

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION AVEC RW%TAU*(U.GRAD)PHIU
      do n = 1, nbPhiU
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,3))

         do k = 1, nbGauss
! Aji
            do i = 1, 3
               do j = 1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX =     j*nbPhiU

                  RW%VRESIDU(FINDEX:LINDEX,i) = 
     &            RW%VRESIDU(FINDEX:LINDEX,i) +
     &            RW%TAU(k)*muk(k)*weight(k)*
     &            RW%HESETA(n,j,i,k)*RW%ETA(1:nbPhiU,k)
               enddo
            enddo
         enddo
         RW%VRESIDU(1:3*nbPhiU,1:3) = 
     &   RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

         FINDEX = 1
         LINDEX = 3*nbPhiU

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(buildMat) then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - 
     &         RW%VRESIDU(FINDEX:LINDEX,i)
            endif 

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) + 
     &      RW%VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
        enddo
      enddo

! TERME A AJOUTER POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff) then
         do n = 1, nbPhiU
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,3))
! Aji
            do k = 1, nbGauss
               do i = 1, 3
                  do j = 1, 3
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX = j*nbPhiU

                     RW%VRESIDU(FINDEX:LINDEX,i) = 
     &               RW%VRESIDU(FINDEX:LINDEX,i) +
     &               2.0d0*RW%TAU(k)*weight(k)*
     &               muk(k)*DivGammaUk(j,k)*
     &               PhiU(n,k)*GradPhiU(1:nbPhiU,i,k)
                  enddo
               enddo
            enddo 
            RW%VRESIDU(1:3*nbPhiU,:) = 
     &      RW%VRESIDU(1:3*nbPhiU,:)*ABS(jac)

            FINDEX = 1
            LINDEX = 3*nbPhiU

            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elmat(FINDEX:LINDEX,CINDEX) = 
     &         elmat(FINDEX:LINDEX,CINDEX) -
     &         RW%VRESIDU(FINDEX:LINDEX,i)
            enddo 
         enddo 
      endif

      err = OK()
      return
      end subroutine SUPGViscous
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGCoriolis
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, Uk, Omega, rhok, nu, nbGauss, 
     &  weight, jac, elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: Omega
      double precision, dimension(:), intent(in)      :: rhok
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! RETOUR RAPIDE
      if(MAXVAL(ABS(Omega)) == 0.0d0)then 
         err = OK()
         return
      endif
      
      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 
      

! CONSTRUCTION DU TERME DE CORIOLIS
      do n = 1, nbPhiU
         call DZEROS(nbPhiU, RW%RESIDU(1:nbPhiU))

         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiU) =
     &      RW%RESIDU(1:nbPhiU) +
     &      rhok(k)*PhiU(n,k)*RW%ETA(1:nbPhiU,k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiU)=RW%RESIDU(1:nbPhiU)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            CINDEX = n
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)

            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)

            CINDEX = nbPhiU + n
            FINDEX = 1
            LINDEX = nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)

            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)

            CINDEX = 2*nbPhiU + n
            FINDEX = 1
            LINDEX = nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)

            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         CINDEX = n
         FINDEX = nbPhiU + 1
         LINDEX = nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

         FINDEX = 2*nbPhiU + 1
         LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

         CINDEX = nbPhiU + n
         FINDEX = 1
         LINDEX = nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

         FINDEX = 2*nbPhiU + 1
         LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

         CINDEX = 2*nbPhiU + n
         FINDEX = 1
         LINDEX = nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

         FINDEX = 2*nbPhiU + 1
         LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)*U(CINDEX)
      enddo 
      
! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(diff .and. buildMat)then
         RW%ETA(1,1:nbGAuss) = 
     &   -2.0d0*(omega(2)*Uk(3,1:nbGauss) - omega(3)*Uk(2,1:nbGauss))
     
         RW%ETA(1,1:nbGAuss) = 
     &   -2.0d0*(-omega(1)*Uk(3,1:nbGauss) + omega(3)*Uk(1,1:nbGauss))
     
         RW%ETA(1,1:nbGAuss) = 
     &   -2.0d0*(omega(1)*Uk(2,1:nbGauss) - omega(2)*Uk(1,1:nbGauss))
         
         
         do n = 1, nbPhiU
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,3))
! INTEGRATION
            do k = 1, nbGauss
               RW%TAU = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)

               do i = 1, 3
                  do j = 1 ,3 
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX = j*nbPhiU
                     RW%VRESIDU(FINDEX:LINDEX,i) = 
     &               RW%VRESIDU(FINDEX:LINDEX,i) +
     &               RW%ETA(j,k)*PhiU(n,k)*
     &               GradPhiU(1:nbPhiU,i,k)*
     &               RW%TAU(k)*weight(k)
                  enddo
               enddo 
            enddo
            RW%VRESIDU(1:3*nbPhiU,:) = 
     &      RW%VRESIDU(1:3*nbPhiU,:)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(1:3*nbPhiU, CINDEX) = 
     &         elMat(1:3*nbPhiU, CINDEX) +
     &         RW%VRESIDU(1:3*nbPhiU,i)
            enddo
         enddo
      endif      

      err = OK()
      return
      end subroutine SUPGCoriolis
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PSPGCoriolis
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, GradPhiP, nbPhiP, Uk, Omega, 
     &  rhok, nu, nbGauss, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: GradPhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: Omega
      double precision, dimension(:), intent(in)      :: rhok
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      
      integer                                   :: POffset
      
! RETOUR RAPIDE
      if(MAXVAL(ABS(Omega)) == 0.0d0)then 
         err = OK()
         return
      endif      

! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! CONSTRUCTION DU TERME AVEC -RW%TAU*GRAP(PHIP)
! TERME DE STABILISATION
      do n = 1, nbPhiU 
         call DZEROS(nbPhiP, RW%VRESIDU(1:nbPhiP,1))
         call DZEROS(nbPhiP, RW%VRESIDU(1:nbPhiP,2))
         call DZEROS(nbPhiP, RW%VRESIDU(1:nbPhiP,3))

         do k = 1, nbGauss
            RW%VRESIDU(1:nbPhiP,1) = 
     &      -2.0d0*(omega(3)*GradPhiP(2,1:nbPhiP) - 
     &              omega(2)*GradPhiP(3,1:nbPhiP))*rhok(k)*PhiU(n,k)
     
            RW%VRESIDU(1:nbPhiP,2) = 
     &      -2.0d0*(omega(3)*GradPhiP(1,1:nbPhiP) - 
     &              omega(1)*GradPhiP(3,1:nbPhiP))*rhok(k)*PhiU(n,k)
     
            RW%VRESIDU(1:nbPhiP,3) = 
     &      -2.0d0*(omega(2)*GradPhiP(3,1:nbPhiP) - 
     &              omega(3)*GradPhiP(2,1:nbPhiP))*rhok(k)*PhiU(n,k)
         enddo       
         RW%VRESIDU(1:nbPhiP,1:3) = 
     &   RW%VRESIDU(1:nbPhiP,1:3)*ABS(jac)

         FINDEX = POffset + 1
         LINDEX = POffset + nbPhiP

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(buildMat) then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) + 
     &         RW%VRESIDU(FINDEX:LINDEX,i)
            endif 

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      RW%VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
         enddo                 
      enddo
      err = OK()
      return
      end subroutine PSPGCoriolis      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GLSDWViscous
     &  (
     &  RW, ED, U, HESETAU, nbPhiU, Uk, muk, nu, nbGauss, weight, jac, 
     &  elDim, buildMat, diff, DWGLS, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:,:,:), intent(in):: HESETAU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: muk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      character(len=*), intent(in)                    :: DWGLS
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! INITIALISATION


! PREPARATION DE DivGradPhiU
      RW%HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HESETAU(1:nbPhiU,1:3,1:3,1:nbGauss)

      RW%ETA(1:nbPhiU,1:nbGauss) = RW%HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         RW%HESETA(1:nbPhiU,i,i,1:nbGauss) = 
     &   RW%HESETA(1:nbPhiU,i,i,1:nbGauss) + RW%ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! TERME DE STABILISATION
      do n = 1, nbPhiU 
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,3))

         do k = 1, nbGauss
            RW%TAU = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
! Aji
            do i = 1, 3
               do j = 1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX =     j*nbPhiU

                  RW%VRESIDU(FINDEX:LINDEX,i) = 
     &            RW%VRESIDU(FINDEX:LINDEX,i) +
     &            RW%TAU(k)*muk(k)*nu*weight(k)*
     &            (RW%HESETA(n,1,i,k)*
     &             RW%HESETA(1:nbPhiU,1,j,k)+
     &             RW%HESETA(n,2,i,k)*
     &             RW%HESETA(1:nbPhiU,2,j,k)+
     &             RW%HESETA(n,3,i,k)*
     &             RW%HESETA(1:nbPhiU,3,j,k))
               enddo
            enddo
         enddo 
         RW%VRESIDU(1:3*nbPhiU,:) = 
     &   RW%VRESIDU(1:3*nbPhiU,:)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
! ATTENTION : IL N'Y A PAS D'ERREUR DE SIGNES. CE TERME RW%ETANT NEGATIF,
!             IL FAUT DONC INVERSE LE SIGNE. 
!             I.E. GLS DEVIENT + ET DW DEVIENT -
         FINDEX = 1
         LINDEX = 3*nbPhiU
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(trim(DWGLS) == 'DW')then 
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) +
     &            RW%VRESIDU(FINDEX:LINDEX,i)
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
            else
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) -
     &            RW%VRESIDU(FINDEX:LINDEX,i)
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) +
     &         RW%VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
            endif
         enddo
      enddo

      err = OK()
      return
      end subroutine GLSDWViscous
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PSPGViscous
     &  (
     &  RW, ED, U, HESETAU, nbPhiU, GradPhiP, nbPhiP, Uk, muk, nu,  
     &  nbGauss, weight,jac, elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:,:,:), intent(in):: HESETAU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: muk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0

! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)

! PREPARATION DE DivGradPhiU
      RW%HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HESETAU(1:nbPhiU,1:3,1:3,1:nbGauss)

      RW%ETA(1:nbPhiU,1:nbGauss) = RW%HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         RW%HESETA(1:nbPhiU,i,i,1:nbGauss) = 
     &   RW%HESETA(1:nbPhiU,i,i,1:nbGauss) + RW%ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! TERME DE STABILISATION AVEC -RW%TAU*GRAD(PHIP)
      do n = 1, nbPhiU
         call DZEROS(nbPhiP, RW%VRESIDU(1:nbPhiP,1))
         call DZEROS(nbPhiP, RW%VRESIDU(1:nbPhiP,2))
         call DZEROS(nbPhiP, RW%VRESIDU(1:nbPhiP,3))

         do k = 1, nbGauss
            RW%TAU = evalTau(Uk(1:3,k), elDim, 2.0d0*nu, err)
! Bi
            do i = 1, 3
               RW%VRESIDU(1:nbPhiP,i) = 
     &         RW%VRESIDU(1:nbPhiP,i) +
     &         (RW%HESETA(n,i,1,k)*
     &          GradPhiP(1:nbPhiP,1,k) +
     &          RW%HESETA(n,i,2,k)*
     &          GradPhiP(1:nbPhiP,2,k) +
     &          RW%HESETA(n,i,3,k)*
     &          GradPhiP(1:nbPhiP,3,k))*
     &          RW%TAU(k)*muk(k)*weight(k)
            enddo
         enddo
         RW%VRESIDU(1:nbPhiP,1:3) = 
     &   RW%VRESIDU(1:nbPhiP,1:3)*ABS(jac)

         FINDEX = POffset + 1
         LINDEX = POffset + nbPhiP

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(buildMat) then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) + 
     &         RW%VRESIDU(FINDEX:LINDEX,i)
            endif 

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      RW%VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
         enddo
      enddo

      err = OK()
      return
      end subroutine PSPGViscous
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGMassU
     &  (
     &  RW, ED, U, dUdt, PhiU, GradPhiU, nbPhiU, Uk, dUkdt, rhok, nu,   
     &  nbGauss,weight, jac, elDim, buildMat, diff, invdt, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:), intent(in)      :: dUdt
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:), intent(in)    :: dUkdt
      double precision, dimension(:), intent(in)      :: rhok
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: invdt
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)

! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 
      enddo 

! TERME STABILISATION AVEC RW%TAU(U.GRAD)U
      do n = 1, nbPhiU
         call DZEROS(nbPhiU, RW%RESIDU(1:nbPhiU))

         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiU) =
     &      RW%RESIDU(1:nbPhiU) +
     &      PhiU(n,k)*RW%TAU(k)*rhok(k)*weight(k)*RW%ETA(1:nbPhiU,k)
         enddo 
         RW%RESIDU(1:nbPhiU)=RW%RESIDU(1:nbPhiU)*ABS(jac)

         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX =     i*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiU)*invdt
            endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      RW%RESIDU(1:nbPhiU)*dUdt(CINDEX)
         enddo
      enddo 

! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff) then
! DERIVEE NUMERIQUE DU TERME AVEC RW%TAU(U.GRAD)U
         do n = 1, nbPhiU
            call DZEROS(3*nbPhiU,RW%VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU,RW%VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU,RW%VRESIDU(1:3*nbPhiU,3))

            do k = 1, nbGauss
! RW%RESIDU
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = i*nbPhiU
                  do j =1, 3
                     RW%VRESIDU(FINDEX:LINDEX,i) = 
     &               RW%VRESIDU(FINDEX:LINDEX,i) + 
     &               DUkDt(i,k)*PhiU(n,k)*
     &               GradPhiU(1:nbPhiU,j,k)*RW%TAU(k)*weight(k)*rhok(k)
                  enddo 
               enddo 
            enddo
            RW%VRESIDU(1:3*nbPhiU,1:3) = 
     &      RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
            FINDEX = 1
            LINDEX = 3*nbPhiU
            do i = 1, 3 
               CINDEX = (i-1)*nbPhiU + n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%VRESIDU(FINDEX:LINDEX,i)
            enddo
         enddo
      endif

      err = OK()
      return
      end subroutine SUPGMassU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GLSDWMassU
     &  (
     &  RW, ED, dUdt, PhiU, HESETAU, nbPhiU, Uk, rhok, nu, nbGauss, 
     &  weight, jac, elDim, buildMat, diff, invdt, DWGLS, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dUdt
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:,:), intent(in):: HESETAU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: rhok
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: invdt
      character(len=*), intent(in)                    :: DWGLS
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0

! PREPARATION DE DivGradPhiU
      RW%HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HESETAU(1:nbPhiU,1:3,1:3,1:nbGauss)

      RW%ETA(1:nbPhiU,1:nbGauss) = RW%HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         RW%HESETA(1:nbPhiU,i,i,1:nbGauss) = 
     &   RW%HESETA(1:nbPhiU,i,i,1:nbGauss) + RW%ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! TERME DE STABILISATION
      do n = 1, nbPhiU 
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,3))

         do k = 1, nbGauss
! Aji
            do i = 1, 3
               do j = 1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX =     j*nbPhiU

                  RW%VRESIDU(FINDEX:LINDEX,i) = 
     &            RW%VRESIDU(FINDEX:LINDEX,i) +
     &            RW%TAU(k)*rhok(k)*nu*weight(k)*
     &            PhiU(n,k)*RW%HESETA(1:nbPhiU,i,j,k)
               enddo
            enddo
         enddo 
         RW%VRESIDU(1:3*nbPhiU,1:3) = 
     &   RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
! ATTENTION : IL N'Y A PAS D'ERREUR DE SIGNES. CE TERME RW%ETANT NEGATIF,
!             IL FAUT DONC INVERSE LE SIGNE. 
!             I.E. GLS DEVIENT + ET DW DEVIENT -
         FINDEX = 1
         LINDEX = 3*nbPhiU
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(trim(DWGLS) == 'DW')then 
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) -
     &            RW%VRESIDU(FINDEX:LINDEX,i)*invdt
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) +
     &         RW%VRESIDU(FINDEX:LINDEX,i)*DUDT(CINDEX)
            else
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) +
     &            RW%VRESIDU(FINDEX:LINDEX,i)*invdt
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%VRESIDU(FINDEX:LINDEX,i)*DUDT(CINDEX)
            endif
         enddo
      enddo

      err = OK()
      return
      end subroutine GLSDWMassU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PSPGMassU
     &  (
     &  RW, ED, dUdt, PhiU, nbPhiU, GradPhiP, nbPhiP, Uk, rhok, nu,  
     &  nbGauss, weight, jac, elDim, buildMat, diff, invdt, elMat,  
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dUdt
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: rhok
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: invdt
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0

! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME STABILISATION AVEC -RW%TAU*GRAD(P)
      do n = 1, nbPhiU
         do i = 1, 3
            call DZEROS(nbPhiP, RW%RESIDU(1:nbPhiP))

            do k = 1, nbGauss
               RW%TAU = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)

               RW%RESIDU(1:nbPhiP) =
     &         RW%RESIDU(1:nbPhiP) +
     &         PhiU(n,k)*RW%TAU(k)*rhok(k)*weight(k)*GradPhiP(:,i,k)
            enddo 
            RW%RESIDU(1:nbPhiP) = 
     &      RW%RESIDU(1:nbPhiP)*ABS(jac)

            CINDEX = (i-1)*nbPhiU + n
            FINDEX = POffset + 1
            LINDEX = POffset + nbPhiP

! AJOUT A LA MATRICE ELEMENTAIRE
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) -
     &         RW%RESIDU(1:nbPhiP)*invdt
            endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) + 
     &      RW%RESIDU(1:nbPhiP)*dUdt(CINDEX)
         enddo
      enddo 

      err = OK()
      return
      end subroutine PSPGMassU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGForce
     &  (
     &  RW, ED, PhiU, GradPhiU, nbPhiU, Forcek, DForcek, Uk, nu,  
     &  nbGauss, weight, jac, elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:,:,:), intent(in)  :: DForcek
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: n            = 0
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: ELDOF

      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF = getVarNBELDOF(ED,'',err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbGauss
         norm1 = norm1 
     &         + ABS(Forcek(1,k))
     &         + ABS(Forcek(2,k))
     &         + ABS(Forcek(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! CONSTRUCTION DU TERME AVEC RW%TAU*(U.GRAD)PHIU
      RW%RESIDU(1:3*nbPhiU) = 0.0d0
      do k = 1, nbGauss
         RW%TAU = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = i*nbPhiU

            RW%RESIDU(FINDEX:LINDEX) = 
     &      RW%RESIDU(FINDEX:LINDEX) +
     &      RW%TAU(k)*Forcek(i,k)*RW%ETA(1:nbPhiU,k)*weight(k)
         enddo
      enddo
      RW%RESIDU(1:3*nbPhiU) = RW%RESIDU(1:3*nbPhiU)*ABS(jac)
      elRHS(1:3*nbPhiU)  = elRHS(1:3*nbPhiU) + RW%RESIDU(1:3*nbPhiU)


! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
! PREMIERE PARTIE
          do n = 1, nbPhiU
            call DZEROS(3*nbPhiU,RW%VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU,RW%VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU,RW%VRESIDU(1:3*nbPhiU,3))
            do k = 1, nbGauss
               RW%TAU = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)
               do i = 1, 3
                  do j = 1, 3
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX = j*nbPhiU
                     RW%VRESIDU(FINDEX:LINDEX,i) = 
     &               RW%VRESIDU(FINDEX:LINDEX,i) +
     &               RW%TAU(k)*weight(k)*Forcek(j,k)*
     &               PhiU(n,k)*GradPhiU(1:nbPhiU,i,k)
                  enddo
               enddo
            enddo
            RW%VRESIDU(1:3*nbPhiU,:) = 
     &      RW%VRESIDU(1:3*nbPhiU,:)*ABS(jac)

            FINDEX = 1
            LINDEX = 3*nbPhiU
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) -
     &         RW%VRESIDU(1:3*nbPhiU,i)
            enddo
         enddo

! SECONDE PARTIE
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(nbGauss,DForcek(1,n,1:nbGauss))
            normInf = normInf + DNRMINF(nbGauss,DForcek(2,n,1:nbGauss))
            normInf = normInf + DNRMINF(nbGauss,DForcek(3,n,1:nbGauss))

            if(normInf > 0.0d0)then
               RW%RESIDU(1:3*nbPhiU) = 0.0d0
               do i = 1,3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = i*nbPhiU
                  do k = 1, nbGauss
                     RW%RESIDU(FINDEX:LINDEX) = 
     &               RW%RESIDU(FINDEX:LINDEX) +
     &               RW%TAU(k)*DForcek(i,n,k)*
     &               RW%ETA(1:nbPhiU,k)*weight(k)
                  enddo 
               enddo 
               RW%RESIDU(1:3*nbPhiU)  = RW%RESIDU(1:3*nbPhiU)*ABS(jac)
               elMat(1:3*nbPhiU,n) = elMat(1:3*nbPhiU,n) 
     &                             - RW%RESIDU(1:3*nbPhiU)
            endif
         enddo 
      endif

      err = OK()
      return
      end subroutine SUPGForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GLSDWForce
     &  (
     &  RW, ED, HESETAU, nbPhiU, Forcek, DForcek, Uk, nu, nbGauss, 
     &  weight, jac, elDim, buildMat, diff, GLSDW,  elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:,:), intent(in):: HESETAU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:,:,:), intent(in)  :: DForcek
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      character(len=*), intent(in)                    :: GLSDW
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: n            = 0
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: ELDOF

      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF = getVarNBELDOF(ED,'',err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbGauss
         norm1 = norm1 
     &         + ABS(Forcek(1,k))
     &         + ABS(Forcek(2,k))
     &         + ABS(Forcek(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! PREPARATION DE DivGradPhiU
      RW%HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HESETAU(1:nbPhiU,1:3,1:3,1:nbGauss)

      RW%ETA(1:nbPhiU,1:nbGauss) = RW%HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + RW%HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         RW%HESETA(1:nbPhiU,i,i,1:nbGauss) = 
     &   RW%HESETA(1:nbPhiU,i,i,1:nbGauss) + RW%ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION
      call DZEROS(3*nbPhiU, RW%RESIDU(1:3*nbPhiU))
      do k = 1, nbGauss
! RHSi
         do i = 1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX =     i*nbPhiU

            RW%RESIDU(FINDEX:LINDEX) = 
     &      RW%RESIDU(FINDEX:LINDEX) +
     &      RW%TAU(k)*nu*weight(k)*
     &      (Forcek(1,k)*RW%HESETA(1:nbPhiU,1,i,k) +
     &       Forcek(2,k)*RW%HESETA(1:nbPhiU,2,i,k) +
     &       Forcek(3,k)*RW%HESETA(1:nbPhiU,3,i,k))
         enddo
      enddo 
      RW%RESIDU(1:3*nbPhiU)=RW%RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
      FINDEX = 1
      LINDEX = 3*nbPhiU

      if(trim(GLSDW) == 'DW')then 
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(FINDEX:LINDEX)
      else
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) +
     &   RW%RESIDU(FINDEX:LINDEX)
      endif

!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(N,DForcek(1,n,1:nbGauss))
            normInf = normInf + DNRMINF(N,DForcek(2,n,1:nbGauss))
            normInf = normInf + DNRMINF(N,DForcek(3,n,1:nbGauss))

            if(normInf > 0.0d0)then
               RW%RESIDU(1:3*nbPhiU) = 0.0d0
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX =     i*nbPhiU
                  do k = 1, nbGauss
                     RW%RESIDU(FINDEX:LINDEX) = 
     &               RW%RESIDU(FINDEX:LINDEX) +
     &               RW%TAU(k)*nu*weight(k)*
     &               (DForcek(1,n,k)*RW%HESETA(1:nbPhiU,1,i,k) +
     &                DForcek(2,n,k)*RW%HESETA(1:nbPhiU,2,i,k) +
     &                DForcek(3,n,k)*RW%HESETA(1:nbPhiU,3,i,k))
                  enddo 
               enddo 
               RW%RESIDU(1:3*nbPhiU)  = RW%RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
               if(trim(GLSDW) == 'DW')then 
                  elMat(1:3*nbPhiU,n) = elMat(1:3*nbPhiU,n)
     &                                + RW%RESIDU(1:3*nbPhiU)
               else
                  elMat(1:3*nbPhiU,n) = elMat(1:3*nbPhiU,n)
     &                                - RW%RESIDU(1:3*nbPhiU)
               endif
            endif
         enddo 
      endif 

      err = OK()
      return
      end subroutine GLSDWForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PSPGForce
     &  (
     &  RW, ED, GradPhiP, nbPhiP, Forcek, DForcek, Uk, nu, nbGauss, 
     &  weight, jac, elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: GradPhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:,:,:), intent(in)  :: DForcek
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, intent(in)                    :: nu
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim    
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: n            = 0
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: POffset
      integer                                   :: ELDOF

      double precision                          :: norm1        = 0.0d0
      double precision                          :: normInf      = 0.0d0

! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)
      ELDOF   = getVarNBELDOF(ED,'',err)


! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbGauss
         norm1 = norm1 
     &         + ABS(Forcek(1,k))
     &         + ABS(Forcek(2,k))
     &         + ABS(Forcek(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! EVALUATION DE RW%TAU
      do k = 1, nbGauss
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! CONSTRUCTION DU TERME AVEC -RW%TAU*GRAP(PHIP)
      FINDEX = POffset + 1
      LINDEX = POffset + nbPhiP
      call DZEROS(nbPhiP, RW%RESIDU(1:nbPhiP))

      do k = 1, nbGauss
         RW%RESIDU(1:nbPhiP) = 
     &   RW%RESIDU(1:nbPhiP) +
     &   RW%TAU(k)*weight(k)*
     &   (Forcek(1,k)*GradPhiP(1:nbPhiP,1,k) +
     &    Forcek(2,k)*GradPhiP(1:nbPhiP,2,k) +
     &    Forcek(3,k)*GradPhiP(1:nbPhiP,3,k))
      enddo
      RW%RESIDU(1:nbPhiP)     = RW%RESIDU(1:nbPhiP)*ABS(jac)
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) - RW%RESIDU(1:nbPhiP)


!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(nbGauss,DForcek(1,n,1:nbGauss))
            normInf = normInf + DNRMINF(nbGauss,DForcek(2,n,1:nbGauss))
            normInf = normInf + DNRMINF(nbGauss,DForcek(3,n,1:nbGauss))

            if(normInf > 0.0d0)then
               call DZEROS(nbPhiP, RW%RESIDU(1:nbPhiP))
               
               do k = 1, nbGauss
                  RW%RESIDU(1:nbPhiP) = 
     &            RW%RESIDU(1:nbPhiP) +
     &            RW%TAU(k)*weight(k)*
     &            (DForcek(1,n,k)*GradPhiP(1:nbPhiP,1,k) +
     &             DForcek(2,n,k)*GradPhiP(1:nbPhiP,2,k) +
     &             DForcek(3,n,k)*GradPhiP(1:nbPhiP,3,k))
               enddo 
               RW%RESIDU(1:nbPhiP)  = RW%RESIDU(1:nbPhiP)*ABS(jac)
               elMat(FINDEX:LINDEX,n) = elMat(FINDEX:LINDEX,n) 
     &                                + RW%RESIDU(1:nbPhiP)
            endif
         enddo 
      endif 

      err = OK()
      return
      end subroutine PSPGForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGConvectionT
     &  (
     &  RW, ED, PhiU, nbPhiU, T, GradPhiT, nbPhiT, Uk, GradTk, rhoCvk,
     &  alpha, nbGauss, weight, jac, elDim, buildMat, diff, dU, elMat, 
     &  elRHS, UNI, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:), intent(in)    :: GradTk
      double precision, dimension(:), intent(in)      :: rhoCvk
      double precision, intent(in)                    :: alpha
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      type(NodalInterp), intent(in)                   :: UNI
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0


      double precision, dimension(3)            :: UkpdUn       = 0.0d0
      double precision, dimension(3)            :: UkmdUn       = 0.0d0
      double precision                          :: invdU        = 0.0d0


! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, alpha,err)
      enddo 


! STABILISATION DU TERME DE CONVECTION EN T
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiT) =  RW%RESIDU(1:nbPhiT)
     &                       + RW%ETA(n,k)*RW%ETA(1:nbPhiT,k)
     &                       * RW%TAU(k)*rhoCvk(k)*weight(k)
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
         invdU = 1.0d0/dU

         do n = 1, 3*nbPhiU
            call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))
! INTEGRATION
            do k = 1, nbGauss

               call VectShiftNI
     &         (
     &         UNI, dU, Uk(1:3,k), n, k, UkpdUn, err
     &         )

               call VectShiftNI
     &         (
     &         UNI, -dU, Uk(1:3,k), n, k, UkmdUn, err
     &         )

               RW%RESIDU(1:nbPhiT) = 
     &         RW%RESIDU(1:nbPhiT) +
     &         ((UkpdUn(1)*GradTk(1,k) +
     &           UkpdUn(2)*GradTk(2,k) +
     &           UkpdUn(3)*GradTk(2,k)
     &          )*
     &          (UkpdUn(1)*GradPhiT(1:nbPhiT,1,k) + 
     &           UkpdUn(2)*GradPhiT(1:nbPhiT,2,k) +
     &           UkpdUn(3)*GradPhiT(1:nbPhiT,3,k)
     &          )-
     &          (UkmdUn(1)*GradTk(1,k) +
     &           UkmdUn(2)*GradTk(2,k) +
     &           UkmdUn(3)*GradTk(2,k)
     &          )*
     &          (UkmdUn(1)*GradPhiT(1:nbPhiT,1,k) + 
     &           UkmdUn(2)*GradPhiT(1:nbPhiT,2,k) +
     &           UkmdUn(3)*GradPhiT(1:nbPhiT,3,k)
     &          ))*RW%TAU(k)*rhoCvk(k)*weight(k)*
     &          0.5d0*invdU
            enddo
            RW%RESIDU(1:nbPhiT) = 
     &      RW%RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = TOffset + 1
            LINDEX = TOffset + nbPhiT
            CINDEX = n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         enddo 
      endif 

      err = OK()
      return
      end subroutine SUPGConvectionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGDiffusionT
     &  (
     &  RW, ED, PhiU, nbPhiU, T, GradPhiT, HESETAT, nbPhiT, Uk,  
     &  DivGradTk, Ckk, alpha, nbGauss, weight, jac, elDim, buildMat, 
     &  diff, dU, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      double precision, dimension(:,:,:,:), intent(in):: HESETAT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: DivGradTk
      double precision, dimension(:), intent(in)      :: Ckk
      double precision, intent(in)                    :: alpha
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, alpha,err)
      enddo 


! CALCUL DU RW%RESIDU DU TERME DE DIFFUSION Gard(T)*GRAD(PhiT)
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            RW%TAU = evalTau(Uk(1:3,k), elDim, alpha,err)

            RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)
     &                       + (HESETAT(n,1,1,k)
     &                       +  HESETAT(n,2,2,k)
     &                       +  HESETAT(n,3,3,k)) 
     &                       *  RW%ETA(1:nbPhiT,k)*RW%TAU(k)
     &                       *  weight(k)*Ckk(k)
         enddo
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RW%RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) +
     &   RW%RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then

! CALCUL DU RW%RESIDU DU TERME DE DISSIPATION Gard(T)*GRAD(PhiT)
         do n = 1, nbPhiU
            call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,1))
            call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,2))
            call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,3))

! INTEGRATION
            do k = 1, nbGauss
               do i = 1, 3
                  RW%VRESIDU(1:nbPhiT,i) = 
     &            RW%VRESIDU(1:nbPhiT,i) +
     &            DivGradTk(k)*PhiU(n,k)*
     &            GradPhiT(1:nbPhiT,i,k)*RW%TAU(k)*weight(k)*Ckk(k)
               enddo 
            enddo
            RW%VRESIDU(1:nbPhiT,1:3) = 
     &      RW%VRESIDU(1:nbPhiT,1:3)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = TOffset + 1
            LINDEX = TOffset + nbPhiT

            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n

               elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) -
     &         RW%VRESIDU(1:nbPhiT,i)
            enddo 
         enddo
      endif

      err = OK()
      return
      end subroutine SUPGDiffusionT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGMassT
     &  (
     &  RW, ED, PhiU, nbPhiU, dTdt, PhiT, GradPhiT, nbPhiT, Uk, dTkdt, 
     &  rhoCvk, alpha, invdt, nbGauss, weight, jac, elDim, buildMat,  
     &  diff, dU, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: dTdt
      double precision, dimension(:,:), intent(in)    :: PhiT
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: dTkdt
      double precision, dimension(:), intent(in)      :: rhoCvk
      double precision, intent(in)                    :: alpha
      double precision, intent(in)                    :: invdt
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(:,k), elDim, alpha,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassT
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiT) =
     &      RW%RESIDU(1:nbPhiT) +
     &      PhiT(n,k)*RW%ETA(1:nbPhiT,k)*RW%TAU(k)*rhoCvk(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiT)=RW%RESIDU(1:nbPhiT)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiT)*invdt
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiT)*DTDT(n)
      enddo

! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
! CONSTRUCTION DU TERME DE SUPGMassT
         do n = 1, nbPhiU
            do i = 1, 3
               call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

               do k = 1, nbGauss
                  RW%RESIDU(1:nbPhiT) =
     &            RW%RESIDU(1:nbPhiT) +
     &            DTkDt(k)*PhiU(n,k)*GradPhiT(1:nbPhiT,i,k)*
     &            RW%TAU(k)*rhoCvk(k)*weight(k)
               enddo 
               RW%RESIDU(1:nbPhiT) = 
     &         RW%RESIDU(1:nbPhiT)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
               FINDEX = TOffset + 1
               LINDEX = TOffset + nbPhiT
               CINDEX = n + (i-1)*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiT)
            enddo 
         enddo
      endif

      err = OK()
      return
      end subroutine SUPGMassT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGViscousDissipation
     &  (
     &  RW, ED, PhiU, GradPhiU, nbPhiU, T, GradPhiT, nbPhiT, Uk,  
     &  GammaUk, muk, alpha, nbGauss, weight, jac, elDim, buildMat, 
     &  diff, dU, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: muk
      double precision, intent(in)                    :: alpha
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0

      double precision, dimension(MAXQUAD)      :: GammaUijGammaUij
      double precision                          :: kappa
      double precision                          :: mu
      double precision                          :: rho
      double precision                          :: Cv
      double precision                          :: Ck
      double precision                          :: volume

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)

! CALCUL DU RW%RESIDU DE LA DERIVEE DU TERME DE CONVECTION
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

! EVALUATION
      call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(:,k), elDim, alpha,err)

! EVALUATION DE GAMMAUIJ:GAMMAUIJ.
         GammaUijGammaUij(k) = 0.0d0
         do i = 1, 3
            GammaUijGammaUij(k) = GammaUijGammaUij(k) 
     &                          + GammaUk(1,i,k)*GammaUk(1,i,k)
     &                          + GammaUk(2,i,k)*GammaUk(2,i,k)
     &                          + GammaUk(3,i,k)*GammaUk(3,i,k)
         enddo 
      enddo 

! CALCUL DU TERME DE STABILISATION 
      do k = 1, nbGauss
         RW%RESIDU(1:nbPhiT) = RW%RESIDU(1:nbPhiT)
     &                      + 2.0d0*muk(k)*GammaUijGammaUij(k)
     &                      * RW%ETA(1:nbPhiT,k)*RW%TAU(k)*weight(k)
      enddo 
      RW%RESIDU(1:nbPhiT)     = RW%RESIDU(1:nbPhiT)*ABS(jac)
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RW%RESIDU(1:nbPhiT)


! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then

! EVALUATION
         RW%GRADETA(1:3*nbPhiU,1:3,1:nbGauss) = 0.0d0

! CONSTRUCTION DE GAMMAUIJ:GAMMAPHIUIJ ET DE GAMMAUIJ:GAMMAUIJ.
         do i = 1, 3
            do k = 1, nbGauss
               RW%GRADETA(1:nbPhiU,i,k) = 
     &         RW%GRADETA(1:nbPhiU,i,k) +
     &         GammaUk(i,1,k)*GradPhiU(1:nbPhiU,1,k) +
     &         GammaUk(i,2,k)*GradPhiU(1:nbPhiU,2,k) + 
     &         GammaUk(i,3,k)*GradPhiU(1:nbPhiU,3,k)
            enddo
         enddo

! CALCUL DU RW%RESIDU DE LA DERIVEE DE GATEAU DE LA DISSIPATION VISQUEUSE
         do n = 1,nbPhiU
            call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,1))
            call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,2))
            call DZEROS(nbPhiT, RW%VRESIDU(1:nbPhiT,3))

            do k = 1, nbGauss
               do i = 1, 3 
                  RW%VRESIDU(1:nbPhiT,i) = 
     &            RW%VRESIDU(1:nbPhiT,i) +
     &            (RW%GRADETA(n,i,k)*RW%ETA(1:nbPhiT,k) + 
     &             GammaUijGammaUij(k)*PhiU(n,k)*GradPhiT(:,i,k))*
     &             4.0d0*muk(k)*RW%TAU(k)*weight(k)
               enddo
            enddo 
            RW%VRESIDU(1:nbPhiT,1:3) = RW%VRESIDU(1:nbPhiT,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - 
     &         RW%VRESIDU(1:nbPhiT,i)
            enddo
         enddo 
      endif 

      err = OK()
      return
      end subroutine SUPGViscousDissipation
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGTransportF
     &  (
     &  RW, ED, PhiU, nbPhiU, F, GradPhiF, nbPhiF, Uk, GradFk, nbGauss, 
     &  weight, jac, elDim, buildMat, diff, dU, elMat, elRHS, UNI, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:), intent(in)    :: GradFk
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      type(NodalInterp), intent(in)                   :: UNI
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: FOffset      = 0

      double precision, dimension(3)            :: UkpdUn       = 0.0d0
      double precision, dimension(3)            :: UkmdUn       = 0.0d0
      double precision                          :: invdU        = 0.0d0

! INITIALISATION
      FOffset = getElVarOffset(ED,'F',err)


      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                      + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                      + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

! INTEGRATION
         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiF) = 
     &      RW%RESIDU(1:nbPhiF) + 
     &      RW%ETA(n,k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)*weight(k)
         enddo
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiF)*F(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
         invdU = 1.0d0/dU

         do n = 1, 3*nbPhiU
            call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))
! INTEGRATION
            do k = 1, nbGauss

               call VectShiftNI
     &         (
     &         UNI, dU, Uk(1:3,k), n, k, UkpdUn, err
     &         )

               call VectShiftNI
     &         (
     &         UNI, -dU, Uk(1:3,k), n, k, UkmdUn, err
     &         )

               RW%RESIDU(1:nbPhiF) = 
     &         RW%RESIDU(1:nbPhiF) +
     &         ((UkpdUn(1)*GradFk(1,k) +
     &           UkpdUn(2)*GradFk(2,k) +
     &           UkpdUn(3)*GradFk(3,k)
     &          )*
     &          (UkpdUn(1)*GradPhiF(1:nbPhiF,1,k) + 
     &           UkpdUn(2)*GradPhiF(1:nbPhiF,2,k) +
     &           UkpdUn(3)*GradPhiF(1:nbPhiF,3,k)
     &          )-
     &          (UkmdUn(1)*GradFk(1,k) +
     &           UkmdUn(2)*GradFk(2,k) +
     &           UkmdUn(3)*GradFk(3,k)
     &          )*
     &          (UkmdUn(1)*GradPhiF(1:nbPhiF,1,k) + 
     &           UkmdUn(2)*GradPhiF(1:nbPhiF,2,k) +
     &           UkmdUn(3)*GradPhiF(1:nbPhiF,3,k)
     &          ))*RW%TAU(k)*weight(k)*0.5d0*invdU
            enddo
            RW%RESIDU(1:nbPhiF) = 
     &      RW%RESIDU(1:nbPhiF)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = FOffset + 1
            LINDEX = FOffset + nbPhiF
            CINDEX = n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         enddo 
      endif 

      err = OK()
      return
      end subroutine SUPGTransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGMassF
     &  (
     &  RW, ED, PhiU, nbPhiU, dFdt, PhiF, GradPhiF, nbPhiF, Uk, dFkdt, 
     &  invdt, nbGauss, weight, jac, elDim, buildMat, diff, dU, elMat, 
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(NS3DResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: dFkdt
      double precision, intent(in)                    :: invdt
      integer, intent(in)                             :: nbGauss
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, intent(in)                    :: dU
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: FOffset      = 0

! INITIALISATION
      FOffset = getElVarOffset(ED,'F',err)

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                   + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                   + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

         do k = 1, nbGauss
            RW%RESIDU(1:nbPhiF) =
     &      RW%RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiF)*invdt
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiF)*DFDT(n)
      enddo

! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
! CONSTRUCTION DU TERME DE SUPGMassF
         do n = 1, nbPhiU
            do i = 1, 3
               call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

               do k = 1, nbGauss
                  RW%RESIDU(1:nbPhiF) =
     &            RW%RESIDU(1:nbPhiF) +
     &            DFkDt(k)*(PhiU(n,k)*GradPhiF(1:nbPhiF,i,k))*
     &            RW%TAU(k)*weight(k)
               enddo 
               RW%RESIDU(1:nbPhiF) = 
     &         RW%RESIDU(1:nbPhiF)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
               FINDEX = FOffset + 1
               LINDEX = FOffset + nbPhiF
               CINDEX = n + (i-1)*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE

               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiF)
            enddo 
         enddo
      endif

      err = OK()
      return
      end subroutine SUPGMassF
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function evalTau(U, elDim, K, err)
      implicit none
! ARGUMENT(S)

      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:), intent(in)      :: elDim
      double precision, intent(in)                    :: K
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision                          :: he
      double precision                          :: NRMU
      double precision                          :: omega

! CALCUL DE RW%TAU
      NRMU = U(1)*U(1) + U(2)*U(2) + U(3)*U(3)
      NRMU = DSQRT(NRMU)

      if(NRMU < 1.0d-6)then
         evalTau = 0.0d0
         return
      endif

      he = 
     &   elDim(1)*U(1) * elDim(1)*U(1) +
     &   elDim(2)*U(2) * elDim(2)*U(2) +
     &   elDim(3)*U(3) * elDim(3)*U(3)
      he = DSQRT(he)/NRMU

      omega   = evalOmega(he, NRMU, K)
      evalTau = he*omega/(2.0d0*NRMU)

      err = OK()
      return
      end function evalTau
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function evalDelta(U, elDim, K, err)
      implicit none
! ARGUMENT(S)
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:), intent(in)      :: elDim
      double precision, intent(in)                    :: K
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision                          :: he
      double precision                          :: NRMU
      double precision                          :: omega

! CALCUL DE DELTA
      NRMU = U(1)*U(1) + U(2)*U(2) + U(3)*U(3)
      NRMU = DSQRT(NRMU)

      if(NRMU < 1.0d-6)then
         evalDelta = 0.0d0
         return
      endif

      he = 
     &   elDim(1)*U(1) * elDim(1)*U(1) +
     &   elDim(2)*U(2) * elDim(2)*U(2) +
     &   elDim(3)*U(3) * elDim(3)*U(3)
      he = DSQRT(he)/NRMU
      
      omega     = evalOmega(he, NRMU, K)
      evalDelta = 0.5d0*he*NRMU*omega

      err = OK()
      return
      end function evalDelta
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function evalOmega(he, NRMU, K)
      implicit none 
! ARGUMENT(S)
      double precision, intent(in)              :: he
      double precision, intent(in)              :: NRMU
      double precision, intent(in)              :: K

! VARIABLE(S)
      double precision                          :: Pe

! EXCEPTION
      if(abs(K) < 1.0d-12)then
         evalOmega = 1.0d0
         return
      endif

! CALCUL DU NOMBRE DE PECLET
!       Pe    = NRMU*he/(2.0d0*K)

! OPTIMAL
      select case(trim(TAUTYPE))
      case('OPTIMAL')
         Pe    = NRMU*he/(2.0d0*K)
         evalOmega = 1.0d0/tanh(Pe)-1.0d0/Pe

! SHAKIB
      case('SHAKIB')
         Pe    = NRMU*he/(2.0d0*K)
         evalOmega = 1.0d0/sqrt(1.0d0+1.0d0/Pe**2.0d0)

! SHAKIB
      case('SHAKIB2')
         Pe    = NRMU*he/(2.0d0*K)
         evalOmega = 1.0d0/sqrt(1.0d0+9.0d0/Pe**2.0d0)

! DOUBLEMENT ASYMPTOTIQUE
      case('DBLASYMP')
         Pe    = NRMU*he/(2.0d0*K)
         if(0.0d0<=Pe .and. Pe<1.0d0)then
            evalOmega = Pe
         else
            evalOmega = 1.0d0
         endif

! CRITIQUE
      case('CRITIC')
         Pe    = NRMU*he/(2.0d0*K)
         if(0.0d0<=Pe .and. Pe<=1.0d0)then
            evalOmega = 0.0d0
         else
            evalOmega = 1.0d0-1.0d0/Pe
         endif

      case default
         call WriteErrMessage(INVALID_ARG_ERR(), 'evalOmega')
      end select

      return
      end function evalOmega
!======================================================================!
!                                                                      !
!======================================================================!
      end module NS3DResiduMod