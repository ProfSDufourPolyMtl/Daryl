      module NS3DTurbulenceMod
      use IOStreamMod
      use ErrorMod
      use BlasAddonsMod
      use NodalInterpolationMod
      implicit none 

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
      subroutine NSEddyViscosity
     &  (
     &  EddyType, n, CSk, delta, GammaUk, OmegaUk, nuTurbk, err
     &  )
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: EddyType
      integer, intent(in)                             :: n
      double precision, dimension(:), intent(inout)   :: Csk
      double precision, intent(in)                    :: delta
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:,:), intent(in)  :: OmegaUk
      double precision, dimension(:), intent(inout)   :: nuTurbk
      integer, intent(out)                            :: err

! VARIABLE(S)

! EVALUATION DE LA VISCOSITE TURBULENTE
      select case(trim(EddyType))
      case('SMAGORINSKY') 
         call NSSmagVisc(n, Csk, delta, GammaUk, nuTurbk, err)

!       case('GERMANO') 
!          call NSSmagVisc(n, Csk, delta, GammaUk, nuTurbk, err)
! 
!       case('PIOMELLI') 
!          call NSSmagVisc(n, Csk, delta, GammaUk, nuTurbk, err)

      case('WALE') 
         call NSWALEVisc(n, Csk, delta, GammaUk, OmegaUk, nuTurbk, err)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'EddyViscosity')
      end select

      return
      end subroutine NSEddyViscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSDEddyViscosity
     &  (
     &  EddyType, n, CSk, delta, NIU, GammaUk, OmegaUk, dnuTurbk, dU, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: EddyType
      integer, intent(in)                             :: n
      double precision, dimension(:), intent(inout)   :: Csk
      double precision, intent(in)                    :: delta
      type(NodalInterp), intent(inout)                :: NIU     
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:,:), intent(in)  :: OmegaUk
      double precision, dimension(:,:), intent(inout) :: dnuTurbk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err


! EVALUATION DE LA DERIVEE DE LA VISCOSITE TURBULENTE
      select case(trim(EddyType))
      case('SMAGORINSKY')
         call NSDSmagVisc
     &   (
     &   n, CSk, delta, NIU, GammaUk, dnuTurbk, dU, err
     &   )

      case('GERMANO')
         call NSDSmagVisc
     &   (
     &   n, CSk, delta, NIU, GammaUk, dnuTurbk, dU, err
     &   )

      case('PIOMELLI')
         call NSDSmagVisc
     &   (
     &   n, CSk, delta, NIU, GammaUk, dnuTurbk, dU, err
     &   )

      case('WALE')
         call NSDWALEVisc
     &   (
     &   n, CSk, delta, NIU, GammaUk, OmegaUk, dnuTurbk, dU, err
     &   )

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DEddyViscosity')
      end select

      return
      end subroutine NSDEddyViscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSSmagVisc(n, Csk, delta, GammaUk, nuTurbk, err)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                             :: n
      double precision, dimension(:), intent(in)      :: Csk
      double precision, intent(in)                    :: delta
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(inout)   :: nuTurbk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: GammaUkNorm

! CALCUL DE LA VISCOSITE SELON LE MODELE DE SMAGORINSKY
      do k = 1, n
         GammaUkNorm = DFRONORM(3, GammaUk(1:3,1:3,k))
         nuTurbk(k) = Csk(k)*delta**2.0d0*GammaUkNorm
      enddo

      err = OK()
      return
      end subroutine NSSmagVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSDSmagVisc
     &  (
     &  n, CSk, delta, NIU, GammaUk, dnuTurbk, dU, err
     &  )
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                             :: n
      double precision, dimension(:), intent(inout)   :: Csk
      double precision, intent(in)                    :: delta      
      type(NodalInterp), intent(inout)                :: NIU
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(inout) :: dnuTurbk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: nbPhiU
      double precision                          :: invDu
      double precision                          :: GammaUkPdUnNorm
      double precision                          :: GammaUkMdUnNorm

      double precision, dimension(3,3)          :: GammaUkdUn

! INITIALISATION
      invDu = 0.5d0/dU

! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiU = getNBNI(NIU)
      
! CALCUL DE LA DERIVEE DE LA VISCOSITE TURBULENTE
      do k = 1, n
         do i = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      NIU, dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )
            GammaUkPdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON SHIFT A GAUCHE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      NIU, -dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )
            GammaUkMdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
            dnuTurbk(i,k) = invDu*Csk(k)*delta**2.0d0*
     &                     (GammaUkPdUnNorm - GammaUkMdUnNorm)
         enddo 
      enddo

      err = OK()
      return
      end subroutine NSDSmagVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSWALEVisc
     &  (
     &  nn, CSk, delta, GammaUk, OmegaUk, nuTurbk, err
     &  )
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                             :: nn
      double precision, dimension(:), intent(inout)   :: Csk
      double precision, intent(in)                    :: delta
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:,:), intent(in)  :: OmegaUk
      double precision, dimension(:), intent(inout)   :: nuTurbk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: l
      integer                                   :: n
      integer                                   :: k
      double precision                          :: SijSij
      double precision                          :: WijWij
      double precision                          :: IVSW
      double precision                          :: SdijSdij
      double precision                          :: dtmp

! CALCUL DE LA VISCOSITE SELON LE MODELE DE SMAGORINSKY
      do k = 1, nn
         SijSij   = 0.0d0
         WijWij   = 0.0d0
         IVSW     = 0.0d0
         SdijSdij = 0.0d0


         do i = 1, 3
            do j = 1, 3
               SijSij = SijSij + GammaUk(i,j,k)*GammaUk(i,j,k)
               WijWij = WijWij + OmegaUk(i,j,k)*OmegaUk(i,j,k)

               do n = 1, 3
                  do l = 1, 3
                     IVSW = IVSW + GammaUk(i,n,k)*GammaUk(n,j,k)
     &                           * OmegaUk(j,l,k)*OmegaUk(l,i,k)
                  enddo
               enddo
            enddo 
         enddo

         SdijSdij = (SijSij*SijSij + WijWij*WijWij)/6.0d0 
     &            + 2.0d0*SijSij*WijWij/3.0d0 + 2.0d0*IVSW

         if(SdijSdij < 0.0d0) SdijSdij = 0.0d0
         
         if(SdijSdij>0.0d0 .or. SijSij>0.0d0)then
            nuTurbk(k) = Csk(k)*delta**2.0d0
     &                 * SdijSdij**(3.0d0/2.0d0)
     &                 / (SijSij**(5.0d0/2.0d0)
     &                 +  SdijSdij**(5.0d0/4.0d0))
         else
            nuTurbk(k) = 0.0d0
         endif         

      enddo

      err = OK()
      return
      end subroutine NSWALEVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSDWALEVisc
     &  (
     &  nn, CSk, delta, NIU, GammaUk, OmegaUk, dnuTurbk, dU, err
     &  )
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                             :: nn
      double precision, dimension(:), intent(inout)   :: Csk
      double precision, intent(in)                    :: delta
      type(NodalInterp), intent(inout)                :: NIU
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:,:), intent(in)  :: OmegaUk
      double precision, dimension(:,:), intent(inout) :: dnuTurbk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: m
      integer                                   :: k
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: l
      integer                                   :: n
      integer                                   :: nbPhiU
      double precision                          :: invDu
      double precision                          :: nuTurbPdU
      double precision                          :: nuTurbMdU
      double precision                          :: SijSij
      double precision                          :: WijWij
      double precision                          :: IVSW
      double precision                          :: SdijSdij

      double precision, dimension(3,3)          :: GammaUkdUn
      double precision, dimension(3,3)          :: OmegaUkdUn
      
! NOTE : 
! Cw PEUT ETRE CALCULER A PARTIR DE Cs VOIR 
! NICOUD ET DUCROS 1999 
! Subgrid-Scale Stress Modelling Based on the 
! Square of the Velocity Gradient Tensor
! 
! DANS LE MEME ARTICLE ON DIT QUE LES MEILLEURS RESULTATS ONT ETE
! OBTENUS AVEC Cw = 0.5D0. ICI, ON SUPPOSE QUE Csk(k) = Cw^2. EN SOMME,
! POUR AVOIR Cw = 0.5D0, IL FAUT METTRE Cs = 0.25D0 DANS L'INTERFACE.      

! INITIALISATION
      invDu = 0.5d0/dU
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiU = getNBNI(NIU)

! CALCUL DE LA DERIVEE DE LA VISCOSITE TURBULENTE
      do k = 1, nn
         do m = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      NIU, dU, GammaUk(1:3,1:3,k), m, k, GammaUkdUn(1:3,1:3), err
     &      )

            call VectShiftBkNIOmega
     &      (
     &      NIU, dU, OmegaUk(1:3,1:3,k), m, k, OmegaUkdUn(1:3,1:3), err
     &      )

! VARIATION A DROITE DE LA VISCOSITE
            SijSij   = 0.0d0
            WijWij   = 0.0d0
            IVSW     = 0.0d0
            SdijSdij = 0.0d0

            do i = 1, 3
               do j = 1, 3
                  SijSij = SijSij+GammaUk(i,j,k)*GammaUk(i,j,k)
                  WijWij = WijWij+OmegaUk(i,j,k)*OmegaUk(i,j,k)

                  do n = 1, 3
                     do l = 1, 3
                        IVSW=IVSW+GammaUk(i,n,k)*GammaUk(n,j,k)
     &                           *OmegaUk(j,l,k)*OmegaUk(l,i,k)
                     enddo
                  enddo
               enddo 
            enddo

            SdijSdij = (SijSij*SijSij + WijWij*WijWij)/6.0d0 
     &                + 2.0d0*SijSij*WijWij/3.0d0 + 2.0d0*IVSW

            if(SdijSdij < 0.0d0) SdijSdij = 0.0d0

            if(SdijSdij>0.0d0 .or. SijSij>0.0d0)then
               nuTurbPdU = Csk(k)*delta**2.0d0
     &                   * SdijSdij**(3.0d0/2.0d0)
     &                   / (SijSij**(5.0d0/2.0d0) 
     &                   +  SdijSdij**(5.0d0/4.0d0))
            else
               nuTurbPdU = 0.0d0
            endif

! ON SHIFT A GAUCHE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      NIU, -dU, GammaUk(1:3,1:3,k), m, k, GammaUkdUn(1:3,1:3), err
     &      )

            call VectShiftBkNIOmega
     &      (
     &      NIU, -dU, OmegaUk(1:3,1:3,k), m, k, OmegaUkdUn(1:3,1:3), err
     &      )


! VARIATION A GAUCHE DE LA VISCOSITE
            SijSij   = 0.0d0
            WijWij   = 0.0d0
            IVSW     = 0.0d0
            SdijSdij = 0.0d0

            do i = 1, 3
               do j = 1, 3
                  SijSij = SijSij+GammaUk(i,j,k)*GammaUk(i,j,k)
                  WijWij = WijWij+OmegaUk(i,j,k)*OmegaUk(i,j,k)

                  do n = 1, 3
                     do l = 1, 3
                        IVSW=IVSW+GammaUk(i,n,k)*GammaUk(n,j,k)
     &                           *OmegaUk(j,l,k)*OmegaUk(l,i,k)
                     enddo
                  enddo
               enddo 
            enddo

            SdijSdij = (SijSij*SijSij + WijWij*WijWij)/6.0d0 
     &                + 2.0d0*SijSij*WijWij/3.0d0 + 2.0d0*IVSW

            if(SdijSdij < 0.0d0) SdijSdij = 0.0d0

            if(SdijSdij>0.0d0 .or. SijSij>0.0d0)then
               nuTurbMdU = Csk(k)*delta**2.0d0
     &                   * SdijSdij**(3.0d0/2.0d0)
     &                   / (SijSij**(5.0d0/2.0d0) 
     &                   +  SdijSdij**(5.0d0/4.0d0))
            else
               nuTurbMdU = 0.0d0
            endif

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
            dnuTurbk(m,k) = invDu*(nuTurbPdU - nuTurbMdU)
         enddo 
      enddo

      err = OK()
      return
      end subroutine NSDWALEVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSEddyThermalDiffusivity(nuTurbk, Prt, aTurbk, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)      :: nuTurbk
      double precision, intent(in)                    :: Prt
      double precision, dimension(:), intent(inout)   :: aTurbk
      integer, intent(out)                            :: err


! NOTE : 
! C'EST UN MODELE LE PLUS SIMPLE IL FAUDRA VOIR A IMPLEMENTER 
! UN MODELE PLUS COMPLET.
      aTurbk = nuTurbk/Prt

      err = OK()
      return 
      end subroutine NSEddyThermalDiffusivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSDEddyThermalDiffusivity(dnuTurbk,Prt,daTurbk,err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:,:), intent(in)    :: dnuTurbk
      double precision, intent(in)                    :: Prt
      double precision, dimension(:,:), intent(inout) :: daTurbk
      integer, intent(out)                            :: err


! NOTE : 
! C'EST UN MODELE LE PLUS SIMPLE IL FAUDRA VOIR A IMPLEMENTER 
! UN MODELE PLUS COMPLET.
      daTurbk = dnuTurbk/Prt

      err = OK()
      return 
      end subroutine NSDEddyThermalDiffusivity
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NSPiomelli
     &  (
     &  delta, SijHat, UiUjHat, UiHat, CBijHat, err 
     &  )
      implicit none 
! ARGUMENTS
      double precision,intent(in)                     :: delta
      double precision, dimension(3,3), intent(in)    :: SijHat
      double precision, dimension(3,3), intent(in)    :: UiUjHat
      double precision, dimension(3), intent(in)      :: UiHat
      double precision, dimension(3,3), intent(in)    :: CBijHat
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i
      integer                                         :: j
      double precision, dimension(3,3)                :: trLij
      double precision                                :: Aij
      double precision                                :: Lij
      double precision                                :: AmnAmn
      double precision                                :: SijHatNorm
      double precision                                :: CD


! EVALUATION DE LA "CONSTANTE" DYNAMIQUE
      trLij      = 0.0d0
      CD         = 0.0d0
      AmnAmn     = 0.0d0
      SijHatNorm = DFRONORM(3, SijHat)

      do i = 1, 3
         trLij(1,1) = trLij(1,1) + 
     &   (UiUjHat(i,i) - UiHat(i)*UiHat(i))
      enddo
      trLij(1,1) = trLij(1,1)/3.0d0
      trLij(2,2) = trLij(1,1)
      trLij(3,3) = trLij(1,1)

      do i = 1, 3
         do j = 1, 3
            Aij    = -2.0d0*delta**2.0d0*SijHatNorm*SijHat(i,j)
            AmnAmn = AmnAmn + Aij*Aij
            Lij    = UiUjHat(i,j) - UiHat(i)*UiHat(j) - trLij(i,j)

            CD = CD + (Lij + CBijHat(i,j))*Aij
         enddo
      enddo

      if(AmnAmn > 1.0d-12)then
         CD = CD/AmnAmn
      else
         CD = 0.0d0
      endif 

      if(CD > 0.04d0)  CD = 0.04d0
      if(CD < 0.0d0)   CD = 0.0d0

      NSPiomelli = CD

      err = OK()
      return
      end function NSPiomelli
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NSGermano
     &  (
     &  delta, SijHat, UiUjHat, UiHat, BijHat, err 
     &  )
      implicit none 
! ARGUMENTS
      double precision,intent(in)                     :: delta
      double precision, dimension(3,3), intent(in)    :: SijHat
      double precision, dimension(3,3), intent(in)    :: UiUjHat
      double precision, dimension(3), intent(in)      :: UiHat
      double precision, dimension(3,3), intent(in)    :: BijHat
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i
      integer                                         :: j
      double precision, dimension(3,3)                :: trLij
      double precision                                :: Aij
      double precision                                :: Mij
      double precision                                :: Lij
      double precision                                :: MklMkl
      double precision                                :: SijHatNorm
      double precision                                :: CD

! EVALUATION DE LA "CONSTANTE" DYNAMIQUE
      CD         = 0.0d0
      trLij      = 0.0d0
      MklMkl     = 0.0d0
      SijHatNorm = DFRONORM(3, SijHat)

      do i = 1, 3
         trLij(1,1) = trLij(1,1) + 
     &   (UiUjHat(i,i) - UiHat(i)*UiHat(i))
      enddo
      trLij(1,1) = trLij(1,1)/3.0d0
      trLij(2,2) = trLij(1,1)
      trLij(3,3) = trLij(1,1)

! EVALUATION DE LA "CONSTANTE" DYNAMIQUE
      do i = 1, 3
         do j = 1, 3
            Aij    = -2.0d0*delta**2.0d0*SijHatNorm*SijHat(i,j)
            Mij    = Aij - BijHat(i,j)
            MklMkl = MklMkl + Mij*Mij
            Lij    = UiUjHat(i,j) - UiHat(i)*UiHat(j) - trLij(i,j)

            CD = CD + Lij*Mij
         enddo
      enddo

      if(MklMkl > 1.0d-12)then
         CD = CD/MklMkl
      else
         CD = 0.0d0
      endif 

      if(CD > 0.04d0)  CD = 0.04d0
      if(CD < 0.0d0)   CD = 0.0d0

      NSGermano = CD

      err = OK()
      return
      end function NSGermano
!======================================================================!
!                                                                      !
!======================================================================!
      end module NS3DTurbulenceMod