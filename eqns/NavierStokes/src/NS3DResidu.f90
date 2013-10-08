      module NS3DResiduMod
      use ErrorMod
      use BlasAddonsMod
      use ElementMod
      use MeshMod ! DG
      use QuadratureMod
      use NodalInterpolationMod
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
! ATTENTION : LA TAILLE DE CES VARIABLES NE DOIT PAS DEPASSER 2GO SINON SIGSEGV.
      double precision,dimension(MAXNBELDOF),private         :: RESIDU
      double precision, dimension(MAXNBELDOF),private        :: ERESIDU ! DG
      double precision,dimension(MAXNBELDOF,3),private       :: VRESIDU
      double precision,dimension(MAXNBELDOF,MAXQUAD),private :: DVRESIDU
      double precision,dimension(MAXVARDOF,MAXQUAD),private  :: ETA
      double precision,dimension(MAXVARDOF,3,MAXQUAD),private::GRADETA
      double precision,dimension(MAXVARDOF,3,3,MAXQUAD),private::HESETA
      double precision, dimension(MAXQUAD), private          :: TAU
      double precision, dimension(MAXELVAR,MAXELVAR),private :: DGMat
      double precision, dimension(MAXELVAR),private          :: DGRHS
      double precision, dimension(MAXELVAR),private          :: DGdSOL
      double precision, dimension(MAXELVAR),private          :: W1
      double precision, dimension(MAXELVAR),private          :: W2
      double precision, dimension(MAXELVAR),private          :: W3  
      double precision, dimension(MAXELVAR),private          :: W4
      integer, dimension(MAXELVAR),private                   :: W5
      double precision, dimension(MAXELVAR),private          :: L
      double precision, dimension(MAXELVAR),private          :: R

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
      subroutine PressCont
     &  (
     &  ED, A, U, PhiU, GradPhiU, nbPhiU, P, PhiP, nbPhiP, nbGauss, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL DU RESIDU DE PRESSION ET DE CONTINUITE
      do l = 1, nbPhiP
         call DZEROS(3*nbPhiU, RESIDU(1:3*nbPhiU))
! INTEGRATION
         do i = 1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            do k = 1, nbGauss
! RESIDU i
               RESIDU(FINDEX:LINDEX) =
     &         RESIDU(FINDEX:LINDEX) +
     &         PhiP(l,k)*GradPhiU(:,i,k)*weight(k)
            enddo
         enddo
         RESIDU(1:3*nbPhiU) = 
     &   RESIDU(1:3*nbPhiU)*ABS(jac)*A

         CINDEX = POffset + l
         FINDEX = 1
         LINDEX = 3*nbPhiU

         if(buildMat) then
            elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
     &                                  - RESIDU(1:3*nbPhiU)
! SYMETRIE
            elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
     &                                  - RESIDU(1:3*nbPhiU)
         endif 

         elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                        + RESIDU(1:3*nbPhiU)*P(l)
! SYMETRIE
         do n = 1, 3*nbPhiU
            elRHS(CINDEX) = elRHS(CINDEX) + RESIDU(n)*U(n)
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
     &  ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, rhok, nbGauss,  
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL dU RESIDU DE CONVECTION EN U
! RESIDU  (U.grad)PhiUn*PhiUm
      do n = 1, nbPhiU
         call DZEROS(nbPhiU,RESIDU(1:nbPhiU))

         do k = 1, nbGauss
! RESIDU
            RESIDU(1:nbPhiU) = 
     &      RESIDU(1:nbPhiU) + 
     &      ( Uk(1,k)*GradPhiU(n,1,k) +
     &        Uk(2,k)*GradPhiU(n,2,k) +
     &        Uk(3,k)*GradPhiU(n,3,k)
     &      )*weight(k)*rhok(k)*PhiU(:,k)
         enddo
         RESIDU(1:nbPhiU)=RESIDU(1:nbPhiU)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RESIDU(1:nbPhiU)
            endif

            elRHS(FINDEX:LINDEX) =
     &      elRHS(FINDEX:LINDEX) -
     &      RESIDU(1:nbPhiU)*U(CINDEX)
         enddo
      enddo


! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      call DConvectionU
     &  (
     &  ED, PhiU, nbPhiU, GradUk, rhok, nbGauss, weight, jac, buildMat, 
     &  diff, elMat, err
     &  ) 

      err = OK()
      return
      end subroutine ConvectionU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DConvectionU
     &  (
     &  ED, PhiU, nbPhiU, GradUk, rhok, nbGauss, weight, jac, buildMat, 
     &  diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! RESIDU (gradj(Ui))PhiUn*PhiUm
      do n = 1, nbPhiU
         do i = 1, 3
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU, i))
         enddo 

! INTEGRATION
         do k = 1, nbGauss
! RESIDU i 
            do j = 1, 3
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = (i-1)*nbPhiU + nbPhiU

                  VRESIDU(FINDEX:LINDEX, j) =
     &            VRESIDU(FINDEX:LINDEX, j) +
     &            rhok(k)*GradUk(i,j,k)*weight(k)*PhiU(n,k)*PhiU(:,k)
               enddo
            enddo 
         enddo
         VRESIDU(1:3*nbPhiU,1:3) =
     &   VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

         do j = 1, 3
            CINDEX = (j-1)*nbPhiU + n

            elMat(1:3*nbPhiU, CINDEX) =
     &      elMat(1:3*nbPhiU, CINDEX) +
     &      VRESIDU(1:3*nbPhiU, j)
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
     &  ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, GammaUk, muk, dmuk, 
     &  nbGauss, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,i))
         enddo

         do k= 1, nbGauss
! A11
            VRESIDU(1:nbPhiU,1) =
     &      VRESIDU(1:nbPhiU,1) +
     &      (2.0d0*GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*muk(k)

! A21
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            VRESIDU(FINDEX:LINDEX,1) =
     &      VRESIDU(FINDEX:LINDEX,1) +
     &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,1,k)*
     &      weight(k)*muk(k)

! A31
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            VRESIDU(FINDEX:LINDEX,1) =
     &      VRESIDU(FINDEX:LINDEX,1) +
     &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,1,k)*
     &      weight(k)*muk(k)

! A12
            VRESIDU(1:nbPhiU,2) =
     &      VRESIDU(1:nbPhiU,2) +
     &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,2,k)*
     &      weight(k)*muk(k)

! A22
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            VRESIDU(FINDEX:LINDEX,2) =
     &      VRESIDU(FINDEX:LINDEX,2) +
     &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &       2.0d0*GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*muk(k)

! A32
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            VRESIDU(FINDEX:LINDEX,2) =
     &      VRESIDU(FINDEX:LINDEX,2) +
     &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,2,k)*
     &      weight(k)*muk(k)

! A13
            VRESIDU(1:nbPhiU,3) =
     &      VRESIDU(1:nbPhiU,3) +
     &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,3,k)*
     &      weight(k)*muk(k)

! A23
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            VRESIDU(FINDEX:LINDEX,3) =
     &      VRESIDU(FINDEX:LINDEX,3) +
     &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,3,k)*
     &      weight(k)*muk(k)

! A33
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            VRESIDU(FINDEX:LINDEX,3) =
     &      VRESIDU(FINDEX:LINDEX,3) +
     &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &       2.0d0*GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*muk(k)
         enddo
         VRESIDU(1:3*nbPhiU,1:3) =
     &   VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

         if(buildMat) then
            do i =1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(1:3*nbPhiU,CINDEX) = 
     &         elMat(1:3*nbPhiU,CINDEX) + 
     &         VRESIDU(1:3*nbPhiU,i)
            enddo
         endif 

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            elRHS(1:3*nbPhiU) = 
     &      elRHS(1:3*nbPhiU) - 
     &      VRESIDU(1:3*nbPhiU,i)*U(CINDEX)
        enddo
      enddo

! TERME A AJOUTER POUR LA DERIVEE NUMERIQUE
      call DViscous
     &  (
     &  ED, GradPhiU, nbPhiU, GammaUk, dmuk, nbGauss, weight, jac,  
     &  buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine Viscous
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DViscous
     &  (
     &  ED, GradPhiU, nbPhiU, GammaUk, dmuk, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         call DZEROS(3*nbPhiU, DVRESIDU(1:3*nbPhiU,k))
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            DVRESIDU(FINDEX:LINDEX,k) = 
     &      GammaUk(1,i,k)*GradPhiU(1:nbPhiU,1,k) +
     &      GammaUk(2,i,k)*GradPhiU(1:nbPhiU,2,k) +
     &      GammaUk(3,i,k)*GradPhiU(1:nbPhiU,3,k)
         enddo
      enddo

! CONSTRUCTION DU TERME ADDITIONNEL POUR LA DERIVEE DU TERME VISQUEUX
      do n = 1, 3*nbPhiU
         call DZEROS(3*nbPhiU, RESIDU(1:3*nbPhiU))

! INTEGRATION
         do k = 1, nbGauss
            RESIDU(1:3*nbPhiU) = 
     &      RESIDU(1:3*nbPhiU) +
     &      2.0d0*dmuk(n,k)*weight(k)*
     &      DVRESIDU(1:3*nbPhiU,k)
         enddo
         RESIDU(1:3*nbPhiU) = 
     &   RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         elMat(1:3*nbPhiU,n) = 
     &   elMat(1:3*nbPhiU,n) + 
     &   RESIDU(1:3*nbPhiU)
      enddo

      err = OK()
      return
      end subroutine DViscous
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MassU
     &  (
     &  ED, dUdt, PhiU, nbPhiU, dt, rhok, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dUdt
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, intent(in)                    :: dt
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
      double precision                          :: invdt


! INITIALISATION
      invdt = 1.0d0/dt

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiU
         call DZEROS(nbPhiU, RESIDU(1:nbPhiU))

         do k = 1, nbGauss
            RESIDU(1:nbPhiU) =
     &      RESIDU(1:nbPhiU) +
     &      rhok(k)*PhiU(n,k)*weight(k)*PhiU(1:nbPhiU,k) 
         enddo 
         RESIDU(1:nbPhiU)=RESIDU(1:nbPhiU)*ABS(jac)

         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RESIDU(1:nbPhiU)*invdt
            endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      RESIDU(1:nbPhiU)*dUdt(CINDEX)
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
     &  ED, U, PhiU, nbPhiU, Omega, rhok, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         call DZEROS(nbPhiU, RESIDU(1:nbPhiU))

         do k = 1, nbGauss
            RESIDU(1:nbPhiU) =
     &      RESIDU(1:nbPhiU) +
     &      rhok(k)*PhiU(n,k)*PhiU(1:nbPhiU,k)*weight(k)
         enddo 
         RESIDU(1:nbPhiU)=RESIDU(1:nbPhiU)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            CINDEX = n
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(3)*RESIDU(1:nbPhiU)

            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(2)*RESIDU(1:nbPhiU)

				CINDEX = nbPhiU + n
				FINDEX = 1
				LINDEX = nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(3)*RESIDU(1:nbPhiU)

				FINDEX = 2*nbPhiU + 1
				LINDEX = 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(1)*RESIDU(1:nbPhiU)

				CINDEX = 2*nbPhiU + n
				FINDEX = 1
				LINDEX = nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(2)*RESIDU(1:nbPhiU)

				FINDEX = nbPhiU + 1
				LINDEX = nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(1)*RESIDU(1:nbPhiU)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
			CINDEX = n
			FINDEX = nbPhiU + 1
			LINDEX = nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(3)*RESIDU(1:nbPhiU)*U(CINDEX)

			FINDEX = 2*nbPhiU + 1
			LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(2)*RESIDU(1:nbPhiU)*U(CINDEX)

			CINDEX = nbPhiU + n
			FINDEX = 1
			LINDEX = nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(3)*RESIDU(1:nbPhiU)*U(CINDEX)

			FINDEX = 2*nbPhiU + 1
			LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(1)*RESIDU(1:nbPhiU)*U(CINDEX)

			CINDEX = 2*nbPhiU + n
			FINDEX = 1
			LINDEX = nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(2)*RESIDU(1:nbPhiU)*U(CINDEX)

			FINDEX = 2*nbPhiU + 1
			LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(1)*RESIDU(1:nbPhiU)*U(CINDEX)
      enddo 

      err = OK()
      return
      end subroutine Coriolis
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TransportF
     &  (
     &  ED, PhiU, nbPhiU, Uk, F, PhiF, GradPhiF, nbPhiF, GradFk, 
     &  nbGauss, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL dU RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RESIDU(1:nbPhiF))

! INTEGRATION
         do k = 1, nbGauss
            RESIDU(1:nbPhiF) = 
     &      RESIDU(1:nbPhiF) +
     &      (Uk(1,k)*GradPhiF(n,1,k) + 
     &       Uk(2,k)*GradPhiF(n,2,k) +
     &       Uk(3,k)*GradPhiF(n,3,k) 
     &      )*weight(k)*PhiF(1:nbPhiF,k)
         enddo
         RESIDU(1:nbPhiF)=RESIDU(1:nbPhiF)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RESIDU(1:nbPhiF)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RESIDU(1:nbPhiF)*F(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      call DTransportF
     &  (
     &  ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine TransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DTransportF
     &  (
     &  ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL dU RESIDU DE LA DERIVEE DE L'EQUATION DE TRANSPORT
! D(U*Gard(F)*PhiF)/dU
      FINDEX = FOffset + 1
      LINDEX = FOffset + nbPhiF

      do n = 1, nbPhiU
         call DZEROS(nbPhiF, VRESIDU(1:nbPhiF,1))
         call DZEROS(nbPhiF, VRESIDU(1:nbPhiF,2))
         call DZEROS(nbPhiF, VRESIDU(1:nbPhiF,3))
! INTEGRATION
         do k = 1, nbGauss
!RESIDU i
            do i =1, 3
               VRESIDU(1:nbPhiF,i) = 
     &         VRESIDU(1:nbPhiF,i) +
     &         GradFk(i,k)*PhiU(n,k)*weight(k)*
     &         PhiF(1:nbPhiF,k)
            enddo
         enddo
         VRESIDU(1:nbPhiF,1:3) = 
     &   VRESIDU(1:nbPhiF,1:3)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      VRESIDU(1:nbPhiF,i)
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
     &  ED, dFdt, PhiF, nbPhiF, dt, nbGauss, weight, jac, buildMat, 
     &  diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, dimension(:,:), intent(in)    :: PhiF
      integer, intent(in)                             :: nbPhiF
      double precision, intent(in)                    :: dt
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
      double precision                          :: invdt

! INITIALISATION
      FOffset = getElVarOffset(ED,'F',err)
      invdt   = 1.0d0/dt

! CONSTRUCTION dU TERME DE MASSE
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RESIDU(1:nbPhiF))

         do k = 1, nbGauss
            RESIDU(1:nbPhiF) =
     &      RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*weight(k)*
     &      PhiF(1:nbPhiF,k)
         enddo 
         RESIDU(1:nbPhiF)=RESIDU(1:nbPhiF)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RESIDU(1:nbPhiF)*invdt
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RESIDU(1:nbPhiF)*dFdt(n)
      enddo

      err = OK()
      return
      end subroutine MassF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ConvectionT
     &  (
     &  ED, PhiU, nbPhiU, Uk, T, PhiT, GradPhiT, nbPhiT, GradTk, rhoCvk, 
     &  nbGauss, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL dU RESIDU DE L'EQUATION DE TRANSPORT U*Gard(T)*PhiT
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            RESIDU(1:nbPhiT) = 
     &      RESIDU(1:nbPhiT) +
     &      (Uk(1,k)*GradPhiT(n,1,k) + 
     &       Uk(2,k)*GradPhiT(n,2,k) +
     &       Uk(3,k)*GradPhiT(n,3,k)
     &      )*weight(k)*rhoCvk(k)*PhiT(1:nbPhiT,k)
         enddo
         RESIDU(1:nbPhiT)=RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      call DConvectionT
     &  (
     &  ED, PhiU, nbPhiU, PhiT, nbPhiT, GradTk, rhoCvk, nbGauss, 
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
     &  ED, nbPhiU, T, GradPhiT, nbPhiT, GradTk, Ckk, dCkk, nbGauss, 
     &  weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL DU RESIDU DU TERME DE DISSIPATION Gard(T)*GRAD(PhiT)
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            RESIDU(1:nbPhiT) = 
     &      RESIDU(1:nbPhiT) +
     &      (GradPhiT(n,1,k)*GradPhiT(1:nbPhiT,1,k) + 
     &       GradPhiT(n,2,k)*GradPhiT(1:nbPhiT,2,k) +
     &       GradPhiT(n,3,k)*GradPhiT(1:nbPhiT,3,k)
     &      )*weight(k)*Ckk(k)
         enddo
         RESIDU(1:nbPhiT)=RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME LINEAIRE, PAS DE TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAUX
      call DDiffusionT
     &  (
     &  ED, nbPhiU, GradPhiT, nbPhiT, GradTk, dCkk, nbGauss, weight,  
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
     &  ED, nbPhiU, GradPhiT, nbPhiT, GradTk, dCkk, nbGauss, weight,  
     &  jac, buildMat, diff, elMat,err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL DU RESIDU DU TERME DE DISSIPATION Gard(T)*GRAD(PhiT)
      do n = 1, 3*nbPhiU
         call DZEROS(nbPhiT, RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            RESIDU(1:nbPhiT) = 
     &      RESIDU(1:nbPhiT) +
     &      (GradTk(1,k)*GradPhiT(1:nbPhiT,1,k) + 
     &       GradTk(2,k)*GradPhiT(1:nbPhiT,2,k) +
     &       GradTk(3,k)*GradPhiT(1:nbPhiT,3,k)
     &      )*weight(k)*dCkk(n,k)
         enddo
         RESIDU(1:nbPhiT)=RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RESIDU(1:nbPhiT)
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
     &  ED, PhiU, nbPhiU, PhiT, nbPhiT, GradTk, rhoCvk, nbGauss, 
     &  weight, jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL DU RESIDU DE LA DERIVEE DU TERME DE CONVECTION
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

      do n = 1, nbPhiT
         call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,1))
         call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,2))
         call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,3))
! INTEGRATION
         do k = 1, nbGauss
!RESIDU i
            do i =1, 3
               VRESIDU(1:nbPhiT,i) = 
     &         VRESIDU(1:nbPhiT,i) +
     &         GradTk(i,k)*PhiU(n,k)*
     &         weight(k)*PhiT(1:nbPhiT,k)*rhoCvk(k)
            enddo
         enddo
         VRESIDU(1:nbPhiT,1:3) = 
     &   VRESIDU(1:nbPhiT,1:3)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      VRESIDU(1:nbPhiT,i)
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
     &  ED, GradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, muk, dmuk, nbGauss, 
     &  weight, jac, buildMat, diff, dU, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL DU RESIDU DE LA DISSIPATION VISQUEUSE
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

      call DZEROS(nbPhiT, RESIDU(1:nbPhiT))
      do k = 1, nbGauss
         GammaUijGammaUij = 0.0d0

         do i = 1, 3
            GammaUijGammaUij = GammaUijGammaUij 
     &                       + GammaUk(1,i,k)*GammaUk(1,i,k)
     &                       + GammaUk(2,i,k)*GammaUk(2,i,k)
     &                       + GammaUk(3,i,k)*GammaUk(3,i,k)
         enddo 
         
         RESIDU(1:nbPhiT) = RESIDU(1:nbPhiT) 
     &                    + 2.0d0*muk(k)*GammaUijGammaUij
     &                    * PhiT(1:nbPhiT,k)*weight(k)
      enddo 
      RESIDU(1:nbPhiT) = RESIDU(1:nbPhiT)*ABS(jac)

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RESIDU(1:nbPhiT)

! DERIVEE DE GATEAUX
      call DViscousDissipation
     &  (
     &  ED, GradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, muk, dmuk, nbGauss, 
     &  weight, jac, buildMat, diff, dU, elMat, elRHS, err
     &  )

      err = OK()
      return
      end subroutine ViscousDissipation
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DViscousDissipation
     &  (
     &  ED, GradPhiU, nbPhiU, PhiT, nbPhiT, GammaUk, muk, dmuk, nbGauss, 
     &  weight, jac, buildMat, diff, dU, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL DU RESIDU DE LA DERIVEE DU TERME DE CONVECTION
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

! EVALUATION
      ETA(1,1:nbGauss)                  = 0.0d0
      GRADETA(1:3*nbPhiU,1:3,1:nbGauss) = 0.0d0

! CONSTRUCTION DE GAMMAUIJ:GAMMAPHIUIJ ET DE GAMMAUIJ:GAMMAUIJ.
      do i = 1, 3
         ETA(1,1:nbGauss)= ETA(1,1:nbGauss)
     &                   + GammaUk(1,i,1:nbGauss)*GammaUk(1,i,1:nbGauss)
     &                   + GammaUk(2,i,1:nbGauss)*GammaUk(2,i,1:nbGauss)
     &                   + GammaUk(3,i,1:nbGauss)*GammaUk(3,i,1:nbGauss)

         do k = 1, nbGauss
            GRADETA(1:nbPhiU,i,k) = 
     &      GRADETA(1:nbPhiU,i,k) +
     &      GammaUk(i,1,k)*GradPhiU(1:nbPhiU,1,k) +
     &      GammaUk(i,2,k)*GradPhiU(1:nbPhiU,2,k) + 
     &      GammaUk(i,3,k)*GradPhiU(1:nbPhiU,3,k)
         enddo
      enddo

! CALCUL DU RESIDU DE LA DERIVEE DE GATEAU DE LA DISSIPATION VISQUEUSE
      do n = 1,nbPhiU
         call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,1))
         call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,2))
         call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,3))

         do k = 1, nbGauss
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n 
               VRESIDU(1:nbPhiT,i) = 
     &         VRESIDU(1:nbPhiT,i) +
     &         (2.0d0*dmuk(CINDEX,k)*ETA(1,k) +
     &          4.0d0*muk(k)*GRADETA(n,i,k))  *
     &          PhiT(1:nbPhiT,k)*weight(k)
            enddo
         enddo 
         VRESIDU(1:nbPhiT,1:3) = VRESIDU(1:nbPhiT,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) - 
     &      VRESIDU(1:nbPhiT,i)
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
     &  ED, dTdt, PhiT, nbPhiT, rhoCvk, dt, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dTdt
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:), intent(in)      :: rhoCvk
      double precision, intent(in)                    :: dt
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
      double precision                          :: invdt

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      invdt = 1.0d0/dt

! CONSTRUCTION dU TERME DE MASSE
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RESIDU(1:nbPhiT))

         do k = 1, nbGauss
            RESIDU(1:nbPhiT) =
     &      RESIDU(1:nbPhiT) +
     &      rhoCvk(k)*PhiT(n,k)*weight(k)*PhiT(1:nbPhiT,k)
         enddo 
         RESIDU(1:nbPhiT)=RESIDU(1:nbPhiT)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         CINDEX = TOffset + n
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RESIDU(1:nbPhiT)*invdt
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RESIDU(1:nbPhiT)*dTdt(n)
      enddo

      err = OK()
      return
      end subroutine MassT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Force
     &  (
     &  ED, PhiU, nbPhiU, Forcek, DForcek, nbGauss, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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
      RESIDU(1:3*nbPhiU) = 0.0d0

      do k = 1, nbGauss
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RESIDU(FINDEX:LINDEX) = 
     &      RESIDU(FINDEX:LINDEX) +
     &      Forcek(i,k)*weight(k)*PhiU(1:nbPhiU,k)
         enddo
      enddo
      RESIDU(1:3*nbPhiU) = RESIDU(1:3*nbPhiU)*ABS(jac)
      elRHS(1:3*nbPhiU)  = elRHS(1:3*nbPhiU) 
     &                   + RESIDU(1:3*nbPhiU)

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
               RESIDU(1:3*nbPhiU) = 0.0d0
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = i*nbPhiU
                  do k = 1, nbGauss
                     RESIDU(FINDEX:LINDEX) = 
     &               RESIDU(FINDEX:LINDEX) +
     &               DForcek(i,n,k)*PhiU(1:nbPhiU,k)*weight(k)
                  enddo 
               enddo 
               RESIDU(1:3*nbPhiU)  = RESIDU(1:3*nbPhiU)*ABS(jac)
               elMat(1:3*nbPhiU,n) = elMat(1:3*nbPhiU,n) 
     &                             - RESIDU(1:3*nbPhiU)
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
!                     RESIDUS DE STABILISATION                         !
!----------------------------------------------------------------------!


!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SUPGPress
     &  (
     &  ED, A, PhiU, GradPhiU, nbPhiU, P, GradPhiP, nbPhiP, Uk,  GradPk, 
     &  nu, nbGauss, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)
      enddo 

! CONSTRUCTION DU BLOC DE STABILISATION POUR TAU(U*GRAD)PHIU
      do l = 1, nbPhiP
         call DZEROS(3*nbPhiU, RESIDU(1:3*nbPhiU))

         do k = 1, nbGauss
            do i = 1, 3
               FINDEX = (i-1)*nbPhiU + 1
               LINDEX = i*nbPhiU
! RESIDU i
               RESIDU(FINDEX:LINDEX) =
     &         RESIDU(FINDEX:LINDEX) +
     &         GradPhiP(l,i,k)*TAU(k)*ETA(1:nbPhiU,k)*weight(k)
            enddo 
         enddo
         RESIDU(1:3*nbPhiU) = 
     &   RESIDU(1:3*nbPhiU)*ABS(jac)*A

         CINDEX = POffset + l
         FINDEX = 1
         LINDEX = 3*nbPhiU

         if(buildMat) then
            elMat(FINDEX:LINDEX,CINDEX) =
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RESIDU(1:3*nbPhiU)
         endif 

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RESIDU(1:3*nbPhiU) * P(l)
      enddo 

! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(diff .and. buildMat)then
         do n = 1, nbPhiU
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,3))
! INTEGRATION
            do k = 1, nbGauss
               tau = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)

               do i = 1, 3
                  do j = 1 ,3 
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX = j*nbPhiU
                     VRESIDU(FINDEX:LINDEX,i) = 
     &               VRESIDU(FINDEX:LINDEX,i) +
     &               GradPk(j,k)*PhiU(n,k)*
     &               GradPhiU(1:nbPhiU,i,k)*
     &               TAU(k)*weight(k)
                  enddo
               enddo 
            enddo
            VRESIDU(1:3*nbPhiU,:) = 
     &      VRESIDU(1:3*nbPhiU,:)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(1:3*nbPhiU, CINDEX) = 
     &         elMat(1:3*nbPhiU, CINDEX) +
     &         VRESIDU(1:3*nbPhiU,i)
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
     &  ED, A, HesPhiU, nbPhiU, P, GradPhiP, nbPhiP, Uk, nu,  
     &  nbGauss, weight, jac, elDim, buildMat, diff, elMat, elRHS, 
     &  DWGLS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, intent(in)                    :: A
      double precision, dimension(:,:,:,:), intent(in):: HesPhiU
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
      HESETA(1:nbPhiU,1:3,1:3,1:nbGauss)=
     & HesPhiU(1:nbPhiU,1:3,1:3,1:nbGauss)

      ETA(1:nbPhiU,1:nbGauss) = HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         HESETA(1:nbPhiU,i,i,1:nbGauss) = HESETA(1:nbPhiU,i,i,1:nbGauss) 
     &                                  + ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! LE TERME DE STABILISATION 
      do l = 1, nbPhiP 
         call DZEROS(3*nbPhiU, RESIDU(1:3*nbPhiU))

          do k = 1, nbGauss
            do i = 1, 3
               FINDEX = (i-1)*nbPhiU + 1
               LINDEX =     i*nbPhiU

               RESIDU(FINDEX:LINDEX) = 
     &         RESIDU(FINDEX:LINDEX) +
     &         TAU(k)*nu*weight(k)*
     &         (GradPhiP(l,1,k)*
     &          HESETA(1:nbPhiU,1,i,k)+
     &          GradPhiP(l,2,k)*
     &          HESETA(1:nbPhiU,2,i,k)+
     &          GradPhiP(l,3,k)*
     &          HESETA(1:nbPhiU,3,i,k))
            enddo
         enddo 
         RESIDU(1:3*nbPhiU) = 
     &   RESIDU(1:3*nbPhiU)*ABS(jac)*A

! AJOUT AU SYSTEME ELEMENTAIRE
         FINDEX = 1
         LINDEX = 3*nbPhiU
         CINDEX = POffset + l

         if(trim(DWGLS) == 'DW')then 
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) -
     &         RESIDU(FINDEX:LINDEX)
            endif

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) +
     &      RESIDU(FINDEX:LINDEX)*P(l)
         else
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RESIDU(FINDEX:LINDEX)
            endif

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) -
     &      RESIDU(FINDEX:LINDEX)*P(l)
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
     &  ED, A, P, GradPhiP, nbPhiP, Uk, nu, nbGauss, weight, jac, 
     &  elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! CONSTRUCTION DU BLOC DE STABILISATION POUR -TAU*GRAD(PHIP)
      FINDEX = POffset + 1
      LINDEX = POffset + nbPhiP
      do l = 1, nbPhiP
         call DZEROS(nbPhiP, RESIDU(1:nbPhiP))

         do k = 1, nbGauss
! RESIDU i
            RESIDU(1:nbPhiP) =
     &      RESIDU(1:nbPhiP) +
     &      (GradPhiP(l,1,k)*GradPhiP(1:nbPhiP,1,k) + 
     &       GradPhiP(l,2,k)*GradPhiP(1:nbPhiP,2,k) + 
     &       GradPhiP(l,3,k)*GradPhiP(1:nbPhiP,3,k))*
     &       TAU(k)*weight(k) 
         enddo
         RESIDU(1:nbPhiP)=RESIDU(1:nbPhiP)*ABS(jac)*A

         CINDEX = POffset + l

         if(buildMat) then
            elMat(FINDEX:LINDEX,CINDEX) =
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      RESIDU(1:nbPhiP)
         endif 

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) +
     &   RESIDU(1:nbPhiP) * P(l)
      enddo 

      err = OK()
      return
      end subroutine PSPGPress
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GradDivStab
     &  (
     &  ED, A, U, GradPhiU, nbPhiU, Uk, nu, nbGauss, weight, jac,  
     &  elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         TAU(k) = evalDelta(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! CONSTRUCTION DU BLOC DE STABILISATION GRAD-DIV
      do n = 1, nbPhiU
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,3))
! INTEGRATION
         do k = 1, nbGauss
            do i = 1, 3
               do j =1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX = j*nbPhiU

                  VRESIDU(FINDEX:LINDEX,i) = 
     &            VRESIDU(FINDEX:LINDEX,i) +
     &            TAU(k)*GradPhiU(n,i,k)*
     &            GradPhiU(1:nbPhiU,j,k)*weight(k)
               enddo
            enddo 
         enddo 
         VRESIDU(1:3*nbPhiU,:) = 
     &   VRESIDU(1:3*nbPhiU,:)*ABS(jac)*A

         FINDEX = 1
         LINDEX = 3*nbPhiU

         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(buildMat)then
               elmat(FINDEX:LINDEX,CINDEX) = 
     &         elmat(FINDEX:LINDEX,CINDEX) +
     &         VRESIDU(FINDEX:LINDEX,i)
            endif 

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) -
     &      VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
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
     &  ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, rhok, nu, nbGauss,  
     &  weight,jac, elDim, buildMat, diff, dU, elMat, elRHS, UNI, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION AVEC TAU*(U.GRAD)PHIU
      do n = 1, nbPhiU
         call DZEROS(nbPhiU,RESIDU(1:nbPhiU))

         do k = 1, nbGauss
! RESIDU
            RESIDU(1:nbPhiU) = 
     &      RESIDU(1:nbPhiU) +
     &      ETA(n,k)*ETA(1:nbPhiU,k)*TAU(k)*weight(k)*rhok(k)
         enddo
         RESIDU(1:nbPhiU)=RESIDU(1:nbPhiU)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX =     i*nbPhiU

            if(buildMat .and. .not. diff)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RESIDU(1:nbPhiU)
            endif

            elRHS(FINDEX:LINDEX) =
     &      elRHS(FINDEX:LINDEX) -
     &      RESIDU(1:nbPhiU)*U(CINDEX)
         enddo
      enddo

! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff) then
         invdU = 1.0d0/dU

! DERIVEE NUMERIQUE DU TERME AVEC TAU(U.GRAD)U
         do n = 1, 3*nbPhiU
            call DZEROS(3*nbPhiU,RESIDU(1:3*nbPhiU))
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

! RESIDU
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = i*nbPhiU

                  RESIDU(FINDEX:LINDEX) = 
     &            RESIDU(FINDEX:LINDEX) + 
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
     &            TAU(k)*weight(k)*rhok(k)*0.5d0*invdU
               enddo 
            enddo
            RESIDU(1:3*nbPhiU) = 
     &      RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
            elMat(1:3*nbPhiU,n) = 
     &      elMat(1:3*nbPhiU,n) +
     &      RESIDU(1:3*nbPhiU)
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
     &  ED, U, PhiU, GradPhiU, HesPhiU, nbPhiU, Uk, GradUk, rhok, nu,  
     &  nbGauss, weight,jac, elDim, buildMat, diff, DWGLS, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      double precision, dimension(:,:,:,:), intent(in):: HesPhiU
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
      HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HesPhiU(1:nbPhiU,1:3,1:3,1:nbGauss)

      ETA(1:nbPhiU,1:nbGauss) = HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         HESETA(1:nbPhiU,i,i,1:nbGauss) = HESETA(1:nbPhiU,i,i,1:nbGauss) 
     &                                  + ETA(1:nbPhiU,1:nbGauss)
      enddo

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION
      do n = 1, nbPhiU 
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,3))

         do k = 1, nbGauss
! Aji
            do i = 1, 3
               do j = 1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX =     j*nbPhiU

                  VRESIDU(FINDEX:LINDEX,i) = 
     &            VRESIDU(FINDEX:LINDEX,i) +
     &            TAU(k)*rhok(k)*nu*weight(k)*ETA(n,k)*
     &            HESETA(1:nbPhiU,j,i,k)
               enddo
            enddo
         enddo 
         VRESIDU(1:3*nbPhiU,1:3) = 
     &   VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
         FINDEX = 1
         LINDEX = 3*nbPhiU
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(trim(DWGLS) == 'DW')then 
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) -
     &            VRESIDU(FINDEX:LINDEX,i)
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) +
     &         VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
            else
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) +
     &            VRESIDU(FINDEX:LINDEX,i)
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
            endif
         enddo
      enddo

! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
         do n = 1, nbPhiU 
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,3))

            do k = 1, nbGauss
! Aji
               do i = 1, 3
                  do j = 1, 3
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX =     j*nbPhiU

                     VRESIDU(FINDEX:LINDEX,i) = 
     &               VRESIDU(FINDEX:LINDEX,i) +
     &               TAU(k)*nu*rhok(k)*
     &               weight(k)*PhiU(n,k)*
     &               (GradUk(1,i,k)*
     &                HESETA(1:nbPhiU,j,1,k) +
     &                GradUk(2,i,k)*
     &                HESETA(1:nbPhiU,j,2,k) +
     &                GradUk(3,i,k)*
     &                HESETA(1:nbPhiU,j,3,k))
                  enddo
               enddo
            enddo 
            VRESIDU(1:3*nbPhiU,1:3) = 
     &      VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
            FINDEX = 1
            LINDEX = 3*nbPhiU
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               if(trim(DWGLS) == 'DW')then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) -
     &            VRESIDU(FINDEX:LINDEX,i)
               else
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) +
     &            VRESIDU(FINDEX:LINDEX,i)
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
     &  ED, U, PhiU, GradPhiU, nbPhiU, GradPhiP, nbPhiP, Uk, GradUk, 
     &  rhok, nu, nbGauss, weight,jac, elDim, buildMat, diff, dU, 
     &  elMat, elRHS, UNI, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION AVEC -TAU*(GRAD(PHIP))
      do n = 1, nbPhiU
         do i = 1, 3
            call DZEROS(nbPhiP,RESIDU(1:nbPhiP))

            do k = 1, nbGauss
! RESIDU
               RESIDU(1:nbPhiP) = 
     &         RESIDU(1:nbPhiP) + 
     &         ETA(n,k)*GradPhiP(1:nbPhiU,i,k)*TAU(k)*weight(k)*rhok(k)
            enddo
            RESIDU(1:nbPhiP) = 
     &      RESIDU(1:nbPhiP)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = POffset + 1
            LINDEX = POffset + nbPhiP

            if(buildMat .and. .not. diff)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) -
     &         RESIDU(1:nbPhiP)
            endif

            elRHS(FINDEX:LINDEX) =
     &      elRHS(FINDEX:LINDEX) +
     &      RESIDU(1:nbPhiP)*U(CINDEX)
         enddo
      enddo


! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff) then
         invdU = 1.0d0/dU

! DERIVEE NUMERIQUE DU TERME AVEC -TAU(GRAD(P))
         do n = 1, 3*nbPhiU
            call DZEROS(nbPhiP,RESIDU(1:nbPhiP))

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

! RESIDU
               do i = 1, 3
                  RESIDU(1:nbPhiP) = 
     &            RESIDU(1:nbPhiP) + 
     &            ((UkpdUn(1)*GradUkpdUn(i,1) +
     &              UkpdUn(2)*GradUkpdUn(i,2) +
     &              UkpdUn(3)*GradUkpdUn(i,3)
     &             )-
     &             (UkmdUn(1)*GradUkmdUn(i,1) +
     &              UkmdUn(2)*GradUkmdUn(i,2) +
     &              UkmdUn(3)*GradUkmdUn(i,3)
     &             ))*GradPhiP(1:nbPhiP,i,k)*
     &            TAU(k)*weight(k)*rhok(k)*0.5d0*invdU
               enddo
            enddo
            RESIDU(1:nbPhiP) = 
     &      RESIDU(1:nbPhiP)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
            FINDEX = POffset + 1
            LINDEX = POffset + nbPhiP

            elMat(FINDEX:LINDEX,n) = 
     &      elMat(FINDEX:LINDEX,n) -
     &      RESIDU(1:nbPhiP)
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
     &  ED, U, PhiU, GradPhiU, HesPhiU, nbPhiU, Uk, DivGammaUk, muk, 
     &  nu, nbGauss, weight,jac, elDim, buildMat, diff, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      double precision, dimension(:,:,:,:), intent(in):: HesPhiU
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
      HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HesPhiU(1:nbPhiU,1:3,1:3,1:nbGauss)

      ETA(1:nbPhiU,1:nbGauss) = HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         HESETA(1:nbPhiU,i,i,1:nbGauss) = HESETA(1:nbPhiU,i,i,1:nbGauss) 
     &                                  + ETA(1:nbPhiU,1:nbGauss)
      enddo

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION AVEC TAU*(U.GRAD)PHIU
      do n = 1, nbPhiU
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,3))

         do k = 1, nbGauss
! Aji
            do i = 1, 3
               do j = 1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX =     j*nbPhiU

                  VRESIDU(FINDEX:LINDEX,i) = 
     &            VRESIDU(FINDEX:LINDEX,i) +
     &            TAU(k)*muk(k)*weight(k)*
     &            HESETA(n,j,i,k)*ETA(1:nbPhiU,k)
               enddo
            enddo
         enddo
         VRESIDU(1:3*nbPhiU,1:3) = 
     &   VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

         FINDEX = 1
         LINDEX = 3*nbPhiU

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(buildMat) then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - 
     &         VRESIDU(FINDEX:LINDEX,i)
            endif 

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) + 
     &      VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
        enddo
      enddo

! TERME A AJOUTER POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff) then
         do n = 1, nbPhiU
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,3))
! Aji
            do k = 1, nbGauss
               do i = 1, 3
                  do j = 1, 3
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX = j*nbPhiU

                     VRESIDU(FINDEX:LINDEX,i) = 
     &               VRESIDU(FINDEX:LINDEX,i) +
     &               2.0d0*TAU(k)*weight(k)*
     &               muk(k)*DivGammaUk(j,k)*
     &               PhiU(n,k)*GradPhiU(1:nbPhiU,i,k)
                  enddo
               enddo
            enddo 
            VRESIDU(1:3*nbPhiU,:) = 
     &      VRESIDU(1:3*nbPhiU,:)*ABS(jac)

            FINDEX = 1
            LINDEX = 3*nbPhiU

            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elmat(FINDEX:LINDEX,CINDEX) = 
     &         elmat(FINDEX:LINDEX,CINDEX) -
     &         VRESIDU(FINDEX:LINDEX,i)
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
     &  ED, U, PhiU, GradPhiU, nbPhiU, Uk, Omega, rhok, nu, nbGauss, 
     &  weight, jac, elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 
      

! CONSTRUCTION DU TERME DE CORIOLIS
      do n = 1, nbPhiU
         call DZEROS(nbPhiU, RESIDU(1:nbPhiU))

         do k = 1, nbGauss
            RESIDU(1:nbPhiU) =
     &      RESIDU(1:nbPhiU) +
     &      rhok(k)*PhiU(n,k)*ETA(1:nbPhiU,k)*weight(k)
         enddo 
         RESIDU(1:nbPhiU)=RESIDU(1:nbPhiU)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            CINDEX = n
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(3)*RESIDU(1:nbPhiU)

            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(2)*RESIDU(1:nbPhiU)

            CINDEX = nbPhiU + n
            FINDEX = 1
            LINDEX = nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(3)*RESIDU(1:nbPhiU)

            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(1)*RESIDU(1:nbPhiU)

            CINDEX = 2*nbPhiU + n
            FINDEX = 1
            LINDEX = nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(2)*RESIDU(1:nbPhiU)

            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(1)*RESIDU(1:nbPhiU)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         CINDEX = n
         FINDEX = nbPhiU + 1
         LINDEX = nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(3)*RESIDU(1:nbPhiU)*U(CINDEX)

         FINDEX = 2*nbPhiU + 1
         LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(2)*RESIDU(1:nbPhiU)*U(CINDEX)

         CINDEX = nbPhiU + n
         FINDEX = 1
         LINDEX = nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(3)*RESIDU(1:nbPhiU)*U(CINDEX)

         FINDEX = 2*nbPhiU + 1
         LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(1)*RESIDU(1:nbPhiU)*U(CINDEX)

         CINDEX = 2*nbPhiU + n
         FINDEX = 1
         LINDEX = nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(2)*RESIDU(1:nbPhiU)*U(CINDEX)

         FINDEX = 2*nbPhiU + 1
         LINDEX = 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(1)*RESIDU(1:nbPhiU)*U(CINDEX)
      enddo 
      
! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(diff .and. buildMat)then
         ETA(1,1:nbGAuss) = 
     &   -2.0d0*(omega(2)*Uk(3,1:nbGauss) - omega(3)*Uk(2,1:nbGauss))
     
         ETA(1,1:nbGAuss) = 
     &   -2.0d0*(-omega(1)*Uk(3,1:nbGauss) + omega(3)*Uk(1,1:nbGauss))
     
         ETA(1,1:nbGAuss) = 
     &   -2.0d0*(omega(1)*Uk(2,1:nbGauss) - omega(2)*Uk(1,1:nbGauss))
         
         
         do n = 1, nbPhiU
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,3))
! INTEGRATION
            do k = 1, nbGauss
               tau = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)

               do i = 1, 3
                  do j = 1 ,3 
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX = j*nbPhiU
                     VRESIDU(FINDEX:LINDEX,i) = 
     &               VRESIDU(FINDEX:LINDEX,i) +
     &               ETA(j,k)*PhiU(n,k)*
     &               GradPhiU(1:nbPhiU,i,k)*
     &               TAU(k)*weight(k)
                  enddo
               enddo 
            enddo
            VRESIDU(1:3*nbPhiU,:) = 
     &      VRESIDU(1:3*nbPhiU,:)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(1:3*nbPhiU, CINDEX) = 
     &         elMat(1:3*nbPhiU, CINDEX) +
     &         VRESIDU(1:3*nbPhiU,i)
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
     &  ED, U, PhiU, GradPhiU, nbPhiU, GradPhiP, nbPhiP, Uk, Omega, 
     &  rhok, nu, nbGauss, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! CONSTRUCTION DU TERME AVEC -TAU*GRAP(PHIP)
! TERME DE STABILISATION
      do n = 1, nbPhiU 
         call DZEROS(nbPhiP, VRESIDU(1:nbPhiP,1))
         call DZEROS(nbPhiP, VRESIDU(1:nbPhiP,2))
         call DZEROS(nbPhiP, VRESIDU(1:nbPhiP,3))

         do k = 1, nbGauss
            VRESIDU(1:nbPhiP,1) = 
     &      -2.0d0*(omega(3)*GradPhiP(2,1:nbPhiP) - 
     &              omega(2)*GradPhiP(3,1:nbPhiP))*rhok(k)*PhiU(n,k)
     
            VRESIDU(1:nbPhiP,2) = 
     &      -2.0d0*(omega(3)*GradPhiP(1,1:nbPhiP) - 
     &              omega(1)*GradPhiP(3,1:nbPhiP))*rhok(k)*PhiU(n,k)
     
            VRESIDU(1:nbPhiP,3) = 
     &      -2.0d0*(omega(2)*GradPhiP(3,1:nbPhiP) - 
     &              omega(3)*GradPhiP(2,1:nbPhiP))*rhok(k)*PhiU(n,k)
         enddo       
         VRESIDU(1:nbPhiP,1:3) = 
     &   VRESIDU(1:nbPhiP,1:3)*ABS(jac)

         FINDEX = POffset + 1
         LINDEX = POffset + nbPhiP

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(buildMat) then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) + 
     &         VRESIDU(FINDEX:LINDEX,i)
            endif 

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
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
     &  ED, U, HesPhiU, nbPhiU, Uk, muk, nu, nbGauss, weight,jac, 
     &  elDim, buildMat, diff, DWGLS, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:,:,:), intent(in):: HesPhiU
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
      HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HesPhiU(1:nbPhiU,1:3,1:3,1:nbGauss)

      ETA(1:nbPhiU,1:nbGauss) = HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         HESETA(1:nbPhiU,i,i,1:nbGauss) = HESETA(1:nbPhiU,i,i,1:nbGauss) 
     &                                  + ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! TERME DE STABILISATION
      do n = 1, nbPhiU 
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,3))

         do k = 1, nbGauss
            tau = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
! Aji
            do i = 1, 3
               do j = 1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX =     j*nbPhiU

                  VRESIDU(FINDEX:LINDEX,i) = 
     &            VRESIDU(FINDEX:LINDEX,i) +
     &            TAU(k)*muk(k)*nu*weight(k)*
     &            (HESETA(n,1,i,k)*
     &             HESETA(1:nbPhiU,1,j,k)+
     &             HESETA(n,2,i,k)*
     &             HESETA(1:nbPhiU,2,j,k)+
     &             HESETA(n,3,i,k)*
     &             HESETA(1:nbPhiU,3,j,k))
               enddo
            enddo
         enddo 
         VRESIDU(1:3*nbPhiU,:) = 
     &   VRESIDU(1:3*nbPhiU,:)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
! ATTENTION : IL N'Y A PAS D'ERREUR DE SIGNES. CE TERME ETANT NEGATIF,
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
     &            VRESIDU(FINDEX:LINDEX,i)
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
            else
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) -
     &            VRESIDU(FINDEX:LINDEX,i)
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) +
     &         VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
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
     &  ED, U, HesPhiU, nbPhiU, GradPhiP, nbPhiP, Uk, muk, nu,  
     &  nbGauss, weight,jac, elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:,:,:), intent(in):: HesPhiU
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
      HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HesPhiU(1:nbPhiU,1:3,1:3,1:nbGauss)

      ETA(1:nbPhiU,1:nbGauss) = HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         HESETA(1:nbPhiU,i,i,1:nbGauss) = HESETA(1:nbPhiU,i,i,1:nbGauss) 
     &                                  + ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! TERME DE STABILISATION AVEC -TAU*GRAD(PHIP)
      do n = 1, nbPhiU
         call DZEROS(nbPhiP, VRESIDU(1:nbPhiP,1))
         call DZEROS(nbPhiP, VRESIDU(1:nbPhiP,2))
         call DZEROS(nbPhiP, VRESIDU(1:nbPhiP,3))

         do k = 1, nbGauss
            tau = evalTau(Uk(1:3,k), elDim, 2.0d0*nu, err)
! Bi
            do i = 1, 3
               VRESIDU(1:nbPhiP,i) = 
     &         VRESIDU(1:nbPhiP,i) +
     &         (HESETA(n,i,1,k)*
     &          GradPhiP(1:nbPhiP,1,k) +
     &          HESETA(n,i,2,k)*
     &          GradPhiP(1:nbPhiP,2,k) +
     &          HESETA(n,i,3,k)*
     &          GradPhiP(1:nbPhiP,3,k))*
     &          TAU(k)*muk(k)*weight(k)
            enddo
         enddo
         VRESIDU(1:nbPhiP,1:3) = 
     &   VRESIDU(1:nbPhiP,1:3)*ABS(jac)

         FINDEX = POffset + 1
         LINDEX = POffset + nbPhiP

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            if(buildMat) then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) + 
     &         VRESIDU(FINDEX:LINDEX,i)
            endif 

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      VRESIDU(FINDEX:LINDEX,i)*U(CINDEX)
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
     &  ED, U, dUdt, PhiU, GradPhiU, nbPhiU, Uk, dUkdt, rhok, nu,   
     &  nbGauss,weight, jac, elDim, buildMat, diff, dt, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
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
      double precision, intent(in)                    :: dt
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

      double precision                          :: invdt        = 0.0d0

! INITIALISATION
      invdt = 1.0d0/dt

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)

! PREPARATION DE UGradPhiU
         ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 
      enddo 

! TERME STABILISATION AVEC TAU(U.GRAD)U
      do n = 1, nbPhiU
         call DZEROS(nbPhiU, RESIDU(1:nbPhiU))

         do k = 1, nbGauss
            RESIDU(1:nbPhiU) =
     &      RESIDU(1:nbPhiU) +
     &      PhiU(n,k)*TAU(k)*rhok(k)*weight(k)*ETA(1:nbPhiU,k)
         enddo 
         RESIDU(1:nbPhiU)=RESIDU(1:nbPhiU)*ABS(jac)

         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + n
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX =     i*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RESIDU(1:nbPhiU)*invdt
            endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      RESIDU(1:nbPhiU)*dUdt(CINDEX)
         enddo
      enddo 

! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff) then
! DERIVEE NUMERIQUE DU TERME AVEC TAU(U.GRAD)U
         do n = 1, nbPhiU
            call DZEROS(3*nbPhiU,VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU,VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU,VRESIDU(1:3*nbPhiU,3))

            do k = 1, nbGauss
! RESIDU
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = i*nbPhiU
                  do j =1, 3
                     VRESIDU(FINDEX:LINDEX,i) = 
     &               VRESIDU(FINDEX:LINDEX,i) + 
     &               DUkDt(i,k)*PhiU(n,k)*
     &               GradPhiU(1:nbPhiU,j,k)*TAU(k)*weight(k)*rhok(k)
                  enddo 
               enddo 
            enddo
            VRESIDU(1:3*nbPhiU,1:3) = 
     &      VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

! AJOUT DANS LE SYSTEME ELEMENTAIRE
            FINDEX = 1
            LINDEX = 3*nbPhiU
            do i = 1, 3 
               CINDEX = (i-1)*nbPhiU + n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         VRESIDU(FINDEX:LINDEX,i)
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
     &  ED, dUdt, PhiU, HesPhiU, nbPhiU, Uk, rhok, nu, nbGauss, weight, 
     &  jac, elDim, buildMat, diff, dt, DWGLS, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dUdt
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:,:), intent(in):: HesPhiU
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
      double precision, intent(in)                    :: dt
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

      double precision                          :: invdt        = 0.0d0

! INITIALISATION
      invdt = 1.0d0/dt

! PREPARATION DE DivGradPhiU
      HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HesPhiU(1:nbPhiU,1:3,1:3,1:nbGauss)

      ETA(1:nbPhiU,1:nbGauss) = HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         HESETA(1:nbPhiU,i,i,1:nbGauss) = HESETA(1:nbPhiU,i,i,1:nbGauss) 
     &                                  + ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! TERME DE STABILISATION
      do n = 1, nbPhiU 
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,1))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,2))
         call DZEROS(3*nbPhiU, VRESIDU(1:3*nbPhiU,3))

         do k = 1, nbGauss
! Aji
            do i = 1, 3
               do j = 1, 3
                  FINDEX = (j-1)*nbPhiU + 1
                  LINDEX =     j*nbPhiU

                  VRESIDU(FINDEX:LINDEX,i) = 
     &            VRESIDU(FINDEX:LINDEX,i) +
     &            TAU(k)*rhok(k)*nu*weight(k)*
     &            PhiU(n,k)*HESETA(1:nbPhiU,i,j,k)
               enddo
            enddo
         enddo 
         VRESIDU(1:3*nbPhiU,1:3) = 
     &   VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
! ATTENTION : IL N'Y A PAS D'ERREUR DE SIGNES. CE TERME ETANT NEGATIF,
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
     &            VRESIDU(FINDEX:LINDEX,i)*invdt
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) +
     &         VRESIDU(FINDEX:LINDEX,i)*DUDT(CINDEX)
            else
               if(buildMat)then
                  elMat(FINDEX:LINDEX,CINDEX) = 
     &            elMat(FINDEX:LINDEX,CINDEX) +
     &            VRESIDU(FINDEX:LINDEX,i)*invdt
               endif

               elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         VRESIDU(FINDEX:LINDEX,i)*DUDT(CINDEX)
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
     &  ED, dUdt, PhiU, nbPhiU, GradPhiP, nbPhiP, Uk, rhok, nu,  
     &  nbGauss, weight, jac, elDim, buildMat, diff, dt, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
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
      double precision, intent(in)                    :: dt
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

      double precision                          :: invdt        = 0.0d0

! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)
      invdt = 1.0d0/dt

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME STABILISATION AVEC -TAU*GRAD(P)
      do n = 1, nbPhiU
         do i = 1, 3
            call DZEROS(nbPhiP, RESIDU(1:nbPhiP))

            do k = 1, nbGauss
               tau = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)

               RESIDU(1:nbPhiP) =
     &         RESIDU(1:nbPhiP) +
     &         PhiU(n,k)*TAU(k)*rhok(k)*weight(k)*GradPhiP(:,i,k)
            enddo 
            RESIDU(1:nbPhiP) = 
     &      RESIDU(1:nbPhiP)*ABS(jac)

            CINDEX = (i-1)*nbPhiU + n
            FINDEX = POffset + 1
            LINDEX = POffset + nbPhiP

! AJOUT A LA MATRICE ELEMENTAIRE
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) -
     &         RESIDU(1:nbPhiP)*invdt
            endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) + 
     &      RESIDU(1:nbPhiP)*dUdt(CINDEX)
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
     &  ED, PhiU, GradPhiU, nbPhiU, Forcek, DForcek, Uk, nu,  
     &  nbGauss, weight, jac, elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         ETA(1:nbPhiU,k) = Uk(1,k)*GradPhiU(1:nbPhiU,1,k) 
     &                   + Uk(2,k)*GradPhiU(1:nbPhiU,2,k)
     &                   + Uk(3,k)*GradPhiU(1:nbPhiU,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! CONSTRUCTION DU TERME AVEC TAU*(U.GRAD)PHIU
      RESIDU(1:3*nbPhiU) = 0.0d0
      do k = 1, nbGauss
         tau = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = i*nbPhiU

            RESIDU(FINDEX:LINDEX) = 
     &      RESIDU(FINDEX:LINDEX) +
     &      TAU(k)*Forcek(i,k)*ETA(1:nbPhiU,k)*weight(k)
         enddo
      enddo
      RESIDU(1:3*nbPhiU) = RESIDU(1:3*nbPhiU)*ABS(jac)
      elRHS(1:3*nbPhiU)  = elRHS(1:3*nbPhiU) + RESIDU(1:3*nbPhiU)


! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
! PREMIERE PARTIE
          do n = 1, nbPhiU
            call DZEROS(3*nbPhiU,VRESIDU(1:3*nbPhiU,1))
            call DZEROS(3*nbPhiU,VRESIDU(1:3*nbPhiU,2))
            call DZEROS(3*nbPhiU,VRESIDU(1:3*nbPhiU,3))
            do k = 1, nbGauss
               tau = evalTau(Uk(:,k), elDim, 2.0d0*nu,err)
               do i = 1, 3
                  do j = 1, 3
                     FINDEX = (j-1)*nbPhiU + 1
                     LINDEX = j*nbPhiU
                     VRESIDU(FINDEX:LINDEX,i) = 
     &               VRESIDU(FINDEX:LINDEX,i) +
     &               TAU(k)*weight(k)*Forcek(j,k)*
     &               PhiU(n,k)*GradPhiU(1:nbPhiU,i,k)
                  enddo
               enddo
            enddo
            VRESIDU(1:3*nbPhiU,:) = 
     &      VRESIDU(1:3*nbPhiU,:)*ABS(jac)

            FINDEX = 1
            LINDEX = 3*nbPhiU
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) -
     &         VRESIDU(1:3*nbPhiU,i)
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
               RESIDU(1:3*nbPhiU) = 0.0d0
               do i = 1,3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = i*nbPhiU
                  do k = 1, nbGauss
                     RESIDU(FINDEX:LINDEX) = 
     &               RESIDU(FINDEX:LINDEX) +
     &               TAU(k)*DForcek(i,n,k)*ETA(1:nbPhiU,k)*weight(k)
                  enddo 
               enddo 
               RESIDU(1:3*nbPhiU)  = RESIDU(1:3*nbPhiU)*ABS(jac)
               elMat(1:3*nbPhiU,n) = elMat(1:3*nbPhiU,n) 
     &                             - RESIDU(1:3*nbPhiU)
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
     &  ED, HesPhiU, nbPhiU, Forcek, DForcek, Uk, nu, nbGauss, 
     &  weight, jac, elDim, buildMat, diff, GLSDW,  elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:,:), intent(in):: HesPhiU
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
      HESETA(1:nbPhiU,1:3,1:3,1:nbGauss) = 
     & HesPhiU(1:nbPhiU,1:3,1:3,1:nbGauss)

      ETA(1:nbPhiU,1:nbGauss) = HESETA(1:nbPhiU,1,1,1:nbGauss)
     &                        + HESETA(1:nbPhiU,2,2,1:nbGauss)
     &                        + HESETA(1:nbPhiU,3,3,1:nbGauss)

      do i = 1, 3
         HESETA(1:nbPhiU,i,i,1:nbGauss) = HESETA(1:nbPhiU,i,i,1:nbGauss) 
     &                                  + ETA(1:nbPhiU,1:nbGauss)
      enddo

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 

! TERME DE STABILISATION
      call DZEROS(3*nbPhiU, RESIDU(1:3*nbPhiU))
      do k = 1, nbGauss
! RHSi
         do i = 1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX =     i*nbPhiU

            RESIDU(FINDEX:LINDEX) = 
     &      RESIDU(FINDEX:LINDEX) +
     &      TAU(k)*nu*weight(k)*
     &      (Forcek(1,k)*HESETA(1:nbPhiU,1,i,k) +
     &       Forcek(2,k)*HESETA(1:nbPhiU,2,i,k) +
     &       Forcek(3,k)*HESETA(1:nbPhiU,3,i,k))
         enddo
      enddo 
      RESIDU(1:3*nbPhiU)=RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
      FINDEX = 1
      LINDEX = 3*nbPhiU

      if(trim(GLSDW) == 'DW')then 
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RESIDU(FINDEX:LINDEX)
      else
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) +
     &   RESIDU(FINDEX:LINDEX)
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
               RESIDU(1:3*nbPhiU) = 0.0d0
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX =     i*nbPhiU
                  do k = 1, nbGauss
                     RESIDU(FINDEX:LINDEX) = 
     &               RESIDU(FINDEX:LINDEX) +
     &               TAU(k)*nu*weight(k)*
     &               (DForcek(1,n,k)*HESETA(1:nbPhiU,1,i,k) +
     &                DForcek(2,n,k)*HESETA(1:nbPhiU,2,i,k) +
     &                DForcek(3,n,k)*HESETA(1:nbPhiU,3,i,k))
                  enddo 
               enddo 
               RESIDU(1:3*nbPhiU)  = RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
               if(trim(GLSDW) == 'DW')then 
                  elMat(1:3*nbPhiU,n) = elMat(1:3*nbPhiU,n)
     &                                + RESIDU(1:3*nbPhiU)
               else
                  elMat(1:3*nbPhiU,n) = elMat(1:3*nbPhiU,n)
     &                                - RESIDU(1:3*nbPhiU)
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
     &  ED, GradPhiP, nbPhiP, Forcek, DForcek, Uk, nu, nbGauss, 
     &  weight, jac, elDim, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! EVALUATION DE TAU
      do k = 1, nbGauss
         TAU(k) = evalTau(Uk(1:3,k), elDim, 2.0d0*nu,err)
      enddo 


! CONSTRUCTION DU TERME AVEC -TAU*GRAP(PHIP)
      FINDEX = POffset + 1
      LINDEX = POffset + nbPhiP
      call DZEROS(nbPhiP, RESIDU(1:nbPhiP))

      do k = 1, nbGauss
         RESIDU(1:nbPhiP) = 
     &   RESIDU(1:nbPhiP) +
     &   TAU(k)*weight(k)*
     &   (Forcek(1,k)*GradPhiP(1:nbPhiP,1,k) +
     &    Forcek(2,k)*GradPhiP(1:nbPhiP,2,k) +
     &    Forcek(3,k)*GradPhiP(1:nbPhiP,3,k))
      enddo
      RESIDU(1:nbPhiP)     = RESIDU(1:nbPhiP)*ABS(jac)
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) - RESIDU(1:nbPhiP)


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
               call DZEROS(nbPhiP, RESIDU(1:nbPhiP))
               
               do k = 1, nbGauss
                  RESIDU(1:nbPhiP) = 
     &            RESIDU(1:nbPhiP) +
     &            TAU(k)*weight(k)*
     &            (DForcek(1,n,k)*GradPhiP(1:nbPhiP,1,k) +
     &             DForcek(2,n,k)*GradPhiP(1:nbPhiP,2,k) +
     &             DForcek(3,n,k)*GradPhiP(1:nbPhiP,3,k))
               enddo 
               RESIDU(1:nbPhiP)  = RESIDU(1:nbPhiP)*ABS(jac)
               elMat(FINDEX:LINDEX,n) = elMat(FINDEX:LINDEX,n) 
     &                                + RESIDU(1:nbPhiP)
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
     &  ED, PhiU, nbPhiU, T, GradPhiT, nbPhiT, Uk, GradTk, rhoCvk,
     &  alpha, nbGauss, weight, jac, elDim, buildMat, diff, dU, elMat, 
     &  elRHS, UNI, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, alpha,err)
      enddo 


! STABILISATION DU TERME DE CONVECTION EN T
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            RESIDU(1:nbPhiT) =  RESIDU(1:nbPhiT)
     &                       + ETA(n,k)*ETA(1:nbPhiT,k)
     &                       * TAU(k)*rhoCvk(k)*weight(k)
         enddo
         RESIDU(1:nbPhiT)=RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
         invdU = 1.0d0/dU

         do n = 1, 3*nbPhiU
            call DZEROS(nbPhiT, RESIDU(1:nbPhiT))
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

               RESIDU(1:nbPhiT) = 
     &         RESIDU(1:nbPhiT) +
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
     &          ))*TAU(k)*rhoCvk(k)*weight(k)*
     &          0.5d0*invdU
            enddo
            RESIDU(1:nbPhiT) = 
     &      RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = TOffset + 1
            LINDEX = TOffset + nbPhiT
            CINDEX = n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RESIDU(1:nbPhiT)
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
     &  ED, PhiU, nbPhiU, T, GradPhiT, HesPhiT, nbPhiT, Uk, DivGradTk, 
     &  Ckk, alpha, nbGauss, weight, jac, elDim, buildMat, diff, dU, 
     &  elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: T
      double precision, dimension(:,:,:), intent(in)  :: GradPhiT
      double precision, dimension(:,:,:,:), intent(in):: HesPhiT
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
         ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, alpha,err)
      enddo 


! CALCUL DU RESIDU DU TERME DE DIFFUSION Gard(T)*GRAD(PhiT)
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RESIDU(1:nbPhiT))

! INTEGRATION
         do k = 1, nbGauss
            tau = evalTau(Uk(1:3,k), elDim, alpha,err)

            RESIDU(1:nbPhiT) = RESIDU(1:nbPhiT)
     &                       + (HesPhiT(n,1,1,k)
     &                       +  HesPhiT(n,2,2,k)
     &                       +  HesPhiT(n,3,3,k)) 
     &                       *  ETA(1:nbPhiT,k)*TAU(k)*weight(k)*Ckk(k)
         enddo
         RESIDU(1:nbPhiT)=RESIDU(1:nbPhiT)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) -
     &      RESIDU(1:nbPhiT)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) +
     &   RESIDU(1:nbPhiT)*T(n)
      enddo

! TERME SUPPLEMENTAIRE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then

! CALCUL DU RESIDU DU TERME DE DISSIPATION Gard(T)*GRAD(PhiT)
         do n = 1, nbPhiU
            call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,1))
            call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,2))
            call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,3))

! INTEGRATION
            do k = 1, nbGauss
               do i = 1, 3
                  VRESIDU(1:nbPhiT,i) = 
     &            VRESIDU(1:nbPhiT,i) +
     &            DivGradTk(k)*PhiU(n,k)*
     &            GradPhiT(1:nbPhiT,i,k)*TAU(k)*weight(k)*Ckk(k)
               enddo 
            enddo
            VRESIDU(1:nbPhiT,1:3) = 
     &      VRESIDU(1:nbPhiT,1:3)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = TOffset + 1
            LINDEX = TOffset + nbPhiT

            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n

               elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) -
     &         VRESIDU(1:nbPhiT,i)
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
     &  ED, PhiU, nbPhiU, dTdt, PhiT, GradPhiT, nbPhiT, Uk, dTkdt, 
     &  rhoCvk, alpha, dt, nbGauss, weight, jac, elDim, buildMat, diff, 
     &  dU, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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
      double precision, intent(in)                    :: dt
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

      double precision                          :: invdt


! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      invdt   = 1.0d0/dt

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(:,k), elDim, alpha,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassT
      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RESIDU(1:nbPhiT))

         do k = 1, nbGauss
            RESIDU(1:nbPhiT) =
     &      RESIDU(1:nbPhiT) +
     &      PhiT(n,k)*ETA(1:nbPhiT,k)*TAU(k)*rhoCvk(k)*weight(k)
         enddo 
         RESIDU(1:nbPhiT)=RESIDU(1:nbPhiT)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = TOffset + 1
         LINDEX = TOffset + nbPhiT
         CINDEX = TOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RESIDU(1:nbPhiT)*invdt
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RESIDU(1:nbPhiT)*DTDT(n)
      enddo

! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
! CONSTRUCTION DU TERME DE SUPGMassT
         do n = 1, nbPhiU
            do i = 1, 3
               call DZEROS(nbPhiT, RESIDU(1:nbPhiT))

               do k = 1, nbGauss
                  RESIDU(1:nbPhiT) =
     &            RESIDU(1:nbPhiT) +
     &            DTkDt(k)*PhiU(n,k)*GradPhiT(1:nbPhiT,i,k)*
     &            TAU(k)*rhoCvk(k)*weight(k)
               enddo 
               RESIDU(1:nbPhiT) = 
     &         RESIDU(1:nbPhiT)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
               FINDEX = TOffset + 1
               LINDEX = TOffset + nbPhiT
               CINDEX = n + (i-1)*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RESIDU(1:nbPhiT)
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
     &  ED, PhiU, GradPhiU, nbPhiU, T, GradPhiT, nbPhiT, Uk, GammaUk, 
     &  muk, alpha, nbGauss, weight, jac, elDim, buildMat, 
     &  diff, dU, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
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

! CALCUL DU RESIDU DE LA DERIVEE DU TERME DE CONVECTION
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

! EVALUATION
      call DZEROS(nbPhiT, RESIDU(1:nbPhiT))

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         ETA(1:nbPhiT,k) = Uk(1,k)*GradPhiT(1:nbPhiT,1,k) 
     &                   + Uk(2,k)*GradPhiT(1:nbPhiT,2,k)
     &                   + Uk(3,k)*GradPhiT(1:nbPhiT,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(:,k), elDim, alpha,err)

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
         RESIDU(1:nbPhiT) = RESIDU(1:nbPhiT)
     &                      + 2.0d0*muk(k)*GammaUijGammaUij(k)
     &                      * ETA(1:nbPhiT,k)*TAU(k)*weight(k)
      enddo 
      RESIDU(1:nbPhiT)     = RESIDU(1:nbPhiT)*ABS(jac)
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) + RESIDU(1:nbPhiT)


! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then

! EVALUATION
         GRADETA(1:3*nbPhiU,1:3,1:nbGauss) = 0.0d0

! CONSTRUCTION DE GAMMAUIJ:GAMMAPHIUIJ ET DE GAMMAUIJ:GAMMAUIJ.
         do i = 1, 3
            do k = 1, nbGauss
               GRADETA(1:nbPhiU,i,k) = 
     &         GRADETA(1:nbPhiU,i,k) +
     &         GammaUk(i,1,k)*GradPhiU(1:nbPhiU,1,k) +
     &         GammaUk(i,2,k)*GradPhiU(1:nbPhiU,2,k) + 
     &         GammaUk(i,3,k)*GradPhiU(1:nbPhiU,3,k)
            enddo
         enddo

! CALCUL DU RESIDU DE LA DERIVEE DE GATEAU DE LA DISSIPATION VISQUEUSE
         do n = 1,nbPhiU
            call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,1))
            call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,2))
            call DZEROS(nbPhiT, VRESIDU(1:nbPhiT,3))

            do k = 1, nbGauss
               do i = 1, 3 
                  VRESIDU(1:nbPhiT,i) = 
     &            VRESIDU(1:nbPhiT,i) +
     &            (GRADETA(n,i,k)*ETA(1:nbPhiT,k) + 
     &             GammaUijGammaUij(k)*PhiU(n,k)*GradPhiT(:,i,k))*
     &             4.0d0*muk(k)*TAU(k)*weight(k)
               enddo
            enddo 
            VRESIDU(1:nbPhiT,1:3) = VRESIDU(1:nbPhiT,1:3)*ABS(jac)

! AJOUT AU SYSTEME ELEMENTAIRE
            do i = 1, 3
               CINDEX = (i-1)*nbPhiU + n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - 
     &         VRESIDU(1:nbPhiT,i)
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
     &  ED, PhiU, nbPhiU, F, GradPhiF, nbPhiF, Uk, GradFk, nbGauss, 
     &  weight, jac, elDim, buildMat, diff, dU, elMat, elRHS, UNI, err
     &  )
      implicit none 
! ARGUMENT(S)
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
         ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                   + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                   + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL dU RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RESIDU(1:nbPhiF))

! INTEGRATION
         do k = 1, nbGauss
            RESIDU(1:nbPhiF) = 
     &      RESIDU(1:nbPhiF) + ETA(n,k)*ETA(1:nbPhiF,k)*TAU(k)*weight(k)
         enddo
         RESIDU(1:nbPhiF)=RESIDU(1:nbPhiF)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RESIDU(1:nbPhiF)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RESIDU(1:nbPhiF)*F(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
         invdU = 1.0d0/dU

         do n = 1, 3*nbPhiU
            call DZEROS(nbPhiF, RESIDU(1:nbPhiF))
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

               RESIDU(1:nbPhiF) = 
     &         RESIDU(1:nbPhiF) +
     &         ((UkpdUn(1)*GradFk(1,k) +
     &           UkpdUn(2)*GradFk(2,k) +
     &           UkpdUn(3)*GradFk(2,k)
     &          )*
     &          (UkpdUn(1)*GradPhiF(1:nbPhiF,1,k) + 
     &           UkpdUn(2)*GradPhiF(1:nbPhiF,2,k) +
     &           UkpdUn(3)*GradPhiF(1:nbPhiF,3,k)
     &          )-
     &          (UkmdUn(1)*GradFk(1,k) +
     &           UkmdUn(2)*GradFk(2,k) +
     &           UkmdUn(3)*GradFk(2,k)
     &          )*
     &          (UkmdUn(1)*GradPhiF(1:nbPhiF,1,k) + 
     &           UkmdUn(2)*GradPhiF(1:nbPhiF,2,k) +
     &           UkmdUn(3)*GradPhiF(1:nbPhiF,3,k)
     &          ))*TAU(k)*weight(k)*0.5d0*invdU
            enddo
            RESIDU(1:nbPhiF) = 
     &      RESIDU(1:nbPhiF)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = FOffset + 1
            LINDEX = FOffset + nbPhiF
            CINDEX = n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RESIDU(1:nbPhiF)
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
     &  ED, PhiU, nbPhiU, dFdt, PhiF, GradPhiF, nbPhiF, Uk, dFkdt, dt, 
     &  nbGauss, weight, jac, elDim, buildMat, diff, dU, elMat, elRHS, 
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: dFkdt
      double precision, intent(in)                    :: dt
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


      double precision                          :: invdt

! INITIALISATION
      FOffset = getElVarOffset(ED,'F',err)

      invdt = 1.0d0/dt

      do k = 1, nbGauss
! PREPARATION DE UGradPhiU
         ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                   + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                   + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE TAU
         TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RESIDU(1:nbPhiF))

         do k = 1, nbGauss
            RESIDU(1:nbPhiF) =
     &      RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*ETA(1:nbPhiF,k)*TAU(k)*weight(k)
         enddo 
         RESIDU(1:nbPhiF)=RESIDU(1:nbPhiF)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RESIDU(1:nbPhiF)*invdt
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RESIDU(1:nbPhiF)*DFDT(n)
      enddo

! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
! CONSTRUCTION DU TERME DE SUPGMassF
         do n = 1, nbPhiU
            do i = 1, 3
               call DZEROS(nbPhiF, RESIDU(1:nbPhiF))

               do k = 1, nbGauss
                  RESIDU(1:nbPhiF) =
     &            RESIDU(1:nbPhiF) +
     &            DFkDt(k)*(PhiU(n,k)*GradPhiF(1:nbPhiF,i,k))*
     &            TAU(k)*weight(k)
               enddo 
               RESIDU(1:nbPhiF) = 
     &         RESIDU(1:nbPhiF)*ABS(jac)

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
               FINDEX = FOffset + 1
               LINDEX = FOffset + nbPhiF
               CINDEX = n + (i-1)*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE

               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RESIDU(1:nbPhiF)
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

! CALCUL DE TAU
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
      subroutine DGTransportF
     &  (
     &  ED, MD ,e , UTFP, UTFPTemp, nbPhiU, U, Uk3D, GradUk3D, F,    
     &  nbPhiF, PhiF3D, GradPhiF, time, nbQuad2D, Quad2D, weight2D,  
     &  nbQuad3D, ptQuad3D, ptQuad3DK, weight3D, jac3D, FNI2D, UNI2D,  
     &  buildMat, diff, elNumbr, ResNRM2, dUNRM2, dUNRMINF, unsteady, 
     &  dFdt, dt, isTrSL, TrSLType, err
     &  )

! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      type(MeshData), intent(in)                      :: MD
      integer, intent(in)                             :: e
      double precision, dimension(:), intent(inout)   :: UTFP
      double precision, dimension(:), intent(in)      :: UTFPTemp
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: Uk3D
      double precision, dimension(:,:,:), intent(in)  :: GradUk3D
      double precision, dimension(:), intent(inout)   :: F
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: PhiF3D
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      double precision, intent(in)                    :: time
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(in)      :: weight2D
      integer, intent(in)                             :: nbQuad3D
      double precision, dimension(:,:), intent(in)    :: ptQuad3D ! DG err
      double precision, dimension(:,:), intent(in)    :: ptQuad3DK
      double precision, dimension(:), intent(in)      :: weight3D
      double precision, intent(in)                    :: jac3D
      type(NodalInterp), intent(inout)                :: FNI2D
      type(NodalInterp), intent(inout)                :: UNI2D
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      integer, dimension(:), intent(in)               :: elNumbr
      double precision, intent(inout)                 :: ResNRM2
      double precision, intent(inout)                 :: dUNRM2
      double precision, intent(inout)                 :: dUNRMINF
      logical, intent(in)                             :: unsteady
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, intent(in)                    :: dt
      logical, intent(in)                             :: isTrSL
      character(len=*), intent(in)                    :: TrSLType                 
      integer, intent(out)                            :: err

! VARIABLES
      integer                                      :: b ! debug
      integer                                      :: a 
      integer                                      :: i
      integer                                      :: j
      integer                                      :: n
      integer                                      :: k
      integer                                      :: noeud
      integer                                      :: elNbFace
      integer                                      :: elNbFaceVert
      integer                                      :: elNbVert
      integer                                      :: eAnalog
      integer                                      :: elNbNode
      integer                                      :: elNbVect
      integer                                      :: elOffset
      integer                                      :: elDOF
      integer                                      :: INFO
      integer                                      :: elNbEdge
      double precision                             :: AreaJac
      double precision, parameter                  :: tol        =1.0d-8 ! ATTENTION : DEPEND GRANDEMENT DE LA SOLUTION INITIALE
      double precision                             :: errRel     = 0.0d0
      double precision                             :: eldUNRMINF = 0.0d0
      double precision                             :: invdt
      character(len=16)                            :: FPhiType
      character(len=16)                            :: UPhiType
      integer,dimension(:,:), pointer              :: TagFace  => NULL() 
      integer, dimension(:,:), pointer             :: connect  => NULL()
      integer, dimension(:,:), pointer             ::elFaceGraph=>NULL()
      integer, dimension(:,:),pointer              :: indUTFP  => NULL()
      integer, dimension(:), pointer               ::indUTFPFace=>NULL()
      integer, dimension(:), pointer               :: Perm     => NULL()
      integer,dimension(:,:),pointer               ::elEdgeGraph=>NULL()
      double precision, dimension(:,:), pointer    :: Quad2D3D => NULL()
      double precision, dimension(:,:), pointer    :: U2D      => NULL()
      double precision, dimension(:,:), pointer    :: phiF2D   => NULL()
      double precision, dimension(:,:), pointer    :: coord    => NULL()
      double precision, dimension(:,:), pointer    :: triaVert => NULL()
      double precision, dimension(:,:), pointer    :: tetraVert=> NULL()
      double precision, dimension(:), pointer      :: Fmoins   => NULL()
      double precision, dimension(:), pointer      :: FStar    => NULL()
      double precision, dimension(:), pointer      :: UFNod    => NULL()
      double precision, dimension(3)               :: normal   
      double precision, dimension(3)               :: UFace    
!       double precision, dimension(:), pointer      :: Umiddle  => NULL()
      integer, dimension(4)                        :: NodExclu
      double precision, dimension(3)               :: FaceBarycenter
      character(len=16)                               :: filename
      logical                                       :: test =.false.
      double precision, dimension(4,4)              :: matTest = 0.0d0
      double precision, dimension(4)                :: vecTemp =0.0d0
      double precision, dimension(4)                :: RHSTEMP = 0.0d0
      double precision, dimension(4)                :: vecFtemp 
! FONCTION
      double precision                          :: DNRM2

      external                                  :: DNRM2
      external                                  :: DGESV

      write(IOS_STDOUT,'(i0)') nbPhiF
!       call testscale(nbPhiF)
!       stop
        filename = 'ele.test' ! DG
      open(unit=IOS_VAR, file=filename, action='write')
! INFORMATIONS sur L'ELEMENT DE REFERENCE
      elNbFaceVert = getElNbFaceVert(ED, err)
      elNbVert     = getElNBVert(ED, err)
      elNbFace     = getElNbFace(ED, err)
      elNbEdge     = getElNbEdge(ED, err)
      FPhiType     = getVarInterpType(ED,'F',err)
      UPhiType     = getVarInterpType(ED,'U1',err)
      elDOF        = getVarNBELDOF(ED,'',err)
      elNbNode     = getVarElNbNode(ED,'',err)
      elNbVect     = getVarElNbVect(ED, '', err)

      call getElFaceGraph(ED, elFaceGraph,err)

! NOEUDS EXCLUS POUR LES FACES
      NodExclu = (/4,3,1,2/)

! INFORMATION SUR LE MESH
      call getMeshCoord(MD, coord, err)
      call getMeshConnect(MD, connect, err)

!  ON CHERCHE LA LISTE DES TAGS POUR LES NOEUDS
      call getMeshTagFace(MD, TagFace, err)

! ALLOCATION
      allocate(Quad2D3D(3,nbQuad2D), stat=err)
      if(err==0) allocate(triaVert(3,elNbFaceVert), stat=err)
      if(err==0) allocate(tetraVert(3,elNbVert), stat=err)
      if(err==0) allocate(U2D(3,nbQuad2D), stat=err)
      if(err==0) allocate(Fmoins(nbPhiF), stat=err)
      if(err==0) allocate(indUTFP(nbPhiF,elNbFace),stat=err)
      if(err==0) allocate(indUTFPFace(elNbFaceVert),stat=err)
      if(err==0) allocate(FStar(nbPhiF), stat=err)
      if(err==0) allocate(UFNod(3*nbPhiF), stat=err)
      if(err==0) allocate(Perm(nbPhiF), stat=err)

! VALEUR DU CHAMP DE VITESSE SITUEE AU MEME NOEUD GEOMETRIQUE QUE F
      UFNod(1:nbPhiF) = U(1:nbPhiF)
      UFNod(nbPhiF+1:2*nbPhiF) = U(nbPhiU+1:nbPhiU+nbPhiF)
      UFNod(2*nbPhiF+1:3*nbPhiF) = U(2*nbPhiU+1:2*nbPhiU+nbPhiF)

      if(MAXVAL(abs(UFNod))>tol)then

! INFORMATIONS SUR L'ELEMENT COURANT
        call getMeshElVertex(MD, e, tetraVert, err)
      
! INITIALISATION
        do i = 1, nbPhiF
          call DZEROS(nbPhiF, DGMat(1:nbPhiF,i))
          call DZEROS(nbPhiF, matTest(1:nbPhiF,i))
        enddo

        call DZEROS(nbPhiF, DGRHS(1:nbPhiF))
        call DZEROS(nbPhiF, RESIDU(1:nbPhiF))
        call DZEROS(nbPhiF, ERESIDU(1:nbPhiF))
        call DZEROS(nbPhiF, DGdSOL(1:nbPhiF))
        call DZEROS(nbPhiF, L(1:nbPhiF))
        call DZEROS(nbPhiF, R(1:nbPhiF))
        call DZEROS(nbPhiF, W1(1:nbPhiF))
        call DZEROS(nbPhiF, W2(1:nbPhiF))
        call DZEROS(nbPhiF, W3(1:nbPhiF))
        call DZEROS(nbPhiF, W4(1:nbPhiF))
        W5 = 0

        if(unsteady) invdt = 1.0d0/dt
!         testFace = 1  

        do n = 1, nbPhiF
          call DZEROS(nbPhiF, RESIDU(1:nbPhiF))
          call DZEROS(nbPhiF, ERESIDU(1:nbPhiF))

          do k = 1, nbQuad3D
! INTEGRATION DE (U*GRAD)Phi_i*Phi_j
              RESIDU(1:nbPhiF) = 
     &        RESIDU(1:nbPhiF) +
     &       (Uk3D(1,k)*GradPhiF(n,1,k) + 
     &        Uk3D(2,k)*GradPhiF(n,2,k) +
     &        Uk3D(3,k)*GradPhiF(n,3,k) 
     &       )*weight3D(k)*PhiF3D(1:nbPhiF,k)
! INTEGRATION DE (Grad*U)Phi_i*Phi_j
!               RESIDU(1:nbPhiF) = 
!      &        RESIDU(1:nbPhiF) +
!      &       (GradUk3D(1,1,k) + 
!      &        GradUk3D(2,2,k) +
!      &        GradUk3D(3,3,k) 
!      &       )*weight3D(k)*PhiF3D(n,k)*PhiF3D(1:nbPhiF,k)
            
            if(unsteady)then
              ERESIDU(1:nbPhiF) =
     &        ERESIDU(1:nbPhiF) +
     &        PhiF3D(n,k)*weight3D(k)*
     &        PhiF3D(1:nbPhiF,k)*abs(jac3D)
            endif
          enddo
          RESIDU(1:nbPhiF) = RESIDU(1:nbPhiF)*abs(jac3D)

! MATRICE ELEMENTAIRE
          if(buildMat)then
            DGMat(1:nbPhiF, n) = 
     &      DGMat(1:nbPhiF, n) +
     &      RESIDU(1:nbPhiF)

            if(unsteady)then
              DGMat(1:nbPhiF, n) = 
     &        DGMat(1:nbPhiF, n) +
     &        ERESIDU(1:nbPhiF)*invdt
            endif
          endif
! MEMBRE DE DROITE
          DGRHS(1:nbPhiF) = 
     &    DGRHS(1:nbPhiF) - 
     &    RESIDU(1:nbPhiF)*F(n)
          if(unsteady)then
            DGRHS(1:nbPhiF) = 
     &      DGRHS(1:nbPhiF) -
     &      ERESIDU(1:nbPhiF)*dFdt(n)
          endif
        enddo
          call WriteElMat(DGMat, nbPhiF, 'masse')

! LES F DES ELEMENTS PARTAGEANT UNE FACE CORRESPONDANTS AU NOEUD DE 
! L'ELEMENT COURANT
        call getMeshFluxTable
     &       (
     &       W5, MD, ED, e, elNbFace, elNbVert, indUTFP, err
     &       )

        vecFtemp = F

        do i = 1, elNbFace

! INITIALISATION
! ON MET Fmoins A ZERO POUR ETRE SUR DE NOTRE INTEGRATION SUR LA FACE
          call DZEROS(nbPhiF, Fmoins(1:nbPhiF))
          Fmoins(elFaceGraph(:,i))= F(elFaceGraph(:,i)) ! on lui attribue les valeurs de F initialement sur la face

          triaVert = coord(:,connect(elFaceGraph(:,i),e))
          FaceBarycenter(1) = sum(triaVert(1,:))/3.0d0
          FaceBarycenter(2) = sum(triaVert(2,:))/3.0d0
          FaceBarycenter(3) = sum(triaVert(3,:))/3.0d0
          UFace(1) = sum(U(elFaceGraph(:,i)))/3.0d0
          UFace(2) = sum(U(elFaceGraph(:,i)+nbPhiU))/3.0d0
          UFace(3) = sum(U(elFaceGraph(:,i)+2*nbPhiU))/3.0d0

! TRANSFERT DES POINTS DE GAUSS DU TRIANGLE 2D SUR LA FACE DU 
! TETRAEDRE 
          call coord2DCoord3D
     &      (
     &      Quad2D, nbQuad2D, triaVert, tetraVert, Quad2D3D, err
     &      )

! CALCUL DE LA NORMALE SUR LA FACE ET DU JACOBIEN SUR LA FACE
          AreaJac = AreaJacobian(triaVert,normal)
          call DirectionNormal
     &         (
     &         normal,FaceBarycenter,coord(:,connect(NodExclu(i),e))
     &         )

! VERIFICATION DU INFOW
          if((UFace(1)*normal(1)+UFace(2)*normal(2)+UFace(3)*normal(3))
     &        <0.0d0)then
              vecTemp(i) = 
     &        (UFace(1)*normal(1)+UFace(2)*normal(2)+UFace(3)*normal(3))
!             
! EVALUATION DU CHAMP DE VITESSE SUR LES POINTS DE GAUSS DE LA FACE
! ATTENTION: LA VITESSE EST CONTINU
          call evalNI(UNI2D, Quad2D3D, nbQuad2D, err)
          call VectInterpNI(UNI2D, U, U2D, err)

! EVALUATION DE F SUR LES POINTS DE GAUSS DE LA FACE 
! ATTENTION: F EST DISCONTINU
! PHI 2D SUR LA FACE DE L'ELEMENT COURANT
          call evalNI(FNI2D, Quad2D3D, nbQuad2D, err)
          call getNI(FNI2D, PhiF2D, err)

! CHERCHE L'ELEMENT QUI PARTAGE CETTE FACE AVEC L'ELEMENT COURANT
          eAnalog = getMeshFaceAssociatedElement(MD, e, i, err)

! SI C'EST UN ELEMENT SUR LA FRONTIERE,
          if(eAnalog==e)then
! ON IMPOSE LE FLUX. SI CE N'EST PAS UN INFLOW, IL NE SERA PAS CONSIDERE
! A L'ASSEMBLAGE
            Fmoins(elFaceGraph(:,i))= F(elFaceGraph(:,i))
            do a = 1, elNbFaceVert
              noeud = elFaceGraph(a,i)
              call DGBoundaryCdn
     &             (
     &             Fmoins,TagFace(e,i),
     &             coord(:,connect(elFaceGraph(a,i),e)), noeud, time
     &             )
            enddo
          else
! CHERCHE LES NOEUDS CORRESPONDANT SUR L'ELEMENT ANALOGUE
            indUTFPFace = indUTFP(elFaceGraph(:,i),i)
            Fmoins(elFaceGraph(:,i)) = UTFPTemp(indUTFPFace)
!             Fmoins(elFaceGraph(:,i)) = UTFP(indUTFPFace)

          endif

          do n = 1, nbPhiF

! INITIALISATION
            call DZEROS(nbPhiF, RESIDU(1:nbPhiF))
            call DZEROS(nbPhiF, ERESIDU(1:nbPhiF))
            do k = 1, nbQuad2D

! VERIFICATION SI C EST UN INFLOW
! CALCUL DE -(U*n)*Phi_i*Phi_j
                RESIDU(1:nbPhiF) = 
     &          RESIDU(1:nbPhiF) -
     &          (U2D(1,k)*normal(1) + 
     &          U2D(2,k)*normal(2) +
     &          U2D(3,k)*normal(3) 
     &          )*weight2D(k)*PhiF2D(n,k)*PhiF2D(1:nbPhiF,k)

! CALCUL DE -(U*n)*F_moins*Phi_i*Phi_j
                ERESIDU(1:nbPhiF) = 
     &          ERESIDU(1:nbPhiF) -
     &          (U2D(1,k)*normal(1) + 
     &          U2D(2,k)*normal(2) +
     &          U2D(3,k)*normal(3) 
     &          )*weight2D(k)*PhiF2D(n,k)*PhiF2D(1:nbPhiF,k)

            enddo
            RESIDU(1:nbPhiF) = RESIDU(1:nbPhiF)*abs(AreaJac)
            ERESIDU(1:nbPhiF) = ERESIDU(1:nbPhiF)*abs(AreaJac)

! MATRICE ELEMENTAIRE
            if(buildMat)then
              write(IOS_STDOUT,'(i0)') e
              DGMat(1:nbPhiF, n) = 
     &        DGMat(1:nbPhiF, n) +
     &        RESIDU(1:nbPhiF)
              matTest(1:nbPhiF, n) = 
     &        matTest(1:nbPhiF, n)  +
     &        RESIDU(1:nbPhiF)
            endif
! MEMBRE DE DROITE
            DGRHS(1:nbPhiF) = 
     &      DGRHS(1:nbPhiF) - 
     &      RESIDU(1:nbPhiF)*F(n) +
     &      ERESIDU(1:nbPhiF)*Fmoins(n)
          enddo          
          nullify(PhiF2D)
          endif ! verification du inflow
        enddo
          call WriteElMat(matTest, nbPhiF, 'bor')

          call WriteElMat(DGMat, nbPhiF, 'elMatbf')

! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE 
! DROITE EST PLUS PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
        do i = 1, nbPhiF
           if(ABS(DGRHS(i)) < epsilon(1.0d0)) DGRHS(i)=0.0d0
        enddo
!           elMat = elMat + matTest
!           call WriteElMat(elMat, nbPhiF, 'testmat')
        RHSTEMP = DGRHS(1:nbPhiF)
! 1) RESCALING DE LA MATRICE
      call RESCALINGELMAT(nbPhiF, DGMat, L, R, err)

! 2) Application sur elRHS => inv(D1_hat)*elRHS
      DGRHS(1:nbPhiF) = DGRHS(1:nbPhiF)/L(1:nbPhiF)

! 3) Resolution locale
      call DLUFACTORIZE(nbPhiF, DGMat, err)
      call DLUITERREF(nbPhiF,W1,W2,DGMat,DGdSOL,DGRHS,10,1.d-18,err)

! 4) Recuperation de la solution
      DGdSOL(1:nbPhiF) = DGdSOL(1:nbPhiF)/R(1:nbPhiF)
! RESOLUTION DU SYSTEME LOCAL
!       call DGSolveMat
!            (
!            nbPhiF,W1(1:nbPhiF),W2(1:nbPhiF),DGMat(1:nbPhiF,1:nbPhiF),
!            DGRHS(1:nbPhiF),DGdSOL(1:nbPhiF),L(1:nbPhiF),R(1:nbPhiF),n,
!            epsilon,err
!            )

! APPLICATION DE LA CORRECTION
        FStar = F + DGdSOL(1:nbPhiF)

! ON APPLIQUE LE SLOPE LIMITER
        if(isTrSL)then
          call getElEdgeGraph(ED, elEdgeGraph, err)
          call slopeLimiter(elEdgeGraph,elnbEdge,FStar,nbPhiF,err)

! ATTENTION : ON CONSIDERE QUE SI LA CORRECTION SUR F SANS SLOPE LIMITER
!             NE BOUGE PLUS, ALORS, LA CORRECTION SUR F AVEC SLOPE
!             LIMITER NE BOUGE PLUS AUSSI. CA EVITE D'EMMAGASINER UN 
!             AUTRE UTFP.

          DGdSOL(1:nbPhiF) = F-FStar  
          F = FStar
        else
          F = FStar
! CALCUL DE LA NORME DU RESIDU          
          ResNRM2  = sqrt(ResNRM2**2.0d0+DNRM2(nbPhiF, DGRHS, 1)**2.0d0)

        endif

! CALCUL DES NORMES
        dUNRM2   = sqrt(dUNRM2**2.0d0+DNRM2(nbPhiF, DGdSOL, 1)**2.0d0)
        eldUNRMINF  = DNRMINF(nbPhiF, DGdSOL)

        if(maxval(abs(F))>10.0d0)then

          write(IOS_VAR,'(a)') 'element'
          write(IOS_VAR,'(i0)') e
          write(IOS_VAR,'(a)') 'correction'
          write(IOS_VAR,'(E23.16)') DNRMINF(nbPhiF, DGdSOL)
          write(IOS_VAR,'(a)') 'eldSOL'
          do i = 1, nbPhiF
          write(IOS_VAR,'(E23.16)') DGdSOL(i)
          enddo
          write(IOS_VAR,'(a)') 'Vertex'
          do i = 1, 4
          write(IOS_VAR,'(E23.16,1x,E23.16,1x,E23.16)') 
     &    tetraVert(1,i), tetraVert(2,i), tetraVert(3,i)
          enddo
           write(IOS_VAR,'(a)') 'prod scalaire'
          do i = 1, nbPhiF
          write(IOS_VAR,'(E23.16)') vecTemp(i)
          enddo
           write(IOS_VAR,'(a)') 'Fbf'
          do i = 1, nbPhiF
          write(IOS_VAR,'(E23.16)') vecFtemp(i)
          enddo
           write(IOS_VAR,'(a)') 'F'
          do i = 1, nbPhiF
          write(IOS_VAR,'(E23.16)') F(i)
          enddo
          write(IOS_VAR,'(a)') 'U'
          do i = 1, 3*nbPhiU
            write(IOS_VAR,'(E23.16)') U(i)
          enddo
          write(IOS_VAR,'(a)') 'elRHSbf'
          do i = 1, nbPhiF
            write(IOS_VAR,'(E23.16)') RHSTEMP(i)
          enddo
          write(IOS_VAR,'(a)') 'elRHSaf'
          do i = 1, nbPhiF
            write(IOS_VAR,'(E23.16)') DGRHS(i)
          enddo
          stop
        endif

        if(eldUNRMINF > dUNRMINF) dUNRMINF = eldUNRMINF

! ON L'INSERE DANS UTFP
        call putElVarCoef(ED,'F',elNumbr,UTFP,F,err)

      endif

! DESALLOCATION
        if(associated(Quad2D3D)) deallocate(Quad2D3D)
        if(associated(triaVert)) deallocate(triaVert)
        if(associated(tetraVert)) deallocate(tetraVert)
        if(associated(U2D)) deallocate(U2D)
        if(associated(Fmoins)) deallocate(Fmoins)
        if(associated(indUTFP)) deallocate(indUTFP)
        if(associated(indUTFPFace)) deallocate(indUTFPFace)
        if(associated(FStar)) deallocate(FStar)
        if(associated(UFNod)) deallocate(UFNod)
        if(associated(Perm)) deallocate(Perm)

        nullify(Quad2D3D)
        nullify(triaVert)
        nullify(tetraVert)
        nullify(U2D)
        nullify(Fmoins)
        nullify(indUTFP)
        nullify(indUTFPFace)
        nullify(FStar)
        nullify(UFNod)
        nullify(Perm)

        nullify(coord)
        nullify(connect)
        nullify(elFaceGraph)
        nullify(TagFace)
        nullify(elEdgeGraph)
        close(IOS_VAR)
      err = OK()

      end subroutine DGTransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine parameterSL(maxF,minF,alpha)
      implicit none 
!     ARGUMENT(S)
      double precision, intent(inout)                   :: maxF
      double precision, intent(inout)                   :: minF
      double precision, intent(inout)                   :: alpha

      maxF = 1.0d0
      minF = 0.0d0
      alpha = 2.0d0

      return
      end subroutine parameterSL
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function minmod(x)
      implicit none 
!     ARGUMENT(S)
      double precision,dimension(:),intent(in)              :: x
!     VARIABLE(S)
      double precision,dimension(3)                         :: y
      integer                                               :: i
      
      do i = 1 ,3
        if(x(i)<0.0d0)    y(i) = -1.0d0
        if(x(i)==0.0d0)   y(i) = 0.0d0
        if(x(i)>0.0d0)    y(i) = 1.0d0 
      enddo

      if(y(1)==y(2) .and. y(1)==y(3))then
        minmod = minval(abs(x))
      else
        minmod = 0.0d0
      endif
      return
      end function minmod
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine slopeLimiter(elEdgeGraph,elnbEdge,F,nbPhiF,err)
! ARGUMENT(S)
      integer,dimension(:,:),intent(in)               :: elEdgeGraph
      integer,intent(in)                              :: elnbEdge
      double precision,dimension(:),intent(inout)     :: F 
      integer,intent(in)                              :: nbPhiF 
      integer,intent(inout)                           :: err

! VARIABLES
      integer                                         :: j
      double precision                                :: upperBound
      double precision                                :: lowerBound
      double precision                                :: um1
      double precision                                :: um2
      double precision                                :: umoy
      double precision                                :: sm
      double precision                                :: alpha
      double precision,dimension(3)                   :: x
      double precision,dimension(:),pointer           :: Fbefore
      double precision, parameter                     :: tol = 1.0e-12
      double precision, parameter                     :: tol1 = 1.0e-14
      integer, parameter                              :: iterMax = 10
      integer                                         :: iter = 0

! ALLOCATION
      allocate(Fbefore(nbPhiF),stat=err)

! INITIALISATION
        call parameterSL(upperBound,lowerBound,alpha)
        iter = 0
!                   if(maxval(T%F)>upperBound .or. minval(T%F)<lowerBound)
!                   do while(maxval(T%F-upperBound)<tol .or. 
!       BIEN REFLECHIR AU IF : c' est adapter pour min = 0 et max = 1
        if((maxval(F)-upperBound)>tol .or. 
     &                  (lowerBound - minval(F))>tol)then
          do while(iter<itermax)
            Fbefore = F
            do j = 1, elNbEdge
              um1 = F(elEdgeGraph(1,j))
              um2 = F(elEdgeGraph(2,j))
              if((um1-upperBound)>tol .or. (lowerBound-um1)>tol .or.
     &           (um2-upperBound)>tol .or. (lowerBound-um2)>tol)then
                  
                umoy = (um1+um2)/2.0d0
                                          
                if(um1>um2)then !
!               CAS 1 : 1 umoy 0
                  x(1) = um2-um1
                  x(2) = alpha*(umoy-upperBound)
                  x(3) = alpha*(lowerBound-umoy)
                  sm = minmod(x)
      !                                     um1 = umoy - sm/2.0d0
      !                                     um2 = umoy + sm/2.0d0
                elseif(um1<um2)then !
!               CAS 2 : 0 umoy 1
            !                             if(max(um1,um2)>upperbound .or. min...)
                  x(1) = um2-um1
                  x(2) = alpha*(umoy-lowerBound)
                  x(3) = alpha*(upperBound-umoy)
                  sm = minmod(x)
                else
                  sm = 0.0d0
                endif 
                um1 = umoy - sm/2.0d0
                um2 = umoy + sm/2.0d0
                F(elEdgeGraph(1,j)) = um1
                F(elEdgeGraph(2,j)) = um2
              endif
            enddo
            iter = iter + 1
            if(maxval(abs(F-Fbefore))<tol1)then
              iter = iterMax
            endif
          enddo
        endif
      
 
      if(associated(Fbefore)) deallocate(Fbefore)
      nullify(Fbefore)

      end subroutine slopeLimiter
!======================================================================!
!                                                                      !
!======================================================================!
      end module NS3DResiduMod