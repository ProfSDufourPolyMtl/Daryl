<<<<<<< HEAD
      module NSMultiphaseMod
=======
      module NS3DMultiphaseMod
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
      use ConstantMod
      use BlasAddonsMod
      implicit none 
!======================================================================!
! DONNEES GLOBALES PRIVEES DU MODULE                                   !
!======================================================================!
! LA STRUCTURE EST CONSIDEREE COMME ETANT UN SINGLETON
      character(len=16), parameter, private     :: PC    = 'LINEAR'
!       character(len=16), parameter, private     :: PC    = 'CUBIC'
!       character(len=16), parameter, private     :: PC    = 'SINUSOIDAL'

! STANDARD
      double precision, parameter, private      :: PCMIN = 0.0d0
      double precision, parameter, private      :: PCMAX = 1.0d0
      double precision, parameter, private      :: ISO   = 0.5d0
      double precision, parameter, private      :: PCM   = 0.5d0

! CENTREE
!       double precision, parameter, private      :: PCMIN = -0.5d0
!       double precision, parameter, private      :: PCMAX =  0.5d0
!       double precision, parameter, private      :: ISO   =  0.0d0
!       double precision, parameter, private      :: PCM   =  0.5d0

!  NOTE:
!  PCM = 0.5d0*(PCMAX-PCMIN)
!  ISO = 0.5d0*(PCMAX+PCMIN)
! ATTENTION, TOUTE MODIFICATION DE CES VALEURS EST UNE ACTION 
! RISQUEE. IL Y AURA DU FINE TUNING A FAIRE UN PEU PARTOUT... 

      contains
!======================================================================!
!                                                                      !
!======================================================================!
<<<<<<< HEAD
      double precision function PseudoConcentration(ord,Dist,eps)
=======
      double precision function NSPseudoConcentration(ord,Dist,eps)
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
      implicit none 
! ARGUMENTS
      integer, intent(in)                       :: ord
      double precision, intent(in)              :: Dist
      double precision, intent(in)              :: eps

! NOTE : CETTE FONCTION EST CELLE QUI PERMET DE DEFINIR LA PSEUDO 
!        CONCENTRATION.  AU DEPART, SEULLE LA VERSION SINUSOIDALE 
!        ETAIT DISPONIBLE.  J'AI DECIDER DE METTRE CETTE FONCTION 
!        DANS LES MAINS DE L'UTILISATEUR.  JE CROIS QUE CETTE 
!        FACON DE FAIRE FACILITE L'ETUDE DES DIFFERENTES POSSIBILITES
!        ET L'INNOVATION.
!        
! IMPORTANT: IL EST DE VOTRE DEVOIR DE VEILLER A CE QUE CETTE FONCTION 
!            SOIT BIEN DENINIT.  VOUS DEVEZ FOURNIR LA VALEUR DE LA 
!            FONCTION AINSI QUE CELLE DES SES 2 PREMIERES DERIVEES.

! VARIABLE
      double precision                          :: Pi

! CORPS DE LA FONCTION 
      Pi = CST_PI

      select case(trim(PC))
      case('SINUSOIDAL')
         select case(ord)
! LA FONCTION
         case(0)
            if(Dist <= -eps)then 
<<<<<<< HEAD
              PseudoConcentration = PCMIN
            elseif(Dist >= eps)then 
              PseudoConcentration = PCMAX
            else
               PseudoConcentration = 
=======
              NSPseudoConcentration = PCMIN
            elseif(Dist >= eps)then 
              NSPseudoConcentration = PCMAX
            else
               NSPseudoConcentration = 
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
     &         PCM*(Dist/eps + sin(Pi*Dist/eps)/Pi) + ISO
            endif

! SA DERIVEE PREMIERE
         case(1)
            if(Dist <= -eps .or. Dist >= eps)then 
<<<<<<< HEAD
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 
=======
               NSPseudoConcentration = 0.0d0
            else
               NSPseudoConcentration = 
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
     &         PCM*(1.0d0 + cos(Pi*Dist/eps))/eps
            endif

! SA DERIVEE SECONDE
         case(2)
            if(Dist <= -eps .or. Dist >= eps)then 
<<<<<<< HEAD
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 
=======
               NSPseudoConcentration = 0.0d0
            else
               NSPseudoConcentration = 
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
     &         -PCM*(Pi/(eps*eps))*sin(Pi*Dist/eps)
            endif
         end select

      case('CUBIC')
         select case(ord)
! LA FONCTION
         case(0)
            if(Dist <= -eps)then 
<<<<<<< HEAD
              PseudoConcentration = PCMIN
            elseif(Dist >= eps)then 
              PseudoConcentration = PCMAX
            else
               PseudoConcentration = 
=======
              NSPseudoConcentration = PCMIN
            elseif(Dist >= eps)then 
              NSPseudoConcentration = PCMAX
            else
               NSPseudoConcentration = 
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
     &         PCM*((4.0d0*eps-2.0d0*Dist)*(Dist+eps)**2.0d0
     &          /(4.0d0*eps**3.0d0) - 1.0d0) + ISO
            endif

! SA DERIVEE PREMIERE
         case(1)
            if(Dist <= -eps .or. Dist >= eps)then 
<<<<<<< HEAD
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 
=======
               NSPseudoConcentration = 0.0d0
            else
               NSPseudoConcentration = 
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
     &         -PCM*1.5d0*(Dist+eps)*(Dist-eps)/eps**3.0d0
            endif

! SA DERIVEE SECONDE
         case(2)
            if(Dist <= -eps .or. Dist >= eps)then 
<<<<<<< HEAD
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 
=======
               NSPseudoConcentration = 0.0d0
            else
               NSPseudoConcentration = 
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
     &         -PCM*3.0d0*Dist/eps**3.0d0
            endif
         end select

      case('LINEAR')
         select case(ord)
! LA FONCTION
         case(0)
            if(Dist <= -eps)then 
<<<<<<< HEAD
               PseudoConcentration = PCMIN
            elseif(Dist >= eps)then 
               PseudoConcentration = PCMAX
            else
               PseudoConcentration = PCM*(Dist/eps) + ISO
=======
               NSPseudoConcentration = PCMIN
            elseif(Dist >= eps)then 
               NSPseudoConcentration = PCMAX
            else
               NSPseudoConcentration = PCM*(Dist/eps) + ISO
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
            endif

! SA DERIVEE PREMIERE
         case(1)
            if(Dist <= -eps .or. Dist >= eps)then 
<<<<<<< HEAD
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = PCM*(1.0d0/eps)
=======
               NSPseudoConcentration = 0.0d0
            else
               NSPseudoConcentration = PCM*(1.0d0/eps)
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
            endif

! SA DERIVEE SECONDE
         case(2)
            if(Dist <= -eps .or. Dist >= eps)then 
<<<<<<< HEAD
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 0.0d0
=======
               NSPseudoConcentration = 0.0d0
            else
               NSPseudoConcentration = 0.0d0
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
            endif
         end select
      end select
      return
<<<<<<< HEAD
      end function PseudoConcentration
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function getPseudoConcISO()
      implicit none 

      getPseudoConcISO = ISO
      return
      end function getPseudoConcISO
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function DeltaDirac()
      implicit none 

      DeltaDirac = 1.0d0/(PCMAX - PCMIN)
      return
      end function DeltaDirac
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PseudoConcNormalize(N,F)
=======
      end function NSPseudoConcentration
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NSgetPseudoConcISO()
      implicit none 

      NSgetPseudoConcISO = ISO
      return
      end function NSgetPseudoConcISO
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NSDeltaDirac()
      implicit none 

      NSDeltaDirac = 1.0d0/(PCMAX - PCMIN)
      return
      end function NSDeltaDirac
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSPseudoConcNormalize(N,F)
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(inout)   :: F

! CORPS DE LA FONCTION 
      call NORMALIZE(N,F,PCMIN,PCMAX)
      
      return
<<<<<<< HEAD
      end subroutine PseudoConcNormalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PseudoConcMerge(N,F,u,v)
=======
      end subroutine NSPseudoConcNormalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NSPseudoConcMerge(N,F,u,v)
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:), intent(inout)   :: u
      double precision, dimension(:), intent(inout)   :: v

! VARIABLE 
      integer                                         :: i 
! Soit g: [PCMIN, PCMAX] -> [0, 1] definie par 
!                    y   -> (y-PCMIN)/(PCMAX-PCMIN)
!      F: R -> [PCMIN, PCMAX] la pseudo-concentration
! Posons G = (goF)(x)
! Cette fonction fait 
! u = (v-u)G + u = vG - uG + u = vG + (1-G)u

! v = v - u
      call DAXPY(n, -1.0d0, u, 1, v, 1)
! v = v * G
      do i = 1, n
         if(F(i) <= PCMIN)then
            v(i) = 0.0d0
         elseif(F(i) >= PCMAX)then
            v(i) = v(i)
         else
            v(i) = v(i) * (F(i)-PCMIN)/(PCMAX-PCMIN)
         endif
      enddo 

! u = u+v
      call DAXPY(n, 1.0d0, v, 1, u, 1)
! v = u
      call DCOPY(n, u, 1, v, 1)

      return 
<<<<<<< HEAD
      end subroutine PseudoConcMerge
!======================================================================!
!                                                                      !
!======================================================================!
      end module NSMultiphaseMod
=======
      end subroutine NSPseudoConcMerge
!======================================================================!
!                                                                      !
!======================================================================!
      end module NS3DMultiphaseMod
>>>>>>> 489a6a56713f5b95272a87eeaea112bd6043f2d1
