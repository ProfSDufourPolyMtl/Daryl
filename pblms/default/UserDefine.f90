      module UserDefineMod
      use ConstantMod
      implicit none 
!======================================================================!
! LES CONSTANTES                                                       !
!======================================================================!      
      double precision, parameter, private      :: Re    =  1.0d0
      double precision, parameter, private      :: Q     =  0.5d0
      double precision, parameter, private      :: vTop  =  0.0d0  
      double precision, parameter, private      :: UDeps        = 0.2d0    
!======================================================================!
! LES INTERFACES (POLYMORPHISME)                                       !
!======================================================================!
      interface Dirichlet
         module procedure NodalDirichlet, VectDirichlet
      end interface Dirichlet  
      
      interface InitialSolution
         module procedure NodalInitialSolution, VectInitialSolution
      end interface InitialSolution
      
      contains    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NodalDirichlet(var, tag, x, t, flag, ND)
      implicit none 

! ARGUMENT(S)
      character(len=*)                          :: var
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision                          :: t
      integer                                   :: flag
      double precision                          :: ND

! VARIABLE(S)
      double precision                          :: dpdx

      dpdx = -12.0d0*(2.0d0*Q -vTop/2.0d0)


! INITIALISATION DES FLAGS
      flag = 0
      ND = 0.0d0

! CORPS DE LA FONCTION

! ENTREE
      if(tag == 33 ) then
         select case(var)
         case('U1')
            ND = 64.0d0*x(2)*(0.25-x(2))
            flag = 1!0

         case('U2')
            ND = 0.0d0
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 0

         case('F')
!             ND = 2.0d0
            if(x(2) > UDeps) then
               ND =  1.0d0
            elseif(x(2) < -UDeps) then
               ND = 0.0d0
            else
               ND = 0.5d0*x(2)/UDeps + 0.5d0
            endif
            flag = 1

         case('T')
            ND = 1.0d0
            flag = 2
         end select
      endif 
! ENTREE
      if(tag == 35 ) then
         select case(var)
         case('U1')
            ND = -192.0d0*x(2)*(0.25+x(2))
            flag = 1!0

         case('U2')
            ND = 0.0d0
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 0

         case('F')
!             ND = 2.0d0
            if(x(2) > UDeps) then
               ND = 1.0d0
            elseif(x(2) < -UDeps) then
               ND = 0.0d0
            else
               ND = 0.5d0*x(2)/UDeps + 0.5d0
            endif
            flag = 1

         case('T')
            ND = 0.5d0
            flag = 1
         end select
      endif 

! SORTIE
      if(tag == 38 .or. tag == 40)then
          select case(var)
          case('U1')
             ND = 0.0d0
             flag = 0
 
          case('U2')
             ND = 0.0d0 
             flag = 1
 
          case('U3')
             ND = 0.0d0
             flag = 1
 
          case('T')
             ND = 0.0d0
             flag = 0
          end select
       endif 

! DESSUS/DESSOUS
      if(tag == 11 .or. tag == 23)then
         select case(var)
         case('U1')
            ND = 0.0d0
            flag = 1

           case('U2')
            ND = 0.0d0 
            flag = 1

           case('U3')
            ND = 0.0d0
            flag = 1

           case('F')
            ND = 0.0d0!1.0d0!0.0d0
            flag = 0
         end select
      endif 

! COTES
      if(tag == 31 .or. tag == 27 .or. tag == 19 .or. tag == 15) then
         select case(var)
         case('U1')
            ND = 0.0d0
            flag = 0

         case('U2')
            ND = 0.0d0 
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 1

         case('T')
            ND = 0.0d0
            flag = 0
         end select
      endif

      return
      end subroutine NodalDirichlet
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectDirichlet(var, tag, x, t, flag, VD)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: var
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision                          :: t
      integer                                   :: flag
      double precision, dimension(3)            :: VD

! INITIALISATION DES FLAGS
      flag = 0
      VD   = 0.0d0
      

      return
      end subroutine VectDirichlet     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NodalInitialSolution(var,x,NIS)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: var
      double precision, dimension(3)            :: x
      double precision                          :: NIS

! VARIABLE(S)
      
! CORPS DE LA FONCTION      
      select case(var)
      case('U1')
!          NIS = 1.0d-6
         if(x(2)>=0.0d0)then 
            NIS = 64.0d0*x(2)*(0.25-x(2))!1.0d-6!exp(x(1)+x(2)+x(3))
         elseif(x(2)<0.0d0)then
            NIS =  -192.0d0*x(2)*(0.25+x(2))
         endif
      case('U2')
         NIS = 1.0d-6

      case('U3')
         NIS = 1.0d-6

      case('T')
         NIS = 1.0d-6

      case('F')
!          NIS = 2.0d0
         if(x(2) > UDeps) then
            NIS =  1.0d0
         elseif(x(2) < -UDeps) then
            NIS = 0.0d0
         else
            NIS = 0.5d0*x(2)/UDeps + 0.5d0
         endif
         
      case default
         NIS = 0.0d0
      end select

      return
      end subroutine NodalInitialSolution
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInitialSolution(var,x,VIS)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: var
      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: VIS

! VARIABLE(S)
      double precision                          :: R
      
! CORPS DE LA FONCTION
      VIS = 0.0d0
      return
      end subroutine VectInitialSolution       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PeriodicCondition(tag, x, xT, flag)
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: xT
      integer                                   :: flag

! NOTES:
! 1) FLAG = 0 => AUCUNE CONDITION PERIODIQUE N'EST IMPOSEE SUR LA 
!                FACE NUMETOTEE TAG
! 2) FLAG = 1 => UNE CONDITION PERIODIQUE EST IMPOSEE SUR LA FACE 
!                NUMETOTEE TAG. 
! 3) x EST UN POINT SUR LA SURFACE NUMETOTEE TAG xT DOIT CONTENIR LE 
!    POINT SUIVANT LE LOI DE PERIODICITE.
!    EX. :
!    SUPPOSONS QU'ON VEUILLE IMPOSER UNE CONDITION DE PERIODICITE AUX 
!    SURFACE 1 ET 2, LES EXTREMITES  D'UN CYLINDRE DE HAUTEUR H ORIENTE 
!    SELON Y. DANS CE CAS, SI X1 = (0,0,0) EST UN POINT SUR 1 ET 
!    X2 = (1 ,H,0) EST UN POINT SUR 2, LA FONCTION DOIT RETOURNEE :
!    POUR x=X1 ET TAG = 1, xT = (0,H,0) ET FLAG =1;
! OU
!    POUR x=X2 ET TAG = 2, xT = (1,0,0) ET FLAG =1.
!    
! ATTENTION!
! LES MAILLAGES DES SURFACES PERIODIQUES DOIVENT CORRESPONDRE 
! EXACTEMENT.

! INITIALISATION DES FLAGS
      flag = 0
      xT = x

!       if(tag == 4)then
!          flag = 1
!          xT(1) = 0.0d0
!       endif
     
      return
      end subroutine PeriodicCondition
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function Debit(tag, t, N, flag)
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision                          :: t
      double precision, dimension(3)            :: N
      integer                                   :: flag

! NOTES:
! 1) LE DEBIT EST UNE CONSTANTE PAR SURFACE QUI NE PEUT DEPENDRE QUE 
!    DU TEMPS. (LA DEPENDANCE EN TEMPS N'EST PAS IMPLEMENTEE.)
! 2) LADITE SURFACE DOIT ETRE PLANE. DE CE FAIT, ON A QUE LA NORMALE 
!    N EST UN VECTEUR CONSTANT.
! 3) ICI LE FLAG PERMET D'IDENTIFIER LE NUMERO DE L'ENTREE ET LA 
!    PRESENCE D'UNE CONDITION.
!    0 => PAS DE DEBIT IMPOSE SUR CETTE SURFACE.
!    I => UN DEBIT EST IMPOSE SUR CETTE SURFACE ET CELLE-CI APPARTIENT
!         A L'ENTREE I. CETTE ASTUCE PERMET DE GERER LES ENTREES FORMEES
!         DE PLUS D'UNE SURFACE. E.G. UN CERCLE FORME DE 4 QUARTS.

! INITIALISATION DES FLAGS
      flag = 0
      Debit = 0.0d0
      N = (/0.0d0, 0.0d0, 0.0d0/)
      
      return
      end function Debit
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function Current(tag, t, N, flag)
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision                          :: t
      double precision, dimension(3)            :: N
      integer                                   :: flag

! NOTES:
! 1) LE COURRANT EST UNE CONSTANTE PAR SURFACE QUI NE PEUT DEPENDRE QUE 
!    DU TEMPS. (LA DEPENDANCE EN TEMPS N'EST PAS IMPLEMENTEE.)
! 2) LADITE SURFACE DOIT ETRE PLANE. DE CE FAIT, ON A QUE LA NORMALE 
!    N EST UN VECTEUR CONSTANT.
! 3) ICI LE FLAG PERMET D'IDENTIFIER LE NUMERO DE L'ENTREE ET LA 
!    PRESENCE D'UNE CONDITION.
!    0 => PAS DE COURRANT IMPOSE SUR CETTE SURFACE.
!    I => UN COURRANT EST IMPOSE SUR CETTE SURFACE ET CELLE-CI APPARTIENT
!         A L'ENTREE I. CETTE ASTUCE PERMET DE GERER LES ENTREES FORMEES
!         DE PLUS D'UNE SURFACE. E.G. UN CERCLE FORME DE 4 QUARTS.

! INITIALISATION DES FLAGS
      flag = 0
      Current = 0.0d0
      N = (/0.0d0, 0.0d0, 0.0d0/)

      return
      end function Current
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function DirectionalCondition 
     &  (
     &  tag, x, t, N, flag
     &  )
      implicit none 
! ARGUMENT(S)
      integer                                   :: tag
      double precision, dimension(3)            :: x
      double precision                          :: t
      double precision, dimension(3)            :: N
      integer                                   :: flag

! INITIALISATION DES FLAGS
      flag = 0
      DirectionalCondition = 0.0d0
      N = (/0.0d0, 0.0d0, 0.0d0/)

! CORPS DE LA FONCTION
!       if(tag == 19 .or. tag == 27) then 
!          DirectionalCondition = 0.0d0
!          N = (/0.0d0, 1.0d0, 0.0d0/)
!          flag = 1
!       endif  

!       if(tag == 15 .or. tag == 23) then 
!          DirectionalCondition = 0.0d0
!          N = (/0.0d0, 0.0d0, 1.0d0/)
!          flag = 1
!       endif 
      
      
      return
      end function DirectionalCondition
!======================================================================!
!                                                                      !
!======================================================================!
      function UsrDefForce(x,t,deg)
      implicit none 
! SORTIE
      double precision, dimension(3)            :: UsrDefForce


! ARGUMENT(S)
      double precision, dimension(3),intent(in) :: x
      double precision, intent(in)              :: t
      integer, intent(out)                      :: deg

! EVALUVATION DU TERME DE FORCE EXTERNE UTILISATEUR
! Si ind == 0, mettre le degre de la fonction dans ind.  Si le degre
! est fractionnaire ou negatif, mettez l'entier positif le plus 
! approprie pour sont integration numerique.

! deg DOIT CONTENIR LE DEGRE DE LA FONCTION DEFINISSANT LA FORCE.
! DANS LE CAS DE DEGRE FRACTIONNAIRE METTRE L'ENTIER POSITIF LE 
! PLUS APPROPRIE.
! 
! SI VOUS ADIMENSIONALISEZ, VEILLER A CE QUE LE COEFFICIENT 
! D'ADIMENSIONALISATION SOIT CORRECT.

      deg = 0

! RETOURNER LE VECTEUR FORCE
      UsrDefForce = (/0.0d0, 0.0d0, 0.0d0/)


      return
      end function UsrDefForce
!======================================================================!
!                                                                      !
!======================================================================!
      function Gravity(t)
      implicit none 
! SORTIE 
      double precision, dimension(3)            :: Gravity

! ARGUMENT(S)
      double precision, intent(in)              :: t

! RETOURNER LE VECTEUR FORCE GRAVITATIONNELLE
      Gravity = (/0.0d0, 0.0d0, 0.0d0/)

      return
      end function Gravity
!======================================================================!
!                                                                      !
!======================================================================!
      function AngularVelocity(t)
      implicit none 
! SORTIE
      double precision, dimension(3)            :: AngularVelocity


! ARGUMENT(S)
      double precision, intent(in)              :: t

! RETOURNER LE VECTEUR FORCE
      AngularVelocity = (/0.0d0, 0.0d0, 0.0d0/)


      return
      end function AngularVelocity
!======================================================================!
!                                                                      !
!======================================================================!
      integer function NbControlPoint()
      implicit none    
! ARGUMENT
 
! ATTENTION : CETTE VALEUR NE SERA CONSIDEE QUE SI VOUS ACTIVEZ LA
! GESTION DES POINTS DE CONTROLES DANS LE FICHIER DATA I.E. L'INTERFACE.
!
! ATTENTION: LE NOMBRE DE POINTS DE CONTROLE DOIT RESTER CONSTANT 
!            TOUT AU LONG D'UNE SIMULATION. I.E. PAS DE VARIATION 
!            EN CHANGEANT DE PAS DE TEMPS. SINON, CA VA FAIRE BOUM!
 
! VARIABLES
      integer                                   :: n
      integer                                   :: m    
      
! INITIALISATION
      n  = 300
      m  = 200
      
! S'IL N'Y A AUCUN POINT DE CONTROLE : RETOURNER 0
      NbControlPoint = 0
      return

! SINON : RETOURNER LE NOMBRE DE POINTS DE CONTROLE
!       NbControlPoint = (n+1)*(m+1)
!       return

      end function NbControlPoint
!======================================================================!
!                                                                      !
!======================================================================!  
      logical function ControlPointUpdate(t, CtrlPtCoord, CtrlPtVel)
      implicit none 
! ARGUMENTS
      double precision, intent(in)                    :: t
      double precision, dimension(:,:), intent(inout) :: CtrlPtCoord
      double precision, dimension(:,:), intent(inout) :: CtrlPtVel
      
! CETTE ROUTINE DOIT REMPLIR LES TABLEAUX CtrlPtCoord ET CtrlPtVel
!
! ATTENTION: LE NOMBRE DE POINTS DE CONTROLE DOIT RESTER CONSTANT 
!            TOUT AU LONG D'UNE SIMULATION. I.E. PAS DE VARIATION 
!            EN CHANGEANT DE PAS DE TEMPS. SINON, CA VA FAIRE BOUM!
!
! LE PREMIER : CtrlPtCoord DOIT CONTENIR LES COORDONNEES DES POINTS DE 
! CONTROLES. LES DIMENSIONS DE CE TABLEAU SONT 3 X NbControlPoint.
!
! LE SECOND : CtrlPtVel DOIT CONTENIR LES CONTRAINTES EN VITESSE AUX POINTS 
! DE CONTROLES. LES DIMENSIONS DE CE TABLEAU SONT 3 X NbControlPoint.
!
!                             IMPORTANT 
! POUR t > 0
! S'IL Y A  MISE-A-JOURS DES POINTS DE CONTROLE, RETOURNER 
! ControlPointsUpdate = .true.
! ET 
! ControlPointsUpdate = .false., SINON.
      
! VARIABLES
      double precision                          :: pi
      double precision                          :: r
      integer                                   :: n
      integer                                   :: m
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k  
      
! INITIALISATION
      pi = 4.0d0*atan(1.0d0)
      n  = 300
      m  = 200
      r  = 0.15d0      
      
! CORPS DE LA FONCTION       
      if(t == 0.0)then
! COORDONNEES DES POINTS D'UN CYLINDRE FICTIF
         k = 0;
         do i = 0, n
            do j = 0,m
               k = k + 1 
               CtrlPtCoord(1:3, k) = 
     &         (/r*cos(2.0d0*pi*i/(1.0d0*(n+1))) + 1.0d0, 
     &         -0.25d0 + (1.0d0-j/(1.0d0*m))*0.5d0,
     &         r*sin(2.0d0*pi*i/(1.0d0*(n+1))) + 0.5d0/)
            enddo 
         enddo 

! CONDITION DE DIRICHLET AUX POINTS DE CONTROLE
         k = 0;
         do i = 0, n
            do j = 0,m
               k = k + 1
               CtrlPtVel(1:3, k) =  (/0.0d0, 0.0d0, 0.0d0/)
!      &     -r*sin(2.0d0*pi*i/(1.0d0*(n+1))), 
!      &      0.0d0,
!      &      r*cos(2.0d0*pi*i/(1.0d0*(n+1)))
            enddo 
         enddo 
         ControlPointUpdate = .true.
      else
         ControlPointUpdate = .false.
      endif 

      return
      end function ControlPointUpdate      
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getnbInflowTag(err)
! ATTENTION : SI DG N'EST PAS ACTIVE, CETTE FONCTION N'EST PAS 
!             CONSIDEREE.
      implicit none
      integer, intent(out)                            :: err

      getnbInflowTag = 1

      end function getnbInflowTag
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getInflowTag(inflowTag, nbInflowTag, err)
      implicit none
      integer, dimension(:), intent(inout)            :: inflowTag
      integer, intent(in)                             :: nbInflowTag
      integer, intent(out)                            :: err

! VARIABLES
! ATTENTION : SI DG N'EST PAS ACTIVE, CETTE FONCTION N'EST PAS 
!             CONSIDEREE.
!
!             LE DERNIER INFLOW TAG EST TOUJOURS A -10 : IL N'EST PAS 
!             CONSIDERE. CA EVITE DE FAIRE LA GESTION ENTRE VECTEUR ET 
!             SCALAIRE
!             
      inflowTag(1) = 3
      inflowTag(2) = -10
 
      end subroutine getInflowTag
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGBoundaryCdn(var, F, tag, flag, x, noeud, t)
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                       :: var
      double precision, dimension(:),intent(inout)       :: F
      integer, intent(in)                                :: tag
      integer, intent(inout)                             :: flag 
      double precision, dimension(:),intent(in)          :: x
!       integer,intent(in)                                 :: face
      integer,intent(in)                                 :: noeud
      double precision,intent(in)                        :: t

! VARIABLE(S)
      double precision,parameter                  :: tol        =1d-8
      double precision                            :: ND        
 
! IMPOSITION CONDITION FRONTIERE
      select case(var)
      case('F')
!     ENTREE
         if(tag==33)then
            if(x(2) > UDeps) then
               ND =  1.0d0
            elseif(x(2) < -UDeps) then
               ND = 0.0d0
            else
               ND = 0.5d0*x(2)/UDeps + 0.5d0
            endif
         endif
!     ENTREE
         if(tag==35)then
            if(x(2) > UDeps) then
               ND =  1.0d0
            elseif(x(2) < -UDeps) then
               ND = 0.0d0
            else
               ND = 0.5d0*x(2)/UDeps + 0.5d0
            endif
         endif    
         
      case('T11')
!   ENTREE
         if(tag==33)then 
            ND = 1.0d0      
         endif
         if(tag==35)then
            ND = 0.0d0
         endif

      case('T12')
!   ENTREE
         if(tag==33)then 
            ND = 1.0d0      
         endif
         if(tag==35)then
            ND = 0.0d0
         endif

      case('T13')
!   ENTREE
         if(tag==33)then 
            ND = 1.0d0      
         endif
         if(tag==35)then
            ND = 0.0d0
         endif

      case('T22')
!   ENTREE
         if(tag==33)then 
            ND = 1.0d0      
         endif
         if(tag==35)then
            ND = 0.0d0
         endif

      case('T23')
!   ENTREE
         if(tag==33)then 
            ND = 1.0d0      
         endif
         if(tag==35)then
            ND = 0.0d0
         endif

      case('T33')
!   ENTREE
         if(tag==33)then 
            ND = 1.0d0      
         endif
         if(tag==35)then
            ND = 0.0d0
         endif         

      case default
         ND = F(noeud)

      end select

      F(noeud) = ND 

      return
      end subroutine DGBoundaryCdn
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PhysicalQuantity(name, material, PQType, PQParam)
      implicit none 
! ARGUMENT
      character(len=*)                          :: name
      integer                                   :: material
      character(len=*)                          :: PQType
      double precision, dimension(:)            :: PQParam
      
! VARIABLES

! CORPS DE LA FONCTION 
      PQParam = 1.0d0
      PQType  = 'CONSTANT'
      
      select case(trim(name))
      case('MU')
         PQParam = 4.0D-7*CST_PI
         PQType  = 'CONSTANT'
!          select case(material)
!          case(1)
!             PQType     = 'CONSTANT'
!             PQParam(1) = 1.0d0
!             
!          case(2)
!             PQType     = 'CONSTANT'
!             PQParam(1) = 1.0d0
!          end select
         
      case('RHO')
         select case(material)
            case(1)
            PQType     = 'CONSTANT'
            PQParam(1) = 1.0d0
            
         case(2)
            PQType     = 'CONSTANT'
            PQParam(1) = 1.7d-7
         end select
      
      case('EPS')
         select case(material)
            case(1)
            PQType     = 'CONSTANT'
            PQParam(1) = 1.0d0
            
         case(2)
            PQType     = 'CONSTANT'
            PQParam(1) = 1.0d0
         end select
         
      end select
      
      
      end subroutine PhysicalQuantity      
!======================================================================!
!                                                                      !
!======================================================================!
      end module UserDefineMod
