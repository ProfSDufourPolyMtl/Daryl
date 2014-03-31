      module UserDefineMod
      use ConstantMod
      implicit none 
!======================================================================!
! LES CONSTANTES                                                       !
!======================================================================!      
      double precision, parameter, private      :: Re    =  1.0d0
      double precision, parameter, private      :: Q     =  0.5d0
      double precision, parameter, private      :: vTop  =  0.0d0     
      double precision, parameter, private      :: UDeps = 1.0d0    
 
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
      double precision, parameter               :: cy = -1.5d0
      double precision, parameter               :: cz =  0.0d0
      double precision                          :: dist

! INITIALISATION DES FLAGS
      flag = 0
      ND = 0.0d0

! CORPS DE LA FONCTION

      dist = dsqrt((x(2)-cy)**2+(x(3)-cz)**2)

! ENTREE
      if( (tag == 14) .or. (tag == 16) .or. (tag == 18) .or.
     &    (tag == 20) .or. (tag == 22) ) then
         select case(var)
         case('U1')
            ND = 0.0d0
            flag = 0

         case('U2')
            ND = 0.0d0
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 0

         case('T')
            ND = 0.0d0
            flag = 0

         case('F')
            if(dist < 0.20) then
               ND =  1.0d0
            elseif(dist > 0.30) then
               ND = 0.0d0
            else
               ND = (dist-0.30d0)/(0.20d0-0.30d0)
            endif
            flag = 1

         end select     
      endif

! SORTIE
      if( (tag == 264) .or. (tag == 286) .or. (tag == 308) .or.
     &    (tag == 330) .or. (tag == 352) )then
          select case(var)
          case('U1')
             ND = 0.0d0
             flag = 0
 
          case('U2')
             ND = 0.0d0 
             flag = 0
 
          case('U3')
             ND = 0.0d0
             flag = 0
 
          case('T')
             ND = 0.0d0
             flag = 0

         case('F')
            ND = 0.0d0
            flag = 0

          end select
       endif

! COTES
      if( (tag ==  35) .or. (tag ==  57) .or. (tag ==  79) .or.
     &    (tag == 101) .or. (tag == 145) .or. (tag == 167) .or.
     &    (tag == 189) .or. (tag == 211) .or. (tag == 255) .or.
     &    (tag == 277) .or. (tag == 299) .or. (tag == 321) ) then
         select case(var)
         case('U1')
            ND = 0.0d0
            flag = 0

         case('U2')
            ND = 0.0d0 
            flag = 0

         case('U3')
            ND = 0.0d0
            flag = 0

         case('T')
            ND = 0.0d0
            flag = 0

         case('F')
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
      double precision, parameter               :: cxy = -1.5d0
      double precision, parameter               :: cz  =  0.0d0
      double precision                          :: dist

! CORPS DE LA FONCTION      

      select case(var)
      case('U1')
         NIS = 0.0d0
         
      case('U2')
         NIS = 0.0D0

      case('U3')
         NIS = 0.0D0

      case('P')
         NIS = 0.0d0

      case('T')
         NIS = 0.0d0

      case('F')
         ! Tube en entrée
         if( x(1) .ge. 0.0d0 ) then
           dist = dsqrt((x(2)-cxy)**2+(x(3)-cz)**2)
           if(dist < 0.20) then
              NIS =  1.0d0
           elseif(dist > 0.30) then
              NIS = 0.0d0
           else
              NIS = (dist-0.30d0)/(0.20d0-0.30d0)
           endif
         endif
         ! Tube en sortie
         if( x(2) .ge. 0.0d0 ) then
           dist = dsqrt((x(1)-cxy)**2+(x(3)-cz)**2)
           if(dist < 0.20) then
              NIS =  1.0d0
           elseif(dist > 0.30) then
              NIS = 0.0d0
           else
              NIS = (dist-0.30d0)/(0.20d0-0.30d0)
           endif
         endif
         ! Quart de tore
         if( (x(1) .lt. 0.0d0) .and. (x(2) .lt. 0.0d0) ) then
            dist = dsqrt( (-cxy - dsqrt(x(1)**2+x(2)**2))**2
     &                  + (x(3)-0.0d0)**2 )
           if(dist < 0.20) then
              NIS =  1.0d0
           elseif(dist > 0.30) then
              NIS = 0.0d0
           else
              NIS = (dist-0.30d0)/(0.20d0-0.30d0)
           endif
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

      if( (tag == 14) .or. (tag == 16) .or.
     &    (tag == 18) .or. (tag == 20) ) then
         N     = (/1.0d0, 0.0d0, 0.0d0/)
         Debit = -0.5d0 
         flag  = 1
      endif

      if( (tag == 22) ) then
         N     = (/1.0d0, 0.0d0, 0.0d0/)
         Debit = -1.0d0 
         flag  = 1
      endif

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

      double precision                        :: theta, phi
      double precision                        :: tx, ty, tz
      double precision                        :: sx, sy, sz
      double precision                        :: nx, ny, nz
      double precision                        :: nnx, nny, nnz
      double precision, parameter             :: rIn  = 0.5d0
      double precision, parameter             :: rOut = 1.5d0
      double precision, parameter             :: PI = 2.0d0*dasin(1.0d0)


! INITIALISATION DES FLAGS
      flag = 0
      DirectionalCondition = 0.0d0
      N = (/0.0d0, 0.0d0, 0.0d0/)

      if( (tag ==  35) .or. (tag ==  57) .or. (tag ==  79) .or.
     &    (tag == 101) ) then
         nx = 0.0d0
         ny = x(2) + rOut
         nz = x(3)
         N = (/nx,ny,nz/)/DSQRT(nx*nx+ny*ny+nz*nz)
         DirectionalCondition = 0.0d0
         flag = 1
         !if ( dabs(x(1)) < 1.0d-8 ) then
         !if ( x(1) > 4.999d0 ) then
         !WRITE(*,'(F9.4,A,F9.4,A,F9.4,A,F9.4,A,F9.4,A,F9.4,A)')
     &   !x(1),',',x(2),',',x(3),',',N(1),',',N(2),',',N(3),';'
         !end if
      endif

      if( (tag == 255) .or. (tag == 277) .or. (tag == 299) .or.
     &    (tag == 321) ) then
         nx = x(1) + rOut
         ny = 0.0d0
         nz = x(3)
         N = (/nx,ny,nz/)/DSQRT(nx*nx+ny*ny+nz*nz)
         DirectionalCondition = 0.0d0
         flag = 1
         !if ( dabs(x(2)) < 1.0d-8 ) then
         !if ( x(2) > 4.999d0 ) then
         !WRITE(*,'(F9.4,A,F9.4,A,F9.4,A,F9.4,A,F9.4,A,F9.4,A)')
     &   !x(1),',',x(2),',',x(3),',',N(1),',',N(2),',',N(3),';'
         !end if
      endif

      if( (tag == 145) .or. (tag == 167) .or. (tag == 189) .or.
     &    (tag == 211) ) then

         if ( dabs(x(1)) > 1.0d-8 ) then
            phi = datan(x(2)/x(1)) + PI
         else
            phi = 3.0d0*pi/2.0d0
         end if

         if( tag == 211 ) then
           theta = dasin(x(3)/rIn)
         else if( tag == 145 ) then
           theta = PI - dasin(x(3)/rIn)
         else if( tag == 167 ) then
           theta = PI - dasin(x(3)/rIn)
         else if( tag == 189 ) then
           theta = 2.0d0*PI + dasin(x(3)/rIn)
         end if

         tx = -1.0d0*dsin(phi)
         ty =        dcos(phi)
         tz =  0.0d0

         sx = dcos(phi)*(-1.0d0*dsin(theta))
         sy = dsin(phi)*(-1.0d0*dsin(theta))
         sz = dcos(theta)

         nx = ty*sz - tz*sy
         ny = tz*sx - tx*sz
         nz = tx*sy - ty*sx

         nnx = nx/dsqrt(nx*nx+ny*ny+nz*nz)
         nny = ny/dsqrt(nx*nx+ny*ny+nz*nz)
         nnz = nz/dsqrt(nx*nx+ny*ny+nz*nz)

         N = (/nnx,nny,nnz/)
         DirectionalCondition = 0.0d0
         flag = 1

         !if ( dabs(x(2)) < 1.0d-8 ) then
         !if ( dabs(x(1)) < 1.0d-8 ) then
         !WRITE(*,'(F9.4,A,F9.4,A,F9.4,A,F9.4,A,F9.4,A,F9.4,A,F9.4,A)')
     &   !x(1),',',x(2),',',x(3),',',N(1),',',N(2),',',N(3),',',theta,';'
         !end if
      endif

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

      ControlPointUpdate = .false.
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
      inflowTag(1) = 6
      inflowTag(2) = -10
 
      end subroutine getInflowTag
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGBoundaryCdn(var, F, tag, x, noeud, t)
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                       :: var
      double precision, dimension(:),intent(inout)       :: F
      integer, intent(in)                                :: tag
      double precision, dimension(:),intent(in)          :: x
      integer,intent(in)                                 :: noeud
      double precision,intent(in)                        :: t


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
      
      return      
      end subroutine PhysicalQuantity      
!======================================================================!
!                                                                      !
!======================================================================!
      end module UserDefineMod
