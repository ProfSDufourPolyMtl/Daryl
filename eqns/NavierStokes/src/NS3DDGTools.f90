      module NS3DDGToolsMod
      use ErrorMod
      use ElementMod
      use MeshMod
      use QuadratureMod
      use NodalInterpolationMod
      use VectorialInterpolationMod
      use BlasAddonsMod
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: NS3DDGWorkspace
      private
      double precision, dimension(:,:),pointer        :: Mat    =>NULL()
      double precision, dimension(:),pointer          :: RHS    =>NULL()
      double precision, dimension(:),pointer          :: dSOL   =>NULL()
      double precision, dimension(:),pointer          :: W1     =>NULL()
      double precision, dimension(:),pointer          :: W2     =>NULL()
      double precision, dimension(:),pointer          :: W3     =>NULL() 
      double precision, dimension(:),pointer          :: W4     =>NULL()
      double precision, dimension(:,:),pointer        :: M      =>NULL()
      double precision, dimension(:,:),pointer        :: M1     =>NULL()
      integer, dimension(:,:),pointer                 :: MI     =>NULL()
      double precision, dimension(:,:,:),pointer      :: T      =>NULL()
      integer, dimension(:),pointer                   :: W5     =>NULL()
      logical, dimension(:),pointer		      :: Lo     =>NULL()
      double precision, dimension(:),pointer          :: L      =>NULL()
      double precision, dimension(:),pointer          :: R      =>NULL()
      
      logical  :: INITIALIZED = .false.
      end type NS3DDGWorkspace
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                :: DGAssemblySetUp
      private                                :: DGAssembly
      private                                :: DGSolveMat
      private				     :: parameterSL
      private				     :: minmod
      private				     :: slopeLimiter
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NS3DDGInitialize(DGW, err)
      implicit none 
! ARGUMENT
      type(NS3DDGWorkspace), intent(inout)      :: DGW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(DGW%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage(err,'NS3DDGInitialize')
         return
      endif
      
! CORPS DE LA FONCTION 
      allocate(DGW%Mat(MAXELVAR,MAXELVAR), stat = err)
      if(err==0) allocate(DGW%RHS(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%dSOL(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%W1(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%W2(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%W3(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%W4(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%W5(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%M(MAXNBELDOF,MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%M1(MAXELVAR,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%MI(MAXELVAR,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%T(MAXELVAR,MAXQUAD,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%Lo(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%L(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%R(MAXELVAR), stat=err)

      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'NS3DDGInitialize')
         return
      endif

      DGW%INITIALIZED = .true.
      err = OK()
      return 
      end subroutine NS3DDGInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NS3DDGFinalize(DGW, err)
      implicit none 
! ARGUMENT
      type(NS3DDGWorkspace), intent(inout)      :: DGW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(.not. DGW%INITIALIZED)then 
         err = OK()
         return
      endif
      
! CORPS DE LA FONCTION 
      deallocate(DGW%Mat)
      deallocate(DGW%RHS)
      deallocate(DGW%dSOL)
      deallocate(DGW%W1)
      deallocate(DGW%W2)
      deallocate(DGW%W3)
      deallocate(DGW%W4)
      deallocate(DGW%W5)
      deallocate(DGW%M)
      deallocate(DGW%M1)
      deallocate(DGW%MI)
      deallocate(DGW%T)
      deallocate(DGW%Lo)
      deallocate(DGW%L)
      deallocate(DGW%R)

      DGW%INITIALIZED = .false.
      err = OK()
      return 
      end subroutine NS3DDGFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGSolver
     &           (
     &           DGW, ED, MD, e, elNumbr, elNbEdge, elEdgeGraph,     
     &           elNbFace, elNbFaceVert, elNbVert, elFaceGraph, TagFace,        
     &           elVert, elVertInd, Neighbor, DW, DV, nbQuad3D,     
     &           weight3D, Jac3D, nbQuad2D, weight2D, Quad2D, W, PhiW3D,      
     &           GradPhiW, V, Vk3D, GradVk3D, WNI2D, VNI2D, SOLTemp,   
     &           SOL, unsteady, time, dt, dWdt, isTrSL, ResNRM2,  
     &           dSOLNRM2, dSOLNRMINF, err, Quad3D
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!  	     W LA VARIABLE D'INTERET (EX. POUR L EQUATION DE TRANSPORT
!            V = U ET W = F.
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)            :: DGW
      type(ElementData), intent(in)		      :: ED 
      type(MeshData), intent(in)		      :: MD
      integer, intent(in)			      :: e
      integer, dimension(:), intent(in)               :: elNumbr 
      integer, intent(in)			      :: elNbEdge
      integer, dimension(:,:), intent(in)	      :: elEdgeGraph
      integer, intent(in)			      :: elNbFace
      integer, intent(in)                             :: elNbFaceVert
      integer, intent(in)			      :: elNbVert
      integer, dimension(:,:), intent(in)             :: elFaceGraph
      integer, dimension(:,:), intent(in)	      :: TagFace
      double precision, dimension(:,:), intent(in)    :: elVert
      integer, dimension(:), intent(in)		      :: elVertInd
      integer, dimension(:,:,:), intent(in)	      :: Neighbor
      integer, intent(in)			      :: DW
      integer, intent(in)			      :: DV
      integer, intent(in)			      :: nbQuad3D
      double precision, dimension(:), intent(in)      :: weight3D
      double precision, intent(in)		      :: Jac3D
      integer, intent(in)			      :: nbQuad2D
      double precision, dimension(:), intent(in)      :: weight2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(inout)   :: W
      double precision, dimension(:,:), intent(in)    :: PhiW3D
      double precision, dimension(:,:,:), intent(in)  :: GradPhiW
      double precision, dimension(:), intent(in)      :: V
      double precision, dimension(:,:), intent(in)    :: Vk3D
      double precision, dimension(:,:,:), intent(in)  :: GradVk3D
      type(NodalInterp), intent(inout)		      :: WNI2D
      type(NodalInterp), intent(inout)		      :: VNI2D
      double precision, dimension(:), intent(in)      :: SOLTemp
      double precision, dimension(:), intent(inout)   :: SOL
      logical, intent(in)			      :: unsteady
      double precision, intent(in)		      :: time
      double precision, intent(in)		      :: dt
      double precision, dimension(:), intent(in)      :: dWdt
      logical, intent(in)			      :: isTrSL
      double precision, intent(inout)                 :: ResNRM2
      double precision, intent(inout) 		      :: dSOLNRM2
      double precision, intent(inout)		      :: dSOLNRMINF
      integer, intent(inout)			      :: err
      double precision, dimension(:,:), intent(in)    :: Quad3D
      
!     VARIABLE(S)
      integer				  	:: i 
      double precision, parameter		:: tol = 1.0d-8
      double precision			 	:: dux   = 0.0d0
      double precision				:: duy   = 0.0d0
      double precision				:: duz   = 0.0d0
      double precision				:: du    = 0.0d0
      
!     FONCTIONS
      double precision				:: DNRM2
      external 					:: DNRM2
      logical                                   :: ISNAN

!       call testRT(DGW,DW, nbQuad2D,weight2D,Quad2D,elFaceGraph
!      &             ,Quad3D, elVert, err)
!       stop
      DGW%W1(1) = 0.0d0
      do i = 1, DV
	if(abs(V(i))>DGW%W1(1))      DGW%W1(1) = abs(V(i))
	if(abs(V(i+DV))>DGW%W1(1))   DGW%W1(1) = abs(V(i+DV))
	if(abs(V(i+2*DV))>DGW%W1(1)) DGW%W1(1) = abs(V(i+2*DV))
      enddo
       
      write(IOS_STDOUT, '(a)') 'Element'
      write(IOS_STDOUT, '(i0)') e

!     SI LA PLUS GRANDE VALEUR DU CHAMP DE VITESSE EST PLUS GRADE QUE
!     LA TOLERANCE, ON RESOUS DG
      if(DGW%W1(1) > tol)then
	call DGAssemblySetUp
     &           (
     &           DGW, MD, e, elNbFace, elNbFaceVert, elNbVert,  
     &           elFaceGraph, TagFace, elVert, Neighbor, DW, W, V, 
     &           WNI2D, VNI2D, nbQuad2D, weight2D, Quad2D, SOLTemp, SOL,
     &           time, err
     &           )
      
!       write(IOS_STDOUT, '(a)') 'Assembly set up done'

	call DGAssembly
     &           (
     &           DGW, DW, elNbFace, nbQuad3D, weight3D, Jac3D, nbQuad2D,
     &           weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D, W,  
     &           unsteady, dt, dWdt, err
     &           )
        
!         write(IOS_STDOUT, '(a)') 'Assembly done'
!         call WriteElMat(DGW%Mat, DW,'el') 
!         write(IOS_STDOUT,'(a)') 'RHS'
! 	do i=1,DW
! 	  write(IOS_STDOUT,'(E23.16)') DGW%RHS(i)
! 	enddo
	call DGSolveMat(DGW, DW, DW, tol,err)
	
	if(ISNAN(DGW%dSOL(1)) .or. ISNAN(DGW%dSOL(2)) .or. 
     &     ISNAN(DGW%dSOL(3)) .or. ISNAN(DGW%dSOL(4)) )then
	  write(IOS_STDOUT,'(a)') 'dSOL'
	  do i=1,DW
	    write(IOS_STDOUT,'(E23.16)') DGW%dSOL(i)
	  enddo
	  stop 
	endif

! 	write(IOS_STDOUT, '(a)') 'Solving done '
	
	DGW%W1(1:DW) = W(1:DW) + DGW%dSOL(1:DW)
! 	write(IOS_STDOUT,'(a)') 'dSOL'
! 	do i=1,DW
! 	  write(IOS_STDOUT,'(E23.16)') DGW%dSOL(i)
! 	enddo
! 	APPLICATION DU SLOPE LIMITER
	if(isTrSL)then
	  call slopeLimiter(DGW, DW, elEdgeGraph, ElnbEdge, err)
	  DGW%dSOL(1:DW) = W(1:DW) - DGW%W1(1:DW)

	else	  
! 	  CALCUL DE LA NORME DU RESIDU
	  ResNRM2 = 
     &            sqrt(ResNRM2**2.0d0+DNRM2(DW,DGW%RHS(1:DW),1)**2.0d0)  
	endif
!       ACTUALISE LA SOLUTION W
	W(1:DW) = DGW%W1(1:DW)
	
!     	CALCUL DES NORMES
	dSOLNRM2 = 
     &           sqrt(dSOLNRM2**2.0d0+DNRM2(DW,DGW%dSOL(1:DW),1)**2.0d0)
	DGW%W2(1)    = DNRMINF(DW, DGW%dSOL(1:DW))
	if(DGW%W2(1)>dSOLNRMINF) dSOLNRMINF = DGW%W2(1)
	
! 	write(IOS_STDOUT, '(a)') 'Compute norms done '
	if(maxval(W(1:DW))>10.0d0)then
	 write(912,*) e
	 endif
	  write(911,*) 'Element',e
	  write(911,*) e
	  dux = 0.0d0
	  duy = 0.0d0
	  duz = 0.0d0
	  du = 0.0d0
	  do i = 1, nbQuad3D
	    dux  = dux + abs(GradVk3D(1,1,i))
	    duy  = duy + abs(GradVk3D(2,2,i))
	    duz  = duz + abs(GradVk3D(3,3,i))
	  enddo
	    dux = dux/nbQuad3D
	    duy = duy/nbQuad3D
	    duz = duz/nbQuad3D
	    
	    du  = dux+duy+duz
	    write(911,*) dux
	    write(911,*) duy
	    write(911,*) duz
	    write(911,*) du
	  dux = 0.0d0
	  duy = 0.0d0
	  duz = 0.0d0
	  du = 0.0d0
	    do i = 1, nbQuad3D
	    dux  = dux + (GradVk3D(1,1,i))*weight3D(i)*Jac3D
	    duy  = duy + (GradVk3D(2,2,i))*weight3D(i)*Jac3D
	    duz  = duz + (GradVk3D(3,3,i))*weight3D(i)*Jac3D
	  enddo
	    du = dux + duy + duz
	    
	    write(911,*) dux
	    write(911,*) duy
	    write(911,*) duz
	    write(911,*) du
! 	  stop
	  
! 	endif
	
!       ON L'INSERE DANS SOL
	call putElVarCoef(ED,'F', elNumbr, SOL, W(1:DW), err)
!            write(IOS_STDOUT, '(a)') 'DG done'

      endif
      
      return
      end subroutine DGSolver
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblySetUp
     &           (
     &           DGW, MD, e, elNbFace, elNbFaceVert, elNbVert,  
     &           elFaceGraph, TagFace, elVert, Neighbor, D, W, V, WNI2D, 
     &           VNI2D, nbQuad2D, weight2D, Quad2D, SolTemp, SOL, time, 
     &           err
     &           )
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)            :: DGW
      type(MeshData), intent(in)		      :: MD
      integer, intent(in)			      :: e
      integer, intent(in)			      :: elNbFace
      integer, intent(in)                             :: elNbFaceVert
      integer, intent(in)			      :: elNbVert
      integer, dimension(:,:), intent(in)             :: elFaceGraph
      integer, dimension(:,:), intent(in)	      :: TagFace
      double precision, dimension(:,:), intent(in)    :: elVert
      integer, dimension(:,:,:), intent(in)	      :: Neighbor
      integer, intent(in)			      :: D
      double precision, dimension(:), intent(in)      :: W
      double precision, dimension(:), intent(in)      :: V
      type(NodalInterp), intent(inout)		      :: WNI2D
      type(NodalInterp), intent(inout)		      :: VNI2D
      integer, intent(in)			      :: nbQuad2D
      double precision, dimension(:), intent(in)      :: weight2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(in)      :: SOLTemp
      double precision, dimension(:), intent(in)      :: SOL
      double precision, intent(in)		      :: time
      integer, intent(inout)			      :: err
      
!     VARIABLE(S)
      integer, dimension(4), parameter	       :: NodExclu = (/4,3,1,2/)
      integer				       :: i
      integer				       :: j
      integer			               :: k
      integer				       :: p
      integer				       :: eA
      integer				       :: ind
      double precision, dimension(:,:),pointer :: PhiW2Di
      integer				       :: a
      
!     ON CHERCHE LES VALEURS DE W DES ELEMENTS PARTAGEANT UNE FACE 
!     CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT
!     indWCorrespondant => MI(1:D,1:elNbFace)
      call getMeshFluxTable
     &           (
     &           DGW%W5, MD, e, elNbFace, elNbVert,  
     &           DGW%MI(1:D,1:elNbFace), err
     &           )
	  
      do i = 1, elNbFace
!     INITIALISATION
	DGW%W5(1:elNbFaceVert) = elFaceGraph(:,i)
	call DZEROS(D, DGW%M1(1:D,i))
	call DZEROS(D, DGW%W3(1:3)) ! debug
	do j = 1, elNbFaceVert
	  p = DGW%W5(j)
! 	ON ATTRIBUE LES VALEURS DE F INITIALEMENT SUR LA FACE
!       ( Wmoins => M1(1:D,elNbFaceVert) )
	  DGW%M1(p,i) = W(p)
! 	ON CHERCHE LES COORDONNEES DES SOMMETS DE LA FACE
	  DGW%M(1:3,j) = elVert(1:3,p)!DGW%W5(j)) ! A VOIR
	enddo
	
! 	TRANSFERT DES POINTS DE GAUSS DU TRIANGLE 2D SUR LA FACE DU
! 	TETRAEDRE ( QUAD2D3D => T(1:3,1:nbQuad2D,MAXELVAR) ) 
	call coord2DCoord3D
     &	     (
     &       Quad2D, nbQuad2D, DGW%M(1:3,1:elNbFaceVert), elVert, 
     &       DGW%T(1:3,1:nbQuad2D,MAXELVAR), err
     &       )
! 	COORDONNEES DU BARYCENTRE
	DGW%W2(1:3) = DGW%M(1:3,1) + DGW%M(1:3,2) + DGW%M(1:3,3)
	DGW%W2(1:3) = DGW%W2(1:3)/3.0d0
	
! 	EVALUATION DU CHAMP SUR LES POINTS DE GAUSS DE LA FACE
! 	ATTENTION: ON CONSIDERE LE CHAMP CONTINU
	call evalNI(VNI2D, DGW%T(1:3,1:nbQuad2D,MAXELVAR), nbQuad2D,err)
	call VectInterpNI(VNI2D, V, DGW%T(1:3,1:nbQuad2D,i), err)
	
!	MOYENNE INTEGRALE DE U 
	call DZEROS(4, DGW%W3(1:4))
	do k = 1, nbQuad2D
	  DGW%W3(1) = DGW%W3(1) + DGW%T(1,k,i)*weight2D(k)
	  DGW%W3(2) = DGW%W3(2) + DGW%T(2,k,i)*weight2D(k)
	  DGW%W3(3) = DGW%W3(3) + DGW%T(3,k,i)*weight2D(k)
	  DGW%W3(4) = DGW%W3(4) + weight2D(k)
	enddo
	DGW%W3(1:3) = DGW%W3(1:3)/DGW%W3(4)
	
!       CALCUL DU JACOBIEN ET DE LA NORMALE DE LA FACE
!       JACOBIEN => W4     ET   NORMALE => M(4:6,i)
	DGW%W4(i)   = AreaJacobian
     &                (
     &                DGW%M(1:3,1:elNbFaceVert),DGW%M(4:6,i)
     &                )

	call DirectionNormal
     &       (
     &       DGW%M(4:6,i),DGW%W2(1:3),elVert(1:3,NodExclu(i))
     &       )

!       VERIFICATION DU INFLOW
!	(PRODUIT SCALAIRE DU CHAMP ET DE LA NORMALE
	DGW%Lo(i) = .false.
	if(
     &    DGW%W3(1)*DGW%M(4,i)+
     &    DGW%W3(2)*DGW%M(5,i)+
     &    DGW%W3(3)*DGW%M(6,i) < 0.0d0
     &    )then	  
	  DGW%Lo(i) = .true.
! 	EVALUATION DE W SUR LES POINTS DE GAUSS DE LA FACE
!       ATTENTION: W EST DISCONTINU
	  call evalNI(WNI2D,DGW%T(1:3,1:nbQuad2D,MAXELVAR),nbQuad2D,err)
	  call getNI(WNI2D, PhiW2Di, err)
! 	PhiW2D => T(4:4+D,1:nbQuad2D,i)
	  do j = 1, nbQuad2D
	    do a = 1, D
	      DGW%T(4+a-1,j,i) = PhiW2Di(a,j)
	    enddo
	  enddo 
	 
! 	CHERCHE L'ELEMENT QUI PARTAGE CETTE FACE AVEC L'ELEMENT COURANT
	  eA = Neighbor(e,i,1)
	  if(eA == 0)then 
! 	ON IMPOSE LE FLUX. SI CE N'EST PAS UN INFLOW, IL NE SERA PAS 
!       CONSIDERE A L'ASSEMBLAGE
	    do j = 1, elNbFaceVert
	      p = DGW%W5(j)
	      call DGBoundaryCdn
     &             (
     &             DGW%M1(1:D,i), TagFace(e,i), elVert(1:3,p), p, time
     &             )
	    enddo
	  else
! 	CHERCHE LES NOEUDS CORRESPONDANTS SUR L'ELEMENT ANALOGUE
	    do j = 1, elNbFaceVert
	      p = DGW%W5(j)
	      ind = DGW%MI(p,i)!DGW%MI(j,i)
! 	      DGW%M1(p,i) = SOLTemp(ind)
	      DGW%M1(p,i) = SOL(ind)
	    enddo
	  endif
	endif
      enddo

      return
      end subroutine DGAssemblySetUp
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssembly
     &           (
     &           DGW, D, elNbFace, nbQuad3D, weight3D, Jac3D, nbQuad2D,
     &           weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D, W, 
     &           unsteady, dt, dWdt, err
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!  	     W LA VARIABLE D'INTERET (EX. POUR L EQUATION DE TRANSPORT
!            V = U ET W = F.
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)			        :: D
      integer, intent(in)				:: elNbFace
      integer, intent(in)				:: nbQuad3D
      double precision, dimension(:), intent(in)	:: weight3D
      double precision, intent(in)			:: Jac3D
      integer, intent(in)				:: nbQuad2D
      double precision, dimension(:), intent(in)	:: weight2D
      double precision, dimension(:,:), intent(in)	:: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      double precision, dimension(:,:,:), intent(in)	:: GradPhiW
      double precision, dimension(:,:), intent(in)	:: PhiW3D
      double precision, dimension(:), intent(in)	:: W
      logical, intent(in)				:: unsteady
      double precision, intent(in)			:: dt
      double precision, dimension(:), intent(in)	:: dWdt
      integer, intent(inout)				:: err
!     VARIABLE(S)
      integer					        :: n
      integer						:: k
      integer						:: i
      double precision					:: invdt
      
      double precision, dimension(4,4)			:: testmat
      double precision, dimension(4,4)			:: testmass
      
!     MISE A ZERO DU RHS ET DE LA MATRICE 
      call DZEROS(D, DGW%RHS(1:D))
	
      do n = 1, D
	call DZEROS(D, DGW%Mat(1:D,n))
	call DZEROS(D, testmat(1:D,n))
	call DZEROS(D, testmass(1:D,n))
      enddo
      
      if(unsteady) invdt = 1.0d0/dt
      do n = 1, D
      
	call DZEROS(D, DGW%W1(1:D))
	call DZEROS(D, DGW%W2(1:D))

	do k = 1, nbQuad3D
! 	INTEGRATION DE (U*GRAD)Phi_i*Phi_j
	  DGW%W1(1:D) = 
     &    DGW%W1(1:D) +
     &    (
     &     Vk3D(1,k)*GradPhiW(n,1,k) +
     &     Vk3D(2,k)*GradPhiW(n,2,k) +
     &     Vk3D(3,k)*GradPhiW(n,3,k)
     &    )*weight3D(k)*PhiW3D(1:D,k)
! 	  DGW%W1(1:D) = 
!      &    DGW%W1(1:D) +
!      &    (
!      &     Vk3D(1,k)*GradPhiW(n,1,k) +
!      &     Vk3D(2,k)*GradPhiW(n,2,k) 
!      &    )*weight3D(k)*PhiW3D(1:D,k)
     
     
!       INTEGRATION DE (GRAD*U)Phi_i*Phi_j
! 	  DGW%W1(1:D) = 
!      &    DGW%W1(1:D) +
!      &    (
!      &    GradVk3D(1,1,k) +
!      &    GradVk3D(2,2,k) +
!      &    GradVk3D(3,3,k) 
!      &    )*weight3D(k)*PhiW3D(n,k)*PhiW3D(1:D,k)

	  if(unsteady)then
	    DGW%W2(1:D) =
     &      DGW%W2(1:D) +
     &      PhiW3D(n,k)*weight3D(k)*PhiW3D(1:D,k)
	  endif
	 
	 enddo

	 DGW%W1(1:D)         = DGW%W1(1:D)*abs(Jac3D)
     	 
     	 DGW%Mat(1:D, n)   = DGW%Mat(1:D,n) + DGW%W1(1:D)
     	 testmass(1:D,n)   = testmass(1:D,n) + DGW%W1(1:D)
     	 DGW%RHS(1:D)      = DGW%RHS(1:D) - DGW%W1(1:D)*W(n)
     	 
     	 if(unsteady)then
	   DGW%W2(1:D) 	     = DGW%W2(1:D)*abs(Jac3D)*invdt
	   DGW%Mat(1:D, n)   = DGW%Mat(1:D, n) + DGW%W2(1:D)
	   DGW%RHS(1:D)      = DGW%RHS(1:D) - DGW%W2(1:D)*dWdt(n)
	 endif
	 
	 do i = 1, elNbFace
	 
	   call DZEROS(D, DGW%W1(1:D))
	   
	   if(DGW%Lo(i))then
	     do k = 1, nbQuad2D
! 	INTEGRATION DE -(U*n)Phi_i*Phi_j
	       DGW%W1(1:D) = 
     &         DGW%W1(1:D) -
     & 	       (
     &         DGW%T(1,k,i)*DGW%M(4,i) +
     &         DGW%T(2,k,i)*DGW%M(5,i) +
     &         DGW%T(3,k,i)*DGW%M(6,i)
     &         )*weight2D(k)*DGW%T(4+n-1,k,i)*DGW%T(4:4+D-1,k,i)  
! 	       DGW%W1(1:D) = 
!      &         DGW%W1(1:D) -
!      & 	       (
!      &         DGW%T(1,k,i)*DGW%M(4,i) +
!      &         DGW%T(2,k,i)*DGW%M(5,i)
!      &         )*weight2D(k)*DGW%T(4+n-1,k,i)*DGW%T(4:4+D-1,k,i)
	     enddo
	       
	     DGW%W1(1:D)     = DGW%W1(1:D)*abs(DGW%W4(i)) !abs(Jac2D(i))
              
	     DGW%Mat(1:D, n) = DGW%Mat(1:D, n) + DGW%W1(1:D)
	     testmat(1:D,n)   = testmat(1:D,n) + DGW%W1(1:D)
	     
	     DGW%RHS(1:D)    = 
     &       DGW%RHS(1:D) 
     &       - DGW%W1(1:D)*W(n) 
     &       + DGW%W1(1:D)*DGW%M1(n,i)
	   endif
	  
	 enddo
	 
      enddo
      
      call WriteElMat(testmass, D,'mass') 
      call WriteElMat(testmat, D,'face') 

      err = OK()
      return
      end subroutine DGAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGSolveMat(DGW, D,n,tol,err)
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)                               :: D
      integer,intent(in)                                :: n
      double precision,intent(in)                       :: tol
      integer,intent(inout)                             :: err

!     VARIABLE(S) 
      integer                                           :: i 
      
! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE DROITE EST PLUS 
! PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
      do i = 1, D
	if(abs(DGW%RHS(i)) < epsilon(1.0d0)) DGW%RHS(i) = 0.0d0
      enddo
      
! 1) RESCALING DE LA MATRICE
      call RESCALEMAT(D, DGW%Mat(1:D,1:D), DGW%L(1:D), DGW%R(1:D), err)

! 2) Application sur elRHS => inv(D1_hat)*elRHS
      do i = 1, D
        DGW%RHS(i) = DGW%RHS(i)/DGW%L(i)
      enddo

! 3) Resolution locale
      call DLUFACTORIZE(D, DGW%Mat(1:D,1:D), err)
      call DLUITERREF
     &     (
     &     D,DGW%W1(1:D),DGW%W2(1:D),DGW%Mat(1:D,1:D),DGW%dSOL(1:D),
     &     DGW%RHS(1:D), n, tol, err
     &     )

! 4) Recuperation de la solution
      do i = 1, D
        DGW%dSOL(i) = DGW%dSOL(i)/DGW%R(i)
      enddo
      
      err = OK()
      return
      end subroutine DGSolveMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine parameterSL(maxW,minW,alpha)
      implicit none 
!     ARGUMENT(S)
      double precision, intent(inout)                   :: maxW
      double precision, intent(inout)                   :: minW
      double precision, intent(inout)                   :: alpha

      maxW = 1.0d0
      minW = 0.0d0
      alpha = 1.0d0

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
      subroutine slopeLimiter(DGW, D, elEdgeGraph, elnbEdge, err)
! ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)            :: DGW
      integer, intent(in)			      :: D
      integer,dimension(:,:),intent(in)               :: elEdgeGraph
      integer,intent(in)                              :: elnbEdge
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
      double precision, parameter                     :: tol = 1.0e-12
      double precision, parameter                     :: tol1 = 1.0e-14
      integer, parameter                              :: iterMax = 10
      integer                                         :: iter = 0


! INITIALISATION
        call DZEROS(D, DGW%W2(1:D))
        call parameterSL(upperBound,lowerBound,alpha)
        iter = 0
!                   if(maxval(T%F)>upperBound .or. minval(T%F)<lowerBound)
!                   do while(maxval(T%F-upperBound)<tol .or. 
!       BIEN REFLECHIR AU IF : c' est adapter pour min = 0 et max = 1
        if((maxval(DGW%W1)-upperBound)>tol .or. 
     &                  (lowerBound - minval(DGW%W1(1:D)))>tol)then
          do while(iter<itermax)
            DGW%W2(1:D) = DGW%W1(1:D)
            do j = 1, elNbEdge
              um1 = DGW%W1(elEdgeGraph(1,j))
              um2 = DGW%W1(elEdgeGraph(2,j))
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
                DGW%W1(elEdgeGraph(1,j)) = um1
                DGW%W1(elEdgeGraph(2,j)) = um2
              endif
            enddo
            iter = iter + 1
            if(maxval(abs(DGW%W1(1:D)-DGW%W2(1:D)))<tol1)then
              iter = iterMax
            endif
          enddo
        endif
      
      err = OK()
      return
      
      end subroutine slopeLimiter
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine testRT(DGW,D,nbQuad2D,weight2D,Quad2D,elFaceGraph, 
     %                  Quad3D, elVert, indVert, ED, err)
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)			        :: D
      integer, intent(in)		                :: nbQuad2D
      double precision, dimension(:), intent(in)        :: weight2D
      double precision, dimension(:,:), intent(in)      :: Quad2D
      integer, dimension(:,:), intent(in)               :: elFaceGraph
      double precision, dimension(:,:), intent(in)      :: Quad3D
      double precision, dimension(:,:), intent(in)      :: elVert
      integer, dimension(:), intent(in)			:: indVert
      type(ElementData), pointer, intent(inout)         :: ED
      integer, intent(inout)                            :: err
      
! VARIABLES
!  INTERPOLANT VECTORIEL
      type(VectInterp)                            :: HVI      
      integer                                     :: nbPsiH     = 0

      double precision, dimension(:,:,:), pointer :: PsiH       =>NULL()
      double precision, dimension(:,:,:), pointer :: BkPsiH     =>NULL()

      double precision,dimension(:,:,:,:),pointer :: GradPsiH   =>NULL()
      double precision,dimension(:,:,:,:),pointer :: BkGradPsiH =>NULL()
      
      integer, dimension(4), parameter	       :: NodExclu = (/4,3,1,2/)
      double precision, dimension(3,4)		  :: elFaceNormal
      double precision, dimension(3,4)		  :: elCoord
      double precision, dimension(3,3)		  :: Bk
      double precision				  :: jac
      integer					  :: elNbFaceVert
      integer					  :: k
      integer				          :: p
      integer					  :: i
      integer					  :: j
      integer				          :: m
      integer					  :: n
      double precision				  :: psi1
      double precision				  :: psi2
      double precision			          :: psi3
      double precision				  :: psi4
      double precision, dimension(4)		  :: FaceVect
      integer					  :: elNbFace
      
 ! INITIALISATION 
      call newVI(HVI, Quad3D, nbQuad2D, 'RAVTHOM1', err)
!       call newVI(HVI, Quad3D, 2, 'RAVTHOM1', err)
      elNbFace = 4
      elNbFaceVert = 3
      FaceVect = FaceVectSign(ED,indVert,elFaceGraph,elNbFace)

!       elFaceNormal(:,1) = (/0.0d0,-1.0d0,0.0d0/)
!       elFaceNormal(:,2) = (/-1.0d0,0.0d0,0.0d0/)
!       elFaceNormal(:,3) = (/1.0d0,1.0d0,1.0d0/)
!       elFaceNormal(:,4) = (/0.0d0,0.0d0,-1.0d0/)
      elFaceNormal(:,1) = (/0.0d0,0.0d0,-1.0d0/)
      elFaceNormal(:,2) = (/0.0d0,-1.0d0,0.0d0/)
      elFaceNormal(:,3) = (/1.0d0,1.0d0,1.0d0/)
      elFaceNormal(:,4) = (/-1.0d0,0.0d0,0.0d0/)
      elFaceNormal(:,3) = elFaceNormal(:,3)/sqrt(3.0d0)
      
!       elCoord      = 0.0d0
!       elCoord(1,2) = 1.0d0
!       elCoord(2,3) = 1.0d0
!       elCoord(3,4) = 1.0d0

!       elCoord(1,1) = -1.0d0
!       elCoord(2,1) = -2.0d0
!       elCoord(3,1) = -3.0d0
!       elCoord(1,2) = -3.0d0
!       elCoord(2,2) = 6.0d0
!       elCoord(3,2) = 3.5d0
!       elCoord(1,3) = 2.0d0
!       elCoord(2,3) = 3.0d0
!       elCoord(3,3) = 4.0d0
!       elCoord(1,4) = -4.5d0
!       elCoord(2,4) = 1.0d0
!       elCoord(3,4) = 10.0d0
	elCoord = elVert
	write(IOS_STDOUT,'(a)') 'elvert'
      write(IOS_STDOUT,'(E23.16,1x,E23.16,1x,E23.16)') 
     &       elVert(1,1), elVert(2,1), elVert(3,1)
      write(IOS_STDOUT,'(E23.16,1x,E23.16,1x,E23.16)') 
     &       elVert(1,2), elVert(2,2), elVert(3,2)
      write(IOS_STDOUT,'(E23.16,1x,E23.16,1x,E23.16)') 
     &       elVert(1,3), elVert(2,3), elVert(3,3)
      write(IOS_STDOUT,'(E23.16,1x,E23.16,1x,E23.16)') 
     &       elVert(1,4), elVert(2,4), elVert(3,4)
      write(IOS_STDOUT,'(a)') 'ind'
      write(IOS_STDOUT,'(i0,1x,i0,1x,i0,1x,i0)') indVert(1),indVert(2),
     &         indVert(3),indVert(4)
      do i = 1, 4
!     INITIALISATION
	write(IOS_STDOUT,'(a)') 'Face Vect'
	write(IOS_STDOUT,'(E23.16)') FaceVect(i)

	DGW%W5(1:elNbFaceVert) = elFaceGraph(:,i)
	call DZEROS(D, DGW%M1(1:D,i))
	call DZEROS(D, DGW%W3(1:3)) ! debug
	write(IOS_STDOUT,'(i0)') i
	do j = 1, elNbFaceVert
	  p = DGW%W5(j)
! 	ON CHERCHE LES COORDONNEES DES SOMMETS DE LA FACE
	  DGW%M(1:3,j) = elCoord(1:3,p)!DGW%W5(j)) ! A VOIR 
	  write(IOS_STDOUT,'(E23.16,1x,E23.16,1x,E23.16)') 
     &   DGW%M(1,j), DGW%M(2,j), DGW%M(3,j) 
	enddo
	 
! 	TRANSFERT DES POINTS DE GAUSS DU TRIANGLE 2D SUR LA FACE DU
! 	TETRAEDRE ( QUAD2D3D => T(1:3,1:nbQuad2D,MAXELVAR) ) 
	call coord2DCoord3D
     &	     (
     &       Quad2D, nbQuad2D, DGW%M(1:3,1:elNbFaceVert), elCoord, 
     &       DGW%T(1:3,1:nbQuad2D,MAXELVAR), err
     &       )	
        
!         COORDONNEES DU BARYCENTRE
	DGW%W2(1:3) = DGW%M(1:3,1) + DGW%M(1:3,2) + DGW%M(1:3,3)
	DGW%W2(1:3) = DGW%W2(1:3)/3.0d0
	
       DGW%W4(i)   = AreaJacobian
     &                (
     &                DGW%M(1:3,1:elNbFaceVert),DGW%M(4:6,i)
     &                )
        write(IOS_STDOUT,'(a)') 'jac2d'
	write(IOS_STDOUT,'(E23.16)') 
     &   DGW%W4(i) 
	call DirectionNormal
     &       (
     &       DGW%M(4:6,i),DGW%W2(1:3),elCoord(1:3,NodExclu(i))
     &       )
  
     
!       DGW%T(1:3,1,MAXELVAR) = DGW%W2(1:3)
      call evalVI(HVI, DGW%T(1:3,1:nbQuad2D,MAXELVAR), nbQuad2D, err)
!       call evalVI(HVI, DGW%T(1:3,1:2,MAXELVAR), nbQuad2D, err)

      call getVI(HVI, PsiH, err)
      call BkMat(elCoord, Bk, jac, err)
      call evalBkVI(HVI, Bk, FaceVect, err)
      call getBkVI(HVI, BkPsiH, err)
      call evalVIGrad(HVI, DGW%T(1:3,1:nbQuad2D,MAXELVAR),nbQuad2D, err)
      call evalBkVIGrad(HVI, Bk, FaceVect, err)
      call getBkVIGrad(HVI, BkGradPsiH, err)
      
      call getVIGrad(HVI, GradPsiH, err)
!       do m = 1, 3
! 	do n = 1, 3
! 	  write(911,*) GradPsiH(1,n,m,1)
! 	  write(912,*) GradPsiH(2,n,m,1)
! 	  write(913,*) GradPsiH(3,n,m,1)
! 	  write(914,*) GradPsiH(4,n,m,1)
! 	enddo
!       enddo
      do m = 1, 3
	do n = 1, 3
	  write(921,*) BkGradPsiH(1,n,m,5)
	  write(922,*) BkGradPsiH(2,n,m,5)
	  write(923,*) BkGradPsiH(3,n,m,5)
	  write(924,*) BkGradPsiH(4,n,m,5)
	enddo
      enddo
!         stop
      ! Face 1
      psi1 = 0.0d0
      psi2 = 0.0d0
      psi3 = 0.0d0
      psi4 = 0.0d0
      do k = 1, nbQuad2D
	psi1 = psi1 + (BkPsiH(1,1,k)*DGW%M(4,i) +  
     &              BkPsiH(1,2,k)*DGW%M(5,i) +
     &         BkPsiH(1,3,k)*DGW%M(6,i))*weight2D(k)*abs(DGW%W4(i))
	psi2 = psi2 + (BkPsiH(2,1,k)*DGW%M(4,i) +  
     &              BkPsiH(2,2,k)*DGW%M(5,i) +
     &         BkPsiH(2,3,k)*DGW%M(6,i))*weight2D(k)*abs(DGW%W4(i))
	psi3 = psi3 + (BkPsiH(3,1,k)*DGW%M(4,i) +  
     &              BkPsiH(3,2,k)*DGW%M(5,i) +
     &         BkPsiH(3,3,k)*DGW%M(6,i))*weight2D(k)*abs(DGW%W4(i))
	psi4 = psi4 + (BkPsiH(4,1,k)*DGW%M(4,i) +  
     &              BkPsiH(4,2,k)*DGW%M(5,i) +
     &       BkPsiH(4,3,k)*DGW%M(6,i))*weight2D(k)*abs(DGW%W4(i))

      enddo
!       do k = 1, nbQuad2D
! 	psi1 = psi1 + (PsiH(1,1,k)*DGW%M(4,i) +  
!      &              PsiH(1,2,k)*DGW%M(5,i) +
!      &         PsiH(1,3,k)*DGW%M(6,i))*weight2D(k)*abs(DGW%W4(i))
! 	psi2 = psi2 + (PsiH(2,1,k)*DGW%M(4,i) +  
!      &              PsiH(2,2,k)*DGW%M(5,i) +
!      &         PsiH(2,3,k)*DGW%M(6,i))*weight2D(k)*abs(DGW%W4(i))
! 	psi3 = psi3 + (PsiH(3,1,k)*DGW%M(4,i) +  
!      &              PsiH(3,2,k)*DGW%M(5,i) +
!      &         PsiH(3,3,k)*DGW%M(6,i))*weight2D(k)*abs(DGW%W4(i))
! 	psi4 = psi4 + (PsiH(4,1,k)*DGW%M(4,i) +  
!      &              PsiH(4,2,k)*DGW%M(5,i) +
!      &       PsiH(4,3,k)*DGW%M(6,i))*weight2D(k)*abs(DGW%W4(i))
! ! 	psi1 = psi1 + (PsiH(1,1,k) +  
! !      &              PsiH(1,2,k) +
! !      &         PsiH(1,3,k))*weight2D(k)*abs(DGW%W4(i))
! ! 	psi2 = psi2 + (PsiH(2,1,k) +  
! !      &              PsiH(2,2,k) +
! !      &         PsiH(2,3,k))*weight2D(k)*abs(DGW%W4(i))
! ! 	psi3 = psi3 + (PsiH(3,1,k) +  
! !      &              PsiH(3,2,k) +
! !      &         PsiH(3,3,k))*weight2D(k)*abs(DGW%W4(i))
! ! 	psi4 = psi4 + (PsiH(4,1,k) +  
! !      &              PsiH(4,2,k) +
! !      &       PsiH(4,3,k))*weight2D(k)*abs(DGW%W4(i))
!       enddo
      write(IOS_STDOUT,'(a)') 'jac 3D'
      write(IOS_STDOUT,'(E23.16)') jac
      write(IOS_STDOUT,'(a)') 'Psi1 - Psi2 - Psi3 - Psi4'
      write(IOS_STDOUT,'(E23.16,1x,E23.16,1x,E23.16,1x,E23.16)') 
     &  psi1, psi2, psi3, psi4 
      enddo
      call delVI(HVI,err)
      return
      end subroutine testRT
!======================================================================!
!                                                                      !
!======================================================================!
      end module NS3DDGToolsMod