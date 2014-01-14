      module NS3DDGToolsMod
      use BlasAddonsMod
      use ElementMod     
      use ErrorMod
      use MeshMod
      use NodalInterpolationMod
      use QuadratureMod
      use ServiceFunctionMod
      use VectorialInterpolationMod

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
      double precision, dimension(:,:,:,:), pointer   :: M2     =>NULL()
      double precision, dimension(:,:), pointer       :: MC     =>NULL()
      integer, dimension(:,:),pointer                 :: MI     =>NULL()
      double precision, dimension(:,:,:),pointer      :: T      =>NULL()
      integer, dimension(:),pointer                   :: W5     =>NULL()
      logical, dimension(:),pointer		                :: Lo     =>NULL()
      double precision, dimension(:),pointer          :: L      =>NULL()
      double precision, dimension(:),pointer          :: R      =>NULL()
      
      logical  :: INITIALIZED = .false.
      end type NS3DDGWorkspace
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                             :: DGAssemblySetUpTransport
      private                             :: DGAssemblySetUpViscoelastic
      private                             :: DGAssemblyTransport
      private                             :: DGAssemblyViscoelastic
      private                             :: DGSolveMat
      private				                      :: parameterSL
      private				                      :: minmod
      private				                      :: slopeLimiter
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
      if(err==0) allocate(DGW%M2(3,3,MAXELVAR,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%MC(3,MAXELVAR), stat=err)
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
      deallocate(DGW%M2)
      deallocate(DGW%MC)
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
      subroutine DGSolverTransport
     &           (
     &           DGW, ED, MD, e, elNumbr, elNbEdge, elEdgeGraph,     
     &           elNbFace, elNbFaceVert, elNbVert, elFaceGraph, TagFace,        
     &           elVert, elVertInd, Neighbor, DW, DV, nbQuad3D,     
     &           weight3D, Jac3D, nbQuad2D, weight2D, Quad2D, W, PhiW3D,      
     &           GradPhiW, V, Vk3D, GradVk3D, WNI2D, VNI2D, SOLTemp,   
     &           SOL, unsteady, time, dt, dWdt, isTrSL, ResNRM2,  
     &           dSOLNRM2, dSOLNRMINF, SOLNRM2, DGindElCheck, DGElCheck, 
     &           DGElRenum, err, Quad3D
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!  	     W LA VARIABLE D'INTERET (POUR L EQUATION DE TRANSPORT
!        V = U ET W = F). CE SOLVER CONSIDERE UN SCALAIRE COMME INCONNU.
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)            :: DGW
      type(ElementData), intent(in)		                :: ED 
      type(MeshData), intent(in)		                  :: MD
      integer, intent(in)			                        :: e
      integer, dimension(:), intent(in)               :: elNumbr 
      integer, intent(in)			                        :: elNbEdge
      integer, dimension(:,:), intent(in)	            :: elEdgeGraph
      integer, intent(in)			                        :: elNbFace
      integer, intent(in)                             :: elNbFaceVert
      integer, intent(in)			                        :: elNbVert
      integer, dimension(:,:), intent(in)             :: elFaceGraph
      integer, dimension(:,:), intent(in)	            :: TagFace
      double precision, dimension(:,:), intent(in)    :: elVert
      integer, dimension(:), intent(in)		            :: elVertInd
      integer, dimension(:,:,:), intent(in)	          :: Neighbor
      integer, intent(in)			                        :: DW
      integer, intent(in)			                        :: DV
      integer, intent(in)			                        :: nbQuad3D
      double precision, dimension(:), intent(in)      :: weight3D
      double precision, intent(in)		                :: Jac3D
      integer, intent(in)			                        :: nbQuad2D
      double precision, dimension(:), intent(in)      :: weight2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(inout)   :: W
      double precision, dimension(:,:), intent(in)    :: PhiW3D
      double precision, dimension(:,:,:), intent(in)  :: GradPhiW
      double precision, dimension(:), intent(in)      :: V
      double precision, dimension(:,:), intent(in)    :: Vk3D
      double precision, dimension(:,:,:), intent(in)  :: GradVk3D
      type(NodalInterp), intent(inout)		            :: WNI2D
      type(NodalInterp), intent(inout)		            :: VNI2D
      double precision, dimension(:), intent(in)      :: SOLTemp
      double precision, dimension(:), intent(inout)   :: SOL
      logical, intent(in)			                        :: unsteady
      double precision, intent(in)		                :: time
      double precision, intent(in)		                :: dt
      double precision, dimension(:), intent(in)      :: dWdt
      logical, intent(in)			                        :: isTrSL
      double precision, intent(inout)                 :: ResNRM2
      double precision, intent(inout) 		            :: dSOLNRM2
      double precision, intent(inout)		              :: dSOLNRMINF
      double precision, intent(inout)                 :: SOLNRM2
      integer, dimension(:), intent(inout)            :: DGindElCheck
      logical, dimension(:), intent(inout)            :: DGElCheck
      integer, dimension(:), intent(inout)            :: DGElRenum
      integer, intent(inout)			                    :: err
      double precision, dimension(:,:), intent(in)    :: Quad3D
      
!     VARIABLE(S)
      integer				  	                              :: i 
      double precision, parameter		                  :: tol = 1.0d-8
 
!     FONCTIONS
      double precision				                        :: DNRM2
      external 					                              :: DNRM2
      logical                                         :: ISNAN

      DGW%W1(1) = 0.0d0
      do i = 1, DV
	      if(abs(V(i))>DGW%W1(1))      DGW%W1(1) = abs(V(i))
	      if(abs(V(i+DV))>DGW%W1(1))   DGW%W1(1) = abs(V(i+DV))
	      if(abs(V(i+2*DV))>DGW%W1(1)) DGW%W1(1) = abs(V(i+2*DV))
      enddo

!     SI LA PLUS GRANDE VALEUR DU CHAMP DE VITESSE EST PLUS GRANDE QUE
!     LA TOLERANCE, ON RESOUS DG
      if(DGW%W1(1) > tol)then
	      call DGAssemblySetUpTransport
     &       (
     &        DGW, MD, e, elNbFace, elNbFaceVert, elNbVert, elNbEdge,  
     &        elFaceGraph, TagFace, elVert, Neighbor, DW,  
     &        DV, W, V, WNI2D, VNI2D, nbQuad2D, weight2D, Quad2D, 
     &        SOLTemp, SOL, time, DGindElCheck, DGElCheck, DGElRenum, 
     &        err
     &       )


	      call DGAssemblyTransport
     &       (
     &        DGW, DW, elNbFace, nbQuad3D, weight3D, Jac3D, nbQuad2D,
     &        weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D, W,  
     &        unsteady, dt, dWdt, err
     &       )

	      call DGSolveMat(DGW, DW, DW, tol,err)

	      if(ISNAN(DGW%dSOL(1)) .or. ISNAN(DGW%dSOL(2)) .or. 
     &    ISNAN(DGW%dSOL(3)) .or. ISNAN(DGW%dSOL(4)) )then
	        write(IOS_STDOUT,'(a)') 'dSOL'
         	do i=1,DW
         	  write(IOS_STDOUT,'(E23.16)') DGW%dSOL(i)
         	enddo
         	stop 
        endif

	      DGW%W1(1:DW) = W(1:DW) + DGW%dSOL(1:DW)

! 	APPLICATION DU SLOPE LIMITER
        if(isTrSL)then
          call slopeLimiter(DGW, DW, elEdgeGraph, ElnbEdge, err)
          DGW%dSOL(1:DW) = W(1:DW) - DGW%W1(1:DW)

        else	  
! 	CALCUL DE LA NORME DU RESIDU
          ResNRM2 = 
     &           sqrt(ResNRM2**2.0d0+DNRM2(DW,DGW%RHS(1:DW),1)**2.0d0)  

        endif
!   ACTUALISE LA SOLUTION W
	      W(1:DW) = DGW%W1(1:DW)
	
!   CALCUL DES NORMES
	      dSOLNRM2 = 
     &          sqrt(dSOLNRM2**2.0d0+DNRM2(DW,DGW%dSOL(1:DW),1)**2.0d0) ! ATTENTION POUR AVOIR LE MEME P
        SOLNRM2 = 
     &          sqrt(SOLNRM2**2.0d0+DNRM2(DW,DGW%W1(1:DW),1)**2.0d0)
	      DGW%W2(1)    = DNRMINF(DW, DGW%dSOL(1:DW))
	      if(DGW%W2(1)>dSOLNRMINF) dSOLNRMINF = DGW%W2(1)
	
!   ON L'INSERE DANS SOL
	      call putElVarCoef(ED,'F', elNumbr, SOL, W(1:DW), err)

      endif
      return
      end subroutine DGSolverTransport
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGSolverViscoelastic
     &           (
     &           DGW, ED, MD, e, elNumbr, elNbEdge, elEdgeGraph,     
     &           elNbFace, elNbFaceVert, elNbVert, elFaceGraph, TagFace,        
     &           elVert, elVertInd, Neighbor, DW, DV, nbQuad3D,     
     &           weight3D, Jac3D, nbQuad2D, weight2D, Quad2D, W, PhiW3D,      
     &           GradPhiW, V, Vk3D, GradVk3D, WNI2D, VNI2D, SOLTemp,   
     &           SOL, unsteady, time, dt, dWdt, isTrSL, ResNRM2,  
     &           dSOLNRM2, dSOLNRMINF, SOLNRM2, DGindElCheck, DGElCheck, 
     &           DGElRenum, err, Quad3D
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!        W LA VARIABLE D'INTERET (POUR LES EQUATIONS VISCOELASTIQUES
!        V = U ET W = T_ij. CE SOLVEUR CONSIDERE UN TENSEUR SYMETRIQUE
!        COMME INCONNU.
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      type(ElementData), intent(in)                     :: ED 
      type(MeshData), intent(in)                        :: MD
      integer, intent(in)                               :: e
      integer, dimension(:), intent(in)                 :: elNumbr 
      integer, intent(in)                               :: elNbEdge
      integer, dimension(:,:), intent(in)               :: elEdgeGraph
      integer, intent(in)                               :: elNbFace
      integer, intent(in)                               :: elNbFaceVert
      integer, intent(in)                               :: elNbVert
      integer, dimension(:,:), intent(in)               :: elFaceGraph
      integer, dimension(:,:), intent(in)               :: TagFace
      double precision, dimension(:,:), intent(in)      :: elVert
      integer, dimension(:), intent(in)                 :: elVertInd
      integer, dimension(:,:,:), intent(in)             :: Neighbor
      integer, intent(in)                               :: DW
      integer, intent(in)                               :: DV
      integer, intent(in)                               :: nbQuad3D
      double precision, dimension(:), intent(in)        :: weight3D
      double precision, intent(in)                      :: Jac3D
      integer, intent(in)                               :: nbQuad2D
      double precision, dimension(:), intent(in)        :: weight2D
      double precision, dimension(:,:), intent(in)      :: Quad2D
      double precision, dimension(:,:,:), intent(inout) :: W
      double precision, dimension(:,:), intent(in)      :: PhiW3D
      double precision, dimension(:,:,:,:), intent(in)  :: GradPhiW
      double precision, dimension(:), intent(in)        :: V
      double precision, dimension(:,:), intent(in)      :: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      type(NodalInterp), intent(inout)                  :: WNI2D
      type(NodalInterp), intent(inout)                  :: VNI2D
      double precision, dimension(:), intent(in)        :: SOLTemp
      double precision, dimension(:), intent(inout)     :: SOL
      logical, intent(in)                               :: unsteady
      double precision, intent(in)                      :: time
      double precision, intent(in)                      :: dt
      double precision, dimension(:,:,:), intent(in)    :: dWdt
      logical, intent(in)                               :: isTrSL
      double precision, intent(inout)                   :: ResNRM2
      double precision, intent(inout)                   :: dSOLNRM2
      double precision, intent(inout)                   :: dSOLNRMINF
      double precision, intent(inout)                   :: SOLNRM2
      integer, dimension(:), intent(inout)              :: DGindElCheck
      logical, dimension(:), intent(inout)              :: DGElCheck
      integer, dimension(:), intent(inout)              :: DGElRenum
      integer, intent(inout)                            :: err
      double precision, dimension(:,:), intent(in)      :: Quad3D
      
!     VARIABLE(S)
      integer                                         :: i 
      integer                                         :: j
      integer                                         :: k
      double precision, parameter                     :: tol = 1.0d-8

!     FONCTIONS
      double precision                                :: DNRM2
      external                                        :: DNRM2
      logical                                         :: ISNAN

      DGW%W1(1) = 0.0d0
      do i = 1, DV
        if(abs(V(i))>DGW%W1(1))      DGW%W1(1) = abs(V(i))
        if(abs(V(i+DV))>DGW%W1(1))   DGW%W1(1) = abs(V(i+DV))
        if(abs(V(i+2*DV))>DGW%W1(1)) DGW%W1(1) = abs(V(i+2*DV))
      enddo

!     SI LA PLUS GRANDE VALEUR DU CHAMP DE VITESSE EST PLUS GRANDE QUE
!     LA TOLERANCE, ON RESOUS DG
      if(DGW%W1(1) > tol)then
!     ON RESOUS LES COMPOSANTES TRIANGULAIRES SUPERIEURES DU TENSEUR 
!     SYMETRIQUE
            call DGAssemblySetUpViscoelastic
     &           (
     &           DGW, MD, e, elNbFace, elNbFaceVert, elNbVert, elNbEdge,  
     &           elFaceGraph, TagFace, elVert, Neighbor, DW, DV, 
     &           W, V, WNI2D, VNI2D, nbQuad2D, weight2D, Quad2D, 
     &           SOLTemp, SOL, time, DGindElCheck, DGElCheck, DGElRenum, 
     &           err
     &           )


            call DGAssemblyViscoelastic
     &           (
     &           DGW, DW, i, j, elNbFace, nbQuad3D, weight3D, Jac3D, 
     &           nbQuad2D, weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D,   
     &           W, unsteady, dt, dWdt, err
     &           )

!             call DGSolveMat(DGW, DW, DW, tol,err)

!             if(ISNAN(DGW%dSOL(1)) .or. ISNAN(DGW%dSOL(2)) .or. 
!      &      ISNAN(DGW%dSOL(3)) .or. ISNAN(DGW%dSOL(4)) )then
!               write(IOS_STDOUT,'(a)') 'dSOL'
!               do k=1,DW
!                 write(IOS_STDOUT,'(E23.16)') DGW%dSOL(k)
!               enddo
!               stop 
!             endif

!             DGW%W1(1:DW) = W(1:DW) + DGW%dSOL(1:DW)

! !     CALCUL DE LA NORME DU RESIDU
!             ResNRM2 = 
!      &            sqrt(ResNRM2**2.0d0+DNRM2(DW,DGW%RHS(1:DW),1)**2.0d0)  

! !       ACTUALISE LA SOLUTION W
!             W(1:DW) = DGW%W1(1:DW)
  
! !       CALCUL DES NORMES
!             dSOLNRM2 = 
!      &           sqrt(dSOLNRM2**2.0d0+DNRM2(DW,DGW%dSOL(1:DW),1)**2.0d0) ! ATTENTION POUR AVOIR LE MEME P
!             SOLNRM2 = 
!      &           sqrt(SOLNRM2**2.0d0+DNRM2(DW,DGW%W1(1:DW),1)**2.0d0)
!             DGW%W2(1)    = DNRMINF(DW, DGW%dSOL(1:DW))
!             if(DGW%W2(1)>dSOLNRMINF) dSOLNRMINF = DGW%W2(1)
  
! !       ON L'INSERE DANS SOL
!             call putElVarCoef(ED,'F', elNumbr, SOL, W(1:DW), err)

      endif
      return
      end subroutine DGSolverViscoelastic
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblySetUpTransport
     &           (
     &           DGW, MD, e, elNbFace, elNbFaceVert, elNbVert, elNbEdge,
     &           elFaceGraph, TagFace, elVert, Neighbor, DW,
     &           DV, W, V, WNI2D, VNI2D, nbQuad2D, weight2D, Quad2D, 
     &           SolTemp, SOL, time, DGindElCheck, DGElCheck, DGElRenum, 
     &           err
     &           )
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)            :: DGW
      type(MeshData), intent(in)		                  :: MD
      integer, intent(in)			                        :: e
      integer, intent(in)			                        :: elNbFace
      integer, intent(in)                             :: elNbFaceVert
      integer, intent(in)			                        :: elNbVert
      integer, intent(in)                             :: elNbEdge
      integer, dimension(:,:), intent(in)             :: elFaceGraph
      integer, dimension(:,:), intent(in)	            :: TagFace
      double precision, dimension(:,:), intent(in)    :: elVert
      integer, dimension(:,:,:), intent(in)	          :: Neighbor
      integer, intent(in)			                        :: DW
      integer, intent(in)                             :: DV
      double precision, dimension(:), intent(in)      :: W
      double precision, dimension(:), intent(in)      :: V
      type(NodalInterp), intent(inout)		            :: WNI2D
      type(NodalInterp), intent(inout)		            :: VNI2D
      integer, intent(in)			                        :: nbQuad2D
      double precision, dimension(:), intent(in)      :: weight2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(in)      :: SOLTemp
      double precision, dimension(:), intent(in)      :: SOL
      double precision, intent(in)		                :: time
      integer, dimension(:), intent(inout)            :: DGindElCheck
      logical, dimension(:), intent(inout)            :: DGElCheck
      integer, dimension(:), intent(inout)            :: DGElRenum
      integer, intent(inout)			                    :: err
      
!     VARIABLE(S)
      integer, dimension(4), parameter	       :: NodExclu = (/4,3,1,2/)
      integer, dimension(6,4)                  :: FaceNod 
      integer				                           :: i
      integer				                           :: j
      integer			                             :: k
      integer				                           :: p
      integer				                           :: eA
      integer				                           :: ind
      double precision, dimension(:,:),pointer :: PhiW2Di
      integer                                  :: nbFaceNod
      character(len=5)                         :: var
      integer				                           :: a

!     CHOIX DE LA VARIABLE SCALAIRE
      var = 'F'
      
!     ON CONSTRUIT LA TABLE DE CORRESPONDANCE ENTRE LES FACES ET NOEUDS
      FaceNod(1:6,1) = (/1,2,3,5,6,7/)
      FaceNod(1:6,2) = (/1,2,4,5,8,9/)
      FaceNod(1:6,3) = (/2,3,4,6,9,10/)
      FaceNod(1:6,4) = (/1,3,4,8,7,10/)

!     ON TROUVE LES COORDONNEES DES NOEUDS DISCONTINUS AU SENS DE DG 
!     DANS L'ELEMENT
      do i = 1, DW
        call DZEROS(DW, DGW%MC(1:3,i))
      enddo

      if(DW==4)then
        nbFaceNod = 3
        DGW%MC(1:3,1:DW) = elVert(1:3,1:4)
      endif
      if(DW==10)then
        nbFaceNod = 6
        DGW%MC(1:3,1:elNbVert) = elVert(1:3,1:4)
        call getMeshElEdgeNodeCoord
     &       (
     &       MD, e, DGW%MC(1:3,elNbVert+1:elNbVert+elNbEdge+1), err
     &       )
      endif

!     ON CHERCHE LES VALEURS DE W DES ELEMENTS PARTAGEANT UNE FACE 
!     CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT
!     indWCorrespondant => MI(1:D,1:elNbFace)
      call getMeshFluxTable
     &           (
     &           DGW%W5, MD, var, e, elNbFace, DW,  
     &           DGW%MI(1:DW,1:elNbFace), err
     &           )

      do i = 1, elNbFace
!     INITIALISATION
        DGW%W5(1:nbFaceNod) = FaceNod(:,i)
	      call DZEROS(DW, DGW%M1(1:DW,i))
	      call DZEROS(DW, DGW%W3(1:3)) 
	      do j = 1, nbFaceNod 

	        p = DGW%W5(j)
! 	ON ATTRIBUE LES VALEURS DE F INITIALEMENT SUR LA FACE
!       ( Wmoins => M1(1:D,elNbFace) )
	        DGW%M1(p,i) = W(p)
! 	ON CHERCHE LES COORDONNEES DES SOMMETS DE LA FACE
	        DGW%M(1:3,j) = DGW%MC(1:3,p)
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
        call DZEROS(3, DGW%W3(1:3))

! MOYENNE USUELLE
        do k = 1, nbFaceNod 
          DGW%W3(1) = DGW%W3(1) + V(FaceNod(k,i))
          DGW%W3(2) = DGW%W3(2) + V(DV+FaceNod(k,i))
          DGW%W3(3) = DGW%W3(3) + V(2*DV+FaceNod(k,i))
        enddo
        DGW%W3(1:3) = DGW%W3(1:3)/nbFaceNod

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
      	    do a = 1, DW
      	      DGW%T(4+a-1,j,i) = PhiW2Di(a,j)
      	    enddo
      	  enddo 

! 	CHERCHE L'ELEMENT QUI PARTAGE CETTE FACE AVEC L'ELEMENT COURANT
      	  eA = Neighbor(e,i,1)
      	  if(eA == 0)then 
! 	ON IMPOSE LE FLUX. SI CE N'EST PAS UN INFLOW, IL NE SERA PAS 
!   CONSIDERE A L'ASSEMBLAGE

	          do j = 1, nbFaceNod 
	            p = DGW%W5(j)
              call DGBoundaryCdn
     &             (
     &             var, DGW%M1(1:DW,i), TagFace(e,i), DGW%MC(1:3,p), p, 
     &             time
     &             )
	          enddo
!           b =i 
	        else
! 	CHERCHE LES NOEUDS CORRESPONDANTS SUR L'ELEMENT ANALOGUE
      	    do j = 1, nbFaceNod 
      	      p = DGW%W5(j)
      	      ind = DGW%MI(p,i)
       	      DGW%M1(p,i) = SOL(ind)
      	    enddo
	        endif
	      endif
      enddo
!   ON MARQUE LE OUTFLOW
      do i = 1, elNbFace
        write(920,*) DGW%Lo(i)
        if(.not. DGW%Lo(i))then
          eA = Neighbor(e,i,1)
          if(eA /= 0)then
            call DGElRenumFill
     &           (
     &           MD, eA, DGindElCheck, DGElCheck, DGElRenum, err
     &           )
          endif
        endif
      enddo
      return
      end subroutine DGAssemblySetUpTransport
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblySetUpViscoelastic
     &           (
     &           DGW, MD, e, elNbFace, elNbFaceVert, elNbVert, elNbEdge,
     &           elFaceGraph, TagFace, elVert, Neighbor, DW,
     &           DV, W, V, WNI2D, VNI2D, nbQuad2D, weight2D, Quad2D, 
     &           SolTemp, SOL, time, DGindElCheck, DGElCheck, DGElRenum, 
     &           err
     &           )
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)            :: DGW
      type(MeshData), intent(in)                      :: MD
      integer, intent(in)                             :: e
      integer, intent(in)                             :: elNbFace
      integer, intent(in)                             :: elNbFaceVert
      integer, intent(in)                             :: elNbVert
      integer, intent(in)                             :: elNbEdge
      integer, dimension(:,:), intent(in)             :: elFaceGraph
      integer, dimension(:,:), intent(in)             :: TagFace
      double precision, dimension(:,:), intent(in)    :: elVert
      integer, dimension(:,:,:), intent(in)           :: Neighbor
      integer, intent(in)                             :: DW
      integer, intent(in)                             :: DV
      double precision, dimension(:,:,:), intent(in)  :: W
      double precision, dimension(:), intent(in)      :: V
      type(NodalInterp), intent(inout)                :: WNI2D
      type(NodalInterp), intent(inout)                :: VNI2D
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: weight2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(in)      :: SOLTemp
      double precision, dimension(:), intent(in)      :: SOL
      double precision, intent(in)                    :: time
      integer, dimension(:), intent(inout)            :: DGindElCheck
      logical, dimension(:), intent(inout)            :: DGElCheck
      integer, dimension(:), intent(inout)            :: DGElRenum
      integer, intent(inout)                          :: err
      
!     VARIABLE(S)
      integer, dimension(4), parameter         :: NodExclu = (/4,3,1,2/)
      integer, dimension(6,4)                  :: FaceNod 
      integer                                  :: i
      integer                                  :: j
      integer                                  :: k
      integer                                  :: l
      integer                                  :: m
      integer                                  :: p
      integer                                  :: eA
      integer                                  :: ind
      double precision, dimension(:,:),pointer :: PhiW2Di
      integer                                  :: nbFaceNod
      character(len=5)                         :: var
      integer                                  :: a
      
!     ON CONSTRUIT LA TABLE DE CORRESPONDANCE ENTRE LES FACES ET NOEUDS
      FaceNod(1:6,1) = (/1,2,3,5,6,7/)
      FaceNod(1:6,2) = (/1,2,4,5,8,9/)
      FaceNod(1:6,3) = (/2,3,4,6,9,10/)
      FaceNod(1:6,4) = (/1,3,4,8,7,10/)

!     ON TROUVE LES COORDONNEES DES NOEUDS DISCONTINUS AU SENS DE DG 
!     DANS L'ELEMENT
      do i = 1, DW
        call DZEROS(DW, DGW%MC(1:3,i))
      enddo

      if(DW==4)then
        nbFaceNod = 3
        DGW%MC(1:3,1:DW) = elVert(1:3,1:4)
      endif

      if(DW==10)then
        nbFaceNod = 6
        DGW%MC(1:3,1:elNbVert) = elVert(1:3,1:4)
        call getMeshElEdgeNodeCoord
     &       (
     &       MD, e, DGW%MC(1:3,elNbVert+1:elNbVert+elNbEdge+1), err
     &       )
      endif

      do i = 1, elNbFace
!     INITIALISATION
        DGW%W5(1:nbFaceNod) = FaceNod(:,i)
        call DZEROS(DW, DGW%W3(1:3)) 
! ON PARCOURT TOUTES LES COMPOSANTES DU TENSEUR
        do l = 1, 3
          do m = l, 3
            call DZEROS(DW, DGW%M2(l,m,1:DW,i))
          enddo
        enddo
        do j = 1, nbFaceNod 
          p = DGW%W5(j)
!   ON ATTRIBUE LES VALEURS DE T_ij INITIALEMENT SUR LA FACE
!       ( Wmoins => M1(1:D,elNbFace) )
          DGW%M2(1:3,1:3,p,i) = W(1:3,1:3,p)
!   ON CHERCHE LES COORDONNEES DES SOMMETS DE LA FACE
          DGW%M(1:3,j) = DGW%MC(1:3,p)
        enddo
       

!   TRANSFERT DES POINTS DE GAUSS DU TRIANGLE 2D SUR LA FACE DU
!   TETRAEDRE ( QUAD2D3D => T(1:3,1:nbQuad2D,MAXELVAR) ) 
        call coord2DCoord3D
     &       (
     &       Quad2D, nbQuad2D, DGW%M(1:3,1:elNbFaceVert), elVert, 
     &       DGW%T(1:3,1:nbQuad2D,MAXELVAR), err
     &       )
!   COORDONNEES DU BARYCENTRE
        DGW%W2(1:3) = DGW%M(1:3,1) + DGW%M(1:3,2) + DGW%M(1:3,3)
        DGW%W2(1:3) = DGW%W2(1:3)/3.0d0

!   EVALUATION DU CHAMP SUR LES POINTS DE GAUSS DE LA FACE
!   ATTENTION: ON CONSIDERE LE CHAMP CONTINU
        call evalNI(VNI2D, DGW%T(1:3,1:nbQuad2D,MAXELVAR), nbQuad2D,err)
        call VectInterpNI(VNI2D, V, DGW%T(1:3,1:nbQuad2D,i), err)

! MOYENNE INTEGRALE DE U 
        call DZEROS(3, DGW%W3(1:3))

! MOYENNE USUELLE
        do k = 1, nbFaceNod 
          DGW%W3(1) = DGW%W3(1) + V(FaceNod(k,i))
          DGW%W3(2) = DGW%W3(2) + V(DV+FaceNod(k,i))
          DGW%W3(3) = DGW%W3(3) + V(2*DV+FaceNod(k,i))
        enddo
        DGW%W3(1:3) = DGW%W3(1:3)/nbFaceNod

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
! (PRODUIT SCALAIRE DU CHAMP ET DE LA NORMALE
        DGW%Lo(i) = .false.

        if(
     &    DGW%W3(1)*DGW%M(4,i)+
     &    DGW%W3(2)*DGW%M(5,i)+
     &    DGW%W3(3)*DGW%M(6,i) < 0.0d0
     &    )then   
          DGW%Lo(i) = .true.
!   EVALUATION DE W SUR LES POINTS DE GAUSS DE LA FACE
!       ATTENTION: W EST DISCONTINU
          call evalNI(WNI2D,DGW%T(1:3,1:nbQuad2D,MAXELVAR),nbQuad2D,err)
          call getNI(WNI2D, PhiW2Di, err)
!   PhiW2D => T(4:4+D,1:nbQuad2D,i)
          do j = 1, nbQuad2D
            do a = 1, DW
              DGW%T(4+a-1,j,i) = PhiW2Di(a,j)
            enddo
          enddo 

!   CHERCHE L'ELEMENT QUI PARTAGE CETTE FACE AVEC L'ELEMENT COURANT
          eA = Neighbor(e,i,1)
          if(eA == 0)then 
!   ON IMPOSE LE FLUX. SI CE N'EST PAS UN INFLOW, IL NE SERA PAS 
!   CONSIDERE A L'ASSEMBLAGE
            do j = 1, nbFaceNod 
              p = DGW%W5(j)
              do l = 1, 3
                do m = l,3
                  var = trim('T'//itoaF95(l)//itoaF95(m))
                  call DGBoundaryCdn
     &                 (
     &                 var, DGW%M2(l,m,1:DW,i), TagFace(e,i),
     &                 DGW%MC(1:3,p), p, time
     &                 )
                enddo
              enddo
            enddo
          else
!   CHERCHE LES NOEUDS CORRESPONDANTS SUR L'ELEMENT ANALOGUE
! ATTENTION: ON PREND POUR ACQUIS QUE TOUS LES T_ij ONT LES MEMES 
!            INTERPOLANTS ET QU'ILS SONT DANS CET ORDRE DANS LE VECTEUR
!            SOLUTION : [U T F P T11 T12 T13 T22 T23 T33].
            do l = 1, 3
              do m = l,3
                var = trim('T'//itoaF95(l)//itoaF95(m))
!     ON CHERCHE LES VALEURS DE W DES ELEMENTS PARTAGEANT UNE FACE 
!     CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT
!     indWCorrespondant => MI(1:D,1:elNbFace)
                call getMeshFluxTable
     &               (
     &                DGW%W5, MD, var, e, elNbFace, DW,  
     &                DGW%MI(1:DW,1:elNbFace), err
     &               )
                do j = 1, nbFaceNod 
                  p = DGW%W5(j)
                  ind = DGW%MI(p,i)
                  DGW%M2(l,m,p,i) = SOL(ind)
                enddo
              enddo
            enddo
          endif
        endif
      enddo
!   ON MARQUE LE OUTFLOW
      do i = 1, elNbFace
        write(920,*) DGW%Lo(i)
        if(.not. DGW%Lo(i))then
          eA = Neighbor(e,i,1)
          if(eA /= 0)then
            call DGElRenumFill
     &           (
     &           MD, eA, DGindElCheck, DGElCheck, DGElRenum, err
     &           )
          endif
        endif
      enddo
      return
      end subroutine DGAssemblySetUpViscoelastic
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblyTransport
     &           (
     &           DGW, D, elNbFace, nbQuad3D, weight3D, Jac3D, nbQuad2D,
     &           weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D, W, 
     &           unsteady, dt, dWdt, err
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!  	     W LA VARIABLE D'INTERET (POUR L EQUATION DE TRANSPORT
!        V = U ET W = F).
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)			                          :: D
      integer, intent(in)				                        :: elNbFace
      integer, intent(in)				                        :: nbQuad3D
      double precision, dimension(:), intent(in)	      :: weight3D
      double precision, intent(in)			                :: Jac3D
      integer, intent(in)				                        :: nbQuad2D
      double precision, dimension(:), intent(in)	      :: weight2D
      double precision, dimension(:,:), intent(in)	    :: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      double precision, dimension(:,:,:), intent(in)	  :: GradPhiW
      double precision, dimension(:,:), intent(in)	    :: PhiW3D
      double precision, dimension(:), intent(in)	      :: W
      logical, intent(in)				                        :: unsteady
      double precision, intent(in)			                :: dt
      double precision, dimension(:), intent(in)	      :: dWdt
      integer, intent(inout)				                    :: err
!     VARIABLE(S)
      integer					                                  :: n
      integer						                                :: k
      integer						                                :: i
      double precision					                        :: invdt
      
!     MISE A ZERO DU RHS ET DE LA MATRICE 
      call DZEROS(D, DGW%RHS(1:D))
	
      do n = 1, D
	      call DZEROS(D, DGW%Mat(1:D,n))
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
     &        DGW%W1(1:D) -
     & 	      (
     &        DGW%T(1,k,i)*DGW%M(4,i) +
     &        DGW%T(2,k,i)*DGW%M(5,i) +
     &        DGW%T(3,k,i)*DGW%M(6,i)
     &        )*weight2D(k)*DGW%T(4+n-1,k,i)*DGW%T(4:4+D-1,k,i)  

	          enddo

	          DGW%W1(1:D)     = DGW%W1(1:D)*abs(DGW%W4(i)) 
              
	          DGW%Mat(1:D, n) = DGW%Mat(1:D, n) + DGW%W1(1:D)
	     
	          DGW%RHS(1:D)    = 
     &      DGW%RHS(1:D) 
     &      - DGW%W1(1:D)*W(n) 
     &      + DGW%W1(1:D)*DGW%M1(n,i)
	        endif
	      enddo      
      enddo

      err = OK()
      return
      end subroutine DGAssemblyTransport
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblyViscoelastic
     &           (
     &           DGW, D, i, j, elNbFace, nbQuad3D, weight3D, Jac3D, 
     &           nbQuad2D, weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D,  
     &           W, unsteady, dt, dWdt, err
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!            W LA VARIABLE D'INTERET (POUR LES EQUATIONS VISCOELASTIQUES
!            V = U ET W = T_ij.
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)                               :: D
      integer, intent(in)                               :: i
      integer, intent(in)                               :: j
      integer, intent(in)                               :: elNbFace
      integer, intent(in)                               :: nbQuad3D
      double precision, dimension(:), intent(in)        :: weight3D
      double precision, intent(in)                      :: Jac3D
      integer, intent(in)                               :: nbQuad2D
      double precision, dimension(:), intent(in)        :: weight2D
      double precision, dimension(:,:), intent(in)      :: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      double precision, dimension(:,:,:,:), intent(in)  :: GradPhiW
      double precision, dimension(:,:), intent(in)      :: PhiW3D
      double precision, dimension(:,:,:), intent(in)    :: W
      logical, intent(in)                               :: unsteady
      double precision, intent(in)                      :: dt
      double precision, dimension(:,:,:), intent(in)    :: dWdt
      integer, intent(inout)                            :: err
!     VARIABLE(S)
      integer                                           :: n
      integer                                           :: k
      integer                                           :: m
      double precision                                  :: invdt
      
!     MISE A ZERO DU RHS ET DE LA MATRICE 
      call DZEROS(D, DGW%RHS(1:D))
  
      do n = 1, D
        call DZEROS(D, DGW%Mat(1:D,n))
      enddo

      if(unsteady) invdt = 1.0d0/dt

      do n = 1, D
        call DZEROS(D, DGW%W1(1:D))
        call DZEROS(D, DGW%W2(1:D))

        do k = 1, nbQuad3D
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! A REFAIRE, ON VA COUPLER LES 6 EQUATIONS
! IL FAUDRA AJOUTER LES COEFF ADIM

!       INTEGRATION DE LAMBDA(U*GRAD)Phi_i*Phi_j !!!!LAMBDA
!           DGW%W1(1:D) = 
!      &    DGW%W1(1:D) +
!      &    (
!      &     Vk3D(1,k)*GradPhiW(n,1,k) +
!      &     Vk3D(2,k)*GradPhiW(n,2,k) +
!      &     Vk3D(3,k)*GradPhiW(n,3,k)
!      &    )*weight3D(k)*PhiW3D(1:D,k)


!   INTEGRATION DE (MODELE)Phi_i*Phi_j 
!   EX.: POUR PHAN-TIEN-TANNER, (1+lambda*eps*tr(T)/eta)Phi_i*Phi_j
!!!!!!! AJOUTER LES COEFF ADIM ET LES MODELES
!           DGW%W1(1:D) = 
!      &    DGW%W1(1:D) +
!      &    (
!      &     1.0d0 + (W(1,1,k) + W(2,2,k) + W(3,3,k))
!      &    )*weight3D(k)**PhiW3D(n,k)*PhiW3D(1:D,k)

!   INTEGRATION DE LAMBDA*GRAD(U)*Phi_i*Phi_j
!   ATTENTION : IL Y A UN MOINS DANS LA FORMULATION
!   PARTIE AVEC L'INCONNU COURANT
!           DGW%W1(1:D) =
!      &    DGW%W1(1:D) -
!      &    (
!      &    GradVk3D(i,1,k) +
!      &    GradVk3D(i,2,k) +
!      &    GradVk3D(i,3,k)  
!      &    )

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     if(unsteady)then
!       DGW%W2(1:D) =
!      &      DGW%W2(1:D) +
!      &      PhiW3D(n,k)*weight3D(k)*PhiW3D(1:D,k)
!     endif
   
      enddo

!    DGW%W1(1:D)         = DGW%W1(1:D)*abs(Jac3D)
       
!        DGW%Mat(1:D, n)   = DGW%Mat(1:D,n) + DGW%W1(1:D)
!        DGW%RHS(1:D)      = DGW%RHS(1:D) - DGW%W1(1:D)*W(n)
       
!        if(unsteady)then
!      DGW%W2(1:D)       = DGW%W2(1:D)*abs(Jac3D)*invdt
!      DGW%Mat(1:D, n)   = DGW%Mat(1:D, n) + DGW%W2(1:D)
!      DGW%RHS(1:D)      = DGW%RHS(1:D) - DGW%W2(1:D)*dWdt(n)
!    endif
   
!    do m = 1, elNbFace
   
!      call DZEROS(D, DGW%W1(1:D))
     
!      if(DGW%Lo(m))then
!        do k = 1, nbQuad2D
! !   INTEGRATION DE -(U*n)Phi_i*Phi_j
!          DGW%W1(1:D) = 
!      &         DGW%W1(1:D) -
!      &         (
!      &         DGW%T(1,k,m)*DGW%M(4,m) +
!      &         DGW%T(2,k,m)*DGW%M(5,m) +
!      &         DGW%T(3,k,m)*DGW%M(6,m)
!      &         )*wemght2D(k)*DGW%T(4+n-1,k,m)*DGW%T(4:4+D-1,k,m)  

!        enddo

!        DGW%W1(1:D)     = DGW%W1(1:D)*abs(DGW%W4(m)) 
              
!        DGW%Mat(1:D, n) = DGW%Mat(1:D, n) + DGW%W1(1:D)
       
!        DGW%RHS(1:D)    = 
!      &       DGW%RHS(1:D) 
!      &       - DGW%W1(1:D)*W(n) 
!      &       + DGW%W1(1:D)*DGW%M1(n,m)
!      endif
    
!    enddo      

   
      enddo

      err = OK()
      return
      end subroutine DGAssemblyViscoelastic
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
                                          
                if(um1>um2)then 
!               CAS 1 : 1 umoy 0
                  x(1) = um2-um1
                  x(2) = alpha*(umoy-upperBound)
                  x(3) = alpha*(lowerBound-umoy)
                  sm = minmod(x)
                elseif(um1<um2)then 
!               CAS 2 : 0 umoy 1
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
!             ON ACTUALISE LES NOEUDS SUR LES ARETES
              if(D==10)then
                DGW%W1(j+4) = 0.5d0*(um1+um2)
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
      subroutine DGElRenumInit
     &           (
     &           MD, ED, DGindElCheck, DGElCheck, DGElRenum, err
     &           )
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)             :: MD
      type(ElementData), intent(inout)          :: ED
      integer, dimension(:), intent(inout)      :: DGindElCheck
      logical, dimension(:), intent(inout)      :: DGElCheck
      integer, dimension(:), intent(inout)      :: DGElRenum
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer, dimension(:),pointer             :: inflowTag
      integer                                   :: nbInflowTag
      integer, dimension(:,:),pointer           :: TagFace
      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: nbElement
      integer                                   :: numEl
      integer                                   :: nbElFace

! ACQUISITION DES INFORMATIONS NECESSAIRES
      call getMeshTagFace(MD, TagFace, err)
      nbElement = getMeshNbElement(MD, err)
      nbElFace = getElNbFace(ED, err)

! ACQUISITION DES TAGS DE INFLOW
      nbInflowTag = getnbInflowTag(err)

      allocate(inflowTag(nbInflowTag+1), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DGElRenumInit')
         return
      endif
      call getInflowTag(inflowTag, nbInflowTag, err)
! INITIALISATION 
      call IZEROS(nbElement,DGelRenum)
! ON TROUVE LES ELEMENTS QUI ONT LE TAG INFLOW 
      k = 1
      do e = 1, nbElement
         DGElCheck(e) = .false.
         do j = 1, nbElFace
            do i = 1, nbInflowTag
              if(
     &          (TagFace(e,j) == inflowTag(i)).and.(.not. DGElCheck(e))
     &          )then 
                DGelRenum(k) = e
                DGElCheck(e) = .true.
                k = k+1
              endif
            enddo  
         enddo
      enddo

      DGindElCheck(1) = k -1
      DGindElCheck(2) = 0

      if(associated(inflowTag)) deallocate(inflowTag)
      err = OK()
      return
      end subroutine DGElRenumInit
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGElRenumFill
     &           (
     &           MD, Element, DGindElCheck, DGElCheck, DGElRenum, err
     &           )
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: Element
      integer, dimension(:), intent(inout)      :: DGindElCheck
      logical, dimension(:), intent(inout)      :: DGElCheck
      integer, dimension(:), intent(inout)      :: DGElRenum
      integer, intent(out)                      :: err 

! VARIABLES
      integer                                   :: k
      integer                                   :: nbElement

      nbElement = getMeshNbElement(MD, err)

      k             = DGindElCheck(2)

      if(.not. DGElCheck(Element))then

        DGindElCheck(2) = DGindElCheck(2) + 1
        DGElCheck(Element)    = .true.
        k             = DGindElCheck(2) + DGindElCheck(1)
        DGElRenum(k)  = Element
        write(911,*) Element
        write(912,*) k
      endif


      if(k>nbElement)then
         write(IOS_STDOUT,'(i0)') k
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DGElRenumFill')
         return
      endif


      err = OK()
      return
      end subroutine DGElRenumFill
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGElRenumCheck
     &           (
     &           i, nbElement, DGindElCheck, DGElCheck, DGElRenum, err
     &           )
      implicit none 
! ARGUMENTS
      integer, intent(in)                       :: i
      integer, intent(in)                       :: nbElement
      integer, dimension(:), intent(inout)      :: DGindElCheck
      logical, dimension(:), intent(inout)      :: DGElCheck
      integer, dimension(:), intent(inout)      :: DGElRenum
      integer, intent(out)                      :: err 

! VARIABLES
      integer                                   :: j
      integer                                   :: k


! VERIFICATION QU'IL Y A BEL ET BIEN UN ELEMENT QUI RECOIT DU INFLOW.
! SI IL N Y EN A PAS (EX. ZONE DE RECIRCULATION), ON REPERE LES 
! ELEMENTS NON PARCOURUS ET ON LES AJOUTE A LA LISTE.
      if(DGElRenum(i)==0)then
        j = i
        k = 1
        do 
          if(.not. DGElCheck(k))then
            DGElRenum(j) = k
            DGElCheck(k) = .true.
            DGindElCheck(2) = DGindElCheck(2) + 1
            j = j + 1
          endif
          write(914,*) DGElCheck(k)

          k = k + 1
          if( (DGindElCheck(2)+DGindElCheck(1)) == nbElement)then
           EXIT
          endif
          if(k > nbElement)then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, 'DGElRenumCheck')
            return
          endif
        enddo
      endif

      err = OK()
      return
      end subroutine DGElRenumCheck
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGElRenumFinalize
     &           (
     &           DGindElCheck, DGElCheck, DGElRenum, err
     &           )
      implicit none 
! ARGUMENTS
      integer, dimension(:), intent(inout)      :: DGindElCheck
      logical, dimension(:), intent(inout)      :: DGElCheck
      integer, dimension(:), intent(inout)      :: DGElRenum
      integer, intent(out)                      :: err 

! VARIABLES
      integer                                   :: j
      integer                                   :: k
      integer                                   :: nbElement


! ON REINITIALISE LES TABLES SANS TOUCHER AU INFLOW TAG DU DEPART 
      nbElement = DGindElCheck(1) + DGindElCheck(2)
      DGindElCheck(2) = 0 
      do k = 1, nbElement
        j = DGElRenum(k) 
        if(k<=DGindElCheck(1))then
          DGElCheck(j) = .true.
        else
          DGElCheck(j) = .false.
          DGElRenum(k) = 0
        endif
      enddo

      err = OK()
      return
      end subroutine DGElRenumFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      end module NS3DDGToolsMod