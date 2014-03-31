      module NS3DDGToolsMod
      use BlasAddonsMod
      use ElementMod     
      use ErrorMod
      use MeshMod
      use NodalInterpolationMod
      use QuadratureMod
      use ServiceFunctionMod
      use VectorialInterpolationMod
      use NS3DViscoelasticMod

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: NS3DDGWorkspace
      private
      double precision, dimension(:,:),pointer      :: Mat      =>NULL()
      double precision, dimension(:),pointer        :: RHS      =>NULL()
      double precision, dimension(:),pointer        :: dSOL     =>NULL()
      double precision, dimension(:),pointer        :: W1       =>NULL()
      double precision, dimension(:),pointer        :: W2       =>NULL()
      double precision, dimension(:),pointer        :: W3       =>NULL() 
      double precision, dimension(:),pointer        :: W4       =>NULL()
      double precision, dimension(:,:),pointer      :: M        =>NULL()
      double precision, dimension(:,:),pointer      :: M1       =>NULL()
      double precision, dimension(:,:,:,:), pointer :: M2       =>NULL()
      double precision, dimension(:,:), pointer     :: MC       =>NULL()
      integer, dimension(:,:),pointer               :: MI       =>NULL()
      integer, dimension(:,:),pointer               :: MI1      =>NULL()
      integer, dimension(:,:), pointer              :: MI2      =>NULL()
      double precision, dimension(:,:,:),pointer    :: T        =>NULL()
      double precision, dimension(:,:,:),pointer    :: TC       =>NULL()
      integer, dimension(:), pointer                :: W5       =>NULL()
      integer, dimension(:), pointer                :: W6       =>NULL()
      logical, dimension(:), pointer                :: W7       =>NULL()
      logical, dimension(:),pointer		              :: Lo       =>NULL()
      double precision, dimension(:),pointer        :: L        =>NULL()
      double precision, dimension(:),pointer        :: R        =>NULL()
      double precision, dimension(:,:,:),pointer    :: LCM      =>NULL()
      double precision, dimension(:,:), pointer     :: LCV      =>NULL()
      double precision, dimension(:), pointer       :: LCV1     =>NULL()
      double precision, dimension(:,:), pointer     :: LCW      =>NULL()
      double precision, dimension(:,:), pointer     :: LCW1     =>NULL()
      double precision, dimension(:,:,:), pointer   :: LCS      =>NULL()
      double precision, dimension(:,:), pointer     :: LCD      =>NULL()
      double precision, dimension(:,:), pointer     :: LCOLog   =>NULL()
      double precision, dimension(:,:,:), pointer   :: LCGRtUR  =>NULL()
      double precision, dimension(:,:,:), pointer   :: diffS    =>NULL()

      logical  :: INITIALIZED = .false.
      end type NS3DDGWorkspace
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                       :: DGAssemblySetUpTransport
      private                       :: DGAssemblySetUpViscoelasticEC
      private                       :: DGAssemblySetUpViscoelasticLC
      private                       :: DGAssemblyViscoelasticEC
      private                       :: DGAssemblyViscoelasticLC
      private                       :: DGAssemblyTr
      private                       :: DGAssemblyVEC
      private                       :: DGAssemblyVLC
      private				                :: parameterSL
      private				                :: minmod
      private				                :: slopeLimiter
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
      allocate(DGW%Mat(MAXNBELDOF,MAXNBELDOF), stat = err)
      if(err==0) allocate(DGW%RHS(MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%dSOL(MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%W1(MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%W2(MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%W3(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%W4(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%W5(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%W6(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%W7(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%M(MAXNBELDOF,MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%M1(MAXVARDOF,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%M2(3,3,MAXELVAR,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%MC(3,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%MI(MAXELVAR,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%MI1(MAXELVAR,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%MI2(MAXNBELDOF,MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%T(MAXELVAR,MAXQUAD,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%TC(3,3,MAXELVAR), stat=err)
      if(err==0) allocate(DGW%Lo(MAXELVAR), stat=err)
      if(err==0) allocate(DGW%L(MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%R(MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%LCM(3,3,MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%LCV(3,MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%LCV1(3), stat=err)
      if(err==0) allocate(DGW%LCW(10,10), stat=err)
      if(err==0) allocate(DGW%LCW1(10,10), stat=err)
      if(err==0) allocate(DGW%LCS(3,3,MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%LCD(3,MAXNBELDOF), stat=err)
      if(err==0) allocate(DGW%LCOLog(MAXNBELDOF,6), stat=err)
      if(err==0) allocate(DGW%LCGRtUR(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(DGW%diffS(3,3,MAXQUAD), stat=err)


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
      deallocate(DGW%W6)
      deallocate(DGW%W7)
      deallocate(DGW%M)
      deallocate(DGW%M1)
      deallocate(DGW%M2)
      deallocate(DGW%MC)
      deallocate(DGW%MI)
      deallocate(DGW%MI1)
      deallocate(DGW%MI2)
      deallocate(DGW%T)
      deallocate(DGW%TC)
      deallocate(DGW%Lo)
      deallocate(DGW%L)
      deallocate(DGW%R)
      deallocate(DGW%LCM)
      deallocate(DGW%LCV)
      deallocate(DGW%LCV1)
      deallocate(DGW%LCW)
      deallocate(DGW%LCW1)
      deallocate(DGW%LCS)
      deallocate(DGW%LCD)
      deallocate(DGW%LCOLog)
      deallocate(DGW%LCGRtUR)
      deallocate(DGW%diffS)

      DGW%INITIALIZED = .false.
      err = OK()
      return 
      end subroutine NS3DDGFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblyTransport
     &           (
     &           DGW, ED, MD, e, elNumbr, elNbEdge, elEdgeGraph,     
     &           elNbFace, elNbFaceVert, elNbVert, elFaceGraph, TagFace,        
     &           elVert, elVertInd, Neighbor, DW, DV, nbQuad3D,     
     &           weight3D, Jac3D, nbQuad2D, weight2D, Quad2D, W, PhiW3D,      
     &           GradPhiW, V, Vk3D, GradVk3D, WNI2D, VNI2D,    
     &           SOL, unsteady, time, cj, dWdt, idum, MATDIM, MAT, RHS,  
     &           DGSOL, OUTFLOW, err
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!        W LA VARIABLE D'INTERET (POUR L EQUATION DE TRANSPORT
!        V = U ET W = F). CE SOLVER CONSIDERE UN SCALAIRE COMME INCONNU.
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)            :: DGW
      type(ElementData), intent(in)                   :: ED 
      type(MeshData), intent(in)                      :: MD
      integer, intent(in)                             :: e
      integer, dimension(:), intent(in)               :: elNumbr 
      integer, intent(in)                             :: elNbEdge
      integer, dimension(:,:), intent(in)             :: elEdgeGraph
      integer, intent(in)                             :: elNbFace
      integer, intent(in)                             :: elNbFaceVert
      integer, intent(in)                             :: elNbVert
      integer, dimension(:,:), intent(in)             :: elFaceGraph
      integer, dimension(:,:), intent(in)             :: TagFace
      double precision, dimension(:,:), intent(in)    :: elVert
      integer, dimension(:), intent(in)               :: elVertInd
      integer, dimension(:,:,:), intent(in)           :: Neighbor
      integer, intent(in)                             :: DW
      integer, intent(in)                             :: DV
      integer, intent(in)                             :: nbQuad3D
      double precision, dimension(:), intent(in)      :: weight3D
      double precision, intent(in)                    :: Jac3D
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: weight2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(inout)   :: W
      double precision, dimension(:,:), intent(in)    :: PhiW3D
      double precision, dimension(:,:,:), intent(in)  :: GradPhiW
      double precision, dimension(:), intent(in)      :: V
      double precision, dimension(:,:), intent(in)    :: Vk3D
      double precision, dimension(:,:,:), intent(in)  :: GradVk3D
      type(NodalInterp), intent(inout)                :: WNI2D
      type(NodalInterp), intent(inout)                :: VNI2D
      double precision, dimension(:), intent(in)      :: SOL
      logical, intent(in)                             :: unsteady
      double precision, intent(in)                    :: time
      double precision, intent(in)                    :: cj
      double precision, dimension(:), intent(in)      :: dWdt
      integer, intent(inout)                          :: idum
      integer, intent(inout)                          :: MATDIM
      double precision, dimension(:,:), intent(inout) :: MAT
      double precision, dimension(:), intent(inout)   :: RHS
      double precision, dimension(:), intent(inout)   :: DGSOL
      integer, dimension(:), intent(inout)            :: OUTFLOW
      integer, intent(inout)                          :: err
      
!     VARIABLE(S)
      integer                                         :: i 
      double precision, parameter                     :: tol = 1.0d-8
      double precision                                :: ddum
      logical                                         :: ldum

!     FONCTIONS
      double precision                                :: DNRM2
      external                                        :: DNRM2
      logical                                         :: ISNAN

    
      call DGAssemblySetUpTransport
     &     (
     &        DGW, MD, e, elNbFace, elNbFaceVert, elNbVert, elNbEdge,  
     &        elFaceGraph, TagFace, elVert, Neighbor, DW,  
     &        DV, W, V, WNI2D, VNI2D, nbQuad2D, weight2D, Quad2D, 
     &        SOL, time, OUTFLOW, err
     &       )

!     ANALYSE DU INFLOW 
!     S'IL Y A UN INFLOW, ON CONTINUE LA RESOLUTION 
      ldum = .false.
      do i = 1, 4
        if(DGW%Lo(i)) ldum = .true.
      enddo
!     SAUVEGARDE W DANS DGSOL
      MATDIM = MATDIM + DW
      DGSOL(idum:MATDIM) = W(1:DW)
      if(ldum)then
        call DGAssemblyTr
     &       (
     &        DGW, DW, elNbFace, nbQuad3D, weight3D, Jac3D, nbQuad2D,
     &        weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D, W,  
     &        unsteady, cj, dWdt, err
     &       )
! COPIE DANS MAT ET RHS 
        MAT(idum:MATDIM,idum:MATDIM) = DGW%MAT(1:DW,1:DW)
        RHS(idum:MATDIM)             = DGW%RHS(1:DW)
      else 
! SI LE SYSTEME N'A PAS DE INFLOW, ON MET LA MATRICE IDENTITAIRE
        do i = idum, MATDIM
          call DZEROS(MATDIM, MAT(idum:MATDIM,i))
          MAT(i,i) = 1.0d0
          RHS(i)   = 0.0d0 
        enddo
      endif 
      idum                         = idum + MATDIM

      return
      end subroutine DGAssemblyTransport
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblyViscoelastic
     &           (
     &           DGW, ED, MD, NITij, e, elNumbr, elNbEdge, elEdgeGraph,     
     &           elNbFace, elNbFaceVert, elNbVert, elFaceGraph, TagFace,        
     &           elVert, elVertInd, Neighbor, DW, DV, nbQuad3D,     
     &           weight3D, Jac3D, nbQuad2D, weight2D, Quad2D, W, PhiW3D,      
     &           GradPhiW, V, Vk3D, GradVk3D, GammaVk, WNI2D, VNI2D,    
     &           SOL, unsteady, time, cj,dWdt, etaVk1, epsVk1, 
     &           lambdaVk1, alphaVk1, lambdaVk1_2D, etaVDDL1, epsVDDL1, 
     &           lambdaVDDL1, alphaVDDL1, AdimCoeff, FormType, Model, 
     &           idum, MATDIM, MAT, RHS, DGSOL, OUTFLOW, err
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
      type(NodalInterp), intent(in)                     :: NITij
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
      double precision, dimension(:,:,:), intent(in)    :: GradPhiW
      double precision, dimension(:), intent(in)        :: V
      double precision, dimension(:,:), intent(in)      :: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      double precision, dimension(:,:,:), intent(in)    :: GammaVk
      type(NodalInterp), intent(inout)                  :: WNI2D
      type(NodalInterp), intent(inout)                  :: VNI2D
      double precision, dimension(:), intent(in)        :: SOL
      logical, intent(in)                               :: unsteady
      double precision, intent(in)                      :: time
      double precision, intent(in)                      :: cj
      double precision, dimension(:,:,:), intent(in)    :: dWdt
      double precision, dimension(:), intent(in)        :: etaVk1
      double precision, dimension(:), intent(in)        :: epsVk1
      double precision, dimension(:), intent(in)        :: lambdaVk1
      double precision, dimension(:), intent(in)        :: alphaVk1
      double precision, dimension(:,:), intent(in)      :: lambdaVk1_2D
      double precision, dimension(:), intent(in)        :: etaVDDL1
      double precision, dimension(:), intent(in)        :: epsVDDL1
      double precision, dimension(:), intent(in)        :: lambdaVDDL1
      double precision, dimension(:), intent(in)        :: alphaVDDL1
      double precision, dimension(:), intent(in)        :: AdimCoeff
      character(len=*), intent(in)                      :: FormType
      character(len=*), intent(in)                      :: Model
      integer, intent(inout)                            :: idum
      integer, intent(inout)                            :: MATDIM
      double precision, dimension(:,:), intent(inout)   :: MAT
      double precision, dimension(:), intent(inout)     :: RHS
      double precision, dimension(:), intent(inout)     :: DGSOL
      integer, dimension(:), intent(inout)              :: OUTFLOW 
      integer, intent(inout)                            :: err
      
      select case(trim(FormType))
        case('CONSTITUTIVE')
          call DGAssemblyViscoelasticEC
     &           (
     &           DGW, ED, MD, e, elNumbr, elNbEdge, elEdgeGraph,     
     &           elNbFace, elNbFaceVert, elNbVert, elFaceGraph, TagFace,        
     &           elVert, elVertInd, Neighbor, DW, DV, nbQuad3D,     
     &           weight3D, Jac3D, nbQuad2D, weight2D, Quad2D, W, PhiW3D,      
     &           GradPhiW, V, Vk3D, GradVk3D, WNI2D, VNI2D,    
     &           SOL, unsteady, time, cj, dWdt, etaVk1, epsVk1, 
     &           lambdaVk1, alphaVk1, lambdaVk1_2D, etaVDDL1, epsVDDL1,
     &           lambdaVDDL1, alphaVDDL1, AdimCoeff, Model, idum, 
     &           MATDIM, MAT, RHS, DGSOL, OUTFLOW, err
     &           )

        case('LOG-CONFORMATION')
          call DGAssemblyViscoelasticLC
     &           (
     &           DGW, ED, MD, NITij, e, elNumbr, elNbEdge, elEdgeGraph,     
     &           elNbFace, elNbFaceVert, elNbVert, elFaceGraph, TagFace,        
     &           elVert, elVertInd, Neighbor, DW, DV, nbQuad3D,     
     &           weight3D, Jac3D, nbQuad2D, weight2D, Quad2D, W, PhiW3D,      
     &           GradPhiW, V, Vk3D, GradVk3D, WNI2D, VNI2D,    
     &           SOL, unsteady, time, cj,dWdt, etaVk1, epsVk1,  
     &           lambdaVk1, alphaVk1, lambdaVk1_2D, etaVDDL1, epsVDDL1, 
     &           lambdaVDDL1, alphaVDDL1, AdimCoeff, Model, idum, 
     &           MATDIM, MAT, RHS, DGSOL,OUTFLOW, err
     &           )
        case default
          err = INVALID_ARG_ERR()
          call WriteErrMessage(err, 'DGSolverViscoelastic')
      end select

      err = OK()
      return
      end subroutine DGAssemblyViscoelastic
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblyViscoelasticEC
     &           (
     &           DGW, ED, MD, e, elNumbr, elNbEdge, elEdgeGraph,     
     &           elNbFace, elNbFaceVert, elNbVert, elFaceGraph, TagFace,        
     &           elVert, elVertInd, Neighbor, DW, DV, nbQuad3D,     
     &           weight3D, Jac3D, nbQuad2D, weight2D, Quad2D, W, PhiW3D,      
     &           GradPhiW, V, Vk3D, GradVk3D, WNI2D, VNI2D,    
     &           SOL, unsteady, time, cj, dWdt, etaVk1, epsVk1, 
     &           lambdaVk1, alphaVk1, lambdaVk1_2D, etaVDDL1, epsVDDL1,
     &           lambdaVDDL1, alphaVDDL1, AdimCoeff, Model, idum, 
     &           MATDIM, MAT, RHS, DGSOL, OUTFLOW, err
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
      double precision, dimension(:,:,:), intent(in)    :: GradPhiW
      double precision, dimension(:), intent(in)        :: V
      double precision, dimension(:,:), intent(in)      :: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      type(NodalInterp), intent(inout)                  :: WNI2D
      type(NodalInterp), intent(inout)                  :: VNI2D
      double precision, dimension(:), intent(in)        :: SOL
      logical, intent(in)                               :: unsteady
      double precision, intent(in)                      :: time
      double precision, intent(in)                      :: cj
      double precision, dimension(:,:,:), intent(in)    :: dWdt
      double precision, dimension(:), intent(in)        :: etaVk1
      double precision, dimension(:), intent(in)        :: epsVk1
      double precision, dimension(:), intent(in)        :: lambdaVk1
      double precision, dimension(:), intent(in)        :: alphaVk1
      double precision, dimension(:,:), intent(in)      :: lambdaVk1_2D
      double precision, dimension(:), intent(in)        :: etaVDDL1
      double precision, dimension(:), intent(in)        :: epsVDDL1
      double precision, dimension(:), intent(in)        :: lambdaVDDL1
      double precision, dimension(:), intent(in)        :: alphaVDDL1
      double precision, dimension(:), intent(in)        :: AdimCoeff
      character(len=*), intent(in)                      :: Model
      integer, intent(inout)                            :: idum
      integer, intent(inout)                            :: MATDIM
      double precision, dimension(:,:), intent(inout)   :: MAT
      double precision, dimension(:), intent(inout)     :: RHS
      double precision, dimension(:), intent(inout)     :: DGSOL
      integer, dimension(:), intent(inout)              :: OUTFLOW
      integer, intent(inout)                            :: err
      
!     VARIABLE(S)
      character(len=5)                                :: var
      integer                                         :: i 
      integer                                         :: j
      integer                                         :: k
      integer                                         :: indL
      integer                                         :: indU
      double precision, parameter                     :: tol = 1.0d-8
      integer, dimension(3,3)                         :: mapping
      logical                                         :: ldum

!     FONCTIONS
      double precision                                :: DNRM2
      external                                        :: DNRM2
      logical                                         :: ISNAN


!     MAPPING DE LA POSITION DES COMPOSANTES DU TENSEUR DANS LE VECTEUR
!     SOLUTION GLOBALE LOCALE [T11 T12 T13 T22 T23 T33]
      mapping(1,1) = 1
      mapping(1,2) = 2
      mapping(1,3) = 3
      mapping(2,2) = 4
      mapping(2,3) = 5
      mapping(3,3) = 6
      mapping(2,1) = 0
      mapping(3,1) = 0
      mapping(3,2) = 0

! VERIFICATION SI C'EST UN FLUIDE NEWTONIEN
      DGW%W1(2) = 0.0d0
      do i = 1, DW 
        if(abs(lambdaVDDL1(i))>DGW%W1(2)) DGW%W1(2)=abs(lambdaVDDL1(i))
      enddo

      if(DGW%W1(2) > tol)then
!     ON RESOUS LES COMPOSANTES TRIANGULAIRES SUPERIEURES DU TENSEUR 
!     SYMETRIQUE
          call DGAssemblySetUpViscoelasticEC
     &           (
     &           DGW, MD, e, elNbFace, elNbFaceVert, elNbVert, elNbEdge,  
     &           elFaceGraph, TagFace, elVert, Neighbor, DW, DV, W, V,
     &           PhiW3D, GradVk3D, nbQuad3D, weight3D, WNI2D, VNI2D,   
     &           nbQuad2D, weight2D, Quad2D, SOL, time, OUTFLOW, err
     &           )

!     ANALYSE DU INFLOW 
!     S'IL Y A UN INFLOW, ON CONTINUE LA RESOLUTION 
        ldum = .false.
        do i = 1, 4
          if(DGW%Lo(i)) ldum = .true.
        enddo
!     SAUVEGARDE W DANS DGSOL
        MATDIM                       = MATDIM + 6*DW
        do i = 1, 3
          do j = i, 3
            indL = idum + (mapping(i,j)-1)*DW
            indU = DW + indL - 1  
            DGSOL(indL:indU) = W(i,j,1:DW)
          enddo
        enddo

        if(ldum)then

            call DGAssemblyVEC
     &           (
     &           DGW, DW, elNbFace, nbQuad3D, weight3D, Jac3D, 
     &           nbQuad2D, weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D,   
     &           W, unsteady, cj, dWdt, etaVk1, epsVk1, lambdaVk1, 
     &           alphaVk1, lambdaVk1_2D, AdimCoeff, Model, err
     &           )
! COPIE DANS MAT ET RHS 
          MAT(idum:MATDIM,idum:MATDIM)= DGW%MAT(idum:MATDIM,idum:MATDIM)
          RHS(idum:MATDIM)            = DGW%RHS(idum:MATDIM)
        else 

! SI LE SYSTEME N'A PAS DE INFLOW, ON MET LA MATRICE IDENTITAIRE
          do i = idum, MATDIM
            call DZEROS(MATDIM, MAT(idum:MATDIM,i))
            MAT(i,i) = 1.0d0
            RHS(i)   = 0.0d0 
          enddo
        endif 
        idum                         = idum + MATDIM
      endif
      return
      end subroutine DGAssemblyViscoelasticEC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblyViscoelasticLC
     &           (
     &           DGW, ED, MD, NITij, e, elNumbr, elNbEdge, elEdgeGraph,     
     &           elNbFace, elNbFaceVert, elNbVert, elFaceGraph, TagFace,        
     &           elVert, elVertInd, Neighbor, DW, DV, nbQuad3D,     
     &           weight3D, Jac3D, nbQuad2D, weight2D, Quad2D, W, PhiW3D,      
     &           GradPhiW, V, Vk3D, GradVk3D, WNI2D, VNI2D,    
     &           SOL, unsteady, time, cj, dWdt, etaVk1, epsVk1, 
     &           lambdaVk1, alphaVk1, lambdaVk1_2D, etaVDDL1, epsVDDL1,
     &           lambdaVDDL1, alphaVDDL1, AdimCoeff, Model, idum, 
     &           MATDIM, MAT, RHS, DGSOL, OUTFLOW, err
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
      type(NodalInterp), intent(in)                     :: NITij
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
      double precision, dimension(:,:,:), intent(in)    :: GradPhiW
      double precision, dimension(:), intent(in)        :: V
      double precision, dimension(:,:), intent(in)      :: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      type(NodalInterp), intent(inout)                  :: WNI2D
      type(NodalInterp), intent(inout)                  :: VNI2D
      double precision, dimension(:), intent(in)        :: SOL
      logical, intent(in)                               :: unsteady
      double precision, intent(in)                      :: time
      double precision, intent(in)                      :: cj
      double precision, dimension(:,:,:), intent(in)    :: dWdt
      double precision, dimension(:), intent(in)        :: etaVk1
      double precision, dimension(:), intent(in)        :: epsVk1
      double precision, dimension(:), intent(in)        :: lambdaVk1
      double precision, dimension(:), intent(in)        :: alphaVk1
      double precision, dimension(:,:), intent(in)      :: lambdaVk1_2D
      double precision, dimension(:), intent(in)        :: etaVDDL1
      double precision, dimension(:), intent(in)        :: epsVDDL1
      double precision, dimension(:), intent(in)        :: lambdaVDDL1
      double precision, dimension(:), intent(in)        :: alphaVDDL1
      double precision, dimension(:), intent(in)        :: AdimCoeff
      character(len=*), intent(in)                      :: Model
      integer, intent(inout)                            :: idum
      integer, intent(inout)                            :: MATDIM
      double precision, dimension(:,:), intent(inout)   :: MAT
      double precision, dimension(:), intent(inout)     :: RHS
      double precision, dimension(:), intent(inout)     :: DGSOL
      integer, dimension(:), intent(inout)              :: OUTFLOW
      integer, intent(inout)                            :: err
      
!     VARIABLE(S)
      character(len=5)                                :: var
      integer                                         :: i 
      integer                                         :: j
      integer                                         :: k
      integer                                         :: indL
      integer                                         :: indU
      double precision, parameter                     :: tol = 1.0d-8
      integer, dimension(3,3)                         :: mapping
      logical                                         :: ldum

!     FONCTIONS
      double precision                                :: DNRM2
      external                                        :: DNRM2
      logical                                         :: ISNAN


!     MAPPING DE LA POSITION DES COMPOSANTES DU TENSEUR DANS LE VECTEUR
!     SOLUTION GLOBALE LOCALE [T11 T12 T13 T22 T23 T33]
      mapping(1,1) = 1
      mapping(1,2) = 2
      mapping(1,3) = 3
      mapping(2,2) = 4
      mapping(2,3) = 5
      mapping(3,3) = 6
      mapping(2,1) = 0
      mapping(3,1) = 0
      mapping(3,2) = 0

! VERIFICATION SI C'EST UN FLUIDE NEWTONIEN
      DGW%W1(2) = 0.0d0
      do i = 1, DW 
        if(abs(lambdaVDDL1(i))>DGW%W1(2)) DGW%W1(2)=abs(lambdaVDDL1(i))
      enddo

      if(DGW%W1(2) > tol)then
!     ON RESOUS LES COMPOSANTES TRIANGULAIRES SUPERIEURES DU TENSEUR 
!     SYMETRIQUE
          call DGAssemblySetUpViscoelasticLC
     &           (
     &           DGW,MD,NITij,e,elNbFace,elNbFaceVert,elNbVert,elNbEdge,  
     &           elFaceGraph, TagFace, elVert, Neighbor, DW, DV, W, V,
     &           PhiW3D, GradVk3D, nbQuad3D, weight3D, WNI2D, VNI2D,   
     &           nbQuad2D, weight2D, Quad2D, SOL, time, etaVDDL1, 
     &           epsVDDL1, lambdaVDDL1, alphaVDDL1, etaVk1, epsVk1, 
     &           lambdaVk1, alphaVk1, OUTFLOW, err
     &           )

!     ANALYSE DU INFLOW 
!     S'IL Y A UN INFLOW, ON CONTINUE LA RESOLUTION 
        ldum = .false.
        do i = 1, 4
          if(DGW%Lo(i)) ldum = .true.
        enddo
!     SAUVEGARDE W DANS DGSOL
        MATDIM                       = MATDIM + 6*DW
        do i = 1, 3
          do j = i, 3
            indL = idum + (mapping(i,j)-1)*DW
            indU = DW + indL - 1  
            DGSOL(indL:indU) = W(i,j,1:DW)
          enddo
        enddo

        if(ldum)then

            call DGAssemblyVLC
     &           (
     &           DGW, DW, elNbFace, nbQuad3D, weight3D, Jac3D, 
     &           nbQuad2D, weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D,   
     &           W, unsteady, cj, dWdt, etaVk1, epsVk1, lambdaVk1, 
     &           alphaVk1, lambdaVk1_2D, AdimCoeff, Model, err
     &           )
! COPIE DANS MAT ET RHS 
          MAT(idum:MATDIM,idum:MATDIM)= DGW%MAT(idum:MATDIM,idum:MATDIM)
          RHS(idum:MATDIM)            = DGW%RHS(idum:MATDIM)

        else 

! SI LE SYSTEME N'A PAS DE INFLOW, ON MET LA MATRICE IDENTITAIRE
          do i = idum, MATDIM
            call DZEROS(MATDIM, MAT(idum:MATDIM,i))
            MAT(i,i) = 1.0d0
            RHS(i)   = 0.0d0 
          enddo
        endif 
        idum                         = idum + MATDIM

      endif
      return
      end subroutine DGAssemblyViscoelasticLC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblySetUpViscoelasticEC
     &           (
     &           DGW, MD, e, elNbFace, elNbFaceVert, elNbVert, elNbEdge,
     &           elFaceGraph, TagFace, elVert, Neighbor, DW, DV, W, V,
     &           PhiW3D, GradVk3D, nbQuad3D, weight3D, WNI2D, VNI2D,   
     &           nbQuad2D, weight2D, Quad2D, SOL, time, OUTFLOW, err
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
      double precision, dimension(:,:), intent(in)    :: PhiW3D
      double precision, dimension(:,:,:), intent(in)  :: GradVk3D
      integer, intent(in)                             :: nbQuad3D
      double precision, dimension(:), intent(in)      :: weight3D
      type(NodalInterp), intent(inout)                :: WNI2D
      type(NodalInterp), intent(inout)                :: VNI2D
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: weight2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(in)      :: SOL
      double precision, intent(in)                    :: time
      integer, dimension(:), intent(inout)            :: OUTFLOW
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
      integer                                  :: flag 
!     INITIALISATION DU FLAG
      flag = 0
      
!     ON CONSTRUIT LA TABLE DE CORRESPONDANCE ENTRE LES FACES ET NOEUDS
      FaceNod(1:6,1) = (/1,2,3,5,6,7/)
      FaceNod(1:6,2) = (/1,2,4,5,8,9/)
      FaceNod(1:6,3) = (/2,3,4,6,9,10/)
      FaceNod(1:6,4) = (/1,3,4,8,7,10/)

!     ON TROUVE LES COORDONNEES DES NOEUDS DISCONTINUS AU SENS DE DG 
!     DANS L'ELEMENT
      do i = 1, DW
        call DZEROS(3, DGW%MC(1:3,i)) 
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
        call DZEROS(3, DGW%W3(1:3))  
! ON PARCOURT TOUTES LES COMPOSANTES DU TENSEUR
        do l = 1, 3
          do m = l, 3
            call DZEROS(DW, DGW%M2(l,m,1:DW,i))
          enddo
        enddo
        do j = 1, nbFaceNod 
          p = DGW%W5(j)
!   ON ATTRIBUE LES VALEURS DE T_ij INITIALEMENT SUR LA FACE
!       ( Wmoins => M2(1:3,1:3,1:D,elNbFace) )
          do l = 1, 3
            do m = l, 3
              DGW%M2(l,m,p,i) = W(l,m,p)
            enddo
          enddo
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
                  var = 'T'//itoaF95(l)
                  var = trim(var)//itoaF95(m)
                  call DGBoundaryCdn
     &                 (
     &                 var, DGW%M2(l,m,1:DW,i), TagFace(e,i), flag,
     &                 DGW%MC(1:3,p), p, time
     &                 )
!   SI ON N'IMPOSE PAS LA FACE, ON NE COMPTE PAS SA CONTRIBUTION
!   ATTENTION: ON CONSIDERE QUE C'EST LE CAS POUR TOUS LES T_ij 
                  if(flag==0) DGW%Lo(i) = .false. 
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
                var = 'T'//itoaF95(l)
                var = trim(var)//itoaF95(m)
!     ON CHERCHE LES VALEURS DE W DES ELEMENTS PARTAGEANT UNE FACE 
!     CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT
!     indWCorrespondant => MI(1:D,1:elNbFace)
                call getMeshFluxTable
     &               (
     &                DGW%MI1(1:DW,1:elNbFace), MD, var, e, elNbFace,   
     &                DW, DGW%MI(1:DW,1:elNbFace), err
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

! ON PROJETTE LE GRADIENT DANS L^2. 
! ATTENTION : LORS DE L'ASSEMBLAGE, ON REFORME GAMMA(U)!  
!             (VOIR FORMULATION!)
      do i = 1, 3
        do j = 1, 3
          call L2Projection
     &         (
     &          nbQuad3D, weight3D, GradVk3D(i,j,1:nbQuad3D), DW,  
     &          PhiW3D, DGW%TC(i,j,1:DW), err
     &          )
        enddo
      enddo

!   ON MARQUE LE OUTFLOW
      j = 1
      do i = 1, elNbFace
        if(.not. DGW%Lo(i))then
          eA = Neighbor(e,i,1)
          if(eA /= 0)then
              OUTFLOW(j) = eA
              j = j + 1
            endif
        endif
      enddo
      return
      end subroutine DGAssemblySetUpViscoelasticEC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblySetUpViscoelasticLC
     &           (
     &           DGW, MD, NITij, e, elNbFace, elNbFaceVert, elNbVert, 
     &           elNbEdge, elFaceGraph, TagFace, elVert, Neighbor, DW, 
     &           DV, W, V, PhiW3D, GradVk3D, nbQuad3D,    
     &           weight3D, WNI2D, VNI2D, nbQuad2D, weight2D, Quad2D,    
     &           SOL, time, etaVDDL1, epsVDDL1, lambdaVDDL1, alphaVDDL1, 
     &           etaVk1, epsVk1, lambdaVk1, alphaVk1, OUTFLOW, err
     &           )
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)            :: DGW
      type(MeshData), intent(in)                      :: MD
      type(NodalInterp), intent(in)                   :: NITij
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
      double precision, dimension(:,:), intent(in)    :: PhiW3D
      double precision, dimension(:,:,:), intent(in)  :: GradVk3D
      integer, intent(in)                             :: nbQuad3D
      double precision, dimension(:), intent(in)      :: weight3D
      type(NodalInterp), intent(inout)                :: WNI2D
      type(NodalInterp), intent(inout)                :: VNI2D
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: weight2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(in)      :: SOL
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(in)      :: etaVDDL1
      double precision, dimension(:), intent(in)      :: epsVDDL1
      double precision, dimension(:), intent(in)      :: lambdaVDDL1
      double precision, dimension(:), intent(in)      :: alphaVDDL1
      double precision, dimension(:), intent(in)      :: etaVk1
      double precision, dimension(:), intent(in)      :: epsVk1
      double precision, dimension(:), intent(in)      :: lambdaVk1
      double precision, dimension(:), intent(in)      :: alphaVk1
      integer, dimension(:), intent(inout)            :: OUTFLOW
      integer, intent(inout)                          :: err
      
!     VARIABLE(S)
      integer, dimension(4), parameter         :: NodExclu = (/4,3,1,2/)
      integer, dimension(6,4)                  :: FaceNod 
      integer, dimension(3,3)                  :: offSet
      double precision, dimension(3,3)         :: MVP
      double precision, dimension(3)           :: VVP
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
      integer                                  :: nbDOFTij
      integer                                  :: a
      double precision, dimension(3,3)         :: bkcup
      integer                                  :: flag

!     INITIALISATION DU FLAG
      flag = 0
      
!     ON CONSTRUIT LA TABLE DE CORRESPONDANCE ENTRE LES FACES ET NOEUDS
      FaceNod(1:6,1) = (/1,2,3,5,6,7/)
      FaceNod(1:6,2) = (/1,2,4,5,8,9/)
      FaceNod(1:6,3) = (/2,3,4,6,9,10/)
      FaceNod(1:6,4) = (/1,3,4,8,7,10/)

!     ACQUISITION DU NOMBRE DE DDL POUR UN Tij
      nbDOFTij = getMeshVarNbDOF(MD, 'T11', err)
!     ON TROUVE LES COORDONNEES DES NOEUDS DISCONTINUS AU SENS DE DG 
!     DANS L'ELEMENT
      do i = 1, DW
        call DZEROS(3, DGW%MC(1:3,i))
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
        call DZEROS(3, DGW%W3(1:3))  
! ON PARCOURT TOUTES LES COMPOSANTES DU TENSEUR
        do l = 1, 3
          do m = l, 3
            call DZEROS(DW, DGW%M2(l,m,1:DW,i))
          enddo
        enddo
        do j = 1, nbFaceNod 
          p = DGW%W5(j)
! ON INITIALISE A FAUX LA TABLE DE CONVERSION
          DGW%W7(j) = .false.
!   ON ATTRIBUE LES VALEURS DE T_ij INITIALEMENT SUR LA FACE
!       ( Wmoins => M2(1:3,1:3,1:D,elNbFace) )
          do l = 1, 3
            do m = l, 3
              DGW%M2(l,m,p,i) = W(l,m,p)
            enddo
          enddo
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
!   MARQUE LE POINT
              DGW%W7(j) = .true.
              do l = 1, 3
                do m = l,3
                  var = 'T'//itoaF95(l)
                  var = trim(var)//itoaF95(m)
                  call DGBoundaryCdn
     &                 (
     &                 var, DGW%M2(l,m,1:DW,i), TagFace(e,i), flag,
     &                 DGW%MC(1:3,p), p, time
     &                 )
                  DGW%M2(m,l,1:DW,i) = DGW%M2(l,m,1:DW,i)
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
                var = 'T'//itoaF95(l)
                var = trim(var)//itoaF95(m)
!     ON CHERCHE LES VALEURS DE W DES ELEMENTS PARTAGEANT UNE FACE 
!     CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT
!     indWCorrespondant => MI(1:D,1:elNbFace)
                call getMeshFluxTable
     &               (
     &                DGW%MI1(1:DW,1:elNbFace), MD, var, e, elNbFace,   
     &                DW, DGW%MI(1:DW,1:elNbFace), err
     &               )
                do j = 1, nbFaceNod 
                  p = DGW%W5(j)
!                   ind = DGW%MI1(p,i)+ nbDOFTij*offSet(l,m)
                  DGW%M2(l,m,p,i) = SOL(ind)
                  DGW%M2(m,l,p,i) = SOL(ind)
                enddo
              enddo
            enddo
          endif

! ON CALCULE C ET S SUR CHAQUE DDL DE LA FACE i QUI SONT DES CONDITIONS 
! FRONTIERES UNIQUEMENT!!!!!
            do l = 1, nbFaceNod
              if(DGW%W7(l))then
                p = DGW%W5(l)
                call computeC
     &             (
     &             DGW%M2(1:3,1:3,p,i), etaVDDL1(p), lambdaVDDL1(p),
     &             DGW%LCW1(1:3,1:3), err
     &             ) 
   
                call DSYEV
     &           (
     &           'V', 'U', 3, DGW%LCW1(1:3,1:3), 3, DGW%LCV1(1:3), 
     &           DGW%LCW(1:10,1:10), 10, err
     &           )


                if(err/=0)then
                  err = FAILURE()
                  call WriteErrMessage
     &               (
     &                err,'DGAssemblySetUpViscoelasticLC'
     &               )
                  return
                endif

                if(DGW%LCV1(1)<=0.0d0 .or. DGW%LCV1(2)<=0.0d0 .or. 
     &                                           DGW%LCV1(3)<=0.0d0)then

                  err = FAILURE()
                  call WriteErrMessage
     &               (
     &                err,
     &         'Valeur propre <=0 dans DGAssemblySetUpViscoelasticLC 2'
     &               )
                  return
                endif
   
!     CALCUL DE S
                call computeS
     &           (
     &           DGW%LCW1(1:3,1:3),DGW%LCV1(1:3),DGW%M2(1:3,1:3,p,i), 
     &           err
     &           ) 
              endif
            enddo           
        endif
      enddo

! PROJECTION DU TERME SOURCE DANS L2
      do i = 1, 3
        do j = 1, 3
          call L2Projection
     &         (
     &          nbQuad3D, weight3D, GradVk3D(i,j,1:nbQuad3D), DW,  
     &          PhiW3D, DGW%LCM(i,j,1:DW), err
     &         )      
        enddo
      enddo
!     CALCUL DU TERME SOURCE A CHAQUE POINT DE GAUSS
!     INTERPOLATION DE T AU POINT DE GAUSS
      call TensInterpNI(NITij, W, DGW%diffS, err)

!     INTERPOLATION DE LA PROJECTION DU GRAD DANS L2
      call TensInterpNI
     &     (
     &     NITij, DGW%LCM(1:3,1:3,1:DW), 
     &     DGW%LCGRtUR(1:3,1:3,1:nbQuad3D), err
     &     )

!     CALCUL DES VALEURS ET DES VECTEURS PROPRES DE W
!     DGW%LCM(1:3,1:3,i) => orthogonal tensor : R
!     DGW%LCV(1:3,i)     => diagonal tensor   : delta
      do k = 1, nbQuad3D 
        MVP(1:3,1:3) = DGW%diffS(1:3,1:3,k)
        call DSYEV
     &       (
     &        'V', 'U', 3, MVP(1:3,1:3), 3, VVP(1:3), 
     &         DGW%LCW(1:10,1:10), 10, err
     &       )
        VVP(1) = exp(VVP(1))
        VVP(2) = exp(VVP(2))
        VVP(3) = exp(VVP(3))
        if(err/=0)then
          err = FAILURE()
          call WriteErrMessage(err,'DGAssemblySetUpViscoelasticLC')
          return
        endif
! CALCUL DE diffS
        call computeDiffS
     &           (
     &             DW, DGW%diffS(1:3,1:3,k), MVP(1:3,1:3), 
     &             VVP(1:3), DGW%LCGRtUR(1:3,1:3,k), epsVk1(k), 
     &             lambdaVk1(k), alphaVk1(k), err
     &           )
      enddo

!   ON MARQUE LE OUTFLOW
      j = 1
      do i = 1, elNbFace
        if(.not. DGW%Lo(i))then
          eA = Neighbor(e,i,1)
          if(eA /= 0)then
            OUTFLOW(j) = eA 
            j = j + 1
          endif
        endif
      enddo
      return
      end subroutine DGAssemblySetUpViscoelasticLC
! !======================================================================!
! !                                                                      !
! !======================================================================!
      subroutine DGAssemblySetUpTransport
     &           (
     &           DGW, MD, e, elNbFace, elNbFaceVert, elNbVert, elNbEdge,
     &           elFaceGraph, TagFace, elVert, Neighbor, DW,
     &           DV, W, V, WNI2D, VNI2D, nbQuad2D, weight2D, Quad2D, 
     &           SOL, time, OUTFLOW, err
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
      double precision, dimension(:), intent(in)      :: W
      double precision, dimension(:), intent(in)      :: V
      type(NodalInterp), intent(inout)                :: WNI2D
      type(NodalInterp), intent(inout)                :: VNI2D
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: weight2D
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(in)      :: SOL
      double precision, intent(in)                    :: time
      integer, dimension(:), intent(inout)            :: OUTFLOW
      integer, intent(inout)                          :: err
      
!     VARIABLE(S)
      integer, dimension(4), parameter         :: NodExclu = (/4,3,1,2/)
      integer, dimension(6,4)                  :: FaceNod 
      integer                                  :: i
      integer                                  :: j
      integer                                  :: k
      integer                                  :: p
      integer                                  :: eA
      integer                                  :: ind
      double precision, dimension(:,:),pointer :: PhiW2Di
      integer                                  :: nbFaceNod
      character(len=5)                         :: var
      integer                                  :: a
      integer                                  :: flag
!     INITIALISATION DU FLAG
      flag = 0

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
        call DZEROS(3, DGW%MC(1:3,i)) 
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
     &           DGW%MI1(1:DW,1:elNbFace), MD, var, e, elNbFace, DW,  
     &           DGW%MI(1:DW,1:elNbFace), err
     &           )

      do i = 1, elNbFace
!     INITIALISATION
        DGW%W5(1:nbFaceNod) = FaceNod(:,i)
        call DZEROS(DW, DGW%M1(1:DW,i))
        call DZEROS(3, DGW%W3(1:3))  
        do j = 1, nbFaceNod 

          p = DGW%W5(j)
!   ON ATTRIBUE LES VALEURS DE F INITIALEMENT SUR LA FACE
!       ( Wmoins => M1(1:D,elNbFace) )
          DGW%M1(p,i) = W(p)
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
              call DGBoundaryCdn
     &             (
     &             var, DGW%M1(1:DW,i), TagFace(e,i), flag,  
     &             DGW%MC(1:3,p), p, time
     &             )
            enddo
!   SI ON N'IMPOSE PAS LA FACE, ON NE COMPTE PAS SA CONTRIBUTION
            if(flag==0) DGW%Lo(i) = .false. 
          else
!   CHERCHE LES NOEUDS CORRESPONDANTS SUR L'ELEMENT ANALOGUE
            do j = 1, nbFaceNod 
              p = DGW%W5(j)
              ind = DGW%MI(p,i)
              DGW%M1(p,i) = SOL(ind)
            enddo
          endif
        endif
      enddo
!   ON MARQUE LE OUTFLOW
      j = 1
      do i = 1, elNbFace
        if(.not. DGW%Lo(i))then
          eA = Neighbor(e,i,1)
          if(eA /= 0)then
            OUTFLOW(j) = eA
            j = j + 1
          endif
        endif
      enddo
      return
      end subroutine DGAssemblySetUpTransport
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblyTr
     &           (
     &           DGW, D, elNbFace, nbQuad3D, weight3D, Jac3D, nbQuad2D,
     &           weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D, W, 
     &           unsteady, cj, dWdt, err
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!        W LA VARIABLE D'INTERET (POUR L EQUATION DE TRANSPORT
!        V = U ET W = F).
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)                               :: D
      integer, intent(in)                               :: elNbFace
      integer, intent(in)                               :: nbQuad3D
      double precision, dimension(:), intent(in)        :: weight3D
      double precision, intent(in)                      :: Jac3D
      integer, intent(in)                               :: nbQuad2D
      double precision, dimension(:), intent(in)        :: weight2D
      double precision, dimension(:,:), intent(in)      :: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      double precision, dimension(:,:,:), intent(in)    :: GradPhiW
      double precision, dimension(:,:), intent(in)      :: PhiW3D
      double precision, dimension(:), intent(in)        :: W
      logical, intent(in)                               :: unsteady
      double precision, intent(in)                      :: cj
      double precision, dimension(:), intent(in)        :: dWdt
      integer, intent(inout)                            :: err

!     VARIABLE(S)
      integer                                           :: i
      integer                                           :: k    
      integer                                           :: n
      
!     MISE A ZERO DU RHS ET DE LA MATRICE 
      call DZEROS(D, DGW%RHS(1:D))
  
      do n = 1, D
        call DZEROS(D, DGW%Mat(1:D,n))
      enddo

      do n = 1, D
        call DZEROS(D, DGW%W1(1:D))
        call DZEROS(D, DGW%W2(1:D))

        do k = 1, nbQuad3D
!   INTEGRATION DE (U*GRAD)Phi_i*Phi_j
          DGW%W1(1:D) = 
     &    DGW%W1(1:D) +
     &    (
     &     Vk3D(1,k)*GradPhiW(n,1,k) +
     &     Vk3D(2,k)*GradPhiW(n,2,k) +
     &     Vk3D(3,k)*GradPhiW(n,3,k)
     &    )*weight3D(k)*PhiW3D(1:D,k)
     
!       INTEGRATION DE (GRAD*U)Phi_i*Phi_j
!     DGW%W1(1:D) = 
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
          DGW%W2(1:D)        = DGW%W2(1:D)*abs(Jac3D)
          DGW%Mat(1:D, n)   = DGW%Mat(1:D, n) + DGW%W2(1:D)*cj
          DGW%RHS(1:D)      = DGW%RHS(1:D) - DGW%W2(1:D)*dWdt(n)
        endif

        do i = 1, elNbFace
   
          call DZEROS(D, DGW%W1(1:D))
     
          if(DGW%Lo(i))then
            do k = 1, nbQuad2D
!   INTEGRATION DE -(U*n)Phi_i*Phi_j
              DGW%W1(1:D) = 
     &        DGW%W1(1:D) -
     &        (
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
      end subroutine DGAssemblyTr
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblyVEC
     &           (
     &           DGW, D, elNbFace, nbQuad3D, weight3D, Jac3D, 
     &           nbQuad2D, weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D,  
     &           W, unsteady, cj, dWdt, etaVk1, epsVk1, lambdaVk1, 
     &           alphaVk1, lambdaVk1_2D, AdimCoeff, Model, err
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!            W LA VARIABLE D'INTERET (POUR LES EQUATIONS VISCOELASTIQUES
!            V = U ET W = T_ij.
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)                               :: D
      integer, intent(in)                               :: elNbFace
      integer, intent(in)                               :: nbQuad3D
      double precision, dimension(:), intent(in)        :: weight3D
      double precision, intent(in)                      :: Jac3D
      integer, intent(in)                               :: nbQuad2D
      double precision, dimension(:), intent(in)        :: weight2D
      double precision, dimension(:,:), intent(in)      :: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      double precision, dimension(:,:,:), intent(in)    :: GradPhiW
      double precision, dimension(:,:), intent(in)      :: PhiW3D
      double precision, dimension(:,:,:), intent(in)    :: W
      logical, intent(in)                               :: unsteady
      double precision, intent(in)                      :: cj
      double precision, dimension(:,:,:), intent(in)    :: dWdt
      double precision, dimension(:), intent(in)        :: etaVk1
      double precision, dimension(:), intent(in)        :: epsVk1
      double precision, dimension(:), intent(in)        :: lambdaVk1
      double precision, dimension(:), intent(in)        :: alphaVk1
      double precision, dimension(:,:), intent(in)      :: lambdaVk1_2D
      double precision, dimension(:), intent(in)        :: AdimCoeff
      character(len=*), intent(in)                      :: Model
      integer, intent(inout)                            :: err

!     VARIABLE(S)
      integer                                           :: i
      integer                                           :: j
      integer                                           :: n
      integer                                           :: k
      integer                                           :: l
      integer                                           :: m
      double precision                                  :: f
      integer                                           :: indI 
      integer                                           :: indJ
      integer                                           :: indL
      integer                                           :: indM
      integer                                           :: indN
      integer                                           :: indR1
      integer                                           :: indR2
      integer                                           :: indR3
      integer                                           :: indU
      integer, dimension(3,3,11)                        :: mapping
      integer, dimension(6,2)                           :: mappingSol

!     MAPPING POUR DISTRIBUER LES BLOCS DE MATRICE ELEMENTAIRE DANS LA 
!     MATRICE GLOBALE LOCALE :
!       EX: POUR T_11,
!           mapping(1,1,1)     => INDICE POUR LE BLOC CONCERNANT T_11
!           mapping(1,1,2)     => INDICE POUR LES COMPOSANTES DU CHAMP 
!                                 DE VITESSE DE LAMBDA(GRAD(U))T_ij
!           mapping(1,1,3)     => INDICE POUR LES COMPOSANTES DU CHAMP 
!                                 DE VITESSE DE LAMBDA*T_ij(GRAD(U))^t
!           mapping(1,1,4:6)   => INDICE POUR LES POSITIONS DE
!                                 LAMBDA(GRAD(U))T_ij
!           mapping(1,1,7:9)   => INDICE POUR LES POSITIONS DE
!                                 LAMBDA*T_ij(GRAD(U))^t
!           mapping(1,1,10:11) => INDICE POUR LES COMPOSANTES DU CHAMP 
!                                 DE VITESSE DE ETA(GRAD(U)+GRAD(U)^t)
      mapping(1,1,1:11) = (/1,1,1,1,2,3,1,2,3,10,10/)
      mapping(1,2,1:11) = (/2,1,4,2,4,5,1,2,3,11,13/)
      mapping(1,3,1:11) = (/3,1,7,3,5,6,1,2,3,12,16/)
      mapping(2,2,1:11) = (/4,4,4,2,4,5,2,4,5,14,14/)
      mapping(2,3,1:11) = (/5,4,7,3,5,6,2,4,5,15,17/)
      mapping(3,3,1:11) = (/6,7,7,3,5,6,3,5,6,18,18/)
      mapping(2,1,1:11) = (/0,0,0,0,0,0,0,0,0,0,0/)
      mapping(3,1,1:11) = (/0,0,0,0,0,0,0,0,0,0,0/)
      mapping(3,2,1:11) = (/0,0,0,0,0,0,0,0,0,0,0/)

      mappingSol(1,1:2) = (/1,1/)
      mappingSol(2,1:2) = (/1,2/)
      mappingSol(3,1:2) = (/1,3/)
      mappingSol(4,1:2) = (/2,2/)
      mappingSol(5,1:2) = (/2,3/)
      mappingSol(6,1:2) = (/3,3/)
      
!     MISE A ZERO DU RHS ET DE LA MATRICE 
      call DZEROS(6*D, DGW%RHS(1:6*D))
      do n = 1, 6*D
        call DZEROS(6*D, DGW%Mat(1:6*D,n))
      enddo

      do n = 1, D
        call DZEROS(D, DGW%W1(1:D))
        call DZEROS(D, DGW%W2(1:D))
        
        do i = 1, 24
          call DZEROS(D,DGW%M1(i,1:D))
        enddo

        do k = 1, nbQuad3D

!       INTEGRATION DE LAMBDA(U*GRAD)Phi_i*Phi_j 
          DGW%W1(1:D) = 
     &    DGW%W1(1:D) +
     &    (
     &     Vk3D(1,k)*GradPhiW(n,1,k) +
     &     Vk3D(2,k)*GradPhiW(n,2,k) +
     &     Vk3D(3,k)*GradPhiW(n,3,k)
     &    )*lambdaVk1(k)*AdimCoeff(17)*weight3D(k)*PhiW3D(1:D,k)

!   INTEGRATION DE (MODELE)Phi_i*Phi_j 
!   EX.: POUR PHAN-TIEN-TANNER, (1+lambda*eps*tr(T)/eta)Phi_i*Phi_j
!   ATTENTION : POUR GEISEKUS, IL Y A UNE DEUXIEME PARTIE! VOIR PLUS BAS
          f = compute_ModelEC
     &           (
     &           Model, epsVk1(k), lambdaVk1(k), etaVk1(k), alphaVk1(k),
     &           W(1:3,1:3,k), err
     &           )
          DGW%W1(1:D) = 
     &    DGW%W1(1:D) +
     &    ( f )*AdimCoeff(16)*weight3D(k)*PhiW3D(n,k)*PhiW3D(1:D,k)
!           DGW%W1(1:D) = 
!      &    DGW%W1(1:D) +
!      &    (
!      &     1.0d0 + (lambdaVk1(k)*epsVk1(k)/etavk1(k))*
!      &     (W(1,1,k) + W(2,2,k) + W(3,3,k))
!      &    )*AdimCoeff(16)*weight3D(k)*PhiW3D(n,k)*PhiW3D(1:D,k)
!                 DGW%W1(1:D) = 
!      &    DGW%W1(1:D) +
!      &    (
!      &     exp((lambdaVk1(k)*epsVk1(k)/etavk1(k))*
!      &     (W(1,1,k) + W(2,2,k) + W(3,3,k)))
!      &    )*AdimCoeff(16)*weight3D(k)*PhiW3D(n,k)*PhiW3D(1:D,k)

!   INTEGRATION DE LAMBDA*GRAD(U)*Phi_i*Phi_j
!   ATTENTION : IL Y A UN MOINS DANS LA FORMULATION PARTIE AVEC 
!               L'INCONNU COURANT: IL FAUDRA EN TENIR COMPTE DANS 
!               L'ASSEMBLAGE. POUR LE MOMENT, ON CALCULE SEULEMENT LES 
!               BLOCS SANS TENIR COMPTE DU SIGNE
!     MATRICE DE STOCKAGE DES LAMBDA GRAD(U)*Phi_i*Phi_j
!     LAMBDA GRAD(U)*Phi_i*Phi_j => DGW%M1(1:9,1:D) = 
!          lambda * [u_x u_y u_z v_x v_y v_z w_x w_y w_z]Phi_i*Phi_j
!   INTEGRATION DE ETA*GRAD(U)*Phi_j
!    ADIMCOEFF ETA GRAD(U)*Phi_j  => DGW%M1(10:18,1:D) = 
!    AdimCoeff * eta * [u_x u_y u_z v_x v_y v_z w_x w_y w_z]*Phi_j
!   INTEGRATION DE ALPHA*LAMBDA/ETA*T_ij^2 (POUR LE MODELE DE GEiKEt)
!     => ALPHA*LAMBDA/ETA Tij Phi_i*Phi_j => DGW%M1(19:24,1:D)
          do i = 1, 3
            do j = 1, 3
              indL = mapping(i,j,1) + 18
              DGW%M1((i-1)*3+j,1:D) =
     &        DGW%M1((i-1)*3+j,1:D) +
     &        lambdaVk1(k)*GradVk3D(i,j,k)*weight3D(k)*PhiW3D(n,k)*
     &        PhiW3D(1:D,k)
              DGW%M1((i-1)*3+j+9,1:D) =
     &        DGW%M1((i-1)*3+j+9,1:D) +
     &        etaVk1(k)*AdimCoeff(20)*DGW%TC(i,j,n)*weight3D(k)*
     &        PhiW3D(n,k)*PhiW3D(1:D,k) 
              DGW%M1(indL,1:D) =
     &        DGW%M1(indL,1:D) +
     &        (alphaVk1(k)*lambdaVk1(k)/etaVk1(k))*AdimCoeff(21)*
     &        W(i,j,k)*weight3D(k)*PhiW3D(1:D,k) 
            enddo
          enddo

          if(unsteady)then
            DGW%W2(1:D) =
     &      DGW%W2(1:D) +
     &      AdimCoeff(15)*lambdaVk1(k)*PhiW3D(n,k)*weight3D(k)*
     &      PhiW3D(1:D,k)
          endif
   
        enddo

        DGW%W1(1:D)         = DGW%W1(1:D)*abs(Jac3D)
        DGW%M1(1:24,1:D)    = DGW%M1(1:24,1:D)*abs(Jac3D)

        do i = 1, 3
          do j = i,3
!           LES BLOCS SUR LA DIAGONALE
!           (i.e. LAMBDA(U*GRAD)Phi_i*Phi_j et (MODELE)Phi_i*Phi_j )
            indL = 1+(mapping(i,j,1)-1)*D
            indN = n + (mapping(i,j,1)-1)*D
            indU = D + indL - 1
            indR1 = mapping(i,j,10)
            indR2 = mapping(i,j,11)
            indR3 = mapping(i,j,1) + 18
            DGW%Mat(indL:indU,indN)  = DGW%Mat(indL:indU,indN) + 
     &                                 DGW%W1(1:D) + DGW%M1(indR3,1:D)
            DGW%RHS(indL:indU)       = DGW%RHS(indL:indU) -
     &                                 DGW%W1(1:D)*W(i,j,n) +
     &                                 DGW%M1(indR1,1:D) + 
     &                                 DGW%M1(indR2,1:D) -
     &                                 DGW%M1(indR3,1:D)*W(i,j,n)

            if(unsteady)then
              DGW%W2(1:D)            = DGW%W2(1:D)*abs(Jac3D)
              DGW%Mat(indL:indU,indN)= DGW%Mat(indL:indU,indN) + 
     &                                 DGW%W2(1:D)*cj
              DGW%RHS(indL:indU)     = DGW%RHS(indL:indU) -
     &                                 DGW%W2(1:D)*dWdt(i,j,n)
            endif

!           LES AUTRES BLOCS
            do l = 1, 3
!           LAMBDA GRAD(U)*Phi_i*Phi_j
              indI = mappingSol(mapping(i,j,3+l),1)
              indJ = mappingSol(mapping(i,j,3+l),2)
              indM = mapping(i,j,2)+l-1
              indN = n + (mapping(i,j,3+l)-1)*D 
              DGW%Mat(indL:indU,indN) = DGW%Mat(indL:indU,indN) - 
     &                                  AdimCoeff(18)*DGW%M1(indM,1:D)
              DGW%RHS(indL:indU)      = DGW%RHS(indL:indU) + 
     &                     AdimCoeff(18)*DGW%M1(indM,1:D)*W(indI,indJ,n)

!           LAMBDA Phi_i*Phi_j*GRAD(U)^t
              indI = mappingSol(mapping(i,j,6+l),1)
              indJ = mappingSol(mapping(i,j,6+l),2)
              indM = mapping(i,j,3)+l-1
              indN = n + (mapping(i,j,6+l)-1)*D 
              DGW%Mat(indL:indU,indN) = DGW%Mat(indL:indU,indN) -
     &                                  AdimCoeff(19)*DGW%M1(indM,1:D)
              DGW%RHS(indL:indU)      = DGW%RHS(indL:indU) +
     &                     AdimCoeff(19)*DGW%M1(indM,1:D)*W(indI,indJ,n)
            enddo
          enddo
        enddo

        do m = 1, elNbFace
   
          call DZEROS(D, DGW%W1(1:D))
     
          if(DGW%Lo(m))then

            do k = 1, nbQuad2D
!   INTEGRATION DE -(U*n)Phi_i*Phi_j
              DGW%W1(1:D) = 
     &        DGW%W1(1:D) -
     &        (
     &        DGW%T(1,k,m)*DGW%M(4,m) +
     &        DGW%T(2,k,m)*DGW%M(5,m) +
     &        DGW%T(3,k,m)*DGW%M(6,m)
     &        )*AdimCoeff(17)*lambdaVk1_2D(m,k)*weight2D(k)*
     &        DGW%T(4+n-1,k,m)*DGW%T(4:4+D-1,k,m) 
!      &        )*AdimCoeff(17)*lambdaVk1(k)*weight2D(k)*
!      &        DGW%T(4+n-1,k,m)*DGW%T(4:4+D-1,k,m) 
! IL FAUT LAMBDAVK1 AU POINT DE GAUSS 2D
            enddo

            DGW%W1(1:D)     = DGW%W1(1:D)*abs(DGW%W4(m)) 
!           INSERTION DANS LA MATRICE GLOBALE LOCALE
!           LES BLOCS SUR LA DIAGONALE
            do i = 1, 3
              do j = i,3  

                indL = 1+(mapping(i,j,1)-1)*D
                indN = n + (mapping(i,j,1)-1)*D
                indU = D + indL - 1   
                DGW%Mat(indL:indU,indN)  = DGW%Mat(indL:indU,indN) + 
     &                                     DGW%W1(1:D)    
       
                DGW%RHS(indL:indU)       = DGW%RHS(indL:indU)
     &            - DGW%W1(1:D)*W(i,j,n) 
     &            + DGW%W1(1:D)*DGW%M2(i,j,n,m)

              enddo
            enddo
          endif
        enddo    
      enddo

      err = OK()
      return
      end subroutine DGAssemblyVEC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGAssemblyVLC
     &           (
     &           DGW, D, elNbFace, nbQuad3D, weight3D, Jac3D, 
     &           nbQuad2D, weight2D, Vk3D, GradVk3D, GradPhiW, PhiW3D,  
     &           W, unsteady, cj, dWdt, etaVk1, epsVk1, lambdaVk1, 
     &           alphaVk1, lambdaVk1_2D, AdimCoeff, Model, err
     &           )
! ATTENTION: ON NOTE V LE CHAMP DE VITESSE OU CE QUI FAIT OFFICE DE ET
!            W LA VARIABLE D'INTERET (POUR LES EQUATIONS VISCOELASTIQUES
!            V = U ET W = T_ij.
      implicit none 
!     ARGUMENT(S)
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)                               :: D
      integer, intent(in)                               :: elNbFace
      integer, intent(in)                               :: nbQuad3D
      double precision, dimension(:), intent(in)        :: weight3D
      double precision, intent(in)                      :: Jac3D
      integer, intent(in)                               :: nbQuad2D
      double precision, dimension(:), intent(in)        :: weight2D
      double precision, dimension(:,:), intent(in)      :: Vk3D
      double precision, dimension(:,:,:), intent(in)    :: GradVk3D
      double precision, dimension(:,:,:), intent(in)    :: GradPhiW
      double precision, dimension(:,:), intent(in)      :: PhiW3D
      double precision, dimension(:,:,:), intent(in)    :: W
      logical, intent(in)                               :: unsteady
      double precision, intent(in)                      :: cj
      double precision, dimension(:,:,:), intent(in)    :: dWdt
      double precision, dimension(:), intent(in)        :: etaVk1
      double precision, dimension(:), intent(in)        :: epsVk1
      double precision, dimension(:), intent(in)        :: lambdaVk1
      double precision, dimension(:), intent(in)        :: alphaVk1
      double precision, dimension(:,:), intent(in)      :: lambdaVk1_2D
      double precision, dimension(:), intent(in)        :: AdimCoeff
      character(len=*), intent(in)                      :: Model
      integer, intent(inout)                            :: err

!     VARIABLE(S)
      integer                                           :: i
      integer                                           :: j
      integer                                           :: n
      integer                                           :: k
      integer                                           :: l
      integer                                           :: m
      integer                                           :: indI 
      integer                                           :: indJ
      integer                                           :: indL
      integer                                           :: indM
      integer                                           :: indN
      integer                                           :: indR1
      integer                                           :: indR2
      integer                                           :: indU
      integer, dimension(3,3,11)                        :: mapping
      integer, dimension(6,2)                           :: mappingSol

!     MAPPING POUR DISTRIBUER LES BLOCS DE MATRICE ELEMENTAIRE DANS LA 
!     MATRICE GLOBALE LOCALE :
!       EX: POUR T_11,
!           mapping(1,1,1)     => INDICE POUR LE BLOC CONCERNANT T_11
!           mapping(1,1,2)     => INDICE POUR LES COMPOSANTES DU CHAMP 
!                                 DE VITESSE DE LAMBDA(GRAD(U))T_ij
!           mapping(1,1,3)     => INDICE POUR LES COMPOSANTES DU CHAMP 
!                                 DE VITESSE DE LAMBDA*T_ij(GRAD(U))^t
!           mapping(1,1,4:6)   => INDICE POUR LES POSITIONS DE
!                                 LAMBDA(GRAD(U))T_ij
!           mapping(1,1,7:9)   => INDICE POUR LES POSITIONS DE
!                                 LAMBDA*T_ij(GRAD(U))^t
!           mapping(1,1,10:11) => INDICE POUR LES COMPOSANTES DU CHAMP 
!                                 DE VITESSE DE ETA(GRAD(U)+GRAD(U)^t)
      mapping(1,1,1:11) = (/1,1,1,1,2,3,1,2,3,10,10/)
      mapping(1,2,1:11) = (/2,1,4,2,4,5,1,2,3,11,13/)
      mapping(1,3,1:11) = (/3,1,7,3,5,6,1,2,3,12,16/)
      mapping(2,2,1:11) = (/4,4,4,2,4,5,2,4,5,14,14/)
      mapping(2,3,1:11) = (/5,4,7,3,5,6,2,4,5,15,17/)
      mapping(3,3,1:11) = (/6,7,7,3,5,6,3,5,6,18,18/)
      mapping(2,1,1:11) = (/0,0,0,0,0,0,0,0,0,0,0/)
      mapping(3,1,1:11) = (/0,0,0,0,0,0,0,0,0,0,0/)
      mapping(3,2,1:11) = (/0,0,0,0,0,0,0,0,0,0,0/)

      mappingSol(1,1:2) = (/1,1/)
      mappingSol(2,1:2) = (/1,2/)
      mappingSol(3,1:2) = (/1,3/)
      mappingSol(4,1:2) = (/2,2/)
      mappingSol(5,1:2) = (/2,3/)
      mappingSol(6,1:2) = (/3,3/)
      
!     MISE A ZERO DU RHS ET DE LA MATRICE 
      call DZEROS(6*D, DGW%RHS(1:6*D))
      do n = 1, 6*D
        call DZEROS(6*D, DGW%Mat(1:6*D,n))
      enddo

      do n = 1, D
        call DZEROS(D, DGW%W1(1:D))
        call DZEROS(D, DGW%W2(1:D))
        do i = 1, 6
          call DZEROS(D, DGW%LCOlog(1:D,i))
        enddo

        do k = 1, nbQuad3D

!       INTEGRATION DE (U*GRAD)Phi_i*Phi_j 
          DGW%W1(1:D) = 
     &    DGW%W1(1:D) +
     &    (
     &     Vk3D(1,k)*GradPhiW(n,1,k) +
     &     Vk3D(2,k)*GradPhiW(n,2,k) +
     &     Vk3D(3,k)*GradPhiW(n,3,k)
     &    )*AdimCoeff(17)*weight3D(k)*PhiW3D(1:D,k)

!   INTEGRATION DE (R*(...)*R^t)*Phi_i*Phi_j
!           DGW%W3(1:D) = 
!      &    DGW%W3(1:D) +
!      &    AdimCoeff(20)*weight3D(k)*PhiW3D(n,k)*PhiW3D(1:D,k)
          do i = 1, 3
            do j = i, 3
              indL = mapping(i,j,1)
              DGW%LCOlog(1:D,indL) = 
     &        DGW%LCOlog(1:D,indL) +
     &        AdimCoeff(20)*weight3D(k)*DGW%diffS(i,j,k)*PhiW3D(1:D,k)
            enddo
          enddo

          if(unsteady)then
            DGW%W2(1:D) =
     &      DGW%W2(1:D) +
     &      AdimCoeff(15)*PhiW3D(n,k)*weight3D(k)*
     &      PhiW3D(1:D,k)
          endif
   
        enddo

        DGW%W1(1:D)         = DGW%W1(1:D)*abs(Jac3D)
        DGW%LCOlog(1:D,1:6) = DGW%LCOlog(1:D,1:6)*abs(Jac3D)


        do i = 1, 3
          do j = i,3
!           LES BLOCS SUR LA DIAGONALE
!           (i.e. LAMBDA(U*GRAD)Phi_i*Phi_j et (MODELE)Phi_i*Phi_j )
            indI = mapping(i,j,1)
            indL = 1+(mapping(i,j,1)-1)*D
            indN = n + (mapping(i,j,1)-1)*D
            indU = D + indL - 1
            indR1 = mapping(i,j,10)
            indR2 = mapping(i,j,11)
            DGW%Mat(indL:indU,indN)  = DGW%Mat(indL:indU,indN) + 
     &                                 DGW%W1(1:D)

            DGW%RHS(indL:indU)       = DGW%RHS(indL:indU) -
     &                                 DGW%W1(1:D)*W(i,j,n) +
     &                                 DGW%LCOLog(1:D,indI)

! ATTENTION : IL FAUT AJUSTER LE dSOLdt POUR QU'IL TIENNE EN CONSIDERATION LE CHANGEMENT DE VAR
            if(unsteady)then
              DGW%W2(1:D)            = DGW%W2(1:D)*abs(Jac3D)*cj
              DGW%Mat(indL:indU,indN)= DGW%Mat(indL:indU,indN) + 
     &                                 DGW%W2(1:D)
              DGW%RHS(indL:indU)     = DGW%RHS(indL:indU) -
     &                                 DGW%W2(1:D)*dWdt(i,j,n)
            endif
          enddo
        enddo

        do m = 1, elNbFace
   
          call DZEROS(D, DGW%W1(1:D))
     
          if(DGW%Lo(m))then

            do k = 1, nbQuad2D
!   INTEGRATION DE -(U*n)Phi_i*Phi_j 
              DGW%W1(1:D) = 
     &        DGW%W1(1:D) -
     &        (
     &        DGW%T(1,k,m)*DGW%M(4,m) +
     &        DGW%T(2,k,m)*DGW%M(5,m) +
     &        DGW%T(3,k,m)*DGW%M(6,m)
     &        )*AdimCoeff(17)*weight2D(k)*
     &        DGW%T(4+n-1,k,m)*DGW%T(4:4+D-1,k,m)  
! IL FAUT LAMBDAVK1 AU POINT DE GAUSS 2D
            enddo

            DGW%W1(1:D)     = DGW%W1(1:D)*abs(DGW%W4(m)) 
!           INSERTION DANS LA MATRICE GLOBALE LOCALE
!           LES BLOCS SUR LA DIAGONALE
            do i = 1, 3
              do j = i,3  

                indL = 1+(mapping(i,j,1)-1)*D
                indN = n + (mapping(i,j,1)-1)*D
                indU = D + indL - 1   
                DGW%Mat(indL:indU,indN)  = DGW%Mat(indL:indU,indN) + 
     &                                     DGW%W1(1:D)    
       
                DGW%RHS(indL:indU)       = DGW%RHS(indL:indU)
     &            - DGW%W1(1:D)*W(i,j,n)
     &            + DGW%W1(1:D)*DGW%M2(i,j,n,m)

              enddo
            enddo
          endif
        enddo    
      enddo

      err = OK()
      return
      end subroutine DGAssemblyVLC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGPOSTSOLVERTransport
     &           (
     &           ED, DGW, DW, W, elEdgeGraph, elNbEdge, idum, DGdSOL, 
     &           DGSOL, DGSOLTEMP, DGRHS, elNumbr, SOL, isTrSL, ResNRM2, 
     &           dSOLNRM2, SOLNRM2, dSOLNRMINF, err
     &           )
! ARGUMENTS
      type(ElementData), intent(in)                     :: ED       
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)                               :: DW
      double precision, dimension(:), intent(inout)     :: W 
      integer, dimension(:,:), intent(in)               :: elEdgeGraph
      integer, intent(in)                               :: elNbEdge
      integer, intent(inout)                            :: idum
      double precision, dimension(:), intent(inout)     :: DGdSOL
      double precision, dimension(:), intent(inout)     :: DGSOL 
      double precision, dimension(:), intent(inout)     :: DGSOLTEMP
      double precision, dimension(:), intent(inout)     :: DGRHS
      integer, dimension(:), intent(in)                 :: elNumbr 
      double precision, dimension(:), intent(inout)     :: SOL 
      logical, intent(in)                               :: isTrSL 
      double precision, intent(inout)                   :: ResNRM2
      double precision, intent(inout)                   :: dSOLNRM2
      double precision, intent(inout)                   :: SOLNRM2
      double precision, intent(inout)                   :: dSOLNRMINF
      integer, intent(inout)                            :: err

! VARIABLES 
      integer                                           :: iidum
      double precision                                  :: ddum
      character(len=5)                                  :: var

!     FONCTIONS
      double precision                                  :: DNRM2
      external                                          :: DNRM2
      logical                                           :: ISNAN

      var = 'F'
      iidum = idum + DW - 1

! ACTUALISE LA SOLUTION
      DGW%W1(1:DW) = DGSOLTEMP(idum:iidum)

!   APPLICATION DU SLOPE LIMITER
      if(isTrSL)then
        DGW%W1(1:DW) = DGSOLTEMP(idum:iidum)
        call slopeLimiter(DGW, DW, elEdgeGraph, ElnbEdge, err)
        DGdSOL(idum:iidum) = W(1:DW) - DGW%W1(1:DW)

      else    
!   CALCUL DE LA NORME DU RESIDU
        ddum = DNRM2(DW,DGRHS(idum:iidum),1)
        ResNRM2 = sqrt(ResNRM2**2.0d0+ddum**2.0d0)  
      endif

!   ACTUALISE LA SOLUTION W
!       DGSOL(idum:iidum) = DGW%W1(1:DW)
      W(1:DW) = DGW%W1(1:DW)

!   CALCUL DES NORMES
      dSOLNRM2 = 
     &       sqrt(dSOLNRM2**2.0d0+DNRM2(DW,DGdSOL(idum:iidum),1)**2.0d0) ! ATTENTION POUR AVOIR LE MEME P
      SOLNRM2 = 
     &       sqrt(SOLNRM2**2.0d0+DNRM2(DW,DGW%W1(1:DW),1)**2.0d0)
      DGW%W2(1)    = DNRMINF(DW, DGdSOL(idum:iidum))
      if(DGW%W2(1)>dSOLNRMINF) dSOLNRMINF = DGW%W2(1)
      
!   ON L'INSERE DANS SOL
      call putElVarCoef(ED, var, elNumbr, SOL, W(1:DW), err)

! ACTUALISE idum
      idum = idum + DW

      err = OK()
      return
      end subroutine DGPOSTSOLVERTransport
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGPOSTSOLVERViscoelastic
     &           (
     &           ED, DGW, DW, W, elEdgeGraph, elNbEdge, idum, DGdSOL, 
     &           DGSOL, DGSOLTEMP, DGRHS, elNumbr, SOL, isTrSL, ResNRM2, 
     &           dSOLNRM2, SOLNRM2, dSOLNRMINF, err
     &           )
! ARGUMENTS
      type(ElementData), intent(in)                     :: ED       
      type(NS3DDGWorkspace), intent(inout)              :: DGW
      integer, intent(in)                               :: DW
      double precision, dimension(:,:,:), intent(inout) :: W
      integer, dimension(:,:), intent(in)               :: elEdgeGraph
      integer, intent(in)                               :: elNbEdge
      integer, intent(inout)                            :: idum
      double precision, dimension(:), intent(inout)     :: DGdSOL
      double precision, dimension(:), intent(inout)     :: DGSOL 
      double precision, dimension(:), intent(inout)     :: DGSOLTEMP
      double precision, dimension(:), intent(inout)     :: DGRHS
      integer, dimension(:), intent(in)                 :: elNumbr 
      double precision, dimension(:), intent(inout)     :: SOL 
      logical, intent(in)                               :: isTrSL 
      double precision, intent(inout)                   :: ResNRM2
      double precision, intent(inout)                   :: dSOLNRM2
      double precision, intent(inout)                   :: SOLNRM2
      double precision, intent(inout)                   :: dSOLNRMINF
      integer, intent(inout)                            :: err

! VARIABLES 
      integer                                           :: i
      integer                                           :: j
      integer                                           :: iidum
      integer                                           :: indL
      integer                                           :: indU
      double precision                                  :: ddum
      integer, dimension(3,3)                           :: mapping
      character(len=5)                                  :: var

!     FONCTIONS
      double precision                                  :: DNRM2
      external                                          :: DNRM2
      logical                                           :: ISNAN

!     MAPPING DE LA POSITION DES COMPOSANTES DU TENSEUR DANS LE VECTEUR
!     SOLUTION GLOBALE LOCALE [T11 T12 T13 T22 T23 T33]
      mapping(1,1) = 1
      mapping(1,2) = 2
      mapping(1,3) = 3
      mapping(2,2) = 4
      mapping(2,3) = 5
      mapping(3,3) = 6
      mapping(2,1) = 0
      mapping(3,1) = 0
      mapping(3,2) = 0
      iidum = idum + DW - 1

! ACTUALISE LE TENSEUR
      do i = 1, 3
        do j = i, 3
          call DZEROS(DW,DGW%W1(1:DW))
          indL = idum + (mapping(i,j)-1)*DW
          indU = DW + indL - 1  
          DGW%W1(1:DW) = DGSOLTEMP(indL:indU)
!     APPLICATION DU SLOPE LIMITER
!           if(isVisSL)then 
!             call slopeLimiter(DGW, DW, elEdgeGraph, ElnbEdge, err)
!             DGdSOL(indL:indU) = W(i,j,1:DW) - DGW%W1(1:DW)
!           else    
! CALCUL DE LA NORME DU RESIDU
          ddum = DNRM2(DW,DGRHS(indL:indU),1)
          ResNRM2 = sqrt(ResNRM2**2.0d0 + ddum**2.0d0) 
!            endif

! ACTUALISE LA SOLUTION W
          W(i,j,1:DW) = DGW%W1(1:DW)

! CALCUL DES NORMES CONCERNANT LES COMPOSANTES DU TENSEUR
            SOLNRM2 = 
     &           sqrt(SOLNRM2**2.0d0+DNRM2(DW,DGW%W1(1:DW),1)**2.0d0)

! ON L'INSERE DANS SOL
                  var = 'T'//itoaF95(i)
                  var = trim(var)//itoaF95(j)
                  call putElVarCoef
     &                 (
     &                 ED, var, elNumbr, SOL, W(i,j,1:DW), err
     &                 )
   
        enddo
      enddo
! ACTUALISE idum
      idum = idum + 6*DW 
! CALCUL DES NORMES CONCERNANT LE SYSTEME GLOBAL
      dSOLNRM2 = 
     &        sqrt(dSOLNRM2**2.0d0+DNRM2(6*DW,DGdSOL(1:6*DW),1)**2.0d0) ! ATTENTION POUR AVOIR LE MEME P
      DGW%W2(1)    = DNRMINF(6*DW, DGdSOL(1:6*DW))
      if(DGW%W2(1)>dSOLNRMINF) dSOLNRMINF = DGW%W2(1)



      err = OK()
      return
      end subroutine DGPOSTSOLVERViscoelastic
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
      integer, intent(in)			                        :: D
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
!             umoy = 0.0d0
!             do j = 1, D
!               umoy = umoy + DGW%W1(j)
!             enddo
!             DGW%W1(1:D) = umoy/(D*1.0d0)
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
      end module NS3DDGToolsMod