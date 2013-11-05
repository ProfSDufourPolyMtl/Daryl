		PROGRAM test
		use BlasAddonsMod
		implicit none
		double precision, dimension(4,4)    :: elMat
		double precision, dimension(4)      :: elRHS
		double precision, dimension(4)		:: eldSOL
		double precision, dimension(4,2)    :: maxlico
		integer 						    :: i
		integer								:: j
		integer 							:: nbPhiF = 4

		elMat(1,1) = 0.17622455173505006d-03
		elMat(1,2) = 0.31031129542957199d+02
		elMat(1,3) = 0.13977292558447201d+01
		elMat(1,4) = -.32148585481222362d+02
		elMat(2,1) = 0.93835813795089230d-04
		elMat(2,2) = 0.26261437139846445d-02
		elMat(2,3) = 0.17484960278961955d-01
		elMat(2,4) = -.10581807678665536d+01
		elMat(3,1) = 0.11727262531976225d-03
		elMat(3,2) = 0.18262926904222252d-02
		elMat(3,3) = 0.49587199561824285d-04
		elMat(3,4) = 0.18897288197737916d+01
		elMat(4,1) = 0.15382573429641004d-03
		elMat(4,2) = 0.70616976978437728d-03
		elMat(4,3) = 0.26862805478182743d-05
		elMat(4,4) = 0.54112885834885736d-04

		elRHS(1) = 0.1917157160789660d-03
		elRHS(2) = -0.6554654173151044d-06
		elRHS(3) = -0.1666277489259738d-03
		elRHS(4) = 0.3907287443448724d-03

		maxlico = 0.0d0
        do i = 1,nbPhiF
          do j = 1,nbPhiF
!           Verification pour les colonnes (D2 = maxlico(:,2))
            if(abs(elMat(i,j))>maxlico(i,2)) 
     &                                      maxlico(i,2)=abs(elMat(i,j))
!           Verification pour les lignes (D1 = maxlico(:,1))
            if(abs(elMat(i,j))>maxlico(j,1))
     &                                      maxlico(j,1)=abs(elMat(i,j))
          enddo
        enddo
! 2) Application sur elMat => inv(D1_hat)*elMat*inv(D2_hat) et sur
!    elRHS => inv(D1_hat)*elRHS   
        do i = 1,nbPhiF
          do j = 1,nbPhiF
            elMat(i,j) = elMat(i,j)/(sqrt(maxlico(i,2)*maxlico(j,1)))
          enddo
            elRHS(i) = elRHS(i)/sqrt(maxlico(i,1))
        enddo
! 3) Resolution locale
!           write(IOS_STDOUT,'(a)') 'ici'
!           write(IOS_STDOUT,'(i0)') size(eldSOL)
        call DLUFACTORIZE(nbPhiF, elMat, err)
        call DLUSOLVE(nbPhiF, elMat, eldSOL, elRHS, err)

		do i = 1, nbPhiF
			write(6,'(E23.16)') eldSOL(i)
	    enddo

		end program test