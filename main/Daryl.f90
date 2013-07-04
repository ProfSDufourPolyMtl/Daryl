      program GECNL
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use IOStreamMod 
      use FEMSolverMod

      implicit none 

! VARIABLE(S)
      type(FEMData)                                      :: FEM
      integer                                            :: err 
      double precision                                   :: ti, tf

! HERE WE GO!
      write(IOS_STDOUT,*)
      write(IOS_STDOUT,*)

      call SplashScreen()

! INITIALISATION     
      call FEMInitialize(FEM, err)

! LANCEMENT DE LA SIMULATION (APOCALYPSE NOW!!!!!)
      call cpu_time(time=ti)

      call FEMSolve(FEM, err)

      call cpu_time(time=tf)
      call runtime('', ti, tf)

      write(IOS_STDOUT,*)
      if(err /= 0) stop

      write(IOS_STDOUT,'(a)') 'DESTRUCTION DU SOLVEUR'
      call FEMFinalize(FEM, err)
      if(err /= 0) stop

      write(IOS_STDOUT,*)
      write(IOS_STDOUT,'(a)') 'CIAO!'

      end program GECNL
