!This program solves the geodesic equations in a Schwarzschild metric for Non-Commutative(K-deformed) spacetime geometry.
!Written by Mr. Dilip Kumar dated 02.10.2023; modified_1: 05/October/2023; Modified_2: 07/October/2023.
!For Non-commutative spacetime geometry, the deformation parameter is consider as "a" in "kappa(k)" deformed spacetime.
!The deformed term is added into the code is exp**(-4*ak0) where ak0=0.01
!Program modified for multiparticles by Soma Sanyal 09/10/23

program GeodesicSolverRK4
  implicit none
  
! Constants
	real(8), parameter :: M = 1.0d0 
	real(8), parameter :: tau_step = 0.01d0 ! Time step h
	integer, parameter :: num_steps = 100000 ! Number of steps
!	real(8), parameter :: pi = 3.14159d0
	real(8), parameter :: e = 2.71828182d0
	real(8), parameter :: ak0 = 0.01d0
	integer, parameter :: k = 1000000	
!	integer, parameter :: n = 100	
! Variables
	real(8) :: tau(k), t(k), dt_dtau(k)
	real(8) :: r(k), dr_dtau(k)
	real(8) :: theta(k), dtheta_dtau(k)
	real(8) :: phi(k), dphi_dtau(k)
	real(8) :: k1_t(k), k2_t(k), k3_t(k), k4_t(k)
	real(8) :: k1_dt_dtau(k), k2_dt_dtau(k), k3_dt_dtau(k), k4_dt_dtau(k)
	real(8) :: k1_r(k), k2_r(k), k3_r(k), k4_r(k)
	real(8) :: k1_dr_dtau(k), k2_dr_dtau(k), k3_dr_dtau(k), k4_dr_dtau(k)
	real(8) :: k1_theta(k), k2_theta(k), k3_theta(k), k4_theta(k)
	real(8) :: k1_dtheta_dtau(k), k2_dtheta_dtau(k), k3_dtheta_dtau(k), k4_dtheta_dtau(k)
	real(8) :: k1_phi(k), k2_phi(k), k3_phi(k), k4_phi(k)
	real(8) :: k1_dphi_dtau(k), k2_dphi_dtau(k), k3_dphi_dtau(k), k4_dphi_dtau(k)
	integer :: i,j,n
        integer :: bin(15)
	real(8) :: X(k), Y(k), Z(k)
	real(8) :: num,pi,tmax
  
        do n = 1, 15
        bin(n) = 0
        enddo
! Initial conditions (for all the k particles)
! setting initial values of t, r, theta, phi
       pi = 4.*ATAN(1.d0)
       do j = 1, k
	tau(j) = 0.0d0
	t(j) = 0.0d0
	CALL random_number(num)			
	r(j) = 50.32050808d0*num 
	CALL random_number(num)
	theta(j) = 1.18531662d0*num
	CALL random_number(num)	
	phi(j) =  2.57d0*num			
    ! setting initial values of velocities correcsponding to t, r, theta, phi
       CALL random_number(num)	
	dt_dtau(j) = 1.0d0*num
	CALL random_number(num)			 
	dr_dtau(j) =  0.02886728d0*num
	CALL random_number(num)	
	dtheta_dtau(j) =  0.00824957d0*num
	CALL random_number(num)	
	dphi_dtau(j) = 0.01750001d0*(num)

!open(unit=11, file='spherical_deformed.dat', status='replace', action='write', form='formatted', iostat=i)
	
!open(unit=12, file='cartesian_deformed.dat', status='replace', action='write', form='formatted', iostat=i)
open(unit=20, file='deinitial_bin.dat', status='replace', action='write', form='formatted', iostat=i)
open(unit=40, file='definal_bin.dat', status='replace', action='write', form='formatted', iostat=i)
         if (t(j).eq.0.0d0) then
        ! Binning the data
          if (abs(r(j))>0.0.AND.abs(r(j))<4.0) then 
          bin(1) = bin(1) + 1
          else if (abs(r(j))>4.0.and.abs(r(j))<8.0) then
          bin(2) = bin(2) + 1      
          else if (abs(r(j))>8.0.and.abs(r(j))<12.0) then
          bin(3) = bin(3) + 1      
          else if (abs(r(j))>12.0.and.abs(r(j))<16.0) then
          bin(4) = bin(4) + 1      
          else if (abs(r(j))>16.0.and.abs(r(j))<20.0) then
          bin(5) = bin(5) + 1      
          else if (abs(r(j))>20.0.and.abs(r(j))<24.0) then
          bin(6) = bin(6) + 1      
          else if (abs(r(j))>24.0.and.abs(r(j))<28.0) then
          bin(7) = bin(7) + 1  
          else if (abs(r(j))>28.0.and.abs(r(j))<32.0) then
          bin(8) = bin(8) + 1      
          else if (abs(r(j))>32.0.and.abs(r(j))<36.0) then
          bin(9) = bin(9) + 1      
          else if (abs(r(j))>36.0.and.abs(r(j))<40.0) then
          bin(10) = bin(10) + 1      
          else if (abs(r(j))>40.0.and.abs(r(j))<44.0) then
          bin(11) = bin(11) + 1      
          else if (abs(r(j))>44.0.and.abs(r(j))<48.0) then
          bin(12) = bin(12) + 1
          else if (abs(r(j))>48.0.and.abs(r(j))<52.0) then
          bin(13) = bin(13) + 1
          else if (abs(r(j))>52.0.and.abs(r(j))<56.0) then
          bin(14) = bin(14) + 1 
          else 
          bin(15)=bin(15)+1 
          endif 
        endif  
      enddo 
        do n = 1, 15
        write(20,*) n,bin(n)
        enddo
!The bins need to be emptied so that they can be used again for a later time
        do n = 1, 15
        bin(n) = 0
        enddo
!Multiparticle loop 	
        do j = 1, k
! Time integration loop
        tmax = 0.0
30	do i = 1, num_steps
        if (theta(j).gt.pi)theta(j) = abs(theta(j) - pi)
        if (phi(j).gt.2.*pi) phi(j) = abs(phi(j) - 2.*pi)
	! Store the current values
	if (mod(i,100)==1) then
!	write(11, *) tau(j), t(j), r(j), theta(j), phi(j)
!	write(*, *)j, tau(j), t(j), r(j), theta(j),phi(j)

	X(j) = r(j) * cos(phi(j)) * sin(theta(j))	! Trajectory is plotted in cartesian co-ordinate. So, We consider X, Y, Z in terms of r, theta, phi.
	Y(j) = r(j) * sin(phi(j)) * sin(theta(j))
	Z(j) = r(j) * cos(theta(j))
	
!	write(12, *) tau(j), t(j), X(j), Y(j), Z(j)
	end if

! RK4 updates for all coordinates
	call geodesic_t(j,t(j), dt_dtau(j),r(j),dr_dtau(j),M,k1_t(j),k1_dt_dtau(j))
    	call geodesic_r(j,t(j), dt_dtau(j), r(j), dr_dtau(j), M, k1_r(j), k1_dr_dtau(j))
    	call geodesic_theta(j,theta(j), dtheta_dtau(j),r(j),dr_dtau(j), M, k1_theta(j), k1_dtheta_dtau(j))
    	call geodesic_phi(j,phi(j), dphi_dtau(j), r(j),dr_dtau(j),M,theta(j),dtheta_dtau(j),k1_phi(j),k1_dphi_dtau(j))
	
!Redefine the variables for the first step
        t(j) = t(j)+0.5d0*tau_step
        dt_dtau(j) = dt_dtau(j) + 0.5d0 * tau_step * k1_dt_dtau(j)
        r(j) =  r(j) + 0.5d0 * tau_step * k1_r(j)
        dr_dtau(j) = dr_dtau(j) + 0.5d0 * tau_step * k1_dr_dtau(j)
        theta(j) = theta(j) + 0.5d0* k1_theta(j)
        dtheta_dtau(j) = dtheta_dtau(j) + 0.5d0 * tau_step * k1_dtheta_dtau(j)
        phi(j) = phi(j) + 0.5d0* k1_phi(j)
        dphi_dtau(j) = dphi_dtau(j) + 0.5d0 * tau_step * k1_dphi_dtau(j)


	call geodesic_t(j,t(j), dt_dtau(j),r(j),dr_dtau(j),M,k2_t(j),k2_dt_dtau(j))
    	call geodesic_r(j,t(j), dt_dtau(j), r(j), dr_dtau(j), M, k2_r(j), k2_dr_dtau(j))
    	call geodesic_theta(j,theta(j), dtheta_dtau(j),r(j),dr_dtau(j), M, k2_theta(j), k2_dtheta_dtau(j))
    	call geodesic_phi(j,phi(j), dphi_dtau(j), r(j),dr_dtau(j),M,theta(j),dtheta_dtau(j),k2_phi(j),k2_dphi_dtau(j))

!Redefine the variables for the second step
        t(j) = t(j)+0.5d0*tau_step
        dt_dtau(j) = dt_dtau(j) + 0.5d0 * tau_step * k2_dt_dtau(j)
        r(j) =  r(j) + 0.5d0 * tau_step * k2_r(j)
        dr_dtau(j) = dr_dtau(j) + 0.5d0 * tau_step * k2_dr_dtau(j)
        theta(j) = theta(j) + 0.5d0* k2_theta(j)
        dtheta_dtau(j) = dtheta_dtau(j) + 0.5d0 * tau_step * k2_dtheta_dtau(j)
        phi(j) = phi(j) + 0.5d0* k2_phi(j)
        dphi_dtau(j) = dphi_dtau(j) + 0.5d0 * tau_step * k2_dphi_dtau(j)


	call geodesic_t(j,t(j), dt_dtau(j),r(j),dr_dtau(j),M,k3_t(j),k3_dt_dtau(j))
    	call geodesic_r(j,t(j), dt_dtau(j), r(j), dr_dtau(j), M, k3_r(j), k3_dr_dtau(j))
    	call geodesic_theta(j,theta(j), dtheta_dtau(j),r(j),dr_dtau(j), M, k3_theta(j), k3_dtheta_dtau(j))
    	call geodesic_phi(j,phi(j), dphi_dtau(j), r(j),dr_dtau(j),M,theta(j),dtheta_dtau(j),k3_phi(j),k3_dphi_dtau(j))



    
! Update the coordinates using weighted averages
	tau(j) = tau(j) + tau_step
	t(j) = t(j) + tau_step * (k1_t(j) + 2.0d0 * k2_t(j) + 2.0d0 * k3_t(j) + k4_t(j)) / 6.0d0
    	dt_dtau(j) = dt_dtau(j) + tau_step * (k1_dt_dtau(j) + 2.0d0 * k2_dt_dtau(j) + 2.0d0 * k3_dt_dtau(j) + k4_dt_dtau(j)) / 6.0d0
    	r(j) = r(j) + tau_step * (k1_r(j) + 2.0d0 * k2_r(j) + 2.0d0 * k3_r(j) + k4_r(j)) / 6.0d0
    	dr_dtau(j) = dr_dtau(j) + tau_step * (k1_dr_dtau(j) + 2.0d0 * k2_dr_dtau(j) + 2.0d0 * k3_dr_dtau(j) + k4_dr_dtau(j)) / 6.0d0
    	theta(j) = theta(j) + tau_step * (k1_theta(j) + 2.0d0 * k2_theta(j) + 2.0d0 * k3_theta(j) + k4_theta(j)) / 6.0d0
    	dtheta_dtau(j) = dtheta_dtau(j) + &
    	tau_step * (k1_dtheta_dtau(j) + 2.0d0 * k2_dtheta_dtau(j) + 2.0d0 * k3_dtheta_dtau(j) + k4_dtheta_dtau(j)) / 6.0d0
    	phi(j) = phi(j) + tau_step * (k1_phi(j) + 2.0d0 * k2_phi(j) + 2.0d0 * k3_phi(j) + k4_phi(j)) / 6.0d0
    	dphi_dtau(j) = dphi_dtau(j) + tau_step * (k1_dphi_dtau(j) + 2.0d0 * k2_dphi_dtau(j) + 2.0d0 * k3_dphi_dtau(j) &
    	+ k4_dphi_dtau(j)) / 6.0d0

end do !Closing the time loop 

         if (i.eq.num_steps+1) then
        ! Binning the data
          if (abs(r(j))>0.0.AND.abs(r(j))<4.0) then 
          bin(1) = bin(1) + 1
          else if (abs(r(j))>4.0.and.abs(r(j))<8.0) then
          bin(2) = bin(2) + 1      
          else if (abs(r(j))>8.0.and.abs(r(j))<12.0) then
          bin(3) = bin(3) + 1      
          else if (abs(r(j))>12.0.and.abs(r(j))<16.0) then
          bin(4) = bin(4) + 1      
          else if (abs(r(j))>16.0.and.abs(r(j))<20.0) then
          bin(5) = bin(5) + 1      
          else if (abs(r(j))>20.0.and.abs(r(j))<24.0) then
          bin(6) = bin(6) + 1      
          else if (abs(r(j))>24.0.and.abs(r(j))<28.0) then
          bin(7) = bin(7) + 1  
          else if (abs(r(j))>28.0.and.abs(r(j))<32.0) then
          bin(8) = bin(8) + 1      
          else if (abs(r(j))>32.0.and.abs(r(j))<36.0) then
          bin(9) = bin(9) + 1      
          else if (abs(r(j))>36.0.and.abs(r(j))<40.0) then
          bin(10) = bin(10) + 1      
          else if (abs(r(j))>40.0.and.abs(r(j))<44.0) then
          bin(11) = bin(11) + 1      
          else if (abs(r(j))>44.0.and.abs(r(j))<48.0) then
          bin(12) = bin(12) + 1
          else if (abs(r(j))>48.0.and.abs(r(j))<52.0) then
          bin(13) = bin(13) + 1
          else if (abs(r(j))>52.0.and.abs(r(j))<56.0) then
          bin(14) = bin(14) + 1 
          else 
          bin(15)=bin(15)+1 
          endif 
        endif  

end do ! closing loop for j
        do n = 1, 15
        write(40,*) n,bin(n)
        enddo

close(20)
close(40)

contains

  subroutine geodesic_t(j,t, dt_dtau, r, dr_dtau, M, k1_t, k1_dt_dtau)
    integer, intent(in) :: j
    real(8), intent(in) :: t(j), dt_dtau(j), r(j), dr_dtau(j), M
    real(8), intent(out) :: k1_t(j), k1_dt_dtau(j)
    
    ! Geodesic equation for time coordinate "t"
	real(8) :: denominator(j)
    	denominator(j) = (((-M+(2.0d0 * abs(r(j))) )**2)*(M+(2.0d0*abs(r(j)))))
    	k1_t(j) = dt_dtau(j)
    	k1_dt_dtau(j) = ( (8*M) * (M - (2*r(j)) ) * (e**(-ak0)) * (dt_dtau(j)) * (dr_dtau(j))) / denominator(j)
  end subroutine geodesic_t

  subroutine geodesic_r(j,t, dt_dtau, r, dr_dtau, M, k1_r, k1_dr_dtau)
    integer, intent(in) :: j
    real(8), intent(in) :: t(j), dt_dtau(j), r(j), dr_dtau(j), M
    real(8), intent(out) :: k1_r(j), k1_dr_dtau(j)
    
    ! Geodesic equation for radial coordinate "r"
    	real(8) :: denominator(j)
    	denominator(j) = ( M + (2.0d0 * abs(r(j))))**7
    	k1_r(j) = dr_dtau(j)
    	k1_dr_dtau(j) = ( (64.0d0) * (M) * (r(j)**4) * ( M - (2.0d0 * r(j))) * (e**(5.0d0 * ak0)) * ((dt_dtau(j))**2))/denominator(j) &
    		   + ( (2.0d0) * (M) * (e**(- ak0)) * ((dr_dtau(j))**2) ) / ( (r(j)) * (M + (2.0d0 * r(j))) ) &
		   - ( (r(j)) * (M - (2 * r(j))) * (e**(- ak0)) * ((dtheta_dtau(j))**2) ) / ( M + (2 * r(j)) ) &
               	   - ( (r(j)) * (M - (2.0d0 * r(j))) * (e**(- ak0)) * (sin(theta(j)))**2 * ((dphi_dtau(j))**2))/(M + (2 * r(j)))
  end subroutine geodesic_r

  subroutine geodesic_theta(j,theta, dtheta_dtau, r, dr_dtau, M, k1_theta, k1_dtheta_dtau)
    integer, intent(in) :: j
    real(8), intent(in) :: theta(j), dtheta_dtau(j), r(j), dr_dtau(j), M
    real(8), intent(out) :: k1_theta(j), k1_dtheta_dtau(j)
    
    ! Geodesic equation for theta coordinate "theta"
    	real(8) :: denominator(j)
    	denominator(j) = ( (abs(r(j))) * (M + (2.0d0 * abs(r(j)))) )
    	k1_theta(j) = dtheta_dtau(j)
    	k1_dtheta_dtau(j) = - ( (2.0d0) * (- M + (2.0d0 * r(j))) * (e**(- ak0)) * (dr_dtau(j)) * (dtheta_dtau(j)) ) / denominator(j) &
                         + ( (sin(2 * theta(j))) * (e**(- ak0)) * ((dphi_dtau(j))**2) ) / (2.0d0)
  end subroutine geodesic_theta

  subroutine geodesic_phi(j,phi, dphi_dtau, r, dr_dtau, M, theta, dtheta_dtau, k1_phi, k1_dphi_dtau)
    integer, intent(in) :: j
    real(8), intent(in) :: phi(j), dphi_dtau(j), r(j), dr_dtau(j), M, theta(j), dtheta_dtau(j)
    real(8), intent(out) :: k1_phi(j), k1_dphi_dtau(j)
    
    ! Geodesic equation for phi coordinate "phi"
    	real(8) :: denominator(j)
    	denominator(j) = (abs(r(j)) * (M + (2.0d0 * abs(r(j)))) )
    	k1_phi(j) = dphi_dtau(j)
    	k1_dphi_dtau(j) = - ( (2.0d0) * (- M + (2.0d0 * r(j))) * (e**(- ak0)) * (dr_dtau(j)) * (dphi_dtau(j)) ) / denominator(j) &
                       - ( (sin(2 * theta(j))) * (e**(- ak0)) * (dtheta_dtau(j)) * (dphi_dtau(j)) ) / ( (sin(theta(j)))**2 )
  end subroutine geodesic_phi

end program GeodesicSolverRK4

