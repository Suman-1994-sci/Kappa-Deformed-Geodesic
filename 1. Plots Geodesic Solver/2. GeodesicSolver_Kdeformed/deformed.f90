!This program solves the geodesic equations in a Schwarzschild metric for Non-Commutative(K-deformed) spacetime geometry.
!Written by Mr. Dilip Kumar dated 02.10.2023; modified_1: 05/October/2023; Modified_2: 07/October/2023.
!For Non-commutative spacetime geometry, the deformation parameter is consider as "a" in "kappa(k)" deformed spacetime.
!The deformed term is added into the code is exp**(-4*ak0) where ak0=0.01

program GeodesicSolverRK4
  implicit none
  
! Constants
	real(8), parameter :: M = 1.0d0 
	real(8), parameter :: tau_step = 0.1d0 ! Time step h
	integer, parameter :: num_steps = 1000000 ! Number of steps
	real(8), parameter :: pi = 3.14159d0
	real(8), parameter :: e = 2.71828182d0
	real(8), parameter :: ak0 = 0.01d0
	
! Variables
	real(8) :: tau, t, dt_dtau
	real(8) :: r, dr_dtau
	real(8) :: theta, dtheta_dtau
	real(8) :: phi, dphi_dtau
	real(8) :: k1_t, k2_t, k3_t, k4_t
	real(8) :: k1_dt_dtau, k2_dt_dtau, k3_dt_dtau, k4_dt_dtau
	real(8) :: k1_r, k2_r, k3_r, k4_r
	real(8) :: k1_dr_dtau, k2_dr_dtau, k3_dr_dtau, k4_dr_dtau
	real(8) :: k1_theta, k2_theta, k3_theta, k4_theta
	real(8) :: k1_dtheta_dtau, k2_dtheta_dtau, k3_dtheta_dtau, k4_dtheta_dtau
	real(8) :: k1_phi, k2_phi, k3_phi, k4_phi
	real(8) :: k1_dphi_dtau, k2_dphi_dtau, k3_dphi_dtau, k4_dphi_dtau
	integer :: i
	real(8) :: X, Y, Z
  
! Initial conditions
	tau = 0.0d0
    ! setting initial values of t, r, theta, phi
	t = 0.0d0			
	r = 17.32050808d0	 
	theta = 0.95531662d0	
	phi = - 0.78539816d0				
    ! setting initial values of velocities correcsponding to t, r, theta, phi
	dt_dtau = 1.0d0				 
	dr_dtau = - 0.02886728d0
	dtheta_dtau = - 0.00824957d0
	dphi_dtau = 0.01750001d0

open(unit=11, file='spherical_deformed.dat', status='replace', action='write', form='formatted', iostat=i)
	
open(unit=12, file='cartesian_deformed.dat', status='replace', action='write', form='formatted', iostat=i)
	
! Time integration loop
	do i = 1, num_steps
	! Store the current values
	if (mod(i,100)==1) then
	write(11, *) tau, t, r, theta, phi

	X = r * cos(phi) * sin(theta)	! Trajectory is plotted in cartesian co-ordinate. So, We consider X, Y, Z in terms of r, theta, phi.
	Y = r * sin(phi) * sin(theta)
	Z = r * cos(theta)
	
	write(12, *) tau, t, X, Y, Z
	end if
	
! RK4 updates for all coordinates
	call geodesic_t(t, dt_dtau, r, dr_dtau, M, k1_t, k1_dt_dtau)
    	call geodesic_r(t, dt_dtau, r, dr_dtau, M, k1_r, k1_dr_dtau)
    	call geodesic_theta(theta, dtheta_dtau, r, dr_dtau, M, k1_theta, k1_dtheta_dtau)
    	call geodesic_phi(phi, dphi_dtau, r, dr_dtau, M, theta, dtheta_dtau, k1_phi, k1_dphi_dtau)
	
	
    	call geodesic_t(t + 0.5d0 * tau_step, dt_dtau + 0.5d0 * tau_step * k1_dt_dtau, &
    	r + 0.5d0 * tau_step * k1_r, dr_dtau + 0.5d0 * tau_step * k1_dr_dtau, M, k2_t, k2_dt_dtau)
    	call geodesic_r(t + 0.5d0 * tau_step, dt_dtau + 0.5d0 * tau_step * k1_dt_dtau, &
    	r + 0.5d0 * tau_step * k1_r, dr_dtau + 0.5d0 * tau_step * k1_dr_dtau, M, k2_r, k2_dr_dtau)
    	call geodesic_theta(theta + 0.5d0 * tau_step * k1_theta, dtheta_dtau + 0.5d0 * tau_step * k1_dtheta_dtau, &
   	r + 0.5d0 * tau_step * k1_r, dr_dtau + 0.5d0 * tau_step * k1_dr_dtau, M, k2_theta, k2_dtheta_dtau)
    	call geodesic_phi(phi + 0.5d0 * tau_step * k1_phi, dphi_dtau + 0.5d0 * tau_step * k1_dphi_dtau, &
    	r + 0.5d0 * tau_step * k1_r, dr_dtau + 0.5d0 * tau_step * k1_dr_dtau, M, & 
    	theta + 0.5d0 * tau_step * k1_theta, dtheta_dtau + 0.5d0 * tau_step * k1_dtheta_dtau, k2_phi, k2_dphi_dtau)
      
          
    	call geodesic_t(t + 0.5d0 * tau_step, dt_dtau + 0.5d0 * tau_step * k2_dt_dtau, &
    	r + 0.5d0 * tau_step * k2_r, dr_dtau + 0.5d0 * tau_step * k2_dr_dtau, M, k3_t, k3_dt_dtau)
    	call geodesic_r(t + 0.5d0 * tau_step, dt_dtau + 0.5d0 * tau_step * k2_dt_dtau, &
    	r + 0.5d0 * tau_step * k2_r, dr_dtau + 0.5d0 * tau_step * k2_dr_dtau, M, k3_r, k3_dr_dtau)
    	call geodesic_theta(theta + 0.5d0 * tau_step * k2_theta, &
    	dtheta_dtau + 0.5d0 * tau_step * k2_dtheta_dtau, r + 0.5d0 * tau_step * k2_r, & 
    	dr_dtau + 0.5d0 * tau_step * k2_dr_dtau, M, k3_theta, k3_dtheta_dtau)
    	call geodesic_phi(phi + 0.5d0 * tau_step * k2_phi, dphi_dtau + 0.5d0 * tau_step * k2_dphi_dtau, &
    	r + 0.5d0 * tau_step * k2_r, dr_dtau + 0.5d0 * tau_step * k2_dr_dtau, M, &
    	theta + 0.5d0 * tau_step * k2_theta, dtheta_dtau + 0.5d0 * tau_step * k2_dtheta_dtau, k3_phi, k3_dphi_dtau)
    
    	call geodesic_t(t + tau_step, dt_dtau + tau_step * k3_dt_dtau, r + tau_step * k3_r, & 
    	dr_dtau + tau_step * k3_dr_dtau, M, k4_t, k4_dt_dtau)
    	call geodesic_r(t + tau_step, dt_dtau + tau_step * k3_dt_dtau, r + tau_step * k3_r, &
    	dr_dtau + tau_step * k3_dr_dtau, M, k4_r, k4_dr_dtau)
    	call geodesic_theta(theta + tau_step * k3_theta, dtheta_dtau + tau_step * k3_dtheta_dtau, &
    	r + tau_step * k3_r, dr_dtau + tau_step * k3_dr_dtau, M, k4_theta, k4_dtheta_dtau)
    	call geodesic_phi(phi + tau_step * k3_phi, dphi_dtau + tau_step * k3_dphi_dtau, &
    	r + tau_step * k3_r, dr_dtau + tau_step * k3_dr_dtau, M, theta + tau_step * k3_theta, &
    	dtheta_dtau + tau_step * k3_dtheta_dtau, k4_phi, k4_dphi_dtau)
    
! Update the coordinates using weighted averages
	tau = tau + tau_step
	t = t + tau_step * (k1_t + 2.0d0 * k2_t + 2.0d0 * k3_t + k4_t) / 6.0d0
    	dt_dtau = dt_dtau + tau_step * (k1_dt_dtau + 2.0d0 * k2_dt_dtau + 2.0d0 * k3_dt_dtau + k4_dt_dtau) / 6.0d0
    	r = r + tau_step * (k1_r + 2.0d0 * k2_r + 2.0d0 * k3_r + k4_r) / 6.0d0
    	dr_dtau = dr_dtau + tau_step * (k1_dr_dtau + 2.0d0 * k2_dr_dtau + 2.0d0 * k3_dr_dtau + k4_dr_dtau) / 6.0d0
    	theta = theta + tau_step * (k1_theta + 2.0d0 * k2_theta + 2.0d0 * k3_theta + k4_theta) / 6.0d0
    	dtheta_dtau = dtheta_dtau + &
    	tau_step * (k1_dtheta_dtau + 2.0d0 * k2_dtheta_dtau + 2.0d0 * k3_dtheta_dtau + k4_dtheta_dtau) / 6.0d0
    	phi = phi + tau_step * (k1_phi + 2.0d0 * k2_phi + 2.0d0 * k3_phi + k4_phi) / 6.0d0
    	dphi_dtau = dphi_dtau + tau_step * (k1_dphi_dtau + 2.0d0 * k2_dphi_dtau + 2.0d0 * k3_dphi_dtau + k4_dphi_dtau) / 6.0d0

end do

close(11)
close(12)

contains

  subroutine geodesic_t(t, dt_dtau, r, dr_dtau, M, k1_t, k1_dt_dtau)
    real(8), intent(in) :: t, dt_dtau, r, dr_dtau, M
    real(8), intent(out) :: k1_t, k1_dt_dtau
    
    ! Geodesic equation for time coordinate "t"
	real(8) :: denominator
    	denominator = ( ((-M + (2.0d0 * r) )**2) * ( M + (2.0d0 * r) ) )
    	k1_t = dt_dtau
    	k1_dt_dtau = ( (8*M) * (M - (2*r) ) * (e**(-ak0)) * (dt_dtau) * (dr_dtau)) / denominator
  end subroutine geodesic_t

  subroutine geodesic_r(t, dt_dtau, r, dr_dtau, M, k1_r, k1_dr_dtau)
    real(8), intent(in) :: t, dt_dtau, r, dr_dtau, M
    real(8), intent(out) :: k1_r, k1_dr_dtau
    
    ! Geodesic equation for radial coordinate "r"
    	real(8) :: denominator
    	denominator = ( M + (2.0d0 * r))**7
    	k1_r = dr_dtau
    	k1_dr_dtau = ( (64.0d0) * (M) * (r**4) * ( M - (2.0d0 * r)) * (e**(5.0d0 * ak0)) * ((dt_dtau)**2) ) / denominator  &
    		   + ( (2.0d0) * (M) * (e**(- ak0)) * ((dr_dtau)**2) ) / ( (r) * (M + (2.0d0 * r)) ) &
		   - ( (r) * (M - (2 * r)) * (e**(- ak0)) * ((dtheta_dtau)**2) ) / ( M + (2 * r) ) &
               	   - ( (r) * (M - (2.0d0 * r)) * (e**(- ak0)) * (sin(theta))**2 * ((dphi_dtau)**2) ) / ( M + (2 * r) )
  end subroutine geodesic_r

  subroutine geodesic_theta(theta, dtheta_dtau, r, dr_dtau, M, k1_theta, k1_dtheta_dtau)
    real(8), intent(in) :: theta, dtheta_dtau, r, dr_dtau, M
    real(8), intent(out) :: k1_theta, k1_dtheta_dtau
    
    ! Geodesic equation for theta coordinate "theta"
    	real(8) :: denominator
    	denominator = ( (r) * (M + (2.0d0 * r)) )
    	k1_theta = dtheta_dtau
    	k1_dtheta_dtau = - ( (2.0d0) * (- M + (2.0d0 * r)) * (e**(- ak0)) * (dr_dtau) * (dtheta_dtau) ) / denominator &
                         + ( (sin(2 * theta)) * (e**(- ak0)) * ((dphi_dtau)**2) ) / (2.0d0)
  end subroutine geodesic_theta

  subroutine geodesic_phi(phi, dphi_dtau, r, dr_dtau, M, theta, dtheta_dtau, k1_phi, k1_dphi_dtau)
    real(8), intent(in) :: phi, dphi_dtau, r, dr_dtau, M, theta, dtheta_dtau
    real(8), intent(out) :: k1_phi, k1_dphi_dtau
    
    ! Geodesic equation for phi coordinate "phi"
    	real(8) :: denominator
    	denominator = ( (r) * (M + (2.0d0 * r)) )
    	k1_phi = dphi_dtau
    	k1_dphi_dtau = - ( (2.0d0) * (- M + (2.0d0 * r)) * (e**(- ak0)) * (dr_dtau) * (dphi_dtau) ) / denominator &
                       - ( (sin(2 * theta)) * (e**(- ak0)) * (dtheta_dtau) * (dphi_dtau) ) / ( (sin(theta))**2 )
  end subroutine geodesic_phi

end program GeodesicSolverRK4

