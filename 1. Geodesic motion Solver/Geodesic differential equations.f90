		Geodesic equation for time coordinate "t"

(d2t/dtau2) = - (1/(1-((M**2)/(4*(r**2)))))*(2*M/(r**2))*(dt/dtau)*(dr/dtau)


		Geodesic equation for radial coordinate "r"

(d2r/dtau2) = - (M/r**2)*((1-(M/(2*r)))/((1+(M/(2*r)))**7)*((dt/dtau)**2) + (M/((r**2)*(1+(M/(2*r)))))*((dr/dtau)**2) + (r - (M/(1 + (M/(2*r)))))*((dtheta/dtau)**2) + (r - (M/(1 + (M/(2*r)))))*(sin(theta)**2)*((dphi/dtau)**2)


		Geodesic equation for theta coordinate "theta"

(d2theta/dtau2) = - (2/r)*((1-(M/(2*r)))/(1+(M/(2*r))))*(dr/dtau)*(dtheta/dtau) + (sin(theta)*cos(theta))*((dphi/dtau)**2)


		Geodesic equation for phi coordinate "phi"

(d2phi/dtau2) = - (2/r)*((1-(M/(2*r)))/(1+(M/(2*r))))*(dr/dtau)*(dphi/dtau) - 2*cot(theta)*(dtheta/dtau)*(dphi/dtau)

