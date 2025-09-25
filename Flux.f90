subroutine Roe(qL, qR, flux)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: qL(3), qR(3)
    real*8, intent(out) :: flux(3)
    real*8              :: uL, uR, pL, pR, HL, HR, DU(3), ua, Ha, ca, eps, L(3), K(3, 3), alpha(3), diss(3)
    real*8, parameter   :: delta=0.05
    integer             :: j
    !Compute primitive variables
    uL=qL(2)/qL(1)
    uR=qR(2)/qR(1)
    pL=(gamma-1.0)*(qL(3)-0.5*uL*uL*qL(1))
    pR=(gamma-1.0)*(qR(3)-0.5*uR*uR*qR(1))
    !Compute entropy
    HL=(qL(3)+pL)/qL(1)
    HR=(qR(3)+pR)/qR(1)
    !Compute jump of CVS
    DU(:)=qR(:)-qL(:)
    !Compute average of flux
    flux(1)=0.5*(qL(2)+qR(2))
    flux(2)=0.5*(qL(1)*uL*uL+pL+qR(1)*uR*uR+pR)
    flux(3)=0.5*(qL(1)*uL*HL+qR(1)*uR*HR)
    !Compute Roe averages
    ua=(sqrt(qL(1))*uL+sqrt(qR(1))*uR)/(sqrt(qL(1))+sqrt(qR(1)))
    Ha=(sqrt(qL(1))*HL+sqrt(qR(1))*HR)/(sqrt(qL(1))+sqrt(qR(1)))
    ca=sqrt((gamma-1.0)*(Ha-0.5*ua*ua))
    !Eigenvalues
    L(1)=ua-ca
    L(2)=ua
    L(3)=ua+ca
    !Entropy correction
    eps=delta*ca
    do j=1, 3, 2
        if(abs(L(j))<eps) L(j)=0.5*(L(j)*L(j)+eps*eps)/eps
    enddo
    L=abs(L)
    !Right eigenvectors
    K(1, 1)=1.0
    K(1, 2)=ua-ca
    K(1, 3)=Ha-ua*ca
        
    K(2, 1)=1.0
    K(2, 2)=ua
    K(2, 3)=0.5*ua*ua
        
    K(3, 1)=1.0
    K(3, 2)=ua+ca
    K(3, 3)=Ha+ua*ca
    !Wave strengths
    alpha(2)=(gamma-1.0)/(ca*ca)*(DU(1)*(Ha-ua*ua)+ua*DU(2)-DU(3))
    alpha(1)=0.5*(DU(1)*(ua+ca)-DU(2)-ca*alpha(2))/ca
    alpha(3)=DU(1)-(alpha(1)+alpha(2))
    do j=1, 3
        !Dissipation terms
        diss(:)=0.5*L(j)*alpha(j)*K(j, :)
        !Numerical flux
        flux=flux-diss
    enddo
end subroutine Roe

subroutine HLLC(uL, uR, G_state, flux)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: uL(3), uR(3)
    real*8, intent(out) :: flux(3), G_state(3)
    real*8              :: r_l, ru_l, re_l, u_l, p_l, c_l, H_l
    real*8              :: r_r, ru_r, re_r, u_r, p_r, c_r, H_r
    real*8              :: RT, u_a, H_a, c_a
    real*8              :: SL, SR, SM, pStar, omega_l, omega_r
    real*8              :: UstarL(3), UstarR(3)
    
    r_l  = uL(1)
	ru_l = uL(2)
	re_l = uL(3)

	u_l = ru_l / r_l
	p_l = (gamma - 1.0) * (re_l - 0.5 * r_l * u_l*u_l)
	c_l = sqrt(gamma * p_l / r_l)
	H_l = (re_l + p_l) / r_l

	r_r  = uR(1)
	ru_r = uR(2)
	re_r = uR(3)

	u_r = ru_r / r_r
	p_r = (gamma - 1.0) * (re_r - 0.5 * r_r * u_r*u_r)
	c_r = sqrt(gamma * p_r / r_r)
	H_r = (re_r + p_r) / r_r

	RT = sqrt(r_r / r_l)
	u_a = (u_l + RT * u_r) / (1.0 + RT)
	H_a = (H_l + RT * H_r) / (1.0 + RT)
	c_a = sqrt((gamma - 1.0) * (H_a - 0.5 * u_a*u_a))

	SL = min(u_l - c_l, u_a - c_a)
	SR = max(u_r + c_r, u_a + c_a)

	SM = ((p_r - p_l) + r_l*u_l*(SL - u_l) - r_r*u_r*(SR - u_r)) / (r_l*(SL - u_l) - r_r*(SR - u_r))
	pStar = p_l + r_l * (SL - u_l) * (SM - u_l)

	omega_l = 1.0 / (SL - SM)

	UstarL(1) = omega_l * (r_l * (SL - u_l))
	UstarL(2) = omega_l * ((SL - u_l) * ru_l + pStar - p_l)
	UstarL(3) = omega_l * ((SL - u_l) * re_l - p_l * u_l + pStar * SM)

	omega_r = 1.0 / (SR - SM)

	UstarR(1) = omega_r * (r_r * (SR - u_r))
	UstarR(2) = omega_r * ((SR - u_r) * ru_r + pStar - p_r)
	UstarR(3) = omega_r * ((SR - u_r) * re_r - p_r * u_r + pStar * SM)

	if (0.0 < SL)then
        G_state=uL
		Flux(1) = u_l * r_l
		Flux(2) = u_l * ru_l + p_l
		Flux(3) = u_l * (re_l + p_l)
    else if (SL <= 0.0 .AND. 0.0 < SM)then
        G_state=UstarL
		Flux(1) = SM * UstarL(1)
		Flux(2) = SM * UstarL(2) + pStar
		Flux(3) = SM * (UstarL(3) + Pstar)
    else if (SM <= 0.0 .AND. 0.0 <= SR)then
        G_state=UstarR
		Flux(1) = SM * UstarR(1)
		Flux(2) = SM * UstarR(2) + pStar
		Flux(3) = SM * (UstarR(3) + Pstar)
    else
        G_state=uR
		Flux(1) = u_r * r_r
		Flux(2) = u_r * ru_r + p_r
		Flux(3) = u_r * (re_r + p_r)
    endif
end subroutine HLLC

subroutine Godunov(qL, qR, G_state, flux)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: qL(3), qR(3)
    real*8, intent(out) :: flux(3), G_state(3)
    real*8              :: rGod, uGod, pGod
    integer             :: flag
    call RP(qL, qR, rGod, uGod, pGod, flag)
    G_state(1)=rGod
    G_state(2)=rGod*uGod
    G_state(3)=pGod/(gamma-1.0)+0.5*rGod*uGod*uGod
    flux(1) = rGod*uGod
    flux(2) = rGod*uGod*uGod+pGod
    flux(3) = uGod*((gamma*pGod)/(gamma-1.0)+0.5*rGod*uGod*uGod)
end subroutine Godunov

subroutine HLLC_GRP(uL, uR, duL, duR, G_state, flux, ut)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: uL(3), uR(3), duL(3), duR(3)
    real*8, intent(out) :: flux(3), G_state(3), ut(3)
    real*8              :: r_l, ru_l, re_l, u_l, p_l, c_l, H_l
    real*8              :: r_r, ru_r, re_r, u_r, p_r, c_r, H_r
    real*8              :: RT, u_a, H_a, c_a
    real*8              :: SL, SR, SM, pStar, omega_l, omega_r
    real*8              :: r, u, p, c, r_t, u_t, p_t, d_rho_L, d_rho_R, d_u_L, d_u_R, d_p_L, d_p_R
    real*8              :: UstarL(3), UstarR(3)
    integer             :: flag
    

    
    r_l  = uL(1)
	ru_l = uL(2)
	re_l = uL(3)

	u_l = ru_l / r_l
	p_l = (gamma - 1.0) * (re_l - 0.5 * r_l * u_l*u_l)
	c_l = sqrt(gamma * p_l / r_l)
	H_l = (re_l + p_l) / r_l

	r_r  = uR(1)
	ru_r = uR(2)
	re_r = uR(3)

	u_r = ru_r / r_r
	p_r = (gamma - 1.0) * (re_r - 0.5 * r_r * u_r*u_r)
	c_r = sqrt(gamma * p_r / r_r)
	H_r = (re_r + p_r) / r_r
    
    d_rho_L = duL(1)
    d_rho_R = duR(1)
    d_u_L = (duL(2)-u_L*duL(1))/r_L
    d_u_R = (duR(2)-u_R*duR(1))/r_R
    d_p_L =  (duL(3)-0.5*u_L*u_L*duL(1)-u_L*(duL(2)-u_L*duL(1)))*(gamma-1.0)
    d_p_R =  (duR(3)-0.5*u_R*u_R*duR(1)-u_R*(duR(2)-u_R*duR(1)))*(gamma-1.0)

	RT = sqrt(r_r / r_l)
	u_a = (u_l + RT * u_r) / (1.0 + RT)
	H_a = (H_l + RT * H_r) / (1.0 + RT)
	c_a = sqrt((gamma - 1.0) * (H_a - 0.5 * u_a*u_a))

	SL = min(u_l - c_l, u_a - c_a)
	SR = max(u_r + c_r, u_a + c_a)

	SM = ((p_r - p_l) + r_l*u_l*(SL - u_l) - r_r*u_r*(SR - u_r)) / (r_l*(SL - u_l) - r_r*(SR - u_r))
	pStar = p_l + r_l * (SL - u_l) * (SM - u_l)

	omega_l = 1.0 / (SL - SM)

	UstarL(1) = omega_l * (r_l * (SL - u_l))
	UstarL(2) = omega_l * ((SL - u_l) * ru_l + pStar - p_l)
	UstarL(3) = omega_l * ((SL - u_l) * re_l - p_l * u_l + pStar * SM)

	omega_r = 1.0 / (SR - SM)

	UstarR(1) = omega_r * (r_r * (SR - u_r))
	UstarR(2) = omega_r * ((SR - u_r) * ru_r + pStar - p_r)
	UstarR(3) = omega_r * ((SR - u_r) * re_r - p_r * u_r + pStar * SM)

	if (0.0 < SL)then
        G_state=uL
		Flux(1) = u_l * r_l
		Flux(2) = u_l * ru_l + p_l
		Flux(3) = u_l * (re_l + p_l)
    else if (SL <= 0.0 .AND. 0.0 < SM)then
        G_state=UstarL
		Flux(1) = SM * UstarL(1)
		Flux(2) = SM * UstarL(2) + pStar
		Flux(3) = SM * (UstarL(3) + Pstar)
        flag=1
    else if (SM <= 0.0 .AND. 0.0 <= SR)then
        G_state=UstarR
		Flux(1) = SM * UstarR(1)
		Flux(2) = SM * UstarR(2) + pStar
		Flux(3) = SM * (UstarR(3) + Pstar)
        flag=2
    else
        G_state=uR
		Flux(1) = u_r * r_r
		Flux(2) = u_r * ru_r + p_r
		Flux(3) = u_r * (re_r + p_r)
    endif
    
    r = G_state(1)
    u = G_state(2) / r
	p = (gamma - 1.0) * (G_state(3) - 0.5 * r * u * u)
	c = sqrt(gamma * p / r)
    if (0.0 < SL)then
        r_t=-u_l*d_rho_l-r_L*d_u_l
        u_t=-u_l*d_u_l-1.0/r_l*d_p_l
        p_t=-u_l*d_p_l-gamma*p_l*d_u_l
    else if (SL <= 0.0 .AND. 0.0 < SR)then
        u_t=-0.5*((u+c)*(d_u_l+d_p_l/(r*c))+(u-c)*(d_u_r-d_p_r/(r*c)))
        p_t=-0.5*r*c*((u+c)*(d_u_l+d_p_l/(r*c))-(u-c)*(d_u_r-d_p_r/(r*c)))
        if(flag==1)then
            r_t=(p_t+u*(d_p_l-c*c*d_rho_l))/c/c
        elseif(flag==2)then
            r_t=(p_t+u*(d_p_r-c*c*d_rho_r))/c/c
        endif
    else
        r_t=-u_r*d_rho_r-r_r*d_u_r
        u_t=-u_r*d_u_r-1.0/r_r*d_p_r
        p_t=-u_r*d_p_r-gamma*p_r*d_u_r
    endif
    ut(1)=r_t
    ut(2)=r_t*u + r*u_t
    ut(3)=p_t/(gamma-1.0) + 0.5*r_t*u*u + r*u*u_t
end subroutine HLLC_GRP

subroutine Godunov_GRP(qL, qR, duL, duR, G_state, flux, ut)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: qL(3), qR(3), duL(3), duR(3)
    real*8, intent(out) :: flux(3), G_state(3), ut(3)
    real*8              :: r_l, u_l, p_l
    real*8              :: r_r, u_r, p_r
    real*8              :: rGod, uGod, pGod
    real*8              :: r, u, p, c, r_t, u_t, p_t, d_rho_L, d_rho_R, d_u_L, d_u_R, d_p_L, d_p_R
    integer             :: flag
    call RP(qL, qR, rGod, uGod, pGod, flag)
    G_state(1)=rGod
    G_state(2)=rGod*uGod
    G_state(3)=pGod/(gamma-1.0)+0.5*rGod*uGod*uGod
    flux(1) = rGod*uGod
    flux(2) = rGod*uGod*uGod+pGod
    flux(3) = uGod*((gamma*pGod)/(gamma-1.0)+0.5*rGod*uGod*uGod)
    
    r_l = qL(1)
	u_l = qL(2) / r_l
	p_l = (gamma - 1.0) * (qL(3) - 0.5 * r_l * u_l*u_l)
    r_r = qR(1)
	u_r = qR(2) / r_r
	p_r = (gamma - 1.0) * (qR(3) - 0.5 * r_r * u_r*u_r)

    
    d_rho_L = duL(1)
    d_rho_R = duR(1)
    d_u_L = (duL(2)-u_L*duL(1))/r_L
    d_u_R = (duR(2)-u_R*duR(1))/r_R
    d_p_L =  (duL(3)-0.5*u_L*u_L*duL(1)-u_L*(duL(2)-u_L*duL(1)))*(gamma-1.0)
    d_p_R =  (duR(3)-0.5*u_R*u_R*duR(1)-u_R*(duR(2)-u_R*duR(1)))*(gamma-1.0)
    r = rGod
    u = uGod
	p = pGod
	c = sqrt(gamma * pGod / rGod)
    if (flag==0)then
        r_t=-u_l*d_rho_l-r_L*d_u_l
        u_t=-u_l*d_u_l-1.0/r_l*d_p_l
        p_t=-u_l*d_p_l-gamma*p_l*d_u_l
    else if (flag==1 .or. flag==2)then
        u_t=-0.5*((u+c)*(d_u_l+d_p_l/(r*c))+(u-c)*(d_u_r-d_p_r/(r*c)))
        p_t=-0.5*r*c*((u+c)*(d_u_l+d_p_l/(r*c))-(u-c)*(d_u_r-d_p_r/(r*c)))
        if(flag==1)then
            r_t=(p_t+u*(d_p_l-c*c*d_rho_l))/c/c
        elseif(flag==2)then
            r_t=(p_t+u*(d_p_r-c*c*d_rho_r))/c/c
        endif
    else
        r_t=-u_r*d_rho_r-r_r*d_u_r
        u_t=-u_r*d_u_r-1.0/r_r*d_p_r
        p_t=-u_r*d_p_r-gamma*p_r*d_u_r
    endif
    ut(1)=r_t
    ut(2)=r_t*u + r*u_t
    ut(3)=p_t/(gamma-1.0) + 0.5*r_t*u*u + r*u*u_t
end subroutine Godunov_GRP