subroutine Riemann_solver_exact(u_star, p_star, u_L, u_R, p_L, p_R, c_L, c_R, CRW, tol, N)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)   :: u_L, u_R, p_L, p_R, c_L, c_R, tol
    integer, intent(in)  :: N
    real*8, intent(out)  :: u_star, p_star
    integer, intent(out) :: CRW(2)
    real*8 :: mu, nu, sigma, delta_p, u_LR, u_RL, k1, k3, p_INT, p_INT0, u_INT
    real*8 :: rho_star_l, rho_star_r, v_L, v_R, gap, temp1, temp2, temp3
    integer :: iter=0
    mu = (gamma-1.0) / (2.0*gamma)
    nu = (gamma+1.0) / (2.0*gamma)
    sigma = (gamma - 1.0) / (gamma + 1.0)

    
    if(p_R > p_L)then
        delta_p = p_R - p_L
        u_LR = sqrt(1.0 + nu*delta_p/p_L)
        u_LR = delta_p * c_L / gamma / p_L / u_LR
        u_LR = u_L - u_LR
    else
        u_LR = (p_R/p_L)**mu - 1.0
        u_LR = 2.0 * c_L * u_LR / (gamma-1.0)
        u_LR = u_L - u_LR
    endif
    
    if(p_L>p_R)then
        delta_p = p_L - p_R
        u_RL = sqrt(1.0 + nu*delta_p/p_R)
        u_RL = delta_p * c_R / gamma / p_R / u_RL
        u_RL = u_R + u_RL
    else
        u_RL = (p_L/p_R)**mu - 1.0
        u_RL = 2.0 * c_R * u_RL / (gamma-1.0)
        u_RL = u_R + u_RL
    endif
    
    if(u_LR > u_R+tol)then
        CRW(2)=0
    else
        CRW(2)=1
    endif
    if(u_RL > u_L-tol)then
        CRW(1)=1
    else
        CRW(1)=0
    endif
    
    k1 = -c_L / p_L / gamma
    k3 =  c_R / p_R / gamma
    p_INT = (k1*p_L - k3*p_R - u_L + u_R) / (k1 - k3)
    if(p_INT < 0)then
        if(p_L<p_R)then
            p_INT=p_L
        else
            p_INT=p_R
        endif
    endif
    p_INT = 0.5*p_INT
    
    if(p_INT > p_L)then
        delta_p = p_INT - p_L
        v_L = sqrt(1.0 + nu*delta_p/p_L)
        v_L = delta_p * c_L / gamma / p_L / v_L
        v_L = u_L - v_L
    else
        v_L = (p_INT/p_L)**mu - 1.0
        v_L = 2.0 * c_L * v_L / (gamma-1.0)
        v_L = u_L - v_L
    endif
    if(p_INT > p_R)then
        delta_p = p_INT - p_R
        v_R = sqrt(1.0 + nu*delta_p/p_R)
        v_R = delta_p * c_R / gamma / p_R / v_R
        v_R = u_R + v_R
    else
        v_R = (p_INT/p_R)**mu - 1.0
        v_R = 2.0 * c_R * v_R / (gamma-1.0)
        v_R = u_R + v_R
    endif
    
    gap = abs(v_L - v_R)
    do while((gap > tol) .and. (iter /= N))
        if(p_INT > p_L)then
            delta_p = p_INT - p_L
            temp1 = 1.0 / sqrt(1.0 + nu*delta_p/p_L)
            temp2 = c_L / gamma / p_L
            temp3 = 0.5 * temp2 * nu / p_L
            k1 = temp3*delta_p*temp1**3.0 - temp2*temp1
        else
            temp2 = c_L / gamma / p_L
            temp1 = 1.0 / (p_INT/p_L)**nu
            k1 = -temp1 * temp2
        endif
        
        if(p_INT > p_R)then
            delta_p = p_INT - p_R
            temp1 = 1.0 / sqrt(1.0 + nu*delta_p/p_R)
            temp2 = c_R / gamma / p_R
            temp3 = 0.5 * temp2 * nu / p_R
            k3 = temp2*temp1 - temp3*delta_p*temp1**3.0
        else
            temp2 = c_R / gamma / p_R
            temp1 = 1.0 / (p_INT/p_R)**nu
            k3 = temp1 * temp2
        endif
        
        p_INT0 = p_INT + (v_R - v_L) / (k1 - k3)
        if(p_INT0 < 0.0)then
            p_INT = 0.5*p_INT
        else
            p_INT = p_INT0
        endif
        
        iter=iter+1
        if(p_INT > p_L)then
            delta_p = p_INT - p_L
            v_L = sqrt(1.0 + nu*delta_p/p_L)
            v_L = delta_p * c_L / gamma / p_L / v_L
            v_L = u_L - v_L
        else
            v_L = (p_INT/p_L)**mu - 1.0
            v_L = 2.0 * c_L * v_L / (gamma-1.0)
            v_L = u_L - v_L
        endif
        
        if(p_INT > p_R)then
            delta_p = p_INT - p_R
            v_R = sqrt(1.0 + nu*delta_p/p_R)
            v_R = delta_p * c_R / gamma / p_R / v_R
            v_R = u_R + v_R
        else
            v_R = (p_INT/p_R)**mu - 1.0
            v_R = 2.0 * c_R * v_R / (gamma-1.0)
            v_R = u_R + v_R
        endif
        
        gap = abs(v_L - v_R)
    enddo
    u_INT = k1*(v_R-v_L)/(k1-k3)+v_L
    p_star = p_INT
    u_star = u_INT
end subroutine Riemann_solver_exact