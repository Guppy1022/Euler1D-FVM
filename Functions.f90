subroutine Eigen_RL(uL, uR, R, L)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: uL(3), uR(3)
    real*8, intent(out) :: R(3, 3), L(3, 3)
    real*8              :: r1, u1, p1, H1
    real*8              :: r2, u2, p2, H2
    real*8              :: RT, u, H, c
    real*8              :: b1, b2
    
    r1=uL(1)
    u1=uL(2)/uL(1)
    p1=(gamma-1.0)*(uL(3)-0.5*r1*u1*u1)
    H1=(uL(3)+p1)/r1
    
    r2=uR(1)
    u2=uR(2)/uR(1)
    p2=(gamma-1.0)*(uR(3)-0.5*r2*u2*u2)
    H2=(uR(3)+p2)/r2
    
    !Roe averages
    RT=sqrt(r2/r1)
    u=(u1+RT*u2)/(1.0+RT)
    H=(H1+RT*H2)/(1.0+RT)
    c=sqrt((gamma-1.0)*(H-0.5*u*u))
    
    !Right eigenmatrix
    R(1, 1)=1.0
    R(1, 2)=1.0
    R(1, 3)=1.0
    R(2, 1)=u-c
    R(2, 2)=u
    R(2, 3)=u+c
    R(3, 1)=H-u*c
    R(3, 2)=0.5*u*u
    R(3, 3)=H+u*c
    
    !Left eigenmatrix
    b1=(gamma-1.0)/(c*c)
    b2=0.5*u*u*b1
    L(1, 1)=0.5*(b2+u/c)
    L(1, 2)=-0.5*(b1*u+1.0/c)
    L(1, 3)=0.5*b1
    L(2, 1)=1.0-b2
    L(2, 2)=b1*u
    L(2, 3)=-b1
    L(3, 1)=0.5*(b2-u/c)
    L(3, 2)=-0.5*(b1*u-1.0/c)
    L(3, 3)=0.5*b1
end subroutine Eigen_RL

subroutine Jacobi(state, A)
    use global_var, only:gamma, dx
    implicit none
    real*8, intent(in)  :: state(3)
    real*8, intent(out) :: A(3, 3)
    real*8              :: rho, u, p, H, c
    rho=state(1)
    u=state(2)/state(1)
    p=(gamma-1.0)*(state(3)-0.5*rho*u**2)
    H=(state(3)+p)/rho
    c=sqrt(gamma*p/rho)
    
    A(1, 1)=0.0
    A(1, 2)=1.0
    A(1, 3)=0.0
    A(2, 1)=0.5*(gamma-3.0)*u**2
    A(2, 2)=(3.0-gamma)*u
    A(2, 3)=gamma-1.0
    A(3, 1)=(0.5*(gamma-1.0)*u**2-H)*u
    A(3, 2)=H+(1.0-gamma)*u**2
    A(3, 3)=gamma*u
end subroutine Jacobi

subroutine Jacobi_Roe(uL, uR, A)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: uL(3), uR(3)
    real*8, intent(out) :: A(3, 3)
    real*8              :: r1, u1, p1, H1
    real*8              :: r2, u2, p2, H2
    real*8              :: RT, r, u, H, c
    r1=uL(1)
    u1=uL(2)/uL(1)
    p1=(gamma-1.0)*(uL(3)-0.5*r1*u1*u1)
    H1=(uL(3)+p1)/r1
    
    r2=uR(1)
    u2=uR(2)/uR(1)
    p2=(gamma-1.0)*(uR(3)-0.5*r2*u2*u2)
    H2=(uR(3)+p2)/r2
    
    !Roe averages
    RT=sqrt(r2/r1)
    r=(0.5*(sqrt(r1)+sqrt(r2)))**2
    u=(u1+RT*u2)/(1.0+RT)
    H=(H1+RT*H2)/(1.0+RT)
    c=sqrt((gamma-1.0)*(H-0.5*u*u))
    
    A(1, 1)=0.0
    A(1, 2)=1.0
    A(1, 3)=0.0
    A(2, 1)=0.5*(gamma-3.0)*u**2
    A(2, 2)=(3.0-gamma)*u
    A(2, 3)=gamma-1.0
    A(3, 1)=(0.5*(gamma-1.0)*u**2-H)*u
    A(3, 2)=H+(1.0-gamma)*u**2
    A(3, 3)=gamma*u
end subroutine Jacobi_Roe

subroutine PV2CV(w, u)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: w(3)
    real*8, intent(out) :: u(3)
    u(1)=w(1)
    u(2)=w(1)*w(2)
    u(3)=w(3)/(gamma-1.0)+0.5*w(1)*w(2)*w(2)
end subroutine PV2CV

subroutine U2F(state, F)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: state(3)
    real*8, intent(out) :: F(3)
    real*8              :: rho, u, p
    rho=state(1)
    u=state(2)/state(1)
    p=(gamma-1.0)*(state(3)-0.5*rho*u**2)
    F(1)=rho*u
    F(2)=rho*u*u+p
    F(3)=u*(state(3)+p)
end subroutine U2F

subroutine Split_Jacobi(state, A_plus, A_minus)
    use global_var, only:gamma
    implicit none
    real*8, intent(in)  :: state(3)
    real*8, intent(out) :: A_plus(3, 3), A_minus(3, 3)
    real*8              :: rho, u, p, c, H, b1, b2, R(3, 3), L(3, 3), lambda(3), temp(3)
    integer             :: i, j
    rho=state(1)
    u=state(2)/state(1)
    p=(gamma-1.0)*(state(3)-0.5*rho*u*u)
    c=sqrt(gamma*p/rho)
    H=(state(3)+p)/rho
    
    !Right eigenmatrix
    R(1, 1)=1.0
    R(1, 2)=1.0
    R(1, 3)=1.0
    R(2, 1)=u-c
    R(2, 2)=u
    R(2, 3)=u+c
    R(3, 1)=H-u*c
    R(3, 2)=0.5*u*u
    R(3, 3)=H+u*c
    
    !Left eigenmatrix
    b1=(gamma-1.0)/(c*c)
    b2=0.5*u*u*b1
    L(1, 1)=0.5*(b2+u/c)
    L(1, 2)=-0.5*(b1*u+1.0/c)
    L(1, 3)=0.5*b1
    L(2, 1)=1.0-b2
    L(2, 2)=b1*u
    L(2, 3)=-b1
    L(3, 1)=0.5*(b2-u/c)
    L(3, 2)=-0.5*(b1*u-1.0/c)
    L(3, 3)=0.5*b1
    
    lambda(1)=u-c
    lambda(2)=u
    lambda(3)=u+c
    
    !A_minus
    do i=1, 3
        temp(i)=min(lambda(i), 0.0)
    enddo
    do i=1, 3
        do j=1, 3
            A_minus(i, j)=R(i, 1)*temp(1)*L(1, j)+R(i, 2)*temp(2)*L(2, j)+R(i, 3)*temp(3)*L(3, j)
        enddo
    enddo
    
    !A_plus
    do i=1, 3
        temp(i)=max(lambda(i), 0.0)
    enddo
    do i=1, 3
        do j=1, 3
            A_plus(i, j)=R(i, 1)*temp(1)*L(1, j)+R(i, 2)*temp(2)*L(2, j)+R(i, 3)*temp(3)*L(3, j)
        enddo
    enddo
end subroutine Split_Jacobi

subroutine get_ut(A_plus, A_minus, Lx, Rx, ut)
    implicit none
    real*8, intent(in)  :: A_plus(3, 3), A_minus(3, 3), Lx(3), Rx(3)
    real*8, intent(out) :: ut(3)
    integer             :: i
    do i=1, 3
        ut(i)=-A_plus(i, 1)*Lx(1)-A_plus(i, 2)*Lx(2)-A_plus(i, 3)*Lx(3)-A_minus(i, 1)*Rx(1)-A_minus(i, 2)*Rx(2)-A_minus(i, 3)*Rx(3)
    enddo
end subroutine get_ut

subroutine get_ft(A, ut, ft)
    implicit none
    real*8, intent(in)  :: A(3, 3), ut(3)
    real*8, intent(out) :: ft(3)
    integer             :: i
    do i=1, 3
        ft(i)=A(i, 1)*ut(1)+A(i, 2)*ut(2)+A(i, 3)*ut(3)
    enddo
end subroutine get_ft

subroutine Jacobi_absRoe(uL, uR, A, index)
    use global_var, only:gamma, t
    implicit none
    real*8, intent(in)  :: uL(3), uR(3)
    real*8, intent(out) :: A(3, 3)
    integer, intent(in) :: index
    real*8              :: r1, u1, p1, H1
    real*8              :: r2, u2, p2, H2
    real*8              :: RT, u, H, c, eps, delta = 0.05
    real*8              :: b1, b2, l1, l2, l3, R(3, 3), L(3, 3)
    integer             :: i, j
    r1=uL(1)
    u1=uL(2)/uL(1)
    p1=(gamma-1.0)*(uL(3)-0.5*r1*u1*u1)
    H1=(uL(3)+p1)/r1
    
    r2=uR(1)
    u2=uR(2)/uR(1)
    p2=(gamma-1.0)*(uR(3)-0.5*r2*u2*u2)
    H2=(uR(3)+p2)/r2
    
    !Roe averages
    RT=sqrt(r2/r1)
    u=(u1+RT*u2)/(1.0+RT)
    H=(H1+RT*H2)/(1.0+RT)
    c=sqrt((gamma-1.0)*(H-0.5*u*u))
    
    !Right eigenmatrix
    R(1, 1)=1.0
    R(1, 2)=1.0
    R(1, 3)=1.0
    R(2, 1)=u-c
    R(2, 2)=u
    R(2, 3)=u+c
    R(3, 1)=H-u*c
    R(3, 2)=0.5*u*u
    R(3, 3)=H+u*c
    
    !Left eigenmatrix
    b1=(gamma-1.0)/(c*c)
    b2=0.5*u*u*b1
    L(1, 1)=0.5*(b2+u/c)
    L(1, 2)=-0.5*(b1*u+1.0/c)
    L(1, 3)=0.5*b1
    L(2, 1)=1.0-b2
    L(2, 2)=b1*u
    L(2, 3)=-b1
    L(3, 1)=0.5*(b2-u/c)
    L(3, 2)=-0.5*(b1*u-1.0/c)
    L(3, 3)=0.5*b1
    
    l1 = u-c
    l2 = u
    l3 = u+c
    eps=delta*c
    if(abs(l1)<eps) l1=0.5*(l1*l1+eps*eps)/eps
    if(abs(l3)<eps) l3=0.5*(l3*l3+eps*eps)/eps
    if(abs(l2)<eps) l2=0.5*(l2*l2+eps*eps)/eps
    !abs of eigenvalues
    l1 = abs(l1)
    l2 = abs(l2)
    l3 = abs(l3)
    
    A = 0.0
    A(1, 1)=L(1, 1)*R(1, 1)*l1 + L(1, 2)*R(2, 1)*l2 + L(1, 3)*R(3, 1)*l3
    A(1, 2)=L(1, 1)*R(1, 2)*l1 + L(1, 2)*R(2, 2)*l2 + L(1, 3)*R(3, 2)*l3
    A(1, 3)=L(1, 1)*R(1, 3)*l1 + L(1, 2)*R(2, 3)*l2 + L(1, 3)*R(3, 3)*l3
    A(2, 1)=L(2, 1)*R(1, 1)*l1 + L(2, 2)*R(2, 1)*l2 + L(2, 3)*R(3, 1)*l3
    A(2, 2)=L(2, 1)*R(1, 2)*l1 + L(2, 2)*R(2, 2)*l2 + L(2, 3)*R(3, 2)*l3
    A(2, 3)=L(2, 1)*R(1, 3)*l1 + L(2, 2)*R(2, 3)*l2 + L(2, 3)*R(3, 3)*l3
    A(3, 1)=L(3, 1)*R(1, 1)*l1 + L(3, 2)*R(2, 1)*l2 + L(3, 3)*R(3, 1)*l3
    A(3, 2)=L(3, 1)*R(1, 2)*l1 + L(3, 2)*R(2, 2)*l2 + L(3, 3)*R(3, 2)*l3
    A(3, 3)=L(3, 1)*R(1, 3)*l1 + L(3, 2)*R(2, 3)*l2 + L(3, 3)*R(3, 3)*l3
    
    !write(*, *) A
    !write(*, *)
    do i = 1, 3
        do j = 1, 3
            if(isnan(A(i, j)) .eqv. .true.) then
                write(*, *) index
                write(*, *) uL(:)
                write(*, *) uR(:)
                write(*, *) p1, p2, c
                pause
                stop
            end if
        end do
    end do
end subroutine Jacobi_absRoe