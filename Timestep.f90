subroutine step
    use global_var, only:M, CV, gamma, t, dt, dx, timeout, CFL
    implicit none
    integer :: i
    real*8    :: p, c, S, Smax=-10e+6
    do i=1, M
        p=(gamma-1.0)*(CV(i, 3)-0.5*CV(i, 2)*CV(i, 2)/CV(i, 1))
        c=sqrt(gamma*p/CV(i, 1))
        S=abs(CV(i, 2)/CV(i, 1))+c
        if(S>=Smax) Smax=S
    enddo
    dt=CFL*dx/Smax
    if((t+dt)>timeout) dt=timeout-t
end subroutine step