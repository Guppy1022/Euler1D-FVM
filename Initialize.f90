subroutine init
    use global_var, only:M, x, CV, gamma
    implicit none
    integer             :: i
    real*8              :: rho, u, p
    
    !Sod's problem
    real*8, parameter   :: rhol=1.0, ul=0.0, pl=1.0
    real*8, parameter   :: rhor=0.125, ur=0.0, pr=0.1
    real, parameter     :: diaphragm=0.5 !Position of the diaphragm
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    do i=1, M
        if(x(i)<=diaphragm)then
            CV(i, 1)=rhol
            CV(i, 2)=rhol*ul
            CV(i, 3)=pl/(gamma-1.0)+0.5*rhol*ul*ul
        else
            CV(i, 1)=rhor
            CV(i, 2)=rhor*ur
            CV(i, 3)=pr/(gamma-1.0)+0.5*rhor*ur*ur
        endif
    enddo
    
    !!lax's problem
    !real*8, parameter   :: rhol=0.445, ul=0.698, pl=3.528
    !real*8, parameter   :: rhor=0.5, ur=0.0, pr=0.571
    !real, parameter     :: diaphragm=0.5 !position of the diaphragm
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !do i=1, M
    !    if(x(i)<=diaphragm)then
    !        CV(i, 1)=rhol
    !        CV(i, 2)=rhol*ul
    !        CV(i, 3)=pl/(gamma-1.0)+0.5*rhol*ul*ul
    !    else
    !        CV(i, 1)=rhor
    !        CV(i, 2)=rhor*ur
    !        CV(i, 3)=pr/(gamma-1.0)+0.5*rhor*ur*ur
    !    endif
    !enddo
    
    !!Shu-Osher
    !do i=1, M
    !    if(x(i)<=1.0)then
    !        rho=3.857134
    !        u=2.629369
    !        p=10.33333
    !        CV(i, 1)=rho
    !        CV(i, 2)=rho*u
    !        CV(i, 3)=p/(gamma-1.0)+0.5*rho*u*u
    !    else
    !        rho=1.0+0.2*sin(5.0*x(i))
    !        u=0.0
    !        p=1.0
    !        CV(i, 1)=rho
    !        CV(i, 2)=rho*u
    !        CV(i, 3)=p/(gamma-1.0)+0.5*rho*u*u
    !    endif
    !enddo
    
    !!Woodward-Colella
    !do i=1, M
    !    if(x(i)<0.1)then
    !        rho=1.0
    !        u=0.0
    !        p=1000.0
    !        CV(i, 1)=rho
    !        CV(i, 2)=rho*u
    !        CV(i, 3)=p/(gamma-1.0)+0.5*rho*u*u
    !    elseif(0.1<=x(i).and.x(i)<0.9)then
    !        rho=1.0
    !        u=0.0
    !        p=0.01
    !        CV(i, 1)=rho
    !        CV(i, 2)=rho*u
    !        CV(i, 3)=p/(gamma-1.0)+0.5*rho*u*u
    !    else
    !        rho=1.0
    !        u=0.0
    !        p=100.0
    !        CV(i, 1)=rho
    !        CV(i, 2)=rho*u
    !        CV(i, 3)=p/(gamma-1.0)+0.5*rho*u*u
    !    endif
    !enddo
    
    call bcond
end subroutine init