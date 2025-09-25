subroutine RK2_update(RKS)
    use global_var, only:M, CV, R, dt
    implicit none
    integer, intent(in) :: RKS
    integer :: i
    real*8  :: CV0(-2:M+3, 3), CV1(-2:M+3, 3), R0(M, 3), R1(M, 3)
    select case(RKS)
    case(1)
        R0=R
        CV0=CV
        do i=1, M
            CV(i, :)=CV0(i, :)+dt*R0(i, :)
        enddo
    case(2)
        R1=R
        CV1=CV
        do i=1, M
            CV(i, :)=0.5*(CV0(i, :)+CV1(i, :))+0.5*dt*R1(i, :)
        enddo
    end select
end subroutine RK2_update
 
subroutine RK3_update(RKS)
    use global_var, only:M, CV, R, dt
    implicit none
    integer, intent(in) :: RKS
    integer :: i
    real*8  :: CV0(-2:M+3, 3), CV1(-2:M+3, 3), CV2(-2:M+3, 3), R0(M, 3), R1(M, 3), R2(M, 3)
    select case(RKS)
    case(1)
        R0=R
        CV0=CV
        do i=1, M
            CV(i, :)=CV0(i, :)+dt*R0(i, :)
        enddo
    case(2)
        R1=R
        CV1=CV
        do i=1, M
            CV(i, :)=0.75*CV0(i, :)+0.25*CV1(i, :)+0.25*dt*R1(i, :)
        enddo
    case(3)
        R2=R
        CV2=CV
        do i=1, M
            CV(i, :)=1.0/3.0*CV0(i, :)+2.0/3.0*CV2(i, :)+2.0/3.0*dt*R2(i, :)
        enddo
    end select
end subroutine RK3_update

subroutine RK4_update(RKS)
    use global_var, only:M, CV, R, dt
    implicit none
    integer, intent(in) :: RKS
    integer :: i
    real*8  :: CV0(-2:M+3, 3), CV1(-2:M+3, 3), CV2(-2:M+3, 3), CV3(-2:M+3, 3), R0(M, 3), R1(M, 3), R2(M, 3), R3(M, 3)
    select case(RKS)
    case(1)
        R0=R
        CV0=CV
        do i=1, M
            CV(i, :)=CV0(i, :)+0.5*dt*R0(i, :)
        enddo
    case(2)
        R1=R
        CV1=CV
        do i=1, M
            CV(i, :)=CV0(i, :)+0.5*dt*R1(i, :)
        enddo
    case(3)
        R2=R
        CV2=CV
        do i=1, M
            CV(i, :)=CV0(i, :)+dt*R2(i, :)
        enddo
    case(4)
        R3=R
        CV3=CV
        do i=1, M
            CV(i, :)=1.0/3.0*(-CV0(i, :)+CV1(i, :)+2.0*CV2(i, :)+CV3(i, :))+1.0/6.0*dt*R3(i, :)
        enddo
    end select
end subroutine RK4_update

!subroutine TSFO(GRPS)
!    use global_var, only:M, CV, G_state, dt, dx, qLx, qRx
!    implicit none
!    integer, intent(in) :: GRPS
!    real*8  :: A(3, 3), A_plus(3, 3), A_minus(3, 3), ut(0:M, 3), ft(0:M, 3), ftn(0:M, 3), fn(0:M, 3), f1(0:M, 3), f_4th(0:M, 3), u14(0:M, 3), un(-2:M+3, 3), Uroe(3)
!    integer :: i
!    do i=0, M
!        !call Jacobi_Roe(G_state(i, :), A)
!        call Jacobi_Roe(CV(i, :), CV(i+1, :), A, Uroe)
!        call Split_Jacobi(Uroe, A_plus, A_minus)
!        call get_ut(A_plus, A_minus, qLx(i, :), qRx(i, :), ut(i, :))
!        call get_ft(A, ut(i, :), ft(i, :))
!    enddo
!    
!    select case(GRPS)
!    case(1)
!        un=CV
!        ftn=ft
!        do i=0, M
!            call U2F(G_state(i, :), fn(i, :))
!            f1(i, :)=fn(i, :)+dt/4.0*ftn(i, :)
!            !u14(i, :)=G_state(i, :)+dt/4.0*ut(i, :)
!            !call U2F(G_state(i, :), fn(i, :))
!            !call U2F(u14(i, :), f1(i, :))
!            if(i>=1)then
!                CV(i, :)=un(i, :)-dt/dx/2.0*(f1(i, :)-f1(i-1, :))
!            endif
!        enddo
!    case(2)
!        do i=0, M
!            f_4th(i, :)=fn(i, :)+dt/6.0*(ftn(i, :)+2.0*ft(i, :))
!            if(i>=1)then
!                CV(i, :)=un(i, :)-dt/dx*(f_4th(i, :)-f_4th(i-1, :))
!            endif
!        enddo
!    end select
!end subroutine TSFO

subroutine TSFO(GRPS)
    use global_var, only:M, CV, G_state, dt, dx, qLx, qRx, ut
    implicit none
    integer, intent(in) :: GRPS
    real*8  :: A(3, 3), A_plus(3, 3), A_minus(3, 3), ft(0:M, 3), ftn(0:M, 3), fn(0:M, 3), f1(0:M, 3), f_4th(0:M, 3), u14(0:M, 3), un(-2:M+3, 3)
    integer :: i
    do i=0, M
        call Jacobi(G_state(i, :), A)
        call get_ft(A, ut(i, :), ft(i, :))
    enddo
    
    select case(GRPS)
    case(1)
        un=CV
        ftn=ft
        do i=0, M
            call U2F(G_state(i, :), fn(i, :))
            f1(i, :)=fn(i, :)+dt/4.0*ftn(i, :)
            !u14(i, :)=G_state(i, :)+dt/4.0*ut(i, :)
            !call U2F(G_state(i, :), fn(i, :))
            !call U2F(u14(i, :), f1(i, :))
            if(i>=1)then
                CV(i, :)=un(i, :)-dt/dx/2.0*(f1(i, :)-f1(i-1, :))
            endif
        enddo
    case(2)
        do i=0, M
            f_4th(i, :)=fn(i, :)+dt/6.0*(ftn(i, :)+2.0*ft(i, :))
            if(i>=1)then
                CV(i, :)=un(i, :)-dt/dx*(f_4th(i, :)-f_4th(i-1, :))
            endif
        enddo
    end select
end subroutine TSFO

subroutine FVMGRP(stage)
    use global_var, only: M, CV, R, dt, dx
    implicit none
    integer, intent(in) :: stage
    real*8, allocatable :: A(:, :), Jl(:, :), Jr(:, :), ARn(:, :), AR(:, :), CVn(:, :), Rn(:, :)
    integer :: i, index
    real(8) :: uL(3), uR(3)
    allocate(A(3, 3), Jl(3, 3), Jr(3, 3), ARn(M, 3), AR(M, 3), CVn(-2:M+3, 3), Rn(M, 3))
    ARn = 0.0
    AR = 0.0
    select case(stage)
    case(1)
        CVn = CV
         Rn = R
        do i = 1, M
            index = i
            uL(:) = CVn(i-1, :); uR(:) = CVn(i, :)
            call Jacobi_absRoe(uL, uR, Jl, index)
            uL(:) = CVn(i, :); uR(:) = CVn(i+1, :)
            call Jacobi_absRoe(uL, uR, Jr, index)
            A = -(Jl+Jr)/dx/2.0
            ARn(i, 1) = A(1, 1)*Rn(i, 1) + A(1, 2)*Rn(i, 2) + A(1, 3)*Rn(i, 3)
            ARn(i, 2) = A(2, 1)*Rn(i, 1) + A(2, 2)*Rn(i, 2) + A(2, 3)*Rn(i, 3)
            ARn(i, 3) = A(3, 1)*Rn(i, 1) + A(3, 2)*Rn(i, 2) + A(3, 3)*Rn(i, 3)
            CV(i, :)=CVn(i, :)+0.5*dt*Rn(i, :)+0.125*dt*dt*ARn(i, :)
        end do
    case(2)
        do i = 1, M
            index = i
            uL(:) = CVn(i-1, :); uR(:) = CVn(i, :)
            call Jacobi_absRoe(uL, uR, Jl, index)
            uL(:) = CVn(i, :); uR(:) = CVn(i+1, :)
            call Jacobi_absRoe(uL, uR, Jr, index)
            A = -(Jl+Jr)/dx/2.0
            AR(i, 1) = A(1, 1)*R(i, 1) + A(1, 2)*R(i, 2) + A(1, 3)*R(i, 3)
            AR(i, 2) = A(2, 1)*R(i, 1) + A(2, 2)*R(i, 2) + A(2, 3)*R(i, 3)
            AR(i, 3) = A(3, 1)*R(i, 1) + A(3, 2)*R(i, 2) + A(3, 3)*R(i, 3)
            CV(i, :)=CVn(i, :)+dt*Rn(i, :)+1.0/6.0*dt*dt*(ARn(i, :)+2.0*AR(i, :))
        end do
    end select
end subroutine

subroutine LW_update(LWS)
    use global_var, only:M, CV, R, JR, dt
    integer, intent(in) :: LWS
    integer             :: i
    real*8              :: CVn(-2:M+3, 3), Rn(M, 3), JRn(M, 3)
    if(LWS==1)then
        !Store Un and Rn and JRn
        CVn=CV
        Rn=R
        JRn=JR
        do i=1, M
            CV(i, :)=CVn(i, :)+0.5*dt*Rn(i, :)+0.125*dt*dt*JRn(i, :)
        enddo
    elseif(LWS==2)then
        do i=1, M
            CV(i, :)=CVn(i, :)+dt*Rn(i, :)+1.0/6.0*dt*dt*(JRn(i, :)+2.0*JR(i, :))
        enddo
    endif
end subroutine LW_update