subroutine RHS
    use global_var, only:M, CV, dx, R, Reconstruction, fluxType, JR, temporalSheme, G_state, qLx, qRx, ut, gamma
    implicit none
    integer           :: i, k
    real*8            :: qL(3), qR(3), F(0:M, 3), J(M, 3, 3), A(3, 3), wave_speed(2), derivative(4), source(4), source_star(4)
    real*8            :: rho_L, rho_R, d_rho_L, d_rho_R, u_L, u_R, d_u_L, d_u_R, p_L, p_R, d_p_L, d_p_R, rmid, umid, pmid, lambda, v_L, v_R, d_v_L, d_v_R, eps
    do i=0, M
        !Reconstruction
        select case(Reconstruction)
        case('WENO-Z3')
            !if(temporalSheme=='TSFO')then
            !    call WENOZ3_with_der(CV(i-1, :), CV(i, :), CV(i+1, :), CV(i+2, :), qL, qR, qLx, qRx)
            !else
                call WENOZ3(CV(i-1, :), CV(i, :), CV(i+1, :), CV(i+2, :), qL, qR)
            !endif
        case('WENO-Z5')
            !if(temporalSheme=='TSFO')then
            !    call WENOZ5_with_der(CV(i-2, :), CV(i-1, :), CV(i, :), CV(i+1, :), CV(i+2, :), CV(i+3, :), qL, qR, qLx(i, :), qRx(i, :))
            !else
                call WENOZ5(CV(i-2, :), CV(i-1, :), CV(i, :), CV(i+1, :), CV(i+2, :), CV(i+3, :), qL, qR)
            !endif
        case('MUSCL3')
            call MUSCL3(CV(i-1, :), CV(i, :), CV(i+1, :), CV(i+2, :), qL, qR)
        case('TENO5')
            call TENO5(CV(i-2, :), CV(i-1, :), CV(i, :), CV(i+1, :), CV(i+2, :), CV(i+3, :), qL, qR)
        case('None')
            qL(:) = CV(i, :)
            qR(:) = CV(i+1, :)
        end select
        !Numerical flux
        select case(fluxType)
        case('HLLC')
            call HLLC(qL, qR, G_state(i, :), F(i, :))
        case('Roe')
            call Roe(qL, qR, F(i, :))
        !case('LGRP')
        !    call HLLC_GRP(qL, qR, qLx(i, :), qRx(i, :), G_state(i, :), F(i, :), ut(i, :))
        end select
        if(i>=1)then
            !Compute RHS
            R(i, :)=(F(i-1, :)-F(i, :))/dx
        endif
    enddo
end subroutine RHS