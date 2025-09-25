subroutine solver
    use global_var, only:t, dt, timeout, temporalSheme
    implicit none
    integer :: S !Stage number
    integer :: stage !cycle number
    select case(temporalSheme)
    case('RK2')
        S=2
        do
            call step   !Compute timestep
            do stage=1, S
                call bcond           !Boundary conditon
                call RHS             !Right hand side
                call RK2_update(stage)!Update
            enddo
            t=t+dt
            write(*, *) 'dt  =', dt, '    t  =', t
            if(abs(t-timeout)<=1.0e-6)then
                exit
            endif
        enddo
    case('RK3')
        S=3
        do
            call step   !Compute timestep
            do stage=1, S
                call bcond           !Boundary conditon
                call RHS             !Right hand side
                call RK3_update(stage)!Update
            enddo
            t=t+dt
            write(*, *) 'dt  =', dt, '    t  =', t
            if(abs(t-timeout)<=1.0e-6)then
                exit
            endif
        enddo
    case('RK4')
        S=4
        do
            call step
            do stage=1, S
                call bcond
                call RHS
                call RK4_update(stage)
            enddo
            t=t+dt
            write(*, *) 'dt  =', dt, '    t  =', t
            if(abs(t-timeout)<=1.0e-6)then
                exit
            endif
        enddo
    !case('LW')
    !    S=2
    !    do
    !        call step   !Compute timestep
    !        do stage=1, S
    !            call bcond           !Boundary conditon
    !            call RHS             !Right hand side
    !            call LW_update(stage)!Update
    !        enddo
    !        t=t+dt
    !        write(*, *) 'dt  =', dt, '    t  =', t
    !        if(abs(t-timeout)<=1.0e-6)then
    !            exit
    !        endif
    !    enddo
    !case('TSFO')
    !    S=2
    !    do
    !        call step   !Compute timestep
    !        do stage=1, S
    !            call bcond           !Boundary conditon
    !            call RHS             !Right hand side
    !            call TSFO(stage)!Update
    !        enddo
    !        t=t+dt
    !        write(*, *) 'dt  =', dt, '    t  =', t
    !        if(abs(t-timeout)<=1.0e-6)then
    !            exit
    !        endif
    !    enddo
    !case('FVM-GRP')
    !S=2
    !do
    !    call step   !Compute timestep
    !    do stage=1, S
    !        call RHS             !Right hand side
    !        call FVMGRP(stage)!Update
    !        call bcond           !Boundary conditon
    !    enddo
    !    t=t+dt
    !    write(*, *) 'dt  =', dt, '    t  =', t
    !    if(abs(t-timeout)<=1.0e-6)then
    !        exit
    !    endif
    !enddo
    end select
end subroutine solver