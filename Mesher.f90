subroutine mesh
    use global_var, only:M, L, x, dx
    implicit none
    integer :: i
    dx=L/M
    do i=1, M
        x(i)=(real(i)-0.5)*dx
    enddo
end subroutine mesh