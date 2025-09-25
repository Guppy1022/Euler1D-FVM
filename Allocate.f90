subroutine alloc
    use global_var, only:M, x, CV, R, JR, G_state, qLx, qRx, ut
    allocate(x(M))
    allocate(CV(-2:M+3, 3))
    allocate(R(M, 3))
    allocate(JR(M, 3))
    allocate(G_state(0:M, 3), qLx(0:M, 3), qRx(0:M, 3), ut(0:M, 3))
end subroutine alloc