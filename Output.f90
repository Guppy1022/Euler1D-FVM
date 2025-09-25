subroutine output
    use global_var, only:M, CV, gamma, x, outputFileName
    integer :: i, FEXIST, RES
    real*8  :: u, p, e
    character(80) :: dir, folder_name
    folder_name = './output/'
    INQUIRE(DIRECTORY=TRIM(folder_name),EXIST=FEXIST)
    IF(.not.FEXIST) THEN
        WRITE(*,*) 'The folder does not existing, now create it...'
            res=MAKEDIRQQ(TRIM(folder_name))
        IF (res) THEN
            WRITE (*,*) 'New directory successfully created'
        ELSE
            WRITE (*,*) 'Failed to create directory'
        END IF
    ELSE
        WRITE(*,*) 'The folder already exist.'
    ENDIF
    dir=trim(folder_name(3:))//trim(adjustl(outputFileName))//'.dat'
    open(22, file=dir)
    write(22, *)'variables="X", "Density", "Velocity", "Pressure", "Internal energy"'
    do i=1, M
        u=CV(i, 2)/CV(i, 1)
        p=(gamma-1.0)*(CV(i, 3)-0.5*CV(i, 2)*CV(i, 2)/CV(i, 1))
        e=CV(i, 3)/CV(i, 1)-0.5*u*u
        write(22, 100) x(i), CV(i, 1), u, p, e
100     format(F16.6,x,5(F16.10,x))
    enddo
    close(22)
    stop
end subroutine output