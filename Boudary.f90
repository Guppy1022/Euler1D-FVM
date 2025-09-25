subroutine bcond
    use global_var, only:M, CV
    implicit none
    integer :: i
    !Transmissive
    do i=1, 3
        CV(1-i, :)=CV(i, :)
        CV(M+i, :)=CV(M+1-i, :)
    enddo
    
    !!Reflective
    !do i=1, 3
    !    CV(1-i, :)=CV(i, :); CV(1-i, 2)=-CV(i, 2)
    !    CV(M+i, :)=CV(M+1-i, :); CV(M+i, 2)=-CV(M+1-i, 2)
    !enddo
end subroutine bcond