program main
    implicit none
    real*8 :: start, finish
    call alloc  !分配内存
    call mesh   !划分网格
    call init   !初始化流场
    call CPU_TIME(start)
    call solver !求解
    call CPU_TIME(finish)
    write(*, *)'CPU time  =', finish-start
    read(*, *)
    call output !输出数据
end program main