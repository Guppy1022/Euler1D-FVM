subroutine WENOZ3(u1, u2, u3, u4, qL, qR)
    implicit none
    real*8, intent(in)  :: u1(3), u2(3), u3(3), u4(3)
    real*8, intent(out) :: qL(3), qR(3)
    integer             :: j
    real*8              :: L(3, 3), R(3, 3), v1(3), v2(3), v3(3), v4(3), vL(3), vR(3)
    real*8              :: b1(3), b2(3), tau(3), a1(3), a2(3), w1(3), w2(3)
    real*8, parameter   :: c1=1.0/3.0, c2=2.0/3.0, eps=10e-20
    !u1:i-1/j-1    u2:i/j    u3:i+1/j+1    u4:i+2/j+2
    
    !Get right and left eigenmatrix
    call Eigen_RL(u2, u3, R, L)
    !Physical space to Characteristic space
    do j=1, 3
        v1(j)=L(j, 1)*u1(1)+L(j, 2)*u1(2)+L(j, 3)*u1(3)
        v2(j)=L(j, 1)*u2(1)+L(j, 2)*u2(2)+L(j, 3)*u2(3)
        v3(j)=L(j, 1)*u3(1)+L(j, 2)*u3(2)+L(j, 3)*u3(3)
        v4(j)=L(j, 1)*u4(1)+L(j, 2)*u4(2)+L(j, 3)*u4(3)
    enddo
    !reconstruct UL, stencil:{i-1, i, i+1}
    !                               ^
    !                               |
    !                             i+1/2
        
    !Smooth indicators
    b1(:)=(v1(:)-v2(:))**2
    b2(:)=(v2(:)-v3(:))**2
    !Global smooth indicators
    tau(:)=abs(b1(:)-b2(:))
    !Nonlinear weights
    a1(:)=c1*(1.0+(tau(:)/(b1(:)+eps))**2)
    a2(:)=c2*(1.0+(tau(:)/(b2(:)+eps))**2)
    w1(:)=a1(:)/(a1(:)+a2(:))
    w2(:)=a2(:)/(a1(:)+a2(:))
    !Weighted sum
    vL(:)=w1(:)*(-0.5*v1(:)+1.5*v2(:))+w2(:)*(0.5*v2(:)+0.5*v3(:))

    !reconstruct UR, stencil:{i,i+1,i+2}
    !                          ^
    !                          |
    !                        i+1/2
    b1(:)=(v4(:)-v3(:))**2
    b2(:)=(v3(:)-v2(:))**2
    tau(:)=abs(b1(:)-b2(:))
    a1(:)=c1*(1.0+(tau(:)/(b1(:)+eps))**2)
    a2(:)=c2*(1.0+(tau(:)/(b2(:)+eps))**2)
    w1(:)=a1(:)/(a1(:)+a2(:))
    w2(:)=a2(:)/(a1(:)+a2(:))
    vR(:)=w1(:)*(-0.5*v4(:)+1.5*v3(:))+w2(:)*(0.5*v3(:)+0.5*v2(:))
    
    !Characteristic space to Physical space
    do j=1, 3
        qL(j)=R(j, 1)*vL(1)+R(j, 2)*vL(2)+R(j, 3)*vL(3)
        qR(j)=R(j, 1)*vR(1)+R(j, 2)*vR(2)+R(j, 3)*vR(3)
    enddo
end subroutine WENOZ3

subroutine WENOZ5(u1, u2, u3, u4, u5, u6, qL, qR)
!Reconstruct uL and uR at i+1/2
!u(i-2) u(i-1) u( i ) u(i+1) u(i+2) u(i+3)
!  ^      ^      ^      ^      ^      ^
!  |      |      |      |      |      |
!  u1     u2     u3     u4     u5     u6
    implicit none
    real*8, intent(in)  :: u1(3), u2(3), u3(3), u4(3), u5(3), u6(3)
    real*8, intent(out) :: qL(3), qR(3)
    real*8              :: R(3, 3), L(3, 3), vL(3), vR(3)
    real*8              :: v1(3), v2(3), v3(3), v4(3), v5(3), v6(3)
    real*8              :: c(3), b(3, 3), tau(3), alpha(3, 3), w(3, 3), q(3, 3)
    integer             :: j
    real*8, parameter   :: eps=10e-20
    
    !Get right and left eigenmatrix
    call Eigen_RL(u3, u4, R, L)
    
    !Physical space to Characteristic space
    do j=1, 3
        v1(j)=L(j, 1)*u1(1)+L(j, 2)*u1(2)+L(j, 3)*u1(3)
        v2(j)=L(j, 1)*u2(1)+L(j, 2)*u2(2)+L(j, 3)*u2(3)
        v3(j)=L(j, 1)*u3(1)+L(j, 2)*u3(2)+L(j, 3)*u3(3)
        v4(j)=L(j, 1)*u4(1)+L(j, 2)*u4(2)+L(j, 3)*u4(3)
        v5(j)=L(j, 1)*u5(1)+L(j, 2)*u5(2)+L(j, 3)*u5(3)
        v6(j)=L(j, 1)*u6(1)+L(j, 2)*u6(2)+L(j, 3)*u6(3)
    enddo
    
    !Linear weights
    c(1)=1.0/10.0
    c(2)=3.0/5.0
    c(3)=3.0/10.0
    !Left state, S={i-2, i-1, i, i+1, i+2}
    !Smooth indicators
    !S1={i-2, i-1, i}
    b(1, :)=13.0/12.0*(v1(:)-2.0*v2(:)+v3(:))**2+1.0/4.0*(v1(:)-4.0*v2(:)+3.0*v3(:))**2
    !S2={i-1, i, i+1}
    b(2, :)=13.0/12.0*(v2(:)-2.0*v3(:)+v4(:))**2+1.0/4.0*(v2(:)-v4(:))**2
    !S3={i, i+1, i+2}
    b(3, :)=13.0/12.0*(v3(:)-2.0*v4(:)+v5(:))**2+1.0/4.0*(3.0*v3(:)-4.0*v4(:)+v5(:))**2
    !Global smooth indicators
    tau(:)=abs(b(1, :)-b(3, :))
    !Nonlinear weights
    do j=1, 3
        alpha(j, :)=c(j)*(1.0+(tau(:)/(b(j, :)+eps))**2)
    enddo
    do j=1, 3
        w(j, :)=alpha(j, :)/(alpha(1, :)+alpha(2, :)+alpha(3, :))
    enddo
    q(1, :)= 1.0/3.0*v1(:)-7.0/6.0*v2(:)+11.0/6.0*v3(:)
    q(2, :)=-1.0/6.0*v2(:)+5.0/6.0*v3(:)+ 1.0/3.0*v4(:)
    q(3, :)= 1.0/3.0*v3(:)+5.0/6.0*v4(:)- 1.0/6.0*v5(:)
    !Weighted sum
    vL(:)=w(1, :)*q(1, :)+w(2, :)*q(2, :)+w(3, :)*q(3, :)

    !Right state, S={i-1, i, i+1, i+2, i+3}
    !Smooth indicators
    !S1={i+3, i+2, i+1}
    b(1, :)=13.0/12.0*(v6(:)-2.0*v5(:)+v4(:))**2+1.0/4.0*(v6(:)-4.0*v5(:)+3.0*v4(:))**2
    !S2={i+2, i+1, i}
    b(2, :)=13.0/12.0*(v5(:)-2.0*v4(:)+v3(:))**2+1.0/4.0*(v5(:)-v3(:))**2
    !S3={i+1, i, i-1}
    b(3, :)=13.0/12.0*(v4(:)-2.0*v3(:)+v2(:))**2+1.0/4.0*(3.0*v4(:)-4.0*v3(:)+v2(:))**2
    !Nonlinear weights
    !Global smooth indicators
    tau(:)=abs(b(1, :)-b(3, :))
    !Nonlinear weights
    do j=1, 3
        alpha(j, :)=c(j)*(1.0+(tau(:)/(b(j, :)+eps))**2)
    enddo
    do j=1, 3
        w(j, :)=alpha(j, :)/(alpha(1, :)+alpha(2, :)+alpha(3, :))
    enddo
    q(1, :)= 1.0/3.0*v6(:)-7.0/6.0*v5(:)+11.0/6.0*v4(:)
    q(2, :)=-1.0/6.0*v5(:)+5.0/6.0*v4(:)+ 1.0/3.0*v3(:)
    q(3, :)= 1.0/3.0*v4(:)+5.0/6.0*v3(:)- 1.0/6.0*v2(:)
    !Weighted sum
    vR(:)=w(1, :)*q(1, :)+w(2, :)*q(2, :)+w(3, :)*q(3, :)
    !Characteristic space to Physical space
    do j=1, 3
        qL(j)=R(j, 1)*vL(1)+R(j, 2)*vL(2)+R(j, 3)*vL(3)
        qR(j)=R(j, 1)*vR(1)+R(j, 2)*vR(2)+R(j, 3)*vR(3)
    enddo
end subroutine WENOZ5

subroutine WENOZ3_with_der(u1, u2, u3, u4, qL, qR, qLx, qRx)
    use global_var, only:dx
    implicit none
    real*8, intent(in)  :: u1(3), u2(3), u3(3), u4(3)
    real*8, intent(out) :: qL(3), qR(3), qLx(3), qRx(3)
    integer             :: j
    real*8              :: L(3, 3), R(3, 3), v1(3), v2(3), v3(3), v4(3), vL(3), vR(3), vLx(3), vRx(3)
    real*8              :: b1(3), b2(3), tau(3), a1(3), a2(3), w1(3), w2(3)
    real*8, parameter   :: c1=1.0/3.0, c2=2.0/3.0, eps=10e-20
    !u1:i-1/j-1    u2:i/j    u3:i+1/j+1    u4:i+2/j+2
    
    !Get right and left eigenmatrix
    call Eigen_RL(u2, u3, R, L)
    !Physical space to Characteristic space
    do j=1, 3
        v1(j)=L(j, 1)*u1(1)+L(j, 2)*u1(2)+L(j, 3)*u1(3)
        v2(j)=L(j, 1)*u2(1)+L(j, 2)*u2(2)+L(j, 3)*u2(3)
        v3(j)=L(j, 1)*u3(1)+L(j, 2)*u3(2)+L(j, 3)*u3(3)
        v4(j)=L(j, 1)*u4(1)+L(j, 2)*u4(2)+L(j, 3)*u4(3)
    enddo
    !reconstruct UL, stencil:{i-1, i, i+1}
    !                               ^
    !                               |
    !                             i+1/2
        
    !Smooth indicators
    b1(:)=(v1(:)-v2(:))**2
    b2(:)=(v2(:)-v3(:))**2
    !Global smooth indicators
    tau(:)=abs(b1(:)-b2(:))
    !Nonlinear weights
    a1(:)=c1*(1.0+(tau(:)/(b1(:)+eps))**2)
    a2(:)=c2*(1.0+(tau(:)/(b2(:)+eps))**2)
    w1(:)=a1(:)/(a1(:)+a2(:))
    w2(:)=a2(:)/(a1(:)+a2(:))
    !Weighted sum
    vL(:)=w1(:)*(-0.5*v1(:)+1.5*v2(:))+w2(:)*(0.5*v2(:)+0.5*v3(:))
    vLx(:)=(w1(:)*(v2(:)-v1(:))+w2(:)*(v3(:)-v2(:)))/dx

    !reconstruct UR, stencil:{i,i+1,i+2}
    !                          ^
    !                          |
    !                        i+1/2
    b1(:)=(v4(:)-v3(:))**2
    b2(:)=(v3(:)-v2(:))**2
    tau(:)=abs(b1(:)-b2(:))
    a1(:)=c1*(1.0+(tau(:)/(b1(:)+eps))**2)
    a2(:)=c2*(1.0+(tau(:)/(b2(:)+eps))**2)
    w1(:)=a1(:)/(a1(:)+a2(:))
    w2(:)=a2(:)/(a1(:)+a2(:))
    vR(:)=w1(:)*(-0.5*v4(:)+1.5*v3(:))+w2(:)*(0.5*v3(:)+0.5*v2(:))
    vRx(:)=(w1(:)*(v3(:)-v4(:))+w2(:)*(v2(:)-v3(:)))/dx
    
    !Characteristic space to Physical space
    do j=1, 3
        qL(j)=R(j, 1)*vL(1)+R(j, 2)*vL(2)+R(j, 3)*vL(3)
        qR(j)=R(j, 1)*vR(1)+R(j, 2)*vR(2)+R(j, 3)*vR(3)
        qLx(j)=R(j, 1)*vLx(1)+R(j, 2)*vLx(2)+R(j, 3)*vLx(3)
        qRx(j)=R(j, 1)*vRx(1)+R(j, 2)*vRx(2)+R(j, 3)*vRx(3)
    enddo
end subroutine WENOZ3_with_der

subroutine WENOZ5_with_der(u1, u2, u3, u4, u5, u6, qL, qR, qLx, qRx)
!Reconstruct uL and uR at i+1/2
!u(i-2) u(i-1) u( i ) u(i+1) u(i+2) u(i+3)
!  ^      ^      ^      ^      ^      ^
!  |      |      |      |      |      |
!  u1     u2     u3     u4     u5     u6
    use global_var, only:dx
    implicit none
    real*8, intent(in)  :: u1(3), u2(3), u3(3), u4(3), u5(3), u6(3)
    real*8, intent(out) :: qL(3), qR(3), qLx(3), qRx(3)
    real*8              :: R(3, 3), L(3, 3), vL(3), vR(3), vLx(3), vRx(3)
    real*8              :: v1(3), v2(3), v3(3), v4(3), v5(3), v6(3)
    real*8              :: c(3), b(3, 3), tau(3), alpha(3, 3), w(3, 3), q(3, 3), qx(3, 3)
    integer             :: j
    real*8, parameter   :: eps=1.0d-20
    
    !Get right and left eigenmatrix
    call Eigen_RL(u3, u4, R, L)
    
    !Physical space to Characteristic space
    do j=1, 3
        v1(j)=L(j, 1)*u1(1)+L(j, 2)*u1(2)+L(j, 3)*u1(3)
        v2(j)=L(j, 1)*u2(1)+L(j, 2)*u2(2)+L(j, 3)*u2(3)
        v3(j)=L(j, 1)*u3(1)+L(j, 2)*u3(2)+L(j, 3)*u3(3)
        v4(j)=L(j, 1)*u4(1)+L(j, 2)*u4(2)+L(j, 3)*u4(3)
        v5(j)=L(j, 1)*u5(1)+L(j, 2)*u5(2)+L(j, 3)*u5(3)
        v6(j)=L(j, 1)*u6(1)+L(j, 2)*u6(2)+L(j, 3)*u6(3)
    enddo
    
    !Linear weights
    c(1)=1.0d0/10.0d0
    c(2)=3.0d0/5.0d0
    c(3)=3.0d0/10.0d0
    !Left state, S={i-2, i-1, i, i+1, i+2}
    !Smooth indicators
    !S1={i-2, i-1, i}
    b(1, :)=13.0d0/12.0d0*(v1(:)-2.0d0*v2(:)+v3(:))**2+1.0d0/4.0d0*(v1(:)-4.0d0*v2(:)+3.0d0*v3(:))**2
    !S2={i-1, i, i+1}
    b(2, :)=13.0d0/12.0d0*(v2(:)-2.0d0*v3(:)+v4(:))**2+1.0d0/4.0d0*(v2(:)-v4(:))**2
    !S3={i, i+1, i+2}
    b(3, :)=13.0d0/12.0d0*(v3(:)-2.0d0*v4(:)+v5(:))**2+1.0d0/4.0d0*(3.0d0*v3(:)-4.0d0*v4(:)+v5(:))**2
    !Global smooth indicators
    tau(:)=abs(b(1, :)-b(3, :))
    !Nonlinear weights
    do j=1, 3
        alpha(j, :)=c(j)*(1.0d0+(tau(:)/(b(j, :)+eps))**2)
    enddo
    do j=1, 3
        w(j, :)=alpha(j, :)/(alpha(1, :)+alpha(2, :)+alpha(3, :))
    enddo
    q(1, :)= 1.0d0/3.0d0*v1(:)-7.0d0/6.0d0*v2(:)+11.0d0/6.0d0*v3(:)
    q(2, :)=-1.0d0/6.0d0*v2(:)+5.0d0/6.0d0*v3(:)+ 1.0d0/3.0d0*v4(:)
    q(3, :)= 1.0d0/3.0d0*v3(:)+5.0d0/6.0d0*v4(:)- 1.0d0/6.0d0*v5(:)
    qx(1, :)=(v1(:)-3.0d0*v2(:)+2.0d0*v3(:))/dx
    qx(2, :)=(-v3(:)+v4(:))/dx
    qx(3, :)=(2.0d0*v3(:)-3.0d0*v4(:)+v5(:))/dx
    !Weighted sum
    vL(:)=w(1, :)*q(1, :)+w(2, :)*q(2, :)+w(3, :)*q(3, :)
    vLx(:)=w(1, :)*qx(1, :)+w(2, :)*qx(2, :)+w(3, :)*qx(3, :)

    !Right state, S={i-1, i, i+1, i+2, i+3}
    !Smooth indicators
    !S1={i+3, i+2, i+1}
    b(1, :)=13.0d0/12.0d0*(v6(:)-2.0d0*v5(:)+v4(:))**2+1.0d0/4.0d0*(v6(:)-4.0d0*v5(:)+3.0d0*v4(:))**2
    !S2={i+2, i+1, i}
    b(2, :)=13.0d0/12.0d0*(v5(:)-2.0d0*v4(:)+v3(:))**2+1.0d0/4.0d0*(v5(:)-v3(:))**2
    !S3={i+1, i, i-1}
    b(3, :)=13.0d0/12.0d0*(v4(:)-2.0d0*v3(:)+v2(:))**2+1.0d0/4.0d0*(3.0d0*v4(:)-4.0d0*v3(:)+v2(:))**2
    !Nonlinear weights
    !Global smooth indicators
    tau(:)=abs(b(1, :)-b(3, :))
    !Nonlinear weights
    do j=1, 3
        alpha(j, :)=c(j)*(1.0d0+(tau(:)/(b(j, :)+eps))**2)
    enddo
    do j=1, 3
        w(j, :)=alpha(j, :)/(alpha(1, :)+alpha(2, :)+alpha(3, :))
    enddo
    q(1, :)= 1.0d0/3.0d0*v6(:)-7.0d0/6.0d0*v5(:)+11.0d0/6.0d0*v4(:)
    q(2, :)=-1.0d0/6.0d0*v5(:)+5.0d0/6.0d0*v4(:)+ 1.0d0/3.0d0*v3(:)
    q(3, :)= 1.0d0/3.0d0*v4(:)+5.0d0/6.0d0*v3(:)- 1.0d0/6.0d0*v2(:)
    qx(1, :)=(v6(:)-3.0d0*v5(:)+2.0d0*v4(:))/dx
    qx(2, :)=(-v4(:)+v3(:))/dx
    qx(3, :)=(2.0d0*v4(:)-3.0d0*v3(:)+v2(:))/dx
    
    !Weighted sum
    vR(:)=w(1, :)*q(1, :)+w(2, :)*q(2, :)+w(3, :)*q(3, :)
    vRx(:)=w(1, :)*qx(1, :)+w(2, :)*qx(2, :)+w(3, :)*qx(3, :)
    !Characteristic space to Physical space
    do j=1, 3
        qL(j)=R(j, 1)*vL(1)+R(j, 2)*vL(2)+R(j, 3)*vL(3)
        qR(j)=R(j, 1)*vR(1)+R(j, 2)*vR(2)+R(j, 3)*vR(3)
        qLx(j)=R(j, 1)*vLx(1)+R(j, 2)*vLx(2)+R(j, 3)*vLx(3)
        qRx(j)=R(j, 1)*vRx(1)+R(j, 2)*vRx(2)+R(j, 3)*vRx(3)
    enddo
end subroutine WENOZ5_with_der

subroutine MUSCL3(u1, u2, u3, u4, qL, qR)
    implicit none
    real*8, intent(in)  :: u1(3), u2(3), u3(3), u4(3)
    real*8, intent(out) :: qL(3), qR(3)
    real*8              :: um(3), up(3), s(3), eps = 1.0d-6
    
    !uL
    up = u3 - u2
    um = u2 - u1
     s = (2.0d0*up*um + eps)/(up*up + um*um + eps) !Van Albada limiter
    qL = u2 + 0.25d0*s*((1.0d0 + 1.0d0/3.0d0*s)*up + (1.0d0 - 1.0d0/3.0d0*s)*um)
    
    !uR
    up = u4 - u3
    um = u3 - u2
     s = (2.0d0*up*um + eps)/(up*up + um*um + eps)
    qR = u3 - 0.25d0*s*((1.0d0 - 1.0d0/3.0d0*s)*up + (1.0d0 + 1.0d0/3.0d0*s)*um)
end subroutine MUSCL3

subroutine TENO5(u1, u2, u3, u4, u5, u6, qL, qR)
    implicit none
    real*8, intent(in)  :: u1(3), u2(3), u3(3), u4(3), u5(3), u6(3)
    real*8, intent(out) :: qL(3), qR(3)
    integer             :: j, k
    real*8              :: L(3, 3), R(3, 3), v1(3), v2(3), v3(3), v4(3), v5(3), v6(3), vL(3), vR(3)
    real*8              :: g(3, 3), chi(3, 3), delta(3, 3), q(3, 3), tau(3), temp(3)
    !smooth indicator
    real*8 :: b(3, 3) = 0.0d0
    !non-linear weights
    real*8 :: w(3, 3) = 0.0d0
    
    !TENO threshold
    real*8 :: C_T = 1.0d-5
    !Linear weights
    real*8 :: d(3) = (/0.05d0, 0.55d0, 0.4d0/)
    !parameter for smooth indicator
    real*8 :: eps = 1.0d-6
    integer :: qq = 6
    
    !Physical space to Characteristic space
    call Eigen_RL(u3, u4, R, L)
    do j=1, 3
        v1(j)=L(j, 1)*u1(1)+L(j, 2)*u1(2)+L(j, 3)*u1(3)
        v2(j)=L(j, 1)*u2(1)+L(j, 2)*u2(2)+L(j, 3)*u2(3)
        v3(j)=L(j, 1)*u3(1)+L(j, 2)*u3(2)+L(j, 3)*u3(3)
        v4(j)=L(j, 1)*u4(1)+L(j, 2)*u4(2)+L(j, 3)*u4(3)
        v5(j)=L(j, 1)*u5(1)+L(j, 2)*u5(2)+L(j, 3)*u5(3)
        v6(j)=L(j, 1)*u6(1)+L(j, 2)*u6(2)+L(j, 3)*u6(3)
    enddo
    
    !Left state, S={i-2, i-1, i, i+1, i+2}
    !Smooth indicators
    !S1={i-2, i-1, i}
    b(1, :)=13.0d0/12.0d0*(v1(:)-2.0d0*v2(:)+v3(:))**2+1.0d0/4.0d0*(v1(:)-4.0d0*v2(:)+3.0d0*v3(:))**2
    !S2={i-1, i, i+1}
    b(2, :)=13.0d0/12.0d0*(v2(:)-2.0d0*v3(:)+v4(:))**2+1.0d0/4.0d0*(v2(:)-v4(:))**2
    !S3={i, i+1, i+2}
    b(3, :)=13.0d0/12.0d0*(v3(:)-2.0d0*v4(:)+v5(:))**2+1.0d0/4.0d0*(3.0d0*v3(:)-4.0d0*v4(:)+v5(:))**2
    !Global smooth indicators
    tau(:)=abs(b(1, :)-b(3, :))
    
    do j=1, 3
        g(j, :)=(1.0d0+tau(:)/(b(j, :)+eps))**qq
    enddo
    do j=1, 3
        chi(j, :)=g(j, :)/(g(1, :)+g(2, :)+g(3, :))
    enddo
    
    do k = 1, 3
        do j = 1, 3
            if(chi(k, j) < C_T)then
                delta(k, j) = 0.0d0
            else
                delta(k, j) = 1.0d0
            end if
        end do
    end do
    
    do j = 1, 3
        temp(j) = d(1)*delta(1, j) + d(2)*delta(2, j) + d(3)*delta(3, j)
    end do
    do k = 1, 3
        w(k, :) = d(k)*delta(k, :)/temp(:)
    end do
    
    q(1, :)= 1.0d0/3.0d0*v1(:)-7.0d0/6.0d0*v2(:)+11.0d0/6.0d0*v3(:)
    q(2, :)=-1.0d0/6.0d0*v2(:)+5.0d0/6.0d0*v3(:)+ 1.0d0/3.0d0*v4(:)
    q(3, :)= 1.0d0/3.0d0*v3(:)+5.0d0/6.0d0*v4(:)- 1.0d0/6.0d0*v5(:)
    !Weighted sum
    vL(:)=w(1, :)*q(1, :)+w(2, :)*q(2, :)+w(3, :)*q(3, :)
    
    !Right state, S={i-1, i, i+1, i+2, i+3}
    !Smooth indicators
    !S1={i+3, i+2, i+1}
    b(1, :)=13.0d0/12.0d0*(v6(:)-2.0d0*v5(:)+v4(:))**2+1.0d0/4.0d0*(v6(:)-4.0d0*v5(:)+3.0d0*v4(:))**2
    !S2={i+2, i+1, i}
    b(2, :)=13.0d0/12.0d0*(v5(:)-2.0d0*v4(:)+v3(:))**2+1.0d0/4.0d0*(v5(:)-v3(:))**2
    !S3={i+1, i, i-1}
    b(3, :)=13.0d0/12.0d0*(v4(:)-2.0d0*v3(:)+v2(:))**2+1.0d0/4.0d0*(3.0d0*v4(:)-4.0d0*v3(:)+v2(:))**2
    !Nonlinear weights
    !Global smooth indicators
    tau(:)=abs(b(1, :)-b(3, :))
    
    do j=1, 3
        g(j, :)=(1.0d0+tau(:)/(b(j, :)+eps))**qq
    enddo
    do j=1, 3
        chi(j, :)=g(j, :)/(g(1, :)+g(2, :)+g(3, :))
    enddo
    
    do k = 1, 3
        do j = 1, 3
            if(chi(k, j) < C_T)then
                delta(k, j) = 0.0d0
            else
                delta(k, j) = 1.0d0
            end if
        end do
    end do
    
    do j = 1, 3
        temp(j) = d(1)*delta(1, j) + d(2)*delta(2, j) + d(3)*delta(3, j)
    end do
    do k = 1, 3
        w(k, :) = d(k)*delta(k, :)/temp(:)
    end do
    
    q(1, :)= 1.0d0/3.0d0*v6(:)-7.0d0/6.0d0*v5(:)+11.0d0/6.0d0*v4(:)
    q(2, :)=-1.0d0/6.0d0*v5(:)+5.0d0/6.0d0*v4(:)+ 1.0d0/3.0d0*v3(:)
    q(3, :)= 1.0d0/3.0d0*v4(:)+5.0d0/6.0d0*v3(:)- 1.0d0/6.0d0*v2(:)
    !Weighted sum
    vR(:)=w(1, :)*q(1, :)+w(2, :)*q(2, :)+w(3, :)*q(3, :)
    
    do j=1, 3
        qL(j)=R(j, 1)*vL(1)+R(j, 2)*vL(2)+R(j, 3)*vL(3)
        qR(j)=R(j, 1)*vR(1)+R(j, 2)*vR(2)+R(j, 3)*vR(3)
    end do
end subroutine TENO5