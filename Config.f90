module global_var
    implicit none
    !Configurations
    integer, parameter  :: M=400                                    !Number of computing cells
    real, parameter     :: L=1.0                                    !Domain length
    real*8, parameter   :: timeout=0.15                             !Ouput time
    real, parameter     :: CFL=0.6                                  !CFL coefficient
    real, parameter     :: gamma=1.4                                !Specific heat coefficient
    character(10)       :: Reconstruction='WENO-Z3'                 !Reconstruction scheme [None /WENO-Z3 / WENO-Z5 / MUSCL3 / TENO5]
    character(10)       :: fluxType='HLLC'                          !Numerical flux scheme [Roe / HLLC]
    character(10)       :: temporalSheme='RK3'						!Temporal sheme        [RK2/ RK3 / RK4]
    character(80)       :: outputFileName='shocktube'       !Filename of output
    !Global variables
    real*8, allocatable :: CV(:, :)                                 !Conservative variables
    real*8, allocatable :: x(:)                                     !Position of control volumes
    real*8, allocatable :: R(:, :)                                  !RHS
    real*8, allocatable :: JR(:, :)                                 !J*R
    real*8, allocatable :: G_state(:, :), qLx(:, :), qRx(:, :), ut(:, :)!use for grp
    real*8              :: dx, dt                                   !Discretizaion of space and time
    real*8              :: t                                        !Time
    !gamma related constants
    real*8,parameter :: g1 = (gamma - 1.0) / (2.0 * gamma)
    real*8,parameter :: g2 = (gamma + 1.0) / (2.0 * gamma)
    real*8,parameter :: g3 = 2.0 * gamma / (gamma - 1.0)
    real*8,parameter :: g4 = 2.0 / (gamma - 1.0)
    real*8,parameter :: g5 = 2.0 / (gamma + 1.0)
    real*8,parameter :: g6 = (gamma - 1.0) / (gamma + 1.0)
    real*8,parameter :: g7 = (gamma - 1.0) / 2.0
end module global_var