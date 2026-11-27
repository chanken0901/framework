program test_sutherland
  use mod_precision, only: dp
  use mod_common_config, only: simulation_config
  use mod_model_config, only: nse_config,nse_dynamic_viscosity,validate_nse_transport
  use mod_viscous_scheme, only: add_viscous_rhs,viscous_dt_limit
  use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
  implicit none
  type(simulation_config) :: sim
  type(nse_config) :: nse
  real(dp), allocatable :: q(:,:,:,:),rhs(:,:,:,:)
  real(dp) :: pi,x,y,t,vel(3),grad(3,3),div,graddiv(3),gradt(3),gradmu(3),stress(3,3)
  real(dp) :: mu,heat,expected(4),err(3),balance(4),dt1,dt4,s,reference
  integer :: i,j,k,a,b,n,pass
  character(len=32) :: mode
  call get_command_argument(1,mode)
  if(mode=='invalid_model') nse%viscosity_model='invalid'
  if(mode=='invalid_ref') nse%viscosity_temperature_ref=0
  if(mode=='invalid_s') nse%sutherland_ratio=-1
  if(mode=='nan_s') nse%sutherland_ratio=ieee_value(0._dp,ieee_quiet_nan)
  call validate_nse_transport(nse)
  ! WILL_FAIL must detect acceptance of an invalid configuration.
  if(len_trim(mode)>0) stop
  if(nse%viscosity_model/='sutherland') error stop 'Sutherland is not the default'
  nse%reynolds=50; nse%viscous_scheme='central6'
  nse%viscosity_temperature_ref=2
  if(abs(nse_dynamic_viscosity(nse,2._dp)-1/50._dp)>1.e-15_dp) error stop 'reference normalization'
  s=nse%sutherland_ratio
  reference=8._dp*(1+s)/(4+s)/50
  if(abs(nse_dynamic_viscosity(nse,8._dp)-reference)>1.e-15_dp) error stop 'Sutherland value'
  nse%viscosity_model='constant'
  if(abs(nse_dynamic_viscosity(nse,8._dp)-1/50._dp)>1.e-15_dp) error stop 'constant override'
  nse%viscosity_model='sutherland'; nse%viscosity_temperature_ref=1
  pi=acos(-1._dp); sim%nghost=3;sim%nz=4
  heat=nse%gamma/((nse%gamma-1)*nse%prandtl)
  do pass=1,3
    n=16*2**(pass-1);sim%nx=n;sim%ny=n
    sim%dx=2*pi/n;sim%dy=sim%dx;sim%dz=2*pi/4
    allocate(q(-2:n+3,-2:n+3,-2:7,5),rhs(-2:n+3,-2:n+3,-2:7,5))
    do k=-2,7
      do j=-2,n+3
        do i=-2,n+3
          x=(i-1)*sim%dx;y=(j-1)*sim%dy
          vel=[.2_dp*sin(x)*cos(y),.1_dp*cos(x)*sin(y),.15_dp*sin(x+y)]
          t=1+.1_dp*cos(x)+.08_dp*sin(y)
          q(i,j,k,:)=[1._dp,vel,t/(nse%gamma-1)+.5_dp*sum(vel**2)]
        end do
      end do
    end do
    rhs=0
    !$OMP PARALLEL DEFAULT(SHARED)
    call add_viscous_rhs(q,rhs,sim,nse,1,n,1,4)
    !$OMP END PARALLEL
    err(pass)=0;balance=0
    do j=1,n
      do i=1,n
        x=(i-1)*sim%dx;y=(j-1)*sim%dy;vel=q(i,j,1,2:4)
        t=1+.1_dp*cos(x)+.08_dp*sin(y)
        grad=0
        grad(:,1)=[.2_dp*cos(x)*cos(y),-.1_dp*sin(x)*sin(y),.15_dp*cos(x+y)]
        grad(:,2)=[-.2_dp*sin(x)*sin(y),.1_dp*cos(x)*cos(y),.15_dp*cos(x+y)]
        div=.3_dp*cos(x)*cos(y)
        graddiv=[-.3_dp*sin(x)*cos(y),-.3_dp*cos(x)*sin(y),0._dp]
        gradt=[-.1_dp*sin(x),.08_dp*cos(y),0._dp]
        mu=nse_dynamic_viscosity(nse,t)
        gradmu=mu*(1.5_dp/t-1/(t+s))*gradt
        stress=grad+transpose(grad)
        do a=1,3
          stress(a,a)=stress(a,a)-2._dp/3*div
        end do
        expected(1:3)=mu*(-2*vel+graddiv/3)+matmul(stress,gradmu)
        expected(4)=dot_product(vel,expected(1:3))+mu*sum(stress*grad)+ &
          heat*(mu*(-.1_dp*cos(x)-.08_dp*sin(y))+dot_product(gradmu,gradt))
        err(pass)=max(err(pass),maxval(abs(rhs(i,j,1,2:5)-expected)))
        balance=balance+rhs(i,j,1,2:5)*sim%dx*sim%dy
      end do
    end do
    if(maxval(abs(balance))>1.e-12_dp) error stop 'variable transport is not conservative'
    if(maxval(abs(rhs(:,:,:,1)))>0) error stop 'variable transport changed mass'
    q(:,:,:,1)=1;q(:,:,:,2:4)=0;q(:,:,:,5)=1/(nse%gamma-1)
    call viscous_dt_limit(q,dt1,sim,nse,1,n,1,4)
    q(:,:,:,5)=4/(nse%gamma-1)
    call viscous_dt_limit(q,dt4,sim,nse,1,n,1,4)
    if(dt4>=dt1.or.abs(dt1/dt4-8*(1+s)/(4+s))>1.e-12_dp) error stop 'temperature-dependent dt'
    deallocate(q,rhs)
  end do
  print *, 'Sutherland manufactured errors:',err
  if(min(err(1)/err(2),err(2)/err(3))<40) error stop 'Sutherland sixth-order convergence'
  call check_fh_reservoir_dt
  print *, 'Sutherland transport tests passed'

contains

  subroutine check_fh_reservoir_dt
    real(dp), parameter :: reference_temperature=4._dp
    real(dp) :: state(-1:6,-1:6,-1:6,5),dt_periodic,dt_closed,dt_reservoir
    sim%nx=4;sim%ny=4;sim%nz=4;sim%nghost=2
    nse%fh_enabled=.true.
    state=0
    state(:,:,:,1)=1
    state(:,:,:,5)=1/(nse%gamma-1)
    call viscous_dt_limit(state,dt_periodic,sim,nse,1,4,1,4)
    state(0,:,:,5)=8/(nse%gamma-1)
    nse%boundary_face_type(1)='non_reflecting'
    call viscous_dt_limit(state,dt_closed,sim,nse,1,4,1,4)
    if(abs(dt_closed/dt_periodic-1)>1.e-12_dp) error stop 'inactive FH reservoir used ghost viscosity'
    nse%fh_boundary_model(1)=1
    nse%boundary_reference_p(1)=reference_temperature
    nse%boundary_reference_rho(1)=1
    call viscous_dt_limit(state,dt_reservoir,sim,nse,1,4,1,4)
    if(abs(dt_periodic/dt_reservoir-nse%reynolds*nse_dynamic_viscosity(nse,reference_temperature))>1.e-12_dp) &
      error stop 'FH reservoir reference viscosity missing from dt bound'
  end subroutine check_fh_reservoir_dt
end program
