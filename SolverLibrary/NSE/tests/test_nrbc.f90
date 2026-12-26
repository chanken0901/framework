program test_nrbc
  use mod_precision, only : dp
  use mod_common_config, only : simulation_config, update_derived_config
  use mod_model_config, only : nse_config
  use mod_grid_fvm, only : axis_y, build_uniform_grid
  use mod_nse_nrbc, only : validate_nrbc, nrbc_y_coefficients, nrbc_dt_limit, apply_nrbc_y_rhs
  implicit none
  integer, parameter :: nx=8,ny=32,nz=8,g=3
  real(dp), parameter :: pe=1.0_dp/1.4_dp, amp=0.001_dp
  type(simulation_config) :: sim
  type(nse_config) :: nse
  real(dp), allocatable :: q(:,:,:,:),r(:,:,:,:),fface(:,:,:,:)
  real(dp) :: rates(2),dist(2),h,expected,dpdt,dvdt,u(3),p,kin,gm
  integer :: b,j,sgn,mode
  character(32) :: invalid
  sim%nx=nx; sim%ny=ny; sim%nz=nz; sim%nghost=g
  sim%x_max=1; sim%y_max=2; sim%z_max=1
  sim%grid_mapping='atanh'; sim%grid_stretch=[0.0_dp,2.0_dp,0.0_dp]
  sim%mapped_keep6=.true.
  call update_derived_config(sim)
  nse%gamma=1.4_dp; gm=nse%gamma-1
  nse%boundary_nrbc_formulation='delgado_dejoan_2008'
  nse%boundary_face_type(3:4)='non_reflecting'
  nse%boundary_reference_rho(3:4)=1
  nse%boundary_reference_p(3:4)=pe
  nse%boundary_reference_velocity(2,3:4)=0.01_dp
  nse%reynolds=1000
  nse%viscosity_model='constant'
  nse%viscous_scheme='central6'
  nse%boundary_nrbc_delta_r=1/sqrt(2.0_dp)
  call get_command_argument(1,invalid)
  select case(invalid)
  case('delta_r')
    nse%boundary_nrbc_delta_r=0
  case('reservoir')
    nse%fh_enabled=.true.; nse%fh_boundary_model(3)=1
  case('topology')
    nse%boundary_face_type(3)='periodic'
  case('viscosity')
    nse%viscous_scheme='none'
  case('formulation')
    nse%boundary_nrbc_formulation='bad'
  end select
  call validate_nrbc(sim,nse)
  if (len_trim(invalid)>0) stop 0  ! invalid cases must have failed validation

  call build_uniform_grid(sim,1,ny,1,nz,[.true.,.false.,.true.])
  call nrbc_y_coefficients(sim,nse,rates,dist)
  call check(nrbc_dt_limit(sim,nse),2*nse%cfl/maxval(rates))
  allocate(q(1-g:nx+g,1-g:ny+g,1-g:nz+g,5),r(1-g:nx+g,1-g:ny+g,1-g:nz+g,5))
  allocate(fface(0:nx,0:ny,0:nz,5))
  do mode=-1,1,2  ! pure incoming or pure outgoing acoustic perturbation
    q=0; q(:,:,:,1)=1; q(:,:,:,3)=0.01_dp; q(:,:,:,5)=pe/gm+0.5_dp*0.01_dp**2
    r=0; fface=0
    do b=1,2
      j=merge(1,ny,b==1)
      sgn=2*b-3
      h=axis_y%keep6_metric(j)
      call check(rates(b),2*(4.0_dp/3.0_dp)/(nse%reynolds*h*h))
      call check(dist(b),abs(axis_y%center(j)-axis_y%center(j-sgn)))
      u=[0.3_dp,0.01_dp+mode*sgn*amp,-0.1_dp]
      p=pe+amp
      q(:,j,:,2)=u(1); q(:,j,:,3)=u(2); q(:,j,:,4)=u(3)
      q(:,j,:,5)=p/gm+0.5_dp*sum(u*u)
      ! Nonzero existing RHS checks replacement, heat and shear preservation.
      r(:,j,:,1)=0.1_dp; r(:,j,:,2)=0.3_dp; r(:,j,:,3)=0.2_dp
      r(:,j,:,4)=0.4_dp; r(:,j,:,5)=0.5_dp
      fface(1:nx,j-1,1:nz,:)=h*r(1:nx,j,1:nz,:)
      ! A transverse pressure and normal-velocity rate must pass through.
      r(1,j,1,3)=r(1,j,1,3)+0.125_dp
      r(1,j,1,5)=r(1,j,1,5)+0.25_dp
    end do
    !$omp parallel
    call apply_nrbc_y_rhs(q,r,fface,sim,nse,1,ny,1,nz)
    !$omp end parallel
    if (any(r(:,2:ny-1,:,:)/=0)) error stop 'interior changed'
    do b=1,2
      j=merge(1,ny,b==1)
      sgn=2*b-3
      call check(r(1,j,1,1)-r(nx,j,nz,1),0.0_dp)
      call check(r(1,j,1,3)-r(nx,j,nz,3),0.125_dp)
      call check(r(1,j,1,5)-r(nx,j,nz,5),0.25_dp)
      u=q(nx,j,nz,2:4)
      kin=0.5_dp*sum(u*u)
      dpdt=gm*(r(nx,j,nz,5)-dot_product(u,r(nx,j,nz,2:4))+kin*r(nx,j,nz,1))
      dvdt=sgn*(r(nx,j,nz,3)-u(2)*r(nx,j,nz,1))
      expected=merge(-0.5_dp*rates(b)*amp,0.0_dp,mode==-1)
      call check(0.5_dp*(dpdt-dvdt),expected)
      expected=merge(-(1+sgn*u(2))*amp/dist(b),0.0_dp,mode==1)
      call check(0.5_dp*(dpdt+dvdt),expected)
      call check(r(nx,j,nz,2)-u(1)*r(nx,j,nz,1),0.3_dp-u(1)*0.1_dp)
      call check(r(nx,j,nz,4)-u(3)*r(nx,j,nz,1),0.4_dp-u(3)*0.1_dp)
      expected=gm*(0.5_dp-dot_product(u,[0.3_dp,0.2_dp,0.4_dp])+kin*0.1_dp)-0.1_dp
      call check(dpdt-r(nx,j,nz,1),expected)
    end do
  end do
contains
  subroutine check(value,target)
    real(dp), intent(in) :: value,target
    if (.not.(abs(value-target)<1e-12_dp)) error stop 'wrong NRBC acoustic projection or rate'
  end subroutine
end program
