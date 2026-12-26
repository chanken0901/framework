program test_temporal_planar_jet
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use mod_precision, only : dp
  use mod_common_config, only : simulation_config, update_derived_config
  use mod_model_config, only : nse_config
  use mod_grid_fvm, only : build_uniform_grid, y_cell
  use mod_nse_initial_conditions, only : initialize_nse_state
  implicit none
  integer, parameter :: nx=120, ny=80, nz=60, g=3
  integer, parameter :: js=ny/2, je=js+2, ks=nz/3, ke=ks+5
  real(dp), parameter :: mach(3)=[0.6_dp,1.6_dp,2.6_dp], tol=2.0e-13_dp
  type(simulation_config) :: sim
  type(nse_config) :: nse
  real(dp), allocatable :: q(:,:,:,:),local(:,:,:,:),plane(:,:)
  real(dp) :: y, u, theta, p, rho, rms, corr_x, corr_z, count
  integer :: j,c,m

  sim%nx=nx; sim%ny=ny; sim%nz=nz; sim%nghost=g
  sim%x_max=12; sim%y_min=-11; sim%y_max=19; sim%z_max=6
  sim%grid_mapping='atanh'; sim%grid_stretch=[0.0_dp,4.0_dp,0.0_dp]
  sim%mapped_keep6=.true.
  sim%initial_condition='temporal_planar_jet'
  call update_derived_config(sim)
  call build_uniform_grid(sim,1,ny,1,nz,[.true.,.false.,.true.])
  allocate(q(1-g:nx+g,1-g:ny+g,1-g:nz+g,5),plane(nx,nz))
  allocate(local(1-g:nx+g,js-g:je+g,ks-g:ke+g,5))
  nse%gamma=1.4_dp; nse%rho0=1
  nse%jet_theta=0.03_dp; nse%jet_length=0.2_dp; nse%jet_seed=24680
  do m=1,size(mach)
    nse%mach=mach(m)
    nse%jet_rms=0.02_dp
    nse%fh_enabled=.false.
    call initialize_nse_state(q,sim,nse,1,ny,1,nz)
    if (.not.all(ieee_is_finite(q(1:nx,1:ny,1:nz,:)))) error stop 'nonfinite jet'
    p=1.0_dp/(nse%gamma*mach(m)**2)
    corr_x=0; corr_z=0; count=0
    do j=1,ny
      y=y_cell(1,j,1)-4.0_dp
      u=0.5_dp*(1.0_dp+tanh((0.5_dp-abs(y))/0.06_dp))
      theta=p*(1.0_dp+0.2_dp*mach(m)**2*u*(1.0_dp-u))
      rho=p/theta
      if (maxval(abs(q(1:nx,j,1:nz,1)-rho))>tol) error stop 'Crocco-Busemann temperature'
      plane=(nse%gamma-1.0_dp)*(q(1:nx,j,1:nz,5)-0.5_dp*sum(q(1:nx,j,1:nz,2:4)**2,dim=3)/rho)
      if (maxval(abs(plane-p))>tol) error stop 'nonuniform jet pressure'
      do c=2,4
        plane=q(1:nx,j,1:nz,c)/rho
        if (c==2) plane=plane-u
        if (abs(sum(plane)/(nx*nz))>tol) error stop 'jet mean profile'
        rms=sqrt(sum(plane**2)/(nx*nz))
        if (abs(y)<0.5_dp) then
          if (abs(rms-nse%jet_rms)>tol) error stop 'jet perturbation rms'
          ! dx=dz=0.1 h. Check the correlation at r=ell including wrap.
          corr_x=corr_x+sum(plane*cshift(plane,2,dim=1))
          corr_z=corr_z+sum(plane*cshift(plane,2,dim=2))
          count=count+sum(plane**2)
        else
          if (maxval(abs(plane))>tol) error stop 'perturbation outside initial core'
        end if
      end do
    end do
    if (count<=0) error stop 'empty jet core'
    if (maxval(abs([corr_x,corr_z]/count-exp(-1.0_dp)))>0.06_dp) error stop 'jet correlation length'
    ! Same global mode coefficients on a y-z block and with FH toggled.
    nse%fh_enabled=.true.; nse%fh_seed=nse%jet_seed
    call initialize_nse_state(local,sim,nse,js,je,ks,ke)
    if (maxval(abs(local(1:nx,js:je,ks:ke,:)-q(1:nx,js:je,ks:ke,:)))>tol) error stop 'jet partition or FH dependence'
    nse%jet_seed=nse%jet_seed+1
    call initialize_nse_state(local,sim,nse,js,je,ks,ke)
    if (maxval(abs(local(1:nx,js:je,ks:ke,3)-q(1:nx,js:je,ks:ke,3)))<1.0e-3_dp) error stop 'jet seed ignored'
    nse%jet_rms=0.0_dp
    call initialize_nse_state(local,sim,nse,js,je,ks,ke)
    if (maxval(abs(local(1:nx,js:je,ks:ke,3:4)))>tol) error stop 'nonzero laminar perturbation'
  end do
  print *, 'PASS temporal planar jet profiles, pressure, correlation, rms and partition independence'
end program
