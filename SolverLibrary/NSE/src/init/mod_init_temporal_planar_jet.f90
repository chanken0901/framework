! Nagata, Watanabe & Nagata, Phys. Fluids 30, 105109 (2018), Sec. II B.
! Units: h, U_J, rho_a. The imposed velocity perturbations are independent
! of the subsequent Landau--Lifshitz random stresses and heat fluxes.
module mod_init_temporal_planar_jet
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use mod_precision, only : dp
  use mod_common_config, only : simulation_config
  use mod_model_config, only : nse_config
  use mod_grid_fvm, only : y_cell
  use mod_fh_random, only : fh_normal
  implicit none
  private
  public :: initialize_temporal_planar_jet
  real(dp), parameter :: pi = acos(-1.0_dp)

contains

  subroutine initialize_temporal_planar_jet(q,sim,nse,js,je,ks,ke)
    type(simulation_config), intent(in) :: sim
    type(nse_config), intent(in) :: nse
    integer, intent(in) :: js,je,ks,ke
    real(dp), intent(inout) :: q(1-sim%nghost:,js-sim%nghost:,ks-sim%nghost:,:)
    real(dp) :: y(js:je), mean_u, theta_a, theta, p, rho, u, v, w
    integer :: i,j,k

    if (nse%nv/=5 .or. min(sim%nx,sim%nz)<3 .or. min(sim%lx,sim%lz)<=0.0_dp) &
      error stop 'Temporal planar jet requires five variables and a 3D grid'
    if (any(sim%grid_stretch([1,3])/=0.0_dp)) error stop 'Temporal planar jet requires uniform x and z'
    if (.not.all(ieee_is_finite([nse%mach,nse%gamma,nse%rho0,nse%jet_theta,nse%jet_rms,nse%jet_length])) &
        .or. nse%mach<=0.0_dp .or. nse%gamma<=1.0_dp .or. nse%rho0<=nse%small_rho &
        .or. nse%jet_theta<=0.0_dp .or. nse%jet_rms<0.0_dp .or. nse%jet_length<=0.0_dp .or. nse%jet_seed<0) &
      error stop 'Invalid temporal planar jet parameters'

    theta_a = 1.0_dp/(nse%gamma*nse%mach**2)
    p = nse%rho0*theta_a
    if (.not.ieee_is_finite(p) .or. p<=nse%small_p) error stop 'Invalid temporal planar jet pressure'
    y = y_cell(1,js:je,ks) - 0.5_dp*(sim%y_min+sim%y_max)
    ! Temporarily store the three perturbation velocities in q(2:4).
    q(1:sim%nx,js:je,ks:ke,2:4) = 0.0_dp
    if (nse%jet_rms>0.0_dp .and. any(abs(y)<0.5_dp)) &
      call add_perturbations(q,sim,nse,js,je,ks,ke,y)

    do j=js,je
      mean_u = 0.5_dp*(1.0_dp+tanh((1.0_dp-2.0_dp*abs(y(j)))/(4.0_dp*nse%jet_theta)))
      ! Crocco--Busemann with T_J=T_a, evaluated on the mean shear.
      ! theta = R T / U_J**2. The pressure stays uniform even after seeding.
      theta = theta_a + 0.5_dp*(nse%gamma-1.0_dp)/nse%gamma*mean_u*(1.0_dp-mean_u)
      rho = p/theta
      if (.not.ieee_is_finite(rho) .or. rho<=nse%small_rho) error stop 'Invalid temporal planar jet density'
      do k=ks,ke
        do i=1,sim%nx
          u = mean_u + q(i,j,k,2)
          v = q(i,j,k,3)
          w = q(i,j,k,4)
          q(i,j,k,1) = rho
          q(i,j,k,2) = rho*u
          q(i,j,k,3) = rho*v
          q(i,j,k,4) = rho*w
          q(i,j,k,5) = p/(nse%gamma-1.0_dp) + 0.5_dp*rho*(u*u+v*v+w*w)
        end do
      end do
    end do
  end subroutine

  ! Diffusion-filtered Gaussian field. Define ell as the e-folding distance
  ! of exp(-r^2/ell^2) before masking and plane normalization. In x and z
  ! the heat kernel multiplies amplitudes by exp(-k^2 ell^2/8). Discard the
  ! Nyquist mode and negligible tails beyond k ell = 8 (power exp(-16)).
  subroutine periodic_basis(n,first,last,length,ell,basis,weight)
    integer, intent(in) :: n,first,last
    real(dp), intent(in) :: length,ell
    real(dp), allocatable, intent(out) :: basis(:,:),weight(:)
    real(dp) :: phase,wave
    integer :: m,i,last_mode

    last_mode = ceiling(min(real((n-1)/2,dp),4.0_dp*length/(pi*ell)))
    allocate(basis(first:last,1+2*last_mode),weight(1+2*last_mode))
    basis(:,1) = 1.0_dp
    weight(1) = 1.0_dp
    do m=1,last_mode
      wave = 2.0_dp*pi*m/length
      weight(2*m:2*m+1) = exp(-0.125_dp*(wave*ell)**2)
      do i=first,last
        phase = 2.0_dp*pi*m*(real(i,dp)-0.5_dp)/n
        basis(i,2*m) = sqrt(2.0_dp)*cos(phase)
        basis(i,2*m+1) = sqrt(2.0_dp)*sin(phase)
      end do
    end do
  end subroutine

  subroutine add_perturbations(q,sim,nse,js,je,ks,ke,y)
    type(simulation_config), intent(in) :: sim
    type(nse_config), intent(in) :: nse
    integer, intent(in) :: js,je,ks,ke
    real(dp), intent(inout) :: q(1-sim%nghost:,js-sim%nghost:,ks-sim%nghost:,:)
    real(dp), intent(in) :: y(js:je)
    real(dp), allocatable :: bx(:,:),bz(:,:),wx(:),wz(:)
    real(dp), allocatable :: a(:,:),b(:,:),ky(:,:),coeff(:,:),row(:,:),velocity(:)
    integer :: mx,mz,s,t,component,j,k
    real(dp) :: rms

    call periodic_basis(sim%nx,1,sim%nx,sim%lx,nse%jet_length,bx,wx)
    call periodic_basis(sim%nz,ks,ke,sim%lz,nse%jet_length,bz,wz)
    mx = size(wx)
    mz = size(wz)
    allocate(a(mx,mz),b(mx,mz),ky(mx,mz),coeff(mx,mz),row(sim%nx,mz),velocity(sim%nx))
    do component=1,3
      do t=1,mz
        do s=1,mx
          ! A random y wavenumber with variance 2/ell^2 yields the same
          ! Gaussian covariance in physical y without making y periodic.
          ! Independent stream IDs keep this separate from FH streams 1:9.
          a(s,t) = wx(s)*wz(t)*fh_normal(s,t,component,0,nse%jet_seed,10)
          b(s,t) = wx(s)*wz(t)*fh_normal(s,t,component,0,nse%jet_seed,11)
          ky(s,t) = sqrt(2.0_dp)*fh_normal(s,t,component,0,nse%jet_seed,12)/nse%jet_length
        end do
      end do
      do j=js,je
        if (abs(y(j))>=0.5_dp) cycle
        coeff = a*cos(ky*y(j)) + b*sin(ky*y(j))
        ! The real Fourier basis is orthonormal under the global plane
        ! average. Parseval gives exact plane rms without rank reductions.
        coeff(1,1) = 0.0_dp
        rms = sqrt(sum(coeff**2))
        if (.not.ieee_is_finite(rms) .or. rms<=tiny(rms)) error stop 'Degenerate jet disturbance spectrum'
        row = matmul(bx,coeff*(nse%jet_rms/rms))
        do k=ks,ke
          velocity = 0.0_dp
          do t=1,mz
            velocity = velocity + bz(k,t)*row(:,t)
          end do
          q(1:sim%nx,j,k,component+1) = velocity
        end do
      end do
    end do
  end subroutine
end module mod_init_temporal_planar_jet
