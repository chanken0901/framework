program test_srp
  use gp3d_types, only: dp, gp3d_grid_t, gp3d_state_t
  use gp3d_grid, only: gp3d_grid_init, gp3d_grid_init_bounds
  use gp3d_initial_conditions, only: gp3d_set_smoothed_random_phase
  use gp3d_solver, only: gp3d_state_allocate
  implicit none

  integer, parameter :: nr = 4, nx = 8, ny = 12, nz = 14, seed = 137
  real(dp), parameter :: amplitude = 0.75_dp, tolerance = 2.0e-12_dp
  type(gp3d_grid_t) :: coarse, fine, slab
  type(gp3d_state_t) :: coarse_field, field, slab_field
  real(dp) :: knots(nr,nr,nr), wx(nr), wy(nr), wz(nr), phase
  complex(dp) :: expected
  integer :: i, j, k, b, c, rank

  ! On the coarse grid each sample is a knot. K < pi makes the sampled
  ! phase unambiguous, independently of the compiler's random generator.
  call gp3d_grid_init(coarse, nr, nr, nr, 3.0_dp, 5.0_dp, 7.0_dp)
  call gp3d_state_allocate(coarse_field, coarse)
  call gp3d_set_smoothed_random_phase(coarse_field, coarse, nr, amplitude, seed)
  knots = atan2(aimag(coarse_field%psi), real(coarse_field%psi,dp))
  if (.not. all(abs(knots) <= amplitude + tolerance)) error stop 'SRP knot outside phase range'
  if (.not. (maxval(knots) - minval(knots) > 1.0e-4_dp)) error stop 'SRP has constant knots'

  ! This box uses cell centres and a different origin. The paper aligns knots
  ! to global sample indices; nz also exercises nonintegral knot spacing.
  call gp3d_grid_init_bounds(fine, nx, ny, nz, 2.0_dp, 5.0_dp, -4.0_dp, 1.0_dp, 0.0_dp, 7.0_dp)
  call gp3d_state_allocate(field, fine)
  call gp3d_set_smoothed_random_phase(field, fine, nr, amplitude, seed)
  if (.not. all(abs(abs(field%psi)**2 - 1.0_dp) <= tolerance)) error stop 'SRP initial density is not unity'
  do k = 1, nz
    wz = reference_weights(k, nz)
    do j = 1, ny
      wy = reference_weights(j, ny)
      do i = 1, nx
        wx = reference_weights(i, nx)
        phase = 0.0_dp
        do c = 1, nr
          do b = 1, nr
            phase = phase + dot_product(wx, knots(:,b,c)) * wy(b) * wz(c)
          end do
        end do
        expected = cmplx(cos(phase), sin(phase), kind=dp)
        if (.not. (abs(field%psi(i,j,k) - expected) <= tolerance)) error stop 'SRP periodic spline mismatch'
      end do
    end do
  end do

  do rank = 0, 2
    call gp3d_grid_init_bounds(slab, nx, ny, nz, 2.0_dp, 5.0_dp, -4.0_dp, 1.0_dp, 0.0_dp, 7.0_dp, rank, 3)
    call gp3d_state_allocate(slab_field, slab)
    call gp3d_set_smoothed_random_phase(slab_field, slab, nr, amplitude, seed)
    if (.not. all(abs(slab_field%psi - field%psi(:,:,slab%k_start:slab%k_end)) <= tolerance)) &
      error stop 'SRP differs on an uneven MPI slab'
  end do

  call gp3d_set_smoothed_random_phase(coarse_field, coarse, nr, amplitude, seed + 1)
  if (.not. any(abs(coarse_field%psi - cmplx(cos(knots), sin(knots), kind=dp)) > tolerance)) &
    error stop 'SRP ignores the seed'
  call gp3d_set_smoothed_random_phase(field, fine, nr, 0.0_dp, seed)
  if (.not. all(abs(field%psi - 1.0_dp) <= tolerance)) error stop 'SRP zero amplitude is not uniform'

contains

  function reference_weights(index, n) result(weights)
    integer, intent(in) :: index, n
    real(dp) :: weights(nr), x, t, h00, h01, h10, h11
    integer :: left

    ! Independent Hermite form: on a four-knot periodic uniform grid the
    ! cubic-spline slope at knot j is 3/4 * (f(j+1)-f(j-1)) in knot units.
    x = real((index-1)*nr,dp) / real(n,dp)
    left = floor(x)
    t = x - left
    h00 = (1.0_dp + 2.0_dp*t) * (1.0_dp-t)**2
    h01 = t**2 * (3.0_dp - 2.0_dp*t)
    h10 = t * (1.0_dp-t)**2
    h11 = t**2 * (t-1.0_dp)
    weights(1+modulo(left-1,nr)) = -0.75_dp*h10
    weights(1+modulo(left,  nr)) = h00 - 0.75_dp*h11
    weights(1+modulo(left+1,nr)) = h01 + 0.75_dp*h10
    weights(1+modulo(left+2,nr)) = 0.75_dp*h11
  end function reference_weights

end program test_srp
