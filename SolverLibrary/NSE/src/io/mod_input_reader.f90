module mod_input_reader
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mod_precision, only : dp
  use mod_common_config, only : simulation_config, update_derived_config
  use mod_model_config, only : gpe_config, nse_config, validate_nse_transport
  implicit none
  private

  public :: read_common_input
  public :: read_gpe_input
  public :: read_nse_input
  public :: read_all_inputs

contains

  subroutine read_common_input(filename, cfg, allow_grid_preview)
    character(len=*), intent(in) :: filename
    type(simulation_config), intent(inout) :: cfg
    logical, optional, intent(in) :: allow_grid_preview
    logical :: preview
    character(len=16) :: grid_mapping
    real(dp) :: grid_stretch(3)

    character(len=32)  :: equation, output_format, backend, precision_name
    character(len=256) :: case_name, input_file, output_dir
    character(len=64)  :: initial_condition
    character(len=1024) :: restart_file
    integer :: nx, ny, nz, nghost, nsteps, output_frequency
    integer :: rank, nprocs, cuda_device
    real(dp) :: x_min, x_max, y_min, y_max, z_min, z_max
    real(dp) :: dt, t_max, cfl
    logical :: use_fixed_dt, write_initial, write_meta, use_mpi, use_openmp
    integer :: u, ios
    logical :: exists

    namelist /simulation/ equation, case_name, input_file, initial_condition, &
      nx, ny, nz, nghost, grid_mapping, grid_stretch, &
      x_min, x_max, y_min, y_max, z_min, z_max, &
      dt, t_max, nsteps, cfl, use_fixed_dt, &
      output_frequency, output_dir, output_format, precision_name, &
      write_initial, write_meta, backend, use_mpi, use_openmp, rank, nprocs, &
      cuda_device, restart_file

    ! copy defaults from cfg
    equation = cfg%equation
    case_name = cfg%case_name
    input_file = filename
    initial_condition = cfg%initial_condition
    restart_file = cfg%restart_file
    nx = cfg%nx; ny = cfg%ny; nz = cfg%nz
    nghost = cfg%nghost
    grid_mapping=cfg%grid_mapping;grid_stretch=cfg%grid_stretch
    x_min = cfg%x_min; x_max = cfg%x_max
    y_min = cfg%y_min; y_max = cfg%y_max
    z_min = cfg%z_min; z_max = cfg%z_max
    dt = cfg%dt; t_max = cfg%t_max; nsteps = cfg%nsteps; cfl = cfg%cfl
    use_fixed_dt = cfg%use_fixed_dt
    output_frequency = cfg%output_frequency
    output_dir = cfg%output_dir
    output_format = cfg%output_format
    precision_name = cfg%precision_name
    write_initial = cfg%write_initial
    write_meta = cfg%write_meta
    backend = cfg%backend
    use_mpi = cfg%use_mpi
    use_openmp = cfg%use_openmp
    rank = cfg%rank
    nprocs = cfg%nprocs
    cuda_device = cfg%cuda_device

    inquire(file=filename, exist=exists)
    if (.not. exists) then
      write(*,'(A,A)') 'WARNING: input file not found. Use defaults: ', trim(filename)
      call update_derived_config(cfg)
      return
    end if

    open(newunit=u, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'ERROR: cannot open input file.'

    read(u, nml=simulation, iostat=ios)
    close(u)
    if (ios /= 0) then
      write(*,'(A,A)') 'ERROR: failed to read namelist /simulation/ in ', trim(filename)
      error stop
    end if

    cfg%equation = equation
    cfg%case_name = case_name
    cfg%input_file = input_file
    cfg%initial_condition = initial_condition
    cfg%restart_file = restart_file
    cfg%nx = nx; cfg%ny = ny; cfg%nz = nz
    cfg%nghost = nghost
    if(grid_mapping/='uniform'.and.grid_mapping/='sinh'.and.grid_mapping/='atanh') &
      error stop 'Unknown grid_mapping'
    if(.not.all(ieee_is_finite(grid_stretch))) error stop 'Nonfinite grid_stretch'
    if(any(grid_stretch<0).or.any(grid_stretch>20)) error stop 'grid_stretch must be in [0,20]'
    if(grid_mapping=='uniform'.and.any(grid_stretch/=0)) error stop 'uniform requires zero grid_stretch'
    preview=.false.
    if(present(allow_grid_preview)) preview=allow_grid_preview
    if(grid_mapping/='uniform'.and..not.preview) then
      error stop 'Nonuniform NSE operators are not connected yet; use nse_grid_preview for geometry only'
    end if
    cfg%grid_mapping=grid_mapping;cfg%grid_stretch=grid_stretch
    cfg%x_min = x_min; cfg%x_max = x_max
    cfg%y_min = y_min; cfg%y_max = y_max
    cfg%z_min = z_min; cfg%z_max = z_max
    cfg%dt = dt; cfg%t_max = t_max; cfg%nsteps = nsteps; cfg%cfl = cfl
    cfg%use_fixed_dt = use_fixed_dt
    cfg%output_frequency = output_frequency
    cfg%output_dir = output_dir
    cfg%output_format = output_format
    cfg%precision_name = precision_name
    cfg%write_initial = write_initial
    cfg%write_meta = write_meta
    cfg%backend = backend
    cfg%use_mpi = use_mpi
    cfg%use_openmp = use_openmp
    cfg%rank = rank
    cfg%nprocs = nprocs
    cfg%cuda_device = cuda_device

    call update_derived_config(cfg)
  end subroutine read_common_input

  subroutine read_gpe_input(filename, cfg)
    character(len=*), intent(in) :: filename
    type(gpe_config), intent(inout) :: cfg

    real(dp) :: g, sigma0, wx, wy, wz, hbar, mass
    integer :: u, ios
    logical :: exists
    namelist /gpe/ g, sigma0, wx, wy, wz, hbar, mass

    g = cfg%g; sigma0 = cfg%sigma0
    wx = cfg%wx; wy = cfg%wy; wz = cfg%wz
    hbar = cfg%hbar; mass = cfg%mass

    inquire(file=filename, exist=exists)
    if (.not. exists) return
    open(newunit=u, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'ERROR: cannot open input file.'
    read(u, nml=gpe, iostat=ios)
    close(u)
    if (ios /= 0) return  ! /gpe/ block is optional for non-GPE solver

    cfg%g = g; cfg%sigma0 = sigma0
    cfg%wx = wx; cfg%wy = wy; cfg%wz = wz
    cfg%hbar = hbar; cfg%mass = mass
  end subroutine read_gpe_input

  subroutine read_nse_input(filename, cfg)
    character(len=*), intent(in) :: filename
    type(nse_config), intent(inout) :: cfg

    integer :: nv, nghost
    logical :: fh_enabled
    real(dp) :: fh_boltzmann_number
    integer :: fh_seed
    integer :: fh_boundary_model(6)
    character(len=32) :: viscosity_model
    real(dp) :: viscosity_temperature_ref, sutherland_ratio
    real(dp) :: gamma, cfl, small_rho, small_p, rho0, mach, reynolds, prandtl
    real(dp) :: uniform_state(5)
    real(dp) :: jet_theta, jet_rms, jet_length, jet_sponge_width, jet_sponge_strength
    integer :: jet_seed
    real(dp) :: hit_turbulent_mach, hit_turbulent_reynolds
    real(dp) :: hit_rms_velocity, hit_peak_wavenumber
    real(dp) :: hit_integral_length, hit_kolmogorov_length
    real(dp) :: hit_johnsen_length_scale_ratio
    real(dp) :: hit_pope_energy_constant, hit_pope_large_scale_constant
    real(dp) :: hit_pope_dissipation_constant
    real(dp) :: hit_pope_large_scale_exponent
    real(dp) :: hit_pope_dissipation_exponent
    real(dp) :: hit_dealias_fraction, hit_isotropy_k_cutoff
    real(dp) :: hit_isotropy_tolerance
    real(dp) :: imported_turbulence_x_start
    real(dp) :: imported_turbulence_x_length
    real(dp) :: imported_turbulence_velocity_offset_x
    real(dp) :: imported_turbulence_velocity_offset_y
    real(dp) :: imported_turbulence_velocity_offset_z
    real(dp) :: imported_turbulence_background_rho
    real(dp) :: imported_turbulence_background_u
    real(dp) :: imported_turbulence_background_v
    real(dp) :: imported_turbulence_background_w
    real(dp) :: imported_turbulence_background_p
    real(dp) :: planar_shock_position, planar_shock_mach
    real(dp) :: planar_shock_upstream_rho, planar_shock_upstream_u
    real(dp) :: planar_shock_upstream_v, planar_shock_upstream_w
    real(dp) :: planar_shock_upstream_p
    real(dp) :: planar_shock_downstream_rho, planar_shock_downstream_u
    real(dp) :: planar_shock_downstream_v, planar_shock_downstream_w
    real(dp) :: planar_shock_downstream_p
    real(dp) :: shock_tube_diaphragm_position
    real(dp) :: shock_tube_driver_rho, shock_tube_driver_u
    real(dp) :: shock_tube_driver_v, shock_tube_driver_w
    real(dp) :: shock_tube_driver_p
    real(dp) :: shock_tube_driven_rho, shock_tube_driven_u
    real(dp) :: shock_tube_driven_v, shock_tube_driven_w
    real(dp) :: shock_tube_driven_p
    real(dp) :: forcing_k_cutoff, forcing_target_dissipation
    real(dp) :: forcing_target_velocity_variance, forcing_feedback_exponent
    real(dp) :: forcing_target_integral_reynolds, forcing_target_integral_length
    real(dp) :: forcing_dilatational_ratio, forcing_denominator_floor
    real(dp) :: forcing_max_coefficient
    real(dp) :: hybrid_sensor_onset, hybrid_sensor_full
    real(dp) :: boundary_x_min_reference_rho, boundary_x_min_reference_u
    real(dp) :: boundary_x_min_reference_v, boundary_x_min_reference_w
    real(dp) :: boundary_x_min_reference_p
    real(dp) :: boundary_x_max_reference_rho, boundary_x_max_reference_u
    real(dp) :: boundary_x_max_reference_v, boundary_x_max_reference_w
    real(dp) :: boundary_x_max_reference_p
    real(dp) :: boundary_y_min_reference_rho, boundary_y_min_reference_u
    real(dp) :: boundary_y_min_reference_v, boundary_y_min_reference_w
    real(dp) :: boundary_y_min_reference_p
    real(dp) :: boundary_y_max_reference_rho, boundary_y_max_reference_u
    real(dp) :: boundary_y_max_reference_v, boundary_y_max_reference_w
    real(dp) :: boundary_y_max_reference_p
    real(dp) :: boundary_z_min_reference_rho, boundary_z_min_reference_u
    real(dp) :: boundary_z_min_reference_v, boundary_z_min_reference_w
    real(dp) :: boundary_z_min_reference_p
    real(dp) :: boundary_z_max_reference_rho, boundary_z_max_reference_u
    real(dp) :: boundary_z_max_reference_v, boundary_z_max_reference_w
    real(dp) :: boundary_z_max_reference_p
    character(len=32) :: boundary_nrbc_formulation
    real(dp) :: boundary_nrbc_delta_r
    real(dp) :: boundary_relaxation_strength, boundary_length_scale
    integer :: hit_seed, hit_isotropy_max_iterations
    integer :: imported_turbulence_blend_cells
    integer :: forcing_report_interval
    character(len=32) :: convective_scheme, viscous_scheme, hit_spectrum
    character(len=32) :: hybrid_smooth_scheme, hybrid_shock_scheme
    character(len=32) :: hybrid_sensor
    character(len=32) :: hit_isotropy_mode
    character(len=512) :: imported_turbulence_file
    character(len=32) :: imported_turbulence_mode
    character(len=32) :: planar_shock_direction
    character(len=32) :: boundary_condition, time_integrator
    character(len=32) :: boundary_x_min, boundary_x_max
    character(len=32) :: boundary_y_min, boundary_y_max
    character(len=32) :: boundary_z_min, boundary_z_max
    character(len=32) :: forcing_scheme, forcing_spectrum, forcing_fft_backend
    integer :: u, ios
    logical :: exists, any_boundary_face, all_boundary_faces
    namelist /nse/ uniform_state, fh_enabled, fh_boltzmann_number, fh_seed, fh_boundary_model, &
      jet_theta, jet_rms, jet_length, jet_seed, jet_sponge_width, jet_sponge_strength, &
      nv, nghost, gamma, cfl, small_rho, small_p, rho0, mach, &
      reynolds, prandtl, viscosity_model, viscosity_temperature_ref, sutherland_ratio, &
      convective_scheme, hybrid_smooth_scheme, &
      hybrid_shock_scheme, hybrid_sensor, hybrid_sensor_onset, &
      hybrid_sensor_full, viscous_scheme, &
      boundary_condition, boundary_x_min, boundary_x_max, &
      boundary_y_min, boundary_y_max, boundary_z_min, boundary_z_max, &
      boundary_x_min_reference_rho, boundary_x_min_reference_u, &
      boundary_x_min_reference_v, boundary_x_min_reference_w, &
      boundary_x_min_reference_p, boundary_x_max_reference_rho, &
      boundary_x_max_reference_u, boundary_x_max_reference_v, &
      boundary_x_max_reference_w, boundary_x_max_reference_p, &
      boundary_y_min_reference_rho, boundary_y_min_reference_u, &
      boundary_y_min_reference_v, boundary_y_min_reference_w, &
      boundary_y_min_reference_p, boundary_y_max_reference_rho, &
      boundary_y_max_reference_u, boundary_y_max_reference_v, &
      boundary_y_max_reference_w, boundary_y_max_reference_p, &
      boundary_z_min_reference_rho, boundary_z_min_reference_u, &
      boundary_z_min_reference_v, boundary_z_min_reference_w, &
      boundary_z_min_reference_p, boundary_z_max_reference_rho, &
      boundary_z_max_reference_u, boundary_z_max_reference_v, &
      boundary_z_max_reference_w, boundary_z_max_reference_p, &
      boundary_nrbc_formulation, boundary_nrbc_delta_r, &
      boundary_relaxation_strength, boundary_length_scale, &
      time_integrator, hit_spectrum, hit_seed, &
      hit_turbulent_mach, hit_turbulent_reynolds, hit_rms_velocity, &
      hit_peak_wavenumber, hit_integral_length, hit_kolmogorov_length, &
      hit_johnsen_length_scale_ratio, hit_pope_energy_constant, &
      hit_pope_large_scale_constant, hit_pope_dissipation_constant, &
      hit_pope_large_scale_exponent, hit_pope_dissipation_exponent, &
      hit_dealias_fraction, hit_isotropy_mode, &
      hit_isotropy_k_cutoff, hit_isotropy_tolerance, &
      hit_isotropy_max_iterations, imported_turbulence_file, &
      imported_turbulence_mode, imported_turbulence_x_start, &
      imported_turbulence_x_length, &
      imported_turbulence_blend_cells, &
      imported_turbulence_velocity_offset_x, &
      imported_turbulence_velocity_offset_y, &
      imported_turbulence_velocity_offset_z, &
      imported_turbulence_background_rho, &
      imported_turbulence_background_u, &
      imported_turbulence_background_v, &
      imported_turbulence_background_w, &
      imported_turbulence_background_p, planar_shock_position, &
      planar_shock_direction, planar_shock_mach, &
      planar_shock_upstream_rho, planar_shock_upstream_u, &
      planar_shock_upstream_v, planar_shock_upstream_w, &
      planar_shock_upstream_p, planar_shock_downstream_rho, &
      planar_shock_downstream_u, planar_shock_downstream_v, &
      planar_shock_downstream_w, planar_shock_downstream_p, &
      shock_tube_diaphragm_position, shock_tube_driver_rho, &
      shock_tube_driver_u, shock_tube_driver_v, shock_tube_driver_w, &
      shock_tube_driver_p, shock_tube_driven_rho, shock_tube_driven_u, &
      shock_tube_driven_v, shock_tube_driven_w, shock_tube_driven_p, &
      forcing_scheme, &
      forcing_spectrum, forcing_fft_backend, forcing_k_cutoff, &
      forcing_target_dissipation, forcing_dilatational_ratio, &
      forcing_target_velocity_variance, forcing_feedback_exponent, &
      forcing_target_integral_reynolds, forcing_target_integral_length, &
      forcing_denominator_floor, forcing_max_coefficient, &
      forcing_report_interval

    nv = cfg%nv
    nghost = 3
    gamma = cfg%gamma; cfl = cfg%cfl
    small_rho = cfg%small_rho; small_p = cfg%small_p
    viscosity_model=cfg%viscosity_model
    viscosity_temperature_ref=cfg%viscosity_temperature_ref
    sutherland_ratio=cfg%sutherland_ratio
    rho0 = cfg%rho0; mach = cfg%mach; reynolds = cfg%reynolds; prandtl = cfg%prandtl
    uniform_state = cfg%uniform_state
    jet_theta = cfg%jet_theta; jet_rms = cfg%jet_rms; jet_length = cfg%jet_length
    jet_seed = cfg%jet_seed; jet_sponge_width = cfg%jet_sponge_width
    jet_sponge_strength = cfg%jet_sponge_strength
    fh_enabled = cfg%fh_enabled
    fh_boltzmann_number = cfg%fh_boltzmann_number
    fh_seed = cfg%fh_seed
    fh_boundary_model = cfg%fh_boundary_model
    convective_scheme = cfg%convective_scheme
    hybrid_smooth_scheme = cfg%hybrid_smooth_scheme
    hybrid_shock_scheme = cfg%hybrid_shock_scheme
    hybrid_sensor = cfg%hybrid_sensor
    hybrid_sensor_onset = cfg%hybrid_sensor_onset
    hybrid_sensor_full = cfg%hybrid_sensor_full
    viscous_scheme = cfg%viscous_scheme
    boundary_condition = ''
    boundary_x_min = ''
    boundary_x_max = ''
    boundary_y_min = ''
    boundary_y_max = ''
    boundary_z_min = ''
    boundary_z_max = ''
    boundary_x_min_reference_rho = cfg%boundary_reference_rho(1)
    boundary_x_min_reference_u = cfg%boundary_reference_velocity(1,1)
    boundary_x_min_reference_v = cfg%boundary_reference_velocity(2,1)
    boundary_x_min_reference_w = cfg%boundary_reference_velocity(3,1)
    boundary_x_min_reference_p = cfg%boundary_reference_p(1)
    boundary_x_max_reference_rho = cfg%boundary_reference_rho(2)
    boundary_x_max_reference_u = cfg%boundary_reference_velocity(1,2)
    boundary_x_max_reference_v = cfg%boundary_reference_velocity(2,2)
    boundary_x_max_reference_w = cfg%boundary_reference_velocity(3,2)
    boundary_x_max_reference_p = cfg%boundary_reference_p(2)
    boundary_y_min_reference_rho = cfg%boundary_reference_rho(3)
    boundary_y_min_reference_u = cfg%boundary_reference_velocity(1,3)
    boundary_y_min_reference_v = cfg%boundary_reference_velocity(2,3)
    boundary_y_min_reference_w = cfg%boundary_reference_velocity(3,3)
    boundary_y_min_reference_p = cfg%boundary_reference_p(3)
    boundary_y_max_reference_rho = cfg%boundary_reference_rho(4)
    boundary_y_max_reference_u = cfg%boundary_reference_velocity(1,4)
    boundary_y_max_reference_v = cfg%boundary_reference_velocity(2,4)
    boundary_y_max_reference_w = cfg%boundary_reference_velocity(3,4)
    boundary_y_max_reference_p = cfg%boundary_reference_p(4)
    boundary_z_min_reference_rho = cfg%boundary_reference_rho(5)
    boundary_z_min_reference_u = cfg%boundary_reference_velocity(1,5)
    boundary_z_min_reference_v = cfg%boundary_reference_velocity(2,5)
    boundary_z_min_reference_w = cfg%boundary_reference_velocity(3,5)
    boundary_z_min_reference_p = cfg%boundary_reference_p(5)
    boundary_z_max_reference_rho = cfg%boundary_reference_rho(6)
    boundary_z_max_reference_u = cfg%boundary_reference_velocity(1,6)
    boundary_z_max_reference_v = cfg%boundary_reference_velocity(2,6)
    boundary_z_max_reference_w = cfg%boundary_reference_velocity(3,6)
    boundary_z_max_reference_p = cfg%boundary_reference_p(6)
    boundary_nrbc_formulation = cfg%boundary_nrbc_formulation
    boundary_nrbc_delta_r = cfg%boundary_nrbc_delta_r
    boundary_relaxation_strength = cfg%boundary_relaxation_strength
    boundary_length_scale = cfg%boundary_length_scale
    time_integrator = cfg%time_integrator
    hit_spectrum = cfg%hit_spectrum
    hit_seed = cfg%hit_seed
    hit_turbulent_mach = cfg%hit_turbulent_mach
    hit_turbulent_reynolds = cfg%hit_turbulent_reynolds
    hit_rms_velocity = cfg%hit_rms_velocity
    hit_peak_wavenumber = cfg%hit_peak_wavenumber
    hit_integral_length = cfg%hit_integral_length
    hit_kolmogorov_length = cfg%hit_kolmogorov_length
    hit_johnsen_length_scale_ratio = &
      cfg%hit_johnsen_length_scale_ratio
    hit_pope_energy_constant = cfg%hit_pope_energy_constant
    hit_pope_large_scale_constant = cfg%hit_pope_large_scale_constant
    hit_pope_dissipation_constant = &
      cfg%hit_pope_dissipation_constant
    hit_pope_large_scale_exponent = &
      cfg%hit_pope_large_scale_exponent
    hit_pope_dissipation_exponent = &
      cfg%hit_pope_dissipation_exponent
    hit_dealias_fraction = cfg%hit_dealias_fraction
    hit_isotropy_mode = cfg%hit_isotropy_mode
    hit_isotropy_k_cutoff = cfg%hit_isotropy_k_cutoff
    hit_isotropy_tolerance = cfg%hit_isotropy_tolerance
    hit_isotropy_max_iterations = cfg%hit_isotropy_max_iterations
    imported_turbulence_file = cfg%imported_turbulence_file
    imported_turbulence_mode = cfg%imported_turbulence_mode
    imported_turbulence_x_start = cfg%imported_turbulence_x_start
    imported_turbulence_x_length = cfg%imported_turbulence_x_length
    imported_turbulence_blend_cells = &
      cfg%imported_turbulence_blend_cells
    imported_turbulence_velocity_offset_x = &
      cfg%imported_turbulence_velocity_offset_x
    imported_turbulence_velocity_offset_y = &
      cfg%imported_turbulence_velocity_offset_y
    imported_turbulence_velocity_offset_z = &
      cfg%imported_turbulence_velocity_offset_z
    imported_turbulence_background_rho = &
      cfg%imported_turbulence_background_rho
    imported_turbulence_background_u = &
      cfg%imported_turbulence_background_u
    imported_turbulence_background_v = &
      cfg%imported_turbulence_background_v
    imported_turbulence_background_w = &
      cfg%imported_turbulence_background_w
    imported_turbulence_background_p = &
      cfg%imported_turbulence_background_p
    planar_shock_position = cfg%planar_shock_position
    planar_shock_direction = cfg%planar_shock_direction
    planar_shock_mach = cfg%planar_shock_mach
    planar_shock_upstream_rho = cfg%planar_shock_upstream_rho
    planar_shock_upstream_u = cfg%planar_shock_upstream_u
    planar_shock_upstream_v = cfg%planar_shock_upstream_v
    planar_shock_upstream_w = cfg%planar_shock_upstream_w
    planar_shock_upstream_p = cfg%planar_shock_upstream_p
    planar_shock_downstream_rho = cfg%planar_shock_downstream_rho
    planar_shock_downstream_u = cfg%planar_shock_downstream_u
    planar_shock_downstream_v = cfg%planar_shock_downstream_v
    planar_shock_downstream_w = cfg%planar_shock_downstream_w
    planar_shock_downstream_p = cfg%planar_shock_downstream_p
    shock_tube_diaphragm_position = cfg%shock_tube_diaphragm_position
    shock_tube_driver_rho = cfg%shock_tube_driver_rho
    shock_tube_driver_u = cfg%shock_tube_driver_u
    shock_tube_driver_v = cfg%shock_tube_driver_v
    shock_tube_driver_w = cfg%shock_tube_driver_w
    shock_tube_driver_p = cfg%shock_tube_driver_p
    shock_tube_driven_rho = cfg%shock_tube_driven_rho
    shock_tube_driven_u = cfg%shock_tube_driven_u
    shock_tube_driven_v = cfg%shock_tube_driven_v
    shock_tube_driven_w = cfg%shock_tube_driven_w
    shock_tube_driven_p = cfg%shock_tube_driven_p
    forcing_scheme = cfg%forcing_scheme
    forcing_spectrum = cfg%forcing_spectrum
    forcing_fft_backend = cfg%forcing_fft_backend
    forcing_k_cutoff = cfg%forcing_k_cutoff
    forcing_target_dissipation = cfg%forcing_target_dissipation
    forcing_target_velocity_variance = cfg%forcing_target_velocity_variance
    forcing_feedback_exponent = cfg%forcing_feedback_exponent
    forcing_target_integral_reynolds = cfg%forcing_target_integral_reynolds
    forcing_target_integral_length = cfg%forcing_target_integral_length
    forcing_dilatational_ratio = cfg%forcing_dilatational_ratio
    forcing_denominator_floor = cfg%forcing_denominator_floor
    forcing_max_coefficient = cfg%forcing_max_coefficient
    forcing_report_interval = cfg%forcing_report_interval

    inquire(file=filename, exist=exists)
    if (.not. exists) return
    open(newunit=u, file=filename, status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'ERROR: cannot open input file.'
    read(u, nml=nse, iostat=ios)
    close(u)
    if (ios /= 0) then
      write(*,'(A,A)') 'ERROR: failed to read namelist /nse/ in ', trim(filename)
      error stop
    end if

    cfg%nv = nv
    cfg%gamma = gamma; cfg%cfl = cfl
    cfg%small_rho = small_rho; cfg%small_p = small_p
    cfg%viscosity_model=viscosity_model
    cfg%viscosity_temperature_ref=viscosity_temperature_ref
    cfg%sutherland_ratio=sutherland_ratio
    cfg%rho0 = rho0; cfg%mach = mach; cfg%reynolds = reynolds; cfg%prandtl = prandtl
    cfg%uniform_state = uniform_state
    cfg%jet_theta = jet_theta; cfg%jet_rms = jet_rms; cfg%jet_length = jet_length
    cfg%jet_seed = jet_seed; cfg%jet_sponge_width = jet_sponge_width
    cfg%jet_sponge_strength = jet_sponge_strength
    cfg%fh_enabled = fh_enabled
    call validate_nse_transport(cfg)
    cfg%fh_boltzmann_number = fh_boltzmann_number
    cfg%fh_seed = fh_seed
    cfg%fh_boundary_model = fh_boundary_model
    cfg%convective_scheme = convective_scheme
    cfg%hybrid_smooth_scheme = hybrid_smooth_scheme
    cfg%hybrid_shock_scheme = hybrid_shock_scheme
    cfg%hybrid_sensor = hybrid_sensor
    cfg%hybrid_sensor_onset = hybrid_sensor_onset
    cfg%hybrid_sensor_full = hybrid_sensor_full
    cfg%viscous_scheme = viscous_scheme
    any_boundary_face = len_trim(boundary_x_min) > 0 .or. &
      len_trim(boundary_x_max) > 0 .or. len_trim(boundary_y_min) > 0 .or. &
      len_trim(boundary_y_max) > 0 .or. len_trim(boundary_z_min) > 0 .or. &
      len_trim(boundary_z_max) > 0
    all_boundary_faces = len_trim(boundary_x_min) > 0 .and. &
      len_trim(boundary_x_max) > 0 .and. len_trim(boundary_y_min) > 0 .and. &
      len_trim(boundary_y_max) > 0 .and. len_trim(boundary_z_min) > 0 .and. &
      len_trim(boundary_z_max) > 0
    if (any_boundary_face) then
      if (.not. all_boundary_faces) then
        error stop 'all six boundary face types must be specified together'
      end if
      if (len_trim(boundary_condition) > 0) then
        error stop 'boundary_condition cannot be combined with face boundaries'
      end if
      cfg%boundary_face_type(1) = boundary_x_min
      cfg%boundary_face_type(2) = boundary_x_max
      cfg%boundary_face_type(3) = boundary_y_min
      cfg%boundary_face_type(4) = boundary_y_max
      cfg%boundary_face_type(5) = boundary_z_min
      cfg%boundary_face_type(6) = boundary_z_max
    else
      if (len_trim(boundary_condition) == 0) boundary_condition = 'periodic'
      if (trim(adjustl(boundary_condition)) /= 'periodic') then
        error stop 'legacy boundary_condition supports only periodic'
      end if
      cfg%boundary_face_type = 'periodic'
    end if
    if (all(cfg%boundary_face_type == 'periodic')) then
      cfg%boundary_condition = 'periodic'
    else
      cfg%boundary_condition = 'mixed'
    end if
    cfg%boundary_reference_rho = [boundary_x_min_reference_rho, &
      boundary_x_max_reference_rho, boundary_y_min_reference_rho, &
      boundary_y_max_reference_rho, boundary_z_min_reference_rho, &
      boundary_z_max_reference_rho]
    cfg%boundary_reference_velocity(:,1) = [boundary_x_min_reference_u, &
      boundary_x_min_reference_v, boundary_x_min_reference_w]
    cfg%boundary_reference_velocity(:,2) = [boundary_x_max_reference_u, &
      boundary_x_max_reference_v, boundary_x_max_reference_w]
    cfg%boundary_reference_velocity(:,3) = [boundary_y_min_reference_u, &
      boundary_y_min_reference_v, boundary_y_min_reference_w]
    cfg%boundary_reference_velocity(:,4) = [boundary_y_max_reference_u, &
      boundary_y_max_reference_v, boundary_y_max_reference_w]
    cfg%boundary_reference_velocity(:,5) = [boundary_z_min_reference_u, &
      boundary_z_min_reference_v, boundary_z_min_reference_w]
    cfg%boundary_reference_velocity(:,6) = [boundary_z_max_reference_u, &
      boundary_z_max_reference_v, boundary_z_max_reference_w]
    cfg%boundary_reference_p = [boundary_x_min_reference_p, &
      boundary_x_max_reference_p, boundary_y_min_reference_p, &
      boundary_y_max_reference_p, boundary_z_min_reference_p, &
      boundary_z_max_reference_p]
    cfg%boundary_nrbc_formulation = trim(adjustl(boundary_nrbc_formulation))
    cfg%boundary_nrbc_delta_r = boundary_nrbc_delta_r
    cfg%boundary_relaxation_strength = boundary_relaxation_strength
    cfg%boundary_length_scale = boundary_length_scale
    cfg%time_integrator = time_integrator
    cfg%hit_spectrum = hit_spectrum
    cfg%hit_seed = hit_seed
    cfg%hit_turbulent_mach = hit_turbulent_mach
    cfg%hit_turbulent_reynolds = hit_turbulent_reynolds
    cfg%hit_rms_velocity = hit_rms_velocity
    cfg%hit_peak_wavenumber = hit_peak_wavenumber
    cfg%hit_integral_length = hit_integral_length
    cfg%hit_kolmogorov_length = hit_kolmogorov_length
    cfg%hit_johnsen_length_scale_ratio = &
      hit_johnsen_length_scale_ratio
    cfg%hit_pope_energy_constant = hit_pope_energy_constant
    cfg%hit_pope_large_scale_constant = hit_pope_large_scale_constant
    cfg%hit_pope_dissipation_constant = &
      hit_pope_dissipation_constant
    cfg%hit_pope_large_scale_exponent = &
      hit_pope_large_scale_exponent
    cfg%hit_pope_dissipation_exponent = &
      hit_pope_dissipation_exponent
    cfg%hit_dealias_fraction = hit_dealias_fraction
    cfg%hit_isotropy_mode = hit_isotropy_mode
    cfg%hit_isotropy_k_cutoff = hit_isotropy_k_cutoff
    cfg%hit_isotropy_tolerance = hit_isotropy_tolerance
    cfg%hit_isotropy_max_iterations = hit_isotropy_max_iterations
    cfg%imported_turbulence_file = imported_turbulence_file
    cfg%imported_turbulence_mode = imported_turbulence_mode
    cfg%imported_turbulence_x_start = imported_turbulence_x_start
    cfg%imported_turbulence_x_length = imported_turbulence_x_length
    cfg%imported_turbulence_blend_cells = &
      imported_turbulence_blend_cells
    cfg%imported_turbulence_velocity_offset_x = &
      imported_turbulence_velocity_offset_x
    cfg%imported_turbulence_velocity_offset_y = &
      imported_turbulence_velocity_offset_y
    cfg%imported_turbulence_velocity_offset_z = &
      imported_turbulence_velocity_offset_z
    cfg%imported_turbulence_background_rho = &
      imported_turbulence_background_rho
    cfg%imported_turbulence_background_u = &
      imported_turbulence_background_u
    cfg%imported_turbulence_background_v = &
      imported_turbulence_background_v
    cfg%imported_turbulence_background_w = &
      imported_turbulence_background_w
    cfg%imported_turbulence_background_p = &
      imported_turbulence_background_p
    cfg%planar_shock_position = planar_shock_position
    cfg%planar_shock_direction = planar_shock_direction
    cfg%planar_shock_mach = planar_shock_mach
    cfg%planar_shock_upstream_rho = planar_shock_upstream_rho
    cfg%planar_shock_upstream_u = planar_shock_upstream_u
    cfg%planar_shock_upstream_v = planar_shock_upstream_v
    cfg%planar_shock_upstream_w = planar_shock_upstream_w
    cfg%planar_shock_upstream_p = planar_shock_upstream_p
    cfg%planar_shock_downstream_rho = planar_shock_downstream_rho
    cfg%planar_shock_downstream_u = planar_shock_downstream_u
    cfg%planar_shock_downstream_v = planar_shock_downstream_v
    cfg%planar_shock_downstream_w = planar_shock_downstream_w
    cfg%planar_shock_downstream_p = planar_shock_downstream_p
    cfg%shock_tube_diaphragm_position = shock_tube_diaphragm_position
    cfg%shock_tube_driver_rho = shock_tube_driver_rho
    cfg%shock_tube_driver_u = shock_tube_driver_u
    cfg%shock_tube_driver_v = shock_tube_driver_v
    cfg%shock_tube_driver_w = shock_tube_driver_w
    cfg%shock_tube_driver_p = shock_tube_driver_p
    cfg%shock_tube_driven_rho = shock_tube_driven_rho
    cfg%shock_tube_driven_u = shock_tube_driven_u
    cfg%shock_tube_driven_v = shock_tube_driven_v
    cfg%shock_tube_driven_w = shock_tube_driven_w
    cfg%shock_tube_driven_p = shock_tube_driven_p
    cfg%forcing_scheme = forcing_scheme
    cfg%forcing_spectrum = forcing_spectrum
    cfg%forcing_fft_backend = forcing_fft_backend
    cfg%forcing_k_cutoff = forcing_k_cutoff
    cfg%forcing_target_dissipation = forcing_target_dissipation
    cfg%forcing_target_velocity_variance = forcing_target_velocity_variance
    cfg%forcing_feedback_exponent = forcing_feedback_exponent
    cfg%forcing_target_integral_reynolds = forcing_target_integral_reynolds
    cfg%forcing_target_integral_length = forcing_target_integral_length
    cfg%forcing_dilatational_ratio = forcing_dilatational_ratio
    cfg%forcing_denominator_floor = forcing_denominator_floor
    cfg%forcing_max_coefficient = forcing_max_coefficient
    cfg%forcing_report_interval = forcing_report_interval
  end subroutine read_nse_input

  subroutine read_all_inputs(filename, sim, gpe, nse)
    character(len=*), intent(in) :: filename
    type(simulation_config), intent(inout) :: sim
    type(gpe_config), intent(inout), optional :: gpe
    type(nse_config), intent(inout), optional :: nse

    ! Only the single-component NSE entry points may opt into mapped runs.
    call read_common_input(filename, sim, allow_grid_preview=present(nse))
    if (present(gpe)) call read_gpe_input(filename, gpe)
    if (present(nse)) then
      nse%cfl = sim%cfl
      call read_nse_input(filename, nse)
      if (trim(sim%initial_condition)=='uniform_flow') then
        if (.not.all(ieee_is_finite(nse%uniform_state))) error stop 'uniform_state must be finite'
        if (nse%uniform_state(1)<=nse%small_rho.or.nse%uniform_state(5)<=nse%small_p) &
          error stop 'uniform_state requires explicit density and pressure above solver floors'
      end if
      if (sim%initial_condition=='temporal_planar_jet') call validate_temporal_jet(sim, nse)
      call validate_mapped_run(sim, nse)
    end if
  end subroutine read_all_inputs

  subroutine validate_temporal_jet(sim,nse)
    type(simulation_config), intent(in) :: sim
    type(nse_config), intent(in) :: nse
    real(dp) :: half_domain
    half_domain = 0.5_dp*(sim%y_max-sim%y_min)
    if (.not.all(ieee_is_finite([nse%mach,nse%gamma,nse%rho0,nse%jet_theta,nse%jet_length,nse%jet_rms, &
        nse%jet_sponge_width,nse%jet_sponge_strength,half_domain]))) error stop 'Nonfinite temporal jet data'
    if (nse%mach<=0.or.nse%gamma<=1.or.nse%rho0/=1.or.nse%jet_theta<=0.or. &
        nse%jet_length<=0.or.nse%jet_rms<0.or.nse%jet_seed<0) error stop 'Invalid temporal jet parameters'
    if (half_domain<=0.5_dp.or.nse%jet_sponge_width<0.or.nse%jet_sponge_width>=half_domain-0.5_dp.or. &
        nse%jet_sponge_strength<0.or.nse%jet_sponge_strength>1) error stop 'Invalid temporal jet sponge'
    if (any(nse%boundary_face_type([1,2,5,6])/='periodic').or. &
        any(nse%boundary_face_type(3:4)/='non_reflecting')) &
      error stop 'Temporal jet requires periodic x,z and non_reflecting y'
    if (sim%grid_mapping/='atanh'.or.any(sim%grid_stretch([1,3])/=0).or.sim%grid_stretch(2)<=0) &
      error stop 'Temporal jet requires atanh stretching in y only'
    if (sim%rank==0) then
      write(*,'(A,3ES16.8,I12)') 'Temporal jet theta, rms, length, seed = ', &
        nse%jet_theta,nse%jet_rms,nse%jet_length,nse%jet_seed
      write(*,'(A,2ES16.8)') 'Temporal jet sponge width, strength = ',nse%jet_sponge_width,nse%jet_sponge_strength
    end if
  end subroutine validate_temporal_jet

  subroutine validate_mapped_run(sim, nse)
    type(simulation_config), intent(inout) :: sim
    type(nse_config), intent(in) :: nse
    integer :: f
    sim%mapped_keep6=.false.
    if (trim(sim%grid_mapping)=='uniform') return
    sim%mapped_keep6=trim(nse%convective_scheme)=='keep6'
    if(trim(nse%convective_scheme)=='hybrid') &
      sim%mapped_keep6=trim(nse%hybrid_smooth_scheme)=='keep6'
    if (nse%nv/=5) error stop 'Nonuniform production supports single-component NSE only'
    if (sim%initial_condition/='taylor_green'.and.sim%initial_condition/='uniform_flow'.and. &
        sim%initial_condition/='temporal_planar_jet') error stop 'Unsupported nonuniform initial condition'
    if(len_trim(sim%restart_file)>0) then
      f=len_trim(sim%restart_file)
      if(f<4) error stop 'Nonuniform restart requires SLF with grid metadata'
      if(sim%restart_file(f-3:f)/='.slf') error stop 'Nonuniform restart requires SLF with grid metadata'
    end if
    if (trim(sim%output_format)/='vtr'.and.trim(sim%output_format)/='slf') &
      error stop 'Nonuniform output requires SLF or VTR'
    if (trim(nse%forcing_scheme)/='none') error stop 'Nonuniform forcing is not supported'
    select case(trim(nse%convective_scheme))
    case('keep2','keep6','weno5z_roe')
    case('hybrid')
      if ((trim(nse%hybrid_smooth_scheme)/='keep2'.and.trim(nse%hybrid_smooth_scheme)/='keep6') &
          .or.trim(nse%hybrid_shock_scheme)/='weno5z_roe') &
        error stop 'Nonuniform hybrid requires smooth=keep2/keep6 and shock=weno5z_roe'
    case default
      error stop 'Nonuniform production supports KEEP2, KEEP6, WENO5Z_Roe or KEEP2/WENO hybrid'
    end select
    if (trim(nse%viscous_scheme)/='none'.and.trim(nse%viscous_scheme)/='fv2'.and. &
        trim(nse%viscous_scheme)/='central6') error stop 'Unsupported nonuniform viscosity'
    if(trim(nse%viscous_scheme)=='central6') then
      if(.not.sim%mapped_keep6.and..not.nse%fh_enabled) &
        error stop 'Mapped CENTRAL6 requires KEEP6 or KEEP6/WENO hybrid'
      if(sim%mapped_keep6.or..not.nse%fh_enabled) sim%nghost=max(6,sim%nghost)
    end if
    do f=1,6
      select case(trim(nse%boundary_face_type(f)))
      case('periodic','non_reflecting','dirichlet','reflective')
      case default
        error stop 'Unsupported boundary for nonuniform production'
      end select
    end do
  end subroutine validate_mapped_run

end module mod_input_reader
