! Delgado-Buscalioni & Dejoan, PRE 78, 046708 (2008), Eqs. 24-28, 35 and B1.
! Collocated, energy-conserving NSE: replace the two acoustic rates of the
! deterministic boundary-cell RHS, retaining transverse FH diffusion.
! Existing stochastic fluxes drive the incoming mode once, after SSPRK3.
module mod_nse_nrbc
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use mod_precision, only : dp
  use mod_common_config, only : simulation_config
  use mod_model_config, only : nse_config, nse_dynamic_viscosity, validate_nse_transport
  use mod_grid_fvm, only : axis_y
  use mod_nse_fluctuating, only : fh_normal_transport
  implicit none
  private
  public :: validate_nrbc, nrbc_y_coefficients, nrbc_dt_limit, apply_nrbc_y_rhs

contains

  subroutine validate_nrbc(sim,nse)
    type(simulation_config), intent(in) :: sim
    type(nse_config), intent(in) :: nse
    select case(nse%boundary_nrbc_formulation)
    case('characteristic_relaxation')
      return
    case('delgado_dejoan_2008')
      if (sim%ny<2.or.any(nse%boundary_face_type([1,2,5,6])/='periodic').or. &
          any(nse%boundary_face_type(3:4)/='non_reflecting')) &
        error stop 'delgado_dejoan_2008 requires periodic x,z and two open y faces with ny>=2'
      if (.not.ieee_is_finite(nse%boundary_nrbc_delta_r).or.nse%boundary_nrbc_delta_r<=0) &
        error stop 'boundary_nrbc_delta_r must be finite and positive'
      if (nse%viscous_scheme=='none'.or..not.ieee_is_finite(nse%reynolds).or.nse%reynolds<=0) &
        error stop 'delgado_dejoan_2008 requires viscosity and positive Reynolds number'
      if (nse%fh_enabled.and.any(nse%fh_boundary_model(3:4)/=1)) &
        error stop 'delgado_dejoan_2008 needs FH thermal_reservoir on both y faces'
      call validate_nse_transport(nse)
    case default
      error stop 'Unsupported boundary_nrbc_formulation'
    end select
  end subroutine

  subroutine nrbc_y_coefficients(sim,nse,rates,distances)
    ! Both physical faces use global geometry, independent of MPI partition.
    type(simulation_config), intent(in) :: sim
    type(nse_config), intent(in) :: nse
    real(dp), intent(out) :: rates(2),distances(2)
    real(dp) :: h(2),rho,theta,nu_l
    integer :: b,ny
    ny=sim%ny
    if (sim%grid_mapping=='uniform') then
      h=sim%dy
      distances=sim%dy
    else
      ! The same control-volume norm as the LLNS divergence in fh_spacing.
      h=axis_y%width([1,ny])
      if (sim%mapped_keep6) h=axis_y%keep6_metric([1,ny])
      distances=[axis_y%center(2)-axis_y%center(1),axis_y%center(ny)-axis_y%center(ny-1)]
    end if
    do b=1,2
      rho=nse%boundary_reference_rho(b+2)
      theta=nse%boundary_reference_p(b+2)/rho
      ! Stokes hypothesis, zero bulk viscosity, evaluated at the exterior state.
      nu_l=(4.0_dp/3.0_dp)*nse_dynamic_viscosity(nse,theta)/rho
      rates(b)=nu_l/(nse%boundary_nrbc_delta_r*h(b))**2
    end do
    if (.not.all(ieee_is_finite([rates,distances])).or.minval([rates,distances])<=0) &
      error stop 'Invalid boundary relaxation rate or y spacing'
  end subroutine

  real(dp) function nrbc_dt_limit(sim,nse) result(dt)
    type(simulation_config), intent(in) :: sim
    type(nse_config), intent(in) :: nse
    real(dp) :: rates(2),distances(2)
    call nrbc_y_coefficients(sim,nse,rates,distances)
    dt=2*nse%cfl/maxval(rates)  ! incoming mode decays at K/2
  end function

  subroutine apply_nrbc_y_rhs(q,rhs,fface,sim,nse,js,je,ks,ke)
    type(simulation_config), intent(in) :: sim
    type(nse_config), intent(in) :: nse
    integer, intent(in) :: js,je,ks,ke
    real(dp), intent(in) :: q(1-sim%nghost:,js-sim%nghost:,ks-sim%nghost:,:)
    real(dp), intent(in) :: fface(0:,js-1:,ks-1:,:)
    real(dp), intent(inout) :: rhs(1-sim%nghost:,js-sim%nghost:,ks-sim%nghost:,:)
    real(dp) :: rates(2),distances(2),pe,ve,re,c,z,normal(5),h
    integer :: b,i,j,k,s
    if (js/=1.and.je/=sim%ny) return
    call nrbc_y_coefficients(sim,nse,rates,distances)
    do b=1,2
      j=merge(1,sim%ny,b==1)
      if (j<js.or.j>je) cycle
      s=2*b-3
      re=nse%boundary_reference_rho(b+2)
      pe=nse%boundary_reference_p(b+2)
      ve=nse%boundary_reference_velocity(2,b+2)
      c=sqrt(nse%gamma*pe/re)
      z=re*c
      h=sim%dy
      if (sim%grid_mapping/='uniform') h=merge(axis_y%keep6_metric(j),axis_y%width(j),sim%mapped_keep6)
      !$omp do collapse(2) schedule(static)
      do k=ks,ke
        do i=1,sim%nx
          ! Replace only the y contribution. Tangential acoustics, shear
          ! and the paired transverse FH transport must remain coupled.
          normal=(fface(i,j-1,k,:)-fface(i,j,k,:))/h
          if (nse%fh_enabled) normal(2:5)=normal(2:5)+fh_normal_transport(i,j,k,sim,nse)
          call acoustic_rhs(q(i,j,k,:),q(i,j-s,k,:),rhs(i,j,k,:),normal,nse%gamma-1, &
            s,c,z,pe,ve,rates(b),distances(b))
        end do
      end do
      !$omp end do
    end do
  end subroutine

  pure subroutine acoustic_rhs(q,interior,r,normal,gm,s,c,z,pe,ve,rate,distance)
    real(dp), intent(in) :: normal(5)
    real(dp), intent(in) :: q(:),interior(:),gm,c,z,pe,ve,rate,distance
    real(dp), intent(inout) :: r(:)
    integer, intent(in) :: s
    real(dp) :: rho,u(3),v,p,pi,vn,kin,lin,lout,dp0,dpress,dvel,drho
    rho=q(1)
    u=q(2:4)/rho
    vn=s*u(2)
    if (abs(vn)>=c) return  ! two characteristics of the same sign, outside LODI model
    kin=0.5_dp*dot_product(u,u)
    p=gm*(q(5)-rho*kin)
    pi=gm*(interior(5)-0.5_dp*dot_product(interior(2:4),interior(2:4))/interior(1))
    v=interior(3)/interior(1)
    ! The normal points out of the domain on both faces. A pure outgoing
    ! wave has p-pe = Z (vn-vne) and contributes nothing to Lin.
    lout=(vn+c)*((p-pi)+z*s*(u(2)-v))/distance
    lin=0.5_dp*rate*((p-pe)-z*s*(u(2)-ve))

    ! Retain the interior entropy (p_t-c^2 rho_t) and tangential velocity
    ! rates. Apply only the acoustic correction as a conserved flux change.
    dp0=gm*(normal(5)-dot_product(u,normal(2:4))+kin*normal(1))
    dpress=-0.5_dp*(lout+lin)-dp0
    dvel=-0.5_dp*s*(lout-lin)/z-(normal(3)-u(2)*normal(1))/rho
    drho=dpress/(c*c)
    r(1)=r(1)+drho
    r(2:4)=r(2:4)+u*drho
    r(3)=r(3)+rho*dvel
    r(5)=r(5)+dpress/gm+kin*drho+rho*u(2)*dvel
  end subroutine
end module mod_nse_nrbc
