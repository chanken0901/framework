program test_grid_axis
  use mod_precision, only: dp
  use mod_grid_axis
  implicit none
  type(grid_axis) :: axis,periodic
  real(dp) :: edges(0:12),w(0:6,0:2),x(0:6),target,value,exact,scale
  integer :: i,k,d
  character(32) :: mode
  if(command_argument_count()>0) then
    call get_command_argument(1,mode)
    edges=[(real(i,dp),i=0,12)];edges(4)=edges(3)
    call build_axis(edges,3,.false.,axis)
    stop
  end if
  call build_sinh_axis(12,3,-1._dp,1._dp,0._dp,.false.,axis)
  if(maxval(abs(axis%width(1:12)-1._dp/6))>1.e-14_dp) error stop 'Uniform widths'
  if(maxval(abs(axis%d1(:,6)*axis%width(6)- &
    [-1._dp/60,3._dp/20,-3._dp/4,0._dp,3._dp/4,-3._dp/20,1._dp/60]))>1.e-12_dp) &
    error stop 'Uniform first derivative coefficients'
  call build_sinh_axis(12,3,-1._dp,1._dp,2._dp,.false.,axis)
  if(axis%width(6)>=axis%width(1)) error stop 'Center refinement'
  call check_jet_axis(128)
  call check_jet_axis(1400)
  do i=0,12
    edges(i)=(real(i,dp)/12)**1.5_dp
  end do
  call build_axis(edges,3,.true.,periodic)
  if(abs(periodic%width(0)-periodic%width(12))>1.e-14_dp) error stop 'Periodic left ghost'
  if(abs(periodic%width(13)-periodic%width(1))>1.e-14_dp) error stop 'Periodic right ghost'
  do i=1,12
    x=axis%center(i-3:i+3);target=axis%center(i)
    scale=maxval(abs(x-target));x=(x-target)/scale
    call axis_derivative_weights(x,0._dp,w)
    do d=1,2
      do k=0,6
        value=sum(w(:,d)*x**k);exact=0
        if(k==d) exact=real(d,dp)
        if(abs(value-exact)>1.e-10_dp) error stop 'Polynomial derivative exactness'
      end do
    end do
  end do
  print *, '[OK] nonuniform axis geometry and polynomial derivative coefficients'
contains
  subroutine check_jet_axis(n)
    use mod_common_config, only: simulation_config
    use mod_grid_fvm, only: jet=>axis_y,jet_sponge_weights
    integer, intent(in) :: n
    type(simulation_config) :: sim
    integer :: j,mode
    real(dp) :: expected,weight(n),sponge(2,n)
    call build_mapped_axis('atanh',n,6,-15._dp,15._dp,4._dp,.false.,jet)
    call prepare_axis_weno(jet)
    if(jet%edge(0)/=-15._dp.or.jet%edge(n)/=15._dp) error stop 'Jet grid bounds'
    do j=1,n-1
      expected=-15._dp/4*atanh(tanh(4._dp)*(1-2._dp*j/n))
      if(abs(jet%edge(j)-expected)>1.e-12_dp) error stop 'Jet atanh mapping'
    end do
    if(maxval(abs(jet%center(1:n)+jet%center(n:1:-1)))>1.e-11_dp) error stop 'Jet grid symmetry'
    if(abs(sum(jet%width(1:n))-30._dp)>1.e-11_dp) error stop 'Jet total width'
    if(minval(jet%keep6_metric(-2:n+3))<=0) error stop 'Jet nonpositive mapped metric'
    if(abs(sum(jet%keep6_metric(1:n))-30._dp)>1.e-11_dp) error stop 'Jet integration weights'
    sim%ny=n;sim%y_min=-15._dp;sim%y_max=15._dp
    do mode=0,1
      sim%mapped_keep6=mode==1
      weight=merge(jet%keep6_metric(1:n),jet%width(1:n),sim%mapped_keep6)
      do j=1,n
        sponge(:,j)=jet_sponge_weights(sim,8._dp,1._dp,j)
        if(abs(jet%center(j))<=7._dp.and.any(sponge(:,j)/=0)) error stop 'Jet sponge leaks into core'
        if(minval(sponge(:,j))<0.or.sum(sponge(:,j))>.5_dp) error stop 'Jet sponge stability'
        if(any(jet_sponge_weights(sim,8._dp,0._dp,j)/=0)) error stop 'Disabled sponge'
      end do
      if(sponge(1,1)/=0.or.sponge(2,n)/=0) error stop 'Jet sponge exterior flux'
      if(sponge(2,1)<=0.or.sponge(1,n)<=0) error stop 'Inactive jet sponge'
      if(maxval(abs(sponge(2,1:n-1)*weight(1:n-1)-sponge(1,2:n)*weight(2:n)))>1.e-13_dp) &
        error stop 'Jet sponge shared transfer is not conservative'
    end do
    if(n==1400) then
      if(abs(jet%minimum_width-5.36e-3_dp)>1.e-5_dp) error stop 'Jet center spacing'
      j=minloc(abs(jet%center(1:n)-0.5_dp),dim=1)
      if(abs(jet%width(j)-5.45e-3_dp)>1.e-5_dp) error stop 'Jet shear spacing'
      j=minloc(abs(jet%center(1:n)-7._dp),dim=1)
      if(abs(jet%width(j)-5.91e-2_dp)>1.e-3_dp) error stop 'Jet sponge spacing'
    end if
  end subroutine
end program
