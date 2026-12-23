program references
  use iso_fortran_env, only: dp => real64, qp => real128, iostat_end
  use high_precision
  use reference_quadrature
  implicit none
  integer, parameter :: radii_tenths(3) = [5,10,17]
  real(dp), parameter :: ratios(7) = [5.0_dp,2.5_dp,2.0_dp,1.0_dp,0.5_dp,0.25_dp,0.125_dp]
  type(reference_value) :: time(3), intercept(7), slope(7)
  real(dp) :: unc(4), corr(4,2), steady, deficit(2)
  real(qp) :: ratio
  real(dp) :: stored_unc(4), stored_corr(4,2), stored_slab(3)
  character(72) :: target
  integer :: i,ios

  print '(a)', 'Eq. (8)   R   time factor at t = 10'
  do i = 1,3
    time(i) = time_factor(radii_tenths(i))
    print '(f5.1,2x,a)', radii_tenths(i)/10.0_dp, trim(time(i)%full)
  end do
  print '(a)', 'GLS   h/ell   outer intercept weight a and positive outer slope weight c'
  do i = 1,7
    call gls_weights(ratios(i),intercept(i),slope(i))
    print '(f7.3,a,a)', ratios(i),'  a = ',trim(intercept(i)%full)
    print '(7x,a,a)', '  c = ',trim(slope(i)%full)
  end do
  call grid_variances(unc,corr)
  print '(a)', 'Figure 3   Nx   independent variance, correlated variances at ell = 0.25 and 1.00'
  do i = 1,4
    print '(i4,3(2x,es23.16))', 2**(i+1),unc(i),corr(i,:)
  end do
  call slab_response(steady,deficit)
  print '(a)', 'D.1   steady response, deficits at t = 0.001 and 10'
  print '(3(2x,es23.16))', steady,deficit

  ! Read the comparison values only after all four calculations are complete.
  do i = 1,3
    read(*,'(a)') target
    if (target /= time(i)%rounded) error stop 'Eq. (8) time factor mismatch'
  end do
  do i = 1,7
    read(*,*) ratio
    if (ratio /= real(ratios(i),qp)) error stop 'GLS width-to-length ratio mismatch'
    read(*,'(a)') target
    if (target /= intercept(i)%rounded) error stop 'GLS intercept mismatch'
    read(*,'(a)') target
    if (target /= slope(i)%rounded) error stop 'GLS slope mismatch'
  end do
  read(*,*) stored_unc,stored_corr,stored_slab
  read(*,'(a)',iostat=ios) target
  if (ios /= iostat_end) error stop 'Unexpected reference data'
  if (.not. all(abs(unc-stored_unc) <= 1e-18_dp)) error stop 'Independent variance mismatch'
  if (.not. all(abs(corr-stored_corr) <= 5e-16_dp)) error stop 'Correlated variance mismatch'
  if (.not. all(abs([steady,deficit]-stored_slab) <= 2e-13_dp)) error stop 'Slab response mismatch'
  print '(a)', 'All 32 values agree with the stored references at the specified precision or tolerance.'
end program references
