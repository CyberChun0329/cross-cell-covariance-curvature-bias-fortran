! Program 08: Table 2 Gaussian coverage of both targets.
! Run programs 09 and 14 first in the same working directory.

program table2
  use thermal_numerics, only: dp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none (type, external)

  integer :: nx, ny, ms, i, unit_id, status
  real(dp) :: sx, sy, sigma, omega, lx, ly, bi, bg, vi, vg, vw
  real(dp), parameter :: z = 1.959963984540054_dp
  real(dp) :: kappa, bound, vcal, h0, h, sd, cf, cp
  real(dp) :: vt(5), vh(5), bias(5), extra(5)
  character(len = 24), parameter :: scenario(5) = [character(len = 24) :: 'Uncorrelated', 'Correlated, correct', &
    'Ignore cross-cell', 'Calibration, delta=0.30', 'Known bias added']

  open(newunit=unit_id, file='table2_inputs.dat', status='old', action='read', iostat=status)
  if (status /= 0) error stop 'Run program 09 first in this directory.'
  read(unit_id, *, iostat=status) nx, ny, ms, sx, sy, sigma, omega, lx, ly
  if (status /= 0) error stop 'Invalid design record in table2_inputs.dat.'
  read(unit_id, *, iostat=status) vi, bi, vg, vw, bg
  close(unit_id)
  if (status /= 0) error stop 'Invalid moments record in table2_inputs.dat.'
  if (.not. all(ieee_is_finite([sx, sy, sigma, omega, lx, ly, vi, bi, vg, vw, bg]))) then
    error stop 'Nonfinite inputs in table2_inputs.dat.'
  end if
  if (min(vi, vg, vw) <= 0.0_dp) error stop 'Invalid variances from program 09.'

  open(newunit=unit_id, file='kappa.dat', status='old', action='read', iostat=status)
  if (status /= 0) error stop 'Run program 14 after 09 in this directory.'
  read(unit_id, *, iostat=status) kappa, bound, vcal
  close(unit_id)
  if (status /= 0) error stop 'Could not read kappa.dat.'
  if (.not. all(ieee_is_finite([kappa, bound, vcal]))) error stop 'Nonfinite calibration in kappa.dat.'
  if (kappa < bound .or. bound <= 0.0_dp .or. abs(vg - vcal) > 1e-6_dp*vg) then
    error stop 'Calibration does not match table2_inputs.dat. Run program 14 after 09.'
  end if

  vt = [vi, vg, vg, vg, vg]
  vh = [vi, vg, vw, kappa**2*vg, vg]
  bias = [bi, bg, bg, bg, bg]
  extra = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, abs(bg)]
  h0 = z*sqrt(vi)

  write(*, 900) 'Table 2: (Nx,Ny,m)=', nx, ny, ms, ', sigma=', sigma, ', omega=', omega
  write(*, '(A,F5.2,A,F5.2)') 'Correlated cases lx=', lx, ', ly=', ly
  write(*, '(A,F5.2)') 'Applied calibration factor ', kappa
  write(*, 910) 'Scenario', 'Fitted coverage', 'Physical coverage', 'Relative width', 'True variance', 'Interval variance'
  do i = 1, 5
    h = z*sqrt(vh(i))+extra(i)
    sd = sqrt(vt(i))
    cf = 1.0_dp-erfc(h/(sd*sqrt(2.0_dp)))
    cp = 0.5_dp*(erfc((bias(i)-h)/(sd*sqrt(2.0_dp)))- erfc((bias(i)+h)/(sd*sqrt(2.0_dp))))
    write(*, 920) scenario(i), cf, cp, h/h0, vt(i), vh(i)
  end do
  write(*, '(A,F6.1)') 'Table 2 calibrated relative width ', z*sqrt(vh(4))/h0
  900 format(a, '(', i2, ',', i1, ',', i1, ')', 2(a, f4.2))
  910 format(a24, 5(2x, a18))
  920 format(a24, 3(2x, f18.10), 2(2x, es18.10))
end program table2
