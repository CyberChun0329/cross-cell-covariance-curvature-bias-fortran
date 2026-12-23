! Program 10: residual correlation mismatch and coverage (paper Table 4, Sec. 5.1)
! true l0=0.05, calibrated l=alpha*l0
! NC=64, m=4, sigma=0.1

program correlation_mismatch
  use thermal_numerics, only: dp, covariance_form, gauss_legendre, grid_basis_integrals, grid_centers, &
    local_regression_weights, normal_cdf
  implicit none (type, external)

  integer, parameter :: maxnc = 64
  integer, parameter :: maxq = 200
  integer, parameter :: maxm = 1024
  integer :: nx, ny, ms, nc, np, m, k, l, ic, ia, ier
  real(dp) :: x0, y0, xobs, yobs, zobs, tp, sig2, l0, lx, ly
  real(dp) :: hx, hy, z
  real(dp) :: xc(maxnc), yc(maxnc)
  real(dp) :: q0(maxnc), q1x(maxnc), q1y(maxnc), qxy(maxnc)
  real(dp) :: xg(maxq), wg(maxq)
  real(dp) :: xn(maxm), yn(maxm)
  real(dp) :: wtr(maxm)
  real(dp) :: alpha(7)
  real(dp) :: vtrue, vrep, ratio, kloc, kglob, kl(7)
  real(dp) :: cn, ci, wn, wi, reported(7), ratios(7)

  920 format(1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14)

  x0 = 1.0_dp
  y0 = 0.5_dp
  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  sig2 = 1.0e-2_dp
  l0 = 0.05_dp
  nx = 16
  ny = 4
  ms = 4
  np = 20
  nc = nx*ny
  m = nc*ms*ms
  z = 1.959963984540054_dp

  alpha(1) = 0.50_dp
  alpha(2) = 0.70_dp
  alpha(3) = 0.85_dp
  alpha(4) = 1.00_dp
  alpha(5) = 1.15_dp
  alpha(6) = 1.30_dp
  alpha(7) = 1.50_dp

  call gauss_legendre(np, xg, wg)
  call grid_centers(nx, ny, x0, y0, xc, yc, hx, hy)
  call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, q0, q1x, q1y, qxy)

  m = 0
  do ic = 1, nc
    do k = 1, ms
      do l = 1, ms
        m = m+1
        xn(m) = xc(ic)+0.5_dp*hx* (-1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp))
        yn(m) = yc(ic)+0.5_dp*hy* (-1.0_dp+(2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp))
      end do
    end do
  end do

  write(*, *) '=============================================='
  write(*, *) 'Table 4: residual correlation mismatch, l0=0.05'
  write(*, *) 'alpha  Vrep  Vtrue  ratio  kappa_local'
  kglob = 1.0_dp
  do ia = 1, 7
    lx = alpha(ia)*l0
    ly = lx
    call weights(ms, hx, hy, nc, xc, yc, q0, q1x, q1y, qxy, lx, ly, sig2, wtr, ier)
    if (ier /= 0) then
      write(*, *) 'weights failed at alpha', alpha(ia), ier
      error stop 1
    end if
    vrep = covariance_form(wtr, xn, yn, m, lx, ly, sig2)
    vtrue = covariance_form(wtr, xn, yn, m, l0, l0, sig2)
    ratio = vtrue/vrep
    reported(ia) = vrep
    ratios(ia) = ratio
    kloc = sqrt(ratio)
    if (kloc < 1.0_dp) kloc = 1.0_dp
    kl(ia) = kloc
    if (kloc > kglob) kglob = kloc
    write(*, 920) alpha(ia), vrep, vtrue, ratio, kloc
  end do
  write(*, *) 'VTRUE for last alpha = ', vtrue
  write(*, *) 'Max oracle factor over listed ratios = ', kglob
  write(*, *) 'This is not a full covariance certificate.'

  write(*, *) '=============================================='
  write(*, *) 'Table 4: nominal/inflated coverage and width'
  write(*, *) 'alpha  cov_nom  cov_inf  W_nom  W_inf'
  do ia = 1, 7
    vrep = reported(ia)
    ratio = ratios(ia)
    cn = 2.0_dp*normal_cdf(z/sqrt(ratio))-1.0_dp
    ci = 2.0_dp*normal_cdf(z*kl(ia)/sqrt(ratio))-1.0_dp
    wn = 2.0_dp*z*sqrt(vrep)
    wi = kl(ia)*wn
    write(*, 920) alpha(ia), cn, ci, wn, wi
  end do
  write(*, *) '=============================================='

contains

  ! Separable four-point Gaussian GLS for all cells at (LX,LY)
  subroutine weights(ms, hx, hy, nc, xc, yc, q0, q1x, q1y, qxy, lx, ly, sig2, w, ier)
    integer, parameter :: maxp = 64
    integer, intent(in) :: ms, nc
    integer :: ic, ip
    integer, intent(out) :: ier
    real(dp), intent(in) :: hx, hy, lx, ly, sig2
    real(dp), intent(in) :: xc(nc), yc(nc)
    real(dp), intent(in) :: q0(nc), q1x(nc), q1y(nc), qxy(nc)
    real(dp), intent(out) :: w(nc*ms*ms)
    real(dp) :: wgls(maxp), wols(maxp), qv(4)
    ier = 0
    do ic = 1, nc
      qv(1) = q0(ic)
      qv(2) = q1x(ic)
      qv(3) = q1y(ic)
      qv(4) = qxy(ic)
      call local_regression_weights(ms, hx, hy, xc(ic), yc(ic), lx, ly, sig2, qv, wgls, wols, ier)
      if (ier /= 0) return
      do ip = 1, ms*ms
        w((ic-1)*ms*ms+ip) = wgls(ip)
      end do
    end do
  end subroutine weights

end program correlation_mismatch
