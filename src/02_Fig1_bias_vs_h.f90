! Program 02: bias decay vs h and m (paper Fig. 1, Sec. 4.2)

program bias_scaling
  use thermal_numerics, only: dp, fit_bilinear_ols, gauss_legendre, grid_basis_integrals, grid_centers, sample_gaussian, &
    gaussian_reference
  implicit none (type, external)

  integer, parameter :: maxnc = 2048
  integer, parameter :: maxms = 8

  integer :: nx, ny, nc, np, iw, im, ip
  real(dp) :: x0, y0, xobs, yobs, zobs, tp, hx, hy
  real(dp) :: xc(maxnc), yc(maxnc)
  real(dp) :: q0(maxnc), q1x(maxnc), q1y(maxnc), qxy(maxnc)
  real(dp) :: profile_samples(maxnc, maxms, maxms), beta(4, maxnc)
  real(dp) :: xg(200), wg(200), xg80(200), wg80(200)
  real(dp) :: bsl(3, 4), slops, sx, sy, sxx, sxy, xi, yi
  real(dp) :: hlist(4), wlist(3), mlist(5)
  real(dp) :: truth(3), supplement(5,3), h, bias, reference_half
  900 format(a10, 2x, i4, 2x, i4, 2x, 1pd26.17)
  910 format(5(1pd26.17, 2x))

  x0 = 1.0_dp
  y0 = 0.5_dp
  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  np = 20

  hlist(1) = 0.25_dp
  hlist(2) = 0.125_dp
  hlist(3) = 0.0625_dp
  hlist(4) = 0.03125_dp
  wlist(1) = 0.25_dp
  wlist(2) = 0.50_dp
  wlist(3) = 1.00_dp
  mlist(1) = 2.0_dp
  mlist(2) = 3.0_dp
  mlist(3) = 4.0_dp
  mlist(4) = 6.0_dp
  mlist(5) = 8.0_dp

  call gauss_legendre(np, xg, wg)
  call gauss_legendre(80, xg80, wg80)

  ! The basis integrals depend on h, not on the profile or sample density.
  do iw = 1, size(wlist)
    truth(iw) = gaussian_reference(x0, y0, xobs, yobs, zobs, tp, wlist(iw), xg80, wg80, 80)
  end do
  reference_half = gaussian_reference(x0, y0, xobs, yobs, zobs, tp, 0.5_dp, xg80, wg80, 80)
  do ip = 1, size(hlist)
    h = hlist(ip)
    nx = nint(2.0_dp/h)
    ny = nint(1.0_dp/h)
    nc = nx*ny
    call grid_centers(nx, ny, x0, y0, xc, yc, hx, hy)
    call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, q0, q1x, q1y, qxy)
    do iw = 1, size(wlist)
      bsl(iw,ip) = fitted_value(4,wlist(iw)) - truth(iw)
    end do
    if (ip > size(supplement,2)) cycle
    do im = 1, size(mlist)
      supplement(im,ip) = abs(fitted_value(int(mlist(im)),0.5_dp) - reference_half)
    end do
  end do

  write(*, *) '=============================================='
  write(*, *) 'Figure 1: ln|Bias| vs ln h, m=4'
  write(*, *) 'w h bias ln|bias| ln h'
  do iw = 1, 3
    do ip = 1, 4
      h = hlist(ip)
      bias = bsl(iw,ip)
      write(*, 910) wlist(iw), h, bias, log(abs(bias)), log(h)
    end do
  end do

  ! Supplementary bias
  write(*, *) '=============================================='
  write(*, *) 'Supplementary: |Bias| vs h and m, Gaussian w=0.5'
  write(*, *) 'NC m |bias|'
  do iw = 1, 3
    sx = 0.0_dp
    sy = 0.0_dp
    sxx = 0.0_dp
    sxy = 0.0_dp
    do ip = 1, 4
      xi = log(hlist(ip))
      yi = log(abs(bsl(iw, ip)))
      sx = sx+xi
      sy = sy+yi
      sxx = sxx+xi*xi
      sxy = sxy+xi*yi
    end do
    slops = (4.0_dp*sxy-sx*sy)/(4.0_dp*sxx-sx*sx)
    write(*, *) 'Fig.1 LSQ slope, omega=', wlist(iw), ' :', slops
  end do
  do ip = 1, size(supplement,2)
    nc = nint(2.0_dp/hlist(ip))*nint(1.0_dp/hlist(ip))
    do im = 1, size(mlist)
      write(*, 900) 'BIAS', nc, int(mlist(im)), supplement(im,ip)
    end do
  end do
  write(*, *) '=============================================='

contains

  real(dp) function fitted_value(points, width) result(value)
    integer, intent(in) :: points
    real(dp), intent(in) :: width
    integer :: ic
    call sample_gaussian(nx, ny, points, width, xc, yc, hx, hy, profile_samples)
    call fit_bilinear_ols(nc, points, profile_samples, beta)
    value = 0
    do ic = 1, nc
      value = value + beta(1,ic)*q0(ic) + beta(2,ic)*q1x(ic) + beta(3,ic)*q1y(ic) + beta(4,ic)*qxy(ic)
    end do
  end function

end program bias_scaling
