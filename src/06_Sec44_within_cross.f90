! Program 06: within/cross variance, GLS vs OLS (paper Sec. 4.4)
! NX=16, NY=4 (NC=64), MS=4, M=1024.
! GLS uses the separable four-point Gaussian solve; OLS uses normal equations.

program variance_partition
  use thermal_numerics, only: dp, gauss_legendre, gaussian_correlation, grid_basis_integrals, grid_centers, &
    local_regression_weights
  implicit none (type, external)

  integer, parameter :: maxnc = 64
  integer, parameter :: maxq = 200
  integer, parameter :: maxp = 16
  integer, parameter :: maxm = 1024

  real(dp) :: covariance
  integer :: pid(maxm)

  integer :: nx, ny, ms, nc, np, m, i, j, k, l, ic, ip, ia, ier
  real(dp) :: x0, y0, xobs, yobs, zobs, tp, sig2
  real(dp) :: hx, hy
  real(dp) :: xc(maxnc), yc(maxnc)
  real(dp) :: q0(maxnc), q1x(maxnc), q1y(maxnc), qxy(maxnc)
  real(dp) :: xg(maxq), wg(maxq)
  real(dp) :: xn(maxm), yn(maxm)
  real(dp) :: wgl(maxm), wol(maxm)
  real(dp) :: wgls(maxp), wols(maxp)
  real(dp) :: qv(4), alpha(3)
  real(dp) :: vig, vcg, vtg, vio, vco, vto, val

  910 format(1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14)

  x0 = 1.0_dp
  y0 = 0.5_dp
  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  sig2 = 1.0e-2_dp
  nx = 16
  ny = 4
  ms = 4
  np = 20
  nc = nx*ny
  m = nc*ms*ms

  alpha(1) = 0.05_dp
  alpha(2) = 0.25_dp
  alpha(3) = 0.50_dp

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
        pid(m) = ic
      end do
    end do
  end do

  write(*, *) '=============================================='
  write(*, *) 'Supplementary correlated variance, NC=64'
  write(*, *) 'GLS: l within cross total'
  write(*, *) 'OLS: within cross total (following GLS row)'

  do ia = 1, 3
    val = alpha(ia)
    do ic = 1, nc
      qv(1) = q0(ic)
      qv(2) = q1x(ic)
      qv(3) = q1y(ic)
      qv(4) = qxy(ic)
      call local_regression_weights(ms, hx, hy, xc(ic), yc(ic), val, val, sig2, qv, wgls, wols, ier)
      if (ier /= 0) then
        write(*, *) 'Local regression failed. Length, cell, status =', val, ic, ier
        error stop 1
      end if
      do ip = 1, ms*ms
        wgl((ic-1)*ms*ms+ip) = wgls(ip)
        wol((ic-1)*ms*ms+ip) = wols(ip)
      end do
    end do

    vig = 0.0_dp
    vcg = 0.0_dp
    vio = 0.0_dp
    vco = 0.0_dp
    do i = 1, m
      do j = 1, m
        ! Both fits use the same covariance. Consume it here to avoid a dense matrix.
        covariance = sig2*gaussian_correlation(xn(i)-xn(j), yn(i)-yn(j), val, val)
        if (pid(i) == pid(j)) then
          vig = vig+wgl(i)*covariance*wgl(j)
          vio = vio+wol(i)*covariance*wol(j)
        else
          vcg = vcg+wgl(i)*covariance*wgl(j)
          vco = vco+wol(i)*covariance*wol(j)
        end if
      end do
    end do
    vtg = vig+vcg
    vto = vio+vco
    write(*, 910) val, vig, vcg, vtg
    write(*, *) 'OLS:', vio, vco, vto
  end do
  write(*, *) '=============================================='

end program variance_partition
