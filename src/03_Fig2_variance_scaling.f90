! Program 03: variance scaling (paper Fig. 2, Sec. 4.3)
! Pure OLS weights; no covariance inversion.

program variance_scaling
  use thermal_numerics, only: dp, gauss_legendre, grid_basis_integrals, ols_weights, noise_sum_squares, pm_seed
  use, intrinsic :: iso_fortran_env, only: int32
  implicit none (type, external)

  integer(int32) :: seed

  integer, parameter :: maxnc = 2048
  integer, parameter :: maxq = 200
  integer, parameter :: maxm = 32768
  integer, parameter :: nreal3 = 5000
  integer, parameter :: nreal4 = 2000

  integer :: nx, ny, ms, nc, np, m, i, icase
  real(dp) :: x0, y0, xobs, yobs, zobs, tp, sig2, sigma
  real(dp) :: hx
  real(dp) :: q0(maxnc), q1x(maxnc), q1y(maxnc), qxy(maxnc)
  real(dp) :: xg(maxq), wg(maxq)
  real(dp) :: wol(maxm)
  real(dp) :: van, vmc
  real(dp) :: ncl(4), vanl(4), msl(5), vanm(5), slope
  real(dp) :: vmcl(4), sx, sy, sxx, sxy, ty, txy
  real(dp) :: sa, sm, xi
  910 format(1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14)

  seed = pm_seed
  x0 = 1.0_dp
  y0 = 0.5_dp
  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  sigma = 0.1_dp
  sig2 = sigma*sigma
  np = 20

  call gauss_legendre(np, xg, wg)

  ! Figure 2
  ncl = [32, 128, 512, 2048]
  ms = 4

  write(*, *) '=============================================='
  write(*, *) 'Figure 2: Park-Miller seed 20261212'
  write(*, *) 'Variance vs NC, m=4'
  write(*, *) 'NC h analytical simulated'
  do icase = 1, 4
    nc = int(ncl(icase))
    nx = 8*2**(icase-1)
    ny = nc/nx
    hx = 2*x0/nx
    call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, q0, q1x, q1y, qxy)
    m = nc*ms*ms
    call ols_weights(ms, nc, q0, q1x, q1y, qxy, wol)
    van = sig2*sum(wol(:m)**2)
    vmc = sig2*noise_sum_squares(wol(:m), nreal3, seed)/(nreal3-1)
    vanl(icase) = van
    vmcl(icase) = vmc
    write(*, 910) real(nc, dp), hx, van, vmc
    write(*, *) '  ratio simulated/analytic =', vmc/van
  end do
  sx = 0.0_dp
  sy = 0.0_dp
  sxx = 0.0_dp
  sxy = 0.0_dp
  ty = 0.0_dp
  txy = 0.0_dp
  do i = 1, 4
    xi = log(ncl(i))
    sx = sx+xi
    sy = sy+log(vanl(i))
    sxx = sxx+xi*xi
    sxy = sxy+xi*log(vanl(i))
    ty = ty+log(vmcl(i))
    txy = txy+xi*log(vmcl(i))
  end do
  sa = (4.0_dp*sxy-sx*sy)/(4.0_dp*sxx-sx*sx)
  sm = (4.0_dp*txy-sx*ty)/(4.0_dp*sxx-sx*sx)
  write(*, *) 'Figure 2 analytic LSQ slope = ', sa
  write(*, *) 'Figure 2 simulated LSQ slope = ', sm

  ! Refinement at fixed cell count
  msl = [2, 3, 4, 6, 8]
  nx = 16
  ny = 4
  nc = nx*ny
  call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, q0, q1x, q1y, qxy)

  write(*, *) '=============================================='
  write(*, *) 'Supplementary: variance vs m, NC=64'
  write(*, *) 'm analytical simulated'
  do icase = 1, 5
    ms = int(msl(icase))
    m = nc*ms*ms
    call ols_weights(ms, nc, q0, q1x, q1y, qxy, wol)
    van = sig2*sum(wol(:m)**2)
    vmc = sig2*noise_sum_squares(wol(:m), nreal4, seed)/(nreal4-1)
    vanm(icase) = van
    write(*, 910) msl(icase), van, vmc
  end do
  slope = log(vanm(5)/vanm(1))/log(msl(5)/msl(1))
  write(*, *) 'Supplementary analytic slope = ', slope
  write(*, *) '=============================================='
end program variance_scaling
