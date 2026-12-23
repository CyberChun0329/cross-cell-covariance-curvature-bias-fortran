! Program 04: analytical vs MC variance (paper Sec. 4.3)

program noise_scaling
  use thermal_numerics, only: dp, gauss_legendre, grid_basis_integrals, ols_weights, noise_sum_squares, pm_seed
  use, intrinsic :: iso_fortran_env, only: int32
  implicit none (type, external)

  integer(int32) :: seed

  integer, parameter :: maxnc = 64
  integer, parameter :: maxq = 200
  integer, parameter :: maxm = 1024
  integer, parameter :: nreal = 5000

  integer :: nx, ny, ms, nc, np, m, ia
  real(dp) :: x0, y0, xobs, yobs, zobs, tp, sig2, sigma
  real(dp) :: q0(maxnc), q1x(maxnc), q1y(maxnc), qxy(maxnc)
  real(dp) :: xg(maxq), wg(maxq)
  real(dp) :: wol(maxm), s0, van, vmc
  real(dp) :: sigl(3), vans(3), vmcs(3), rats(3), ratas(3)

  920 format(1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14)

  seed = pm_seed
  x0 = 1.0_dp
  y0 = 0.5_dp
  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  nx = 16
  ny = 4
  ms = 4
  np = 20
  nc = nx*ny
  m = nc*ms*ms

  call gauss_legendre(np, xg, wg)
  call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, q0, q1x, q1y, qxy)

  call ols_weights(ms, nc, q0, q1x, q1y, qxy, wol)
  s0 = sum(wol(:m)**2)

  sigl(1) = 0.05_dp
  sigl(2) = 0.10_dp
  sigl(3) = 0.20_dp

  write(*, *) '=============================================='
  write(*, *) 'Supplementary analytical and MC variance'
  write(*, *) '=============================================='
  write(*, *) 'sigma sim ana simratio anaratio'

  do ia = 1, 3
    sigma = sigl(ia)
    sig2 = sigma*sigma
    van = sig2*s0

    vmc = noise_sum_squares(wol(:m), nreal, seed, noise_sd=sigma)/(nreal-1)
    vans(ia) = van
    vmcs(ia) = vmc
  end do
  do ia = 1, 3
    rats(ia) = vmcs(ia)/vmcs(1)
    ratas(ia) = vans(ia)/vans(1)
    write(*, 920) sigl(ia), vmcs(ia), vans(ia), rats(ia), ratas(ia)
  end do
  write(*, *) '=============================================='
end program noise_scaling
