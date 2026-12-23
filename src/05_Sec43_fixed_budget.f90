! Program 05: fixed-budget variance and bias (Supplementary Material E.1)

program fixed_budget
  use thermal_numerics, only: dp, fit_bilinear_ols, gauss_legendre, gaussian_reference, grid_basis_integrals, grid_centers, &
    ols_weights, noise_sum_squares, pm_seed, sample_gaussian, thermal_kernel
  use, intrinsic :: iso_fortran_env, only: int32
  implicit none (type, external)

  integer(int32) :: seed

  integer, parameter :: maxnc = 300
  integer, parameter :: maxms = 5
  integer, parameter :: maxq = 200
  integer, parameter :: maxm = 1200
  integer, parameter :: nreal = 5000

  integer :: nx, ny, ms, nc, np, m, ic, icase
  integer, parameter :: nxl(3)=[12,15,20], nyl(3)=[4,5,15], msl(3)=[5,4,2]
  real(dp) :: x0, y0, xobs, yobs, zobs, tp, sig2, sigma, w
  real(dp) :: hx, hy
  real(dp) :: xc(maxnc), yc(maxnc)
  real(dp) :: q0(maxnc), q1x(maxnc), q1y(maxnc), qxy(maxnc)
  real(dp) :: profile_samples(maxnc, maxms, maxms), beta(4, maxnc)
  real(dp) :: xg20(maxq), wg20(maxq), xg80(maxq), wg80(maxq)
  real(dp) :: wol(maxm)
  real(dp) :: tht, thh, bias, van, vmc, apred, biases(3), predictions(3)

  910 format(i6, 2x, i4, 2x, 1pd22.14, 2x, 1pd22.14)

  seed = pm_seed
  x0 = 1.0_dp
  y0 = 0.5_dp
  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  sigma = 0.1_dp
  sig2 = sigma*sigma
  w = 0.5_dp
  np = 20

  call gauss_legendre(np, xg20, wg20)
  call gauss_legendre(80, xg80, wg80)
  tht = gaussian_reference(x0, y0, xobs, yobs, zobs, tp, w, xg80, wg80, 80)

  write(*, *) '=============================================='
  write(*, *) 'Supplementary fixed budget M=1200, variance'
  write(*, *) 'NC m analytical simulated'
  do icase = 1, 3
    nx = nxl(icase)
    ny = nyl(icase)
    ms = msl(icase)
    nc = nx*ny
    m = nc*ms*ms
    call grid_centers(nx, ny, x0, y0, xc, yc, hx, hy)
    call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg20, wg20, np, q0, q1x, q1y, qxy)

    call ols_weights(ms, nc, q0, q1x, q1y, qxy, wol)
    van = sig2*sum(wol(:m)**2)
    vmc = sig2*noise_sum_squares(wol(:m), nreal, seed)/(nreal-1)
    write(*, 910) nc, ms, van, vmc
    call sample_gaussian(nx, ny, ms, w, xc, yc, hx, hy, profile_samples)
    call fit_bilinear_ols(nc, ms, profile_samples, beta)
    thh = 0.0_dp
    do ic = 1, nc
      thh = thh+beta(1, ic)*q0(ic)+beta(2, ic)*q1x(ic)+ beta(3, ic)*q1y(ic)+beta(4, ic)*qxy(ic)
    end do
    bias = thh-tht
    apred = -1.0_dp/(24.0_dp*real(ms*ms, dp))* thlapxy(hx, hy, w, xobs, yobs, zobs, tp, xg80, wg80, 80)
    biases(icase) = bias
    predictions(icase) = apred
  end do

  write(*, *) '=============================================='
  write(*, *) 'Supplementary fixed budget M=1200, bias'
  write(*, *) 'NC m signed_bias abs_bias'
  do icase = 1, 3
    nc = nxl(icase)*nyl(icase)
    ms = msl(icase)
    bias = biases(icase)
    apred = predictions(icase)
    write(*, *) 'Bias NC,MS = ', nc, ms
    write(*, *) 'signed bias = ', bias
    write(*, *) 'abs bias    = ', abs(bias)
    write(*, *) 'leading pred= ', apred
  end do
  write(*, *) '=============================================='

contains

  ! Integral of K*(hx^2 f_xx + hy^2 f_yy)
  real(dp) function thlapxy(hx, hy, w, xobs, yobs, zobs, tp, xg, wg, np)
    integer, intent(in) :: np
    integer :: k, l
    real(dp), intent(in) :: hx, hy, w, xobs, yobs, zobs, tp
    real(dp), intent(in) :: xg(np), wg(np)
    real(dp) :: a, b, c, d, xi, eta, wx, wy, wt, s, e, fxx, fyy, akv
    a = -1.0_dp
    b = 1.0_dp
    c = -0.5_dp
    d = 0.5_dp
    s = 0.0_dp
    do k = 1, np
      xi = 0.5_dp*((b+a)+(b-a)*xg(k))
      wx = 0.5_dp*(b-a)*wg(k)
      do l = 1, np
        eta = 0.5_dp*((d+c)+(d-c)*xg(l))
        wy = 0.5_dp*(d-c)*wg(l)
        wt = wx*wy
        e = exp(-(xi*xi+eta*eta)/(w*w))
        fxx = (-2.0_dp/(w*w)+4.0_dp*xi*xi/(w**4))*e
        fyy = (-2.0_dp/(w*w)+4.0_dp*eta*eta/(w**4))*e
        akv = thermal_kernel(xobs, yobs, zobs, tp, xi, eta)
        s = s+wt*akv*(hx*hx*fxx+hy*hy*fyy)
      end do
    end do
    thlapxy = s
  end function thlapxy

end program fixed_budget
