! Program 07: variance plateau, M=4608 (paper Fig. 3, Sec. 4.5)

program variance_plateau
  use thermal_numerics, only: dp, gauss_legendre, covariance_form, ols_weights, grid_basis_integrals, grid_centers
  implicit none (type, external)

  integer, parameter :: maxnc = 1024
  integer, parameter :: maxq = 200
  integer, parameter :: maxm = 8192

  integer :: nx, ny, ms, nc, np, icase, il
  real(dp) :: x0, y0, xobs, yobs, zobs, tp, sig2, sigma
  real(dp) :: hx, hy, lx, ly
  real(dp) :: xc(maxnc), yc(maxnc)
  real(dp) :: q0(maxnc), q1x(maxnc), q1y(maxnc), qxy(maxnc)
  real(dp) :: xg(maxq), wg(maxq)
  real(dp) :: wt(maxm), xn(maxm), yn(maxm)
  real(dp) :: hlist(4), llist(2)
  real(dp) :: unc, corr
  integer :: nxl(3), nyl(3), msl(3)

  900 format(a24, 1pd26.17)
  910 format(1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14)
  x0 = 1.0_dp
  y0 = 0.5_dp
  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  sigma = 0.1_dp
  sig2 = sigma*sigma
  np = 20
  hlist(1) = 0.50_dp
  hlist(2) = 0.25_dp
  hlist(3) = 0.125_dp
  hlist(4) = 0.0625_dp
  llist(1) = 0.25_dp
  llist(2) = 1.00_dp

  call gauss_legendre(np, xg, wg)

  ! Figure 3
  write(*, *) '=============================================='
  write(*, *) 'Figure 3: variance vs h at fixed l'
  write(*, *) 'l h uncorrelated correlated'
  do il = 1, 2
    lx = llist(il)
    ly = llist(il)
    do icase = 1, 4
      hx = hlist(icase)
      nx = nint(2.0_dp/hx)
      ny = nint(1.0_dp/hx)
      nc = nx*ny
      ms = 4
      call grid_centers(nx, ny, x0, y0, xc, yc, hx, hy)
      call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, q0, q1x, q1y, qxy)
      call variances()
      write(*, 910) lx, hx, unc, corr
    end do
  end do

  ! Fixed budget, Appendix E.1
  nxl(1) = 24
  nxl(2) = 16
  nxl(3) = 12
  nyl(1) = 12
  nyl(2) = 8
  nyl(3) = 6
  msl(1) = 4
  msl(2) = 6
  msl(3) = 8
  lx = 0.25_dp
  ly = 0.25_dp
  write(*, *) '=============================================='
  write(*, *) 'Supplementary: M=4608, l=0.25'
  write(*, *) 'NX NY MS uncorrelated correlated'
  do icase = 1, 3
    nx = nxl(icase)
    ny = nyl(icase)
    ms = msl(icase)
    nc = nx*ny
    call grid_centers(nx, ny, x0, y0, xc, yc, hx, hy)
    call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, q0, q1x, q1y, qxy)
    call variances()
    write(*, *) 'NX,NY,MS = ', nx, ny, ms
    write(*, 900) 'uncorrelated = ', unc
    write(*, 900) 'correlated   = ', corr
  end do

  write(*, *) '=============================================='

contains

  subroutine variances()
    integer :: cell, k, l, p
    real(dp) :: z(ms)

    call ols_weights(ms, nc, q0, q1x, q1y, qxy, wt)
    z = [(-1.0_dp + real(2*k-1,dp)/ms, k=1,ms)]
    p = 0
    do cell = 1, nc
      do k = 1, ms
        do l = 1, ms
          p = p+1
          xn(p) = xc(cell)+0.5_dp*hx*z(k)
          yn(p) = yc(cell)+0.5_dp*hy*z(l)
        end do
      end do
    end do
    unc = sig2*sum(wt(:p)**2)
    corr = covariance_form(wt, xn, yn, p, lx, ly, sig2)
  end subroutine variances

end program variance_plateau
