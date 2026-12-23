! Program 15 evaluates the curvature certificate for two grids, the (60,30,4)
! OLS bias and its leading term, and the lower bounds in Eqs. (75) and (81).
! The test uses Omega=[-1,1]x[-0.5,0.5], P=(0.5,0,0.5), tp=10, F=8,
! and the centred Gaussian profile of width 0.5.

program cert
  use thermal_numerics, only: dp, cell_moments, curvature_bounds, gauss_legendre, thermal_kernel
  implicit none (type, external)

  integer, parameter :: maxc = 2000
  integer, parameter :: maxq = 200
  integer :: nx, ny, ms, nc, i
  real(dp) :: x0, y0, xobs, yobs, zobs, tp, omg, f
  real(dp) :: hx, hy, a, tht, thh, bias, lead
  real(dp) :: xc(maxc), yc(maxc), q(maxc, 4)
  real(dp) :: xg(maxq), wg(maxq), xg80(maxq), wg80(maxq)
  real(dp) :: bs1, bp1, bs2, bp2
  real(dp) :: dlb, lhat, dlt, ltru, prod, dd, kd
  real(dp) :: d, f8

  900 format(a20, 2x, 1pd22.14)

  x0 = 1.0_dp
  y0 = 0.5_dp
  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  omg = 0.5_dp
  f = 8.0_dp

  call gauss_legendre(20, xg, wg)
  call gauss_legendre(80, xg80, wg80)

  tht = thtrue(xobs, yobs, zobs, tp, omg, xg80, wg80, 80)

  write(*, *) '=============================================='
  write(*, *) 'Program 15: curvature certificate'
  write(*, *) '=============================================='
  write(*, 900) 'Theta_true', tht

  ! (60,30,4) bias versus leading term
  nx = 60
  ny = 30
  ms = 4
  nc = nx*ny
  call cell_moments(nx, ny, xc, yc, q, hx, hy, 20, xg, wg)
  call olsfit(nx, ny, ms, hx, hy, xc, yc, q, omg, thh)
  bias = thh-tht
  lead = leading(ms, hx, hy, omg, xobs, yobs, zobs, tp, 80, xg80, wg80)
  write(*, 900) 'bias  (60,30,4)', bias
  write(*, 900) 'leading term   ', lead

  ! B_safe and B_proj
  call curvature_bounds(nx, ny, ms, hx, hy, xc, yc, q, xobs, yobs, zobs, tp, f, 20, bs1, bp1)
  write(*, 900) 'B_safe (60,30,4)', bs1
  write(*, 900) 'B_proj (60,30,4)', bp1

  nx = 15
  ny = 5
  ms = 4
  nc = nx*ny
  call cell_moments(nx, ny, xc, yc, q, hx, hy, 20, xg, wg)
  call curvature_bounds(nx, ny, ms, hx, hy, xc, yc, q, xobs, yobs, zobs, tp, f, 20, bs2, bp2)
  write(*, 900) 'B_safe (15,5,4)', bs2
  write(*, 900) 'B_proj (15,5,4)', bp2

  ! Eq. (81): non-identifiability
  d = 1.0_dp/120.0_dp
  a = f*d*d/(4.0_dp*3.14159265358979323846_dp**2)
  dlb = a*zobs/3.14159265358979323846_dp* ((11.0_dp/12.0_dp+d*d/(2.0_dp*3.14159265358979323846_dp**2)) **(-0.5_dp)-1.0_dp/ &
    sqrt(3.14159265358979323846_dp*tp))
  write(*, 900) 'Eq.(81) bound', dlb

  ! Eq. (75): four-site lower bound
  lhat = 0.25_dp
  dlt = 0.30_dp
  ltru = lhat*(1.0_dp-dlt)
  prod = 1.0_dp
  f8 = 1.0_dp/32.0_dp
  do i = 1, 2
    dd = f8
    prod = prod*(1.0_dp-exp(-dd*dd/(2.0_dp*ltru*ltru))) /(1.0_dp-exp(-dd*dd/(2.0_dp*lhat*lhat)))
    f8 = 2.0_dp*f8
  end do
  kd = sqrt(prod)
  write(*, 900) 'Eq.(75) lower bd', kd
  write(*, *) '=============================================='

contains

  ! Exact nodal values -> local OLS coefficients -> Theta-hat
  subroutine olsfit(nx, ny, ms, hx, hy, xc, yc, q, omg, thh)
    integer, intent(in) :: nx, ny, ms
    integer :: i, j, k, ii, jj
    real(dp), intent(in) :: hx, hy, omg
    real(dp), intent(out) :: thh
    real(dp), intent(in) :: xc(nx*ny), yc(nx*ny), q(:, :)
    real(dp) :: d2, d12, z(8), b0, b1, b2, b3, fv, s0, s1, s2, s12
    d2 = real(ms*ms-1, dp)/3.0_dp
    d12 = real(ms*ms-1, dp)**2/(9.0_dp*real(ms*ms, dp))
    do k = 1, ms
      z(k) = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
    end do
    thh = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        k = (j-1)*nx+i
        s0 = 0.0_dp
        s1 = 0.0_dp
        s2 = 0.0_dp
        s12 = 0.0_dp
        do ii = 1, ms
          do jj = 1, ms
            fv = exp(-(((xc(k)+0.5_dp*hx*z(ii))**2 +(yc(k)+0.5_dp*hy*z(jj))**2))/omg**2)
            s0 = s0+fv
            s1 = s1+fv*z(ii)
            s2 = s2+fv*z(jj)
            s12 = s12+fv*z(ii)*z(jj)
          end do
        end do
        b0 = s0/real(ms*ms, dp)
        b1 = s1/d2
        b2 = s2/d2
        b3 = s12/d12
        thh = thh+q(k, 1)*b0+q(k, 2)*b1+q(k, 3)*b2+q(k, 4)*b3
      end do
    end do
  end subroutine olsfit

  ! Leading term of Eq. (41) by 80-point quadrature
  real(dp) function leading(ms, hx, hy, omg, xobs, yobs, zobs, tp, nq, xg, wg)
    integer, intent(in) :: ms, nq
    integer :: i, j
    real(dp), intent(in) :: hx, hy, omg, xobs, yobs, zobs, tp, xg(nq), wg(nq)
    real(dp) :: x0, y0, xi, eta, wx, wy, w, fxx, fyy, fv, akv, s
    x0 = 1.0_dp
    y0 = 0.5_dp
    s = 0.0_dp
    do i = 1, nq
      xi = x0*xg(i)
      wx = x0*wg(i)
      do j = 1, nq
        eta = y0*xg(j)
        wy = y0*wg(j)
        w = wx*wy
        fv = exp(-(xi*xi+eta*eta)/omg**2)
        fxx = (4.0_dp*xi*xi/omg**4-2.0_dp/omg**2)*fv
        fyy = (4.0_dp*eta*eta/omg**4-2.0_dp/omg**2)*fv
        akv = thermal_kernel(xobs, yobs, zobs, tp, xi, eta)
        s = s+w*akv*(hx*hx*fxx+hy*hy*fyy)
      end do
    end do
    leading = -s/(24.0_dp*real(ms*ms, dp))
  end function leading

  ! Integral of K*f over Omega (Gaussian profile)
  real(dp) function thtrue(xobs, yobs, zobs, tp, omg, xg, wg, nq)
    integer, intent(in) :: nq
    integer :: i, j
    real(dp), intent(in) :: xobs, yobs, zobs, tp, omg, xg(nq), wg(nq)
    real(dp) :: x0, y0, xi, eta, w, fv, akv, s
    x0 = 1.0_dp
    y0 = 0.5_dp
    s = 0.0_dp
    do i = 1, nq
      xi = x0*xg(i)
      do j = 1, nq
        eta = y0*xg(j)
        w = x0*y0*wg(i)*wg(j)
        fv = exp(-(xi*xi+eta*eta)/omg**2)
        akv = thermal_kernel(xobs, yobs, zobs, tp, xi, eta)
        s = s+w*akv*fv
      end do
    end do
    thtrue = s
  end function thtrue

end program cert
