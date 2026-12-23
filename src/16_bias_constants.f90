! Program 16: constants of Theorems 3.6 and 3.7
! (Secs. 3.5.3 and 3.5.4, Appendices B.7 and B.8)
! Block A  Theorem 3.6, f = 4(x^2+y^2), Nx=8,16,32,64, Ny=Nx/2, m=4
! A1 Theta[f] by 100-point Gauss-Legendre on the rectangle
! A2 OLS bias from the cell moments and the bilinear fit
! A3 ratio bias/(D_s/32), D_s = F J (s_x^2+s_y^2)
! A4 the estimator Q of Eq. (84), same ratio
! Block B  same biases on (60,30,4) and numerical evaluations of
! the Appendix B.7 endpoints
! Block C  finite-grid unregularized GLS with separable covariance
! C1 Gaussian profile, l = 0.25
! C2 f = x^2 y^2, (l_x,l_y) = (0.25,0.125)
! This program uses double precision. The make run target generates
! bounds.txt from cert/enclosures.f90 and gls_precision.txt from
! verification/gls_precision.f90 for the outward enclosures and bias limits.

program bias_constants
  use thermal_numerics, only: dp, cell_moments, curvature_bounds, gauss_legendre, thermal_kernel
  implicit none (type, external)

  integer, parameter :: maxc = 2100
  integer, parameter :: mxn = 260
  integer, parameter :: myn = 132
  integer :: nx, ny, ms, i, k, ifail
  real(dp) :: xc(maxc), yc(maxc), q(maxc, 4)
  real(dp) :: xg(200), wg(200)
  real(dp) :: yj(mxn, myn)
  real(dp) :: xn(mxn), yn(myn)
  real(dp) :: hx, hy, bs, bp, tht, thh, dsf, bias, sumsq
  real(dp) :: w0x(8), w1x(8), w0y(8), w1y(8), z(8)
  real(dp) :: olsr(4), qr(4), c1(4), c2(4)
  real(dp) :: lo, hi, rlow, bqu, bqx, kernel_mass, gaussian_truth, polynomial_truth

  900 format(a20, 2x, 1pd22.14)
  910 format(4x, i3, 2x, 1pd13.6, 2x, 0pf8.4, 2x, 1pd13.6, 2x, 0pf8.4)
  920 format(4x, i3, 2x, 1pd13.6)

  ifail = 0
  write(*, *) '=============================================='
  write(*, *) 'Program 16: double-precision numerical checks'
  write(*, *) '=============================================='
  call gauss_legendre(20, xg, wg)

  ! Check the projection bound at (15,5,4).
  write(*, *) '--- Projection bound at (15,5,4), reference 1.9724e-4 ---'
  nx = 15
  ny = 5
  ms = 4
  call cell_moments(nx, ny, xc, yc, q, hx, hy, 20, xg, wg)
  call curvature_bounds(nx, ny, ms, hx, hy, xc, yc, q, 0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, 8.0_dp, 20, bs, bp)
  write(*, 900) 'B_safe  (15,5,4)', bs
  write(*, 900) 'B_proj  (15,5,4)', bp
  write(*, 900) 'rel.dev  B_proj', (bp-1.97244242990706e-4_dp)/ 1.97244242990706e-4_dp
  if (abs(bp-1.97244242990706e-4_dp) < 1.0e-16_dp) then
    write(*, *) ' Projection bound check : PASS'
  else
    write(*, *) ' Projection bound check : FAIL'
    error stop 'Program 16 failed its reference projection check.'
  end if

  kernel_mass = theta(4, 0.5_dp)
  tht = theta(1, 0.5_dp)
  gaussian_truth = theta(2, 0.5_dp)
  polynomial_truth = theta(3, 0.5_dp)
  write(*, 900) 'J = int int K', kernel_mass

  ! block A: Theorem 3.6
  write(*, *) '--- block A: f = 4(x^2+y^2), Ny = Nx/2, m = 4 ---'
  write(*, *) '   Nx    bias_OLS        OLS/(Ds/32)     bias_Q', '          Q/(Ds/32)'
  do i = 1, 4
    nx = 8*(2**(i-1))
    ny = nx/2
    ms = 4
    call cell_moments(nx, ny, xc, yc, q, hx, hy, 20, xg, wg)
    call olswt(ms, z, w0x, w1x, sumsq)
    do k = 1, ms
      w0y(k) = w0x(k)
      w1y(k) = w1x(k)
    end do
    call estt(nx, ny, ms, 1, 0.5_dp, hx, hy, xc, yc, q, w0x, w1x, w0y, w1y, thh)
    bias = thh-tht
    dsf = 8.0_dp*kernel_mass*((hx/real(ms, dp))**2 +(hy/real(ms, dp))**2)
    olsr(i) = bias/(dsf/32.0_dp)
    call qest(nx, ny, ms, 1, 0.5_dp, hx, hy, xn, yn, yj, thh)
    qr(i) = (thh-tht)/(dsf/32.0_dp)
    write(*, 910) nx, bias, abs(olsr(i)), thh-tht, abs(qr(i))

    ! The two GLS examples in block C have the same cell moments as block A.
    call glswt(ms, 0.25_dp, hx, w0x, w1x)
    call glswt(ms, 0.25_dp, hy, w0y, w1y)
    call estt(nx, ny, ms, 2, 0.5_dp, hx, hy, xc, yc, q, w0x, w1x, w0y, w1y, thh)
    c1(i) = thh-gaussian_truth
    call glswt(ms, 0.125_dp, hy, w0y, w1y)
    call estt(nx, ny, ms, 3, 0.5_dp, hx, hy, xc, yc, q, w0x, w1x, w0y, w1y, thh)
    c2(i) = 1.0e4_dp*(thh-polynomial_truth)
  end do
  write(*, *) ' finite-grid OLS: 1.289 -> 1.333 (increasing)'
  write(*, *) ' finite-grid Q:   0.406 -> 0.343 (decreasing)'
  if (abs(abs(olsr(1))-1.289_dp) < 5.0e-4_dp .and. abs(abs(olsr(4))-1.333_dp) < 5.0e-4_dp) then
    write(*, *) ' A3 OLS endpoints : PASS'
  else
    write(*, *) ' A3 OLS endpoints : FAIL'
    ifail = ifail+1
  end if
  if (abs(olsr(2)) >= abs(olsr(1)) .and. abs(olsr(3)) >= abs(olsr(2)) .and. abs(olsr(4)) >= abs(olsr(3))) then
    write(*, *) ' A3 OLS monotone  : PASS'
  else
    write(*, *) ' A3 OLS monotone  : FAIL'
    ifail = ifail+1
  end if
  if (abs(abs(qr(1))-0.406_dp) < 5.0e-4_dp .and. abs(abs(qr(4))-0.343_dp) < 5.0e-4_dp) then
    write(*, *) ' A4 Q endpoints   : PASS'
  else
    write(*, *) ' A4 Q endpoints   : FAIL'
    ifail = ifail+1
  end if
  if (abs(qr(2)) <= abs(qr(1)) .and. abs(qr(3)) <= abs(qr(2)) .and. abs(qr(4)) <= abs(qr(3))) then
    write(*, *) ' A4 Q monotone    : PASS'
  else
    write(*, *) ' A4 Q monotone    : FAIL'
    ifail = ifail+1
  end if

  ! block B: the (60,30,4) grid
  write(*, *) '--- block B: (60,30,4), the 28800-site grid ---'
  nx = 60
  ny = 30
  ms = 4
  call cell_moments(nx, ny, xc, yc, q, hx, hy, 20, xg, wg)
  call olswt(ms, z, w0x, w1x, sumsq)
  do k = 1, ms
    w0y(k) = w0x(k)
    w1y(k) = w1x(k)
  end do
  call estt(nx, ny, ms, 1, 0.5_dp, hx, hy, xc, yc, q, w0x, w1x, w0y, w1y, thh)
  bias = thh-tht
  call qest(nx, ny, ms, 1, 0.5_dp, hx, hy, xn, yn, yj, thh)
  bqx = thh-tht
  write(*, 900) '1e6 |bias_OLS|', 1.0e6_dp*abs(bias)
  write(*, 900) '1e6 |bias_Q|', 1.0e6_dp*abs(bqx)
  write(*, 900) '1e6 bias_OLS signed', 1.0e6_dp*bias
  write(*, *) ' B.7 endpoint estimates in units of 1e-6'
  write(*, *) ' See bounds.txt from make run for outward enclosures.'
  call encl(nx, ny, ms, lo, hi)
  call qbnd(nx, ny, ms, yj, xn, yn, rlow, bqu)
  write(*, 900) 'OLS witness lower', 1.0e6_dp*lo
  write(*, 900) 'OLS witness upper', 1.0e6_dp*hi
  write(*, 900) '(B.13) R_* lower', 1.0e6_dp*rlow
  write(*, 900) '(B.12) B_Q upper', 1.0e6_dp*bqu
  ! Compare with the reported endpoints at their displayed precision.
  if (abs(1.0e6_dp*lo-3.7439_dp) < 5.0e-5_dp .and. abs(1.0e6_dp*hi-4.5472_dp) < 5.0e-5_dp) then
    write(*, *) ' B.7 OLS endpoint estimates : PASS'
  else
    write(*, *) ' B.7 OLS endpoint estimates : FAIL'
    ifail = ifail+1
  end if
  if (abs(1.0e6_dp*rlow-3.095045_dp) < 5.0e-6_dp .and. abs(1.0e6_dp*bqu-3.302845_dp) < 5.0e-6_dp) then
    write(*, *) ' B.12/B.13 endpoint estimates : PASS'
  else
    write(*, *) ' B.12/B.13 endpoint estimates : FAIL'
    ifail = ifail+1
  end if
  if (abs(bias) >= lo .and. abs(bias) <= hi) then
    write(*, *) ' OLS bias estimate between endpoints : PASS'
  else
    write(*, *) ' OLS bias estimate between endpoints : FAIL'
    ifail = ifail+1
  end if
  if (abs(bqx) <= bqu) then
    write(*, *) ' Q bias estimate within B_Q estimate : PASS'
  else
    write(*, *) ' Q bias estimate within B_Q estimate : FAIL'
    ifail = ifail+1
  end if

  ! block C: Theorem 3.7
  write(*, *) '--- block C1: GLS, Gaussian omega=0.5, l=0.25 ---'
  write(*, *) '   Nx      bias'
  do i = 1, 4
    nx = 8*(2**(i-1))
    write(*, 920) nx, c1(i)
  end do
  write(*, *) ' finite grids: -0.003127 -0.003192', ' -0.003208 -0.003212'
  if (abs(c1(1)+0.003127_dp) < 5.0e-7_dp .and. abs(c1(2)+0.003192_dp) < 5.0e-7_dp .and. &
    abs(c1(3)+0.003208_dp) < 5.0e-7_dp .and. abs(c1(4)+0.003212_dp) < 5.0e-7_dp) then
    write(*, *) ' C1 finite grids : PASS'
  else
    write(*, *) ' C1 finite grids : FAIL'
    ifail = ifail+1
  end if

  write(*, *) '--- block C2: GLS, f = x^2 y^2, l = (0.25,0.125) ---'
  write(*, *) '   Nx    1e4*bias'
  do i = 1, 4
    nx = 8*(2**(i-1))
    write(*, 920) nx, c2(i)
  end do
  write(*, *) ' finite grids: 5.650 6.000 6.099 6.124'
  if (abs(c2(1)-5.650_dp) < 5.0e-4_dp .and. abs(c2(2)-6.000_dp) < 5.0e-4_dp .and. abs(c2(3)-6.099_dp) < 5.0e-4_dp .and. &
    abs(c2(4)-6.124_dp) < 5.0e-4_dp) then
    write(*, *) ' C2 all four : PASS'
  else
    write(*, *) ' C2 all four : FAIL'
    ifail = ifail+1
  end if

  write(*, *) ' See gls_precision.txt from make run for the analytic limits.'

  write(*, *) '=============================================='
  if (ifail == 0) then
    write(*, *) 'ALL NUMERICAL CHECKS : PASS'
  else
    write(*, *) 'ALL NUMERICAL CHECKS : FAIL', ifail
    error stop 1
  end if
  write(*, *) '=============================================='

contains

  ! The OLS weights of the bilinear local fit
  subroutine olswt(ms, z, w0, w1, sumsq)
    integer, intent(in) :: ms
    integer :: k
    real(dp), intent(out) :: z(ms), w0(ms), w1(ms), sumsq
    sumsq = 0.0_dp
    do k = 1, ms
      z(k) = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
      sumsq = sumsq+z(k)*z(k)
    end do
    do k = 1, ms
      w0(k) = 1.0_dp/real(ms, dp)
      w1(k) = z(k)/sumsq
    end do
  end subroutine olswt

  ! The profiles of Theorem 3.6 and 3.7
  ! KEY=1  f = 4(x^2+y^2)          KEY=2  f = exp(-(x^2+y^2)/omg^2)
  ! KEY=3  f = x^2 y^2             KEY=4  f = 1
  real(dp) function prof(key, omg, x, y)
    integer, intent(in) :: key
    real(dp), intent(in) :: omg, x, y
    if (key == 1) then
      prof = 4.0_dp*(x*x+y*y)
    else if (key == 2) then
      prof = exp(-(x*x+y*y)/omg**2)
    else if (key == 3) then
      prof = x*x*y*y
    else
      prof = 1.0_dp
    end if
  end function prof

  ! Integral of K*f over the rectangle, 100 points per axis
  real(dp) function theta(key, omg)
    integer, parameter :: nq = 100
    integer, intent(in) :: key
    integer :: i, j
    real(dp), intent(in) :: omg
    real(dp) :: xg(nq), wg(nq), xi, eta, w, s
    call gauss_legendre(nq, xg, wg)
    s = 0.0_dp
    do i = 1, nq
      xi = xg(i)
      do j = 1, nq
        eta = 0.5_dp*xg(j)
        w = 0.5_dp*wg(i)*wg(j)
        s = s+w*thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xi, eta) *prof(key, omg, xi, eta)
      end do
    end do
    theta = s
  end function theta

  ! Theta-hat for a bilinear local fit with 1-D weight vectors
  subroutine estt(nx, ny, ms, key, omg, hx, hy, xc, yc, q, w0x, w1x, w0y, w1y, thh)
    integer, parameter :: maxc = 2100
    integer, intent(in) :: nx, ny, ms, key
    integer :: i, j, k, ii, jj
    real(dp), intent(in) :: omg, hx, hy
    real(dp), intent(out) :: thh
    real(dp), intent(in) :: xc(maxc), yc(maxc), q(:, :)
    real(dp), intent(in) :: w0x(ms), w1x(ms), w0y(ms), w1y(ms)
    real(dp) :: z(40), fv, c00, c10, c01, c11
    do k = 1, ms
      z(k) = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
    end do
    thh = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        k = (j-1)*nx+i
        c00 = 0.0_dp
        c10 = 0.0_dp
        c01 = 0.0_dp
        c11 = 0.0_dp
        do ii = 1, ms
          do jj = 1, ms
            fv = prof(key, omg, xc(k)+0.5_dp*hx*z(ii), yc(k)+0.5_dp*hy*z(jj))
            c00 = c00+w0x(ii)*fv*w0y(jj)
            c10 = c10+w1x(ii)*fv*w0y(jj)
            c01 = c01+w0x(ii)*fv*w1y(jj)
            c11 = c11+w1x(ii)*fv*w1y(jj)
          end do
        end do
        thh = thh+q(k, 1)*c00+q(k, 2)*c10+q(k, 3)*c01 +q(k, 4)*c11
      end do
    end do
  end subroutine estt

  ! The estimator Q of Eq. (84)
  subroutine qest(nx, ny, ms, key, omg, hx, hy, xn, yn, yj, thh)
    integer, parameter :: mxn = 260
    integer, parameter :: myn = 132
    integer, intent(in) :: nx, ny, ms, key
    integer :: i, j, k, l, nx4, ny4
    real(dp), intent(in) :: omg, hx, hy
    real(dp), intent(out) :: thh
    real(dp), intent(out) :: xn(mxn), yn(myn), yj(mxn, myn)
    real(dp) :: sx, sy, a, xg(4), wg(4), xx, yy, w, wk, akv, akj
    real(dp) :: dpx, dmx, dpy, dmy, gx, gy, rj, mxj, myj
    call gauss_legendre(4, xg, wg)
    sx = hx/real(ms, dp)
    sy = hy/real(ms, dp)
    nx4 = nx*ms
    ny4 = ny*ms
    a = sx*sy
    do i = 1, nx4
      xn(i) = -1.0_dp+(real(i, dp)-0.5_dp)*sx
    end do
    do j = 1, ny4
      yn(j) = -0.5_dp+(real(j, dp)-0.5_dp)*sy
    end do
    do j = 1, ny4
      do i = 1, nx4
        yj(i, j) = prof(key, omg, xn(i), yn(j))
      end do
    end do
    thh = 0.0_dp
    do j = 1, ny4
      do i = 1, nx4
        rj = 0.0_dp
        mxj = 0.0_dp
        myj = 0.0_dp
        do k = 1, 4
          xx = xn(i)+0.5_dp*sx*xg(k)
          wk = 0.5_dp*sx*wg(k)
          do l = 1, 4
            yy = yn(j)+0.5_dp*sy*xg(l)
            w = wk*0.5_dp*sy*wg(l)
            akv = thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xx, yy)
            rj = rj+w*akv
            mxj = mxj+w*(xx-xn(i))*akv
            myj = myj+w*(yy-yn(j))*akv
          end do
        end do
        akj = thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xn(i), yn(j))
        ! At a boundary both slopes use the available adjacent interval.
        dpx = (yj(min(i+1, nx4), j) - yj(min(i, nx4-1), j))/sx
        dmx = (yj(max(i, 2), j) - yj(max(i-1, 1), j))/sx
        dpy = (yj(i, min(j+1, ny4)) - yj(i, min(j, ny4-1)))/sy
        dmy = (yj(i, max(j, 2)) - yj(i, max(j-1, 1)))/sy
        gx = 0.5_dp*(dpx+dmx)
        gy = 0.5_dp*(dpy+dmy)
        thh = thh+rj*yj(i, j)+mxj*gx+myj*gy +(a*akj/32.0_dp)*(sx*(dpx-dmx)+sy*(dpy-dmy))
      end do
    end do
  end subroutine qest

  ! One-dimensional unregularized GLS weights (intercept, slope)
  subroutine glswt(ms, l, h, w0, w1)
    integer, intent(in) :: ms
    integer :: i, j
    real(dp), intent(in) :: l, h
    real(dp), intent(out) :: w0(ms), w1(ms)
    real(dp) :: z(8), t(8), a(8, 8), b(8), c(8)
    real(dp) :: g11, g12, g22, det
    do i = 1, ms
      z(i) = -1.0_dp+(2.0_dp*real(i, dp)-1.0_dp)/real(ms, dp)
      t(i) = 0.5_dp*h*z(i)
    end do
    do i = 1, ms
      do j = 1, ms
        a(i, j) = exp(-(t(i)-t(j))**2/(2.0_dp*l*l))
      end do
    end do
    call minv(a, ms, 8)
    g11 = 0.0_dp
    g12 = 0.0_dp
    g22 = 0.0_dp
    do i = 1, ms
      b(i) = 0.0_dp
      c(i) = 0.0_dp
      do j = 1, ms
        b(i) = b(i)+a(i, j)
        c(i) = c(i)+a(i, j)*z(j)
      end do
      g11 = g11+b(i)
      g12 = g12+c(i)
      g22 = g22+c(i)*z(i)
    end do
    det = g11*g22-g12*g12
    do i = 1, ms
      w0(i) = (b(i)*g22-c(i)*g12)/det
      w1(i) = (c(i)*g11-b(i)*g12)/det
    end do
  end subroutine glswt

  ! In-place inverse of a symmetric positive definite matrix
  subroutine minv(a, n, nd)
    integer, intent(in) :: n, nd
    integer :: i, j, k, ip
    real(dp), intent(inout) :: a(nd, nd)
    real(dp) :: w(16, 16), t, piv
    do i = 1, n
      do j = 1, n
        w(i, j) = a(i, j)
        w(i, j+n) = 0.0_dp
      end do
      w(i, i+n) = 1.0_dp
    end do
    do k = 1, n
      ip = k
      do i = k+1, n
        if (abs(w(i, k)) > abs(w(ip, k))) ip = i
      end do
      if (ip /= k) then
        do j = 1, 2*n
          t = w(k, j)
          w(k, j) = w(ip, j)
          w(ip, j) = t
        end do
      end if
      piv = w(k, k)
      do j = 1, 2*n
        w(k, j) = w(k, j)/piv
      end do
      do i = 1, n
        if (i /= k) then
          t = w(i, k)
          if (t /= 0.0_dp) then
            do j = 1, 2*n
              w(i, j) = w(i, j)-t*w(k, j)
            end do
          end if
        end if
      end do
    end do
    do i = 1, n
      do j = 1, n
        a(i, j) = w(i, j+n)
      end do
    end do
  end subroutine minv

  ! Endpoint estimates for the OLS witness, Appendix B.7
  subroutine encl(nx, ny, ms, lo, hi)
    integer, intent(in) :: nx, ny, ms
    integer :: i, j, ii, jj, kk, ll, nx4, ny4
    real(dp), intent(out) :: lo, hi
    real(dp) :: s, sx, sy, a, u0, v0, pbar, pmax, um, up, vm, vp
    real(dp) :: xc, yc, kk0, krho, rho, sum1, sum2
    sx = 2.0_dp/real(nx*ms, dp)
    sy = 1.0_dp/real(ny*ms, dp)
    a = sx*sy
    s = sx
    nx4 = nx*ms
    ny4 = ny*ms
    sum1 = 0.0_dp
    sum2 = 0.0_dp
    do j = 1, ny4
      yc = -0.5_dp+(real(j, dp)-0.5_dp)*sy
      ll = mod(j-1, ms)+1
      v0 = 2.0_dp*(-1.0_dp+(2.0_dp*real(ll, dp)-1.0_dp)/ real(ms, dp))
      do i = 1, nx4
        xc = -1.0_dp+(real(i, dp)-0.5_dp)*sx
        kk = mod(i-1, ms)+1
        u0 = 2.0_dp*(-1.0_dp+(2.0_dp*real(kk, dp)-1.0_dp)/ real(ms, dp))
        pbar = u0*u0+v0*v0+1.0_dp/6.0_dp-2.5_dp
        um = abs(u0)-0.5_dp
        up = abs(u0)+0.5_dp
        vm = abs(v0)-0.5_dp
        vp = abs(v0)+0.5_dp
        pmax = max(abs(up*up+vp*vp-2.5_dp), abs(um*um+vm*vm-2.5_dp))
        kk0 = thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xc, yc)
        rho = 0.0_dp
        do jj = 1, 2
          do ii = 1, 2
            krho = thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xc+(real(ii, dp)-1.5_dp)*sx, yc+(real(jj, dp)-1.5_dp)*sy)
            rho = max(rho, abs(krho-kk0))
          end do
        end do
        sum1 = sum1+kk0*pbar
        sum2 = sum2+rho*pmax
      end do
    end do
    lo = 4.0_dp*s*s*a*(sum1-sum2)
    hi = 4.0_dp*s*s*a*(sum1+sum2)
  end subroutine encl

  ! Endpoint estimates of Eqs. (B.12)-(B.13)
  subroutine qbnd(nx, ny, ms, kk, xn, yn, rlow, bqu)
    integer, parameter :: mxn = 260
    integer, parameter :: myn = 132
    integer, intent(in) :: nx, ny, ms
    integer :: i, j, nx4, ny4
    real(dp), intent(out) :: kk(mxn, myn), xn(mxn), yn(myn)
    real(dp), intent(out) :: rlow, bqu
    real(dp) :: sx, sy, a, f, s2, ls, sumk, sumr, sumin
    real(dp) :: rho, kk0, tx, ty, k1, k2, k3, k4, kmin
    f = 8.0_dp
    sx = 2.0_dp/real(nx*ms, dp)
    sy = 1.0_dp/real(ny*ms, dp)
    a = sx*sy
    s2 = sx*sx+sy*sy
    ls = sx+sy
    nx4 = nx*ms
    ny4 = ny*ms
    do i = 1, nx4
      xn(i) = -1.0_dp+(real(i, dp)-0.5_dp)*sx
    end do
    do j = 1, ny4
      yn(j) = -0.5_dp+(real(j, dp)-0.5_dp)*sy
    end do
    sumk = 0.0_dp
    sumr = 0.0_dp
    sumin = 0.0_dp
    do j = 1, ny4
      do i = 1, nx4
        kk0 = thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xn(i), yn(j))
        kk(i, j) = kk0
        k1 = thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xn(i)-0.5_dp*sx, yn(j)-0.5_dp*sy)
        k2 = thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xn(i)+0.5_dp*sx, yn(j)-0.5_dp*sy)
        k3 = thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xn(i)-0.5_dp*sx, yn(j)+0.5_dp*sy)
        k4 = thermal_kernel(0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, xn(i)+0.5_dp*sx, yn(j)+0.5_dp*sy)
        rho = max(abs(k1-kk0), abs(k2-kk0))
        rho = max(rho, abs(k3-kk0))
        rho = max(rho, abs(k4-kk0))
        kmin = min(k1, k2)
        kmin = min(kmin, k3)
        kmin = min(kmin, k4)
        sumk = sumk+kk0
        sumr = sumr+rho
        sumin = sumin+kmin
      end do
    end do
    tx = 0.0_dp
    do j = 1, ny4
      tx = tx+abs(kk(1, j))
      do i = 1, nx4-1
        tx = tx+abs(kk(i+1, j)-kk(i, j))
      end do
      tx = tx+abs(kk(nx4, j))
    end do
    ty = 0.0_dp
    do i = 1, nx4
      ty = ty+abs(kk(i, 1))
      do j = 1, ny4-1
        ty = ty+abs(kk(i, j+1)-kk(i, j))
      end do
      ty = ty+abs(kk(i, ny4))
    end do
    rlow = f*a*(s2/32.0_dp)*sumin
    bqu = f*a*((s2/32.0_dp)*sumk+(s2/6.0_dp+a/16.0_dp)*sumr +(ls/32.0_dp)*(sx*tx+sy*ty))
  end subroutine qbnd

end program bias_constants
