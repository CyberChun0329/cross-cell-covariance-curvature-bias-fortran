module thermal_numerics
  use, intrinsic :: iso_fortran_env, only: dp => real64, qp => real128, real32, int32, int64, iostat_end
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
  implicit none (type, external)
  private

  public :: dp, thermal_kernel, gauss_legendre, erf_pair, normal_cdf, normal_cdf_erfc
  public :: curvature_bounds, grid_centers, grid_basis_integrals, cell_basis_integrals, cell_moments
  public :: sample_gaussian, fit_bilinear_ols, gaussian_reference
  public :: gaussian_correlation, covariance_form, invert_matrix, local_regression_weights
  public :: pm_seed, next_park_miller, read_pcb_amplitudes
  public :: ols_weights, noise_sum_squares

  ! Reference geometry for the fixed-window cell moments and budget study.
  real(dp), parameter, public :: obs_x=0.5_dp, obs_y=0.0_dp, obs_z=0.5_dp, hold_time=10.0_dp
  integer(int32), parameter :: pm_seed = 20261212_int32
  integer(int32), parameter :: pm_modulus = 2147483647_int32

contains

  real(dp) function thermal_kernel(x, y, z, tp, xi, eta)
    real(dp), intent(in) :: x, y, z, tp, xi, eta
    real(dp) :: r, u, erfv, erfcv, pi
    integer :: ierr
    pi = 3.14159265358979323846_dp
    r = sqrt((x-xi)**2 + (y-eta)**2 + z**2)
    u = r/(2.0_dp*sqrt(tp))
    call erf_pair(u, erfv, erfcv, ierr)
    thermal_kernel = z/(2.0_dp*pi*r**3) * ( tp*(erfv - r/sqrt(pi*tp)*exp(-u*u)) + 0.5_dp*r*r*erfcv )
  end function thermal_kernel

  ! Rectangular cells and cell centres
  subroutine grid_centers(nx, ny, x0, y0, xc, yc, hx, hy)
    integer, intent(in) :: nx, ny
    integer :: i, j, ic
    real(dp), intent(in) :: x0, y0
    real(dp), intent(out) :: hx, hy
    real(dp), intent(out) :: xc(nx*ny), yc(nx*ny)
    real(dp) :: x1, x2, y1, y2

    hx = 2.0_dp*x0/real(nx, dp)
    hy = 2.0_dp*y0/real(ny, dp)

    do j = 1, ny
      do i = 1, nx
        ic = (j-1)*nx + i
        x1 = -x0 + real(i-1, dp)*hx
        x2 = x1 + hx
        y1 = -y0 + real(j-1, dp)*hy
        y2 = y1 + hy
        xc(ic) = 0.5_dp*(x1+x2)
        yc(ic) = 0.5_dp*(y1+y2)
      end do
    end do
  end subroutine grid_centers

  subroutine cell_moments(nx, ny, xc, yc, q, hx, hy, nq, xg, wg)
    integer, intent(in) :: nx, ny, nq
    integer :: i, j, k, l, jj
    real(dp), intent(out) :: xc(nx*ny), yc(nx*ny), q(:, :)
    real(dp), intent(out) :: hx, hy
    real(dp), intent(in) :: xg(nq), wg(nq)
    real(dp) :: x0, y0, xi, eta, z1, z2, w, akv
    x0 = 1.0_dp
    y0 = 0.5_dp
    hx = 2.0_dp*x0/real(nx, dp)
    hy = 2.0_dp*y0/real(ny, dp)
    do j = 1, ny
      do i = 1, nx
        k = (j-1)*nx+i
        xc(k) = -x0+(real(i, dp)-0.5_dp)*hx
        yc(k) = -y0+(real(j, dp)-0.5_dp)*hy
        q(k, 1) = 0.0_dp
        q(k, 2) = 0.0_dp
        q(k, 3) = 0.0_dp
        q(k, 4) = 0.0_dp
        do l = 1, nq
          z1 = xg(l)
          xi = xc(k)+0.5_dp*hx*z1
          do jj = 1, nq
            z2 = xg(jj)
            eta = yc(k)+0.5_dp*hy*z2
            w = 0.25_dp*hx*hy*wg(l)*wg(jj)
            akv = thermal_kernel(obs_x, obs_y, obs_z, hold_time, xi, eta)
            q(k, 1) = q(k, 1)+w*akv
            q(k, 2) = q(k, 2)+w*z1*akv
            q(k, 3) = q(k, 3)+w*z2*akv
            q(k, 4) = q(k, 4)+w*z1*z2*akv
          end do
        end do
      end do
    end do
  end subroutine cell_moments

  ! Four points per axis for separable Gaussian GLS, with a dense fallback.
  ! force_dense exposes the original Cholesky solve for diagnostics.
  subroutine local_regression_weights(ms, hx, hy, xc, yc, lx, ly, sig2, qv, wgls, wols, ier, force_dense)
    integer, parameter :: maxp = 64
    integer, intent(in) :: ms
    integer :: p, i, j, k, l
    integer, intent(out) :: ier
    real(dp), intent(in) :: hx, hy, xc, yc, lx, ly, sig2
    real(dp), intent(in) :: qv(4)
    real(dp), intent(out) :: wgls(ms*ms), wols(ms*ms)
    logical, intent(in), optional :: force_dense
    real(dp) :: z1(8), z2(8), xn(maxp), yn(maxp)
    real(dp) :: xmat(maxp, 4), t4(4), xtxp(4, 4), xtxoi(4, 4)
    real(qp) :: ax(4, 2), ay(4, 2), q(4)
    logical :: separable

    separable = ms == 4 .and. min(hx, hy, lx, ly, sig2) > 0.0_dp
    if (present(force_dense)) separable = separable .and. .not. force_dense

    do k = 1, ms
      z1(k) = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
      z2(k) = z1(k)
    end do
    p = 0
    do k = 1, ms
      do l = 1, ms
        p = p+1
        xn(p) = xc+0.5_dp*hx*z1(k)
        yn(p) = yc+0.5_dp*hy*z2(l)
        xmat(p, 1) = 1.0_dp
        xmat(p, 2) = z1(k)
        xmat(p, 3) = z2(l)
        xmat(p, 4) = z1(k)*z2(l)
      end do
    end do
    if (separable) then
      ! The common variance scale cancels in the constrained minimizer.
      ax = gaussian_stencil_rows(real(hx, qp), real(lx, qp))
      ay = gaussian_stencil_rows(real(hy, qp), real(ly, qp))
      q = real(qv, qp)
      p = 0
      do k = 1, ms
        do l = 1, ms
          p = p+1
          wgls(p) = real(ax(k, 1)*(q(1)*ay(l, 1)+q(3)*ay(l, 2)) + &
                        ax(k, 2)*(q(2)*ay(l, 1)+q(4)*ay(l, 2)), dp)
        end do
      end do
      ier = 0
    else
      call dense_gls_weights(p, xmat, xn, yn, lx, ly, sig2, qv, wgls, ier)
      if (ier /= 0) return
    end if

    ! OLS weights
    do i = 1, 4
      do j = 1, 4
        xtxp(i, j) = 0.0_dp
        do k = 1, p
          xtxp(i, j) = xtxp(i, j)+xmat(k, i)*xmat(k, j)
        end do
      end do
    end do
    call invert_matrix(xtxp, 4, 4, xtxoi, 4)
    do j = 1, 4
      t4(j) = 0.0_dp
      do k = 1, 4
        t4(j) = t4(j)+xtxoi(j, k)*qv(k)
      end do
    end do
    do i = 1, p
      wols(i) = xmat(i, 1)*t4(1)+xmat(i, 2)*t4(2)+ xmat(i, 3)*t4(3)+xmat(i, 4)*t4(4)
    end do
  end subroutine local_regression_weights

  pure function gaussian_stencil_rows(width, length) result(rows)
    real(qp), intent(in) :: width, length
    real(qp) :: rows(4, 2), u, r, t, gap, even_poly, odd_poly, a, c

    u = 0.5_qp*(width/(4.0_qp*length))**2
    r = exp(-u)
    t = tanh(0.5_qp*u)
    gap = 2*t/(1+t)  ! 1 - exp(-u), evaluated without subtraction

    ! Cancel common powers of (1-r) in the constant and slope formulas.
    ! even_poly = (2 + r**9 - r - 2*r**4)/(1-r)**2
    ! odd_poly = (10 - 15*r + 6*r**4 - r**9)/(1-r)**3
    even_poly = 2+3*r+4*r**2+5*r**3+4*r**4+3*r**5+2*r**6+r**7
    odd_poly = 10+15*r+15*r**2+10*r**3+6*r**4+3*r**5+r**6
    a = (1+r)*(1+r*r)/(2*gap*even_poly)
    c = (6+r*(4+2*r))/(gap*odd_poly)
    rows(:, 1) = [a, 0.5_qp-a, 0.5_qp-a, a]
    rows(:, 2) = [-c, 3*c-2, 2-3*c, c]
  end function gaussian_stencil_rows

  subroutine dense_gls_weights(p, xmat, xn, yn, lx, ly, sig2, qv, wgls, ier)
    integer, parameter :: maxp = 64
    integer, intent(in) :: p
    integer, intent(out) :: ier
    real(dp), intent(in) :: xmat(maxp, 4), xn(p), yn(p), lx, ly, sig2, qv(4)
    real(dp), intent(out) :: wgls(p)
    real(dp) :: sig(maxp, maxp), lch(maxp, maxp), y(maxp, 4), b(maxp), xcol(maxp)
    real(dp) :: a(4, 4), ainv(4, 4), t4(4)
    integer :: i, j, k

    call cell_covariance(sig, p, xn, yn, lx, ly, sig2)
    call cholesky(sig, maxp, p, lch, maxp, ier)
    if (ier /= 0) return

    ! Y = Sigma^-1 X, column by column
    do j = 1, 4
      do i = 1, p
        b(i) = xmat(i, j)
      end do
      call solve_cholesky(lch, maxp, p, b, xcol)
      do i = 1, p
        y(i, j) = xcol(i)
      end do
    end do

    ! A = X^T Y, invert, w = Y A^-1 q
    do i = 1, 4
      do j = 1, 4
        a(i, j) = 0.0_dp
        do k = 1, p
          a(i, j) = a(i, j)+xmat(k, i)*y(k, j)
        end do
      end do
    end do
    call invert_matrix(a, 4, 4, ainv, 4)
    do j = 1, 4
      t4(j) = 0.0_dp
      do k = 1, 4
        t4(j) = t4(j)+ainv(j, k)*qv(k)
      end do
    end do
    do i = 1, p
      wgls(i) = 0.0_dp
      do k = 1, 4
        wgls(i) = wgls(i)+y(i, k)*t4(k)
      end do
    end do
  end subroutine dense_gls_weights

  ! Cholesky with explicit leading dimensions
  subroutine cholesky(a, lda, n, l, ldl, ier)
    integer, intent(in) :: lda, ldl, n
    integer :: i, j, k
    integer, intent(out) :: ier
    real(dp), intent(in) :: a(lda, n)
    real(dp), intent(out) :: l(ldl, n)
    real(dp) :: s
    ier = 0
    do i = 1, n
      do j = 1, i
        s = a(i, j)
        do k = 1, j-1
          s = s-l(i, k)*l(j, k)
        end do
        if (i == j) then
          if (s <= 0.0_dp) then
            ier = 1
            return
          end if
          l(i, j) = sqrt(s)
        else
          l(i, j) = s/l(j, j)
        end if
      end do
    end do
  end subroutine cholesky

  ! Solve L L^T x = b
  subroutine solve_cholesky(l, ldl, n, b, x)
    integer, intent(in) :: ldl, n
    integer :: i, k
    real(dp), intent(in) :: l(ldl, n), b(n)
    real(dp), intent(out) :: x(n)
    real(dp) :: y(64), s
    do i = 1, n
      s = b(i)
      do k = 1, i-1
        s = s-l(i, k)*y(k)
      end do
      y(i) = s/l(i, i)
    end do
    do i = n, 1, -1
      s = y(i)
      do k = i+1, n
        s = s-l(k, i)*x(k)
      end do
      x(i) = s/l(i, i)
    end do
  end subroutine solve_cholesky

  ! Gaussian covariance block for one cell
  subroutine cell_covariance(sig, np, xn, yn, lx, ly, sig2)
    integer, parameter :: maxp = 64
    integer, intent(in) :: np
    integer :: i, j
    real(dp), intent(out) :: sig(maxp, maxp)
    real(dp), intent(in) :: xn(np), yn(np), lx, ly, sig2
    real(dp) :: dx, dy
    do i = 1, np
      do j = 1, np
        dx = xn(i)-xn(j)
        dy = yn(i)-yn(j)
        sig(i, j) = sig2*gaussian_correlation(dx, dy, lx, ly)
      end do
    end do
  end subroutine cell_covariance

  ! Gaussian boundary values at the MS x MS stencil nodes
  subroutine sample_gaussian(nx, ny, ms, w, xc, yc, hx, hy, ftrue)
    integer, intent(in) :: nx, ny, ms
    integer :: i, j, k, l, ic
    real(dp), intent(in) :: w, hx, hy
    real(dp), intent(in) :: xc(nx*ny), yc(nx*ny)
    real(dp), intent(out) :: ftrue(:, :, :)
    real(dp) :: z1, z2, xn, yn

    do j = 1, ny
      do i = 1, nx
        ic = (j-1)*nx + i
        do k = 1, ms
          z1 = -1.0_dp + (2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
          xn = xc(ic) + 0.5_dp*hx*z1
          do l = 1, ms
            z2 = -1.0_dp + (2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp)
            yn = yc(ic) + 0.5_dp*hy*z2
            ftrue(ic, k, l) = exp(-(xn*xn+yn*yn)/(w*w))
          end do
        end do
      end do
    end do
  end subroutine sample_gaussian

  ! Four bilinear OLS coefficients in every cell
  subroutine fit_bilinear_ols(nc, ms, ftrue, beta)
    integer, intent(in) :: nc, ms
    integer :: k, l, ic
    real(dp), intent(in) :: ftrue(:, :, :)
    real(dp), intent(out) :: beta(4, nc)
    real(dp) :: z1, z2, f, s0, s1, s2, s12, q1, q2, q12

    ! Every cell uses the same design. Keep the node order used in the normal equations.
    q1 = 0
    q2 = 0
    q12 = 0
    do k = 1, ms
      z1 = -1.0_dp + (2.0_dp*k-1)/ms
      do l = 1, ms
        z2 = -1.0_dp + (2.0_dp*l-1)/ms
        q1 = q1 + z1*z1
        q2 = q2 + z2*z2
        q12 = q12 + (z1*z2)**2
      end do
    end do
    do ic = 1, nc
      s0 = 0
      s1 = 0
      s2 = 0
      s12 = 0
      do k = 1, ms
        z1 = -1.0_dp + (2.0_dp*k-1)/ms
        do l = 1, ms
          z2 = -1.0_dp + (2.0_dp*l-1)/ms
          f = ftrue(ic, k, l)
          s0 = s0 + f
          s1 = s1 + z1*f
          s2 = s2 + z2*f
          s12 = s12 + z1*z2*f
        end do
      end do
      beta(1, ic) = s0/real(ms*ms, dp)
      beta(2, ic) = s1/q1
      beta(3, ic) = s2/q2
      beta(4, ic) = s12/q12
    end do
  end subroutine fit_bilinear_ols

  subroutine invert_matrix(a, lda, n, ainv, ldia)
    integer, intent(in) :: lda, n, ldia
    integer :: i, j, k, piv
    real(dp), intent(in) :: a(lda, n)
    real(dp), intent(out) :: ainv(ldia, n)
    real(dp) :: b(16, 32), p, f, t
    do i = 1, n
      do j = 1, n
        b(i, j) = a(i, j)
        b(i, n+j) = 0.0_dp
      end do
      b(i, n+i) = 1.0_dp
    end do
    do k = 1, n
      piv = k
      p = abs(b(k, k))
      do i = k+1, n
        if (abs(b(i, k)) > p) then
          p = abs(b(i, k))
          piv = i
        end if
      end do
      if (p < 1.0e-14_dp) then
        write(*, *) 'invert_matrix: singular at', k, p
        error stop 1
      end if
      if (piv /= k) then
        do j = 1, 2*n
          t = b(k, j)
          b(k, j) = b(piv, j)
          b(piv, j) = t
        end do
      end if
      p = b(k, k)
      do j = 1, 2*n
        b(k, j) = b(k, j)/p
      end do
      do i = 1, n
        if (i /= k) then
          f = b(i, k)
          do j = 1, 2*n
            b(i, j) = b(i, j) - f*b(k, j)
          end do
        end if
      end do
    end do
    do i = 1, n
      do j = 1, n
        ainv(i, j) = b(i, n+j)
      end do
    end do
  end subroutine invert_matrix

  ! Q moments over arbitrary rectangle
  subroutine cell_basis_integrals(xa, xb, ya, yb, xobs, q0, q1x, q1y, qxy)
    real(dp), intent(in) :: xobs
    integer :: k, l
    real(dp), intent(in) :: xa, xb, ya, yb
    real(dp), intent(out) :: q0, q1x, q1y, qxy
    real(dp) :: xg(20), wg(20), hx, hy, xi, eta, wx, wy, akv
    call gauss_legendre(20, xg, wg)
    hx = xb-xa
    hy = yb-ya
    q0 = 0.0_dp
    q1x = 0.0_dp
    q1y = 0.0_dp
    qxy = 0.0_dp
    do k = 1, 20
      xi = 0.5_dp*((xb+xa)+hx*xg(k))
      wx = 0.5_dp*hx*wg(k)
      do l = 1, 20
        eta = 0.5_dp*((yb+ya)+hy*xg(l))
        wy = 0.5_dp*hy*wg(l)
        akv = thermal_kernel(xobs, 0.0_dp, 0.5_dp, 10.0_dp, xi, eta)
        q0 = q0+wx*wy*akv
        q1x = q1x+wx*wy*akv*xg(k)
        q1y = q1y+wx*wy*akv*xg(l)
        qxy = qxy+wx*wy*akv*xg(k)*xg(l)
      end do
    end do
  end subroutine cell_basis_integrals

  subroutine grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, q0, q1x, q1y, qxy)
    integer, intent(in) :: nx, ny, np
    integer :: i, j, k, l, ic
    real(dp), intent(in) :: x0, y0, xobs, yobs, zobs, tp
    real(dp) :: hx, hy
    real(dp), intent(in) :: xg(np), wg(np)
    real(dp), intent(out) :: q0(nx*ny), q1x(nx*ny), q1y(nx*ny), qxy(nx*ny)
    real(dp) :: xc, yc, xi, eta, z1, z2, w, akv

    hx = 2.0_dp*x0/real(nx, dp)
    hy = 2.0_dp*y0/real(ny, dp)

    do j = 1, ny
      do i = 1, nx
        ic = (j-1)*nx + i
        xc = -x0 + (real(i, dp)-0.5_dp)*hx
        yc = -y0 + (real(j, dp)-0.5_dp)*hy
        q0(ic) = 0.0_dp
        q1x(ic) = 0.0_dp
        q1y(ic) = 0.0_dp
        qxy(ic) = 0.0_dp
        do k = 1, np
          z1 = xg(k)
          xi = xc + 0.5_dp*hx*z1
          do l = 1, np
            z2 = xg(l)
            eta = yc + 0.5_dp*hy*z2
            w = 0.25_dp*hx*hy*wg(k)*wg(l)
            akv = thermal_kernel(xobs, yobs, zobs, tp, xi, eta)
            q0(ic) = q0(ic) + w*akv
            q1x(ic) = q1x(ic) + w*z1*akv
            q1y(ic) = q1y(ic) + w*z2*akv
            qxy(ic) = qxy(ic) + w*z1*z2*akv
          end do
        end do
      end do
    end do
  end subroutine grid_basis_integrals

  real(dp) function covariance_form(w, xn, yn, m, lx, ly, sig2)
    integer, intent(in) :: m
    integer :: i, j
    real(dp), intent(in) :: w(m), xn(m), yn(m), lx, ly, sig2
    real(dp) :: dx, dy, s
    s = 0.0_dp
    do i = 1, m
      do j = 1, m
        dx = xn(i)-xn(j)
        dy = yn(i)-yn(j)
        s = s+w(i)*w(j)*sig2*gaussian_correlation(dx, dy, lx, ly)
      end do
    end do
    covariance_form = s
  end function covariance_form

  real(dp) function gaussian_correlation(dx, dy, lx, ly)
    real(dp), intent(in) :: dx, dy, lx, ly
    gaussian_correlation = exp(-0.5_dp*(dx/lx)**2 - 0.5_dp*(dy/ly)**2)
  end function gaussian_correlation

  ! High-order reference integral with Gaussian f
  real(dp) function gaussian_reference(x0, y0, xobs, yobs, zobs, tp, w, xg, wg, npq)
    integer, intent(in) :: npq
    integer :: k, l
    real(dp), intent(in) :: x0, y0, xobs, yobs, zobs, tp, w
    real(dp), intent(in) :: xg(npq), wg(npq)
    real(dp) :: a, b, c, d, xi, eta, wx, wy, wt, f, akv

    a = -x0
    b = x0
    c = -y0
    d = y0
    gaussian_reference = 0.0_dp

    do k = 1, npq
      xi = 0.5_dp*((b+a) + (b-a)*xg(k))
      wx = 0.5_dp*(b-a)*wg(k)
      do l = 1, npq
        eta = 0.5_dp*((d+c) + (d-c)*xg(l))
        wy = 0.5_dp*(d-c)*wg(l)
        wt = wx*wy
        akv = thermal_kernel(xobs, yobs, zobs, tp, xi, eta)
        f = exp(-(xi*xi+eta*eta)/(w*w))
        gaussian_reference = gaussian_reference + wt*akv*f
      end do
    end do
  end function gaussian_reference
  ! Curvature bounds from Eq. (79) and Eq. (B.7).
  ! 2x2 subcells per cell, NQ Gauss-Legendre points per axis
  subroutine curvature_bounds(nx, ny, ms, hx, hy, xc, yc, q, xobs, yobs, zobs, tp, f, nq, bsafe, bproj)
    integer, intent(in) :: nx, ny, ms, nq
    integer :: i, j, k, ia, ib
    real(dp), intent(in) :: hx, hy, xobs, yobs, zobs, tp, f
    real(dp), intent(in) :: xc(nx*ny), yc(nx*ny), q(:, :)
    real(dp) :: a, mu2, lam, el, sx, sy, xg(nq), wg(nq)
    real(dp) :: zk(ms), c(4), hn, dhx, dhy, mcx, mcy
    real(dp) :: xa, xb, ya, yb, xi, eta, w, akv, dx, dy, dd
    real(dp) :: z1, z2, hc, snode, sint, spq, spd
    real(dp), intent(out) :: bsafe, bproj
    call gauss_legendre(nq, xg, wg)
    a = hx*hy
    mu2 = real(ms*ms-1, dp)/(3.0_dp*real(ms*ms, dp))
    do k = 1, ms
      zk(k) = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
    end do
    lam = 0.0_dp
    do k = 1, ms
      lam = lam+abs(1.0_dp+zk(k)/mu2)
    end do
    lam = lam/real(ms, dp)
    el = lam*(hx+hy)
    sx = hx/real(ms, dp)
    sy = hy/real(ms, dp)

    snode = 0.0_dp
    sint = 0.0_dp
    spq = 0.0_dp
    spd = 0.0_dp

    do k = 1, nx*ny
      ! node term of B_safe
      do i = 1, ms
        do j = 1, ms
          w = q(k, 1)/real(ms*ms, dp)+3.0_dp*q(k, 2)/real(ms*ms-1, dp)*zk(i) +3.0_dp*q(k, 3)/real(ms*ms-1, dp)*zk(j) +9.0_dp* &
            real(ms*ms, dp)*q(k, 4)/real(ms*ms-1, dp)**2*zk(i)*zk(j)
          dd = (abs(0.5_dp*hx*zk(i))+abs(0.5_dp*hy*zk(j)))**2
          snode = snode+abs(w)*dd
        end do
      end do
      ! bilinear projection of K on the cell (normalized coordinates)
      c(1) = q(k, 1)/a
      c(2) = 3.0_dp*q(k, 2)/a
      c(3) = 3.0_dp*q(k, 3)/a
      c(4) = 9.0_dp*q(k, 4)/a
      hn = abs(c(1))+abs(c(2))+abs(c(3))+abs(c(4))
      dhx = (2.0_dp/hx)*(abs(c(2))+abs(c(4)))
      dhy = (2.0_dp/hy)*(abs(c(3))+abs(c(4)))
      mcx = hn+2.0_dp*el*dhx
      mcy = hn+2.0_dp*el*dhy
      spd = spd+a*f/24.0_dp*(sx*sx*mcx+sy*sy*mcy)
      ! integral terms on 2x2 subcells
      do ia = 0, 1
        xa = xc(k)-0.5_dp*hx+real(ia, dp)*0.5_dp*hx
        xb = xa+0.5_dp*hx
        do ib = 0, 1
          ya = yc(k)-0.5_dp*hy+real(ib, dp)*0.5_dp*hy
          yb = ya+0.5_dp*hy
          do i = 1, nq
            xi = 0.5_dp*((xb+xa)+(xb-xa)*xg(i))
            do j = 1, nq
              eta = 0.5_dp*((yb+ya)+(yb-ya)*xg(j))
              w = 0.25_dp*(xb-xa)*(yb-ya)*wg(i)*wg(j)
              akv = thermal_kernel(xobs, yobs, zobs, tp, xi, eta)
              z1 = 2.0_dp*(xi-xc(k))/hx
              z2 = 2.0_dp*(eta-yc(k))/hy
              hc = c(1)+c(2)*z1+c(3)*z2+c(4)*z1*z2
              dx = abs(xi-xc(k))
              dy = abs(eta-yc(k))
              dd = (dx+dy)**2
              sint = sint+w*akv*dd
              spq = spq+w*abs(akv-hc)*dd
            end do
          end do
        end do
      end do
    end do

    bsafe = 0.5_dp*f*(snode+sint)
    bproj = 0.5_dp*f*spq+spd
  end subroutine curvature_bounds

  ! Newton iteration on the Legendre roots. Nodes are returned from positive to negative.
  subroutine gauss_legendre(n, x, w)
    integer, intent(in) :: n
    real(dp), intent(out) :: x(n), w(n)
    real(dp), parameter :: root_tolerance = 1.0e-15_dp
    real(dp), parameter :: pi = 3.141592653589793_dp
    real(dp) :: p1, p2, p3, derivative, z, previous_z
    integer :: i, j, iteration

    do i = 1, (n + 1)/2
      z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
      do iteration = 1, 50
        p1 = 1.0_dp
        p2 = 0.0_dp
        do j = 1, n
          p3 = p2
          p2 = p1
          p1 = ((2.0_dp*j - 1.0_dp)*z*p2 - (j - 1.0_dp)*p3)/j
        end do
        derivative = n*(z*p1 - p2)/(z*z - 1.0_dp)
        previous_z = z
        z = previous_z - p1/derivative
        if (abs(z - previous_z) < root_tolerance) exit
      end do
      if (iteration > 50) error stop 'Gauss-Legendre iteration did not converge.'
      x(i) = z
      x(n + 1 - i) = -z
      w(i) = 2.0_dp/((1.0_dp - z*z)*derivative*derivative)
      w(n + 1 - i) = w(i)
    end do
  end subroutine gauss_legendre

  ! Evaluate both error functions, using the complementary form in the positive tail.
  pure subroutine erf_pair(x, erf_value, erfc_value, status)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: erf_value, erfc_value
    integer, intent(out) :: status
    real(dp) :: ax, ep, ec

    status = 0
    if (ieee_is_nan(x)) then
      erf_value = x
      erfc_value = x
      status = 2
      return
    end if

    ax = abs(x)
    if (ax == 0.0_dp) then
      ep = 0.0_dp
      ec = 1.0_dp
    else if (ax <= 1.0_dp) then
      call erf_power_series(ax, ep, status)
      ec = 1.0_dp - ep
    else if (ax < 9.0_dp) then
      call erfc_continued_fraction(ax, ec, status)
      ep = 1.0_dp - ec
    else if (ax < 106.9_dp) then
      call erfc_asymptotic_series(ax, ec, status)
      ep = 1.0_dp - ec
    else
      ep = 1.0_dp
      ec = 0.0_dp
    end if
    if (x >= 0.0_dp) then
      erf_value = ep
      erfc_value = ec
    else
      erf_value = -ep
      erfc_value = 2.0_dp - ec
    end if
  end subroutine erf_pair

  pure subroutine erf_power_series(x, value, status)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: value
    integer, intent(out) :: status
    real(dp), parameter :: tolerance = 2.0_dp*epsilon(1.0_dp)
    real(dp), parameter :: two_over_sqrt_pi = 1.12837916709551257389615890312154517_dp
    integer, parameter :: max_terms = 100000
    real(dp) :: xx, term, total, next_total, rn, denominator
    integer :: n

    xx = x*x
    term = x
    total = term
    do n = 0, max_terms - 1
      rn = real(n, dp)
      denominator = (rn + 1.0_dp)*(2.0_dp*rn + 3.0_dp)
      term = -term*xx*(2.0_dp*rn + 1.0_dp)/denominator
      next_total = total + term
      if (next_total == total) exit
      total = next_total
      if (abs(term) <= tolerance*abs(total)) exit
    end do
    status = merge(1, 0, n == max_terms)
    value = two_over_sqrt_pi*total
  end subroutine erf_power_series

  pure subroutine erfc_continued_fraction(x, value, status)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: value
    integer, intent(out) :: status
    real(dp), parameter :: tolerance = 2.0_dp*epsilon(1.0_dp)
    real(dp), parameter :: denominator_floor = 1.0e-40_dp
    real(dp), parameter :: log_sqrt_pi = 0.57236494292470008707171367567652936_dp
    integer, parameter :: max_terms = 100000
    real(dp) :: y, b, c, d, h, next_h, an, delta, ri, prefactor
    integer :: i

    y = x*x
    b = y + 0.5_dp
    c = 1.0_dp/denominator_floor
    d = 1.0_dp/b
    h = d
    do i = 1, max_terms
      ri = real(i, dp)
      an = -ri*(ri - 0.5_dp)
      b = b + 2.0_dp
      d = an*d + b
      if (abs(d) < denominator_floor) d = denominator_floor
      c = b + an/c
      if (abs(c) < denominator_floor) c = denominator_floor
      d = 1.0_dp/d
      delta = d*c
      next_h = h*delta
      if (next_h == h) exit
      h = next_h
      if (abs(delta - 1.0_dp) <= tolerance) exit
    end do
    status = merge(1, 0, i > max_terms)
    prefactor = exp(-y + log(x) - log_sqrt_pi)
    value = prefactor*h
  end subroutine erfc_continued_fraction

  pure subroutine erfc_asymptotic_series(x, value, status)
    real(dp), intent(in) :: x
    real(dp), intent(out) :: value
    integer, intent(out) :: status
    real(dp), parameter :: tolerance = 2.0_dp*epsilon(1.0_dp)
    real(dp), parameter :: inverse_sqrt_pi = 0.56418958354775628694807945156077259_dp
    integer, parameter :: max_terms = 100000
    real(dp) :: xx, term, next_term, total, next_total, rn, previous_magnitude
    integer :: n

    status = 0
    xx = x*x
    term = 1.0_dp
    total = 1.0_dp
    previous_magnitude = 1.0_dp
    do n = 0, max_terms - 1
      rn = real(n, dp)
      next_term = -term*(2.0_dp*rn + 1.0_dp)/(2.0_dp*xx)
      if (abs(next_term) >= previous_magnitude) then
        status = 3
        exit
      end if
      next_total = total + next_term
      if (next_total == total) exit
      total = next_total
      term = next_term
      previous_magnitude = abs(term)
      if (abs(term) <= tolerance*abs(total)) exit
    end do
    if (n == max_terms) status = 1
    value = exp(-xx)*inverse_sqrt_pi*total/x
  end subroutine erfc_asymptotic_series

  pure real(dp) function normal_cdf(x)
    real(dp), intent(in) :: x
    real(dp) :: erf_value, erfc_value
    integer :: status

    call erf_pair(x/sqrt(2.0_dp), erf_value, erfc_value, status)
    normal_cdf = 0.5_dp*(1.0_dp + erf_value)
  end function normal_cdf

  ! Complementary evaluation retains the lower tail used for the power calculation.
  pure real(dp) function normal_cdf_erfc(x)
    real(dp), intent(in) :: x
    real(dp) :: erf_value, erfc_value
    integer :: status

    call erf_pair(-x/sqrt(2.0_dp), erf_value, erfc_value, status)
    normal_cdf_erfc = 0.5_dp*erfc_value
  end function normal_cdf_erfc

  ! A 64-bit product holds 16807 times every valid Park-Miller state.
  integer(int32) function next_park_miller(seed)
    integer(int32), intent(inout) :: seed

    seed = int(mod(16807_int64*seed, int(pm_modulus,int64)), int32)
    next_park_miller = seed
  end function next_park_miller

  ! The Figure 2 and Section 4.3 draws use uniforms rounded to binary32.
  real(real32) function park_miller_uniform(seed)
    integer(int32), intent(inout) :: seed

    park_miller_uniform = real(next_park_miller(seed), real32)/real(pm_modulus, real32)
  end function park_miller_uniform

  ! The midpoint design has orthogonal columns 1, x, y and xy.
  subroutine ols_weights(ms, nc, q0, qx, qy, qxy, weights)
    integer, intent(in) :: ms, nc
    real(dp), intent(in) :: q0(nc), qx(nc), qy(nc), qxy(nc)
    real(dp), intent(out) :: weights(nc*ms*ms)
    integer :: cell, i, j, p
    real(dp) :: d2, d12, z(ms)

    d2 = real(ms*ms-1, dp)/3
    d12 = real(ms*ms-1, dp)**2/(9*real(ms*ms, dp))
    z = [(-1.0_dp + real(2*i-1,dp)/ms, i=1,ms)]
    p = 0
    do cell = 1, nc
      do i = 1, ms
        do j = 1, ms
          p = p+1
          weights(p) = q0(cell)/(ms*ms) + qx(cell)/d2*z(i) + qy(cell)/d2*z(j) + qxy(cell)/d12*z(i)*z(j)
        end do
      end do
    end do
  end subroutine ols_weights

  ! Each replicate consumes exactly two Park-Miller draws per site.
  ! Jump to each starting state before distributing the independent projections.
  real(dp) function noise_sum_squares(weights, repetitions, seed, noise_sd)
    real(dp), intent(in) :: weights(:)
    integer, intent(in) :: repetitions
    integer(int32), intent(inout) :: seed
    real(dp), intent(in), optional :: noise_sd
    integer(int32) :: starts(repetitions), state
    integer(int64) :: jump
    integer :: i, r
    real(dp) :: u, angle, radius, value, samples(repetitions), total, squares
    real(dp), parameter :: two_pi = 6.283185307179586_dp

    ! All modular products fit in a signed 64-bit integer.
    jump = 1
    do i = 1, size(weights)
      jump = mod(jump*16807_int64**2, int(pm_modulus,int64))
    end do
    do r = 1, repetitions
      starts(r) = seed
      seed = int(mod(jump*seed, int(pm_modulus,int64)),int32)
    end do

    !$omp parallel do default(none) schedule(static) shared(repetitions,starts,weights,samples,noise_sd) &
    !$omp private(state,value,i,u,angle,radius)
    do r = 1, repetitions
      state = starts(r)
      value = 0
      do i = 1, size(weights)
        ! Uniforms are rounded to binary32. The smallest possible draw exceeds 1e-12.
        u = park_miller_uniform(state)
        angle = two_pi*park_miller_uniform(state)
        radius = sqrt(-2*log(u))
        ! Program 04 scales each normal before weighting. 03 and 05 scale the final variance.
        if (present(noise_sd)) then
          value = value + weights(i)*(noise_sd*(radius*cos(angle)))
        else
          value = value + weights(i)*radius*cos(angle)
        end if
      end do
      samples(r) = value
    end do
    !$omp end parallel do

    ! Retain the original accumulation order for every thread count.
    total = 0
    squares = 0
    do r = 1, repetitions
      total = total + samples(r)
      squares = squares + samples(r)*samples(r)
    end do
    value = total/repetitions
    noise_sum_squares = squares-repetitions*value*value
  end function noise_sum_squares

  ! The input records the independent steady-state normalization of the two B profiles.
  subroutine read_pcb_amplitudes(concentric, displaced)
    real(dp), intent(out) :: concentric, displaced
    integer :: unit_id, status
    real(dp) :: extra_value
    character(len=256) :: row, extra_row

    open(newunit=unit_id, file='pcb_amplitudes.dat', status='old', action='read', iostat=status)
    if (status /= 0) error stop 'pcb_amplitudes.dat is required for the PCB calculations.'
    read(unit_id, '(a)', iostat=status) row
    if (status /= 0) error stop 'Could not read pcb_amplitudes.dat.'
    read(unit_id, '(a)', iostat=status) extra_row
    close(unit_id)
    if (status /= iostat_end) error stop 'pcb_amplitudes.dat must contain one row.'

    concentric = 0.0_dp
    displaced = 0.0_dp
    read(row, *, iostat=status) concentric, displaced
    if (status /= 0) error stop 'pcb_amplitudes.dat must contain two real amplitudes.'
    read(row, *, iostat=status) concentric, displaced, extra_value
    if (status /= iostat_end) error stop 'pcb_amplitudes.dat must contain two real amplitudes.'
    if (.not. (ieee_is_finite(concentric) .and. ieee_is_finite(displaced))) then
      error stop 'PCB amplitudes must be finite.'
    end if
    if (min(concentric, displaced) <= 0.0_dp .or. max(concentric, displaced) > 1.0_dp) then
      error stop 'PCB amplitudes must lie in (0, 1].'
    end if
  end subroutine read_pcb_amplitudes

end module thermal_numerics
