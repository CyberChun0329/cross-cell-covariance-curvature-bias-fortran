! Program 09: all seven method/interval rows in Table 3.
! Default design (Nx,Ny,m)=(16,4,4), omega=.5, sigma=.1, lx=ly=.25.
! Writes table2_inputs.dat for programs 14 and 08.

program bench
  use thermal_numerics, only: dp, covariance_form, gauss_legendre, gaussian_correlation, grid_basis_integrals, invert_matrix, &
    normal_cdf, thermal_kernel
  implicit none (type, external)

  integer, parameter :: nx = 16
  integer, parameter :: ny = 4
  integer, parameter :: ms = 4
  integer, parameter :: ngx = nx*ms
  integer, parameter :: ngy = ny*ms
  integer, parameter :: nc = nx*ny
  integer, parameter :: m = ngx*ngy
  integer, parameter :: np = 20
  integer, parameter :: nref = 80
  integer, parameter :: nq = 8
  real(dp), parameter :: x0 = 1.0_dp
  real(dp), parameter :: y0 = 0.5_dp
  real(dp), parameter :: xobs = 0.5_dp
  real(dp), parameter :: yobs = 0.0_dp
  real(dp), parameter :: zobs = 0.5_dp
  real(dp), parameter :: tp = 10.0_dp
  real(dp), parameter :: sigma = 0.1_dp
  real(dp), parameter :: omega = 0.5_dp
  real(dp), parameter :: lx = 0.25_dp
  real(dp), parameter :: ly = 0.25_dp
  real(dp), parameter :: z = 1.959963984540054_dp
  integer :: i, j, ix, iy, ixc, iyc, ic, ixs, iys, pid(m), unit_id
  real(dp) :: hx, hy, sx, sy, sig2, theta, vg, vw, bi, vi
  real(dp) :: ax(4), bx(4), ay(4), by(4), u(4)
  real(dp) :: q0(nc), qx(nc), qy(nc), qxy(nc)
  real(dp) :: xg(np), wg(np), xr(nref), wr(nref), xq(nq), wq(nq)
  real(dp) :: xn(m), yn(m), fn(m), xmat(m, 6), w(m, 7)
  real(dp) :: qg(6), xtx(6, 6), xinv(6, 6), diff(3)
  real(dp) :: bias(7), vtrue(7), vrep(7), mse, cov
  character(len = 24), parameter :: method(7) = [character(len = 24) :: 'Direct quadrature', 'Affine correction', &
    'Q (Eq. 84)', 'Global quadratic', 'OLS, within-only', 'OLS, full', 'GLS, full']

  sig2 = sigma**2
  hx = 2.0_dp*x0/nx
  hy = 2.0_dp*y0/ny
  sx = hx/ms
  sy = hy/ms
  call gauss_legendre(np, xg, wg)
  call gauss_legendre(nref, xr, wr)
  call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, q0, qx, qy, qxy)
  theta = thtrue(xobs, yobs, zobs, tp, omega, xr, wr, nref)

  ! Tensor rows of the exact m=4 GLS fit. The OLS slope row is
  ! the normalized site-offset row divided by its squared norm.
  call glsrows(sx, lx, ax, bx)
  call glsrows(sy, ly, ay, by)
  do i = 1, ms
    u(i) = -1.0_dp+real(2*i-1, dp)/ms
  end do

  ! Store all node vectors in tensor order, with x changing fastest.
  do iy = 1, ngy
    iyc = (iy-1)/ms
    iys = mod(iy-1, ms)+1
    do ix = 1, ngx
      ixc = (ix-1)/ms
      ixs = mod(ix-1, ms)+1
      i = ix+(iy-1)*ngx
      ic = ixc+1+iyc*nx
      pid(i) = ic
      xn(i) = -x0+(ix-0.5_dp)*sx
      yn(i) = -y0+(iy-0.5_dp)*sy
      fn(i) = exp(-(xn(i)**2+yn(i)**2)/omega**2)
      xmat(i, 1) = 1.0_dp
      xmat(i, 2) = xn(i)
      xmat(i, 3) = yn(i)
      xmat(i, 4) = xn(i)**2
      xmat(i, 5) = xn(i)*yn(i)
      xmat(i, 6) = yn(i)**2
      w(i, 1) = sx*sy*thermal_kernel(xobs, yobs, zobs, tp, xn(i), yn(i))
      w(i, 6) = q0(ic)/16.0_dp+qx(ic)*u(ixs)/5.0_dp+ qy(ic)*u(iys)/5.0_dp+0.64_dp*qxy(ic)*u(ixs)*u(iys)
      w(i, 7) = q0(ic)*ax(ixs)*ay(iys)+qx(ic)*bx(ixs)*ay(iys)+ qy(ic)*ax(ixs)*by(iys)+qxy(ic)*bx(ixs)*by(iys)
    end do
  end do
  w(:, 5) = w(:, 6)

  ! Least-squares global quadratic and the affine correction of DQ.
  call qglobal(qg, xobs, yobs, zobs, tp, xr, wr, nref)
  xtx = matmul(transpose(xmat), xmat)
  call invert_matrix(xtx, 6, 6, xinv, 6)
  w(:, 4) = matmul(xmat, matmul(xinv, qg))
  diff = qg(1:3)-matmul(transpose(xmat(:, 1:3)), w(:, 1))
  call invert_matrix(xtx, 6, 3, xinv, 6)
  w(:, 2) = w(:, 1)+matmul(xmat(:, 1:3), matmul(xinv(1:3, 1:3), diff))

  ! Eq. (84), assembled as weights using eight points per axis.
  call gauss_legendre(nq, xq, wq)
  call neighbor(ngx, ngy, x0, y0, xobs, yobs, zobs, tp, nq, xq, wq, w(:, 3))

  do j = 1, 7
    bias(j) = dot_product(w(:, j), fn)-theta
    vtrue(j) = covariance_form(w(:, j), xn, yn, m, lx, ly, sig2)
  end do
  vrep = vtrue
  vrep(5) = vwin(w(:, 5), xn, yn, pid, m, lx, ly, sig2)

  write(*, '(A)') 'Table 3: Gaussian profile, (Nx,Ny,m)=(16,4,4)'
  write(*, '(A)') 'omega=0.5, sigma=0.1, lx=ly=0.25'
  write(*, 910) 'Method', 'Bias', 'True variance', 'Interval variance', 'MSE x 1e5', 'Physical coverage'
  do j = 1, 7
    mse = (vtrue(j)+bias(j)**2)*1e5_dp
    cov = pcov(bias(j), vtrue(j), vrep(j), z)
    write(*, 920) method(j), bias(j), vtrue(j), vrep(j), mse, cov
  end do

  ! Table 2 uses OLS with independent noise and GLS with correlation.
  ! File records: design, moments, GLS weights in tensor order.
  vi = sig2*dot_product(w(:, 6), w(:, 6))
  bi = bias(6)
  vg = vtrue(7)
  vw = vwin(w(:, 7), xn, yn, pid, m, lx, ly, sig2)
  open(newunit=unit_id, file='table2_inputs.dat', status='replace', action='write')
  write(unit_id, 930) nx, ny, ms, sx, sy, sigma, omega, lx, ly
  write(unit_id, 940) vi, bi, vg, vw, bias(7)
  write(unit_id, 950) w(:, 7)
  close(unit_id)
  write(*, '(A)') 'Wrote table2_inputs.dat for programs 14 and 08.'
  910 format(a24, 5(2x, a18))
  920 format(a24, 5(2x, es18.10))
  930 format(3(i4, 1x), 6(es26.17, 1x))
  940 format(5(es26.17, 1x))
  950 format(es26.17)

contains

  ! Four-point rows in (B.10) and (B.15).
  ! Expand each ratio after dropping its exactly vanishing Taylor terms.
  ! For this design 9*u <= 0.282; 18 terms suffice in double precision.
  subroutine glsrows(d, l, w0, w1)
    integer :: n
    real(dp), intent(in) :: d, l
    real(dp), intent(out) :: w0(4), w1(4)
    real(dp) :: u, t, r2, r3
    real(dp) :: a, b, na, da, nb, db
    u = 0.5_dp*(d/l)**2
    t = 1.0_dp
    na = 0.0_dp
    da = 0.0_dp
    nb = 0.0_dp
    db = 0.0_dp
    do n = 1, 18
      t = -t*u/n
      r2 = 4.0_dp**n
      r3 = 9.0_dp**n
      na = na-r2*t
      if (n >= 2) then
        da = da+(r3-1.0_dp-2.0_dp*r2)*t
        nb = nb+(2.0_dp*r2-8.0_dp)*t
      end if
      if (n >= 3) db = db+(6.0_dp*r2-15.0_dp-r3)*t
    end do
    a = na/(2.0_dp*da)
    b = nb/db
    w0 = [a, 0.5_dp-a, 0.5_dp-a, a]
    w1 = [-b, 3.0_dp*b-2.0_dp, 2.0_dp-3.0_dp*b, b]
  end subroutine glsrows

  ! Each interior face contributes one oriented difference.
  ! At a boundary, the available difference supplies both slope terms.
  subroutine neighbor(nx, ny, x0, y0, xobs, yobs, zobs, tp, np, xg, wg, w)
    integer, intent(in) :: nx, ny, np
    integer :: ix, iy
    real(dp), intent(in) :: x0, y0, xobs, yobs, zobs, tp
    real(dp) :: sx, sy, x, y, f
    real(dp), intent(in) :: xg(np), wg(np)
    real(dp), intent(out) :: w(nx, ny)
    real(dp) :: qx(nx, ny), qy(nx, ny), qxy(nx, ny), dk(nx, ny)
    call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg, wg, np, w, qx, qy, qxy)
    sx = 2.0_dp*x0/nx
    sy = 2.0_dp*y0/ny
    do iy = 1, ny
      y = -y0+(iy-0.5_dp)*sy
      do ix = 1, nx
        x = -x0+(ix-0.5_dp)*sx
        dk(ix, iy) = sx*sy*thermal_kernel(xobs, yobs, zobs, tp, x, y)/32.0_dp
      end do
    end do
    do iy = 1, ny
      do ix = 1, nx-1
        f = (qx(ix, iy)+qx(ix+1, iy))/4.0_dp+dk(ix, iy)-dk(ix+1, iy)
        if (ix == 1) f = f+qx(1, iy)/4.0_dp-dk(1, iy)
        if (ix == nx-1) f = f+qx(nx, iy)/4.0_dp+dk(nx, iy)
        w(ix, iy) = w(ix, iy)-f
        w(ix+1, iy) = w(ix+1, iy)+f
      end do
    end do
    do iy = 1, ny-1
      do ix = 1, nx
        f = (qy(ix, iy)+qy(ix, iy+1))/4.0_dp+dk(ix, iy)-dk(ix, iy+1)
        if (iy == 1) f = f+qy(ix, 1)/4.0_dp-dk(ix, 1)
        if (iy == ny-1) f = f+qy(ix, ny)/4.0_dp+dk(ix, ny)
        w(ix, iy) = w(ix, iy)-f
        w(ix, iy+1) = w(ix, iy+1)+f
      end do
    end do
  end subroutine neighbor

  subroutine qglobal(q, xobs, yobs, zobs, tp, xg, wg, np)
    integer, intent(in) :: np
    integer :: k, l, i
    real(dp), intent(out) :: q(6)
    real(dp), intent(in) :: xobs, yobs, zobs, tp, xg(np), wg(np)
    real(dp) :: xi, eta, wx, wy, akv
    do i = 1, 6
      q(i) = 0.0_dp
    end do
    do k = 1, np
      xi = xg(k)
      wx = wg(k)
      do l = 1, np
        eta = 0.5_dp*xg(l)
        wy = 0.5_dp*wg(l)
        akv = thermal_kernel(xobs, yobs, zobs, tp, xi, eta)
        q(1) = q(1)+wx*wy*akv
        q(2) = q(2)+wx*wy*akv*xi
        q(3) = q(3)+wx*wy*akv*eta
        q(4) = q(4)+wx*wy*akv*xi*xi
        q(5) = q(5)+wx*wy*akv*xi*eta
        q(6) = q(6)+wx*wy*akv*eta*eta
      end do
    end do
  end subroutine qglobal

  real(dp) function thtrue(xobs, yobs, zobs, tp, omega, xg, wg, np)
    integer, intent(in) :: np
    integer :: k, l
    real(dp), intent(in) :: xobs, yobs, zobs, tp, omega, xg(np), wg(np)
    real(dp) :: xi, eta, wx, wy, s, f
    s = 0.0_dp
    do k = 1, np
      xi = xg(k)
      wx = wg(k)
      do l = 1, np
        eta = 0.5_dp*xg(l)
        wy = 0.5_dp*wg(l)
        f = exp(-(xi*xi+eta*eta)/omega**2)
        s = s+wx*wy*thermal_kernel(xobs, yobs, zobs, tp, xi, eta)*f
      end do
    end do
    thtrue = s
  end function thtrue

  real(dp) function vwin(w, xn, yn, pid, m, lx, ly, sig2)
    integer, intent(in) :: m, pid(m)
    integer :: i, j
    real(dp), intent(in) :: w(m), xn(m), yn(m), lx, ly, sig2
    real(dp) :: s, dx, dy
    s = 0.0_dp
    do i = 1, m
      do j = 1, m
        if (pid(i) == pid(j)) then
          dx = xn(i)-xn(j)
          dy = yn(i)-yn(j)
          s = s+w(i)*w(j)*sig2*gaussian_correlation(dx, dy, lx, ly)
        end if
      end do
    end do
    vwin = s
  end function vwin

  real(dp) function pcov(b, vt, vh, z)
    real(dp), intent(in) :: b, vt, vh, z
    real(dp) :: h, sd
    sd = sqrt(vt)
    h = z*sqrt(vh)
    pcov = normal_cdf((h-b)/sd)-normal_cdf((-h-b)/sd)
  end function pcov

end program bench
