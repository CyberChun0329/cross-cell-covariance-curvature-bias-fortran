! Program 12: three-patch SiC comparison (paper Sec. 5.3)
! Self-consistent synthetic patches:
! P1 [-1.0,-0.2] x [-0.4,0.4]
! P2 [ 0.1, 0.7] x [-0.3,0.3]
! P3 [ 0.5, 1.0] x [ 0.3,0.5]
! Bounding rectangle [-1.0,1.0] x [-0.4,0.5].
! Each patch: 5x5 cells, m=4; total M=1200.
! Single patch: 15x5 cells, m=4; M=1200.

program sic_patches
  use thermal_numerics, only: dp, cell_basis_integrals, gauss_legendre, gaussian_correlation, thermal_kernel
  implicit none (type, external)

  integer, parameter :: maxc = 128
  integer, parameter :: maxm = 1200
  integer, parameter :: maxq = 200
  integer :: nx, ny, ms, np, m, i, j, k, l, ic, ip, p, ia
  real(dp) :: xobs, yobs, zobs, tp, sig2, lx, ly
  real(dp) :: xa(3), xb(3), ya(3), yb(3)
  real(dp) :: bc(4)
  real(dp) :: xc(maxc), yc(maxc), hxc(maxc), hyc(maxc)
  real(dp) :: q0(maxc), q1x(maxc), q1y(maxc), qxy(maxc)
  real(dp) :: pid(maxc)
  real(dp) :: xn(maxm), yn(maxm), pn(maxm)
  real(dp) :: wt(maxm)
  real(dp) :: xg(maxq), wg(maxq)
  real(dp) :: tht, thm, ths, biasm, biass
  real(dp) :: vin, vcr, vs, vinl(3), vcrl(3)
  real(dp) :: d2, d12, z1, z2, s0, s1, s2, s12, b0, b1, b2, b3, fv

  900 format(a24, 1pd24.16)
  910 format(1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14)

  xobs = 0.1_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  sig2 = 1.0e-2_dp
  ! Full-patch reference. cell_basis_integrals uses its own 20-point rule.
  np = 80

  xa(1) = -1.0_dp
  xb(1) = -0.2_dp
  ya(1) = -0.4_dp
  yb(1) = 0.4_dp
  xa(2) = 0.1_dp
  xb(2) = 0.7_dp
  ya(2) = -0.3_dp
  yb(2) = 0.3_dp
  xa(3) = 0.5_dp
  xb(3) = 1.0_dp
  ya(3) = 0.3_dp
  yb(3) = 0.5_dp
  bc(1) = -1.0_dp
  bc(2) = 1.0_dp
  bc(3) = -0.4_dp
  bc(4) = 0.5_dp

  nx = 5
  ny = 5
  ms = 4
  call gauss_legendre(np, xg, wg)

  ! multi-patch
  ic = 0
  m = 0
  tht = 0.0_dp
  do p = 1, 3
    tht = tht+theta(xa(p), xb(p), ya(p), yb(p), xobs, yobs, zobs, tp, xg, wg, np)
    do j = 1, ny
      do i = 1, nx
        ic = ic+1
        hxc(ic) = (xb(p)-xa(p))/real(nx, dp)
        hyc(ic) = (yb(p)-ya(p))/real(ny, dp)
        xc(ic) = xa(p)+(real(i, dp)-0.5_dp)*hxc(ic)
        yc(ic) = ya(p)+(real(j, dp)-0.5_dp)*hyc(ic)
        pid(ic) = real(p, dp)
        call cell_basis_integrals(xa(p)+real(i-1, dp)*hxc(ic), xa(p)+real(i, dp)*hxc(ic), ya(p)+real(j-1, dp)*hyc(ic), &
          ya(p)+real(j, dp)*hyc(ic), 0.1_dp, q0(ic), q1x(ic), q1y(ic), qxy(ic))
        do k = 1, ms
          z1 = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
          do l = 1, ms
            z2 = -1.0_dp+(2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp)
            m = m+1
            xn(m) = xc(ic)+0.5_dp*hxc(ic)*z1
            yn(m) = yc(ic)+0.5_dp*hyc(ic)*z2
            pn(m) = real(p, dp)
          end do
        end do
      end do
    end do
  end do

  d2 = (real(ms*ms, dp)-1.0_dp)/3.0_dp
  d12 = (real(ms*ms, dp)-1.0_dp)**2/(9.0_dp*real(ms*ms, dp))
  do ic = 1, 75
    do k = 1, ms
      z1 = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
      do l = 1, ms
        z2 = -1.0_dp+(2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp)
        ip = (ic-1)*ms*ms+(k-1)*ms+l
        wt(ip) = q0(ic)/real(ms*ms, dp)+q1x(ic)/d2*z1+ q1y(ic)/d2*z2+qxy(ic)/d12*z1*z2
      end do
    end do
  end do

  thm = 0.0_dp
  do ic = 1, 75
    thm = thm+q0(ic)
  end do
  biasm = thm-tht
  if (.not. (abs(biasm) < 1.0e-12_dp)) then
    write(*, *) 'Constant-patch reproduction failed.'
    error stop 1
  end if

  lx = 0.25_dp
  ly = 0.25_dp
  call vardec(wt, xn, yn, pn, m, lx, ly, sig2, vin, vcr)

  ! store multi-patch decomposition for Section 5.3 and Appendix E.3
  do ia = 1, 3
    if (ia == 1) lx = 0.10_dp
    if (ia == 2) lx = 0.25_dp
    if (ia == 3) lx = 0.50_dp
    ly = lx
    call vardec(wt, xn, yn, pn, m, lx, ly, sig2, vinl(ia), vcrl(ia))
  end do

  ! single bounding
  nx = 15
  ny = 5
  ic = 0
  m = 0
  do j = 1, ny
    do i = 1, nx
      ic = ic+1
      hxc(ic) = (bc(2)-bc(1))/real(nx, dp)
      hyc(ic) = (bc(4)-bc(3))/real(ny, dp)
      xc(ic) = bc(1)+(real(i, dp)-0.5_dp)*hxc(ic)
      yc(ic) = bc(3)+(real(j, dp)-0.5_dp)*hyc(ic)
      pid(ic) = 1.0_dp
      call cell_basis_integrals(bc(1)+real(i-1, dp)*hxc(ic), bc(1)+real(i, dp)*hxc(ic), bc(3)+real(j-1, dp)*hyc(ic), &
        bc(3)+real(j, dp)*hyc(ic), 0.1_dp, q0(ic), q1x(ic), q1y(ic), qxy(ic))
      do k = 1, ms
        z1 = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
        do l = 1, ms
          z2 = -1.0_dp+(2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp)
          m = m+1
          xn(m) = xc(ic)+0.5_dp*hxc(ic)*z1
          yn(m) = yc(ic)+0.5_dp*hyc(ic)*z2
          pn(m) = 1.0_dp
        end do
      end do
    end do
  end do

  ! fit single-patch profile per cell (1 inside any patch, 0 outside)
  ths = 0.0_dp
  do ic = 1, 75
    s0 = 0.0_dp
    s1 = 0.0_dp
    s2 = 0.0_dp
    s12 = 0.0_dp
    do k = 1, ms
      z1 = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
      do l = 1, ms
        z2 = -1.0_dp+(2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp)
        fv = inpatch(xc(ic)+0.5_dp*hxc(ic)*z1, yc(ic)+0.5_dp*hyc(ic)*z2)
        s0 = s0+fv
        s1 = s1+fv*z1
        s2 = s2+fv*z2
        s12 = s12+fv*z1*z2
      end do
    end do
    b0 = s0/real(ms*ms, dp)
    b1 = s1/d2
    b2 = s2/d2
    b3 = s12/d12
    ths = ths+b0*q0(ic)+b1*q1x(ic)+b2*q1y(ic)+b3*qxy(ic)
    do k = 1, ms
      z1 = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
      do l = 1, ms
        z2 = -1.0_dp+(2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp)
        ip = (ic-1)*ms*ms+(k-1)*ms+l
        wt(ip) = q0(ic)/real(ms*ms, dp) +q1x(ic)/d2*z1 +q1y(ic)/d2*z2 +qxy(ic)/d12*z1*z2
      end do
    end do
  end do
  biass = ths-tht

  ! single-patch variance: all cells one region
  ! the preceding l-loop leaves LX, LY at 0.50; reset them
  lx = 0.25_dp
  ly = 0.25_dp
  call varfull(wt, xn, yn, 1200, lx, ly, sig2, vs)

  write(*, *) '=============================================='
  write(*, *) 'Section 5.3: three-patch comparison, l=0.25'
  write(*, *) 'Full-patch order per axis', np
  write(*, 900) 'Reference deficit', tht
  write(*, *) 'variant: bias true_var true_MSE reported_var'
  write(*, *) 'single bounding'
  write(*, 910) biass, vs, biass*biass+vs, vs
  write(*, *) 'multi retained'
  write(*, 910) biasm, vin+vcr, biasm*biasm+vin+vcr, vin+vcr
  write(*, *) 'multi ignored'
  write(*, 910) biasm, vin+vcr, biasm*biasm+vin+vcr, vin

  write(*, *) '=============================================='
  write(*, *) 'Section 5.3: within/cross/total'
  write(*, *) 'l within cross total'
  do ia = 1, 3
    if (ia == 1) lx = 0.10_dp
    if (ia == 2) lx = 0.25_dp
    if (ia == 3) lx = 0.50_dp
    ly = lx
    write(*, 910) lx, vinl(ia), vcrl(ia), vinl(ia)+vcrl(ia)
  end do
  write(*, *) '=============================================='

contains

  real(dp) function theta(xa, xb, ya, yb, xobs, yobs, zobs, tp, xg, wg, np)
    integer, intent(in) :: np
    integer :: k, l
    real(dp), intent(in) :: xa, xb, ya, yb, xobs, yobs, zobs, tp
    real(dp), intent(in) :: xg(np), wg(np)
    real(dp) :: xi, eta, wx, wy, s
    s = 0.0_dp
    do k = 1, np
      xi = 0.5_dp*((xb+xa)+(xb-xa)*xg(k))
      wx = 0.5_dp*(xb-xa)*wg(k)
      do l = 1, np
        eta = 0.5_dp*((yb+ya)+(yb-ya)*xg(l))
        wy = 0.5_dp*(yb-ya)*wg(l)
        s = s+wx*wy*thermal_kernel(xobs, yobs, zobs, tp, xi, eta)
      end do
    end do
    theta = s
  end function theta

  real(dp) function inpatch(x, y)
    real(dp), intent(in) :: x, y
    inpatch = 0.0_dp
    if (x >= -1.0_dp .and. x <= -0.2_dp .and. y >= -0.4_dp .and. y <= 0.4_dp) inpatch = 1.0_dp
    if (x >= 0.1_dp .and. x <= 0.7_dp .and. y >= -0.3_dp .and. y <= 0.3_dp) inpatch = 1.0_dp
    if (x >= 0.5_dp .and. x <= 1.0_dp .and. y >= 0.3_dp .and. y <= 0.5_dp) inpatch = 1.0_dp
  end function inpatch

  ! Ordered site pairs, with and without patch labels.
  subroutine vardec(wt, xn, yn, pn, m, lx, ly, sig2, vin, vcr)
    integer, intent(in) :: m
    integer :: i, j
    real(dp), intent(in) :: wt(m), xn(m), yn(m), pn(m), lx, ly, sig2
    real(dp), intent(out) :: vin, vcr
    real(dp) :: dx, dy
    vin = 0.0_dp
    vcr = 0.0_dp
    do i = 1, m
      do j = 1, m
        dx = xn(i)-xn(j)
        dy = yn(i)-yn(j)
        if (pn(i) == pn(j)) then
          vin = vin+wt(i)*wt(j)*sig2*gaussian_correlation(dx, dy, lx, ly)
        else
          vcr = vcr+wt(i)*wt(j)*sig2*gaussian_correlation(dx, dy, lx, ly)
        end if
      end do
    end do
  end subroutine vardec

  subroutine varfull(wt, xn, yn, m, lx, ly, sig2, v)
    integer, intent(in) :: m
    integer :: i, j
    real(dp), intent(in) :: wt(m), xn(m), yn(m), lx, ly, sig2
    real(dp), intent(out) :: v
    real(dp) :: dx, dy
    v = 0.0_dp
    do i = 1, m
      do j = 1, m
        dx = xn(i)-xn(j)
        dy = yn(i)-yn(j)
        v = v+wt(i)*wt(j)*sig2*gaussian_correlation(dx, dy, lx, ly)
      end do
    end do
  end subroutine varfull

end program sic_patches
