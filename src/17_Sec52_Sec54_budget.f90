! Program 17: GaN budget enumeration and displaced PCB contrast power
! Section 5.2.3 enumerates 42 ordered triples Nx*Ny*m^2=1200, m>=2.
! Each half-width uses z*SD+B with B=min(B_safe,B_proj) at F=8.
! Sections 5.4.3-5.4.5 use the displaced matched-steady profiles, iid
! readings on independent maps, known sigma, and the same local OLS weights.
! For F=14, B_Delta is the floating-point estimate of Eq. (B.7)
! with 14 Gauss-Legendre points per axis in each cell quadrant.
! P1 uses q=z for the fitted null. P2 uses q_add=z+B_Delta/s.
! P3 uses q_star, the Eq. (77a) root for r=B_Delta/s. P2 and P3
! address the physical null with the same numerical bias bound.
! The sensitivity rows repeat two grids with known sigma=0.408.
! The program returns nonzero if a numerical check fails.

program sec52
  use thermal_numerics, only: dp, cell_moments, curvature_bounds, gauss_legendre, normal_cdf_erfc, &
                             read_pcb_amplitudes, thermal_kernel, &
                             xo => obs_x, yo => obs_y, zo => obs_z, tp => hold_time
  implicit none (type, external)
  real(dp) :: concentric_amplitude, displaced_amplitude
  integer, parameter :: maxc = 2000
  integer :: nx, ny, ms, i, nd, ndiv, ib, nt, jd, id, ir, ifail
  integer, parameter :: pcbnx(6) = [15, 23, 27, 30, 23, 30]
  integer, parameter :: pcbny(6) = [5, 12, 14, 15, 12, 15]
  integer :: divs(64)
  real(dp) :: zz, sig, hx, hy
  real(dp) :: xc(maxc), yc(maxc), q(maxc, 4)
  real(dp) :: xg(200), wg(200), xg80(200), wg80(200)
  real(dp) :: al(120), be(120), tm(120), hw(120), hws(120)
  real(dp) :: bsa(120), bpj(120), bb(120), sd(120), var(120)
  real(dp) :: sumw2, bs, bp, best, tht, thh, bias, dv, db
  real(dp) :: rx(3), ry(3), rm(3), vx(3), bx(3)
  real(dp) :: s, bpd, r, qadd, qstar, p1, p2, p3, size3
  real(dp), parameter :: pcbsig(6) = [0.4_dp, 0.4_dp, 0.4_dp, 0.4_dp, 0.408_dp, 0.408_dp]
  real(dp), parameter :: refb(6) = [3.452e-4_dp, 6.792e-5_dp, 4.723e-5_dp, 3.860e-5_dp, 6.792e-5_dp, 3.860e-5_dp]
  real(dp), parameter :: tolb(6) = [5.0e-8_dp, 5.0e-9_dp, 5.0e-9_dp, 5.0e-9_dp, 5.0e-9_dp, 5.0e-9_dp]
  real(dp), parameter :: refq(6) = [2.0075_dp, 1.9669_dp, 1.9645_dp, 1.9636_dp, 1.9666_dp, 1.9635_dp]
  real(dp), parameter :: ref1(6) = [31.92_dp, 81.47_dp, 91.65_dp, 95.41_dp, 79.94_dp, 94.68_dp]
  real(dp), parameter :: ref2(6) = [24.42_dp, 79.15_dp, 90.55_dp, 94.79_dp, 77.55_dp, 94.00_dp]
  real(dp), parameter :: ref3(6) = [30.23_dp, 81.29_dp, 91.58_dp, 95.38_dp, 79.75_dp, 94.64_dp]

  900 format(a24, 2x, 1pd22.14)
  910 format(3i5, 1x, 1pd11.4, 1x, 1pd11.4, 1x, 1pd11.4, 1x, 1pd11.4, 1x, 1pd11.4, 1x, 1pd11.4)
  920 format(4x, 'NX   NY    m     B_safe      B_proj       B   ', '     variance      SD        half')
  930 format(3i4, i7, f7.3, 2(1x, 1pd13.6), 0p, 3(1x, f9.6), 3(1x, f10.5))
  945 format(4x, 3i4, 1x, 1pd12.5, 1x, 1pd12.5, 2x, 1pd12.5, 1x, 1pd12.5)

  ! The amplitude file and the fixed reporting targets belong to this geometry.
  if (any([xo,yo,zo,tp] /= [0.5_dp,0.0_dp,0.5_dp,10.0_dp])) &
      error stop "Budget and PCB reference geometry mismatch."
  zz = 1.959963984540054_dp
  sig = 0.37_dp
  ifail = 0

  write(*, *) '=============================================='
  write(*, *) 'Program 17: enumeration and calibration'
  write(*, *) '=============================================='

  call gauss_legendre(20, xg, wg)
  call read_pcb_amplitudes(concentric_amplitude, displaced_amplitude)
  call gauss_legendre(80, xg80, wg80)
  tht = thtrue(xo, yo, zo, tp, 0.5_dp, xg80, wg80, 80)
  write(*, 900) 'Theta_true (80 pt)', tht

  ! stage 1: single grid (15,5,4)
  write(*, *) '--- stage 1: single grid (15,5,4) ---'
  nx = 15
  ny = 5
  ms = 4
  call cell_moments(nx, ny, xc, yc, q, hx, hy, 20, xg, wg)
  call curvature_bounds(nx, ny, ms, hx, hy, xc, yc, q, xo, yo, zo, tp, 8.0_dp, 20, bs, bp)
  call olsvar(nx, ny, ms, q, sumw2)
  dv = (bp-1.97244242990706e-4_dp)/1.97244242990706e-4_dp
  db = (bs-5.72755492913254e-3_dp)/5.72755492913254e-3_dp
  write(*, 900) 'B_safe  (15,5,4)', bs
  write(*, 900) 'B_proj  (15,5,4)', bp
  write(*, 900) 'rel.dev  B_safe', db
  write(*, 900) 'rel.dev  B_proj', dv
  write(*, 900) 'S = sum w_i^2', sumw2
  write(*, 900) 'variance  sigma^2 S', sig*sig*sumw2
  if (abs(dv) < 1.0e-10_dp .and. abs(db) < 1.0e-10_dp) then
    write(*, *) 'stage 1 check : PASS'
  else
    write(*, *) 'stage 1 check : FAIL'
    ifail = ifail+1
  end if

  ! stage 2: the 42 ordered triples
  write(*, *) '--- stage 2: enumeration, M=1200, m>=2 ---'
  nt = 0
  do ms = 2, 40
    i = ms*ms
    if (mod(1200, i) /= 0) cycle
    nd = 1200/i
    call factors(nd, divs, ndiv)
    do id = 1, ndiv
      nt = nt+1
      al(nt) = real(divs(id), dp)
      be(nt) = real(nd/divs(id), dp)
      tm(nt) = real(ms, dp)
    end do
  end do
  write(*, *) 'ordered triples with M=1200 and m>=2 :', nt
  if (nt /= 42) then
    write(*, *) 'stage 2 count check : FAIL'
    ifail = ifail+1
  else
    write(*, *) 'stage 2 count check : PASS'
  end if

  do i = 1, nt
    nx = int(al(i))
    ny = int(be(i))
    ms = int(tm(i))
    call cell_moments(nx, ny, xc, yc, q, hx, hy, 20, xg, wg)
    call olsvar(nx, ny, ms, q, sumw2)
    call curvature_bounds(nx, ny, ms, hx, hy, xc, yc, q, xo, yo, zo, tp, 8.0_dp, 20, bs, bp)
    bsa(i) = bs
    bpj(i) = bp
    bb(i) = min(bs, bp)
    var(i) = sig*sig*sumw2
    sd(i) = sqrt(var(i))
    hw(i) = zz*sd(i)+bb(i)
  end do

  write(*, 920)
  do i = 1, nt
    write(*, 910) int(al(i)), int(be(i)), int(tm(i)), bsa(i), bpj(i), bb(i), var(i), sd(i), hw(i)
    hws(i) = hw(i)
  end do

  write(*, *) 'four smallest half-widths'
  do jd = 1, 4
    best = 1.0e30_dp
    ib = 0
    do i = 1, nt
      if (hws(i) < best) then
        best = hws(i)
        ib = i
      end if
    end do
    if (ib == 0) cycle
    write(*, 910) int(al(ib)), int(be(ib)), int(tm(ib)), bsa(ib), bpj(ib), bb(ib), var(ib), sd(ib), hws(ib)
    hws(ib) = 1.0e30_dp
  end do

  ! stage 2b: reference designs of 5.2.3
  rx(1) = 12.0_dp
  ry(1) = 4.0_dp
  rm(1) = 5.0_dp
  rx(2) = 15.0_dp
  ry(2) = 5.0_dp
  rm(2) = 4.0_dp
  rx(3) = 20.0_dp
  ry(3) = 15.0_dp
  rm(3) = 2.0_dp
  vx(1) = 1.02948e-6_dp
  vx(2) = 1.02950e-6_dp
  vx(3) = 1.02957e-6_dp
  bx(1) = 1.36e-5_dp
  bx(2) = 1.45e-5_dp
  bx(3) = 8.46e-6_dp
  write(*, *) 'check of the three reference designs, 5.2.3'
  write(*, *) '  NX  NY   m      variance      paper       ', '|bias|       paper'
  do ir = 1, 3
    nx = int(rx(ir))
    ny = int(ry(ir))
    ms = int(rm(ir))
    call cell_moments(nx, ny, xc, yc, q, hx, hy, 20, xg, wg)
    call olsvar(nx, ny, ms, q, sumw2)
    var(ir) = sig*sig*sumw2
    call olsth(nx, ny, ms, hx, hy, xc, yc, q, 0.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, thh)
    bias = abs(thh-tht)
    dv = (var(ir)-vx(ir))/vx(ir)
    db = (bias-bx(ir))/bx(ir)
    write(*, 945) nx, ny, ms, var(ir), vx(ir), bias, bx(ir)
    if (abs(dv) < 2.0e-5_dp .and. abs(db) < 1.5e-2_dp) then
      write(*, *) '  check : PASS'
    else
      write(*, *) '  check : FAIL', dv, db
      ifail = ifail+1
    end if
  end do

  ! stage 3: displaced PCB contrast
  write(*, *) '--- stage 3: displaced PCB contrast power ---'
  write(*, *) 'M is the number of sites per profile; powers in %'
  write(*, *) 'P1: nominal, P2: additive, P3: Eq. (77a) calibrated'
  write(*, *) 'q_nominal =', zz, '   B_Delta: floating-point estimate'
  write(*, *) '  Nx  Ny   m      M  sigma             s', '       B_Delta         r     q_add    q_star', &
    '         P1         P2         P3'
  do ir = 1, 6
    nx = pcbnx(ir)
    ny = pcbny(ir)
    ms = 4
    call line(nx, ny, ms, pcbsig(ir), s, bpd, r, qadd, qstar, p1, p2, p3, size3)
    write(*, 930) nx, ny, ms, nx*ny*ms*ms, pcbsig(ir), s, bpd, r, qadd, qstar, p1, p2, p3
    call check_near('B_Delta', bpd, refb(ir), tolb(ir), ifail)
    call check_near('q_star', qstar, refq(ir), 6.0e-5_dp, ifail)
    call check_near('q_star null rejection probability', size3, 0.05_dp, 1.0e-12_dp, ifail)
    ! Verify actual rounding to hundredths of a percentage point.
    call check_near('P1 nominal power', anint(100*p1), anint(100*ref1(ir)), 0.0_dp, ifail)
    call check_near('P2 additive power', anint(100*p2), anint(100*ref2(ir)), 0.0_dp, ifail)
    call check_near('P3 calibrated power', anint(100*p3), anint(100*ref3(ir)), 0.0_dp, ifail)
  end do

  write(*, *) '=============================================='
  if (ifail /= 0) then
    write(*, *) 'FAILED CHECKS:', ifail
    error stop 1
  end if
  write(*, *) 'ALL CHECKS: PASS'

contains

  ! Report and count deviations from a numerical reference.
  subroutine check_near(label, value, ref, tol, ifail)
    character(len = *), intent(in) :: label
    real(dp), intent(in) :: value, ref, tol
    integer, intent(inout) :: ifail
    if (abs(value-ref) <= tol) then
      write(*, *) '  ', label, ': PASS'
    else
      write(*, *) '  ', label, ': FAIL; value, reference, tolerance', value, ref, tol
      ifail = ifail+1
    end if
  end subroutine check_near

  ! One contrast grid and one known noise SD.
  subroutine line(nx, ny, ms, sig, s, bpd, r, qadd, qstar, p1, p2, p3, size3)
    integer, intent(in) :: nx, ny, ms
    real(dp), intent(in) :: sig
    real(dp) :: hx, hy, sumw2, bs
    real(dp), intent(out) :: s, bpd, r, qadd, qstar, p1, p2, p3, size3
    real(dp) :: mu, tha, thb
    real(dp) :: xc(2000), yc(2000), q(2000, 4), xg(20), wg(20)
    real(dp), parameter :: zz = 1.959963984540054_dp
    real(dp) :: lambda
    call gauss_legendre(20, xg, wg)
    call cell_moments(nx, ny, xc, yc, q, hx, hy, 20, xg, wg)
    call olsvar(nx, ny, ms, q, sumw2)
    call curvature_bounds(nx, ny, ms, hx, hy, xc, yc, q, xo, yo, zo, tp, 14.0_dp, 14, bs, bpd)
    s = sqrt(2.0_dp*sig*sig*sumw2)
    r = bpd/s
    call olsth(nx, ny, ms, hx, hy, xc, yc, q, 0.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, tha)
    call olsth(nx, ny, ms, hx, hy, xc, yc, q, 0.1_dp, 0.0_dp, 0.55_dp, displaced_amplitude, thb)
    mu = tha-thb
    lambda = abs(mu)/s
    qadd = zz+r
    qstar = qcal(r, 0.05_dp, qadd)
    size3 = normal_cdf_erfc(r-qstar)+normal_cdf_erfc(-r-qstar)
    p1 = 100.0_dp*(normal_cdf_erfc(lambda-zz)+normal_cdf_erfc(-lambda-zz))
    p2 = 100.0_dp*(normal_cdf_erfc(lambda-qadd)+normal_cdf_erfc(-lambda-qadd))
    p3 = 100.0_dp*(normal_cdf_erfc(lambda-qstar)+normal_cdf_erfc(-lambda-qstar))
  end subroutine line

  ! Sum of squared bilinear OLS weights (Eq. 30)
  subroutine olsvar(nx, ny, ms, q, sumw2)
    integer, intent(in) :: nx, ny, ms
    integer :: i, k, l
    real(dp), intent(in) :: q(:, :)
    real(dp), intent(out) :: sumw2
    real(dp) :: d2, d12, z(40), w, zk, zl
    d2 = real(ms*ms-1, dp)/3.0_dp
    d12 = real(ms*ms-1, dp)**2/(9.0_dp*real(ms*ms, dp))
    do k = 1, ms
      z(k) = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
    end do
    sumw2 = 0.0_dp
    do i = 1, nx*ny
      do k = 1, ms
        zk = z(k)
        do l = 1, ms
          zl = z(l)
          w = q(i, 1)/real(ms*ms, dp)+q(i, 2)/d2*zk+q(i, 3)/d2*zl +q(i, 4)/d12*zk*zl
          sumw2 = sumw2+w*w
        end do
      end do
    end do
  end subroutine olsvar

  ! Positive divisors of N
  subroutine factors(n, d, nd)
    integer, intent(in) :: n
    integer, intent(out) :: d(64), nd
    integer :: i
    nd = 0
    do i = 1, n
      if (mod(n, i) == 0 .and. nd < 64) then
        nd = nd+1
        d(nd) = i
      end if
    end do
  end subroutine factors

  ! Bisection for Phi(r-q)+Phi(-r-q)=alpha
  real(dp) function qcal(r, alpha, qadd)
    integer :: i
    real(dp), intent(in) :: r, alpha, qadd
    real(dp) :: a, b, c, f
    a = 0.0_dp
    b = qadd
    do i = 1, 60
      c = 0.5_dp*(a+b)
      f = normal_cdf_erfc(r-c)+normal_cdf_erfc(-r-c)-alpha
      if (f > 0.0_dp) then
        a = c
      else
        b = c
      end if
    end do
    qcal = 0.5_dp*(a+b)
  end function qcal

  ! OLS functional of amp*exp(-((x-ax)^2+(y-ay)^2)/aw^2)
  subroutine olsth(nx, ny, ms, hx, hy, xc, yc, q, ax, ay, aw, amp, thh)
    integer, intent(in) :: nx, ny, ms
    integer :: i, j, k, ii, jj
    real(dp), intent(in) :: hx, hy, ax, ay, aw, amp
    real(dp), intent(out) :: thh
    real(dp), intent(in) :: xc(nx*ny), yc(nx*ny), q(:, :)
    real(dp) :: d2, d12, z(40), b0, b1, b2, b3, fv
    real(dp) :: s0, s1, s2, s12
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
            fv = amp*exp(-((xc(k)+0.5_dp*hx*z(ii)-ax)**2 +(yc(k)+0.5_dp*hy*z(jj)-ay)**2)/aw**2)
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
  end subroutine olsth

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

end program sec52
