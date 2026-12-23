! Program 01 compares the time-integral and direct-kernel paths in Section 4.1.

module section41_paths
  use thermal_numerics, only: dp, erf_pair
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none (type, external)
  private
  public :: compare_paths

  real(dp), parameter :: pi = 3.14159265358979323846_dp
  real(dp), parameter :: x0 = 1.0_dp, y0 = 0.5_dp
  real(dp), parameter :: xobs = 0.5_dp, yobs = 0.0_dp, zobs = 0.5_dp, tp = 10.0_dp
  real(dp), parameter :: ea1 = 5.0e-11_dp, er1 = 5.0e-11_dp
  real(dp), parameter :: ea2 = 2.5e-12_dp, er2 = 2.5e-11_dp
  real(dp), parameter :: ovr = huge(1.0_dp), epm = epsilon(1.0_dp)
  integer, parameter :: lx_limit = 1000, ly_limit = 100, evaluation_limit = 200000

  type :: spatial_parameters
    real(dp) :: width
    real(dp) :: time
  end type spatial_parameters

  abstract interface
    function space_function(xi, eta, point) result(value)
      import :: dp, spatial_parameters
      real(dp), intent(in) :: xi, eta
      type(spatial_parameters), intent(in) :: point
      real(dp) :: value
    end function space_function
  end interface

  ! G7/K15 weights. Each paired weight applies to two symmetric nodes.
  real(dp), parameter :: wk(8) = [ &
      0.022935322010529224963732008058970_dp, 0.063092092629978553290700663189204_dp, &
      0.104790010322250183839876322541518_dp, 0.140653259715525918745189590510238_dp, &
      0.169004726639267902826583426598550_dp, 0.190350578064785409913256402421014_dp, &
      0.204432940075298892414161999234649_dp, 0.209482141084727828012999174891714_dp ]

contains

  subroutine compare_paths
    real(dp), parameter :: widths(3) = [0.25_dp, 0.5_dp, 1.0_dp]
    type(spatial_parameters) :: point
    real(dp) :: wx(lx_limit, 6), wy(ly_limit, 4), results(7, size(widths))
    real(dp) :: steady, steady_error, time_error_max, path1, path2, error1, error2, total_error1
    integer :: i, neval, ier

    write(*, *) '=============================================='
    write(*, *) 'THERMAL_DEFICIT_COORD: Path 1 vs Path 2'
    write(*, *) '=============================================='
    write(*, *) 'w  Th1  e1t  e1tot  Th2  e2  diff'

    ! Widths are independent; keep workspaces private and print in the original order.
    !$omp parallel do default(shared) private(point, wx, wy, steady, steady_error, time_error_max, &
    !$omp& path1, path2, error1, error2, total_error1, neval, ier) schedule(static)
    do i = 1, size(widths)
      point = spatial_parameters(widths(i), tp)
      call integrate_rectangle(steady_integrand, point, -x0, x0, -y0, y0, ea2, er2, lx_limit, ly_limit, &
                               evaluation_limit, steady, steady_error, neval, ier, wx, wy)
      if (ier /= 0) error stop 'Steady spatial integration did not converge.'

      time_error_max = 0.0_dp
      path1 = integrate_time(0.0_dp, tp, point, steady, time_error_max, wx, wy, error1)
      call integrate_rectangle(deficit_integrand, point, -x0, x0, -y0, y0, ea2, er2, lx_limit, ly_limit, &
                               evaluation_limit, path2, error2, neval, ier, wx, wy)
      if (ier /= 0) error stop 'Direct spatial integration did not converge.'
      total_error1 = error1 + tp*(steady_error + time_error_max)

      results(:, i) = [point%width, path1, error1, total_error1, path2, error2, path1 - path2]
    end do
    !$omp end parallel do
    do i = 1, size(widths)
      write(*, 910) results(:, i)
    end do
    write(*, *) '=============================================='
    910 format(1pd20.12, 2x, 1pd20.12, 2x, 1pd20.12, 2x, 1pd20.12, 2x, 1pd20.12, 2x, 1pd20.12, 2x, 1pd20.12)
  end subroutine compare_paths

  ! Steady-state integrand, Eq. (3).
  real(dp) function steady_integrand(xi, eta, point)
    real(dp), intent(in) :: xi, eta
    type(spatial_parameters), intent(in) :: point
    real(dp) :: r, f

    r = sqrt((xobs - xi)**2 + (yobs - eta)**2 + zobs**2)
    f = exp(-(xi*xi + eta*eta)/(point%width*point%width))
    steady_integrand = zobs/(2.0_dp*pi*r**3)*f
  end function steady_integrand

  ! Transient integrand, Eq. (5).
  real(dp) function transient_integrand(xi, eta, point)
    real(dp), intent(in) :: xi, eta
    type(spatial_parameters), intent(in) :: point
    real(dp) :: r, u, erf_value, erfc_value, f
    integer :: status

    r = sqrt((xobs - xi)**2 + (yobs - eta)**2 + zobs**2)
    u = r/(2.0_dp*sqrt(point%time))
    call erf_pair(u, erf_value, erfc_value, status)
    f = exp(-(xi*xi + eta*eta)/(point%width*point%width))
    transient_integrand = zobs/(2.0_dp*pi*r**3)*f*erfc_value &
                        + zobs/(2.0_dp*pi**1.5_dp*sqrt(point%time))*f/r**2*exp(-u*u)
  end function transient_integrand

  ! Direct pulsed-deficit kernel, Eq. (8).
  real(dp) function deficit_integrand(xi, eta, point)
    real(dp), intent(in) :: xi, eta
    type(spatial_parameters), intent(in) :: point
    real(dp) :: r, u, erf_value, erfc_value, f
    integer :: status

    r = sqrt((xobs - xi)**2 + (yobs - eta)**2 + zobs**2)
    u = r/(2.0_dp*sqrt(tp))
    call erf_pair(u, erf_value, erfc_value, status)
    f = exp(-(xi*xi + eta*eta)/(point%width*point%width))
    deficit_integrand = zobs/(2.0_dp*pi*r**3)*f &
                       *(tp*(erf_value - r/sqrt(pi*tp)*exp(-u*u)) + 0.5_dp*r*r*erfc_value)
  end function deficit_integrand

  ! Bisect the time panel with the largest estimated error until the sum meets the tolerance.
  real(dp) function integrate_time(a, b, point, steady, time_error_max, wx, wy, err)
    real(dp), intent(in) :: a, b, steady
    type(spatial_parameters), intent(in) :: point
    real(dp), intent(inout) :: time_error_max, wx(lx_limit, 6), wy(ly_limit, 4)
    real(dp), intent(out) :: err
    integer, parameter :: max_panels = 333
    real(dp) :: al(max_panels), bl(max_panels), rl(max_panels), el(max_panels)
    real(dp) :: total, midpoint, r1, r2, e1, e2
    integer :: n, i, ip

    n = 1
    al(1) = a
    bl(1) = b
    call time_panel(a, b, point, steady, time_error_max, wx, wy, rl(1), el(1))
    do
      total = 0.0_dp
      err = 0.0_dp
      do i = 1, n
        total = total + rl(i)
        err = err + el(i)
      end do
      if (err <= max(ea1, er1*abs(total))) exit
      if (n >= max_panels) error stop 'Time integration reached its panel limit.'

      ip = 1
      do i = 2, n
        if (el(i) > el(ip)) ip = i
      end do
      midpoint = 0.5_dp*(al(ip) + bl(ip))
      if (midpoint == al(ip) .or. midpoint == bl(ip)) error stop 'Time integration panel cannot be bisected.'
      call time_panel(al(ip), midpoint, point, steady, time_error_max, wx, wy, r1, e1)
      call time_panel(midpoint, bl(ip), point, steady, time_error_max, wx, wy, r2, e2)
      n = n + 1
      al(n) = midpoint
      bl(n) = bl(ip)
      rl(n) = r2
      el(n) = e2
      bl(ip) = midpoint
      rl(ip) = r1
      el(ip) = e1
    end do
    integrate_time = total
  end function integrate_time

  ! Evaluate one time panel using the steady-minus-transient integrand.
  subroutine time_panel(a, b, point, steady, time_error_max, wx, wy, r, e)
    real(dp), intent(in) :: a, b, steady
    type(spatial_parameters), intent(in) :: point
    real(dp), intent(inout) :: time_error_max, wx(lx_limit, 6), wy(ly_limit, 4)
    real(dp), intent(out) :: r, e
    type(spatial_parameters) :: transient_point
    real(dp) :: z(15), v(15), transient, transient_error, panel_abs
    integer :: i, neval, ier

    call kronrod_nodes(a, b, z, ier)
    if (ier /= 0) error stop 'Time integration panel cannot support the quadrature nodes.'
    transient_point%width = point%width
    do i = 1, 15
      transient_point%time = z(i)
      call integrate_rectangle(transient_integrand, transient_point, -x0, x0, -y0, y0, ea2, er2, lx_limit, ly_limit, &
                               evaluation_limit, transient, transient_error, neval, ier, wx, wy)
      if (ier /= 0) error stop 'Transient spatial integration did not converge.'
      time_error_max = max(time_error_max, transient_error)
      v(i) = steady - transient
    end do
    call kronrod_rule(v, a, b, r, e, panel_abs)
  end subroutine time_panel

  ! Integrate a rectangle with nested G7/K15 panels and a shared evaluation budget.
  ! The error estimate combines outer discretization and weighted inner errors.
  ! Status codes 1-5 represent subdivision, roundoff, node and evaluation limits.
  ! Codes 6-8 represent invalid inputs, nonfinite arithmetic or a budget imbalance.
  subroutine integrate_rectangle(f, point, a, b, c, d, ea, er, lx, ly, maxev, res, err, neval, ier, wx, wy)
    type(spatial_parameters), intent(in) :: point
    procedure(space_function) :: f
    integer, intent(in) :: lx, ly, maxev
    real(dp), intent(inout) :: wx(lx, 6), wy(ly, 4)
    integer, intent(out) :: neval, ier
    integer :: it, nlast
    real(dp), intent(in) :: a, b, c, d, ea, er
    real(dp), intent(out) :: res, err
    real(dp) :: len, r, e, ei, s, t, ay, ry, an, rn
    real(dp) :: fac, en, sn, ein
    res = 0.0_dp
    err = 0.0_dp
    neval = 0
    ier = 6
    if (maxev < 1) return
    if (.not. ieee_is_finite(a) .or. .not. ieee_is_finite(b)) return
    if (.not. ieee_is_finite(ea) .or. .not. ieee_is_finite(er)) return
    if (ea < 0.0_dp .or. er < 0.0_dp) return
    if (ea == 0.0_dp .and. er < 100.0_dp*epm) return
    if (.not. ieee_is_finite(c) .or. .not. ieee_is_finite(d)) return
    ier = 0
    if (a == b) return
    if (c == d) return
    len = abs(0.5_dp*b-0.5_dp*a)
    if (len > 0.5_dp*ovr) then
      ier = 6
      return
    end if
    len = 2.0_dp*len
    if (len == 0.0_dp) then
      ier = 3
      err = ovr
      return
    end if
    ! A cheap pilot: one outer panel, one inner panel at each node.
    ! If its combined indicator suffices, no recomputation is needed.
    call outer_panel(f, point, a, b, c, d, 0.0_dp, 0.0_dp, 1, ly, maxev, r, e, ei, s, neval, ier, wy)
    res = r
    if (e == ovr) then
      err = ovr
      return
    end if
    err = e+ei
    if (.not. ieee_is_finite(err)) then
      err = ovr
      ier = 7
      return
    end if
    if (ier /= 0) return
    t = error_tolerance(ea, er, res)
    if (err <= t) return
    if (t == 0.0_dp) then
      ier = 2
      return
    end if
    ay = 0.125_dp*bounded_ratio(t, len)
    ry = 0.0_dp
    if (s > 0.0_dp) ry = min(0.1_dp, 0.125_dp*bounded_ratio(t, s))
    ! Recompute if relative cancellation changes the global budget.
    do it = 1, 8
      if (ay == 0.0_dp .and. ry == 0.0_dp) then
        ier = 2
        return
      end if
      call refine_rectangle(f, point, a, b, c, d, ea, er, ay, ry, lx, ly, maxev, r, en, ein, sn, neval, ier, nlast, wx, wy)
      if (nlast > 0) then
        res = r
        err = en
        s = sn
      end if
      if (ier /= 8) return
      t = error_tolerance(ea, er, res)
      if (t == 0.0_dp) then
        ier = 2
        return
      end if
      fac = 0.1_dp
      if (ein > 0.0_dp) fac = min(fac, 0.125_dp*bounded_ratio(t, ein))
      an = 0.125_dp*bounded_ratio(t, len)
      rn = 0.0_dp
      if (s > 0.0_dp) rn = min(0.1_dp, 0.125_dp*bounded_ratio(t, s))
      ay = min(ay*fac, an)
      ry = min(ry*fac, rn)
    end do
    ier = 8
  end subroutine integrate_rectangle

  ! Outer adaptive driver. WX columns: left,right,result,outer error,
  ! propagated inner error, and quadrature of ABS(inner integral).
  ! Children replace a parent only after BOTH are completely evaluated.
  subroutine refine_rectangle(f, point, a, b, c, d, ea, er, ay, ry, lx, ly, maxev, res, err, ein, sabs, neval, ier, n, wx, wy)
    type(spatial_parameters), intent(in) :: point
    procedure(space_function) :: f
    integer, intent(in) :: lx, ly, maxev
    integer, intent(inout) :: neval
    integer, intent(out) :: ier, n
    integer :: j, k, j1, j2, ifail
    integer :: nr1, nr2
    real(dp), intent(in) :: a, b, c, d, ea, er, ay, ry
    real(dp), intent(out) :: res, err
    real(dp), intent(out) :: ein, sabs
    real(dp), intent(inout) :: wx(lx, 6), wy(ly, 4)
    real(dp) :: r, e, ei, s, eo, t, m, r1, r2, e1, e2, i1, i2
    real(dp) :: s1, s2, oldr, olde, newer, newr
    n = 0
    res = 0.0_dp
    err = ovr
    ein = 0.0_dp
    sabs = 0.0_dp
    nr1 = 0
    nr2 = 0
    call outer_panel(f, point, a, b, c, d, ay, ry, 0, ly, maxev, r, e, ei, s, neval, ier, wy)
    if (e == ovr) return
    ifail = ier
    n = 1
    wx(1, 1) = a
    wx(1, 2) = b
    wx(1, 3) = r
    wx(1, 4) = e
    wx(1, 5) = ei
    wx(1, 6) = s
    do
      call compensated_sum(n, wx(1:n, 3), res)
      call compensated_sum(n, wx(1:n, 4), eo)
      call compensated_sum(n, wx(1:n, 5), ein)
      call compensated_sum(n, wx(1:n, 6), sabs)
      err = eo+ein
      if (.not. ieee_is_finite(res) .or. .not. ieee_is_finite(err) .or. .not. ieee_is_finite(sabs)) then
        ier = 7
        err = ovr
        return
      end if
      ! A nonconverged inner solve is never silently reported as success.
      ier = ifail
      if (ier /= 0) return
      t = error_tolerance(ea, er, res)
      if (err <= t) return
      if (t == 0.0_dp) then
        ier = 2
        return
      end if
      if (ein > 0.25_dp*t) then
        ier = 8
        return
      end if
      if (eo <= roundoff_floor(sabs) .or. nr1 >= 6 .or. nr2 >= 20) then
        ier = 2
        return
      end if
      if (n >= lx) then
        ier = 1
        return
      end if
      k = 1
      do j = 2, n
        if (wx(j, 4) > wx(k, 4)) k = j
      end do
      m = 0.5_dp*wx(k, 1)+0.5_dp*wx(k, 2)
      if (m == wx(k, 1) .or. m == wx(k, 2)) then
        ier = 3
        return
      end if
      call outer_panel(f, point, wx(k, 1), m, c, d, ay, ry, 0, ly, maxev, r1, e1, i1, s1, neval, j1, wy)
      if (e1 == ovr) then
        ier = j1
        return
      end if
      call outer_panel(f, point, m, wx(k, 2), c, d, ay, ry, 0, ly, maxev, r2, e2, i2, s2, neval, j2, wy)
      if (e2 == ovr) then
        ier = j2
        return
      end if
      oldr = wx(k, 3)
      olde = wx(k, 4)
      newr = r1+r2
      newer = e1+e2
      if (abs(oldr-newr) <= 1.0e-5_dp*abs(newr) .and. newer >= 0.99_dp*olde) nr1 = nr1+1
      if (n > 10 .and. newer > olde) nr2 = nr2+1
      n = n+1
      wx(n, 1) = m
      wx(n, 2) = wx(k, 2)
      wx(n, 3) = r2
      wx(n, 4) = e2
      wx(n, 5) = i2
      wx(n, 6) = s2
      wx(k, 2) = m
      wx(k, 3) = r1
      wx(k, 4) = e1
      wx(k, 5) = i1
      wx(k, 6) = s1
      ifail = j1
      if (ifail == 0) ifail = j2
    end do
  end subroutine refine_rectangle

  ! One outer panel: adaptively evaluate its 15 inner integrals.
  ! The positive Kronrod weights propagate their error estimates.
  subroutine outer_panel(f, point, a, b, c, d, ay, ry, ipil, ly, maxev, r, e, ei, s, neval, ier, wy)
    type(spatial_parameters), intent(in) :: point
    procedure(space_function) :: f
    integer, intent(in) :: ipil, ly, maxev
    integer, intent(inout) :: neval
    integer, intent(out) :: ier
    integer :: j, jer, ifail
    real(dp), intent(in) :: a, b, c, d, ay, ry
    real(dp), intent(out) :: r, e, ei, s
    real(dp), intent(inout) :: wy(ly, 4)
    real(dp) :: z(15), v(15), u(15), rv, ev
    r = 0.0_dp
    e = ovr
    ei = 0.0_dp
    s = 0.0_dp
    call kronrod_nodes(a, b, z, ier)
    if (ier /= 0) return
    ifail = 0
    do j = 1, 15
      call integrate_inner(f, point, z(j), c, d, ay, ry, ipil, ly, maxev, rv, ev, neval, jer, wy)
      if (ev == ovr) then
        ier = jer
        return
      end if
      if (ifail == 0) ifail = jer
      v(j) = rv
      u(j) = ev
    end do
    call kronrod_rule(v, a, b, r, e, s)
    ei = abs(0.5_dp*b-0.5_dp*a)*kronrod_weight(u)
    ier = ifail
    if (.not. ieee_is_finite(r) .or. .not. ieee_is_finite(e) .or. .not. ieee_is_finite(ei) .or. .not. ieee_is_finite(s)) then
      r = 0.0_dp
      e = ovr
      ier = 7
    end if
  end subroutine outer_panel

  ! Inner adaptive driver.  WY columns: left,right,result,error.
  subroutine integrate_inner(f, point, x, a, b, ea, er, ipil, ly, maxev, res, err, neval, ier, wy)
    type(spatial_parameters), intent(in) :: point
    procedure(space_function) :: f
    integer, intent(in) :: ipil, ly, maxev
    integer, intent(inout) :: neval
    integer, intent(out) :: ier
    integer :: n, j, k, j1, j2, nr1, nr2
    real(dp), intent(in) :: x, a, b, ea, er
    real(dp), intent(out) :: res, err
    real(dp), intent(inout) :: wy(ly, 4)
    real(dp) :: r, e, s, t, m, r1, r2, e1, e2, s1, s2, oldr, olde
    real(dp) :: newr, newe
    res = 0.0_dp
    err = 0.0_dp
    ier = 0
    if (a == b) return
    call inner_panel(f, point, x, a, b, r, e, s, neval, maxev, ier)
    if (e == ovr) then
      err = ovr
      return
    end if
    res = r
    err = e
    if (ipil == 1) return
    t = error_tolerance(ea, er, res)
    if (err <= t) return
    if (err <= roundoff_floor(s)) then
      ier = 2
      return
    end if
    wy(1, 1) = a
    wy(1, 2) = b
    wy(1, 3) = r
    wy(1, 4) = e
    n = 1
    nr1 = 0
    nr2 = 0
    do
      if (nr1 >= 6 .or. nr2 >= 20) then
        ier = 2
        return
      end if
      if (n >= ly) then
        ier = 4
        return
      end if
      k = 1
      do j = 2, n
        if (wy(j, 4) > wy(k, 4)) k = j
      end do
      m = 0.5_dp*wy(k, 1)+0.5_dp*wy(k, 2)
      if (m == wy(k, 1) .or. m == wy(k, 2)) then
        ier = 3
        return
      end if
      call inner_panel(f, point, x, wy(k, 1), m, r1, e1, s1, neval, maxev, j1)
      if (e1 == ovr) then
        ier = j1
        ! The old partition remains a complete, usable approximation.
        return
      end if
      call inner_panel(f, point, x, m, wy(k, 2), r2, e2, s2, neval, maxev, j2)
      if (e2 == ovr) then
        ier = j2
        return
      end if
      oldr = wy(k, 3)
      olde = wy(k, 4)
      newr = r1+r2
      newe = e1+e2
      if (abs(oldr-newr) <= 1.0e-5_dp*abs(newr) .and. newe >= 0.99_dp*olde) nr1 = nr1+1
      if (n > 10 .and. newe > olde) nr2 = nr2+1
      n = n+1
      wy(n, 1) = m
      wy(n, 2) = wy(k, 2)
      wy(n, 3) = r2
      wy(n, 4) = e2
      wy(k, 2) = m
      wy(k, 3) = r1
      wy(k, 4) = e1
      call compensated_sum(n, wy(1:n, 3), res)
      call compensated_sum(n, wy(1:n, 4), err)
      if (.not. ieee_is_finite(res) .or. .not. ieee_is_finite(err)) then
        res = 0.0_dp
        err = ovr
        ier = 7
        return
      end if
      t = error_tolerance(ea, er, res)
      if (err <= t) return
    end do
  end subroutine integrate_inner

  ! One inner panel, with a global budget checked before sampling.
  subroutine inner_panel(f, point, x, a, b, r, e, s, neval, maxev, ier)
    type(spatial_parameters), intent(in) :: point
    procedure(space_function) :: f
    integer, intent(inout) :: neval
    integer, intent(in) :: maxev
    integer, intent(out) :: ier
    integer :: j
    real(dp), intent(in) :: x, a, b
    real(dp), intent(out) :: r, e, s
    real(dp) :: z(15), v(15)
    r = 0.0_dp
    e = ovr
    s = 0.0_dp
    ier = 5
    if (neval > maxev-15) return
    call kronrod_nodes(a, b, z, ier)
    if (ier /= 0) return
    do j = 1, 15
      v(j) = f(x, z(j), point)
      neval = neval+1
      if (.not. ieee_is_finite(v(j))) then
        ier = 7
        return
      end if
    end do
    call kronrod_rule(v, a, b, r, e, s)
    if (.not. ieee_is_finite(r) .or. .not. ieee_is_finite(e) .or. .not. ieee_is_finite(s)) then
      r = 0.0_dp
      e = ovr
      ier = 7
    end if
  end subroutine inner_panel

  ! Kronrod nodes: centre first, then seven symmetric pairs.
  ! Check that rounding has not moved a node onto a domain endpoint.
  subroutine kronrod_nodes(a, b, z, ier)
    integer, intent(out) :: ier
    integer :: j
    real(dp), parameter :: xgk(7) = [0.991455371120812639206854697526329_dp, 0.949107912342758524526189684047851_dp, &
      0.864864423359769072789712788640926_dp, 0.741531185599394439863864773280788_dp, 0.586087235467691130294144838258730_dp, &
        0.405845151377397166906606412076961_dp, 0.207784955007898467600689403773245_dp]
    real(dp), intent(in) :: a, b
    real(dp), intent(out) :: z(15)
    real(dp) :: c, h, lo, hi
    ier = 3
    c = 0.5_dp*a+0.5_dp*b
    h = 0.5_dp*b-0.5_dp*a
    lo = min(a, b)
    hi = max(a, b)
    z(1) = c
    do j = 1, 7
      z(2*j) = c-h*xgk(j)
      z(2*j+1) = c+h*xgk(j)
    end do
    do j = 1, 15
      if (z(j) <= lo .or. z(j) >= hi) return
    end do
    ier = 0
  end subroutine kronrod_nodes

  ! G7/K15 local formula and QUADPACK-style error rescaling.
  ! The 50*epsilon*integral(ABS(f)) floor represents roundoff limits.
  subroutine kronrod_rule(v, a, b, r, e, s)
    integer :: j
    real(dp), parameter :: wg(4) = [0.129484966168869693270611432679082_dp, 0.279705391489276667901467771423780_dp, &
      0.381830050505118944950369775488975_dp, 0.417959183673469387755102040816327_dp]
    real(dp), intent(in) :: v(15), a, b
    real(dp), intent(out) :: r, e, s
    real(dp) :: qg, qk, h, dh, asc, avg, fac
    h = 0.5_dp*b-0.5_dp*a
    dh = abs(h)
    qk = wk(8)*v(1)
    qg = wg(4)*v(1)
    s = wk(8)*abs(v(1))
    do j = 1, 7
      qk = qk+wk(j)*(v(2*j)+v(2*j+1))
      s = s+wk(j)*(abs(v(2*j))+abs(v(2*j+1)))
    end do
    do j = 1, 3
      qg = qg+wg(j)*(v(4*j)+v(4*j+1))
    end do
    avg = 0.5_dp*qk
    asc = wk(8)*abs(v(1)-avg)
    do j = 1, 7
      asc = asc+wk(j)*(abs(v(2*j)-avg)+ abs(v(2*j+1)-avg))
    end do
    r = h*qk
    s = dh*s
    asc = dh*asc
    e = abs(h*(qk-qg))
    if (asc /= 0.0_dp .and. e /= 0.0_dp) then
      ! Test the capped branch before dividing to avoid overflow.
      fac = 1.0_dp
      if (e < asc/200.0_dp) fac = 200.0_dp*(e/asc)
      e = asc*fac**1.5_dp
    end if
    e = max(e, roundoff_floor(s))
  end subroutine kronrod_rule

  real(dp) function kronrod_weight(v)
    integer :: j
    real(dp), intent(in) :: v(15)
    kronrod_weight = wk(8)*v(1)
    do j = 1, 7
      kronrod_weight = kronrod_weight+wk(j)*(v(2*j)+v(2*j+1))
    end do
  end function kronrod_weight

  ! Compensated sum, recomputed from the complete current partition.
  subroutine compensated_sum(n, v, s)
    integer, intent(in) :: n
    integer :: j
    real(dp), intent(in) :: v(n)
    real(dp), intent(out) :: s
    real(dp) :: c, y, t
    s = 0.0_dp
    c = 0.0_dp
    do j = 1, n
      y = v(j)-c
      t = s+y
      c = (t-s)-y
      s = t
    end do
  end subroutine compensated_sum

  ! IEEE roundoff floor, retaining representable subnormal errors.
  real(dp) function roundoff_floor(s)
    real(dp), intent(in) :: s
    roundoff_floor = 0.0_dp
    if (s > 0.0_dp) roundoff_floor = (50.0_dp*epm)*max(s, tiny(1.0_dp))
  end function roundoff_floor

  ! Saturating division for nonnegative U and strictly positive V.
  real(dp) function bounded_ratio(u, v)
    real(dp), intent(in) :: u, v
    bounded_ratio = ovr
    if (v < 1.0_dp) then
      if (u > ovr*v) return
    end if
    bounded_ratio = u/v
  end function bounded_ratio

  ! Saturating computation of MAX(EA,ER*ABS(R)).
  real(dp) function error_tolerance(ea, er, r)
    real(dp), intent(in) :: ea, er, r
    real(dp) :: q
    q = abs(r)
    error_tolerance = ea
    if (er == 0.0_dp) return
    if (q > 1.0_dp) then
      if (er > ovr/q) then
        error_tolerance = ovr
        return
      end if
    end if
    error_tolerance = max(ea, er*q)
  end function error_tolerance

end module section41_paths

program thermal_deficit
  use section41_paths, only: compare_paths
  implicit none (type, external)

  call compare_paths
end program thermal_deficit
