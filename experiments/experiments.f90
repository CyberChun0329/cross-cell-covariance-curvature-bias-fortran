program thermal_deficit_experiments
  use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), z95 = 1.959963984540054_dp
  real(dp), parameter :: depth = 0.5_dp, obs_x = 0.5_dp, holding_time = 10.0_dp
  integer, parameter :: samples = 4
  real(dp) :: steady_truth, deficit_truth, amplitudes(2), gauss_iid_sd
  integer :: unit

  print '(a)', 'Independent thermal-deficit experiments'
  print '(a)', 'Floating-point quadrature and convergence checks.'
  call reference_experiments()
  call profile_experiments()
  call refinement_experiments()
  call projection_experiment()
  call geometry_experiments()
  call pcb_witness()

  open(newunit=unit, file='pcb_amplitudes.dat', status='replace', action='write')
  write(unit, '(es24.16e3,1x,es24.16e3)') amplitudes
  close(unit)
  print '(a)', 'Experiment checks passed.'

contains

  subroutine require(ok, message)
    logical, intent(in) :: ok
    character(*), intent(in) :: message

    if (.not. ok) then
      write(error_unit, '(a)') message
      error stop 1
    end if
  end subroutine require

  subroutine check_close(actual, target, tolerance, message)
    real(dp), intent(in) :: actual, target, tolerance
    character(*), intent(in) :: message

    call require(ieee_is_finite(actual), message)
    call require(abs(actual - target) <= tolerance, message)
  end subroutine check_close

  pure function midpoints(n, span) result(nodes)
    integer, intent(in) :: n
    real(dp), intent(in) :: span
    real(dp) :: nodes(n)
    integer :: i

    nodes = [(span * ((i - 0.5_dp) / n - 0.5_dp), i=1,n)]
  end function midpoints

  subroutine gauss_legendre(n, nodes, weights)
    integer, intent(in) :: n
    real(dp), intent(out) :: nodes(n), weights(n)
    real(dp) :: root, p0, p1, p2, slope, step
    integer :: i, k, iteration

    do i = 1, (n+1)/2
      root = cos(pi * (i-0.25_dp) / (n+0.5_dp))
      do iteration = 1, 20
        p0 = 1.0_dp
        p1 = root
        do k = 2, n
          p2 = ((2*k-1) * root * p1 - (k-1) * p0) / k
          p0 = p1
          p1 = p2
        end do
        slope = n * (p0-root*p1) / (1-root**2)
        step = p1 / slope
        if (abs(step) <= 2*epsilon(root)) exit
        root = root - step
      end do
      call require(iteration <= 20, 'Gauss-Legendre iteration failed.')
      nodes(i) = -root
      nodes(n+1-i) = root
      weights(i) = 2 / ((1-root**2)*slope**2)
      weights(n+1-i) = weights(i)
    end do
  end subroutine gauss_legendre

  elemental function gaussian(x, y) result(value)
    real(dp), intent(in) :: x, y
    real(dp) :: value

    value = exp(-4 * (x*x + y*y))
  end function gaussian

  elemental function alternate(x, y, shift) result(value)
    real(dp), intent(in) :: x, y, shift
    real(dp) :: value

    value = exp(-((x-shift)**2 + y*y)/0.55_dp**2)
  end function alternate

  elemental function asymmetric(x, y) result(value)
    real(dp), intent(in) :: x, y
    real(dp) :: value

    value = exp(-16*((x+0.4_dp)**2 + y*y)) + exp(-16*((x-0.5_dp)**2 + (y-0.3_dp)**2))
  end function asymmetric

  elemental function steady_kernel(r2, z) result(value)
    real(dp), intent(in) :: r2, z
    real(dp) :: value

    value = z / (2*pi*r2*sqrt(r2))
  end function steady_kernel

  elemental function deficit_kernel(r2, t, z) result(value)
    real(dp), intent(in) :: r2, t, z
    real(dp) :: value, v

    v = sqrt(r2/(4*t))
    value = steady_kernel(r2, z) * (t*(erf(v)-2*v*exp(-v*v)/sqrt(pi)) + 0.5_dp*r2*erfc(v))
  end function deficit_kernel

  elemental function kernel(x, y) result(value)
    real(dp), intent(in) :: x, y
    real(dp) :: value

    value = deficit_kernel((x-obs_x)**2 + y*y + depth**2, holding_time, depth)
  end function kernel

  subroutine rectangle(n, half_x, half_y, x, y, w, r2)
    integer, intent(in) :: n
    real(dp), intent(in) :: half_x, half_y
    real(dp), intent(out) :: x(n,n), y(n,n), w(n,n), r2(n,n)
    real(dp) :: nodes(n), weights(n)
    integer :: j

    call gauss_legendre(n, nodes, weights)
    do j = 1, n
      x(:,j) = half_x*nodes
      y(:,j) = half_y*nodes(j)
      w(:,j) = half_x*half_y*weights*weights(j)
    end do
    r2 = (x-obs_x)**2 + y*y + depth**2
  end subroutine rectangle

  function spatial_variance(x, y, weights, length, sigma) result(v)
    real(dp), intent(in) :: x(:), y(:), weights(:,:), length, sigma
    real(dp) :: v, rx(size(x),size(x)), ry(size(y),size(y))
    integer :: i

    do i = 1, size(x)
      rx(:,i) = exp(-0.5_dp*((x-x(i))/length)**2)
    end do
    do i = 1, size(y)
      ry(:,i) = exp(-0.5_dp*((y-y(i))/length)**2)
    end do
    v = sigma**2 * sum(weights * matmul(matmul(rx, weights), ry))
  end function spatial_variance

  subroutine reference_experiments()
    integer, parameter :: orders(*) = [40, 70, 110]
    real(dp), parameter :: shifts(*) = [0.0_dp, 0.1_dp], lengths(*) = [0.25_dp, 1.0_dp]
    real(dp), allocatable :: x(:,:), y(:,:), w(:,:), r2(:,:), h(:,:), k(:,:), contrast(:,:)
    real(dp) :: c, value_1, value_10, lo, hi, mid, root, reference_root, platform, limits(2)
    integer :: n, i, j, it

    print '(/,a)', '4.5 Continuous correlated-variance limits and 5.4.2 matched PCB profiles'
    print '(a)', 'reference: order steady_temperature deficit_at_10'
    print '(a)', 'contrast: order shift amplitude delta_at_1 delta_at_10'
    print '(a)', 'concentric_zero: order holding_time'
    print '(a)', 'variance_limit: order length variance'
    do i = 1, size(orders)
      n = orders(i)
      allocate(x(n,n), y(n,n), w(n,n), r2(n,n), h(n,n), k(n,n), contrast(n,n))
      call rectangle(n, 1.0_dp, 0.5_dp, x, y, w, r2)
      h = w * steady_kernel(r2, depth)
      k = w * deficit_kernel(r2, holding_time, depth)
      if (i == 1) then
        steady_truth = sum(h*gaussian(x,y))
        deficit_truth = sum(k*gaussian(x,y))
      end if
      call check_close(sum(h*gaussian(x,y)), steady_truth, 2e-14_dp, 'Reference steady integral convergence')
      call check_close(sum(k*gaussian(x,y)), deficit_truth, 2e-14_dp, 'Reference deficit convergence')
      print '(a,1x,i0,2(1x,es24.16e3))', 'reference', n, sum(h*gaussian(x,y)), sum(k*gaussian(x,y))
      do j = 1, size(shifts)
        c = sum(h*gaussian(x,y)) / sum(h*alternate(x,y,shifts(j)))
        if (i == 1) amplitudes(j) = c
        call check_close(c, amplitudes(j), 2e-14_dp, 'PCB amplitude convergence')
        contrast = gaussian(x,y) - c*alternate(x,y,shifts(j))
        call check_close(sum(h*contrast), 0.0_dp, 2e-14_dp, 'PCB steady match')
        value_1 = sum(w*deficit_kernel(r2,1.0_dp,depth)*contrast)
        value_10 = sum(k*contrast)
        print '(a,1x,i0,1x,f4.2,3(1x,es24.16e3))', 'contrast', n, shifts(j), c, value_1, value_10
        if (j == 1) then
          call require(value_1 > 0 .and. value_10 < 0, 'Concentric contrast root lacks a sign change.')
          lo = 1.0_dp
          hi = holding_time
          do it = 1, 54
            mid = (lo+hi)/2
            if (sum(w*deficit_kernel(r2,mid,depth)*contrast) > 0) then
              lo = mid
            else
              hi = mid
            end if
          end do
          root = (lo+hi)/2
          if (i == 1) reference_root = root
          call check_close(root, reference_root, 1e-9_dp, 'Concentric root convergence')
          call check_close(root, 4.526_dp, 0.0005_dp, 'Concentric root')
          print '(a,1x,i0,1x,es24.16e3)', 'concentric_zero', n, root
        else
          call require(value_1 > 0 .and. value_10 > 0, 'Displaced contrast signs')
        end if
      end do
      do j = 1, size(lengths)
        platform = spatial_variance(x(:,1), y(1,:), k, lengths(j), 0.1_dp)
        if (i == 1) limits(j) = platform
        call check_close(platform, limits(j), 2e-15_dp, 'Correlated variance limit convergence')
        print '(a,1x,i0,1x,f4.2,1x,es24.16e3)', 'variance_limit', n, lengths(j), platform
      end do
      deallocate(x, y, w, r2, h, k, contrast)
    end do
  end subroutine reference_experiments

  subroutine cell_moments(moments, n)
    real(dp), intent(out) :: moments(:,:,:)
    integer, intent(in) :: n
    real(dp) :: x(size(moments,2)), y(size(moments,3)), z(n), w(n), hx, hy, factor
    integer :: i, j, u, v

    x = midpoints(size(x), 2.0_dp)
    y = midpoints(size(y), 1.0_dp)
    hx = 2.0_dp/size(x)
    hy = 1.0_dp/size(y)
    call gauss_legendre(n, z, w)
    moments = 0.0_dp
    do j = 1, size(y)
      do i = 1, size(x)
        do v = 1, n
          do u = 1, n
            factor = hx*hy/4*w(u)*w(v)*kernel(x(i)+hx*z(u)/2, y(j)+hy*z(v)/2)
            moments(:,i,j) = moments(:,i,j) + factor*[1.0_dp, z(u), z(v), z(u)*z(v)]
          end do
        end do
      end do
    end do
  end subroutine cell_moments

  subroutine regression_weights(moments, m, weights, length)
    real(dp), intent(in) :: moments(:,:,:)
    integer, intent(in) :: m
    real(dp), intent(out) :: weights(:,:)
    real(dp), intent(in), optional :: length
    real(dp) :: nodes(m), bx(2,m), by(2,m)
    integer :: i, j, u, v

    if (present(length)) then
      call require(m == 4, 'The Gaussian GLS rows require four sites per axis.')
      call gls_rows(2.0_dp/size(weights,1), length, bx)
      call gls_rows(1.0_dp/size(weights,2), length, by)
    else
      nodes = midpoints(m, 2.0_dp)
      bx(1,:) = 1.0_dp/m
      bx(2,:) = nodes/sum(nodes*nodes)
      by = bx
    end if
    do j = 1, size(moments,3)
      do i = 1, size(moments,2)
        do v = 1, m
          do u = 1, m
            weights((i-1)*m+u,(j-1)*m+v) = sum(moments(:,i,j)* &
              [bx(1,u)*by(1,v), bx(2,u)*by(1,v), bx(1,u)*by(2,v), bx(2,u)*by(2,v)])
          end do
        end do
      end do
    end do
  end subroutine regression_weights

  subroutine gls_rows(spacing, length, rows)
    real(dp), intent(in) :: spacing, length
    real(dp), intent(out) :: rows(2,4)
    real(dp) :: q, g, h

    ! Expand (B.10) and (B.15) in q=1-r1 and cancel common powers.
    ! The unexpanded denominators subtract nearly equal numbers.
    q = 1-exp(-0.5_dp*(spacing/length)**2)
    g = (4+q*(-6+q*(4-q))) / (2*q*(24+q*(-76+q*(124+q*(-126+q*(84+q*(-36+q*(9-q))))))))
    h = (12+q*(-8+2*q)) / (q*(60+q*(-120+q*(126+q*(-84+q*(36+q*(-9+q)))))))
    rows(1,:) = [g, 0.5_dp-g, 0.5_dp-g, g]
    rows(2,:) = [-h, 3*h-2, 2-3*h, h]
  end subroutine gls_rows

  subroutine corrected_weights(weights, n)
    real(dp), intent(out) :: weights(:,:)
    integer, intent(in) :: n
    real(dp) :: moments(4,size(weights,1),size(weights,2)), coeff(size(weights,1),size(weights,2))
    real(dp) :: x(size(weights,1)), y(size(weights,2)), flux
    integer :: i, j, nx, ny

    nx = size(weights,1)
    ny = size(weights,2)
    call cell_moments(moments, n)
    x = midpoints(nx, 2.0_dp)
    y = midpoints(ny, 1.0_dp)
    do j = 1, ny
      coeff(:,j) = kernel(x,y(j)) / (16.0_dp*nx*ny)
    end do
    weights = moments(1,:,:)
    ! Transpose the shared secants in (84) onto the readings on either side.
    do j = 1, ny
      do i = 1, nx-1
        flux = (moments(2,i,j)+moments(2,i+1,j))/4
        if (i == 1) then
          flux = flux + moments(2,i,j)/4
        else
          flux = flux + coeff(i,j)
        end if
        if (i == nx-1) then
          flux = flux + moments(2,i+1,j)/4
        else
          flux = flux - coeff(i+1,j)
        end if
        weights(i,j) = weights(i,j)-flux
        weights(i+1,j) = weights(i+1,j)+flux
      end do
    end do
    do j = 1, ny-1
      do i = 1, nx
        flux = (moments(3,i,j)+moments(3,i,j+1))/4
        if (j == 1) then
          flux = flux + moments(3,i,j)/4
        else
          flux = flux + coeff(i,j)
        end if
        if (j == ny-1) then
          flux = flux + moments(3,i,j+1)/4
        else
          flux = flux - coeff(i,j+1)
        end if
        weights(i,j) = weights(i,j)-flux
        weights(i,j+1) = weights(i,j+1)+flux
      end do
    end do
  end subroutine corrected_weights

  subroutine sites(x, y)
    real(dp), intent(out) :: x(:,:), y(:,:)
    integer :: j
    real(dp) :: ymid(size(y,2))

    ymid = midpoints(size(y,2), 1.0_dp)
    x = spread(midpoints(size(x,1), 2.0_dp), dim=2, ncopies=size(x,2))
    do j = 1, size(y,2)
      y(:,j) = ymid(j)
    end do
  end subroutine sites

  subroutine profile_experiments()
    integer, parameter :: dense(*) = [20, 80]
    real(dp) :: moments(4,8,4), reference(4,16,4), gan(4,15,5), wg(60,20)
    real(dp) :: wx(64,16), wy(64,16), weights(64,16)
    real(dp) :: x(90,90), y(90,90), w(90,90), r2(90,90), truth, bias
    real(dp), allocatable :: dx(:,:), dy(:,:), dw(:,:)
    integer :: m, j

    call cell_moments(moments, 16)
    print '(/,a)', '4.2 Signed Gaussian OLS bias on the fixed (8,4) partition'
    print '(a)', 'm signed_bias'
    do j = 1, size(dense)
      m = dense(j)
      allocate(dx(8*m,4*m), dy(8*m,4*m), dw(8*m,4*m))
      call sites(dx, dy)
      call regression_weights(moments, m, dw)
      bias = sum(dw*gaussian(dx,dy)) - deficit_truth
      call require(bias*(-1)**(j-1) > 0, 'Fixed-partition signed bias')
      print '(i0,1x,es24.16e3)', m, bias
      deallocate(dx, dy, dw)
    end do

    call rectangle(90, 1.0_dp, 0.5_dp, x, y, w, r2)
    truth = sum(w*deficit_kernel(r2,holding_time,depth)*asymmetric(x,y))
    call cell_moments(reference, 16)
    call sites(wx, wy)
    print '(/,a)', '4.7 Signed asymmetric-profile bias, (16,4,4), GLS lengths 0.25'
    print '(a)', 'method signed_bias'
    call regression_weights(reference, samples, weights)
    bias = sum(weights*asymmetric(wx,wy))-truth
    call check_close(bias, 1.667e-5_dp, 5.1e-9_dp, 'Asymmetric OLS bias')
    print '(a,1x,es24.16e3)', 'OLS', bias
    call regression_weights(reference, samples, weights, 0.25_dp)
    bias = sum(weights*asymmetric(wx,wy))-truth
    call check_close(bias, -2.382e-3_dp, 5.1e-7_dp, 'Asymmetric GLS bias')
    print '(a,1x,es24.16e3)', 'GLS', bias
    call corrected_weights(weights, 16)
    bias = sum(weights*asymmetric(wx,wy))-truth
    call check_close(bias, 3.177e-6_dp, 5.1e-10_dp, 'Asymmetric Q bias')
    print '(a,1x,es24.16e3)', 'Q', bias

    call cell_moments(gan, 16)
    call regression_weights(gan, samples, wg)
    gauss_iid_sd = 0.37_dp*sqrt(sum(wg*wg))
  end subroutine profile_experiments

  subroutine refinement_experiments()
    integer, parameter :: grids(*) = [8, 16, 32, 64]
    real(dp), allocatable :: moments(:,:,:), ols(:,:), corrected(:,:), x(:,:), y(:,:)
    real(dp) :: ratio, truth, rq(90,90), xq(90,90), yq(90,90), wq(90,90)
    integer :: k, nx, ny

    print '(/,a)', '4.8 Corrected-to-OLS variance ratio under independent errors'
    print '(a)', 'nx ny variance_ratio'
    do k = 1, size(grids)
      nx = grids(k)
      ny = nx/2
      allocate(moments(4,nx,ny), ols(samples*nx,samples*ny), corrected(samples*nx,samples*ny), &
        x(samples*nx,samples*ny), y(samples*nx,samples*ny))
      call cell_moments(moments, 12)
      call regression_weights(moments, samples, ols)
      call corrected_weights(corrected, 6)
      call sites(x, y)
      call affine_check(ols, corrected, x, y)
      ratio = sum(corrected**2)/sum(ols**2)
      call require(ratio > 0.9995_dp .and. ratio < 1.0001_dp, 'Independent variance ratio outside reported range')
      print '(i0,1x,i0,1x,es24.16e3)', nx, ny, ratio
      deallocate(moments, ols, corrected, x, y)
    end do

    allocate(moments(4,16,4), ols(64,16), corrected(64,16), x(64,16), y(64,16))
    call cell_moments(moments, 12)
    call regression_weights(moments, samples, ols)
    call corrected_weights(corrected, 6)
    call sites(x, y)
    call affine_check(ols, corrected, x, y)
    call rectangle(90, 1.0_dp, 0.5_dp, xq, yq, wq, rq)
    truth = sum(wq*deficit_kernel(rq,holding_time,depth)*4*(xq*xq+yq*yq))
    print '(/,a)', '5.1.5 Joint sampling diagnostic on 1024 sites, sigma=0.1, F=8'
    print '(a)', 'method min_weight sd_at_0.25 sd_at_0.325'
    call joint_row('OLS', ols, x(:,1), y(1,:))
    call joint_row('Q', corrected, x(:,1), y(1,:))
    print '(a,1x,es24.16e3)', 'OLS quadratic absolute bias', abs(sum(ols*4*(x*x+y*y))-truth)
  end subroutine refinement_experiments

  subroutine affine_check(ols, corrected, x, y)
    real(dp), intent(in) :: ols(:,:), corrected(:,:), x(:,:), y(:,:)

    call check_close(sum(ols-corrected), 0.0_dp, 1e-13_dp, 'Weights disagree on constants')
    call check_close(sum((ols-corrected)*x), 0.0_dp, 1e-13_dp, 'Weights disagree on x')
    call check_close(sum((ols-corrected)*y), 0.0_dp, 1e-13_dp, 'Weights disagree on y')
  end subroutine affine_check

  subroutine joint_row(method, weights, x, y)
    character(*), intent(in) :: method
    real(dp), intent(in) :: weights(:,:), x(:), y(:)
    real(dp) :: nominal, upper

    call require(minval(weights) > 0, 'Corner variance requires positive weights')
    nominal = sqrt(spatial_variance(x, y, weights, 0.25_dp, 0.1_dp))
    upper = sqrt(spatial_variance(x, y, weights, 0.325_dp, 0.1_dp))
    call require(upper > nominal, 'Corner variance must exceed nominal variance')
    print '(a,3(1x,es24.16e3))', method, minval(weights), nominal, upper
  end subroutine joint_row

  function projection_bound(moments, curvature, order, parts) result(bound)
    real(dp), intent(in) :: moments(:,:,:), curvature
    integer, intent(in) :: order
    real(dp), intent(out) :: parts(3)
    real(dp) :: mid_x, mid_y
    real(dp) :: bound, coefficients(4,size(moments,2),size(moments,3))
    real(dp) :: x(size(moments,2)), y(size(moments,3)), z(order), w(order), nodes(2*order), weights(2*order)
    real(dp) :: hx, hy, sx, sy, sites_1d(samples), slope_limit, midpoint, residual, u, v, distance, hmax
    integer :: i, j, a, b

    hx = 2.0_dp/size(x)
    hy = 1.0_dp/size(y)
    sx = hx/samples
    sy = hy/samples
    x = midpoints(size(x), 2.0_dp)
    y = midpoints(size(y), 1.0_dp)
    sites_1d = midpoints(samples, 2.0_dp)
    slope_limit = (hx+hy)/samples*sum(abs(1+sites_1d/(sum(sites_1d**2)/samples)))
    midpoint = 0.0_dp
    mid_x = 0.0_dp; mid_y = 0.0_dp
    do j = 1, size(y)
      do i = 1, size(x)
        coefficients(:,i,j) = moments(:,i,j)*[1.0_dp,3.0_dp,3.0_dp,9.0_dp]/(hx*hy)
        associate(c => abs(coefficients(:,i,j)))
          hmax = sum(c)
          mid_x = mid_x + sx*sx*(hmax+4*slope_limit/hx*(c(2)+c(4)))
          mid_y = mid_y + sy*sy*(hmax+4*slope_limit/hy*(c(3)+c(4)))
          midpoint = midpoint + sx*sx*(hmax+4*slope_limit/hx*(c(2)+c(4))) + &
                                sy*sy*(hmax+4*slope_limit/hy*(c(3)+c(4)))
        end associate
      end do
    end do
    midpoint = hx*hy*curvature/24*midpoint

    call gauss_legendre(order, z, w)
    ! Split the residual integral at both cell centre lines.
    nodes = [(z-1)/2, (z+1)/2]
    weights = [w/2, w/2]
    residual = 0.0_dp
    do j = 1, size(y)
      do i = 1, size(x)
        do b = 1, size(nodes)
          v = nodes(b)
          do a = 1, size(nodes)
            u = nodes(a)
            distance = (hx*abs(u)+hy*abs(v))/2
            residual = residual + weights(a)*weights(b)*distance**2 * abs( &
              kernel(x(i)+hx*u/2,y(j)+hy*v/2) - sum(coefficients(:,i,j)*[1.0_dp,u,v,u*v]))
          end do
        end do
      end do
    end do
    bound = midpoint + curvature*hx*hy/8*residual
    parts = [hx*hy*curvature/24*mid_x, hx*hy*curvature/24*mid_y, curvature*hx*hy/8*residual]
  end function projection_bound

  subroutine projection_experiment()
    integer, parameter :: orders(*) = [5, 10, 14, 20]
    real(dp) :: moments(4,60,30), bound, parts(3)
    integer :: i

    print '(/,a)', 'B.4 OLS projection bound on (60,30,4), F=8'
    print '(a)', 'order_per_quadrant_axis projection_bound'
    call cell_moments(moments, 16)
    do i = 1, size(orders)
      bound = projection_bound(moments, 8.0_dp, orders(i), parts)
      call check_close(bound, 4.81e-6_dp, 5e-9_dp, 'Projection bound at paper precision')
      print '(i0,1x,es24.16e3)', orders(i), bound
    end do
    print '(a,3(1x,es24.16e3))', 'projection components order 20', parts
  end subroutine projection_experiment

  subroutine geometry_experiments()
    integer, parameter :: windows(*) = [120,180], slab_orders(*) = [36,64], images(*) = [2000,4000]
    integer :: i, n
    real(dp) :: expanded, previous, slab(2), previous_slab(2)
    real(dp), allocatable :: x(:,:), y(:,:), w(:,:), r2(:,:)

    print '(/,a)', '5.2.1 Synthetic geometry sensitivity'
    print '(a)', 'extended_window: order deficit_on_[-3,3]^2 relative_shift shift_in_GaN_iid_sds'
    previous = 0.0_dp
    do i = 1, size(windows)
      n = windows(i)
      allocate(x(n,n), y(n,n), w(n,n), r2(n,n))
      call rectangle(n, 3.0_dp, 3.0_dp, x, y, w, r2)
      expanded = sum(w*gaussian(x,y)*deficit_kernel(r2,holding_time,depth))
      if (i > 1) call check_close(expanded, previous, 2e-13_dp, 'Extended-window quadrature convergence')
      print '(a,1x,i0,3(1x,es24.16e3))', 'extended_window', n, expanded, &
        expanded/deficit_truth-1, (expanded-deficit_truth)/gauss_iid_sd
      previous = expanded
      deallocate(x, y, w, r2)
    end do
    print '(a)', 'slab: order images_per_side holding_time steady_halfspace steady_slab ' // &
      'deficit_halfspace deficit_slab relative_shift'
    previous_slab = 0.0_dp
    do i = 1, size(slab_orders)
      call slab_case(slab_orders(i), images(i), slab)
      if (i > 1) call require(maxval(abs(slab-previous_slab)) < 3e-8_dp, 'Slab image truncation comparison')
      previous_slab = slab
    end do
  end subroutine geometry_experiments

  subroutine slab_case(n, image_count, slab)
    integer, intent(in) :: n, image_count
    real(dp), intent(out) :: slab(2)
    real(dp), parameter :: times(*) = [0.001_dp, 10.0_dp]
    real(dp) :: x(n,n), y(n,n), w(n,n), r2(n,n), horizontal_r2(n,n), d, v(n,n), radius2(n,n)
    real(dp) :: half_steady, slab_steady, half_deficit, transient, t
    integer :: j, i, used_pairs

    call rectangle(n, 1.0_dp, 0.5_dp, x, y, w, r2)
    w = w*gaussian(x,y)
    horizontal_r2 = r2-depth**2
    half_steady = sum(w*steady_kernel(r2,depth))
    slab_steady = half_steady
    ! Signed depths z+2j for unit thickness, with the back held at zero.
    used_pairs = 0
    do j = 1, image_count
      used_pairs = used_pairs + 1
      d = depth + 2*j
      slab_steady = slab_steady + sum(w*(steady_kernel(horizontal_r2+d*d,d) + &
                               steady_kernel(horizontal_r2+(depth-2*j)**2,depth-2*j)))
    end do
    do i = 1, size(times)
      t = times(i)
      half_deficit = sum(w*deficit_kernel(r2,t,depth))
      transient = 0.0_dp
      ! Evaluate the time-integrated transient directly to avoid subtraction
      ! of nearly equal steady and deficit terms at large image depth.
      do j = -30, 30
        d = depth + 2*j
        radius2 = horizontal_r2 + d*d
        v = sqrt(radius2/(4*t))
        transient = transient + sum(w*steady_kernel(radius2,d) * &
          ((t-radius2/2)*erfc(v)+t*2*v*exp(-v*v)/sqrt(pi)))
      end do
      slab(i) = t*slab_steady-transient
      call require(slab(i) > 0 .and. slab(i) < half_deficit, 'Slab deficit is outside the expected range')
      print '(a,2(1x,i0),6(1x,es24.16e3))', 'slab', n, used_pairs, t, half_steady, slab_steady, &
        half_deficit, slab(i), slab(i)/half_deficit-1
    end do
  end subroutine slab_case

  elemental function normal_tail(cutoff, shift) result(probability)
    real(dp), intent(in) :: cutoff, shift
    real(dp) :: probability

    probability = (erfc((cutoff-shift)/sqrt(2.0_dp)) + erfc((cutoff+shift)/sqrt(2.0_dp)))/2
  end function normal_tail

  subroutine pcb_witness()
    integer, parameter :: nx(*) = [23,30], ny(*) = [12,15], orders(*) = [10,18], n = 90
    real(dp), parameter :: goals(*) = [0.8_dp,0.95_dp], sigma = 0.4_dp
    real(dp) :: x(n,n), y(n,n), w(n,n), r2(n,n), k(n,n), h(n,n), g(n,n)
    real(dp) :: det, a, b, dk, dh, k0, kx, h0, hx, residual_k, residual_h
    real(dp), allocatable :: moments(:,:,:), xsite(:,:), ysite(:,:), weights(:,:)
    real(dp) :: mu, sd, bias, lo, hi, mid, cap, ceiling, comparison(5)
    integer :: i, j, it

    call rectangle(n, 1.0_dp, 0.5_dp, x, y, w, r2)
    k = w*deficit_kernel(r2,holding_time,depth)
    h = w*steady_kernel(r2,depth)
    g = 7*(x*x+y*y)
    k0 = sum(k)
    kx = sum(k*x)
    h0 = sum(h)
    hx = sum(h*x)
    dk = sum(k*g)
    dh = sum(h*g)
    det = k0*hx-kx*h0
    call require(abs(det) > 1e-3_dp, 'Null witness system is near singular')
    a = (dk*hx-kx*dh)/det
    b = (k0*dh-dk*h0)/det
    residual_k = sum(k*(g-a-b*x))
    residual_h = sum(h*(g-a-b*x))
    call check_close(residual_k, 0.0_dp, 2e-14_dp, 'Witness physical null')
    call check_close(residual_h, 0.0_dp, 2e-14_dp, 'Witness steady match')

    print '(/,a)', '5.4.5 Physical and steady PCB null witness, 7(x^2+y^2)-a-b*x'
    print '(a)', 'witness_coefficients: a b determinant physical_residual steady_residual'
    print '(a,5(1x,es24.16e3))', 'witness_coefficients', a, b, det, residual_k, residual_h
    print '(a)', 'power_ceiling: sites_per_map order goal abs_alternative_mean sd abs_witness_bias max_additive_B ceiling'
    do i = 1, size(nx)
      allocate(moments(4,nx(i),ny(i)), xsite(samples*nx(i),samples*ny(i)), ysite(samples*nx(i),samples*ny(i)), &
               weights(samples*nx(i),samples*ny(i)))
      call sites(xsite, ysite)
      do j = 1, size(orders)
        call cell_moments(moments, orders(j))
        call regression_weights(moments, samples, weights)
        bias = abs(sum(weights*(7*(xsite*xsite+ysite*ysite)-a-b*xsite)))
        mu = abs(sum(weights*(gaussian(xsite,ysite)-amplitudes(2)*alternate(xsite,ysite,0.1_dp))))
        sd = sigma*sqrt(2*sum(weights*weights))
        lo = 0.0_dp
        hi = 0.002_dp
        call require(normal_tail(z95+lo/sd,mu/sd) > goals(i) .and. &
          normal_tail(z95+hi/sd,mu/sd) < goals(i), 'PCB additive tolerance root is outside bracket')
        do it = 1, 54
          mid = (lo+hi)/2
          if (normal_tail(z95+mid/sd,mu/sd) > goals(i)) then
            lo = mid
          else
            hi = mid
          end if
        end do
        cap = (lo+hi)/2
        ceiling = normal_tail(z95+bias/sd,mu/sd)
        call require(bias > cap .and. ceiling < goals(i), 'PCB witness must rule out target additive power')
        if (j == 1) comparison = [mu, sd, bias, cap, ceiling]
        call require(maxval(abs([mu,sd,bias,cap,ceiling]-comparison)) < 2e-12_dp, 'PCB witness convergence')
        print '(a,2(1x,i0),1x,f5.3,5(1x,es24.16e3))', 'power_ceiling', size(weights), orders(j), &
          goals(i), mu, sd, bias, cap, ceiling
      end do
      deallocate(moments, xsite, ysite, weights)
    end do
  end subroutine pcb_witness

end program thermal_deficit_experiments
