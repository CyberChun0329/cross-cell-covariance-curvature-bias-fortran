module reference_quadrature
  use iso_fortran_env, only: dp => real64
  implicit none
  private
  public :: grid_variances, slab_response

  real(dp), parameter :: pi = acos(-1.0_dp), depth = 0.5_dp
  real(dp), parameter :: half_x = 1.0_dp, half_y = 0.5_dp, observation_x = 0.5_dp

contains

  subroutine grid_variances(unc, corr)
    real(dp), intent(out) :: unc(4), corr(4,2)
    integer, parameter :: grids(4) = [4, 8, 16, 32]
    real(dp) :: grid_corr(2)
    integer :: g

    do g = 1, size(grids)
      call grid_case(grids(g), grids(g)/2, unc(g), grid_corr)
      corr(g,:) = grid_corr
    end do
  end subroutine grid_variances

  subroutine grid_case(nx, ny, unc, corr)
    integer, intent(in) :: nx, ny
    real(dp), intent(out) :: unc, corr(2)
    integer, parameter :: m = 4, order = 10
    real(dp), parameter :: lengths(2) = [0.25_dp, 1.0_dp], noise_variance = 0.01_dp
    real(dp) :: q(order), w(order), site(m), basis(order,m), kernel(order,order)
    real(dp) :: hx, hy, cx, cy, x(nx*m), y(ny*m), weight(nx*m,ny*m)
    real(dp) :: cov_x(nx*m,nx*m), cov_y(ny*m,ny*m)
    integer :: i, j, s

    call gauss_legendre(q, w)
    hx = half_x/nx
    hy = half_y/ny
    site = [(real(2*i-1-m,dp)/m, i=1,m)]
    ! Each column evaluates the one-dimensional least-squares weight of a sample.
    do i = 1, m
      basis(:,i) = w*(1.0_dp/m + q*site(i)/sum(site**2))
    end do
    do j = 1, ny
      cy = -half_y + (2*j-1)*hy
      do i = 1, nx
        cx = -half_x + (2*i-1)*hx
        do s = 1, order
          kernel(:,s) = halfspace_deficit(cx+hx*q, cy+hy*q(s))
        end do
        weight((i-1)*m+1:i*m,(j-1)*m+1:j*m) = &
            hx*hy*matmul(transpose(basis), matmul(kernel,basis))
      end do
    end do

    x = [(-half_x + (2*i-1)*hx/m, i=1,nx*m)]
    y = [(-half_y + (2*j-1)*hy/m, j=1,ny*m)]
    unc = noise_variance*sum(weight**2)
    ! The Gaussian covariance separates across the two sample axes.
    do s = 1, size(lengths)
      do i = 1, size(x)
        cov_x(:,i) = exp(-0.5_dp*((x-x(i))/lengths(s))**2)
      end do
      do j = 1, size(y)
        cov_y(:,j) = exp(-0.5_dp*((y-y(j))/lengths(s))**2)
      end do
      corr(s) = noise_variance*sum(weight*matmul(matmul(cov_x,weight),cov_y))
    end do
  end subroutine grid_case

  elemental real(dp) function halfspace_deficit(x, y) result(value)
    real(dp), intent(in) :: x, y
    real(dp), parameter :: pulse = 10.0_dp
    real(dp) :: r2, u

    r2 = (x-observation_x)**2 + y**2 + depth**2
    u = sqrt(r2/(4*pulse))
    value = depth/(2*pi*r2*sqrt(r2)) * &
        (pulse*(erf(u) - 2*u*exp(-u*u)/sqrt(pi)) + 0.5_dp*r2*erfc(u))
  end function halfspace_deficit

  subroutine slab_response(steady, deficit)
    real(dp), intent(out) :: steady, deficit(2)
    integer, parameter :: order = 180
    real(dp), parameter :: pulse(2) = [0.001_dp, 10.0_dp], profile_width = 0.5_dp
    real(dp), parameter :: switch_time = 0.1_dp
    real(dp), parameter :: edges(7) = [0.0_dp, 1/sqrt(pulse(2)), 1/sqrt(switch_time), &
                                      1/sqrt(pulse(1)), 40.0_dp, 200.0_dp, 350.0_dp]
    real(dp) :: q(order), w(order), x(order), y(order), gx(order), gy(order)
    real(dp) :: width, centre, u, time, lateral, term
    integer :: panel, k

    call gauss_legendre(q, w)
    x = half_x*q
    y = half_y*q
    gx = half_x*w*exp(-(x/profile_width)**2)
    gy = half_y*w*exp(-(y/profile_width)**2)
    steady = 0.0_dp
    deficit = 0.0_dp
    ! Use u = 1/sqrt(time), splitting at the mode switch and both pulse times.
    do panel = 1, size(edges)-1
      width = (edges(panel+1)-edges(panel))/2
      centre = (edges(panel+1)+edges(panel))/2
      do k = 1, order
        u = centre + width*q(k)
        time = 1/u**2
        lateral = sum(gx*exp(-((x-observation_x)*u/2)**2)) * &
                  sum(gy*exp(-(y*u/2)**2))*u**2/(4*pi)
        term = width*w(k)*lateral*slab_axial(u, time, switch_time)*2/u**3
        steady = steady + term
        deficit = deficit + term*min(pulse,time)
      end do
    end do
  end subroutine slab_response

  real(dp) function slab_axial(u, time, switch_time) result(axial)
    real(dp), intent(in) :: u, time, switch_time
    real(dp) :: image_depth
    integer :: j

    axial = 0.0_dp
    if (time >= switch_time) then
      ! Dirichlet eigenmodes for the unit slab at observation depth 1/2.
      do j = 1, 39, 2
        axial = axial + (-1)**((j-1)/2)*j*exp(-(j*pi)**2*time)
      end do
      axial = 2*pi*axial
    else
      do j = -5, 5
        image_depth = depth + 2*j
        axial = axial + image_depth*exp(-(image_depth*u/2)**2)
      end do
      axial = axial*u**3/(2*sqrt(pi))
    end if
  end function slab_axial

  subroutine gauss_legendre(nodes, weights)
    real(dp), intent(out) :: nodes(:), weights(size(nodes))
    real(dp) :: z, p, previous, older, derivative, step
    integer :: n, i, j, iteration

    n = size(nodes)
    do i = 1, (n+1)/2
      z = cos(pi*(i-0.25_dp)/(n+0.5_dp))
      do iteration = 1, 30
        p = 1.0_dp
        previous = 0.0_dp
        do j = 1, n
          older = previous
          previous = p
          p = ((2*j-1)*z*previous - (j-1)*older)/j
        end do
        derivative = n*(previous-z*p)/(1-z*z)
        step = p/derivative
        if (abs(step) <= epsilon(z)) exit
        z = z-step
      end do
      if (iteration > 30) error stop 'Gauss–Legendre root did not converge'
      nodes(i) = -z
      nodes(n+1-i) = z
      weights(i) = 2/((1-z*z)*derivative**2)
      weights(n+1-i) = weights(i)
    end do
  end subroutine gauss_legendre

end module reference_quadrature
