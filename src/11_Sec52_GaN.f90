! Program 11: GaN fixed-budget and noise comparisons (Section 5.2)
! Dimensionless domain [-1,1] x [-0.5,0.5], observation (0.5,0,0.5).
! Gaussian width 0.5, holding time 10 and baseline noise SD 0.37.
! The (15,5,4) design uses lexicographic (i,j,k,k') order, k' fastest.
! Monte Carlo uses 5000 replicates and Park-Miller seed 20261212.

program gan
  use thermal_numerics, only: dp, gauss_legendre, gaussian_reference, grid_basis_integrals, next_park_miller, pm_seed
  use, intrinsic :: iso_fortran_env, only: int32
  implicit none (type, external)

  integer(int32) :: seed
  integer, parameter :: m = 1200
  integer, parameter :: nreal = 5000
  integer, parameter :: nout = 60
  integer, parameter :: maxnc = 300
  integer :: nx, ny, ms, i, icase
  integer, parameter :: nxl(3) = [12, 15, 20]
  integer, parameter :: nyl(3) = [4, 5, 15]
  integer, parameter :: msl(3) = [5, 4, 2]
  real(dp) :: x0, y0, xobs, yobs, zobs, tp, sigma, w, rho
  real(dp) :: offset, outsig, p, jweight, s
  real(dp) :: q0(maxnc), q1x(maxnc), q1y(maxnc), qxy(maxnc)
  real(dp) :: xg20(20), wg20(20), xg80(80), wg80(80)
  real(dp) :: wt(m), signal(m)
  real(dp) :: tht, thh, bias, viid, var1, lag, vcond, vpos, mse
  real(dp) :: mean(3), sd(3), meanmc(3), sdmc(3)
  real(dp), parameter :: refmean(3) = [0.03196247478993639_dp, 0.03196247478993639_dp, 0.03241037637270396_dp]
  real(dp), parameter :: refsd(3) = [0.00101464143324464_dp, 0.00175570586446574_dp, 0.00116379624286347_dp]
  character(len = 12), parameter :: model(3) = [character(len = 12) :: 'iid', 'AR(1)', 'contaminated']
  logical :: pass
  ! Reference moments from separate quadrature and covariance calculations.

  900 format(3i5, 3(2x, 1pd22.14))
  910 format(a43, 2x, 1pd22.14)
  920 format(a12, 4(2x, 1pd20.12))

  seed = pm_seed
  x0 = 1.0_dp
  y0 = 0.5_dp
  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  sigma = 0.37_dp
  w = 0.5_dp
  rho = 0.5_dp
  offset = 0.10_dp
  outsig = 1.0_dp
  p = real(nout, dp)/real(m, dp)

  call gauss_legendre(20, xg20, wg20)
  call gauss_legendre(80, xg80, wg80)
  tht = gaussian_reference(x0, y0, xobs, yobs, zobs, tp, w, xg80, wg80, 80)

  write(*, *) 'GaN fixed-budget comparison: M=1200, sigma=0.37'
  write(*, *) '   Nx   Ny    m                variance', '                   bias                    MSE'
  do icase = 1, 3
    nx = nxl(icase)
    ny = nyl(icase)
    ms = msl(icase)
    call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg20, wg20, 20, q0, q1x, q1y, qxy)
    call nodes(nx, ny, ms, x0, y0, w, q0, q1x, q1y, qxy, wt, signal)
    thh = dot_product(wt, signal)
    bias = thh-tht
    s = dot_product(wt, wt)
    mse = bias*bias+sigma**2*s
    write(*, 900) nx, ny, ms, sigma**2*s, bias, mse
  end do

  nx = 15
  ny = 5
  ms = 4
  call grid_basis_integrals(nx, ny, x0, y0, xobs, yobs, zobs, tp, xg20, wg20, 20, q0, q1x, q1y, qxy)
  call nodes(nx, ny, ms, x0, y0, w, q0, q1x, q1y, qxy, wt, signal)
  thh = dot_product(wt, signal)
  jweight = sum(wt)
  s = dot_product(wt, wt)
  viid = sigma**2*s

  ! Stationary covariance in the same order as the simulated scan.
  ! LAG at site i is the sum of w(j)*rho**(i-j) over earlier sites.
  var1 = s
  lag = 0.0_dp
  do i = 1, m
    var1 = var1+2.0_dp*wt(i)*lag
    lag = rho*(lag+wt(i))
  end do
  var1 = sigma**2*var1

  ! Law of total variance for a fixed-size random subset.
  vcond = ((1.0_dp-p)*sigma**2+p*outsig**2)*s
  vpos = offset**2*p*(1.0_dp-p)*(m*s-jweight**2)/real(m-1, dp)
  mean(1) = thh
  mean(2) = thh
  mean(3) = thh+p*offset*jweight
  sd(1) = sqrt(viid)
  sd(2) = sqrt(var1)
  sd(3) = sqrt(vcond+vpos)

  write(*, *) 'GaN noise comparison: Nx=15, Ny=5, m=4'
  write(*, *) "Scan order (i,j,k,k'), k' varies fastest"
  write(*, *) 'AR(1) rho:', rho, '  Contaminated sites:', nout
  write(*, *) 'Monte Carlo replicates:', nreal, '  Park-Miller seed: 20261212'
  write(*, 910) 'Reference deficit', tht
  write(*, 910) 'Noiseless fitted deficit', thh
  write(*, 910) 'Fitted minus reference', thh-tht
  write(*, 910) 'Sum of OLS weights', jweight
  write(*, 910) 'Contaminated mean shift (p*a*J)', p*offset*jweight
  write(*, 910) 'Mean of conditional variance', vcond
  write(*, 910) 'Variance of conditional mean', vpos
  call simulate(seed, m, nreal, nout, sigma, rho, offset, outsig, wt, signal, meanmc, sdmc)
  write(*, *) 'Model                 Analytic mean         ', '  Analytic SD               MC mean', '                 MC SD'
  pass = .true.
  do i = 1, 3
    write(*, 920) model(i), mean(i), sd(i), meanmc(i), sdmc(i)
    if (.not. (abs(mean(i)-refmean(i)) <= 5.0e-12_dp .and. abs(sd(i)-refsd(i)) <= 5.0e-12_dp)) then
      write(*, *) model(i), ' analytic moment check: FAIL'
      pass = .false.
    end if
    ! Monte Carlo checks use broad tolerances for sampling error.
    if (.not. (abs(meanmc(i)-mean(i)) <= 5.0_dp*sd(i)/sqrt(real(nreal, dp)) .and. abs(sdmc(i)/sd(i)-1.0_dp) <= 0.05_dp)) then
      write(*, *) model(i), ' Monte Carlo check: FAIL'
      pass = .false.
    end if
  end do
  if (.not. pass) stop 1
  write(*, *) 'Analytic moment and Monte Carlo checks: PASS'

contains

  ! Form paired OLS weights and noiseless values in scan order.
  ! The moments Q are stored with cell index (j-1)*Nx+i.
  subroutine nodes(nx, ny, ms, x0, y0, w, q0, q1x, q1y, qxy, wt, f)
    integer, intent(in) :: nx, ny, ms
    integer :: i, j, k, l, ic, ip
    real(dp), intent(in) :: x0, y0, w
    real(dp) :: hx, hy, xc, yc, x, y, z1, z2, d2, d12
    real(dp), intent(in) :: q0(nx*ny), q1x(nx*ny), q1y(nx*ny), qxy(nx*ny)
    real(dp), intent(out) :: wt(nx*ny*ms*ms), f(nx*ny*ms*ms)

    hx = 2.0_dp*x0/real(nx, dp)
    hy = 2.0_dp*y0/real(ny, dp)
    d2 = real(ms*ms-1, dp)/3.0_dp
    d12 = real(ms*ms-1, dp)**2/(9.0_dp*real(ms*ms, dp))
    ip = 0
    do i = 1, nx
      xc = -x0+(real(i, dp)-0.5_dp)*hx
      do j = 1, ny
        yc = -y0+(real(j, dp)-0.5_dp)*hy
        ic = (j-1)*nx+i
        do k = 1, ms
          z1 = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
          x = xc+0.5_dp*hx*z1
          do l = 1, ms
            z2 = -1.0_dp+(2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp)
            y = yc+0.5_dp*hy*z2
            ip = ip+1
            wt(ip) = q0(ic)/real(ms*ms, dp)+q1x(ic)*z1/d2 +q1y(ic)*z2/d2+qxy(ic)*z1*z2/d12
            f(ip) = exp(-(x*x+y*y)/(w*w))
          end do
        end do
      end do
    end do
  end subroutine nodes

  ! Evaluate the OLS functional on noisy readings at all sites.
  subroutine simulate(seed, m, nreal, nout, sigma, rho, offset, outsig, wt, signal, mean, sd)
    integer(int32), intent(inout) :: seed
    integer, intent(in) :: m, nreal, nout
    integer :: i, j, irep, order(m), saved, left, limit, u
    logical :: outlier(m)
    real(dp), intent(in) :: sigma, rho, offset, outsig, wt(m), signal(m)
    real(dp), intent(out) :: mean(3), sd(3)
    real(dp) :: est(3), err(3), sum1(3), sum2(3)
    real(dp) :: innov

    sum1 = 0.0_dp
    sum2 = 0.0_dp
    innov = sigma*sqrt(1.0_dp-rho*rho)
    do irep = 1, nreal
      est = 0.0_dp
      outlier = .false.
      do i = 1, m
        order(i) = i
      end do
      ! Partial Fisher-Yates shuffle with rejection for uniform indices.
      do i = 1, nout
        left = m-i+1
        limit = 2147483646-mod(2147483646, left)
        do
          u = next_park_miller(seed) - 1
          if (u < limit) exit
        end do
        j = i+mod(u, left)
        saved = order(j)
        order(j) = order(i)
        order(i) = saved
        outlier(saved) = .true.
      end do
      do i = 1, m
        err(1) = sigma*next_normal(seed)
        if (i == 1) then
          err(2) = sigma*next_normal(seed)
        else
          err(2) = rho*err(2)+innov*next_normal(seed)
        end if
        if (outlier(i)) then
          err(3) = offset+outsig*next_normal(seed)
        else
          err(3) = sigma*next_normal(seed)
        end if
        est = est+wt(i)*(signal(i)+err)
      end do
      sum1 = sum1+est
      sum2 = sum2+est**2
    end do
    mean = sum1/real(nreal, dp)
    sd = sqrt((sum2-real(nreal, dp)*mean**2)/real(nreal-1, dp))
  end subroutine simulate

  ! Box-Muller standard normal with uniforms strictly in (0,1).
  real(dp) function next_normal(seed)
    integer(int32), intent(inout) :: seed
    real(dp) :: u, v
    u = real(next_park_miller(seed), dp)/2147483647.0_dp
    v = real(next_park_miller(seed), dp)/2147483647.0_dp
    next_normal = sqrt(-2.0_dp*log(u))*cos(6.283185307179586_dp*v)
  end function next_normal

end program gan
