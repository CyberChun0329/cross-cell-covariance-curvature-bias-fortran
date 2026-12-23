! Program 13: contrast bias and detection budget (Secs. 5.4.3-5.4.4)
! Profile B uses the two amplitudes from the steady-state normalization.
! Observation (0.5,0,0.5), tp=10, sigma=0.4, M=1200 in the reference designs.

program case4
  use thermal_numerics, only: dp, cell_basis_integrals, gauss_legendre, normal_cdf, read_pcb_amplitudes, thermal_kernel
  implicit none (type, external)

  real(dp) :: concentric_amplitude, displaced_amplitude
  integer, parameter :: maxq = 200
  integer :: nx, ny, ms, m, ia
  real(dp) :: xobs, yobs, zobs, tp, sigma, sig2, delta(2), z
  real(dp) :: tht(3), thh, ba(3), bb(3), sumw2, v75
  real(dp) :: mu, sd2, pow0, pow1
  real(dp) :: sd
  real(dp) :: xg20(maxq), wg20(maxq), xg80(maxq), wg80(maxq)

  910 format(1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14, 2x, 1pd22.14)

  xobs = 0.5_dp
  yobs = 0.0_dp
  zobs = 0.5_dp
  tp = 10.0_dp
  sigma = 0.4_dp
  sig2 = sigma*sigma
  ! contrast is taken from the computed targets below
  z = 1.959963984540054_dp

  call gauss_legendre(20, xg20, wg20)
  call read_pcb_amplitudes(concentric_amplitude, displaced_amplitude)
  call gauss_legendre(80, xg80, wg80)
  tht(1) = theta(1, xobs, yobs, zobs, tp, xg80, wg80, 80)
  tht(2) = theta(2, xobs, yobs, zobs, tp, xg80, wg80, 80)
  tht(3) = theta(3, xobs, yobs, zobs, tp, xg80, wg80, 80)
  delta(1) = tht(1)-tht(2)
  delta(2) = tht(1)-tht(3)
  write(*, *) 'Theta_A  =', tht(1)
  write(*, *) 'Theta_B0 =', tht(2), ' Delta0 =', delta(1)
  write(*, *) 'Theta_B1 =', tht(3), ' Delta1 =', delta(2)

  ! (75,4)
  nx = 15
  ny = 5
  ms = 4
  call fitbias(nx, ny, ms, 1, tht(1), thh, ba(1), sumw2)
  v75 = sig2*sumw2
  call fitbias(nx, ny, ms, 2, tht(2), thh, bb(1), sumw2)
  call fitbias(nx, ny, ms, 3, tht(3), thh, bb(2), sumw2)
  write(*, *) '=============================================='
  write(*, *) 'Bias at (15,5,4), m=4'
  write(*, *) 'Theta_A bias_A'
  write(*, 910) tht(1), ba(1)
  write(*, *) 'contrast bias, concentric = ', ba(1)-bb(1)
  write(*, *) 'contrast bias, displaced  = ', ba(1)-bb(2)
  write(*, *) 'V per profile = ', v75
  sd2 = sqrt(2.0_dp*v75)
  mu = delta(1)+(ba(1)-bb(1))
  write(*, *) 'SD =', sd2, ' mu0 =', mu, ' power0 =', normal_cdf(abs(mu)/sd2-z)+normal_cdf(-abs(mu)/sd2-z)

  ! (4,3,10)
  nx = 4
  ny = 3
  ms = 10
  call fitbias(nx, ny, ms, 1, tht(1), thh, ba(2), sumw2)
  call fitbias(nx, ny, ms, 2, tht(2), thh, bb(1), sumw2)
  call fitbias(nx, ny, ms, 3, tht(3), thh, bb(2), sumw2)
  write(*, *) '=============================================='
  write(*, *) 'Bias at (4,3,10), m=10'
  write(*, *) 'Theta_A bias_A'
  write(*, 910) tht(1), ba(2)
  write(*, *) 'contrast bias, concentric = ', ba(2)-bb(1)
  write(*, *) 'contrast bias, displaced  = ', ba(2)-bb(2)
  write(*, *) 'V per profile = ', sig2*sumw2

  ! budget scan
  write(*, *) '=============================================='
  write(*, *) 'Budget scan (paper Sec. 5.4.3)'
  write(*, *) 'NX NY M SD; powers on following line'
  do ia = 1, 4
    if (ia == 1) then
      nx = 15
      ny = 5
    else if (ia == 2) then
      nx = 23
      ny = 12
    else if (ia == 3) then
      nx = 27
      ny = 14
    else
      nx = 30
      ny = 15
    end if
    ms = 4
    m = nx*ny*ms*ms
    call fitbias(nx, ny, ms, 1, tht(1), thh, ba(1), sumw2)
    sd = sqrt(2.0_dp*sig2*sumw2)
    call fitbias(nx, ny, ms, 2, tht(2), thh, bb(1), sumw2)
    mu = delta(1)+(ba(1)-bb(1))
    pow0 = normal_cdf(abs(mu)/sd-z)+normal_cdf(-abs(mu)/sd-z)
    call fitbias(nx, ny, ms, 3, tht(3), thh, bb(2), sumw2)
    mu = delta(2)+(ba(1)-bb(2))
    pow1 = normal_cdf(abs(mu)/sd-z)+normal_cdf(-abs(mu)/sd-z)
    write(*, 910) real(nx, dp), real(ny, dp), real(m, dp), sd
    write(*, *) '   power concentric =', pow0, ' power displaced  =', pow1
  end do
  write(*, *) '=============================================='

contains

  subroutine fitbias(nx, ny, ms, mode, tht, thh, bias, sumw2)
    integer, intent(in) :: nx, ny, ms, mode
    integer :: i, j, k, l
    real(dp), intent(in) :: tht
    real(dp), intent(out) :: thh, bias, sumw2
    real(dp) :: xc, yc, hx, hy, z1, z2, fv
    real(dp) :: q0, q1x, q1y, qxy
    real(dp) :: s0, s1, s2, s12, b0, b1, b2, b3, w
    hx = 2.0_dp/real(nx, dp)
    hy = 1.0_dp/real(ny, dp)
    thh = 0.0_dp
    sumw2 = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        xc = -1.0_dp+(real(i, dp)-0.5_dp)*hx
        yc = -0.5_dp+(real(j, dp)-0.5_dp)*hy
        call cell_basis_integrals(xc-0.5_dp*hx, xc+0.5_dp*hx, yc-0.5_dp*hy, yc+0.5_dp*hy, 0.5_dp, q0, q1x, q1y, qxy)
        s0 = 0.0_dp
        s1 = 0.0_dp
        s2 = 0.0_dp
        s12 = 0.0_dp
        do k = 1, ms
          z1 = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
          do l = 1, ms
            z2 = -1.0_dp+(2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp)
            fv = prof(mode, xc+0.5_dp*hx*z1, yc+0.5_dp*hy*z2)
            s0 = s0+fv
            s1 = s1+fv*z1
            s2 = s2+fv*z2
            s12 = s12+fv*z1*z2
          end do
        end do
        b0 = s0/real(ms*ms, dp)
        b1 = s1/((real(ms*ms, dp)-1.0_dp)/3.0_dp)
        b2 = s2/((real(ms*ms, dp)-1.0_dp)/3.0_dp)
        b3 = s12/((real(ms*ms, dp)-1.0_dp)**2/ (9.0_dp*real(ms*ms, dp)))
        thh = thh+b0*q0+b1*q1x+b2*q1y+b3*qxy
        do k = 1, ms
          z1 = -1.0_dp+(2.0_dp*real(k, dp)-1.0_dp)/real(ms, dp)
          do l = 1, ms
            z2 = -1.0_dp+(2.0_dp*real(l, dp)-1.0_dp)/real(ms, dp)
            w = q0/real(ms*ms, dp) +q1x/((real(ms*ms, dp)-1.0_dp)/3.0_dp)*z1 +q1y/((real(ms*ms, dp)-1.0_dp)/3.0_dp)*z2 +qxy/ &
              ((real(ms*ms, dp)-1.0_dp)**2/ (9.0_dp*real(ms*ms, dp)))*z1*z2
            sumw2 = sumw2+w*w
          end do
        end do
      end do
    end do
    bias = thh-tht
  end subroutine fitbias

  real(dp) function prof(mode, x, y)
    integer, intent(in) :: mode
    real(dp), intent(in) :: x, y
    if (mode == 1) then
      prof = exp(-(x*x+y*y)/0.25_dp)
    else if (mode == 2) then
      prof = concentric_amplitude*exp(-(x*x+y*y)/0.3025_dp)
    else
      prof = displaced_amplitude*exp(-((x-0.10_dp)**2+y*y)/0.3025_dp)
    end if
  end function prof

  real(dp) function theta(mode, xobs, yobs, zobs, tp, xg, wg, np)
    integer, intent(in) :: mode, np
    integer :: k, l
    real(dp), intent(in) :: xobs, yobs, zobs, tp, xg(np), wg(np)
    real(dp) :: xi, eta, wx, wy, s
    s = 0.0_dp
    do k = 1, np
      xi = xg(k)
      wx = wg(k)
      do l = 1, np
        eta = 0.5_dp*xg(l)
        wy = 0.5_dp*wg(l)
        s = s+wx*wy*thermal_kernel(xobs, yobs, zobs, tp, xi, eta)* prof(mode, xi, eta)
      end do
    end do
    theta = s
  end function theta

end program case4
