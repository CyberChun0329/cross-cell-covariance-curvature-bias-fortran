! End-to-end check of the weights and variances used by programs 06 and 10.
program gls_audit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use thermal_numerics, only: dp, covariance_form, gauss_legendre, gaussian_correlation, &
    grid_basis_integrals, grid_centers, local_regression_weights
  use verification_math, only: qp, require, solve
  implicit none (type, external)

  integer, parameter :: nx=16, ny=4, ms=4, nc=nx*ny, np=ms*ms, n=nc*np
  real(dp), parameter :: sig2=0.01_dp, true_length=0.05_dp
  real(dp), parameter :: lengths06(*)=[0.05_dp, 0.25_dp, 0.50_dp]
  real(dp), parameter :: ratios10(*)=[0.50_dp, 0.70_dp, 0.85_dp, 1.00_dp, 1.15_dp, 1.30_dp, 1.50_dp]
  real(qp), parameter :: weight_tol=3.0e-15_qp, moment_tol=2.0e-12_qp, variance_tol=1.0e-8_qp
  real(qp) :: basis(np, 4), nodes(ms), ref_weights(n), weight_error, moment_abs, moment_rel
  real(dp) :: hx, hy, xc(nc), yc(nc), q0(nc), qx(nc), qy(nc), qxy(nc), gx(20), wg(20)
  real(dp) :: x(n), y(n), weights(n), ell
  integer :: cell(n), ix(n), iy(n), c, i, j, k, p

  call gauss_legendre(20, gx, wg)
  call grid_centers(nx, ny, 1.0_dp, 0.5_dp, xc, yc, hx, hy)
  call grid_basis_integrals(nx, ny, 1.0_dp, 0.5_dp, 0.5_dp, 0.0_dp, 0.5_dp, 10.0_dp, gx, wg, 20, q0, qx, qy, qxy)

  nodes = [(2*(real(i, qp)-0.5_qp)/ms-1, i=1,ms)]
  k = 0
  do i = 1, ms
    do j = 1, ms
      k = k+1
      basis(k, :) = [1.0_qp, nodes(i), nodes(j), nodes(i)*nodes(j)]
      do c = 1, nc
        p = (c-1)*np+k
        cell(p) = c
        ix(p) = mod(c-1, nx)*ms+i
        iy(p) = ((c-1)/nx)*ms+j
        x(p) = xc(c)+0.5_dp*hx*real(nodes(i), dp)
        y(p) = yc(c)+0.5_dp*hy*real(nodes(j), dp)
      end do
    end do
  end do

  print '(a)', 'GLS production weights vs binary128 full-cell KKT solve'
  print '(a,3es12.3)', 'Tolerances (relative weight, relative moment, relative variance):', weight_tol, moment_tol, variance_tol
  print '(a)', 'case          ell_fit ell_cov  max_cell_weight_rel max_moment_abs max_moment_rel'// &
    '     within_dp       within_qp        cross_dp        cross_qp        total_dp        total_qp      max_var_rel'
  do i = 1, size(lengths06)
    ell = lengths06(i)
    call fit_weights(ell)
    call compare_variances('06', ell, ell, .false.)
  end do
  do i = 1, size(ratios10)
    ell = ratios10(i)*true_length
    call fit_weights(ell)
    call compare_variances('10 assumed', ell, ell, .true.)
    call compare_variances('10 true', ell, true_length, .true.)
  end do
  call check_dense_paths()
  print '(a)', 'PASS: all fitted lengths, variance pairs, and dense routes'

contains

  subroutine fit_weights(length)
    real(dp), intent(in) :: length
    real(qp) :: kkt(np+4, np+4), rhs(np+4, 4), solution(np+4, 4)
    real(qp) :: xlocal(np), ylocal(np), lp, q(4), fitted(np), exact(np), residual
    real(dp) :: moments(4), ols(np)
    integer :: s, t, ic, first, last, status

    lp = real(length, qp)
    xlocal = real(hx, qp)*basis(:, 2)/2
    ylocal = real(hy, qp)*basis(:, 3)/2

    ! Solve [R X; X^T 0][w;lambda]=[0;q] on the whole 16-point cell.
    ! The moment right-hand sides share this matrix in all 64 cells.
    kkt = 0
    do t = 1, np
      do s = 1, np
        kkt(s, t) = exp(-((xlocal(s)-xlocal(t))**2+(ylocal(s)-ylocal(t))**2)/(2*lp**2))
      end do
    end do
    kkt(:np, np+1:) = basis
    kkt(np+1:, :np) = transpose(basis)
    rhs = 0
    do s = 1, 4
      rhs(np+s, s) = 1
    end do
    solution = solve(kkt, rhs)

    weight_error = 0
    moment_abs = 0
    moment_rel = 0
    do ic = 1, nc
      first = (ic-1)*np+1
      last = ic*np
      moments = [q0(ic), qx(ic), qy(ic), qxy(ic)]
      q = real(moments, qp)
      call local_regression_weights(ms, hx, hy, xc(ic), yc(ic), length, length, sig2, &
        moments, weights(first:last), ols, status)
      call require(status == 0, 'production GLS solve failed')
      fitted = real(weights(first:last), qp)
      exact = matmul(solution(:np, :), q)
      ref_weights(first:last) = exact
      call require(all(ieee_is_finite(fitted)) .and. all(ieee_is_finite(exact)), 'nonfinite GLS weight')
      weight_error = max(weight_error, norm2(fitted-exact)/norm2(exact))
      residual = maxval(abs(matmul(fitted, basis)-q))
      moment_abs = max(moment_abs, residual)
      moment_rel = max(moment_rel, residual/maxval(abs(q)))
    end do
  end subroutine

  subroutine compare_variances(case_name, fit_length, cov_length, use_covariance_form)
    character(*), intent(in) :: case_name
    real(dp), intent(in) :: fit_length, cov_length
    logical, intent(in) :: use_covariance_form
    real(dp) :: within, cross, total, cov, term
    real(qp) :: within_ref, cross_ref, total_ref, term_ref, error_rel
    real(qp) :: corr_x(0:nx*ms-1), corr_y(0:ny*ms-1), inv_two_length_sq
    integer :: a, b

    ! The physical grid has dyadic coordinates, so index differences give
    ! exact distances. Cache the high-precision correlation at each lag.
    inv_two_length_sq = 1/(2*real(cov_length, qp)**2)
    do a = 0, ubound(corr_x, 1)
      corr_x(a) = exp(-(a*real(hx, qp)/ms)**2*inv_two_length_sq)
    end do
    do a = 0, ubound(corr_y, 1)
      corr_y(a) = exp(-(a*real(hy, qp)/ms)**2*inv_two_length_sq)
    end do

    within = 0
    cross = 0
    within_ref = 0
    cross_ref = 0
    do a = 1, n
      do b = 1, n
        ! Binary64 point-pair products and summation in program 06.
        cov = sig2*gaussian_correlation(x(a)-x(b), y(a)-y(b), cov_length, cov_length)
        term = weights(a)*cov*weights(b)
        term_ref = ref_weights(a)*ref_weights(b)*corr_x(abs(ix(a)-ix(b)))*corr_y(abs(iy(a)-iy(b)))*real(sig2, qp)
        if (cell(a) == cell(b)) then
          within = within+term
          within_ref = within_ref+term_ref
        else
          cross = cross+term
          cross_ref = cross_ref+term_ref
        end if
      end do
    end do
    total = within+cross
    ! Program 10 reports the full covariance form at two different lengths.
    if (use_covariance_form) total = covariance_form(weights, x, y, n, cov_length, cov_length, sig2)
    total_ref = within_ref+cross_ref
    call require(all(ieee_is_finite([within, cross, total])), 'nonfinite production variance')
    call require(all(ieee_is_finite([within_ref, cross_ref, total_ref])), 'nonfinite reference variance')
    error_rel = max(abs(real(within, qp)/within_ref-1), abs(real(cross, qp)/cross_ref-1), abs(real(total, qp)/total_ref-1))

    print '(a10,2f8.4,3es16.7,6es24.15,es16.7)', case_name, fit_length, cov_length, weight_error, moment_abs, moment_rel, &
      within, within_ref, cross, cross_ref, total, total_ref, error_rel
    call require(weight_error <= weight_tol, 'relative GLS weight error exceeds tolerance')
    call require(moment_rel <= moment_tol, 'GLS moment residual exceeds tolerance')
    call require(error_rel <= variance_tol, 'relative GLS variance error exceeds tolerance')
  end subroutine

  subroutine check_dense_paths()
    real(dp) :: q(4), dense(np), dense_ols(np), usual(9), usual_ols(9)
    integer :: status

    q = [q0(1), qx(1), qy(1), qxy(1)]
    call local_regression_weights(ms, hx, hy, xc(1), yc(1), true_length, true_length, sig2, q, &
      dense, dense_ols, status, force_dense=.true.)
    call require(status == 0, 'four-point dense diagnostic failed')
    call require(all(ieee_is_finite(dense)), 'nonfinite four-point dense weight')
    call require(maxval(abs(matmul(real(dense, qp), basis)-real(q, qp))) < 1.0e-15_qp, &
      'four-point dense diagnostic moments failed')

    call local_regression_weights(3, hx, hy, xc(1), yc(1), true_length, true_length, sig2, q, &
      usual, usual_ols, status)
    call require(status == 0, 'three-point dense fallback failed')
    call local_regression_weights(3, hx, hy, xc(1), yc(1), true_length, true_length, sig2, q, &
      dense(:9), dense_ols(:9), status, force_dense=.true.)
    call require(status == 0, 'explicit three-point dense diagnostic failed')
    call require(all(usual == dense(:9)) .and. all(usual_ols == dense_ols(:9)), 'three-point fallback changed')
  end subroutine
end program
