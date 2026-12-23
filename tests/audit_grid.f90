module audit_grid
  use, intrinsic :: iso_fortran_env, only: real64, real128, int8, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none (type, external)
  private
  public :: audit_prepare, audit_begin, audit_check_x, audit_visit, audit_finish
  integer, parameter :: dp = real64, qp = real128
  integer, parameter :: percents(5) = [5, 10, 20, 30, 50], sides(5) = [257, 257, 257, 4097, 257]
  real(dp), parameter :: kernel_tol = 4.0e-15_dp, contraction_tol = 2.0e-12_dp
  integer :: width, height, side, current_axis
  integer(int8), allocatable :: hits(:,:)
  real(qp) :: sx, sy, l0x, l0y, q0, norm1
  real(qp), allocatable :: gram(:,:), trial_x(:), trial_y(:)
  real(dp), allocatable :: kernel_x(:,:), kernel_y(:,:), expected_xh(:,:), y_first(:,:)
  real(dp) :: max_xerr, max_yerr, max_xherr, max_qerr, ref_max
  integer :: ref_ix, ref_iy

contains

  pure function gaussian(lag, spacing, length) result(value)
    integer, intent(in) :: lag
    real(qp), intent(in) :: spacing, length
    real(qp) :: value
    value = exp(-(real(lag,qp)*spacing)**2/(2*length**2))
  end function gaussian

  subroutine audit_prepare(ngx, ngy, weights, spacing_x, spacing_y, lx, ly, reported_q0)
    integer, intent(in) :: ngx, ngy
    real(dp), intent(in) :: weights(:), spacing_x, spacing_y, lx, ly, reported_q0
    real(qp) :: w(ngx,ngy), nom_x(0:ngx-1), nom_y(0:ngy-1)
    integer :: dx, dy, ux, uy

    width = ngx
    height = ngy
    sx = real(spacing_x,qp)
    sy = real(spacing_y,qp)
    l0x = real(lx,qp)
    l0y = real(ly,qp)
    w = reshape(real(weights,qp), [width, height])
    norm1 = sum(abs(w))
    allocate(gram(0:width-1,0:height-1))
    ! Two signed shifts up to reversal, using two-dimensional overlaps.
    do dy = 0, height-1
      uy = height-dy
      do dx = 0, width-1
        ux = width-dx
        gram(dx,dy) = sum(w(:ux,:uy)*w(1+dx:,1+dy:))
        if (dx == 0 .and. dy == 0) cycle
        gram(dx,dy) = 2*gram(dx,dy)
        if (dx > 0 .and. dy > 0) then
          gram(dx,dy) = gram(dx,dy) + 2*sum(w(:ux,1+dy:)*w(1+dx:,:uy))
        end if
      end do
    end do
    do dx = 0, width-1
      nom_x(dx) = gaussian(dx,sx,l0x)
    end do
    do dy = 0, height-1
      nom_y(dy) = gaussian(dy,sy,l0y)
    end do
    q0 = dot_product(nom_x,matmul(gram,nom_y))
    if (q0 <= 0 .or. abs(real(q0,dp)-reported_q0) > contraction_tol) error stop 'central Q discrepancy'
    write(error_unit,'(a,2(1x,es24.15))') 'central Q oracle and program', real(q0,dp), reported_q0
  end subroutine audit_prepare

  subroutine audit_begin(ia, n)
    integer, intent(in) :: ia, n
    integer :: i, k
    real(qp) :: relative_length(n), ex(0:width-1), ey(0:height-1)

    if (n /= sides(ia)) error stop 'unexpected side length'
    side = n
    current_axis = 0
    allocate(hits(n,n), trial_x(n), trial_y(n))
    allocate(kernel_x(width,n), kernel_y(height,n), expected_xh(height,n), y_first(width,n))
    hits = 0
    max_xerr = 0
    max_yerr = 0
    max_xherr = 0
    max_qerr = 0
    ref_max = -huge(ref_max)
    relative_length = 1 + real(percents(ia),qp)*[(2*i-n-1, i=1,n)]/(100.0_qp*(n-1))
    trial_x = l0x*relative_length
    trial_y = l0y*relative_length
    do i = 1, n
      do k = 0, width-1
        ex(k) = gaussian(k,sx,trial_x(i))
      end do
      do k = 0, height-1
        ey(k) = gaussian(k,sy,trial_y(i))
      end do
      kernel_x(:,i) = real(ex,dp)
      kernel_y(:,i) = real(ey,dp)
      expected_xh(:,i) = real(matmul(ex,gram),dp)
      y_first(:,i) = real(matmul(gram,ey),dp)
    end do
  end subroutine audit_begin

  subroutine audit_check_x(ix, actual_x)
    integer, intent(in) :: ix
    real(dp), intent(in) :: actual_x(:)
    real(dp) :: err

    if (ix < 1 .or. ix > side) error stop 'x index outside grid'
    if (size(actual_x) /= width) error stop 'x kernel length discrepancy'
    if (.not. all(ieee_is_finite(actual_x))) error stop 'nonfinite x kernel'
    err = maxval(abs(actual_x-kernel_x(:,ix)))
    if (err > kernel_tol) error stop 'x kernel at contraction discrepancy'
    max_xerr = max(max_xerr,err)
    current_axis = ix
  end subroutine audit_check_x

  subroutine audit_visit(ix, iy, actual_xh, actual_y, q)
    integer, intent(in) :: ix, iy
    real(dp), intent(in) :: actual_xh(:), actual_y(:), q
    real(dp) :: err_y, err_xh, expected_q, err_q

    if (ix < 1 .or. ix > side .or. iy < 1 .or. iy > side) error stop 'site outside grid'
    if (current_axis /= ix) error stop 'unchecked x kernel at site'
    if (hits(iy,ix) /= 0) error stop 'duplicate site'
    if (size(actual_xh) /= height .or. size(actual_y) /= height) error stop 'operand length discrepancy'
    if (.not. all(ieee_is_finite(actual_y))) error stop 'nonfinite y operand'
    if (.not. all(ieee_is_finite(actual_xh))) error stop 'nonfinite x contraction'
    err_y = maxval(abs(actual_y-kernel_y(:,iy)))
    if (err_y > kernel_tol) then
      write(error_unit,'(a,2(1x,i0),a,es12.4)') 'y kernel at site ix iy ', ix, iy, ', absolute discrepancy ', err_y
      error stop 'y kernel at use discrepancy'
    end if
    err_xh = maxval(abs(actual_xh-expected_xh(:,ix)))
    if (err_xh > contraction_tol) error stop 'x contraction at use discrepancy'
    ! Independently contract y first, rather than the producer's x-first path.
    expected_q = dot_product(y_first(:,iy),kernel_x(:,ix))
    if (.not. ieee_is_finite(q)) error stop 'nonfinite site Q'
    err_q = abs(expected_q-q)
    if (err_q > contraction_tol) error stop 'site Q discrepancy'
    if (expected_q > ref_max) then
      ref_max = expected_q
      ref_ix = ix
      ref_iy = iy
    end if
    max_yerr = max(max_yerr,err_y)
    max_xherr = max(max_xherr,err_xh)
    max_qerr = max(max_qerr,err_q)
    hits(iy,ix) = 1
  end subroutine audit_visit

  subroutine audit_finish(ia, ix, iy, sampled_q)
    integer, intent(in) :: ia, ix, iy
    real(dp), intent(in) :: sampled_q
    real(qp) :: step, loose, sharp

    if (any(hits /= 1)) error stop 'unvisited site'
    if (ix /= ref_ix .or. iy /= ref_iy) error stop 'maximizer discrepancy'
    if (abs(sampled_q-ref_max) > contraction_tol) error stop 'maximum Q discrepancy'
    write(error_unit,'(a,i0,a,i0,a,i0,a,2i6,a,f15.12)') &
      'delta ',percents(ia),'%, side ',side,', unique sites ',count(hits == 1), &
      ', max indices ',ix,iy,', factor ',sqrt(ref_max/real(q0,dp))
    write(error_unit,'(a,4(1x,es12.4))') 'max abs discrepancies x kernel, y operand, x contraction, site Q', &
      max_xerr,max_yerr,max_xherr,max_qerr
    if (percents(ia) == 30) then
      step = (trial_x(side)-trial_x(1))/(side-1)
      loose = (16*exp(-2.0_qp)+6*exp(-1.0_qp))*(norm1/trial_x(1))**2*step**2/4
      sharp = 2*exp(-0.5_qp)*(norm1/trial_x(1))**2*step**2/4
      write(error_unit,'(a,4(1x,es21.12))') 'oracle allowance, factor (main then sharp)', &
        loose, sqrt((real(ref_max,qp)+loose)/q0), sharp, sqrt((real(ref_max,qp)+sharp)/q0)
    end if
    deallocate(hits,trial_x,trial_y,kernel_x,kernel_y,expected_xh,y_first)
  end subroutine audit_finish
end module audit_grid
