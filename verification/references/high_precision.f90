module high_precision
  use multiprecision
  implicit none
  private
  public :: time_factor, gls_weights, reference_value

  ! Guard bits allow for cancellation in the bordered system at small h/ell.
  integer, parameter :: bits = 320
  type reference_value
    character(72) :: full, rounded
  end type

contains
  function time_factor(radius_tenths) result(value)
    integer, intent(in) :: radius_tenths
    type(reference_value) :: value
    type(c_ptr) :: work(9)
    integer :: status

    call allocate_numbers(work,size(work),bits)
    associate(r=>work(1), t=>work(2), two=>work(3), v=>work(4), root_pi=>work(5), &
              a=>work(6), b=>work(7), c=>work(8), zero=>work(9))
      ! Form the radius from integers so that 1.7 never passes through binary64.
      status = set(t,10.0_c_double,nearest)
      status = set(two,2.0_c_double,nearest)
      status = set(zero,0.0_c_double,nearest)
      status = set(r,real(radius_tenths,c_double),nearest)
      status = div(r,r,t,nearest)
      status = root(v,t,nearest)
      status = mul(v,two,v,nearest)
      status = div(v,r,v,nearest)
      status = set_pi(root_pi,nearest)
      status = root(root_pi,root_pi,nearest)

      ! Eq. (8): t [erf(v) - 2v exp(-v^2)/sqrt(pi)] + r^2 erfc(v)/2.
      status = error_function(a,v,nearest)
      status = mul(b,v,v,nearest)
      status = sub(b,zero,b,nearest)
      status = exponential(b,b,nearest)
      status = mul(b,b,v,nearest)
      status = mul(b,b,two,nearest)
      status = div(b,b,root_pi,nearest)
      status = sub(a,a,b,nearest)
      status = mul(a,a,t,nearest)
      status = complement(c,v,nearest)
      status = mul(c,c,r,nearest)
      status = mul(c,c,r,nearest)
      status = div(c,c,two,nearest)
      status = add(a,a,c,nearest)
      value%full = decimal(a,'%.59RNe')
      value%rounded = decimal(a,'%.39RNf')
    end associate
    call release_numbers(work,size(work))
  end function

  subroutine gls_weights(ratio,intercept,slope)
    real(c_double), intent(in) :: ratio
    type(reference_value), intent(out) :: intercept,slope
    real(c_double), parameter :: z(4) = [-0.75d0,-0.25d0,0.25d0,0.75d0]
    real(c_double) :: system(6,8)
    type(c_ptr) :: a(6,8), work(2)
    integer :: i,j,k,p,status

    ! [R X; X^T 0] with both right-hand sides. The seven ratios and all
    ! exponents -(h/ell)^2 (i-j)^2/32 are exactly representable in binary64.
    system = 0
    do j = 1,4
      do i = 1,4
        system(i,j) = -((i-j)*ratio)**2/32
      end do
    end do
    system(1:4,5) = 1
    system(1:4,6) = z
    system(5:6,1:4) = transpose(system(1:4,5:6))
    system(5,7) = 1
    system(6,8) = 1

    call allocate_numbers(a,size(a),bits)
    call allocate_numbers(work,size(work),bits)
    do j = 1,8
      do i = 1,6
        status = set(a(i,j),system(i,j),nearest)
        if (i<=4 .and. j<=4) status = exponential(a(i,j),a(i,j),nearest)
      end do
    end do

    ! Gaussian elimination with partial pivoting and two back substitutions.
    associate(factor=>work(1), product=>work(2))
      do k = 1,5
        p = k
        do i = k+1,6
          if (compare_abs(a(i,k),a(p,k)) > 0) p = i
        end do
        if (p/=k) then
          do j = k,8
            call swap(a(p,j),a(k,j))
          end do
        end if
        do i = k+1,6
          status = div(factor,a(i,k),a(k,k),nearest)
          do j = k+1,8
            status = mul(product,factor,a(k,j),nearest)
            status = sub(a(i,j),a(i,j),product,nearest)
          end do
        end do
      end do
      do j = 7,8
        do i = 6,1,-1
          do k = i+1,6
            status = mul(product,a(i,k),a(k,j),nearest)
            status = sub(a(i,j),a(i,j),product,nearest)
          end do
          status = div(a(i,j),a(i,j),a(i,i),nearest)
        end do
      end do
    end associate

    intercept = weight(a(1,7))
    slope = weight(a(4,8))
    call release_numbers(work,size(work))
    call release_numbers(a,size(a))
  end subroutine

  function weight(x) result(value)
    type(c_ptr), intent(in) :: x
    type(reference_value) :: value
    integer :: e,position

    value%full = decimal(x,'%.59RNe')
    value%rounded = decimal(x,'%.31RNe')
    ! Match the unpadded decimal exponents in gls_precision.f90.
    position = index(value%rounded,'e')+1
    read(value%rounded(position:),*) e
    write(value%rounded(position:),'(i0)') e
  end function
end module high_precision
