! MPFR arithmetic returns the direction of rounding. Use round to nearest throughout.
module multiprecision
  use iso_c_binding
  implicit none
  integer(c_int), parameter :: nearest = 0

  interface
    integer(c_int) function add(z,x,y,rnd) bind(c,name='mpfr_add')
      import
      type(c_ptr), value :: z,x,y
      integer(c_int), value :: rnd
    end function
    integer(c_int) function sub(z,x,y,rnd) bind(c,name='mpfr_sub')
      import
      type(c_ptr), value :: z,x,y
      integer(c_int), value :: rnd
    end function
    integer(c_int) function mul(z,x,y,rnd) bind(c,name='mpfr_mul')
      import
      type(c_ptr), value :: z,x,y
      integer(c_int), value :: rnd
    end function
    integer(c_int) function div(z,x,y,rnd) bind(c,name='mpfr_div')
      import
      type(c_ptr), value :: z,x,y
      integer(c_int), value :: rnd
    end function
    integer(c_int) function exponential(y,x,rnd) bind(c,name='mpfr_exp')
      import
      type(c_ptr), value :: y,x
      integer(c_int), value :: rnd
    end function
    integer(c_int) function root(y,x,rnd) bind(c,name='mpfr_sqrt')
      import
      type(c_ptr), value :: y,x
      integer(c_int), value :: rnd
    end function
    integer(c_int) function error_function(y,x,rnd) bind(c,name='mpfr_erf')
      import
      type(c_ptr), value :: y,x
      integer(c_int), value :: rnd
    end function
    integer(c_int) function complement(y,x,rnd) bind(c,name='mpfr_erfc')
      import
      type(c_ptr), value :: y,x
      integer(c_int), value :: rnd
    end function
    subroutine allocate_numbers(x,n,bits) bind(c)
      import
      type(c_ptr) :: x(*)
      integer(c_int), value :: n,bits
    end subroutine
    subroutine release_numbers(x,n) bind(c)
      import
      type(c_ptr) :: x(*)
      integer(c_int), value :: n
    end subroutine
    subroutine format_number(x,fmt,out,capacity) bind(c)
      import
      type(c_ptr), value :: x
      character(kind=c_char), intent(in) :: fmt(*)
      character(kind=c_char), intent(out) :: out(*)
      integer(c_size_t), value :: capacity
    end subroutine
    integer(c_int) function set(x,value,rnd) bind(c,name='mpfr_set_d')
      import
      type(c_ptr), value :: x
      real(c_double), value :: value
      integer(c_int), value :: rnd
    end function
    integer(c_int) function set_pi(x,rnd) bind(c,name='mpfr_const_pi')
      import
      type(c_ptr), value :: x
      integer(c_int), value :: rnd
    end function
    integer(c_int) function compare_abs(x,y) bind(c,name='mpfr_cmpabs')
      import
      type(c_ptr), value :: x,y
    end function
    subroutine swap(x,y) bind(c,name='mpfr_swap')
      import
      type(c_ptr), value :: x,y
    end subroutine
  end interface

contains
  function decimal(x,fmt) result(text)
    type(c_ptr), intent(in) :: x
    character(*), intent(in) :: fmt
    character(72) :: text
    call format_number(x,fmt//c_null_char,text,len(text,kind=c_size_t))
    text(index(text,c_null_char):) = ' '
  end function
end module multiprecision
