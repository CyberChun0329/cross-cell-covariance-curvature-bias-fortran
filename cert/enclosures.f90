! Rigorous finite-grid bias bounds for exact-moment estimators.
! Build with a Fortran 2018 compiler providing selected_int_kind(38).
! See README.md for the integer scales, derivations and range checks.
module integer_enclosures
   implicit none
   private
   integer, parameter, public :: ik = selected_int_kind(38)
   integer(ik), parameter, public :: fine = 10_ik**18, coarse = 10_ik**9
   integer(ik), parameter :: guard = 10_ik**24
   type, public :: interval
      integer(ik) :: lo = 0, hi = 0
   end type
   type(interval), save :: pi_f, c_f, pi_c, c_c
   integer(ik), save :: series_den(0:13)
   interface operator(+)
      module procedure add
   end interface
   interface operator(-)
      module procedure subtract
   end interface
   interface operator(*)
      module procedure times
   end interface
   public :: operator(+), operator(-), operator(*), ceiling_ratio, initialise, kernel, display, print_cap
contains
   pure function add(a,b) result(x)
      type(interval), intent(in) :: a,b
      type(interval) :: x
      x = interval(a%lo+b%lo,a%hi+b%hi)
   end function

   pure function subtract(a,b) result(x)
      type(interval), intent(in) :: a,b
      type(interval) :: x
      x = interval(a%lo-b%hi,a%hi-b%lo)
   end function

   pure function times(m,a) result(x)
      integer, intent(in) :: m
      type(interval), intent(in) :: a
      type(interval) :: x
      x = interval(min(m*a%lo,m*a%hi),max(m*a%lo,m*a%hi))
   end function

   pure function ceiling_ratio(a,b) result(x)
      integer(ik), intent(in) :: a,b
      integer(ik) :: x
      if (b <= 0) error stop "Nonpositive denominator"
      x = a/b
      if (mod(a,b) > 0) x = x+1
   end function

   ! Rescale endpoints, allowing signed numerators. Integer division truncates to zero.
   pure function divide(a,b) result(x)
      type(interval), intent(in) :: a
      integer(ik), intent(in) :: b
      type(interval) :: x
      x = interval(-ceiling_ratio(-a%lo,b),ceiling_ratio(a%hi,b))
   end function

   pure function atan_inverse(n,last) result(a)
      integer, intent(in) :: n,last
      type(interval) :: a,term
      integer(ik) :: power,den
      integer :: j
      ! The odd partial sum is a lower bound, the preceding even sum an upper bound.
      if (mod(last,2) /= 1) error stop "Atan truncation"
      power = n
      a = interval()
      do j = 0,last
         den = (2*j+1)*power
         term = interval(guard/den,ceiling_ratio(guard,den))
         if (j == last) then
            a%lo = a%lo-term%hi
            exit
         end if
         if (mod(j,2) == 0) then
            a = a+term
         else
            a = a-term
         end if
         power = power*n*n
      end do
   end function

   pure function isqrt(w,scale) result(x)
      integer(ik), intent(in) :: w,scale
      integer(ik) :: x,y
      if (w <= 0 .or. w > 4*scale**2) error stop "Root domain"
      x = 2*scale
      do
         y = (x+w/x)/2
         if (y >= x) exit
         x = y
      end do
      if (x*x > w .or. (x+1)**2 <= w) error stop "Integer square root"
   end function

   ! floor(a*b/d) without forming a*b. All three arguments are positive.
   pure function product_ratio(a,b,d) result(x)
      integer(ik), intent(in) :: a,b,d
      integer(ik) :: x
      x = (a/d)*b + (mod(a,d)*b)/d
   end function

   subroutine initialise()
      type(interval) :: pi_g
      integer(ik) :: factorial,lo,hi
      integer :: j
      pi_g = 16*atan_inverse(5,17)-4*atan_inverse(239,5)
      pi_f = divide(pi_g,guard/fine)
      ! c = 2/sqrt(10*pi). Integer square roots need only the floored radicand.
      lo = product_ratio(4*fine**2,fine,10*pi_f%hi)
      hi = product_ratio(4*fine**2,fine,10*pi_f%lo)
      c_f = interval(isqrt(lo,fine),isqrt(hi,fine)+1)
      pi_c = divide(pi_f,fine/coarse)
      c_c = divide(c_f,fine/coarse)
      if (pi_c%lo /= 3141592653_ik .or. pi_c%hi /= 3141592654_ik) error stop "Pi interval"
      if (c_c%lo /= 356824823_ik .or. c_c%hi /= 356824824_ik) error stop "Kernel constant interval"
      if (10*pi_c%hi*c_c%lo**2 >= 4*coarse**3 .or. 10*pi_c%lo*c_c%hi**2 <= 4*coarse**3) &
         error stop "Kernel constant inequalities"
      factorial = 1
      do j = 0,13
         factorial = factorial*max(j,1)
         series_den(j) = factorial*(2*j+1)*(2*j+3)
      end do
      if (coarse*11_ik**5 >= 160_ik**5*series_den(5)) error stop "Fifth-order remainder"
      write(*,'(a,i0,a,i0,a)') "pi [",pi_f%lo,", ",pi_f%hi,"] in 1e-18 units"
      write(*,'(a,i0,a,i0,a)') "2/sqrt(10*pi) [",c_f%lo,", ",c_f%hi,"] in 1e-18 units"
   end subroutine

   pure function fine_series(r2,d2) result(s)
      integer(ik), intent(in) :: r2,d2
      type(interval) :: s,t
      integer :: j
      ! At degree 13 the coefficient is either 0 (sum through 12) or 1/den(13).
      ! One interval Horner pass encloses both, reversing endpoints at each step.
      s = interval(0_ik,ceiling_ratio(fine,series_den(13)))
      do j = 12,0,-1
         t = interval(fine/series_den(j),ceiling_ratio(fine,series_den(j)))
         s = t-divide(interval(r2*s%lo,r2*s%hi),40*d2)
      end do
   end function

   pure function coarse_series(r2,d2) result(s)
      integer(ik), intent(in) :: r2,d2
      type(interval) :: s
      integer(ik) :: acc,a,b
      integer :: j
      ! Floor each signed term separately. At j=5 the floor is always -1.
      acc = 0
      do j = 0,4
         a = coarse*r2**j
         b = (40*d2)**j*series_den(j)
         if (mod(j,2) == 0) then
            acc = acc+a/b
         else
            acc = acc-ceiling_ratio(a,b)
         end if
      end do
      s = interval(acc-1,acc+5)
   end function

   pure function kernel(radius_squared,d) result(k)
      integer, intent(in) :: radius_squared,d
      integer(ik) :: r2,d2,scale,v
      type(interval) :: k,s,p,c
      r2 = radius_squared
      d2 = int(d,ik)**2
      if (4*r2 < d2 .or. 4*r2 > 11*d2) error stop "Radius outside the domain"
      select case(d)
      case(240)
         scale = fine
         s = fine_series(r2,d2)
         p = pi_f
         c = c_f
      case(64,512,768)
         scale = coarse
         s = coarse_series(r2,d2)
         p = pi_c
         c = c_c
      case default
         error stop "Unverified lattice denominator"
      end select
      v = isqrt(product_ratio(scale**2,d2,r2),scale)
      if (s%lo <= 0 .or. s%lo > s%hi .or. scale*v <= c%hi*s%hi) error stop "Kernel numerator"
      k%lo = (scale*v-c%hi*s%hi)/(8*p%hi)
      k%hi = ceiling_ratio(scale*(v+1)-c%lo*s%lo,8*p%lo)
      if (k%lo <= 0 .or. k%lo > k%hi .or. 10*k%hi >= scale) error stop "Kernel interval"
      if (scale == coarse) then
         if (k%hi-k%lo > 4) error stop "Coarse kernel error exceeds 4e-9"
         k%hi = k%lo+4
      end if
   end function

   function decimal13(a) result(str)
      integer(ik), intent(in) :: a
      character(48) :: str
      integer(ik), parameter :: base = 10_ik**13
      write(str,'(i0,".",i13.13)') abs(a)/base,mod(abs(a),base)
      if (a < 0) str = "-"//trim(str)
   end function

   subroutine display(label,values,den)
      character(*), intent(in) :: label
      type(interval), intent(in) :: values
      integer(ik), intent(in) :: den
      type(interval) :: dec
      if (values%lo > values%hi .or. mod(den,10_ik**13) /= 0) error stop "Display scale"
      dec = divide(values,den/(10_ik**13))
      write(*,'(a)') label//"  ["//trim(decimal13(dec%lo))//", "//trim(decimal13(dec%hi))//"]"
   end subroutine

   subroutine print_cap(label,num,den,cap)
      character(*), intent(in) :: label
      integer(ik), intent(in) :: num,den
      integer(ik), intent(out) :: cap
      integer(ik) :: a,b,t
      if (num <= 0 .or. mod(den,coarse) /= 0) error stop "Cap scale"
      cap = ceiling_ratio(1000*num,den/coarse)
      a = num
      b = den
      do while (b /= 0)
         t = mod(a,b)
         a = b
         b = t
      end do
      write(*,'(a,i0,"/",i0)') label//" exact upper bound ",num/a,den/a
      write(*,'(a,i0)') label//" upper in 1e-12 units ",cap
      if (5000*num >= den .or. cap >= 200000000_ik) error stop "Bias cap not certified"
   end subroutine
end module

program enclosures
   use integer_enclosures
   implicit none
   type :: grid_sums
      type(interval) :: k,minimum,rho,tx,ty,center,error
   end type
   integer(ik) :: q_cap,ols64,ols96
   integer :: unit

   call initialise()
   call check_constants()
   call certify_fine()
   call certify_q(q_cap)
   call certify_ols(64,ols64)
   call certify_ols(96,ols96)
   if (ols96 >= ols64) error stop "OLS refinement"
   open(newunit=unit,file="caps.dat",status="replace",action="write")
   write(unit,'(i0,".",i8.8,"E-04 ",i0,".",i8.8,"E-04")') &
      ols96/10**8,mod(ols96,10_ik**8),q_cap/10**8,mod(q_cap,10_ik**8)
   close(unit)
   print '(a)',"Both 1024-site exact-moment bias bounds are strictly below 1/5000."
   print '(a)',"PASS ENCLOSURES"
contains
   subroutine check_constants()
      ! Coordinates h and c in quarters. Integral numerators have denominator 6*4^3.
      integer, parameter :: h = 2, c = 1, den = 6*4**3
      integer :: all_p,middle,nu,mean
      all_p = 2*h**3
      middle = 2*(h**3-(h-c)**3)
      nu = 12*(h-c)**2
      mean = 2*(c**3+6*c*(h*h-c*c)-6*c*c*(h-c)-(h**3-c**3))
      if (2*c /= h .or. 24*all_p /= den .or. 32*nu /= den .or. &
          2*middle-all_p /= nu .or. mean /= nu) error stop "Midpoint constants"
      print '(a)',"Integral p = 1/24, integral |p-1/32| = 1/32, mean psi = 1/32."
   end subroutine

   subroutine check_faces(n,axial,transverse)
      integer, intent(in) :: n,axial,transverse
      integer :: i,l,r,x,dist8
      do i = 0,n
         ! Coordinates in half spacings. The first and last secants are reused.
         l = 2*max(0,min(i-1,n-2))
         r = l+2
         x = 2*i-1
         if (l < 0 .or. r > 2*(n-1)) error stop "Secant endpoints"
         if (i <= 1 .and. l /= 0) error stop "First secant"
         if (i >= n-1 .and. r /= 2*(n-1)) error stop "Last secant"
         if (l <= x .and. x <= r) then
            dist8 = (x-l)**2+(r-x)**2
         else
            dist8 = 2*(abs(x-l)+abs(r-x))
         end if
         if (dist8 /= merge(8,2,i == 0 .or. i == n)) error stop "Axial distance"
         if (dist8*axial+4*transverse > 8*(axial+transverse)) error stop "Face distance"
      end do
   end subroutine

   subroutine witness(h,b)
      integer, intent(out) :: h(4,4),b(4,4)
      integer :: i,j,u,v,p,lo,hi,moment(4)
      ! u,v are twice the site displacements in spacing units. Scale P by 12.
      moment = 0
      do j = 1,4
         v = 2*j-5
         do i = 1,4
            u = 2*i-5
            p = 3*(u*u+v*v-10)
            moment = moment + p*[1,u,v,u*v]
            lo = 3*((abs(u)-1)**2+(abs(v)-1)**2-10)
            hi = 3*((abs(u)+1)**2+(abs(v)+1)**2-10)
            h(i,j) = p+2
            b(i,j) = max(abs(lo),abs(hi))
            if (lo > h(i,j) .or. h(i,j) > hi) error stop "Witness mean"
         end do
      end do
      if (any(moment /= 0)) error stop "Bilinear orthogonality"
   end subroutine

   subroutine extrema(x,y,rx,ry,d,center,farthest,rho)
      integer, intent(in) :: x,y,rx,ry,d
      type(interval), intent(out) :: center,farthest,rho
      type(interval) :: nearest,left,right
      integer :: z2,near,far,corners(4)
      z2 = (d/2)**2
      near = max(0,abs(x)-rx)**2 + max(0,abs(y)-ry)**2 + z2
      far = (abs(x)+rx)**2 + (abs(y)+ry)**2 + z2
      corners = [(x-rx)**2+(y-ry)**2,(x+rx)**2+(y-ry)**2, &
                 (x-rx)**2+(y+ry)**2,(x+rx)**2+(y+ry)**2]+z2
      if (near /= minval(corners) .or. far /= maxval(corners)) error stop "Radial extrema"
      center = kernel(x*x+y*y+z2,d)
      nearest = kernel(near,d)
      farthest = kernel(far,d)
      if (farthest%hi >= center%lo .or. center%hi >= nearest%lo) error stop "Radial ordering"
      left = nearest-center
      right = center-farthest
      rho = interval(max(left%lo,right%lo),max(left%hi,right%hi))
   end subroutine

   function variation(line) result(tv)
      type(interval), intent(in) :: line(:)
      type(interval) :: tv,delta
      integer :: i
      ! Both zero-padded ends are counted. Interior intervals may overlap.
      tv = line(1)+line(size(line))
      do i = 2,size(line)
         delta = line(i)-line(i-1)
         tv = tv+interval(max(0_ik,delta%lo,-delta%hi),max(delta%hi,-delta%lo))
      end do
      if (tv%lo > 2*maxval(line%lo) .or. tv%hi < 2*maxval(line%hi)) error stop "Unimodal variation"
   end function

   subroutine evaluate_grid(nx,ny,rx,ry,d,sums)
      integer, intent(in) :: nx,ny,rx,ry,d
      type(grid_sums), intent(out) :: sums
      type(interval), allocatable :: grid(:,:)
      type(interval) :: k,minimum,rho
      integer :: i,j,x,y,h(4,4),b(4,4),ix,iy,s2,a
      ! Physical site half-widths are rx/d and ry/d.
      if (2*rx*nx /= 2*d .or. 2*ry*ny /= d) error stop "Grid dimensions"
      call check_faces(nx,rx,ry)
      call check_faces(ny,ry,rx)
      s2 = (2*rx)**2+(2*ry)**2
      a = 4*rx*ry
      ! Taylor and gradient errors in units of 1/(48*d**2).
      select case(d)
      case(240)
         if (2*s2+3*a+6*s2 /= 76) error stop "Square-site variation coefficient"
      case(64)
         if (2*s2+3*a+6*s2 /= 184) error stop "Rectangular-site variation coefficient"
      case default
         error stop "Unverified site grid"
      end select
      call witness(h,b)
      allocate(grid(nx,ny))
      sums = grid_sums()
      do j = 1,ny
         y = -d/2+(2*j-1)*ry
         iy = mod(j-1,4)+1
         do i = 1,nx
            x = -3*d/2+(2*i-1)*rx
            ix = mod(i-1,4)+1
            call extrema(x,y,rx,ry,d,k,minimum,rho)
            grid(i,j) = k
            sums%k = sums%k+k
            sums%minimum = sums%minimum+minimum
            sums%rho = sums%rho+rho
            if (d == 240) then
               sums%center = sums%center+h(ix,iy)*k
               sums%error = sums%error+b(ix,iy)*rho
            end if
         end do
         sums%tx = sums%tx+variation(grid(:,j))
      end do
      do i = 1,nx
         sums%ty = sums%ty+variation(grid(i,:))
      end do
   end subroutine

   subroutine certify_fine()
      type(grid_sums) :: g
      type(interval) :: lower,main,variation_term,face,upper,left,right
      ! Common denominator for bounds in units of 10^(-6).
      integer(ik), parameter :: den = 48*14400_ik**2*(fine/(8*10_ik**6))
      print '(/,a)',"Appendix B.7, 28800 sites (240 by 120), s = 1/120, F = 8"
      call evaluate_grid(240,120,1,1,240,g)
      call display("sum K_j",g%k,fine)
      call display("sum min K",g%minimum,fine)
      call display("sum rho_j",g%rho,fine)
      call display("T_x",g%tx,fine)
      call display("T_y",g%ty,fine)
      lower = 3*g%minimum
      main = 3*g%k
      variation_term = 19*g%rho
      face = 3*(g%tx+g%ty)
      upper = main+variation_term+face
      left = 2*(g%center-g%error)
      right = 2*(g%center+g%error)
      print '(a)',"Bounds in 1e-6 units, rounded outwards"
      call display("(B.13) lower bound on R_*",lower,den)
      call display("(B.12) kernel value term",main,den)
      call display("(B.12) kernel variation term",variation_term,den)
      call display("(B.12) face term",face,den)
      call display("(B.12) B_Q",upper,den)
      call display("OLS quadratic witness absolute-bias lower bound",left,den)
      call display("OLS quadratic witness absolute-bias upper bound",right,den)
      call display("OLS quadratic witness signed bias",interval(-right%hi,-left%lo),den)
      if (100000*lower%lo < 309504*den .or. 100000*lower%hi > 309505*den) error stop "Minimax interval"
      if (100000*upper%lo < 330284*den .or. 100000*upper%hi > 330285*den) error stop "Q interval"
      if (10000*left%lo < 37439*den .or. 10000*right%hi > 45472*den .or. &
         left%hi >= right%lo) error stop "OLS witness interval"
      print '(a)',"3.095 < 1e6 R_* <= 1e6 R(Q) < 3.303 < 3.5 < 3.743 < 1e6 R(OLS)."
   end subroutine

   subroutine certify_q(cap)
      integer(ik), intent(out) :: cap
      type(grid_sums) :: g
      type(interval) :: q
      print '(/,a)',"1024 sites (64 by 16), sx = 1/32, sy = 1/16, F = 8"
      call evaluate_grid(64,16,1,2,64,g)
      q = 15*g%k+92*g%rho+9*g%tx+18*g%ty
      call print_cap("Q",q%hi,64*98304*coarse,cap)
   end subroutine

   subroutine matrices(n,b,c,w)
      integer, intent(in) :: n
      integer(ik), intent(out) :: b(0:n,0:n),c(4,0:n),w(0:n)
      integer(ik) :: mass(0:n,0:n),l(0:n,4),hinge(0:n,0:n),sample(0:n,4),sites(4)
      integer :: j,k
      sites = [1,3,5,7]*(n/8)
      mass = 0
      do j = 1,n
         mass(j-1,j-1) = mass(j-1,j-1)+2
         mass(j,j) = mass(j,j)+2
         mass(j-1,j) = 1
         mass(j,j-1) = 1
      end do
      do j = 0,n
         ! Denominators of L and the mass matrix are 20*n and 6*n.
         l(j,:) = 5*n+4*(2*j-n)*[-3,-1,1,3]
         if (sum(l(j,:)) /= 20*n .or. dot_product(l(j,:),sites) /= 20*n*j) &
            error stop "Affine reproduction"
         if (sum(abs(l(j,:))) > 34*n) error stop "Projection norm"
         do k = 0,n
            hinge(j,k) = max(0,k-j)
         end do
         sample(j,:) = max(0_ik,sites-j)
      end do
      c = matmul(transpose(l),mass)
      b = 20*n*matmul(hinge,mass)-matmul(sample,c)
      if (any(b(0,:) /= 0) .or. any(b(n,:) /= 0)) error stop "Hinge endpoints"
      w = 2
      w(0) = 1
      w(n) = 1
   end subroutine

   subroutine certify_ols(n,cap)
      integer, intent(in) :: n
      integer(ik), intent(out) :: cap
      integer(ik), allocatable :: b(:,:),c(:,:),w(:),z(:,:),v(:,:)
      integer(ik) :: db,dc,ax,ay,zmax,vmax,num_x,num_y,num_k,den
      integer :: i,j,r,s,r2
      type(interval) :: k
      if (n /= 64 .and. n /= 96) error stop "Unverified subdivision count"
      allocate(b(0:n,0:n),c(4,0:n),w(0:n),z(0:n,0:n),v(4,0:n))
      call matrices(n,b,c,w)
      db = 120_ik*n**3
      dc = 120_ik*n**2
      ax = 0
      ay = 0
      zmax = 0
      vmax = 0
      do j = 0,3
         do i = 0,15
            ! Relative to (1/2,0,1/2), in units 1/(8*n).
            do s = 0,n
               do r = 0,n
                  r2 = ((i-12)*n+r)**2+4*((j-2)*n+s)**2+16*n*n
                  k = kernel(r2,8*n)
                  z(r,s) = k%lo
               end do
            end do
            ! Exact Peano integrals at subdivision knots, then trapezoid sums.
            ax = ax+dot_product(w,matmul(abs(matmul(b,z)),w))
            zmax = zmax+maxval(z)
            v = matmul(c,z)
            ay = ay+dot_product(w,sum(abs(matmul(v,transpose(b))),dim=1))
            vmax = vmax+sum(maxval(abs(v),dim=2))
         end do
      end do
      ! Common denominator retains all three contributions until the final ceiling.
      den = 2048*n*n*dc*db*coarse
      num_x = (2*ax+db*zmax)*dc
      num_y = 4*(4*n*ay+db*vmax)
      if (mod(dc*db,800_ik) /= 0) error stop "Replacement denominator"
      num_k = (5*coarse+2048*n*n)*3501*(dc*db/800)
      write(*,'(/,a,i0)') "OLS Peano enclosure, subdivisions per cell axis n = ",n
      write(*,'(a,i0)') "x part upper in 1e-12 units ",ceiling_ratio(1000*num_x,den/coarse)
      write(*,'(a,i0)') "y part upper in 1e-12 units ",ceiling_ratio(1000*num_y,den/coarse)
      write(*,'(a,i0)') "kernel replacement upper in 1e-12 units ",ceiling_ratio(1000*num_k,den/coarse)
      call print_cap("OLS",num_x+num_y+num_k,den,cap)
   end subroutine
end program
