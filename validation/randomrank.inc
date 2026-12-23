! Independent replay: Gauss quadrature and 5000 Park-Miller replications,
! seed 20261212. Welford accumulation differs from the producer's summation.
subroutine check_random_rank()
 real(dp):: rows(100,20),vals(4),reference(2,3),best
 integer:: n,i,j,k,u,s,idx,cnt,rep,seed,p,q,ios
 character(2048)::l
 character(32)::name
 logical::seen(42)
 call rr_replay(reference)
 open(newunit=u,file='11.txt',status='old',iostat=s)
 call require(s==0,'11 replay file')
 cnt=0; seen=.false.
 do
  read(u,'(a)',iostat=s) l
  if(s/=0) exit
  p=index(l,'Monte Carlo replicates:'); q=index(l,'Park-Miller seed:')
  if(p>0.or.q>0) then
   call require(p>0.and.q>p,'11 replication and seed label')
   read(l(p+23:q-1),*,iostat=ios) rep
   call require(ios==0,'11 replication label value')
   read(l(q+17:),*,iostat=ios) seed
   call require(ios==0,'11 seed label value')
   call require(rep==5000.and.seed==20261212,'11 replication and seed')
   cnt=cnt+1
  end if
  name=''; vals=0
  read(l,*,iostat=ios) name,vals
  if(ios/=0) cycle
  k=0
  if(trim(name)=='iid') k=1
  if(trim(name)=='AR(1)') k=2
  if(trim(name)=='contaminated') k=3
  if(k==0) cycle
  call require(.not.seen(k),'11 duplicate model')
  seen(k)=.true.
  call approx(vals(3:4),reference(:,k),1.e-12_dp,'11 independent replay sample moments')
 end do
 close(u)
 call require(cnt==1.and.all(seen(1:3)),'11 labels and replay rows')
 call exact_line('17.txt',' four smallest half-widths')
 call numeric('17.txt',9,rows,n)
 call require(n==46,'17 enumeration and ranking row count')
 ! Last-place rounding in the printed table is 5 significant digits.
 do i=1,42
  call require(all(rows(i,4:9)>0),'17 positive allowances and variance')
  call require(rows(i,6)==min(rows(i,4),rows(i,5)),'17 selected bias bound')
  call require(abs(rows(i,8)**2/rows(i,7)-1)<1.6e-4_dp,'17 SD and variance')
  call require(abs((rows(i,6)+z*rows(i,8))/rows(i,9)-1)<1.1e-4_dp,'17 additive width')
 end do
 seen=.false.
 do i=1,42
  call require(all(rows(i,1:3)==anint(rows(i,1:3))),'17 integral design')
  call require(all(rows(i,1:3)>0).and.rows(i,3)>=2,'17 positive design')
  call require(rows(i,1)*rows(i,2)*rows(i,3)**2==1200,'17 design budget')
  do j=1,i-1
   call require(any(rows(i,1:3)/=rows(j,1:3)),'17 duplicate enumeration design')
  end do
 end do
 ! Exactly 42 distinct feasible designs exhaust the 42 possibilities.
 do i=43,46
  idx=0
  do j=1,42
   if(all(rows(i,1:3)==rows(j,1:3))) idx=j
  end do
  call require(idx>0,'17 ranked design exists')
  call require(.not.seen(idx),'17 duplicate ranked design')
  call approx(rows(i,4:9),rows(idx,4:9),0._dp,'17 ranked row correspondence')
  best=minval(rows(1:42,9),mask=.not.seen)
  ! Rank using exactly the same printed values in both blocks.
  call require(rows(idx,9)==best,'17 ranking by half-width')
  seen(idx)=.true.
 end do
end subroutine check_random_rank

  subroutine rr_legendre(n, points, weights)
    real(dp), parameter :: pi=acos(-1._dp)
    integer, intent(in) :: n
    real(dp), intent(out) :: points(n), weights(n)
    real(dp) :: x, working, previous, new, deriv, delta
    integer :: i, k, it
    do i = 1, (n+1)/2
      x = cos(pi*(real(i,dp)-0.25_dp)/(real(n,dp)+0.5_dp))
      do it = 1, 30
        previous = 1.0_dp
        working = x
        do k = 2, n
          new = ((2*k-1)*x*working-(k-1)*previous)/k
          previous = working
          working = new
        end do
        deriv = n*(previous-x*working)/(1-x*x)
        delta = working/deriv
        x = x - delta
        if (abs(delta) <= 2*epsilon(x)) exit
      end do
      if (it > 30) error stop 'Legendre roots did not converge'
      points(i) = -x
      points(n+1-i) = x
      weights(i) = 2/((1-x*x)*deriv*deriv)
      weights(n+1-i) = weights(i)
    end do
  end subroutine rr_legendre

  elemental real(dp) function rr_kernel(x, y)
    real(dp), parameter :: pi=acos(-1._dp)
    real(dp), intent(in) :: x, y
    real(dp), parameter :: z = 0.5_dp, pulse = 10.0_dp
    real(dp) :: r2, r, q
    r2 = z*z+(x-0.5_dp)**2+y*y
    r = sqrt(r2)
    q = r/(2*sqrt(pulse))
    rr_kernel = z/(2*pi*r2*r)*(pulse*erf(q) - r*sqrt(pulse/pi)*exp(-q*q) + 0.5_dp*r2*erfc(q))
  end function rr_kernel

  real(dp) function reference_deficit()
    real(dp) :: node(80), weight(80), x, y
    integer :: i, j
    call rr_legendre(80, node, weight)
    reference_deficit = 0
    do i = 1, size(node)
      x = node(i)
      do j = 1, size(node)
        y = 0.5_dp*node(j)
        reference_deficit = reference_deficit + 0.5_dp*weight(i)*weight(j)*rr_kernel(x,y)*exp(-4*(x*x+y*y))
      end do
    end do
  end function reference_deficit

  subroutine rr_build_weights(nx, ny, stencil, order, weights, signal)
    integer, intent(in) :: nx, ny, stencil, order
    real(dp), intent(out) :: weights(stencil,stencil,ny,nx), signal(stencil,stencil,ny,nx)
    real(dp) :: node(order), quad(order), sx(stencil), responses(4), diag(4)
    real(dp) :: hx, hy, cx, cy, qx, qy, x, y, integration_weight
    integer :: i, j, k, l
    call rr_legendre(order, node, quad)
    sx = [(real(2*k-1-stencil,dp)/stencil, k=1,stencil)]
    diag = [real(stencil**2,dp), stencil*sum(sx*sx), stencil*sum(sx*sx), sum(sx*sx)**2]
    hx = 1.0_dp/nx
    hy = 0.5_dp/ny
    do i = 1, nx
      cx = -1+(2*i-1)*hx
      do j = 1, ny
        cy = -0.5_dp+(2*j-1)*hy
        responses = 0
        do k = 1, order
          qx = node(k)
          do l = 1, order
            qy = node(l)
            integration_weight = rr_kernel(cx+hx*qx,cy+hy*qy)*quad(k)*quad(l)
            responses = responses + integration_weight*[1.0_dp, qx, qy, qx*qy]
          end do
        end do
        responses = hx*hy*responses/diag
        do k = 1, stencil
          x = cx+hx*sx(k)
          do l = 1, stencil
            y = cy+hy*sx(l)
            weights(l,k,j,i) = sum(responses*[1.0_dp, sx(k), sx(l), sx(k)*sx(l)])
            signal(l,k,j,i) = exp(-4*(x*x+y*y))
          end do
        end do
      end do
    end do
  end subroutine rr_build_weights
subroutine rr_replay(result)
 use iso_fortran_env, only: int64
 real(dp),intent(out)::result(2,3)
 real(dp)::w4(4,4,5,15),f4(4,4,5,15),w(1200),f(1200),mean(3),m2(3),x(3),delta(3),ar,affected
 integer(int64)::state
 integer::r,i,j,left,lim,order(1200),saved,u
 logical::chosen(1200)
 call rr_build_weights(15,5,4,20,w4,f4)
 w=reshape(w4,[1200]); f=reshape(f4,[1200])
 state=20261212_int64; mean=0; m2=0
 do r=1,5000
  order=[(i,i=1,1200)]; chosen=.false.
  do i=1,60
   left=1201-i; lim=2147483646-mod(2147483646,left)
   do
    state=modulo(16807_int64*state,2147483647_int64); u=int(state-1)
    if(u<lim) exit
   end do
   j=i+mod(u,left); saved=order(j); order(j)=order(i); order(i)=saved; chosen(saved)=.true.
  end do
  x=0; ar=0
  do i=1,1200
   x(1)=x(1)+w(i)*.37_dp*rr_normal(state)
   ar=.5_dp*ar+merge(.37_dp,.37_dp*sqrt(.75_dp),i==1)*rr_normal(state)
   x(2)=x(2)+w(i)*ar
   x(3)=x(3)+w(i)*merge(1._dp,.37_dp,chosen(i))*rr_normal(state)
  end do
  affected=.1_dp*sum(w,mask=chosen)
  x=x+sum(w*f); x(3)=x(3)+affected
  delta=x-mean; mean=mean+delta/real(r,dp); m2=m2+delta*(x-mean)
 end do
 result(1,:)=mean; result(2,:)=sqrt(m2/4999._dp)
end subroutine rr_replay
real(dp) function rr_normal(state)
 use iso_fortran_env, only: int64
 integer(int64),intent(inout)::state
 real(dp)::a,b
 state=modulo(16807_int64*state,2147483647_int64); a=real(state,dp)/2147483647._dp
 state=modulo(16807_int64*state,2147483647_int64); b=real(state,dp)/2147483647._dp
 rr_normal=sqrt(-2*log(a))*cos(2*acos(-1._dp)*b)
end function rr_normal
