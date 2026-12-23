program grid_probe
 use, intrinsic :: iso_fortran_env, only: dp=>real64
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
 integer,parameter::n=4097
 real(dp),parameter::h=.1875_dp,lo=.175_dp,step=.15_dp/(n-1),s=.1_dp,cen=.25_dp
 real(dp)::wx(3),wy(3),w(64,16),tx,ty,q0,qmax,allow,k,bv,v0,d,f,x,y
 integer::i,j,u,m,ios,ix,iy
 character(500)::line,arg
 logical ::good
 ix=1545; iy=1545
 call get_command_argument(2,arg)
 if (len_trim(arg)>0) read(arg,*) ix
 call get_command_argument(3,arg)
 if (len_trim(arg)>0) read(arg,*) iy
 call get_command_argument(1,arg)
 tx=lo+step*(ix-1);ty=lo+step*(iy-1)
 wx=spike(tx);wy=spike(ty);w=0
 do i=1,3
  do j=1,3
   w(1+(i-1)*6,1+(j-1)*3)=wx(i)*wy(j)
  end do
 end do
 q0=cov(wx,cen)*cov(wy,cen);qmax=cov(wx,tx)*cov(wy,ty)
 allow=(16._dp*exp(-2._dp)+6._dp*exp(-1._dp))*sum(abs(w))**2*step**2/(4*lo**2)
 if(trim(arg)=='make')then
  open(newunit=u,file='table2_inputs.dat',status='replace')
  write(u,*)16,4,4,1._dp/32,1._dp/16,s,.5_dp,cen,cen
  write(u,*)s*s*sum(w*w),0._dp,s*s*q0,.01_dp,0._dp
  write(u,'(es26.17)')w
  close(u)
  print '(a,2i6,4es23.14)','expected ix iy x y sampled unrounded ',ix,iy,tx,ty,sqrt(qmax/q0),sqrt((qmax+allow)/q0)
 else if(trim(arg)=='check')then
  open(newunit=u,file='kappa.dat',status='old')
  read(u,*)k,bv,v0
  close(u)
  open(newunit=u,file='14.txt',status='old')
  do
   read(u,'(a)',iostat=ios)line
   if(ios/=0) error stop 'No fine grid'
   read(line,*,iostat=ios)d,m,f,x,y
   if(ios/=0) cycle
   if(m==n .and. abs(d-.30_dp)<1.e-8_dp)exit
  end do
  close(u)
  if(.not.all(ieee_is_finite([k,bv,v0,x,y,f]))) error stop 'Nonfinite'
  print '(a,2i6,4es23.14)','observed ix iy x y sampled unrounded ',1+nint((x-lo)/step),1+nint((y-lo)/step),x,y,f,bv
  good=abs(tx-x)<5.1e-11_dp.and.abs(ty-y)<5.1e-11_dp.and.abs(f-sqrt(qmax/q0))<5.1e-11_dp.and. &
       abs(bv-sqrt((qmax+allow)/q0))<2e-14_dp.and.abs(v0-s*s*q0)<2e-14_dp
  if(.not.good) error stop 'Analytic peak index mismatch'
  if(k/=ceiling(100*sqrt((qmax+allow)/q0))/100._dp) error stop 'Rounded bound mismatch'
 else
  error stop 'Expected make or check'
 end if
contains
 pure function spike(t) result(a)
  real(dp),intent(in)::t
  real(dp)::a(3)
  a=[1._dp,1._dp,-1._dp/(1+4*exp(-1.5_dp*(h/t)**2))]
 end function
 pure function cov(a,t)result(v)
  real(dp),intent(in)::a(3),t
  real(dp)::v
  integer::p,r
  v=0
  do p=1,3
   do r=1,3
    v=v+a(p)*a(r)*exp(-.5_dp*((p-r)*h/t)**2)
   end do
  end do
 end function
end program grid_probe
