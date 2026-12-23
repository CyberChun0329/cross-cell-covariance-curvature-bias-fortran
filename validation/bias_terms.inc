! Directional bias, quadratic Q and the concentric root are reconstructed below.
! Only the adaptive error estimates in 01 use algorithm-specific reference values.
subroutine check_bias_terms()
 use iso_fortran_env, only: qp=>real128, iostat_end
 integer,parameter::orders(3)=[40,70,110]
 real(dp)::lead(3),q4,q6
 real(dp),parameter::errors(3)=[4.362808612585e-11_dp,6.894343443105e-11_dp,3.768375989795e-11_dp]
 real(dp)::rows(100,20),x(2),root
 real(qp)::amp,lo,hi,mid,vl,vh,vm
 integer::response_rows,unit,stat,count,idx
 character(2048)::ln
 call bias_terms_leading(lead)
 call bias_terms_quadratic(4,q4)
 call bias_terms_quadratic(6,q6)
 call require(abs(q4-q6)<1e-14_dp,'bias terms 16 Q convergence')
 call numeric('01.txt',7,rows,response_rows)
 call require(response_rows==3,'bias terms 01 rows')
 ! Algorithm-specific error estimates, not an error bound on the true error.
 call approx(rows(1:3,4),errors,2e-14_dp,'bias terms 01 composed error regression')
 open(newunit=unit,file='05.txt',status='old',iostat=stat)
 call require(stat==0,'bias terms 05 open');count=0
 do
  read(unit,'(a)',iostat=stat)ln
  if(stat==iostat_end)exit
  call require(stat==0,'bias terms read error')
  idx=index(ln,'leading pred=')
  if(idx==0)cycle
  count=count+1;call require(count<=3,'bias terms 05 leading count')
  call row_values(ln(idx+13:),x(:1),'bias terms 05 leading parse')
  call approx(x(:1),lead(count:count),2e-14_dp,'bias terms 05 leading axes')
 end do
 close(unit);call require(count==3,'bias terms 05 leading count')
 open(newunit=unit,file='16.txt',status='old',iostat=stat)
 call require(stat==0,'bias terms 16 open');count=0
 do
  read(unit,'(a)',iostat=stat)ln
  if(stat==iostat_end)exit
  call require(stat==0,'bias terms read error')
  idx=index(ln,'1e6 |bias_Q|')
  if(idx==0)cycle
  count=count+1
  call row_values(ln(idx+12:),x(:1),'bias terms 16 Q parse')
  call approx(x(:1),[abs(q6)*1e6_dp],1e-8_dp,'bias terms 16 Q quadrature')
 end do
 close(unit);call require(count==1,'bias terms 16 Q count')
 ! Independent half-space integral with composite Simpson quadrature. Bracket
 ! the root physically, rather than merely checking agreement among orders.
 amp=response_total(.5_qp,0._qp,0._qp,4096,1)/response_total(.55_qp,0._qp,0._qp,4096,1)
 lo=4.525525_qp;hi=4.525535_qp
 vl=response_total(.5_qp,0._qp,lo,4096,0)-amp*response_total(.55_qp,0._qp,lo,4096,0)
 vh=response_total(.5_qp,0._qp,hi,4096,0)-amp*response_total(.55_qp,0._qp,hi,4096,0)
 call require(vl>0.and.vh<0,'bias terms root physical bracket')
 open(newunit=unit,file='experiments.txt',status='old',iostat=stat)
 call require(stat==0,'bias terms experiments open');count=0
 do
  read(unit,'(a)',iostat=stat)ln
  if(stat==iostat_end)exit
  call require(stat==0,'bias terms read error')
  if(index(ln,'concentric_zero ')/=1)cycle
  call row_values(ln(17:),x,'bias terms root parse')
  root=x(2)
  count=count+1
  call require(count<=3,'bias terms root count')
  call require(x(1)==real(orders(count),dp),'bias terms root order')
  call require(root>real(lo,dp).and.root<real(hi,dp),'bias terms root reported bracket')
  mid=real(root,qp)
  vm=response_total(.5_qp,0._qp,mid,4096,0)-amp*response_total(.55_qp,0._qp,mid,4096,0)
  call require(abs(vm)<1e-13_qp,'bias terms root residual')
 end do
 close(unit);call require(count==3,'bias terms root count')
end subroutine

 real(dp) function bias_terms_kernel(a,b)
  real(dp),parameter::pi=acos(-1._dp)
  real(dp),intent(in)::a,b
  real(dp)::radius,q,s,term
  integer::p
  radius=sqrt((a-.5_dp)**2+b*b+.25_dp);q=radius**2/40;term=1;s=0
  do p=0,14
   s=s+term/((2*p+1)*(2*p+3));term=-term*q/(p+1)
  enddo
  bias_terms_kernel=(1/radius-2*s/sqrt(10*pi))/(8*pi)
 end function
 subroutine bias_terms_quadratic(ng,result)
  integer,intent(in)::ng
  real(dp),intent(out)::result
  real(dp)::g(ng),w(ng),s,t,cx,cy,hx,hy,lx,ly
  integer::p,q,ip,iq,bx,by
  call bias_terms_gauss(g,w);s=1._dp/120;result=0
  do q=1,120
   cy=(q-.5_dp)*s-.5_dp;by=merge(1,0,q==1)-merge(1,0,q==120)
   do p=1,240
    cx=(p-.5_dp)*s-1;bx=merge(1,0,p==1)-merge(1,0,p==240)
    ! On f=4(x^2+y^2) subtract f and its linear part locally, before integration.
    t=0
    do iq=1,ng
     hy=g(iq)*s/2
     do ip=1,ng
      hx=g(ip)*s/2
      t=t+w(ip)*w(iq)*bias_terms_kernel(cx+hx,cy+hy)*(s*(bx*hx+by*hy)-hx**2-hy**2)
     enddo
    enddo
    result=result+s**2*t+s**4*bias_terms_kernel(cx,cy)*(2-abs(bx)-abs(by))/4
   enddo
  enddo
 end subroutine
 subroutine bias_terms_gauss(x,w)
  real(dp),parameter::pi=acos(-1._dp)
  real(dp),intent(out)::x(:),w(:)
  integer::n,i,j,k
  real(dp)::z,p,d,t,b
  n=size(x)
  do i=1,n
   z=cos(pi*(i-.25_dp)/(n+.5_dp))
   do k=1,12
    p=1;b=0
    do j=1,n
     t=p;p=((2*j-1)*z*p-(j-1)*b)/j;b=t
    enddo
    d=n*(b-z*p)/(1-z*z)
    z=z-p/d
   enddo
   x(i)=z;w(i)=2/((1-z*z)*d*d)
  enddo
 end subroutine

subroutine bias_terms_leading(out)
 real(dp),intent(out)::out(3)
 real(dp)::g(64),w(64),x,y,pt,ix,iy
 real(dp),parameter::sx(3)=[2._dp/60,2._dp/60,2._dp/40],sy(3)=[1._dp/20,1._dp/20,1._dp/30]
 integer::i,j
 call bias_terms_gauss(g,w)
 ix=0;iy=0
 do i=1,64
  x=g(i)
  do j=1,64
   y=g(j)/2
   pt=w(i)*w(j)*.5_dp*bias_terms_kernel(x,y)*exp(-4*(x*x+y*y))
   ix=ix+pt*(64*x*x-8);iy=iy+pt*(64*y*y-8)
  end do
 end do
 out=-(sx*sx*ix+sy*sy*iy)/24
end subroutine
