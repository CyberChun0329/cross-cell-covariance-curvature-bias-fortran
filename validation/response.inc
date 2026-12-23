! Independent quadrature for the response and a serial replay of the noise draws.
subroutine check_response()
 use iso_fortran_env, only: qp=>real128, int64
 integer,parameter::response_order(3)=[40,70,110]
 real(qp),parameter:: widths(*)=[.25_qp,.5_qp,1._qp]
 integer,parameter::nx(*)=[16,12,15,20],ny(*)=[4,4,5,15],ms(*)=[4,5,4,2]
 real(qp)::v(3),prev(3),raw(3),last(3),baseline(3,4),amp(2),val(2,2)
 real(dp)::row(7),q(4),sig,exact,mc,ww(1200),oldw(1200),bias,oldbias,biases(3),sim05(100,20)
 integer::i,j,pass,ng,unit,stat,count,order,idx
 integer(int64)::state
 character(2048)::ln
 prev=0;last=0
 do pass=1,4
  ng=256*2**pass
  do i=1,3
   raw(i)=response_total(widths(i),0._qp,10._qp,ng,0)
  end do
  ! The unshifted profile is common to both contrasts.
  baseline(:,pass)=[response_total(.5_qp,0._qp,0._qp,ng,1), response_total(.5_qp,0._qp,1._qp,ng,0), raw(2)]
  v=raw
  if(pass>1)v=(16*raw-last)/15
  if(pass==4) call require(maxval(abs(v-prev))<3e-12_qp,'response 01 quadrature convergence')
  last=raw;prev=v
 end do
 call numeric('01.txt',7,a,n)
 do i=1,3
  call require(abs(a(i,1)-real(widths(i),dp))<1e-14_dp,'response 01 width')
  call require(maxval(abs(a(i,[2,5])-real(v(i),dp)))<4e-12_dp,'response 01 geometry')
 end do
 ! Extrapolate each profile independently; both times and both offsets.
 do j=1,2
  block
   real(qp):: r(5),old(5),est(5),previous(5),shift
   shift=real(j-1,qp)*.1_qp;old=0;previous=0
   do pass=1,4
    ng=256*2**pass
    r(1)=baseline(1,pass)/response_total(.55_qp,shift,0._qp,ng,1)
    r(2)=baseline(2,pass)
    r(3)=response_total(.55_qp,shift,1._qp,ng,0)
    r(4)=baseline(3,pass)
    r(5)=response_total(.55_qp,shift,10._qp,ng,0)
    est=r
    if(pass>1)est=(16*r-old)/15
    if(pass==4)call require(maxval(abs(est-previous))<3e-12_qp,'response contrast convergence')
    old=r;previous=est
   end do
   amp(j)=est(1); val(j,1)=est(2)-est(1)*est(3);val(j,2)=est(4)-est(1)*est(5)
  end block
 end do
 open(newunit=unit,file='experiments.txt',status='old',iostat=stat)
 call require(stat==0,'response experiments open');count=0
 do
  read(unit,'(a)',iostat=stat)ln
  if(stat/=0)exit
  if(index(ln,'contrast ')/=1)cycle
  read(ln(10:),*,iostat=stat)order,q
  call require(stat==0,'response contrast parse')
  idx=1+mod(count,2)
  call require(abs(q(1)-real(idx-1,dp)/10)<1.e-14_dp.and.count<6,'response contrast offset and count')
  call require(order==response_order(count/2+1),'response contrast order')
  call require(maxval(abs(q(2:4)-real([amp(idx),val(idx,1),val(idx,2)],dp)))<5e-12_dp, &
   'response contrast amplitude or time')
  count=count+1
 end do
 close(unit);call require(count==6,'response contrast count')
 call numeric('05.txt',4,sim05,count)
 call require(count==3,'bias terms 05 rows')
 state=20261212_int64
 do i=1,4
  count=nx(i)*ny(i)*ms(i)**2
  call response_design(i,12,oldw,oldbias,real(v(2),dp))
  call response_design(i,22,ww,bias,real(v(2),dp))
  call require(maxval(abs(ww-oldw))<2e-15_dp.and.abs(bias-oldbias)<3e-14_dp,'response weight convergence')
  if(i==1)then
   call numeric('04.txt',5,a,n)
   do j=1,3
    sig=.05_dp*2**(j-1)
    call response_moments(ww(:count),sig,exact,mc,state)
    call approx(a(j,1:3),[sig,mc,exact],1e-17_dp,'response 04 replay')
    call approx(a(j,4:5),[a(j,2)/a(1,2),a(j,3)/a(1,3)],2e-12_dp,'response 04 ratios')
   end do
   state=20261212_int64
  else
   call response_moments(ww(:count),.1_dp,exact,mc,state)
   call approx(sim05(i-1,4:4),[mc],1e-17_dp,'bias terms 05 simulation replay')
   biases(i-1)=bias
  end if
 end do
 open(newunit=unit,file='05.txt',status='old',iostat=stat)
 call require(stat==0,'response 05 open');count=0
 do
  read(unit,'(a)',iostat=stat)ln
  if(stat/=0)exit
  idx=index(ln,'signed bias =')
  if(idx==0)cycle
  count=count+1;call require(count<=3,'response 05 count')
  read(ln(idx+13:),*,iostat=stat)row(1)
  call require(stat==0,'response 05 parse')
  call approx(row(:1),biases(count:count),4e-12_dp,'response 05 signed bias')
 end do
 close(unit);call require(count==3,'response 05 count')
 call response_ratios()
end subroutine
 pure real(qp) function response_axis(s,w,z0,p,radius) result(val)
  use iso_fortran_env, only: qp=>real128
  real(qp),parameter::pi=acos(-1._qp)
  real(qp),intent(in)::s,w,z0,p,radius
  real(qp)::aa,mu
  aa=1/w**2+s**2;mu=(z0/w**2+s**2*p)/aa
  val=.5_qp*sqrt(pi/aa)*exp(-s**2*(p-z0)**2/(aa*w**2))*(erf(sqrt(aa)*(radius-mu))+erf(sqrt(aa)*(radius+mu)))
 end function
 ! K = z/(2 pi**1.5) integral_0^inf exp(-s**2*R**2) min(4*T*s**2,1) ds.
 ! Explicit for optimized GNU Fortran builds with recursion checks enabled.
 recursive real(qp) function response_total(w,z0,tp,nn,steady)result(val)
  use iso_fortran_env, only: qp=>real128
  real(qp),parameter::pi=acos(-1._qp)
  real(qp),intent(in)::w,z0,tp
  integer,intent(in)::nn,steady
  real(qp)::z(3),cut,s,ds,sum1,y1,terms(0:nn)
  integer::jj,ii,c
  cut=1
  if(steady==0)cut=.5_qp/sqrt(tp)
  z=[0._qp,cut,24._qp];val=0
  do ii=1,2
   ds=(z(ii+1)-z(ii))/nn;sum1=0
   ! Evaluate the costly axis integrals independently, then use the original Simpson sum order.
   !$omp parallel do default(none) shared(nn,z,ii,ds,w,z0,steady,tp,terms) private(c,s,y1) schedule(static)
   do jj=0,nn
    s=z(ii)+jj*ds
    c=2+2*mod(jj,2);if(jj==0.or.jj==nn)c=1
    y1=response_axis(s,w,z0,.50_qp,1._qp)*response_axis(s,w,0._qp,0._qp,.50_qp)*exp(-s*s/4)
    if(steady==0.and.ii==1)y1=y1*(4*tp*s*s)
    if(steady==1)y1=y1*(4*s*s)
    terms(jj)=c*y1
   end do
   !$omp end parallel do
   do jj=0,nn
    sum1=sum1+terms(jj)
   end do
   val=val+ds*sum1/3
  end do
  val=val*.25_qp/(pi*sqrt(pi))
 end function
 subroutine response_design(id,ng,vec,bias,truth)
  use iso_fortran_env, only: qp=>real128
  real(qp),parameter::pi=acos(-1._qp)
  integer,intent(in)::id,ng
  real(dp),intent(in)::truth
  integer,parameter::nx(*)=[16,12,15,20],ny(*)=[4,4,5,15],m(*)=[4,5,4,2]
  real(qp)::den
  real(dp),intent(out)::vec(:),bias
  real(dp)::z(ng),w(ng),hx,hy,xc,yc,xx,yy,p1,p2,p3,z1,zz,dk,kk,term,dd,rx,ry,f,qx,qy,rb,rad,sv
  integer::nc,ii,jj,ip,jp,ia,ib,k1,k2,idx
  do ia=1,ng
   zz=cos(real(pi,dp)*(ia-.25_dp)/(ng+.5_dp))
   do k1=1,20
    p1=1;p2=zz
    do k2=2,ng
     p3=((2*k2-1)*zz*p2-(k2-1)*p1)/k2
     p1=p2;p2=p3
    end do
    dd=ng*(p1-zz*p2)/(1-zz*zz)
    z1=zz-p2/dd
    if(abs(z1-zz)<2.e-16_dp)exit
    zz=z1
   end do
   z(ia)=zz;w(ia)=2/((1-zz*zz)*dd*dd)
  end do
  nc=m(id);hx=2._dp/nx(id);hy=1._dp/ny(id);vec=0;sv=0;idx=0
  den=real(nc*nc-1,qp)/(3*nc*nc)
  do jj=1,ny(id)
   yc=-.5_dp+(jj-.5_dp)*hy
   do ii=1,nx(id)
    xc=-1._dp+(ii-.5_dp)*hx
    do ip=1,nc
     rx=(2*ip-1._dp)/nc-1
     do jp=1,nc
      ry=(2*jp-1._dp)/nc-1
      idx=idx+1
      do ia=1,ng
       xx=xc+hx*z(ia)/2;qx=(1+rx*z(ia)/real(den,dp))/nc
       do ib=1,ng
        yy=yc+hy*z(ib)/2;qy=(1+ry*z(ib)/real(den,dp))/nc
        rad=sqrt((xx-.5_dp)**2+yy**2+.25_dp)
        rb=rad/sqrt(40._dp)
        term=1;dk=0
        do k1=0,16
         dk=dk+term/(2*k1+3)
         term=term*(-rb*rb)/(k1+1)
        end do
        kk=(40*rb**3*dk/sqrt(real(pi,dp))+rad**2/2*erfc(rb))/(4*real(pi,dp)*rad**3)
        vec(idx)=vec(idx)+hx*hy/4*w(ia)*w(ib)*qx*qy*kk
       end do
      end do
      f=exp(-4*((xc+rx*hx/2)**2+(yc+ry*hy/2)**2))
      sv=sv+vec(idx)*f
     end do
    end do
   end do
  end do
  bias=sv-truth
 end subroutine
 real(dp) function response_nextu(state)
  use iso_fortran_env, only: int64,real32
  integer(int64),intent(inout)::state
  state=mod(16807_int64*state,2147483647_int64)
  response_nextu=real(state,real32)/real(2147483647_int64,real32)
 end function
 subroutine response_moments(vec,sig0,vv,sim,state)
  use iso_fortran_env, only: int64
  real(dp),parameter::pi=acos(-1._dp)
  real(dp),intent(in)::vec(:),sig0
  integer(int64),intent(inout)::state
  real(dp),intent(out)::vv,sim
  real(dp)::draw,mean,dx,uu,vv1
  integer::ii,jj
  vv=sig0**2*dot_product(vec,vec)
  mean=0;sim=0
  do ii=1,5000
   draw=0
   do jj=1,size(vec)
    uu=response_nextu(state);vv1=response_nextu(state)
    draw=draw+vec(jj)*sqrt(-2*log(uu))*cos(2*real(pi,dp)*vv1)
   end do
   draw=draw*sig0;dx=draw-mean;mean=mean+dx/ii;sim=sim+dx*(draw-mean)
  end do
  sim=sim/4999
 end subroutine

subroutine response_ratios()
 integer,parameter::ng=12, grids(4)=[8,16,32,64], m=4
 real(dp)::nodes(ng),weights(ng),p0,p1,p2,der,x,dx,hx,hy,cx,cy,ux,uy,f,flux,rat
 real(dp),allocatable::mom(:,:,:),ols(:,:),corrected(:,:),coef(:,:)
 integer::i,j,k,l,r,nx,ny,it,unit,stat,ix,iy
 real(dp)::reported(3),bv(4),samp(m),diag(4)
 character(2048)::ln
 do i=1,ng
  x=cos(acos(-1._dp)*(i-.25_dp)/(ng+.5_dp))
  do it=1,30
   p0=1;p1=x
   do j=2,ng
    p2=((2*j-1)*x*p1-(j-1)*p0)/j;p0=p1;p1=p2
   end do
   der=ng*(p0-x*p1)/(1-x*x);dx=p1/der;x=x-dx
   if(abs(dx)<2*epsilon(x))exit
  end do
  nodes(i)=x;weights(i)=2/((1-x*x)*der*der)
 end do
 samp=[(real(2*i-1-m,dp)/m,i=1,m)]
 diag=m*m*[1._dp,sum(samp**2)/m,sum(samp**2)/m,(sum(samp**2)/m)**2]
 open(newunit=unit,file='experiments.txt',status='old',iostat=stat)
 call require(stat==0,'response ratio open')
 do
  read(unit,'(a)',iostat=stat)ln
  call require(stat==0,'response ratio header')
  if(index(ln,'nx ny variance_ratio')>0)exit
 end do
 do r=1,4
  nx=grids(r);ny=nx/2;hx=2._dp/nx;hy=1._dp/ny
  allocate(mom(4,nx,ny),ols(m*nx,m*ny),corrected(m*nx,m*ny),coef(m*nx,m*ny))
  mom=0
  do j=1,ny
   cy=-.5_dp+(j-.5_dp)*hy
   do i=1,nx
    cx=-1._dp+(i-.5_dp)*hx
    do k=1,ng
     ux=nodes(k)
     do l=1,ng
      uy=nodes(l);f=hx*hy/4*weights(k)*weights(l)*response_kernel(cx+hx*ux/2,cy+hy*uy/2)
      mom(:,i,j)=mom(:,i,j)+f*[1._dp,ux,uy,ux*uy]
     end do
    end do
    do k=1,m
     do l=1,m
      bv=[1._dp,samp(k),samp(l),samp(k)*samp(l)]
      ols((i-1)*m+k,(j-1)*m+l)=sum(mom(:,i,j)*bv/diag)
     end do
    end do
   end do
  end do
  deallocate(mom)
  allocate(mom(4,m*nx,m*ny));mom=0;hx=hx/m;hy=hy/m
  do j=1,m*ny
   cy=-.5_dp+(j-.5_dp)*hy
   do i=1,m*nx
    cx=-1._dp+(i-.5_dp)*hx
    coef(i,j)=response_kernel(cx,cy)/(16._dp*m*nx*m*ny)
    do k=1,ng
     ux=nodes(k)
     do l=1,ng
      uy=nodes(l);f=hx*hy/4*weights(k)*weights(l)*response_kernel(cx+hx*ux/2,cy+hy*uy/2)
      mom(:,i,j)=mom(:,i,j)+f*[1._dp,ux,uy,ux*uy]
     end do
    end do
   end do
  end do
  corrected=mom(1,:,:)
  do j=1,m*ny
   do i=1,m*nx-1
    flux=(mom(2,i,j)+mom(2,i+1,j))/4
    if(i==1)then
     flux=flux+mom(2,i,j)/4
    else
     flux=flux+coef(i,j)
    end if
    if(i==m*nx-1)then
     flux=flux+mom(2,i+1,j)/4
    else
     flux=flux-coef(i+1,j)
    end if
    corrected(i,j)=corrected(i,j)-flux;corrected(i+1,j)=corrected(i+1,j)+flux
   end do
  end do
  do j=1,m*ny-1
   do i=1,m*nx
    flux=(mom(3,i,j)+mom(3,i,j+1))/4
    if(j==1)then
     flux=flux+mom(3,i,j)/4
    else
     flux=flux+coef(i,j)
    end if
    if(j==m*ny-1)then
     flux=flux+mom(3,i,j+1)/4
    else
     flux=flux-coef(i,j+1)
    end if
    corrected(i,j)=corrected(i,j)-flux;corrected(i,j+1)=corrected(i,j+1)+flux
   end do
  end do
  rat=sum(corrected**2)/sum(ols**2)
  read(unit,*,iostat=stat)reported
  call require(stat==0,'response ratio row')
  call approx(reported(:2),[real(nx,dp),real(ny,dp)],0._dp,'response ratio grid')
  call approx(reported(3:3),[rat],1e-11_dp,'response Q OLS ratio')
  deallocate(mom,ols,corrected,coef)
 end do
 close(unit)
end subroutine
pure real(dp) function response_kernel(x,y) result(v)
 real(dp),intent(in)::x,y
 real(dp),parameter::pi=acos(-1._dp)
 real(dp)::r,a,t,s
 integer::i
 r=sqrt((x-.5_dp)**2+y*y+.25_dp);a=r/sqrt(40._dp);t=1;s=0
 do i=0,16
  s=s+t/(2*i+3);t=t*(-a*a)/(i+1)
 end do
 v=(40*a**3*s/sqrt(pi)+r*r*erfc(a)/2)/(4*pi*r**3)
end function
