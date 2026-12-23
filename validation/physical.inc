subroutine check_physical()
 use verification_math, only: gauss, kernel
 real(dp),parameter:: xa(3)=[-1._dp,.1_dp,.5_dp],xb(3)=[-.2_dp,.7_dp,1._dp]
 real(dp),parameter:: ya(3)=[-.4_dp,-.3_dp,.3_dp],yb(3)=[.4_dp,.3_dp,.5_dp]
 real(dp),parameter:: lengths(3)=[.1_dp,.25_dp,.5_dp]
 real(dp):: nodes(20),quad(20),xx(1200),yy(1200),wt(1200),q(4),rx,ry,x,y,hx,hy,cx,cy
 real(dp):: sums(2),rho,delta,raw(100,20)
 integer:: region(1200),p,i,j,k,l,g,h,n,t,s,nrow
 call ph_contrast()
 call gauss(20,nodes,quad)
 n=0
 do p=1,3
  hx=(xb(p)-xa(p))/5; hy=(yb(p)-ya(p))/5
  do j=1,5
   cy=ya(p)+(j-.5_dp)*hy
   do i=1,5
    cx=xa(p)+(i-.5_dp)*hx
    q=0
    do g=1,20
     x=cx+hx*nodes(g)/2
     do h=1,20
      y=cy+hy*nodes(h)/2
      delta=kernel(x,y,.1_dp)*quad(g)*quad(h)*hx*hy/4
      q=q+delta*[1._dp,nodes(g),nodes(h),nodes(g)*nodes(h)]
     end do
    end do
    do k=1,4
     rx=(2*k-5)/4._dp
     do l=1,4
      ry=(2*l-5)/4._dp
      n=n+1; xx(n)=cx+hx*rx/2; yy(n)=cy+hy*ry/2; region(n)=p
      wt(n)=q(1)/16+q(2)*rx/5+q(3)*ry/5+q(4)*rx*ry/1.5625_dp
     end do
    end do
   end do
  end do
 end do
 call exact_line('12.txt',' l within cross total')
 call numeric('12.txt',4,raw,nrow)
 call require(nrow==6,'physical 12 row count')
 do t=1,3
  sums=0
  do i=1,n
   do j=1,n
    rho=exp(-((xx(i)-xx(j))**2+(yy(i)-yy(j))**2)/(2*lengths(t)**2))
    s=2; if(region(i)==region(j)) s=1
    sums(s)=sums(s)+.01_dp*wt(i)*wt(j)*rho
   end do
  end do
  call approx(raw(t+3,1:4),[lengths(t),sums(1),sums(2),sum(sums)],2.e-14_dp,'physical SiC covariance')
  if(t==2) call approx([raw(2,2),raw(2,4),raw(3,2),raw(3,4)], &
   [sum(sums),sum(sums),sum(sums),sums(1)],2.e-14_dp,'physical SiC main table')
 end do
end subroutine

subroutine ph_contrast()
 use verification_math, only: gauss,kernel
 real(dp):: xg(80),wg(80),xs(20),ws(20),amp(3),steady(3),th(3),rr,x,y,base,kv
 real(dp):: bias(3),q(4),wt,fit(3),sumw2,hx,hy,cx,cy,rx,ry,sd,mu,power(2),vals(4), powers(2,5), sds(5)
 integer,parameter:: nxv(5)=[15,4,23,27,30],nyv(5)=[5,3,12,14,15],mv(5)=[4,10,4,4,4]
 integer::i,j,k,l,g,h,r,t,nx,ny,ms,unit,stat,idx
 character(8192)::line
 call gauss(80,xg,wg); call gauss(20,xs,ws)
 steady=0;th=0
 do i=1,80
  x=xg(i)
  do j=1,80
   y=xg(j)/2
   rr=(x-.5_dp)**2+y*y+.25_dp
   base=wg(i)*wg(j)/2
   do k=1,3
    steady(k)=steady(k)+base*.5_dp/(2*acos(-1._dp)*rr**1.5_dp)*ph_profile(k,x,y)
    th(k)=th(k)+base*kernel(x,y,.5_dp)*ph_profile(k,x,y)
   end do
  end do
 end do
 amp=[1._dp,steady(1)/steady(2),steady(1)/steady(3)]
 th=th*amp
 open(newunit=unit,file='pcb_amplitudes.dat',status='old',iostat=stat)
 call require(stat==0,'physical amplitudes open'); read(unit,*,iostat=stat) vals(1:2); close(unit)
 call require(stat==0,'physical amplitudes parse')
 call approx(vals(1:2),amp(2:3),3.e-13_dp,'physical steady matching')
 open(newunit=unit,file='13.txt',status='old',iostat=stat); call require(stat==0,'physical 13 open')
 read(unit,'(a)') line; call ph_field(line,'Theta_A',vals(1)); call approx(vals(1:1),th(1:1),2.e-13_dp,'physical 13 theta A')
 read(unit,'(a)') line; call ph_field(line,'Theta_B0',vals(1)); call ph_field(line,'Delta0',vals(2))
 call approx(vals(1:2),[th(2),th(1)-th(2)],2.e-13_dp,'physical 13 concentric target')
 read(unit,'(a)') line; call ph_field(line,'Theta_B1',vals(1)); call ph_field(line,'Delta1',vals(2))
 call approx(vals(1:2),[th(3),th(1)-th(3)],2.e-13_dp,'physical 13 displaced target')
 do t=1,5
  nx=nxv(t);ny=nyv(t);ms=mv(t);hx=2._dp/nx;hy=1._dp/ny
  fit=0;sumw2=0
  do j=1,ny
   cy=-.5_dp+(j-.5_dp)*hy
   do i=1,nx
    cx=-1._dp+(i-.5_dp)*hx;q=0
    do g=1,20
     x=cx+hx*xs(g)/2
     do h=1,20
      y=cy+hy*xs(h)/2
      kv=kernel(x,y,.5_dp)*ws(g)*ws(h)*hx*hy/4
      q=q+kv*[1._dp,xs(g),xs(h),xs(g)*xs(h)]
     end do
    end do
    do k=1,ms
     rx=(2._dp*k-1)/ms-1
     do l=1,ms
      ry=(2._dp*l-1)/ms-1
      wt=q(1)/ms**2+q(2)*rx/((real(ms*ms,dp)-1)/3)+q(3)*ry/((real(ms*ms,dp)-1)/3)+ &
       q(4)*rx*ry/((real(ms*ms,dp)-1)**2/(9*real(ms*ms,dp)))
      sumw2=sumw2+wt*wt
      do r=1,3
       fit(r)=fit(r)+wt*amp(r)*ph_profile(r,cx+hx*rx/2,cy+hy*ry/2)
      end do
     end do
    end do
   end do
  end do
  bias=fit-th;sd=sqrt(.32_dp*sumw2)
  do r=1,2
   mu=th(1)-th(r+1)+bias(1)-bias(r+1)
   power(r)=tail(z,mu/sd)
  end do
  powers(:,t)=power;sds(t)=sd
  if(t<=2) then
   do
    read(unit,'(a)',iostat=stat) line;call require(stat==0,'physical 13 bias header')
    if(index(line,'Theta_A bias_A')>0) exit
   end do
   read(unit,*,iostat=stat) vals(1:2);call require(stat==0,'physical 13 bias row')
   call approx(vals(1:2),[th(1),bias(1)],2.e-13_dp,'physical 13 A bias')
   read(unit,'(a)') line;call ph_field(line,'concentric',vals(1))
   read(unit,'(a)') line;call ph_field(line,'displaced',vals(2))
   call approx(vals(1:2),[bias(1)-bias(2),bias(1)-bias(3)],2.e-13_dp,'physical 13 contrast bias')
   read(unit,'(a)') line;call ph_field(line,'profile',vals(1))
   call approx(vals(1:1),[.16_dp*sumw2],2.e-14_dp,'physical 13 variance')
   if(t==1) then
    read(unit,'(a)') line
    call ph_field(line,'SD',vals(1));call ph_field(line,'mu0',vals(2));call ph_field(line,'power0',vals(3))
    call approx(vals(1:3),[sd,th(1)-th(2)+bias(1)-bias(2),power(1)],2.e-12_dp,'physical 13 first design')
   endif
  endif
 end do
 do
  read(unit,'(a)',iostat=stat) line;call require(stat==0,'physical 13 budget header')
  if(index(line,'powers on following line')>0) exit
 end do
 do idx=1,4
  t=idx; if(idx>1) t=idx+1
  read(unit,*,iostat=stat) vals;call require(stat==0,'physical 13 budget row')
  call approx(vals,[real(nxv(t),dp),real(nyv(t),dp),real(nxv(t)*nyv(t)*mv(t)**2,dp),sds(t)], &
   2.e-12_dp,'physical 13 budget design')
  read(unit,'(a)') line;call ph_field(line,'power concentric',vals(1));call ph_field(line,'power displaced',vals(2))
  call approx(vals(1:2),powers(:,t),2.e-12_dp,'physical 13 power')
 end do
 close(unit)
end subroutine

real(dp) function ph_profile(mode,x,y) result(v)
 integer,intent(in)::mode
 real(dp),intent(in)::x,y
 select case(mode)
 case(1);v=exp(-(x*x+y*y)/.25_dp)
 case(2);v=exp(-(x*x+y*y)/.3025_dp)
 case(3);v=exp(-((x-.1_dp)**2+y*y)/.3025_dp)
 end select
end function

subroutine ph_field(line,label,value)
 character(*),intent(in)::line,label
 real(dp),intent(out)::value
 integer::p,s,eq
 p=index(line,label);call require(p>0,'physical 13 missing '//label)
 eq=index(line(p:),'=');call require(eq>0,'physical 13 missing equals')
 p=p+eq
 read(line(p:),*,iostat=s) value;call require(s==0,'physical 13 field '//label)
end subroutine
