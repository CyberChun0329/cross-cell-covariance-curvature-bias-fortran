subroutine check_fig_sources()
 use verification_math, only: qp, gauss_quad, solve, kernel
 integer, parameter :: nq=20, nt=80, ns=16
 real(qp) :: xq(nq),wq(nq),xt(nt),wt(nt),x,y,h,cx,cy,term,mom(4),est(3),truth(3), &
  sx,sy,dx,dy,design(ns,4),kkt(20,20),rhs(20,4),mapping(20,4),sums(6), &
  etas(6),xsite,ysite,cov
 real(dp) :: f1(100,20),f2(100,20),f4(100,20),xx(4),yy(4),slope,sim_slope,intercept,vv(4),got(4)
 real(dp), parameter :: widths(3)=[.25_dp,.5_dp,1._dp], hs(4)=[.25_dp,.125_dp,.0625_dp,.03125_dp]
 character(2048) :: ln
 integer :: n1,n2,n4,iw,ih,nx,ny,ix,iy,j,k,p,q,e,unit,stat,count,pos
 character(80) :: label
 call csv('figure1.csv',5,f1,n1); call require(n1==12,'figure1 independent rows')
 call csv('figure2.csv',4,f2,n2); call require(n2==4,'figure2 independent rows')
 call csv('figure4b.csv',3,f4,n4); call require(n4==6,'figure4b independent rows')
 call gauss_quad(nq,xq,wq); call gauss_quad(nt,xt,wt)
 ! Kernel moments are common to the three profiles. Each direct integral is grid independent.
 truth=0
 do j=1,nt
  y=xt(j)/2
  do k=1,nt
   x=xt(k)
   term=wt(j)*wt(k)/2*real(kernel(real(x,dp),real(y,dp),.5_dp),qp)
   truth=truth+term*exp(-(x*x+y*y)/real(widths,qp)**2)
  end do
 end do
 do ih=1,4
   h=real(hs(ih),qp); nx=nint(2/h); ny=nint(1/h); est=0
   do iy=1,ny
    cy=-.5_qp+(iy-.5_qp)*h
    do ix=1,nx
     cx=-1._qp+(ix-.5_qp)*h; mom=0
     do j=1,nq
      y=cy+h*xq(j)/2
      do k=1,nq
       x=cx+h*xq(k)/2
       term=wq(j)*wq(k)*h*h/4*real(kernel(real(x,dp),real(y,dp),.5_dp),qp)
       mom=mom+term*[1._qp,xq(k),xq(j),xq(k)*xq(j)]
      end do
     end do
     do j=1,4
      sy=-1._qp+(2*j-1._qp)/4
      do k=1,4
       sx=-1._qp+(2*k-1._qp)/4
       x=cx+h*sx/2; y=cy+h*sy/2
       term=mom(1)/16+mom(2)*sx/5+mom(3)*sy/5+mom(4)*sx*sy/1.5625_qp
       est=est+term*exp(-(x*x+y*y)/real(widths,qp)**2)
      end do
     end do
    end do
   end do
   do iw=1,3
    p=(iw-1)*4+ih
    call approx(f1(p,1:2),[widths(iw),hs(ih)],0._dp,'figure1 width and grid')
    call approx([f1(p,3)],[real(est(iw)-truth(iw),dp)],3e-14_dp,'figure1 independent bias')
   end do
 end do
 do iw=1,3
  xx=log(f1((iw-1)*4+1:iw*4,2)); yy=log(abs(f1((iw-1)*4+1:iw*4,3)))
  slope=sum((xx-sum(xx)/4)*(yy-sum(yy)/4))/sum((xx-sum(xx)/4)**2)
  write(label,'("Figure 1, omega = ",f4.2)') widths(iw)
  call fc_summary('figures.txt',trim(label),slope,6e-11_dp)
  write(label,'("Fig.1 LSQ slope, omega=")')
  call fc_nth_summary('02.txt',trim(label),iw,slope,1e-11_dp)
 end do
 ! Refit all six covariance mixtures by constrained minimization, independent of producer.
 etas=[0._qp,.001_qp,.01_qp,.1_qp,.2_qp,1._qp]; sums=0
 do p=1,ns
  sx=-1._qp+(2*mod(p-1,4)+1._qp)/4; sy=-1._qp+(2*((p-1)/4)+1._qp)/4
  design(p,:)=[1._qp,sx,sy,sx*sy]
 end do
 do e=1,6
  kkt=0; rhs=0
  do p=1,ns
   do q=1,ns
    dx=real(mod(p-1,4)-mod(q-1,4),qp)/32
    dy=real((p-1)/4-(q-1)/4,qp)/16
    cov=exp(-.5_qp*(dx*dx+dy*dy)/(.25_qp**2))
    kkt(p,q)=(1-etas(e))*cov
    if(p==q) kkt(p,q)=kkt(p,q)+etas(e)
   end do
  end do
  kkt(:ns,ns+1:)=design; kkt(ns+1:,:ns)=transpose(design)
  do p=1,4
   rhs(ns+p,p)=1
  end do
  mapping=solve(kkt,rhs)
  do iy=1,4
   cy=-.5_qp+(iy-.5_qp)/4
   do ix=1,16
    cx=-1._qp+(ix-.5_qp)/8; mom=0
    do j=1,nq
     y=cy+xq(j)/8
     do k=1,nq
      x=cx+xq(k)/16
      term=wq(j)*wq(k)/128*real(kernel(real(x,dp),real(y,dp),.5_dp),qp)
      mom=mom+term*[1._qp,xq(k),xq(j),xq(k)*xq(j)]
     end do
    end do
    sums(e)=sums(e)+sum(abs(matmul(mapping(:ns,:),mom)))
   end do
  end do
 end do
 call approx(f4(1:6,3),real(sums,dp),2e-8_dp,'figure4b independently refitted absolute weights')
 call contains_text('figure1.svg','&#969; = 0.25</text>')
 call contains_text('figure1.svg','&#969; = 0.50</text>')
 call contains_text('figure1.svg','&#969; = 1.00</text>')
 ! Refit both series from the tabulated variances. Only the analytic fit is drawn.
 call approx(f2(1:4,1),[32._dp,128._dp,512._dp,2048._dp],0._dp,'figure2 cell counts')
 call approx(f2(1:4,2),[.25_dp,.125_dp,.0625_dp,.03125_dp],0._dp,'figure2 widths')
 call require(all(f2(1:4,3:4)>0),'figure2 positive variances')
 xx=log(f2(1:4,1)); yy=log(f2(1:4,4))
 slope=sum((xx-sum(xx)/4)*(yy-sum(yy)/4))/sum((xx-sum(xx)/4)**2)
 sim_slope=slope
 call fc_summary('03.txt','Figure 2 simulated LSQ slope',slope,1e-11_dp)
 yy=log(f2(1:4,3))
 slope=sum((xx-sum(xx)/4)*(yy-sum(yy)/4))/sum((xx-sum(xx)/4)**2)
 intercept=sum(yy)/4-slope*sum(xx)/4
 call fc_summary('figures.txt','Figure 2, Eq. (45)',slope,6e-11_dp)
 call fc_summary('03.txt','Figure 2 analytic LSQ slope',slope,1e-11_dp)
 call fc_summary('figures.txt','Figure 2, Park-Miller',sim_slope,6e-11_dp)
 call fc_check03()
 vv(1)=minval(xx)-.04_dp; vv(3)=maxval(xx)+.04_dp
 vv(2)=slope*vv(1)+intercept; vv(4)=slope*vv(3)+intercept
 vv(1)=88+(vv(1)-3.38_dp)/4.37_dp*665; vv(3)=88+(vv(3)-3.38_dp)/4.37_dp*665
 vv(2)=438-(vv(2)+20.35_dp)/5*360; vv(4)=438-(vv(4)+20.35_dp)/5*360
 open(newunit=unit,file='figure2.svg',status='old',iostat=stat); call require(stat==0,'figure2 svg open')
 count=0
 do
  read(unit,'(a)',iostat=stat) ln
  if(stat/=0) exit
  if(index(ln,'<line x1=')/=1) cycle
  call fc_attr(ln,'x1',got(1),'figure2 SVG line'); call fc_attr(ln,'y1',got(2),'figure2 SVG line')
  call fc_attr(ln,'x2',got(3),'figure2 SVG line'); call fc_attr(ln,'y2',got(4),'figure2 SVG line')
  if(got(1)>90.and.got(1)<100.and.got(3)>730.and.got(3)<750) then
   count=count+1; call approx(got,vv,1e-5_dp,'figure2 analytic SVG line endpoints')
  end if
 end do
 close(unit); call require(count==1,'figure2 analytic SVG line count')
end subroutine
subroutine fc_attr(ln,key,value,context)
 character(*),intent(in)::ln,key,context
 real(dp),intent(out)::value
 integer :: p,q,s
 p=index(ln,' '//key//'="'); call require(p>0,context//' attribute '//key)
 p=p+len(key)+3; q=index(ln(p:),'"'); call require(q>1,context//' attribute value '//key)
 read(ln(p:p+q-2),*,iostat=s) value; call require(s==0,context//' numeric attribute '//key)
end subroutine

subroutine fc_summary(file,label,expected,tol)
 character(*),intent(in)::file,label
 real(dp),intent(in)::expected,tol
 call fc_nth_summary(file,label,1,expected,tol)
end subroutine
subroutine fc_nth_summary(file,label,wanted,expected,tol)
 character(*),intent(in)::file,label
 integer,intent(in)::wanted
 real(dp),intent(in)::expected,tol
 character(2048)::line
 integer::u,s,n,p
 real(dp)::value,field(1)
 open(newunit=u,file=file,status='old',iostat=s); call require(s==0,file//' slope file')
 n=0
 do
  read(u,'(a)',iostat=s) line
  if(s/=0) exit
  if(index(line,label)==0) cycle
  n=n+1
  if(n/=wanted) cycle
  line=adjustl(line)
  if(file=='03.txt') then
   p=index(line,'=')
   call require(p>1,file//' slope field')
   call require(trim(line(:p-1))==label,file//' slope label')
   call row_values(line(p+1:),field,file//' '//label)
   value=field(1)
  else if(file=='figures.txt') then
   call require(index(line,trim(label)//', log-log least-squares slope')==1, &
    file//' '//label//' label')
   p=len_trim(label)+len(', log-log least-squares slope')+1
   call row_values(line(p:),field,file//' '//label)
   value=field(1)
  else
   p=index(trim(line),' ',back=.true.)
   call require(p>0,file//' slope field')
   read(line(p+1:),*,iostat=s) value; call require(s==0,file//' slope number')
  end if
  call approx([value],[expected],tol,file//' '//label//' fitted slope')
 end do
 close(u); call require(n>=wanted,file//' slope record')
 if(file=='03.txt'.or.file=='figures.txt') call require(n==1,file//' '//label//' count')
end subroutine

! Validate each printed ratio in its adjacent row and the separate m endpoint slope.
subroutine fc_check03()
 character(2048)::line
 character(*),parameter::rat='ratio simulated/analytic', supp='Supplementary analytic slope'
 real(dp)::row(4),mrow(3),first(2),last(2),v(1),expected
 real(dp),parameter::ms(5)=[2._dp,3._dp,4._dp,6._dp,8._dp]
 integer::u,s,i,p,nr,nh,ns,nsh
 open(newunit=u,file='03.txt',status='old',iostat=s)
 call require(s==0,'03 check file')
 nr=0; nh=0; ns=0; nsh=0
 do
  read(u,'(a)',iostat=s) line
  if(s/=0) exit
  if(index(line,rat)>0) nr=nr+1
  if(index(line,supp)>0) ns=ns+1
  if(trim(adjustl(line))=='NC h analytical simulated') nh=nh+1
  if(trim(adjustl(line))=='m analytical simulated') nsh=nsh+1
 end do
 call require(nr==4,'03 figure2 ratio count')
 call require(ns==1,'03 supplementary slope count')
 call require(nh==1,'03 figure2 header count')
 call require(nsh==1,'03 supplementary header count')
 rewind(u)
 do
  read(u,'(a)',iostat=s) line
  call require(s==0,'03 figure2 header')
  if(trim(adjustl(line))=='NC h analytical simulated') exit
 end do
 do i=1,4
  read(u,'(a)',iostat=s) line
  call require(s==0,'03 figure2 row placement')
  call row_values(line,row,'03 figure2 row')
  call require(row(3)>0.and.row(4)>0,'03 figure2 positive variances')
  read(u,'(a)',iostat=s) line
  call require(s==0,'03 figure2 ratio placement')
  line=adjustl(line); p=index(line,'=')
  call require(p>1,'03 figure2 ratio placement')
  call require(trim(line(:p-1))==rat,'03 figure2 ratio placement')
  call row_values(line(p+1:),v,'03 figure2 ratio')
  call approx(v,[row(4)/row(3)],1e-13_dp,'03 figure2 ratio value')
 end do
 do
  read(u,'(a)',iostat=s) line
  call require(s==0,'03 supplementary header')
  if(trim(adjustl(line))=='m analytical simulated') exit
 end do
 do i=1,5
  read(u,'(a)',iostat=s) line
  call require(s==0,'03 supplementary row placement')
  call row_values(line,mrow,'03 supplementary row')
  call approx([mrow(1)],[ms(i)],0._dp,'03 supplementary m order')
  call require(mrow(2)>0,'03 supplementary positive analytic')
  if(i==1) first=mrow(1:2)
  if(i==5) last=mrow(1:2)
 end do
 read(u,'(a)',iostat=s) line
 call require(s==0,'03 supplementary slope placement')
 line=adjustl(line); p=index(line,'=')
 call require(p>1,'03 supplementary slope placement')
 call require(trim(line(:p-1))==supp,'03 supplementary slope placement')
 call row_values(line(p+1:),v,'03 supplementary slope')
 expected=log(last(2)/first(2))/log(last(1)/first(1))
 call approx(v,[expected],1e-11_dp,'03 supplementary endpoint slope')
 close(u)
end subroutine
