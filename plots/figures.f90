module plotlib
use iso_fortran_env, only: real64
implicit none
integer,parameter:: dp=real64
contains
function s(x) result(t)
real(dp),intent(in)::x
character(32)::t
write(t,'(f16.5)') x
t=adjustl(t)
end function
function tick(x) result(t)
real(dp),intent(in)::x
character(32)::t
write(t,'(f7.2)') x
t=adjustl(t)
end function
subroutine rows(file,n,a,k)
character(*),intent(in)::file
integer,intent(in)::n
real(dp),intent(out)::a(:,:)
integer,intent(out)::k
integer::u,ios,j,extra
real(dp)::v(10)
character(1024)::line
open(newunit=u,file=file,status='old',action='read')
k=0
do
 read(u,'(a)',iostat=ios) line
 if(ios/=0) exit
 read(line,*,iostat=ios) (v(j),j=1,n+1)
 if(ios==0) cycle
 read(line,*,iostat=ios) (v(j),j=1,n)
 if(ios/=0) cycle
 k=k+1
 if(k>size(a,1)) error stop 'too many numeric rows'
 a(k,1:n)=v(1:n)
end do
close(u)
end subroutine
subroutine csv(name,header,a,n,m)
character(*)::name,header
integer::n,m,u,i,j
real(dp)::a(:,:)
open(newunit=u,file=name,status='replace')
write(u,'(a)') header
do i=1,n
 do j=1,m
  if(j>1) write(u,'(a)',advance='no') ','
  write(u,'(es25.16e3)',advance='no') a(i,j)
 end do
 write(u,*)
end do
close(u)
end subroutine
subroutine named(src,dst,header,first,n)
character(*)::src,dst,header
integer::first,n,u,v,i,j,p,q,ios
character(1024)::line,tokens(5),name
open(newunit=u,file=src,status='old');open(newunit=v,file=dst,status='replace')
write(v,'(a)') header
do i=1,first+n-1
 read(u,'(a)',iostat=ios) line
 if(ios/=0) error stop 'missing table row'
 if(i<first) cycle
 p=len_trim(line)
 do j=5,1,-1
  q=p
  do while(q>0)
   if(line(q:q)==' ') exit
   q=q-1
  end do
  tokens(j)=line(q+1:p);p=q
  do while(p>0)
   if(line(p:p)/=' ') exit
   p=p-1
  end do
 end do
 name=line(:p)
 write(v,'(a)',advance='no') '"'//trim(name)//'"'
 do j=1,5
  write(v,'(a)',advance='no') ','//trim(tokens(j))
 end do
 write(v,*)
end do
close(u);close(v)
end subroutine
subroutine start(u,file,title,w,h)
integer::u,w,h
character(*)::file,title
open(newunit=u,file=file,status='replace')
write(u,'(a)') '<svg xmlns="http://www.w3.org/2000/svg" width="'//trim(s(real(w,dp)))// &
 '" height="'//trim(s(real(h,dp)))//'" viewBox="0 0 '//trim(s(real(w,dp)))//' '//trim(s(real(h,dp)))//'">'
write(u,'(a)') '<title>'//trim(title)//'</title><rect width="100%" height="100%" fill="white"/>'
end subroutine
subroutine text(u,x,y,t,size,anchor,rot)
integer::u,size
real(dp)::x,y
character(*)::t,anchor
logical,optional::rot
character(100)::transform
transform=''
if(present(rot)) then
 if(rot) transform=' transform="rotate(-90 '//trim(s(x))//' '//trim(s(y))//')"'
endif
write(u,'(a)') '<text x="'//trim(s(x))//'" y="'//trim(s(y))//'" font-family="Arial,sans-serif" font-size="'// &
 trim(s(real(size,dp)))//'" text-anchor="'//anchor//'"'//trim(transform)//'>'//trim(t)//'</text>'
end subroutine
subroutine line(u,x,y,xx,yy,dash)
integer::u
real(dp)::x,y,xx,yy
logical,optional::dash
character(40)::d
d=''
if(present(dash)) then
 if(dash) d=' stroke-dasharray="8 5"'
endif
write(u,'(a)') '<line x1="'//trim(s(x))//'" y1="'//trim(s(y))//'" x2="'//trim(s(xx))// &
 '" y2="'//trim(s(yy))//'" stroke="black" stroke-width="2"'//trim(d)//'/>'
end subroutine
subroutine mark(u,x,y,shape)
integer::u,shape
real(dp)::x,y
if(shape==0) then
 write(u,'(a)') '<circle cx="'//trim(s(x))//'" cy="'//trim(s(y))//'" r="4.7" fill="black"/>'
else if(shape==1) then
 write(u,'(a)') '<rect x="'//trim(s(x-4.5_dp))//'" y="'//trim(s(y-4.5_dp))// &
 '" width="9" height="9" stroke="black" stroke-width="2" fill="white"/>'
else
 write(u,'(a)') '<polygon points="'//trim(s(x))//','//trim(s(y-6))//' '//trim(s(x-5))//','// &
 trim(s(y+4))//' '//trim(s(x+5))//','//trim(s(y+4))//'" stroke="black" stroke-width="2" fill="white"/>'
endif
end subroutine
subroutine axes(u,l,t,r,b,xmin,xmax,ymin,ymax,xt,yt,xlabel,ylabel)
integer::u,i
real(dp)::l,t,r,b,xmin,xmax,ymin,ymax,xt(:),yt(:),p
character(*)::xlabel,ylabel
character(32)::y_tick
logical::integer_yticks
call line(u,l,t,l,b);call line(u,l,b,r,b)
do i=1,size(xt)
 p=l+(xt(i)-xmin)/(xmax-xmin)*(r-l)
 call line(u,p,b,p,b+5);call text(u,p,b+27,trim(tick(xt(i))),18,'middle')
enddo
integer_yticks=all(yt==anint(yt))
do i=1,size(yt)
 p=b-(yt(i)-ymin)/(ymax-ymin)*(b-t)
 if(integer_yticks) then
  write(y_tick,'(i0)') nint(yt(i))
 else
  y_tick=tick(yt(i))
 endif
 call line(u,l-5,p,l,p);call text(u,l-10,p+6,trim(y_tick),18,'end')
enddo
call text(u,(l+r)/2,b+55,xlabel,20,'middle')
call text(u,l-59,(t+b)/2,ylabel,20,'middle',.true.)
end subroutine
subroutine category_tick(u,x,b,label)
integer,intent(in)::u
real(dp),intent(in)::x,b
character(*),intent(in)::label
call line(u,x,b,x,b+5)
call text(u,x,b+27,trim(adjustl(label)),18,'middle')
end subroutine
end module
program figures
use plotlib
implicit none
real(dp)::a(12,5),b(4,4),c(8,4),d(14,5),e(7,7),fa(4,5),fb(6,3),x(4),y(4), &
 slope,intercept,xmin,xmax,ymin,ymax,xx,yy,pos,xt(5),yt(8),l,r,t,bot,baseline
integer::k,i,u,n,ser,ns,shape,v,ios
character(80)::label,filename
character(1024)::buf
call rows('02.txt',5,a,k);if(k/=12) error stop '02 rows'
call rows('03.txt',4,b,k);if(k/=4) error stop '03 rows'
call rows('07.txt',4,c,k);if(k/=8) error stop '07 rows'
call csv('figure1.csv','omega,h,signed_bias,ln_abs_bias,ln_h',a,12,5)
call csv('figure2.csv','cells,h,analytical,park_miller',b,4,4)
call csv('figure3.csv','length,h,independent,correlated',c,8,4)
call named('08.txt','table2.csv','scenario,fitted_coverage,physical_coverage,relative_width,true_variance,interval_variance',5,5)
call named('09.txt','table3.csv','method,signed_bias,true_variance,interval_variance,mse_times_1e5,physical_coverage',4,7)
call rows('10.txt',5,d,k);if(k/=14) error stop '10 rows'
do i=1,7
 if(d(i,1)/=d(i+7,1)) error stop 'table4 ratios mismatch'
 e(i,:)=[d(i,1),d(i,3),d(i,2),d(i,4),d(i,5),d(i+7,2),d(i+7,3)]
enddo
call csv('table4.csv','length_ratio,true_variance,reported_variance,variance_ratio,oracle_factor,coverage,adjusted_coverage',e,7,7)
do n=1,3
 write(filename,'("figure",i0,".svg")') n
 select case(n)
 case(1)
  label='Figure 1. Absolute OLS bias by Gaussian width'
 case(2)
  label='Figure 2. Analytical variance fit and Monte Carlo estimates'
 case(3)
  label='Figure 3. Variance under independent and correlated errors'
 end select
 call start(u,trim(filename),label,780,505)
 select case(n)
 case(1)
 xmin=-3.62_dp; xmax=-1.25_dp;ymin=-17.35_dp;ymax=-9.35_dp
 xt=[-3.5_dp,-3._dp,-2.5_dp,-2._dp,-1.5_dp];yt=[-17._dp,-16._dp,-15._dp,-14._dp,-13._dp,-12._dp,-11._dp,-10._dp]
 call axes(u,88._dp,78._dp,753._dp,438._dp,xmin,xmax,ymin,ymax,xt,yt,'ln h','ln |bias|');ns=3
 case(2)
 xmin=3.38_dp;xmax=7.75_dp;ymin=-20.35_dp;ymax=-15.35_dp
 xt=[3.5_dp,4.5_dp,5.5_dp,6.5_dp,7.5_dp];yt(:5)=[-20._dp,-19._dp,-18._dp,-17._dp,-16._dp]
 call axes(u,88._dp,78._dp,753._dp,438._dp,xmin,xmax,ymin,ymax,xt,yt(:5),'ln cell count','ln variance');ns=2
 case(3)
 xmin=-2.87_dp;xmax=-.5_dp;ymin=-19.35_dp;ymax=-8.35_dp
 xt=[-2.75_dp,-2.25_dp,-1.75_dp,-1.25_dp,-.75_dp];yt(:6)=[-19._dp,-17._dp,-15._dp,-13._dp,-11._dp,-9._dp]
 call axes(u,88._dp,78._dp,753._dp,438._dp,xmin,xmax,ymin,ymax,xt,yt(:6),'ln h','ln variance');ns=3
 end select
 do ser=1,ns
  select case(n)
  case(1)
   x=log(a((ser-1)*4+1:ser*4,2));y=log(abs(a((ser-1)*4+1:ser*4,3)))
   write(label,'("omega = ",f4.2)') a((ser-1)*4+1,1);shape=ser-1
  case(2)
   x=log(b(:,1));y=log(b(:,ser+2));shape=0
   if(ser==1) label='Eq. (45)'
   if(ser==2) label='Park-Miller'
  case(3)
   if(ser<3) then
    x=log(c(:4,2));y=log(c(:4,ser+2))
   else
    x=log(c(5:8,2));y=log(c(5:8,4))
   endif
   shape=ser-1
   if(ser==1) label='Independent'
   if(ser==2) write(label,'("ell = ",f4.2)') c(1,1)
   if(ser==3) write(label,'("ell = ",f4.2)') c(5,1)
  end select
  slope=sum((x-sum(x)/4)*(y-sum(y)/4))/sum((x-sum(x)/4)**2)
  intercept=sum(y)/4-slope*sum(x)/4
  write(*,'("Figure ",i0,", ",a,", log-log least-squares slope ",f14.10)') n,trim(label),slope
  pos=99+693*(ser-1)/ns
  if(.not.(n==2.and.ser==2)) then
   xx=minval(x)-.04_dp;yy=maxval(x)+.04_dp
   call line(u,88+(xx-xmin)/(xmax-xmin)*665,438-(slope*xx+intercept-ymin)/(ymax-ymin)*360, &
    88+(yy-xmin)/(xmax-xmin)*665,438-(slope*yy+intercept-ymin)/(ymax-ymin)*360,ser>1)
   call line(u,pos,32._dp,pos+29,32._dp,ser>1)
  endif
  if(.not.(n==2.and.ser==1)) then
   call mark(u,pos+14,32._dp,shape)
   do i=1,4
    call mark(u,88+(x(i)-xmin)/(xmax-xmin)*665,438-(y(i)-ymin)/(ymax-ymin)*360,shape)
   enddo
  endif
  if(n==2) then
   if(ser==1) buf='Analytical fit to Eq. (45)'
   if(ser==2) buf='Monte Carlo (Park&#8211;Miller)'
  else
   buf=label
   if(n==1) buf='&#969;'//label(6:)
   if(n==3.and.ser==1) buf='Independent errors'
   if(n==3.and.ser>1) buf='Correlated, &#8467;'//label(4:)
  end if
  call text(u,pos+38,38._dp,trim(buf),19,'start')
 enddo
 write(u,'(a)') '</svg>';close(u)
enddo
open(newunit=v,file='figure4a.csv',status='old');read(v,'(a)') buf
do i=1,4
 read(v,*,iostat=ios) fa(i,:)
 if(ios/=0) error stop 'figure4a data'
enddo
close(v)
open(newunit=v,file='figure4b.csv',status='old');read(v,'(a)') buf
do i=1,6
 read(v,*,iostat=ios) fb(i,:)
 if(ios/=0) error stop 'figure4b data'
enddo
close(v)
call start(u,'figure4.svg','Figure 4. Cross-cell share and GLS sensitivity',780,740)
l=98; r=748; t=82; bot=285
call text(u,(l+r)/2,31._dp,'(a) Shrinking correlation length',22,'middle')
! Categorical x coordinates are numbered; their labels are the actual cell counts.
call axes(u,l,t,r,bot,-.15_dp,3.15_dp,0._dp,1.06_dp, &
 [real(dp)::], [0._dp,.2_dp,.4_dp,.6_dp,.8_dp,1._dp], 'Cells along x','Variance share or ratio')
write(u,'(a)') '<g id="panel-a-x-ticks">'
do i=1,4
 x(i)=l+(real(i-1,dp)+.15_dp)/3.3_dp*(r-l)
 write(buf,'(i0)') nint(fa(i,1))
 call category_tick(u,x(i),bot,buf)
enddo
write(u,'(a)') '</g>'
do ser=1,2
 y=bot-fa(:,6-ser)/1.06_dp*(bot-t)
 do i=2,4
  call line(u,x(i-1),y(i-1),x(i),y(i),ser==2)
 enddo
 do i=1,4
  call mark(u,x(i),y(i),ser-1)
 enddo
 pos=215+(ser-1)*225
 call line(u,pos,55._dp,pos+33,55._dp,ser==2);call mark(u,pos+16,55._dp,ser-1)
 if(ser==1) label='Cross-cell share'
 if(ser==2) label='Relative variance'
 call text(u,pos+43,61._dp,trim(label),19,'start')
enddo
l=98; r=748; t=430; bot=660; ymin=.88_dp; ymax=1.64_dp
call text(u,(l+r)/2,394._dp,'(b) GLS refitted to each mixture',22,'middle')
call axes(u,l,t,r,bot,-.4_dp,5.4_dp,ymin,ymax, &
 [real(dp)::],[1._dp,1.2_dp,1.4_dp,1.6_dp], 'Independent variance fraction, &#951;','GLS / OLS MSE')
baseline=bot-(1._dp-ymin)/(ymax-ymin)*(bot-t)
call line(u,l,baseline,r,baseline,.true.)
do i=1,6
 xx=l+(real(i-1,dp)+.4_dp)/5.8_dp*(r-l)
 yy=bot-(fb(i,2)-ymin)/(ymax-ymin)*(bot-t)
 call line(u,xx,baseline,xx,yy)
 call mark(u,xx,yy,0)
 write(buf,'(f6.3)') fb(i,2)
 if(fb(i,2)>1) then
  call text(u,xx,yy-15,trim(adjustl(buf)),18,'middle')
 else
  call text(u,xx,yy+25,trim(adjustl(buf)),18,'middle')
 endif
enddo
write(u,'(a)') '<g id="panel-b-x-ticks">'
do i=1,6
 xx=l+(real(i-1,dp)+.4_dp)/5.8_dp*(r-l)
 write(buf,'(f7.3)') fb(i,1)
 call category_tick(u,xx,bot,buf)
enddo
write(u,'(a)') '</g>'
write(u,'(a)') '</svg>';close(u)
print '(a)', 'Figure 4 uses both CSVs from analysis.f90. Panel (b) refits each mixture.'
end program
