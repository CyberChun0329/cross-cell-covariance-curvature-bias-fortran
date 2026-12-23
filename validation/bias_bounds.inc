subroutine bias_bounds_max(vtrue,vrep)
 real(dp),intent(in)::vtrue(:),vrep(:)
 integer::u,s,n,k
 character(2048)::l
 real(dp)::x(1)
 open(newunit=u,file='10.txt',status='old',iostat=s)
 call require(s==0,'bias bounds table4 open'); n=0
 do
  read(u,'(a)',iostat=s)l
  if(s==iostat_end)exit
  call require(s==0,'bias bounds table4 read')
  k=index(l,'Max oracle factor over listed ratios =')
  if(k==0)cycle
  n=n+1
  call require(len_trim(l(:k-1))==0,'bias bounds table4 maximum heading')
  call row_values(l(index(l,'=')+1:),x,'bias bounds table4 maximum parse')
  call approx(x,[maxval(max(1._dp,sqrt(vtrue/vrep)))],1e-12_dp,'bias bounds table4 maximum factor')
 end do
 close(u)
 call require(n==1,'bias bounds table4 maximum count')
end subroutine

subroutine bias_bounds_witness()
 real(dp)::g(8),w(8),hx,hy,dx,dy,cx,cy,val,mean2,x(1)
 integer::i,j,k,l,u,s,n,pos,na
 character(2048)::ln
 call bias_terms_gauss(g,w)
 hx=2._dp/60; hy=1._dp/30; mean2=(hx**2+hy**2)*15/192
 ! For f=4(x^2+y^2) the factor 4 cancels the cell mapping Jacobian 1/4.
 val=0
 do j=1,30
  cy=-.5_dp+(j-.5_dp)*hy
  do i=1,60
   cx=-1._dp+(i-.5_dp)*hx
   do l=1,8
    dy=hy*g(l)/2
    do k=1,8
     dx=hx*g(k)/2
     val=val+hx*hy*w(k)*w(l)*bias_terms_kernel(cx+dx,cy+dy)*(mean2-dx**2-dy**2)
    end do
   end do
  end do
 end do
 open(newunit=u,file='16.txt',status='old',iostat=s)
 call require(s==0,'bias bounds 16 open'); n=0; na=0
 do
  read(u,'(a)',iostat=s)ln
  if(s==iostat_end)exit
  call require(s==0,'bias bounds 16 read')
  pos=index(ln,'1e6 |bias_OLS|')
  if(pos>0)then
   na=na+1
   call row_values(ln(pos+14:),x,'bias bounds OLS absolute parse')
   call approx(x,[abs(val)*1e6_dp],1e-7_dp,'bias bounds 16 OLS quadrature')
  endif
  pos=index(ln,'1e6 bias_OLS signed')
  if(pos>0)then
   n=n+1
   call row_values(ln(pos+19:),x,'bias bounds OLS signed parse')
   call approx(x,[val*1e6_dp],1e-7_dp,'bias bounds 16 OLS signed')
  endif
 end do
 close(u)
 call require(n==1.and.na==1,'bias bounds 16 OLS counts')
end subroutine

subroutine bias_bounds_projection(result,parts)
 ! Independent cell integrals of the constant, x, y, and mixed coefficients.
 ! Reconstruct midpoint curvature and integrated projection residual separately.
 real(dp),intent(out)::result,parts(3)
 real(dp)::mx,my
 real(dp)::g(16),w(16),q(20),v(20),c(4),hx,hy,cx,cy,x,y,wt,sl,mid,res,d,fit
 real(dp),parameter::sites(4)=[-.75_dp,-.25_dp,.25_dp,.75_dp]
 integer::i,j,k,l,a,b,ix,iy
 call bias_terms_gauss(g,w); call bias_terms_gauss(q,v)
 hx=2._dp/60;hy=1._dp/30
 sl=(hx+hy)/4*sum(abs(1+sites/(sum(sites**2)/4)))
 mid=0;res=0;mx=0;my=0
 do j=1,30
  cy=-.5_dp+(j-.5_dp)*hy
  do i=1,60
   cx=-1._dp+(i-.5_dp)*hx; c=0
   do l=1,16
    do k=1,16
     wt=w(k)*w(l)/4*bias_terms_kernel(cx+hx*g(k)/2,cy+hy*g(l)/2)
     c=c+wt*[1._dp,3*g(k),3*g(l),9*g(k)*g(l)]
    end do
   end do
   mx=mx+(hx/4)**2*(sum(abs(c))+4*sl/hx*(abs(c(2))+abs(c(4))))
   my=my+(hy/4)**2*(sum(abs(c))+4*sl/hy*(abs(c(3))+abs(c(4))))
   mid=mid+(hx/4)**2*(sum(abs(c))+4*sl/hx*(abs(c(2))+abs(c(4))))+ &
       (hy/4)**2*(sum(abs(c))+4*sl/hy*(abs(c(3))+abs(c(4))))
   do iy=1,2
    do ix=1,2
     do b=1,20
      y=(q(b)+real(2*iy-3,dp))/2
      do a=1,20
       x=(q(a)+real(2*ix-3,dp))/2
       d=(hx*abs(x)+hy*abs(y))/2
       fit=c(1)+c(2)*x+c(3)*y+c(4)*x*y
       res=res+v(a)*v(b)/4*d*d*abs(bias_terms_kernel(cx+hx*x/2,cy+hy*y/2)-fit)
      end do
     end do
    end do
   end do
  end do
 end do
 result=hx*hy*8/24*mid+8*hx*hy/8*res
 parts=[hx*hy*8/24*mx,hx*hy*8/24*my,8*hx*hy/8*res]
end subroutine

! Reconstruct the represented matrix and solve independently by Gauss-Jordan.
! The 5% comparison accommodates different floating-point residuals, while
! still checking the magnitude of the inverse-amplified residual diagnostic.
subroutine axis_diagnostics(width,length,cond,estimate)
 use iso_fortran_env, only: qp=>real128
 real(dp),intent(out)::cond,estimate
 real(dp),intent(in)::width,length
 real(qp),parameter::z(4)=[-.75_qp,-.25_qp,.25_qp,.75_qp], e=64*epsilon(1._qp)
 real(qp)::a(6,6),b(6,12),row(12),id(6,6),inv(6,6),sol(6,2),rhs(6,2),d,ib,r,wq,lq
 character(32)::tmp
 integer::i,j,p
 write(tmp,'(f20.5)')width; read(tmp,*)wq
 write(tmp,'(f20.5)')length; read(tmp,*)lq
 a=0; id=0
 do i=1,6
  id(i,i)=1
 end do
 do i=1,4
  do j=1,4
   a(i,j)=exp(-.5_qp*(wq*(z(i)-z(j))/(2*lq))**2)
  end do
 end do
 a(:4,5)=1; a(5,:4)=1; a(:4,6)=z; a(6,:4)=z
 b(:,1:6)=a; b(:,7:12)=id
 do i=1,6
  p=i-1+maxloc(abs(b(i:6,i)),dim=1)
  call require(b(p,i)/=0,'bias bounds diagnostic singular')
  row=b(p,:); b(p,:)=b(i,:); b(i,:)=row/row(i)
  do j=1,6
   if(j/=i)b(j,:)=b(j,:)-b(j,i)*b(i,:)
  end do
 end do
 inv=b(:,7:12); sol=inv(:,5:6); rhs=id(:,5:6)
 d=maxval(sum(abs(id-matmul(a,inv))+e*(id+matmul(abs(a),abs(inv))),dim=2))
 call require(d<1.e-18_qp,'bias bounds diagnostic inverse residual')
 ib=(1+e)*maxval(sum(abs(inv),dim=2))/(1-d)
 r=(1+e)*ib*maxval(sum(abs(rhs-matmul(a,sol))+e*(abs(rhs)+matmul(abs(a),abs(sol))),dim=2)) &
   /maxval(sum(abs(sol),dim=2))
 call require(r>0.and.r<1,'axis diagnostic residual scale')
 cond=real(maxval(sum(abs(a),dim=2))*maxval(sum(abs(inv),dim=2)),dp)
 estimate=real((1+e)*r/(1-r),dp)
end subroutine

! The local mean of either squared offset is 5*h**2/64 for the four
! midpoint sites. The factor 4 in the quadratic cancels the Jacobian's 1/4.
subroutine bias_bounds_block_a()
 real(dp)::g(8),w(8),h,cx,cy,dx,dy,val,mean2,x(5)
 integer::u,s,i,j,k,l,n,nx
 character(2048)::ln
 call bias_terms_gauss(g,w)
 open(newunit=u,file='16.txt',status='old',iostat=s)
 call require(s==0,'bias bounds 16 A open')
 do
  read(u,'(a)',iostat=s)ln
  call require(s==0,'bias bounds 16 A heading')
  if(index(ln,'Nx    bias_OLS')>0)exit
 end do
 do n=1,4
  nx=8*2**(n-1); h=2._dp/nx; mean2=2*(5*h**2/64); val=0
  do j=1,nx/2
   cy=-.5_dp+(j-.5_dp)*h
   do i=1,nx
    cx=-1._dp+(i-.5_dp)*h
    do l=1,8
     dy=h*g(l)/2
     do k=1,8
      dx=h*g(k)/2
      val=val+h*h*w(k)*w(l)*bias_terms_kernel(cx+dx,cy+dy)*(mean2-dx**2-dy**2)
     end do
    end do
   end do
  end do
  read(u,'(a)',iostat=s)ln
  call require(s==0,'bias bounds 16 A row')
  call row_values(ln,x,'bias bounds 16 A parse')
  call approx(x(:1),[real(nx,dp)],0._dp,'bias bounds 16 A grid')
  call approx(x(2:2),[val],5.1e-11_dp,'bias bounds 16 A OLS signed')
 end do
 close(u)
end subroutine
