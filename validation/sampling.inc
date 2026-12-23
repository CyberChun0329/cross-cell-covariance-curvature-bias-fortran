subroutine check_sampling()
 integer :: f,s,i,j,nx,ny,m,cells,n,design(3),expect(3),count
 integer, parameter :: pcb(3,6)=reshape([15,5,4,23,12,4,27,14,4,30,15,4,23,12,4,30,15,4],[3,6])
 real(dp), parameter :: sig(6)=[.4_dp,.4_dp,.4_dp,.4_dp,.408_dp,.408_dp]
 real(dp) :: ranked(42,6),vals(6), variance,bias, row(9), nodes(20),weights(20),pcbrow(13),tol
 real(dp) :: rn(14),rw(14),tab(100,20),sdcheck,bcheck
 integer :: nr, matches, k
 character(2048) :: textline
 open(newunit=f,file='11.txt',status='old',action='read')
 read(f,'(a)') textline
 read(f,'(a)') textline
 do i=1,3
  read(f,*,iostat=s) design,vals(1:3)
  call require(s==0,'sampling GaN row')
  select case(i)
  case(1); expect=[12,4,5]
  case(2); expect=[15,5,4]
  case(3); expect=[20,15,2]
  end select
  call require(all(design==expect),'sampling GaN design')
  call sampling_gan(design,variance,bias)
  call approx(vals(1:3),[variance,bias,variance+bias**2],5e-15_dp,'sampling GaN independent variance bias MSE')
 end do
 close(f)
 call sampling_gauss(nodes,weights)
 open(newunit=f,file='17.txt',status='old',action='read')
 do
  read(f,'(a)',iostat=s) textline
  call require(s==0,'sampling rank header')
  if(index(textline,'NX   NY    m     B_safe')>0) exit
 end do
 count=0
 do m=2,int(sqrt(1200._dp))
  if(mod(1200,m*m)/=0) cycle
  cells=1200/(m*m)
  do nx=1,cells
   if(mod(cells,nx)/=0) cycle
   ny=cells/nx
   read(f,*,iostat=s) row
   call require(s==0,'sampling rank row')
   call require(all(row(:3)==real([nx,ny,m],dp)),'sampling rank design')
   call sampling_eval(nx,ny,m,nodes,weights,nodes,weights,8._dp,.37_dp,vals)
   do j=1,6
    tol=.5001_dp*10._dp**(floor(log10(abs(vals(j))))-4)
    call approx(row(j+3:j+3),vals(j:j),tol,'sampling fixed F=8 candidate')
   end do
   count=count+1
   ranked(count,:)=[real(nx,dp),real(ny,dp),real(m,dp),vals(3),vals(5),vals(6)]
  end do
 end do
 call require(count==42,'sampling rank count')
 call check_choices(ranked)
 do
  read(f,'(a)',iostat=s) textline
  call require(s==0,'sampling PCB header')
  if(index(textline,'Nx  Ny   m      M  sigma')>0) exit
 end do
 call sampling_gauss(rn,rw)
 call csv('pcb.csv',8,tab,nr,labels=pcb_methods)
 call require(nr==8,'sampling PCB csv count')
 do i=1,6
  read(f,*,iostat=s) pcbrow
  call require(s==0,'sampling PCB row')
  call require(all(pcbrow(:3)==real(pcb(:,i),dp)),'sampling PCB design axes')
  call require(pcbrow(4)==real(product(pcb(1:2,i))*pcb(3,i)**2,dp),'sampling PCB budget')
  call approx(pcbrow(5:5),sig(i:i),1e-10_dp,'sampling PCB noise')
  ! Two independent maps double the variance. The curvature bound is for their difference.
  call sampling_eval(pcb(1,i),pcb(2,i),pcb(3,i),nodes,weights,rn,rw,14._dp,sig(i),vals)
  sdcheck=sqrt(2._dp)*vals(5)
  bcheck=vals(2)
  ! D13.6 carries seven significant digits, with half a last digit for rounding.
  tol=.5001_dp*10._dp**(floor(log10(abs(sdcheck)))-6)
  call approx(pcbrow(6:6),[sdcheck],tol,'sampling PCB independent SD')
  tol=.5001_dp*10._dp**(floor(log10(abs(bcheck)))-6)
  call approx(pcbrow(7:7),[bcheck],tol,'sampling PCB independent B')
  matches=0
  do k=1,nr
   if(pcb_methods(k)/='OLS') cycle
   if(tab(k,1)/=pcbrow(4).or.abs(tab(k,2)-sig(i))>1e-12_dp) cycle
   matches=matches+1
   call approx(tab(k,4:4),[sdcheck],1e-14_dp,'sampling PCB csv SD')
   call approx(tab(k,5:5),[bcheck],1e-14_dp,'sampling PCB csv B')
  end do
  if(pcbrow(4)==4416._dp.or.pcbrow(4)==7200._dp) then
   call require(matches==1,'sampling PCB csv match')
  else
   call require(matches==0,'sampling PCB csv unexpected match')
  end if
  do j=1,6
   read(f,'(a)',iostat=s) textline
   call require(s==0,'sampling PCB checks')
  end do
 end do
 close(f)
end subroutine
    subroutine sampling_gan(design, variance, bias)
        integer, intent(in) :: design(3)
        real(dp), intent(out) :: variance, bias
        real(dp) :: g(24), wg(24), nodes(88), weights(88), q(4), profile(4), diagonal(4)
        real(dp) :: stencil(design(3)), hx, hy, cx, cy, rx, ry, x, y, truth, fitted, axis_norm
        integer :: i, j, a, b, m

        call sampling_gauss(g,wg)
        call sampling_gauss(nodes,weights)
        truth=0
        do i=1,size(nodes)
            x=nodes(i)
            do j=1,size(nodes)
                y=nodes(j)/2
                truth=truth+weights(i)*weights(j)/2*sampling_kernel(x,y)*exp(-4*(x*x+y*y))
            end do
        end do

        m=design(3)
        stencil=[(real(2*i-1-m,dp)/m,i=1,m)]
        axis_norm=sum(stencil*stencil)
        diagonal=[real(m*m,dp), m*axis_norm, m*axis_norm, axis_norm**2]
        hx=1._dp/design(1)
        hy=.5_dp/design(2)
        variance=0
        fitted=0
        do i=1,design(1)
            cx=-1+(2*i-1)*hx
            do j=1,design(2)
                cy=-.5_dp+(2*j-1)*hy
                q=0
                do a=1,size(g)
                    rx=g(a)
                    do b=1,size(g)
                        ry=g(b)
                        q=q+hx*hy*wg(a)*wg(b)*sampling_kernel(cx+hx*rx,cy+hy*ry)*[1._dp,rx,ry,rx*ry]
                    end do
                end do
                profile=0
                do a=1,m
                    rx=stencil(a)
                    x=cx+hx*rx
                    do b=1,m
                        ry=stencil(b)
                        y=cy+hy*ry
                        profile=profile+exp(-4*(x*x+y*y))*[1._dp,rx,ry,rx*ry]
                    end do
                end do
                variance=variance+sum(q*q/diagonal)
                fitted=fitted+sum(q*profile/diagonal)
            end do
        end do
        variance=.37_dp**2*variance
        bias=fitted-truth
    end subroutine sampling_gan

  subroutine sampling_eval(nx,ny,m,mnodes,mweights,rnodes,rweights,cap,sigma,result)
    integer, intent(in) :: nx,ny,m
    real(dp), intent(in) :: mnodes(:), mweights(:), rnodes(:), rweights(:)
    real(dp), intent(out) :: result(6)
    real(dp), intent(in) :: cap,sigma
    real(dp) :: hx,hy,area,ux,uy,cx,cy,mu,span,xi,eta,point,measure,radius2
    real(dp) :: moments(4), projected(4), basis(4), diagonal(4), xs(m), pw
    real(dp) :: sum_var,nodal,safe_integral,projection_integral,midpoint,hm,dmx,dmy
    integer :: i,j,k,l,xhalf,yhalf
    hx=2.0_dp/nx
    hy=1.0_dp/ny
    area=hx*hy
    xs=[(real(2*i-1-m,dp)/m,i=1,m)]
    mu=sum(xs**2)/m
    diagonal=m*m*[1.0_dp,mu,mu,mu*mu]
    span=sum(abs(1+xs/mu))*(hx+hy)/m
    sum_var=0
    nodal=0
    safe_integral=0
    projection_integral=0
    midpoint=0
    do j=1,ny
      cy=-0.5_dp+(j-0.5_dp)*hy
      do i=1,nx
        cx=-1.0_dp+(i-0.5_dp)*hx
        moments=0
        do k=1,size(mnodes)
          ux=mnodes(k)
          do l=1,size(mnodes)
            uy=mnodes(l)
            basis=[1.0_dp,ux,uy,ux*uy]
            point=sampling_kernel(cx+hx*ux/2,cy+hy*uy/2)
            moments=moments+(mweights(k)*mweights(l)*point*area/4)*basis
          end do
        end do
        ! The sample design is orthogonal. This gives the iid variance without
        ! inserting the individual weights into the producer's variance loop.
        sum_var=sum_var+sum(moments**2/diagonal)
        do k=1,m
          do l=1,m
            basis=[1.0_dp,xs(k),xs(l),xs(k)*xs(l)]
            pw=dot_product(moments,basis/diagonal)
            radius2=((hx*abs(xs(k))+hy*abs(xs(l)))/2)**2
            nodal=nodal+abs(pw)*radius2
          end do
        end do
        projected=moments*[1.0_dp,3.0_dp,3.0_dp,9.0_dp]/area
        hm=sum(abs(projected))
        dmx=2*sum(abs(projected([2,4])))/hx
        dmy=2*sum(abs(projected([3,4])))/hy
        midpoint=midpoint+(area*cap/24)*((hx/m)**2*(hm+2*span*dmx)+(hy/m)**2*(hm+2*span*dmy))
        do xhalf=-1,1,2
          do yhalf=-1,1,2
            do k=1,size(rnodes)
              ux=(xhalf+rnodes(k))/2
              xi=cx+hx*ux/2
              do l=1,size(rnodes)
                uy=(yhalf+rnodes(l))/2
                eta=cy+hy*uy/2
                point=sampling_kernel(xi,eta)
                basis=[1.0_dp,ux,uy,ux*uy]
                radius2=((hx*abs(ux)+hy*abs(uy))/2)**2
                measure=rweights(k)*rweights(l)*area*radius2/16
                safe_integral=safe_integral+measure*point
                projection_integral=projection_integral+measure*abs(point-dot_product(projected,basis))
              end do
            end do
          end do
        end do
      end do
    end do
    result(1)=cap*(nodal+safe_integral)/2
    result(2)=cap*projection_integral/2+midpoint
    result(3)=min(result(1),result(2))
    result(4)=sigma**2*sum_var
    result(5)=sqrt(result(4))
    result(6)=result(3)+1.959963984540054_dp*result(5)
  end subroutine

  pure real(dp) function sampling_kernel(x,y) result(value)
    real(dp), intent(in) :: x,y
    real(dp), parameter :: pi=acos(-1._dp)
    real(dp) :: r2,r,a
    r2=(x-.5_dp)**2+y*y+.25_dp
    r=sqrt(r2)
    a=r/sqrt(40.0_dp)
    value=(10*erf(a)-r*sqrt(10/pi)*exp(-a*a)+r2*erfc(a)/2)/(4*pi*r*r2)
  end function

  subroutine sampling_gauss(nodes,weights)
    real(dp), intent(out) :: nodes(:),weights(:)
    real(dp), parameter :: pi=acos(-1._dp)
    real(dp) :: x,p,previous,next,delta,derivative
    integer :: n,k,j,iteration
    n=size(nodes)
    do k=1,n/2
      x=cos(pi*(4*k-1)/(4*n+2))
      do iteration=1,30
        previous=1
        p=x
        do j=2,n
          next=(real(2*j-1,dp)*x*p-(j-1)*previous)/j
          previous=p
          p=next
        end do
        derivative=n*(previous-x*p)/(1-x*x)
        delta=p/derivative
        if (abs(delta)<=2*epsilon(x)) exit
        x=x-delta
      end do
      if (iteration>30) error stop 'Quadrature roots did not converge'
      nodes(k)=-x
      nodes(n+1-k)=x
      weights(k)=2/((1-x*x)*derivative**2)
      weights(n+1-k)=weights(k)
    end do
    if (abs(sum(weights)-2)>2e-14_dp) error stop 'Wrong quadrature weight normalization'
  end subroutine
