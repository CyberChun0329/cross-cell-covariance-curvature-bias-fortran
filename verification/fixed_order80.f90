! Replay the 42 designs of Section 5.2.3 with a standalone Fortran evaluator.
program probe_budget
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  integer, parameter :: count=42, budget=1200
  real(dp), parameter :: pi=acos(-1.0_dp), sigma=0.37_dp, z95=1.959963984540054_dp
  integer :: nx,ny,m,cells
  real(dp) :: q20(20),w20(20),x80(80),w80(80),row(6),free,restricted
  call legendre(q20,w20)
  call legendre(x80,w80)
  free=huge(1._dp); restricted=free
  do m=2,int(sqrt(real(budget,dp)))
   if(mod(budget,m*m)/=0)cycle
   cells=budget/(m*m)
   do nx=1,cells
    if(mod(cells,nx)/=0)cycle
    ny=cells/nx
    call evaluate(nx,ny,m,q20,w20,x80,w80,row)
    free=min(free,row(6))
    if(nx*m==60.and.ny*m==20)then
      print '(3i4,3es24.14)',nx,ny,m,row(3),row(5),row(6)
      restricted=min(restricted,row(6))
    end if
   end do
  end do
  print '(a,3es24.14)','free, restricted, percent increment ',free,restricted,(restricted/free-1)*100
contains
  subroutine evaluate(nx,ny,m,mnodes,mweights,rnodes,rweights,result)
    integer, intent(in) :: nx,ny,m
    real(dp), intent(in) :: mnodes(:), mweights(:), rnodes(:), rweights(:)
    real(dp), intent(out) :: result(6)
    real(dp), parameter :: cap=8.0_dp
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
            point=kernel(cx+hx*ux/2,cy+hy*uy/2)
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
                point=kernel(xi,eta)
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
    result(6)=result(3)+z95*result(5)
  end subroutine

  pure real(dp) function kernel(x,y) result(value)
    real(dp), intent(in) :: x,y
    real(dp) :: r2,r,a
    r2=(x-.5_dp)**2+y*y+.25_dp
    r=sqrt(r2)
    a=r/sqrt(40.0_dp)
    value=(10*erf(a)-r*sqrt(10/pi)*exp(-a*a)+r2*erfc(a)/2)/(4*pi*r*r2)
  end function

  subroutine legendre(nodes,weights)
    real(dp), intent(out) :: nodes(:),weights(:)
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
end program
