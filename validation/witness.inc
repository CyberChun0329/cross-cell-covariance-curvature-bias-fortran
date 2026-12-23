subroutine check_null_witness()
 ! Reconstruct the specified contrast and the witness without producer inputs.
 integer,parameter :: ng=64,nc=12,nt=32,nsite=4
 integer,parameter :: nx(2)=[23,30],ny(2)=[12,15],orders(2)=[10,18]
 real(dp),parameter :: goals(2)=[.8_dp,.95_dp],sigma=.4_dp,hold=10._dp
 real(dp),parameter :: curvature=14._dp,quad=curvature/2,mixed=0._dp
 real(dp),parameter :: sites(nsite)=[-.75_dp,-.25_dp,.25_dp,.75_dp],site_ss=sum(sites**2)
 character(*),parameter :: file='experiments.txt',heading='5.4.5 Physical and steady PCB null witness,'
 character(8192) :: line
 real(dp) :: xg(ng),wg(ng),xc(nc),wc(nc),xt(nt),wt(nt),moments(2,3),steady(2),kernels(2),polynomial
 real(dp) :: x,y,a,b,det,coef(5),reported(8),residuals(2),amp,hx,hy,cx,cy,u,v,f,local(6)
 real(dp) :: bias,mu,variance,sd,weight,lo,hi,cap,ceiling
 integer :: unit,stat,i,j,grid,ix,iy,p,q,step,order

 open(newunit=unit,file=file,status='old',action='read',iostat=stat)
 call require(stat==0,file//' open')
 do
  read(unit,'(a)',iostat=stat) line
  call require(stat==0,'PCB null witness section missing')
  if(index(adjustl(line),heading)==1) exit
 end do
 call require(trim(adjustl(line))==heading//' 7(x^2+y^2)-a-b*x','PCB null witness polynomial label for F=14')
 call record(unit,'witness_coefficients:',remainder=line)
 call require(line=='a b determinant physical_residual steady_residual','PCB null witness coefficient header')
 call record(unit,'witness_coefficients',coef)
 call record(unit,'power_ceiling:',remainder=line)
 call require(line=='sites_per_map order goal abs_alternative_mean sd abs_witness_bias max_additive_B ceiling', &
              'PCB null witness power header')

 ! The stated polynomial has constant Hessian entries (2*quad, 2*quad, mixed).
 call require(max(2*abs(quad),abs(mixed))<=curvature,'PCB null witness Hessian exceeds F=14')
 call witness_gauss(xg,wg)
 call witness_gauss(xc,wc)
 call witness_gauss(xt,wt)
 moments=0
 steady=0
 do j=1,ng
  y=xg(j)/2
  do i=1,ng
   x=xg(i)
   polynomial=quad*(x*x+y*y)+mixed*x*y
   kernels=wg(i)*wg(j)/2*witness_kernels(x,y,hold,xt,wt)
   moments(:,1)=moments(:,1)+kernels
   moments(:,2)=moments(:,2)+x*kernels
   moments(:,3)=moments(:,3)+polynomial*kernels
   steady=steady+kernels(2)*[exp(-4*(x*x+y*y)),exp(-((x-.1_dp)**2+y*y)/.55_dp**2)]
  end do
 end do
 ! Rows are deficit and steady; columns integrate 1, x and the quadratic term.
 det=moments(1,1)*moments(2,2)-moments(2,1)*moments(1,2)
 call require(abs(det)>1e-3_dp,'PCB null witness moment system is singular')
 b=(moments(2,3)-moments(2,1)*moments(1,3)/moments(1,1))/(det/moments(1,1))
 a=(moments(1,3)-b*moments(1,2))/moments(1,1)
 call approx(coef(:2),[a,b],2e-12_dp,'PCB null witness coefficients for F=14')
 call approx(coef(3:3),[det],2e-14_dp,'PCB null witness moment determinant')
 residuals=moments(:,3)-matmul(moments(:,:2),coef(:2))
 call approx(residuals,[0._dp,0._dp],2e-14_dp,'PCB null witness deficit and steady constraints')
 call approx(coef(4:5),residuals,2e-14_dp,'PCB null witness reported residuals')
 ! Section 5.4.5: this unscaled contrast cannot be realized by two
 ! nonnegative maps at the example's specified common steady reading.
 call require(a>=2.8_dp.and.abs(b)<=1._dp,'PCB witness disc assumptions')
 call require(steady(1)<57._dp/(100*sqrt(10._dp)), 'PCB witness nonnegative-map threshold')
 amp=steady(1)/steady(2)

 do grid=1,2
  hx=1._dp/nx(grid)
  hy=.5_dp/ny(grid)
  bias=0
  mu=0
  variance=0
  do iy=1,ny(grid)
   cy=-.5_dp+(2*iy-1)*hy
   do ix=1,nx(grid)
    cx=-1._dp+(2*ix-1)*hx
    local=0
    do j=1,nc
     v=xc(j)
     do i=1,nc
      u=xc(i)
      kernels=witness_kernels(cx+hx*u,cy+hy*v,hold,xt,wt)
      f=hx*hy*wc(i)*wc(j)*kernels(1)
      local=local+f*[1._dp,u,v,u*v,u*u,v*v]
     end do
    end do
    ! Bilinear OLS reproduces affine terms and xy. Each centred square
    ! projects to the mean of the squared midpoint coordinates in that axis.
    bias=bias+quad*(hx**2*(site_ss/nsite*local(1)-local(5)) &
                    +hy**2*(site_ss/nsite*local(1)-local(6)))
    do q=1,nsite
     y=cy+hy*sites(q)
     do p=1,nsite
      x=cx+hx*sites(p)
      u=sites(p)/site_ss
      v=sites(q)/site_ss
      weight=local(1)/nsite**2+(u*local(2)+v*local(3))/nsite+u*v*local(4)
      mu=mu+weight*(exp(-4*(x*x+y*y))-amp*exp(-((x-.1_dp)**2+y*y)/.55_dp**2))
      variance=variance+weight**2
     end do
    end do
   end do
  end do
  mu=abs(mu)
  bias=abs(bias)
  sd=sigma*sqrt(2*variance)
  lo=0
  hi=.002_dp
  call require(tail(z,mu/sd)>goals(grid).and.tail(z+hi/sd,mu/sd)<goals(grid),'PCB null witness bias bracket')
  do step=1,54
   cap=(lo+hi)/2
   if(tail(z+cap/sd,mu/sd)>goals(grid)) then
    lo=cap
   else
    hi=cap
   end if
  end do
  cap=(lo+hi)/2
  ceiling=tail(z+bias/sd,mu/sd)
  call require(bias>cap.and.ceiling<goals(grid),'PCB null witness does not rule out the power target')
  do order=1,size(orders)
   call record(unit,'power_ceiling',reported)
   call approx(reported(:3),[real(nx(grid)*ny(grid)*nsite**2,dp),real(orders(order),dp),goals(grid)], &
               0._dp,'PCB null witness design')
   call approx(reported(4:5),[mu,sd],2e-13_dp,'PCB null witness alternative mean and SD')
   call approx(reported(6:7),[bias,cap],2e-13_dp,'PCB null witness OLS bias and tolerance')
   call approx(reported(8:8),[ceiling],2e-11_dp,'PCB null witness additive power ceiling')
  end do
 end do
 call end_report(unit,file,'Experiment checks passed.')
end subroutine check_null_witness

pure function witness_kernels(x,y,hold,nodes,weights) result(kernels)
 real(dp),intent(in) :: x,y,hold,nodes(:),weights(:)
 real(dp),parameter :: pi=acos(-1._dp),depth=.5_dp,edges(2)=[3._dp,10._dp]
 real(dp) :: kernels(2),radius2,cut,s(size(nodes)),lo,hi,part
 integer :: j

 ! Put s=R/(2 sqrt(time)) in the heat impulse, then integrate it with
 ! min(time,hold) for the deficit. Beyond s=10 the Gaussian tail is negligible.
 radius2=(x-.5_dp)**2+y*y+depth**2
 cut=sqrt(radius2/hold)/2
 s=cut*(1+nodes)/2
 part=hold*cut/2*sum(weights*s*s*exp(-s*s))
 lo=cut
 do j=1,size(edges)
  hi=edges(j)
  s=(lo+hi+(hi-lo)*nodes)/2
  part=part+radius2*(hi-lo)/8*sum(weights*exp(-s*s))
  lo=hi
 end do
 kernels(1)=2*depth*part/(pi*sqrt(pi)*radius2**1.5_dp)
 kernels(2)=depth/(2*pi*radius2**1.5_dp)
end function witness_kernels

subroutine witness_gauss(nodes,weights)
 real(dp),intent(out) :: nodes(:),weights(:)
 real(dp),parameter :: pi=acos(-1._dp)
 real(dp) :: root,slope,delta,p,previous,older
 integer :: n,i,j,step

 n=size(nodes)
 do i=1,(n+1)/2
  root=cos(pi*(i-.25_dp)/(n+.5_dp))
  do step=1,32
   p=1
   previous=0
   do j=1,n
    older=previous
    previous=p
    p=((2*j-1)*root*previous-(j-1)*older)/j
   end do
   slope=n*(previous-root*p)/(1-root*root)
   delta=p/slope
   if(abs(delta)<=2*epsilon(root)) exit
   root=root-delta
  end do
  call require(step<=32,'PCB null witness quadrature root')
  nodes(i)=-root
  nodes(n+1-i)=root
  weights(i)=2/((1-root*root)*slope*slope)
  weights(n+1-i)=weights(i)
 end do
end subroutine witness_gauss
