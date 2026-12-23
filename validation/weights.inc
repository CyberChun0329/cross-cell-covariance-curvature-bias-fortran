subroutine check_exported_weights(calibrated_variance)
 use verification_math, only: qp, gauss_quad, solve, kernel
 real(dp), intent(in) :: calibrated_variance
 integer, parameter :: nx=16, ny=4, ms=4, sites=ms*ms, ngx=nx*ms, ngy=ny*ms, order=14
 real(qp), parameter :: sx=1._qp/32, sy=1._qp/16, hx=ms*sx, hy=ms*sy
 real(qp), parameter :: sigma=.1_qp, omega=.5_qp, ell=.25_qp
 real(qp), parameter :: moment_tol=5.e-12_qp, weight_tol=2.e-11_qp, variance_tol=5.e-9_qp
 real(qp) :: weights(ngx,ngy), ols(ngx,ngy), local(sites), fitted(sites), design(sites,4), design_norm(4)
 real(qp) :: rx(ngx,ngx), ry(ngy,ngy), kkt(sites+4,sites+4), rhs(sites+4,4), weight_map(sites+4,4)
 real(qp) :: nodes(order), quad(order), x(ngx), y(ngy), profile(ngx,ngy)
 real(qp) :: xc, yc, xi, eta, ux, uy, integrand, moments(4), global_moments(3), target, computed(5)
 real(dp) :: metadata(9), summaries(5), row(1), extra
 character(64) :: cell
 character(*), parameter :: file='table2_inputs.dat'
 integer :: unit, status, i, j, s, t, ix, iy, u, v

 open(newunit=unit,file=file,status='old',action='read',iostat=status)
 call require(status==0,file//' open')
 call record(unit,'',metadata)
 call approx(metadata,[real(nx,dp),real(ny,dp),real(ms,dp),real(sx,dp),real(sy,dp), &
  real(sigma,dp),real(omega,dp),real(ell,dp),real(ell,dp)],0._dp,file//' design metadata')
 call record(unit,'',summaries)
 do j=1,ngy
  do i=1,ngx
   call record(unit,'',row)
   weights(i,j)=real(row(1),qp)
  end do
 end do
 read(unit,*,iostat=status) extra
 call require(status==iostat_end,file//' unexpected trailing weights')
 close(unit)
 call require(sum(weights)>0,file//' signed global constant moment')

 x=[(-1._qp+(i-.5_qp)*sx,i=1,ngx)]
 y=[(-.5_qp+(j-.5_qp)*sy,j=1,ngy)]
 do j=1,ngy
  profile(:,j)=exp(-(x**2+y(j)**2)/omega**2)
  ry(:,j)=exp(-.5_qp*((y-y(j))/ell)**2)
 end do
 do i=1,ngx
  rx(:,i)=exp(-.5_qp*((x-x(i))/ell)**2)
 end do

 ! Independently solve min w^T R w subject to the four bilinear moments.
 ! Use the full 16-point block and binary128 pivoted elimination. The
 ! same normalized design and covariance block apply at every cell.
 kkt=0
 rhs=0
 do t=1,sites
  uy=-1._qp+real(2*((t-1)/ms)+1,qp)/ms
  ux=-1._qp+real(2*mod(t-1,ms)+1,qp)/ms
  design(t,:)=[1._qp,ux,uy,ux*uy]
  do s=1,sites
   kkt(s,t)=rx(1+mod(s-1,ms),1+mod(t-1,ms))*ry(1+(s-1)/ms,1+(t-1)/ms)
  end do
 end do
 kkt(:sites,sites+1:)=design
 kkt(sites+1:,:sites)=transpose(design)
 do t=1,4
  rhs(sites+t,t)=1
 end do
 weight_map=solve(kkt,rhs)
 design_norm=sum(design**2,dim=1)

 ! Integrate the kernel and Gaussian profile on the physical cells.
 call gauss_quad(order,nodes,quad)
 global_moments=0
 target=0
 computed=0
 do j=1,ny
  yc=-.5_qp+(j-.5_qp)*hy
  iy=(j-1)*ms
  do i=1,nx
   xc=-1._qp+(i-.5_qp)*hx
   ix=(i-1)*ms
   moments=0
   do v=1,order
    eta=yc+hy*nodes(v)/2
    do u=1,order
     xi=xc+hx*nodes(u)/2
     integrand=quad(u)*quad(v)*hx*hy/4*real(kernel(real(xi,dp),real(eta,dp),.5_dp),qp)
     moments=moments+integrand*[1._qp,nodes(u),nodes(v),nodes(u)*nodes(v)]
     target=target+integrand*exp(-(xi**2+eta**2)/omega**2)
    end do
   end do
   global_moments=global_moments+[moments(1),xc*moments(1)+hx*moments(2)/2,yc*moments(1)+hy*moments(3)/2]
   local=reshape(weights(ix+1:ix+ms,iy+1:iy+ms),[sites])
   write(cell,'(a,i0,a,i0,a)') ' cell (',i,',',j,')'
   call require(all(abs(matmul(local,design)-moments)<=moment_tol*moments(1)),file//' four signed moments'//trim(cell))
   fitted=matmul(weight_map(:sites,:),moments)
   call require(all((local>0).eqv.(fitted>0)).and.norm2(local-fitted)<=weight_tol*norm2(fitted), &
    file//' signed GLS weights'//trim(cell))
   computed(4)=computed(4)+dot_product(local,matmul(kkt(:sites,:sites),local))
   ! Orthogonal columns on the local midpoint grid give the OLS weights.
   ols(ix+1:ix+ms,iy+1:iy+ms)=reshape(matmul(design,moments/design_norm),[ms,ms])
  end do
 end do
 call require(all(abs([sum(weights),dot_product(sum(weights,dim=2),x),dot_product(sum(weights,dim=1),y)] &
  -global_moments)<=moment_tol*global_moments(1)),file//' signed global constant and first moments')

 computed(1)=sigma**2*sum(ols**2)
 computed(2)=sum(ols*profile)-target
 computed(3)=sigma**2*sum(weights*matmul(rx,matmul(weights,ry)))
 computed(4)=sigma**2*computed(4)
 computed(5)=sum(weights*profile)-target
 call approx(summaries(1:1),real(computed(1:1),dp),real(variance_tol*computed(1),dp),file//' iid OLS variance')
 call approx(summaries(2:2),real(computed(2:2),dp),3.e-13_dp,file//' signed OLS bias')
 call approx(summaries(3:3),real(computed(3:3),dp),real(variance_tol*computed(3),dp),file//' GLS true variance')
 call approx(summaries(4:4),real(computed(4:4),dp),real(variance_tol*computed(4),dp),file//' GLS within-cell variance')
 call approx(summaries(5:5),real(computed(5:5),dp),3.e-13_dp,file//' signed GLS bias')
 call approx([calibrated_variance],real(computed(3:3),dp),real(variance_tol*computed(3),dp),'kappa.dat GLS central variance')
 call check_mixture(weights,computed(5),computed(3))
end subroutine
