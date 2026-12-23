! Two fixed-design sensitivity checks. No reference outputs are inputs.
program engineering
  use thermal_numerics, only: dp, cell_moments, curvature_bounds, gauss_legendre, obs_x, obs_y, obs_z, hold_time
  use, intrinsic :: iso_fortran_env, only: qp=>real128
  implicit none (type,external)
  real(dp), parameter :: z95=1.959963984540054_dp
  integer :: nx,ny,m,cells,i,n,r,best(3),limited(3),u,ix,iy,ms
  real(dp) :: xc(300),yc(300),q(300,4),xg(20),wg(20),hx,hy,bs,bp,h,sd,free,restricted,d2,diag(4)
  real(qp) :: w(64,16),rx(64,64),ry(16,16),v0,v,g,dx,dy,sigma,omega,ell,header(5),iid,mix,mu,kappa
  real(qp),parameter :: eta=.001_qp
  call gauss_legendre(20,xg,wg)
  n=0; r=0; free=huge(h); restricted=free
  print '(a)','Fixed 60 x 20 sites: Nx Ny m B SD additive_half_width'
  do m=2,int(sqrt(1200._dp))
    if (mod(1200,m*m)/=0) cycle
    cells=1200/(m*m)
    do nx=1,cells
      if (mod(cells,nx)/=0) cycle
      ny=cells/nx
      call cell_moments(nx,ny,xc,yc,q,hx,hy,20,xg,wg)
      call curvature_bounds(nx,ny,m,hx,hy,xc,yc,q,obs_x,obs_y,obs_z,hold_time,8._dp,20,bs,bp)
      ! For the orthogonal columns, sum(w**2) is q^T (X^T X)^(-1) q.
      d2=(m*m-1)/3._dp
      diag=[real(m*m,dp),d2,d2,d2**2/(m*m)]
      sd=.37_dp*sqrt(sum(sum(q(:cells,:)**2,dim=1)/diag))
      h=min(bs,bp)+z95*sd
      n=n+1
      if (h<free) then
        free=h; best=[nx,ny,m]
      end if
      if (nx*m/=60.or.ny*m/=20) cycle
      r=r+1
      print '(3i5,3es24.14)',nx,ny,m,min(bs,bp),sd,h
      if (h<restricted) then
        restricted=h; limited=[nx,ny,m]
      end if
    end do
  end do
  print '(a)','Counts and minima: n_free n_fixed free_triple fixed_triple free_half fixed_half increase_percent'
  print '(8i5,3es24.14)',n,r,best,limited,free,restricted,100*(restricted/free-1)
  ! Keep the signed GLS weights and the central Gaussian half-width fixed.
  open(newunit=u,file='table2_inputs.dat',status='old',action='read')
  read(u,*) ix,iy,ms,dx,dy,sigma,omega,ell
  if (ix*ms/=64.or.iy*ms/=16) error stop 'Incompatible Table 2 geometry'
  read(u,*) header
  read(u,*) w
  close(u)
  open(newunit=u,file='kappa.dat',status='old',action='read')
  read(u,*) kappa
  close(u)
  iid=sigma**2*sum(w*w)
  mu=header(5)
  print '(a)','Fixed Table 2 weights: ell eta pure_variance iid_variance eta95 mixture_variance fitted_coverage physical_coverage'
  do m=1,2
    if(m==2)ell=1.3_qp*ell
    do i=1,64
      rx(:,i)=[(exp(-.5_qp*((n-i)*dx/ell)**2),n=1,64)]
    end do
    do i=1,16
      ry(:,i)=[(exp(-.5_qp*((n-i)*dy/ell)**2),n=1,16)]
    end do
    v=sigma**2*sum(w*matmul(rx,matmul(w,ry)))
    if(m==1)v0=v
    g=kappa*real(z95,qp)*sqrt(v0)
    mix=(1-eta)*v+eta*iid
    print '(8es24.14)',ell,eta,v,iid,(kappa**2*v0-v)/(iid-v),mix,erf(g/sqrt(2*mix)), &
         (erf((g+mu)/sqrt(2*mix))+erf((g-mu)/sqrt(2*mix)))/2
  end do
end program
