! The 42 independent candidate evaluations in sampling supply rows of the form
! (Nx,Ny,m,B,SD,half). Use the original array dimensions as a hard constraint.
subroutine check_choices(t)
 real(dp),intent(in)::t(42,6)
 logical::fixed(42)
 integer::io,k,s,nrows,lo,hi
 character(512)::l
 real(dp)::rr(11)
 fixed=t(:,1)*t(:,3)==60.and.t(:,2)*t(:,3)==20
 lo=minloc(t(:,6),dim=1);hi=minloc(t(:,6),dim=1,mask=fixed)
 call require(count(fixed)==5.and.lo>0.and.hi>0,'feasible array counts')
 open(newunit=io,file='engineering.txt',status='old')
 read(io,'(a)')l
 call require(l=='Fixed 60 x 20 sites: Nx Ny m B SD additive_half_width','array report header')
 nrows=0
 do k=1,42
   if(.not.fixed(k))cycle
   read(io,*,iostat=s)rr(1:6)
   call require(s==0,'fixed array record')
   call approx(rr(:6),t(k,:),2.e-13_dp,'fixed array geometry and half-width')
   nrows=nrows+1
 end do
 read(io,'(a)')l
 call require(l=='Counts and minima: n_free n_fixed free_triple fixed_triple free_half fixed_half increase_percent','array minima header')
 read(io,*,iostat=s)rr
 call require(s==0,'array minima record')
 call approx(rr(:10),[42._dp,real(nrows,dp),t(lo,1:3),t(hi,1:3),t(lo,6),t(hi,6)],2.e-13_dp,'feasible array minima')
 call approx(rr(11:11),[100*(t(hi,6)/t(lo,6)-1)],2.e-9_dp,'fixed array increment')
 close(io)
end subroutine
! Collapse the signed pairs by their two absolute lags, with no separable matrix products.
subroutine check_mixture(w,mu,v0)
 use verification_math,only:qp
 real(qp),intent(in)::w(64,16),mu,v0
 real(qp)::lag(0:63,0:15),ell,v1,viid,mixed,g,eta,crit,fit,physical
 real(dp)::row(8)
 integer::dx,dy,i,j,k,s,io
 character(512)::l
 lag=0
 do j=1,16
  do i=1,64
   do dy=1,16
    do dx=1,64
     lag(abs(i-dx),abs(j-dy))=lag(abs(i-dx),abs(j-dy))+w(i,j)*w(dx,dy)
    end do
   end do
  end do
 end do
 viid=.01_qp*lag(0,0)
 g=1.27_qp*real(z,qp)*sqrt(v0)
 open(newunit=io,file='engineering.txt',status='old')
 do i=1,9
   read(io,'(a)',iostat=s) l
   call require(s==0,'engineering file incomplete')
 end do
 call require(l=='Fixed Table 2 weights: ell eta pure_variance iid_variance eta95 mixture_variance fitted_coverage physical_coverage', &
              'mixture column order')
 do k=1,2
   ell=merge(.25_qp,.325_qp,k==1); v1=0
   do dy=0,15
    do dx=0,63
     v1=v1+lag(dx,dy)*exp(-(dx**2+4*dy**2)/(2048*ell**2))
    end do
   end do
   v1=.01_qp*v1; eta=.001_qp
   mixed=v1+eta*(viid-v1)
   crit=(1.27_qp**2*v0-v1)/(viid-v1)
   fit=1-erfc(g/sqrt(2*mixed))
   physical=1-(erfc((g-mu)/sqrt(2*mixed))+erfc((g+mu)/sqrt(2*mixed)))/2
   read(io,*,iostat=s)row
   call require(s==0,'mixture row')
   call approx(row(:2),real([ell,eta],dp),1.e-15_dp,'mixture design')
   call approx(row(3:6),real([v1,viid,crit,mixed],dp),2.e-13_dp,'mixture variance and crossover')
   call approx(row(7:),real([fit,physical],dp),2.e-11_dp,'mixture coverage')
 end do
 read(io,'(a)',iostat=s) l
 call require(s==iostat_end,'unexpected extra engineering rows')
 close(io)
end subroutine
