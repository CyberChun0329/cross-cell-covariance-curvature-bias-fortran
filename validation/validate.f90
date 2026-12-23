program validate
use, intrinsic :: iso_fortran_env, only: real64, iostat_end
use, intrinsic :: ieee_arithmetic
implicit none
! Validate the generated numerical results independently of the estimators.
! Regression references below are outputs, never computational inputs.
integer, parameter :: dp=real64
real(dp), parameter :: z=1.959963984540054_dp
character(24), parameter :: scenarios(5)=[character(24):: 'Uncorrelated', 'Correlated, correct', &
 'Ignore cross-cell', 'Calibration, delta=0.30', 'Known bias added']
character(26) :: table2_csv_names(5)
character(32), parameter :: table3_names(7)=[character(32):: &
 'Direct quadrature','Affine correction','Q (Eq. 84)','Global quadratic', &
 'OLS, within-only','OLS, full','GLS, full']
character(3), parameter :: joint_methods(2)=[character(3)::'OLS','Q']
character(3), parameter :: pcb_methods(8)=[character(3)::'OLS','OLS','Q','Q','OLS','OLS','Q','Q']
real(dp) :: a(100,20),b(100,20), c(100,20),k,base,v, caps(2),amplitudes(2),figure2_variances(4)
integer :: n,m,i,j,u,ios,nn,mm
character(34) :: table3_csv_names(7)
character(2048) :: line,last
character(64) :: fname
do i=1,5
 table2_csv_names(i)='"'//trim(scenarios(i))//'"'
end do
do i=1,7
 table3_csv_names(i)='"'//trim(table3_names(i))//'"'
end do
! Reject explicit non-finite tokens in every input file.
do i=1,17
 write(fname,'(i2.2,".txt")') i
 call scan(trim(fname))
end do
call scan('engineering.txt'); call scan('kappa.dat'); call scan('table2_inputs.dat'); call scan('caps.dat')
call scan('figure1.csv'); call scan('figure2.csv'); call scan('figure3.csv')
call scan('figure4a.csv'); call scan('figure4b.csv'); call scan('table2.csv')
call scan('table3.csv'); call scan('table4.csv'); call scan('joint.csv')
call scan('joint_refined.csv'); call scan('pcb.csv'); call scan('bounds.txt')
call scan('experiments.txt'); call scan('analysis.txt'); call scan('gls_precision.txt')
call scan('checks.txt'); call scan('figures.txt'); call scan('pcb_amplitudes.dat')
call exact_line('analysis.txt','Quadrature-order and calibration checks passed.')
call numeric('pcb_amplitudes.dat',2,b,m)
call require(m==1,'amplitude record count')
call approx(b(1,1:2),[.88060251871461559_dp,.77196444547722820_dp],1.e-13_dp,'matched amplitudes')
amplitudes=b(1,1:2)
! Figure data and their underlying numerical records.
call numeric('01.txt',7,a,n); call require(n==3,'01 rows')
call require(maxval(abs(a(1:n,2)-a(1:n,5)))<1e-12_dp,'two paths')
call csv('figure2.csv',4,a,n); call require(n==4,'figure2 rows')
call approx(a(1:4,3),[1.76276338833717e-7_dp,4.40608468608933e-8_dp, &
  1.1014601716488e-8_dp,2.75361074458622e-9_dp],1e-19_dp,'figure2 scale')
call approx(a(1:4,4)/a(1:4,3),[.984_dp,1.017_dp,.997_dp,1.012_dp],.0005_dp,'figure2 ratios')
call numeric('03.txt',4,b,m)
call require(m==4,'03 figure2 rows')
call approx(reshape(a(1:4,1:2),[8]),reshape(b(1:4,1:2),[8]),0._dp,'figure2 raw grid')
call approx(reshape(a(1:4,3:4),[8]),reshape(b(1:4,3:4),[8]),1e-19_dp,'figure2 raw variances')
figure2_variances=a(1:4,3)
call contains_text('03.txt','Park-Miller seed 20261212')
call certificate15()
call numeric('04.txt',5,a,n); call require(n==3,'04 rows')
call approx(a(1:3,5),[1._dp,4._dp,16._dp],1e-10_dp,'04 scaling')
call numeric('05.txt',4,a,n); call require(n>=3,'05 rows')
call approx(a(1:3,3)*1e8_dp,[7.51993_dp,7.52007_dp,7.52060_dp],.000005_dp,'05')
call csv('figure1.csv',5,a,n); call require(n==12,'figure1 rows')
call numeric('02.txt',5,b,m); call require(m==n,'02 Figure 1 rows')
call approx(a(1:n,1),b(1:n,1),0._dp,'figure1 omega')
call approx(a(1:n,2),b(1:n,2),0._dp,'figure1 h')
call approx(a(1:n,3),b(1:n,3),1e-15_dp,'figure1 signed bias')
call require(all(a(1:n,2)>0).and.all(a(1:n,3)>0),'figure1 positive h and signed Gaussian biases')
call approx(a(1:n,4),log(abs(a(1:n,3))),1e-12_dp,'figure1 log absolute bias')
call approx(a(1:n,5),log(a(1:n,2)),1e-12_dp,'figure1 log h')
call csv('figure3.csv',4,a,n); call require(n==8,'figure3 rows')
call numeric('07.txt',4,b,m); call require(m==8,'figure3 raw rows')
call approx(a(1:8,1),[.25_dp,.25_dp,.25_dp,.25_dp,1._dp,1._dp,1._dp,1._dp],0._dp,'figure3 design')
call approx(b(1:8,1),[.25_dp,.25_dp,.25_dp,.25_dp,1._dp,1._dp,1._dp,1._dp],0._dp,'figure3 design')
call approx(a(1:8,2),[.5_dp,.25_dp,.125_dp,.0625_dp,.5_dp,.25_dp,.125_dp,.0625_dp],0._dp,'figure3 design')
call approx(reshape(a(1:8,1:4),[32]),reshape(b(1:8,1:4),[32]),1e-14_dp,'figure3 raw correspondence')
! Stored variances from an independent calculation on the Figure 3 grids.
! Tolerances include quadrature and summation error.
do i=1,5,4
 call approx(a(i:i+3,3),[7.0552325947158406e-7_dp,1.7627633883371835e-7_dp, &
  4.4060846860893527e-8_dp,1.1014601716488085e-8_dp],1e-18_dp,'figure3 independent variance')
end do
call approx(a(1:8,4),[1.3284580867904959e-5_dp,1.3223961334579599e-5_dp, &
 1.3205616645945501e-5_dp,1.3200766718843465e-5_dp,5.9687863187929798e-5_dp, &
 5.9616645443112185e-5_dp,5.9596014362406409e-5_dp,5.9590653095371820e-5_dp], &
 5e-16_dp,'figure3 correlated variance')
call figure3_labels(a)
call csv('figure4a.csv',5,a,n); call require(n==4,'figure4a rows')
call approx(a(1:4,3),[3.92676229410606e-6_dp,2.04192448407681e-6_dp, &
  1.04778431905293e-6_dp,5.33039217830364e-7_dp],1e-16_dp,'figure4a absolute variances')
call approx(a(1:4,4),[1._dp,.5200_dp,.2668_dp,.1357_dp],.00005_dp,'figure4a ratios')
call approx(a(1:4,5),[.5722_dp,.7400_dp,.8551_dp,.9234_dp],.00005_dp,'figure4a shares')
call approx(a(1:4,3)/a(1,3),a(1:4,4),1e-12_dp,'figure4a identity')
call csv('figure4b.csv',3,a,n); call require(n==6,'figure4b rows')
call approx(a(1:6,1),[0._dp,.001_dp,.01_dp,.1_dp,.2_dp,1._dp],1e-15_dp,'figure4b eta grid')
call approx(a(1:6,2),[1.542_dp,1.291_dp,1.227_dp,1.004_dp,.992_dp,1._dp],.0005_dp,'figure4b')
! Tables and calibration.
call numeric('14.txt',5,a,n); call require(n==5,'14 rows')
call approx(a(1:5,1),[.05_dp,.10_dp,.20_dp,.30_dp,.50_dp],0._dp,'14 delta grid')
call approx(a(1:5,2),[257._dp,257._dp,257._dp,4097._dp,257._dp],0._dp,'14 sample')
call approx(a(1:5,3),[1.042_dp,1.083_dp,1.164_dp,1.241_dp,1.384_dp],.0005_dp,'14 calibration')
call approx(a(4,3:5),[1.24073145046_dp,.325_dp,.325_dp],2e-9_dp,'14 calibration detail')
! On these five specific meshes the sampled maxima are the upper-right corners.
do i=1,5
 call approx(a(i,4:5),spread(.25_dp*(1+a(i,1)),1,2),6e-11_dp,'14 maximum location on delta grid')
end do
open(newunit=u,file='kappa.dat',status='old',iostat=ios); call require(ios==0,'kappa file')
read(u,*,iostat=ios) k,base,v; close(u); call require(ios==0,'kappa parse')
call approx([k,base],[1.27_dp,1.2690833167_dp],2e-8_dp,'kappa'); call require(k==ceiling(100*base)/100._dp,'kappa ceiling')
call check_exported_weights(v)
call csv('table2.csv',5,a,n,labels=table2_csv_names); call require(n==5,'table2 rows')
call check_calibration(a,k,base)
call approx(a(1:5,1),[.95_dp,.95_dp,.362_dp,.987_dp,.997_dp],.0005_dp,'table2 fitting')
call approx(a(1:5,2),[.949_dp,.837_dp,.234_dp,.935_dp,.975_dp],.0005_dp,'table2 physical')
call approx(a(1:5,3),[1._dp,10.912965_dp,2.620570_dp,13.859466_dp,16.316459_dp],1e-6_dp,'table2 widths')
call approx([a(4,5)],[k*k*v],1e-13_dp,'table2 kappa')
call suffix('08.txt',5,5,c); call approx(reshape(a(1:5,1:5),[25]),reshape(c(1:5,1:5),[25]),1e-13_dp,'table2 raw correspondence')
call csv('table3.csv',5,b,m,labels=table3_csv_names); call table3_raw_labels(); call require(m==7,'table3 rows')
! Except for within-only OLS, the reported and true variances must be identical.
do i=1,7
 if (i/=5) call approx(b(i,3:3),b(i,2:2),1e-17_dp,'table3 full interval variance')
end do
call approx(b(1:7,1)*1e5_dp,[2.079793_dp,1.366552_dp,.430275_dp,16.939608_dp, &
  2.136806_dp,2.136806_dp,-314.398007_dp],2e-6_dp,'table3 bias')
call approx(b(1:7,4),[1.321919_dp,1.321256_dp,1.320414_dp,1.292190_dp,1.321842_dp,1.321842_dp,2.038002_dp],5e-7_dp,'table3 mse')
call approx(b(1:7,4),1e5_dp*(b(1:7,2)+b(1:7,1)**2),3e-9_dp,'table3 identity')
do i=1,7
 call approx([b(i,5)],[1-tail(z*sqrt(b(i,3)/b(i,2)),b(i,1)/sqrt(b(i,2)))],3e-9_dp,'table3 coverage')
end do
call approx([a(2,2)],[b(7,5)],1e-8_dp,'table2 table3 coverage')
call approx([a(3,4)],[b(7,2)],1e-13_dp,'table2 table3 variance')
call approx(b(1:7,5),[.950_dp,.950_dp,.950_dp,.950_dp,.458_dp,.950_dp,.837_dp],.0005_dp,'table3 coverage reference')
call require(b(5,3)<b(5,2).and.b(5,5)<.5_dp,'table3 within only')
call approx([b(5,2)],[b(6,2)],1e-14_dp,'OLS shared variance')
call ols06(c)
call approx(c(1,1:2),[b(5,3),b(5,2)],1e-13_dp,'OLS raw variance')
call suffix('09.txt',4,7,c); call approx(reshape(b(1:7,1:5),[35]),reshape(c(1:7,1:5),[35]),1e-13_dp,'table3 raw correspondence')
call csv('table4.csv',7,c,n); call require(n==7,'table4 rows')
call exact_line('10.txt',' alpha  Vrep  Vtrue  ratio  kappa_local')
call exact_line('10.txt',' alpha  cov_nom  cov_inf  W_nom  W_inf')
call approx(c(1:7,1),[.5_dp,.7_dp,.85_dp,1._dp,1.15_dp,1.3_dp,1.5_dp],2e-15_dp,'table4 length ratios')
call approx(c(1:7,2),[6.82656979648392e-7_dp,6.92446492596921e-7_dp,7.15936227480749e-7_dp, &
  7.62962775384376e-7_dp,8.45806996619334e-7_dp, &
  9.83229670420782e-7_dp,1.30308506511681e-6_dp],1e-18_dp,'table4 scale')
call approx(c(1:7,2)/c(1:7,3),c(1:7,4),1e-10_dp,'table4 ratio')
call approx(max(1._dp,sqrt(c(1:7,4))),c(1:7,5),1e-10_dp,'table4 factor')
call approx(c(1:7,6),[.709_dp,.850_dp,.916_dp,.950_dp,.966_dp,.972_dp,.970_dp],.0005_dp,'table4 coverage')
call approx(c(1:7,7),[.950_dp,.950_dp,.950_dp,.950_dp,.966_dp,.972_dp,.970_dp],.0005_dp,'table4 adjusted')
call bias_bounds_max(c(1:7,2),c(1:7,3))
call numeric('10.txt',5,a,n); call require(n==14,'10 rows')
call approx(a(8:14,1),c(1:7,1),0._dp,'table4 coverage length ratios')
do i=1,7
 call require(c(i,3)>0._dp,'table4 reported variance positive')
 call approx(c(i,6:7),[1-tail(z/sqrt(c(i,4)),0._dp),1-tail(z*c(i,5)/sqrt(c(i,4)),0._dp)], &
             1e-12_dp,'table4 fitted coverage identity')
end do
call approx(a(1:7,1),c(1:7,1),0._dp,'table4 raw alpha')
call approx(a(1:7,2),c(1:7,3),1e-18_dp,'table4 raw reported')
call approx(a(1:7,3),c(1:7,2),1e-18_dp,'table4 raw true')
call approx(a(8:14,2),c(1:7,6),1e-12_dp,'table4 raw coverage')
! Application examples and joint uncertainty.
call model11(a)
call approx(a(1:3,1),[.03196247479_dp,.03196247479_dp,.03241037637_dp],5e-11_dp,'11 means')
call approx(a(1:3,2),[.00101464143_dp,.00175570586_dp,.00116379624_dp],5e-11_dp,'11 sd')
call numeric('12.txt',4,a,n); call require(n==6,'12 rows')
call approx(a(1:3,1),[.000887715545879_dp,0._dp,0._dp],2e-14_dp,'12 bias')
call approx(a(1:3,2),[1.327225027641e-5_dp,5.376179869234e-6_dp,5.376179869234e-6_dp],1e-16_dp,'12 variance')
call approx(a(1:3,3),a(1:3,1)**2+a(1:3,2),1e-16_dp,'12 mse')
call approx(a(4:6,2)+a(4:6,3),a(4:6,4),1e-16_dp,'12 total')
call approx(a(4:6,3)/a(4:6,4),[.0171_dp,.0857_dp,.277_dp],.0005_dp,'12 share')
call approx(a(2,1:3),a(3,1:3),1e-14_dp,'12 same estimate')
call approx([a(1,2)/a(2,2)],[2.47_dp],.005_dp,'12 efficiency')
call approx([1-a(3,4)/a(2,4)],[.0857_dp],.00005_dp,'12 underreport')
call check_independent(figure2_variances,a(1:3,1:4))
call check_gls_precision()
call numeric('17.txt',9,a,n); call require(n>=42,'17 enumeration'); n=42
call require(all(a(1:n,1)*a(1:n,2)*a(1:n,3)**2==1200._dp),'17 budget')
call require(minval(a(1:n,3))>=2,'17 minimum')
do i=1,n
 do j=i+1,n
  call require(any(a(i,1:3)/=a(j,1:3)),'17 duplicate')
 end do
end do
i=minloc(a(1:n,9),dim=1)
call approx(a(i,1:3),[25._dp,12._dp,2._dp],0._dp,'17 optimum')
call approx([a(i,9)],[.0021341_dp],5e-8_dp,'17 optimum value')
call numeric('17.txt',13,a,n); call require(n==6,'17 power rows')
call approx(a(1:6,4),[1200._dp,4416._dp,6048._dp,7200._dp,4416._dp,7200._dp],0._dp,'17 M')
call approx(a(1:6,5),[.4_dp,.4_dp,.4_dp,.4_dp,.408_dp,.408_dp],0._dp,'17 sigma')
call approx(a(1:6,13),[30.23_dp,81.29_dp,91.58_dp,95.38_dp,79.75_dp,94.64_dp],.005_dp,'17 power')
do i=1,6
 call approx([a(i,8)],[a(i,7)/a(i,6)],1e-6_dp,'17 bias ratio')
 call approx([a(i,9)],[z+a(i,8)],1.2e-6_dp,'17 additive')
 call approx([tail(a(i,10),a(i,8))],[.05_dp],1.4e-7_dp,'17 calibrated')
end do
call power13(b)
call approx(a(1:4,11),b(1:4,1)*100,6e-6_dp,'13 and 17 power')
call approx(a(1:4,11),[31.92_dp,81.47_dp,91.65_dp,95.41_dp],.005_dp,'17 displaced power')
call approx(a(1:4,12),[24.42_dp,79.15_dp,90.55_dp,94.79_dp],.005_dp,'17 additive power')
call csv('joint.csv',8,a,n,labels=joint_methods); call require(n==2,'joint rows')
call approx(a(1:2,6),[.000284948452078_dp,.000148210641088_dp],1e-11_dp,'joint bias')
call approx(a(1:2,8),[.0087373335733_dp,.00872050297592_dp],1e-11_dp,'joint width')
call check_joint(a(1:2,1:8),'joint')
c(1:2,1:5)=a(1:2,1:5)
call csv('joint_refined.csv',8,a,n,labels=joint_methods); call require(n==2,'refined rows')
call approx(a(1:2,6),[.000144361963_dp,.000148210728_dp],2e-15_dp,'refined bias')
call approx(reshape(a(1:2,1:5),[10]),reshape(c(1:2,1:5),[10]),1e-14_dp,'refined diagnostics correspondence')
call approx(a(1:2,2),[.00363565223763_dp,.0036337476102_dp],1e-13_dp,'nominal standard deviations')
call approx(a(1:2,4),[.00444879420773_dp,.00444684915732_dp],1e-13_dp,'joint standard deviations')
call check_joint(a(1:2,1:8),'joint_refined')
open(newunit=u,file='caps.dat',status='old',iostat=ios); call require(ios==0,'caps file')
read(u,'(a)',iostat=ios) line; call require(ios==0,'caps line')
read(line,*,iostat=ios) caps; call require(ios==0,'caps parse')
block
 real(dp)::extra
 read(line,*,iostat=ios) caps,extra; call require(ios<0,'caps columns')
 read(u,'(a)',iostat=ios) last; call require(ios<0,'caps extra line')
end block
close(u)
call require(all(ieee_is_finite(caps)).and.all(caps>0),'caps finite positive')
call approx(caps,[.000144361963_dp,.000148210728_dp],2e-15_dp,'caps reference')
call require(all(a(1:2,6)<=caps),'refined caps')
call approx(caps,a(1:2,6),2e-15_dp,'caps correspondence')
call numeric('17.txt',13,b,m); call require(m==6,'17 pcb rows')
call csv('pcb.csv',8,a,n,labels=pcb_methods); call require(n==8,'pcb rows')
call approx(a(1:8,1),[4416._dp,4416._dp,4416._dp,4416._dp,7200._dp,7200._dp,7200._dp,7200._dp], &
 0._dp,'pcb sites')
call approx(a(1:8,2),[.4_dp,.408_dp,.4_dp,.408_dp,.4_dp,.408_dp,.4_dp,.408_dp],1e-15_dp,'pcb sigma')
call require(all(a(1:8,3:6)>0),'pcb positive mean, sd, bias and cutoff')
call require(all(a(1:8,7:8)>=0).and.all(a(1:8,7:8)<=1),'pcb power domain')
do i=1,8
 call approx([tail(a(i,6),a(i,5)/a(i,4))],[.05_dp],1e-10_dp,'pcb cutoff')
 call approx([tail(z+a(i,5)/a(i,4),a(i,3)/a(i,4)),tail(a(i,6),a(i,3)/a(i,4))],a(i,7:8),1e-10_dp,'pcb power')
 if(pcb_methods(i)=='OLS') then
  nn=0
  do j=1,6
   if(b(j,4)==a(i,1).and.b(j,5)==a(i,2)) then
    nn=nn+1
    call approx(b(j,12:13),a(i,7:8)*100,6e-6_dp,'pcb 17 correspondence')
    ! 13 has no sensitivity rows. Reconstruct nominal power from the
    ! full-precision mean and SD for every overlapping budget/noise pair.
    call approx(b(j,11:11),[100._dp*tail(z,a(i,3)/a(i,4))],5.001e-6_dp,'17 PCB nominal power')
   end if
  end do
  call require(nn==1,'17 PCB nominal record count')
 end if
end do
call approx(a([3,4,7,8],7)*100,[80.08_dp,78.51_dp,95.03_dp,94.26_dp],.005_dp,'pcb Q additive')
call approx(a([3,4,7,8],8)*100,[81.40_dp,79.87_dp,95.40_dp,94.66_dp],.005_dp,'pcb Q calibrated')
call check_experiments(amplitudes,c(1:2,1:5),a([1,5],1:8),caps)
! Certificates and rendered figures.
call contains_text('16.txt','ALL NUMERICAL CHECKS : PASS'); call contains_text('17.txt','ALL CHECKS: PASS')
open(newunit=u,file='bounds.txt',status='old',iostat=ios); call require(ios==0,'bounds file'); last=''
do
 read(u,'(a)',iostat=ios) line; if(ios/=0) exit
 call require(index(line,'FAIL')==0,'bounds failure marker')
 if(len_trim(line)>0) last=trim(line)
end do
close(u); call require(trim(last)=='PASS ENCLOSURES','bounds last line')
! Match selected complete endpoint records, including exact 1024-site bounds.
call exact_line('bounds.txt','(B.13) lower bound on R_*  [3.0950440067256, 3.0950440067257]')
call exact_line('bounds.txt','(B.12) kernel value term  [3.1104455497343, 3.1104455497344]')
call exact_line('bounds.txt','(B.12) kernel variation term  [0.0978386921153, 0.0978386921154]')
call exact_line('bounds.txt','(B.12) face term  [0.0945634379932, 0.0945634379933]')
call exact_line('bounds.txt','(B.12) B_Q  [3.3028476798429, 3.3028476798430]')
call exact_line('bounds.txt','OLS quadratic witness absolute-bias lower bound  [3.7439277286712, 3.7439277286713]')
call exact_line('bounds.txt','OLS quadratic witness absolute-bias upper bound  [4.5471581632164, 4.5471581632165]')
call exact_line('bounds.txt','OLS quadratic witness signed bias  [-4.5471581632165, -3.7439277286712]')
call exact_line('bounds.txt','Q exact upper bound 116557658831/786432000000000')
call exact_line('bounds.txt','Q upper in 1e-12 units 148210728')
call exact_line('bounds.txt','OLS exact upper bound 67800270182360650243/469654673817600000000000')
call exact_line('bounds.txt','OLS upper in 1e-12 units 144361963')
do i=1,4
 write(fname,'("figure",i1,".svg")') i
 open(newunit=u,file=trim(fname),status='old',iostat=ios); call require(ios==0,'svg open')
 inquire(unit=u,size=j); call require(j>1000,'svg size'); close(u)
 call contains_text(trim(fname),'<svg'); call contains_text(trim(fname),'</svg>')
 select case(i)
 case(1)
  call svg_count(trim(fname),'<circle ',5); call svg_count(trim(fname),'<polygon ',5)
  call svg_count(trim(fname),'stroke-dasharray=',4)
 case(2)
  call svg_count(trim(fname),'<circle ',5); call svg_count(trim(fname),'<line ',14)
 case(3)
  call svg_count(trim(fname),'<circle ',5); call svg_count(trim(fname),'<rect ',6)
  call svg_count(trim(fname),'<polygon ',5); call svg_count(trim(fname),'stroke-dasharray=',4)
 case(4)
  call svg_count(trim(fname),'<circle ',11); call svg_count(trim(fname),'stroke-dasharray=',5)
  call svg_count(trim(fname),'<line ',29)
 end select
 call check_markers(i,trim(fname))
end do
call check_fitted_lines()
call check_null_witness()
call audit_production()
call audit_crossings()
call check_plot_labels()
! Reconstruct the branch-specific quantities before any external checksum comparison.
call check_physical()
call check_fig_sources()
call check_random_rank()
call check_sampling()
call check_covariance()
call check_response()
call check_bias_terms()
call bias_bounds_witness()
call bias_bounds_block_a()
call check_plot_annotations()
call check_figure_axes_and_stems()
print '(a)','All implemented numerical checks passed.'
contains
include 'weights.inc'
include 'witness.inc'
include 'lines.inc'
include 'physical.inc'
include 'figcheck.inc'
include 'randomrank.inc'
include 'response.inc'
include 'sampling.inc'
include 'engineering.inc'
include 'covariance.inc'
include 'plot_labels.inc'
include 'bias_terms.inc'
include 'bias_bounds.inc'
! Cross-check 09 -> 14 -> 08 at the printed precision of each file.
subroutine check_calibration(tab,kappa,upper)
 real(dp), intent(in) :: tab(:,:), kappa, upper
 real(dp) :: endpoints(3), mesh(5,5), lower,upper_end
 real(dp) :: moments(5), delta(5), row(5), w(1024), rem(1), lim(1), sharp(5), reported(1), factor(1)
 real(dp) :: vtrue(5), vused(5), bias(5), width, unit95, q0, qmax, adj, lim2, fac2, ci
 integer :: j,file,stat
 character(512) :: line
 open(newunit=file,file='table2_inputs.dat',status='old',action='read')
 read(file,'(a)') line
 read(file,*) moments
 read(file,*) w
 close(file)
 vtrue=[moments(1),spread(moments(3),1,4)]
 vused=vtrue
 vused(3)=moments(4)
 vused(4)=moments(3)*kappa**2
 bias=[moments(2),spread(moments(5),1,4)]
 call approx(tab(1:5,4),vtrue,6e-16_dp,'table2 strategy true variance')
 call approx(tab(1:5,5),vused,6e-16_dp,'table2 strategy interval variance')
 unit95=z*sqrt(moments(1))
 open(newunit=file,file='08.txt',status='old',action='read')
 call record(file,'Table 2: (Nx,Ny,m)=(16,4,4), sigma=0.10, omega=0.50')
 call record(file,'Correlated cases lx= 0.25, ly= 0.25')
 call record(file,'Applied calibration factor',reported)
 call approx(reported,[kappa],0._dp,'08 factor from 14')
 call record(file,'Scenario Fitted coverage Physical coverage Relative width True variance Interval variance')
 do j=1,5
  read(file,'(a)',iostat=stat) line
  call require(stat==0.and.line(:24)==scenarios(j),'table2 raw scenario label')
  call row_values(line(25:),row,'table2 raw numeric row')
  width=z*sqrt(vused(j))
  if(j==5) width=width+abs(bias(j))
  call approx(tab(j,1:3),[1-tail(width/sqrt(vtrue(j)),0._dp), &
    1-tail(width/sqrt(vtrue(j)),bias(j)/sqrt(vtrue(j))),width/unit95],7e-11_dp,'table2 coverage or width identity')
 end do
 call record(file,'Table 2 calibrated relative width',reported)
 call approx(reported,[anint(10*tab(4,3))/10],0._dp,'08 printed calibrated width')
 read(file,'(a)',iostat=stat) line
 call require(stat==iostat_end,'08 trailing records')
 close(file)
 open(newunit=file,file='14.txt',status='old',action='read')
 call record(file,'Appendix C.1: fixed-weight calibration')
 call record(file,'Calibrated correlation length per axis',reported)
 call approx(reported,[.25_dp],0._dp,'14 calibrated reference length')
 call record(file,'delta points sampled factor lx ly')
 do j=1,5
  call record(file,'',delta)
  mesh(:,j)=delta
  if(j==4) then
   call approx(delta(1:1),[.30_dp],0._dp,'14 and 08 calibration tolerance')
   q0=moments(3)/.01_dp
   qmax=q0*delta(3)**2
  end if
 end do
 do j=1,5
  call record(file,'Grid first last step',endpoints)
  lower=.25_dp*(1-mesh(1,j)); upper_end=.25_dp*(1+mesh(1,j))
  call approx(endpoints,[lower,upper_end,(upper_end-lower)/(mesh(2,j)-1)],1.e-15_dp,'14 actual grid endpoints and step')
  call require(all(mesh(4:5,j)>=lower-6.e-11_dp.and.mesh(4:5,j)<=upper_end+6.e-11_dp),'14 maximum domain')
  call require(maxval(abs(mesh(4:5,j)-lower-anint((mesh(4:5,j)-lower)/endpoints(3))*endpoints(3)))<6.e-11_dp, &
               '14 maximum grid membership')
 end do
 call record(file,'C.2 interpolation remainder in Q',rem)
 call record(file,'C.2 numerical upper bound',lim)
 call record(file,'Upward-rounded factor for Table 2',factor)
 adj=(sum(abs(w))*.15_dp/(2*4096*.175_dp))**2
 call approx(rem,[adj*(16*exp(-2._dp)+6*exp(-1._dp))],1e-14_dp,'14 interpolation remainder')
 call approx(lim,[sqrt((qmax+rem(1))/q0)],2e-10_dp,'14 interpolation upper bound')
 call approx([lim(1),factor(1)],[upper,kappa],6e-11_dp,'14 kappa.dat correspondence')
 call record(file,'C.2 bounds interpolation in exact arithmetic.')
 call record(file,'Floating-point and weight errors are unenclosed.')
 call record(file,'Wrote kappa.dat for program 08.')
 call record(file,'Sensitivity only (C.2): allowance upper_bound rounded_factor relative_width physical_coverage')
 call record(file,'Sharper calibration',sharp)
 read(file,'(a)',iostat=stat) line
 call require(stat==iostat_end,'14 trailing records')
 close(file)
 adj=adj*2/sqrt(exp(1._dp))
 lim2=sqrt((qmax+adj)/q0)
 fac2=ceiling(lim2*100)/100._dp
 ci=1-tail(z*fac2,moments(5)/sqrt(moments(3)))
 call approx(sharp(1:1),[adj],2e-16_dp,'14 sharper allowance')
 call approx(sharp(2:5),[lim2,fac2,z*fac2*sqrt(moments(3))/unit95,ci],2e-10_dp,'14 sharper sensitivity')
end subroutine
! Recorded values are checked against the two raw production programs.
subroutine audit_production()
 real(dp) :: raw(100,20), tab(100,20), v(12), fit, cov, total, gaps(3)
 integer :: rows,unit,k,stat,j
 character(512) :: l
 character(10) :: label
 character(*),parameter :: f='gls_audit.txt'
 call scan(f)
 call numeric('06.txt',4,raw,rows)
 call require(rows==3,'06 rows for GLS comparison')
 call csv('table4.csv',7,tab,rows)
 call require(rows==7,'table 4 rows for GLS comparison')
 open(newunit=unit,file=f,status='old',action='read')
 do k=1,3
   read(unit,'(a)',iostat=stat) l
   call require(stat==0,'GLS comparison header')
 end do
 do k=1,17
   read(unit,'(a)',iostat=stat) l
   call require(stat==0,'GLS comparison missing row')
   if(k<=3) then
     label='06'
     fit=raw(k,1); cov=fit; total=raw(k,4)
   else
     j=(k-2)/2
     fit=.05_dp*tab(j,1)
     if(mod(k,2)==0) then
       label='10 assumed'; cov=fit; total=tab(j,3)
     else
       label='10 true'; cov=.05_dp; total=tab(j,2)
     end if
   end if
   call require(adjustl(l(:10))==label,'GLS comparison case')
   v=ieee_value(0._dp,ieee_quiet_nan)
   read(l(11:),*,iostat=stat) v
   call require(stat==0.and.all(ieee_is_finite(v)),'GLS comparison data')
   call approx(v(1:2),[fit,cov],1e-14_dp,'GLS fit/covariance lengths')
   call require(all(v(3:5)>=0).and.v(3)<=3e-15_dp.and.v(4)<=1e-14_dp.and.v(5)<=2e-12_dp,'GLS weights and moments')
   call require(all(v(6:11)>0),'GLS positive variances on tested grids')
   gaps=abs(v(6:10:2)/v(7:11:2)-1)
   call require(maxval(gaps)<=1e-8_dp.and.v(12)>=0.and.v(12)<=1e-8_dp,'GLS variance agreement')
   call approx([v(12)],[maxval(gaps)],2e-14_dp,'GLS reported relative difference')
   call approx(v(6:7)+v(8:9),v(10:11),2e-14_dp*total+1e-19_dp,'GLS variance partition')
   call approx([v(10)],[total],2e-13_dp*total,'GLS reported variance')
   if(k<=3) call approx(v(6:10:2),raw(k,2:4),1e-18_dp,'06 GLS split')
 end do
 read(unit,'(a)',iostat=stat) l
 call require(stat==0.and.l=='PASS: all fitted lengths, variance pairs, and dense routes','GLS comparison status')
 read(unit,'(a)',iostat=stat) l
 call require(stat==iostat_end,'GLS comparison extra rows')
 close(unit)
end subroutine

subroutine audit_crossings()
 integer :: k,j,rows,rule,unit,stat,i
 real(dp) :: pcbtab(100,20),values(6),sd,bias,mu,cut,lo,hi
 real(dp), parameter :: targets(4)=[.8_dp,.8_dp,.95_dp,.95_dp]
 character(512) :: l
 character(*),parameter :: f='pcb_thresholds.csv'
 call scan(f)
 call csv('pcb.csv',8,pcbtab,rows,.true.)
 call require(rows==8,'PCB input rows')
 open(newunit=unit,file=f,status='old',action='read')
 read(unit,'(a)',iostat=stat) l
 call require(stat==0.and.l=='method,sites_per_map,target,additive_sigma,joint_sigma,additive_sigma_refined,joint_sigma_refined', &
               'PCB threshold header')
 do k=1,4
    read(unit,'(a)',iostat=stat) l
    call require(stat==0,'PCB threshold rows')
    call require(count([(l(i:i)==',',i=1,len_trim(l))])==6,'PCB threshold fields')
    j=index(l,',')
    call require(l(:j-1)==merge('OLS','Q  ',mod(k,2)==1),'PCB threshold label')
    values=ieee_value(0._dp,ieee_quiet_nan)
    read(l(j+1:),*,iostat=stat) values
    call require(stat==0.and.all(ieee_is_finite(values)),'PCB threshold numbers')
    j=2*k-1
    call approx(values(1:2),[pcbtab(j,1),targets(k)],1e-14_dp,'PCB target or budget')
    call require(all(values(3:6)>.36_dp).and.all(values(3:6)<.44_dp),'PCB bracket')
    call approx(values(3:4),values(5:6),3e-8_dp,'PCB threshold quadrature')
    do rule=1,2
       sd=pcbtab(j,4)*values(2+rule)/pcbtab(j,2)
       bias=pcbtab(j,5)/sd
       mu=pcbtab(j,3)/sd
       cut=z+bias
       if(rule==2) then
          lo=0; hi=4
          do i=1,55
             cut=(lo+hi)/2
             if(tail(cut,bias)>.05_dp) then
                lo=cut
             else
                hi=cut
             end if
          end do
       end if
       call approx([tail(cut,mu)],[targets(k)],2e-12_dp,'PCB power at noise crossing')
    end do
 end do
 read(unit,'(a)',iostat=stat) l
 call require(stat==iostat_end,'PCB threshold extra rows')
 close(unit)
end subroutine
subroutine require(ok,msg)
 logical,intent(in)::ok
 character(*),intent(in)::msg
 if(.not.ok) then
  print '(a)', 'FAIL: '//msg
  error stop 1
 end if
end subroutine
subroutine approx(x,y,t,msg)
 real(dp),intent(in)::x(:),y(:),t
 character(*),intent(in)::msg
 call require(size(x)==size(y),msg//' shape')
 call require(all(ieee_is_finite(x)).and.all(ieee_is_finite(y)),msg//' finite')
 call require(all(abs(x-y)<=t),msg)
end subroutine
real(dp) function tail(q,d)
 real(dp),intent(in)::q,d
 tail=(erfc((q-d)/sqrt(2._dp))+erfc((q+d)/sqrt(2._dp)))/2
end function

subroutine check_joint(data,file)
 real(dp),intent(in)::data(:,:)
 character(*),intent(in)::file
 integer::row
 call require(all(data>0),file//' positive weights, variances, bias and widths')
 call approx(data(:,4)**2,data(:,3),1e-13_dp,file//' uncertainty')
 call approx(data(:,4)/data(:,2),data(:,5),1e-13_dp,file//' sd ratio')
 call approx(z*data(:,4)+data(:,6),data(:,7),1e-13_dp,file//' additive half-width')
 do row=1,2
  call approx([tail(data(row,8)/data(row,4),data(row,6)/data(row,4))],[.05_dp],1e-10_dp,file//' calibrated coverage')
 end do
end subroutine

! The text reports have fixed experiment designs. Parse the section and row keys,
! allowing formatting changes in whitespace and in the printed numbers.
subroutine record(unit,key,values,remainder)
 integer,intent(in)::unit
 character(*),intent(in)::key
 real(dp),intent(out),optional::values(:)
 character(*),intent(out),optional::remainder
 character(8192)::raw,normalized,file
 integer::stat,p,used,start
 inquire(unit=unit,name=file)
 do
  read(unit,'(a)',iostat=stat) raw
  call require(stat==0,trim(file)//' missing record '//key)
  if(verify(trim(raw),' '//achar(9))/=0) exit
 end do
 normalized=''; used=0
 do p=1,len_trim(raw)
  if(raw(p:p)==' '.or.raw(p:p)==achar(9)) then
   if(used==0) cycle
   if(normalized(used:used)==' ') cycle
   used=used+1
   normalized(used:used)=' '
  else
   used=used+1
   normalized(used:used)=raw(p:p)
  end if
 end do
 start=len_trim(key)+1
 if(start>1) call require(index(normalized,trim(key)//' ')==1,trim(file)//' record '//key)
 if(present(values)) call row_values(normalized(start:),values,trim(file)//' '//key)
 if(present(remainder)) remainder=adjustl(normalized(start:))
end subroutine

subroutine row_values(body,values,context)
 character(*),intent(in)::body,context
 real(dp),intent(out)::values(:)
 real(dp)::extra
 integer::stat
 call require(verify(trim(body),'0123456789EeDd+-. '//achar(9))==0,context//' numeric fields')
 read(body,*,iostat=stat) values
 call require(stat==0,context//' missing or invalid fields')
 call require(all(ieee_is_finite(values)),context//' finite fields')
 read(body,*,iostat=stat) values,extra
 call require(stat==iostat_end,context//' extra fields')
end subroutine

subroutine end_report(unit,file,status)
 integer,intent(in)::unit
 character(*),intent(in)::file,status
 character(8192)::raw
 integer::stat
 call record(unit,status,remainder=raw)
 call require(len_trim(raw)==0,file//' success status')
 do
  read(unit,'(a)',iostat=stat) raw
  if(stat==iostat_end) exit
  call require(stat==0,file//' read')
  call require(verify(trim(raw),' '//achar(9))==0,file//' unexpected trailing record')
 end do
 close(unit)
end subroutine

subroutine check_experiments(amp,joint,pcb,cap)
 real(dp),intent(in)::amp(:),joint(:,:),pcb(:,:),cap(:)
 integer,parameter::orders(3)=[40,70,110],grids(4)=[8,16,32,64],projection_orders(4)=[5,10,14,20]
 real(dp)::projection_independent,projection_parts(3),projection_total
 real(dp),parameter::projection_ref(4)=[4.8106724693596692e-6_dp,4.8106292800841744e-6_dp, &
   4.8106459387858633e-6_dp,4.8106444359334842e-6_dp]
 real(dp),parameter::steady=.148238765716392_dp, deficit=.031947999265654_dp
 real(dp),parameter::power_goals(2)=[.80_dp,.95_dp], lengths(2)=[.25_dp,1._dp]
 real(dp),parameter::holding_times(2)=[.001_dp,10._dp]
 integer::unit,stat,r,s
 real(dp)::x(8),root,prev_slab(2),prev_power(5),mu,sd,bias,max_b,slab_ref(2,2)
 character(*),parameter::file='experiments.txt'
 open(newunit=unit,file=file,status='old',action='read',iostat=stat)
 call require(stat==0,file//' open')
 call record(unit,'Independent thermal-deficit experiments')
 call record(unit,'Floating-point quadrature and convergence checks.')
 call record(unit,'4.5 Continuous correlated-variance limits')
 call record(unit,'reference:')
 call record(unit,'contrast:')
 call record(unit,'concentric_zero:')
 call record(unit,'variance_limit:')
 do r=1,3
  call record(unit,'reference',x(:3))
  call approx(x(:3),[real(orders(r),dp),steady,deficit],2e-14_dp,file//' reference')
  call record(unit,'contrast',x(:5))
  call approx(x(:3),[real(orders(r),dp),0._dp,amp(1)],3e-14_dp,file//' concentric profile')
  call require(x(4)>0.and.x(5)<0,file//' concentric signs at times 1 and 10')
  call record(unit,'concentric_zero',x(:2))
  call approx(x(:2),[real(orders(r),dp),4.526_dp],.0005_dp,file//' concentric zero')
  if(r==1) root=x(2)
  call approx(x(2:2),[root],1e-9_dp,file//' concentric zero convergence')
  call record(unit,'contrast',x(:5))
  call approx(x(:3),[real(orders(r),dp),.1_dp,amp(2)],3e-14_dp,file//' displaced profile')
  call require(all(x(4:5)>0),file//' displaced contrast signs')
  do s=1,2
   call record(unit,'variance_limit',x(:3))
   call approx(x(:2),[real(orders(r),dp),lengths(s)],0._dp,file//' variance limit design')
   call require(x(3)>0,file//' positive variance limit')
   if(s==1) call approx(x(3:3),[1.31991259e-5_dp],5e-13_dp,file//' length .25 variance limit')
   if(s==2) call approx(x(3:3),[5.95888479e-5_dp],5e-13_dp,file//' length 1 variance limit')
  end do
 end do

 call record(unit,'4.2 Signed Gaussian OLS bias')
 call record(unit,'m signed_bias')
 call record(unit,'',x(:2))
 call approx(x(:2),[20._dp,1.94817e-7_dp],5e-13_dp,file//' Gaussian bias at m=20')
 call record(unit,'',x(:2))
 call approx(x(:2),[80._dp,-7.62390e-7_dp],5e-13_dp,file//' Gaussian bias at m=80')
 call record(unit,'4.7 Signed asymmetric-profile bias,')
 call record(unit,'method signed_bias')
 call record(unit,'OLS',x(:1)); call approx(x(:1),[1.667e-5_dp],5.1e-9_dp,file//' asymmetric OLS bias')
 call record(unit,'GLS',x(:1)); call approx(x(:1),[-2.382e-3_dp],5.1e-7_dp,file//' asymmetric GLS bias')
 call record(unit,'Q',x(:1)); call approx(x(:1),[3.177e-6_dp],5.1e-10_dp,file//' asymmetric Q bias')

 call record(unit,'4.8 Corrected-to-OLS variance ratio')
 call record(unit,'nx ny variance_ratio')
 do r=1,4
  call record(unit,'',x(:3))
  call approx(x(:2),[real(grids(r),dp),real(grids(r)/2,dp)],0._dp,file//' ratio grid')
  call require(x(3)>.9995_dp.and.x(3)<1.0001_dp,file//' independent variance ratio')
 end do
 call record(unit,'5.1.5 Joint sampling diagnostic')
 call record(unit,'method min_weight sd_at_0.25 sd_at_0.325')
 do r=1,2
  call record(unit,trim(joint_methods(r)),x(:3))
  call approx(x(:3),joint(r,[1,2,4]),1e-13_dp,file//' joint diagnostics')
 end do
 call record(unit,'OLS quadratic absolute bias',x(:1))
 call require(x(1)>.000140_dp.and.x(1)<cap(1),file//' OLS quadratic witness and cap')
 call bias_bounds_projection(projection_independent,projection_parts)
 call record(unit,'B.4 OLS projection bound')
 call record(unit,'order_per_quadrant_axis projection_bound')
 do r=1,4
  call record(unit,'',x(:2))
  call approx(x(:1),[real(projection_orders(r),dp)],0._dp,file//' projection order')
  call approx(x(2:2),projection_ref(r:r),1e-12_dp,file//' projection reference')
  if(r==4) then
   projection_total=x(2)
   call approx(x(2:2),[projection_independent],2e-13_dp,file//' projection independent')
  end if
 end do
 call record(unit,'projection components order 20',x(:3))
 call approx(x(:3),projection_parts,1e-15_dp,file//' projection components')
 call approx([sum(x(:3))],[projection_total],1e-17_dp,file//' projection component sum')

 call record(unit,'5.2.1 Synthetic geometry sensitivity')
 call record(unit,'extended_window:')
 do r=1,2
  call record(unit,'extended_window',x(:4))
  call approx(x(:1),[real(60*(r+1),dp)],0._dp,file//' extended window order')
  call approx(x(2:2),[.036461471744_dp],2e-12_dp,file//' extended window deficit')
  call approx(x(3:4),[x(2)/deficit-1,(x(2)-deficit)/.00101464143_dp],3e-8_dp,file//' extended window shifts')
 end do
 do s=1,2
  call slab_impulse(holding_times(s),slab_ref(:,s))
  ! Compare the 120-node integral with stored 180-node impulse results.
  call approx(slab_ref(:,s),[.12142005539901_dp, &
    merge(.00012142005539901_dp,.011821141184493_dp,s==1)],2e-13_dp, &
    file//' slab quantitative reference sanity')
 end do
 call record(unit,'slab:')
 do r=1,2
  do s=1,2
   call record(unit,'slab',x)
   call approx(x(:3),[real(8+28*r,dp),real(2000*r,dp),holding_times(s)],0._dp,file//' slab design')
   ! Observe the finite-cutoff tail separately from convergence to the physical limit.
   call approx(x(4:4),[steady],2e-14_dp,file//' slab steady half-space reference')
   call approx(x(5:5),[.12142_dp],5e-7_dp,file//' slab steady reference')
   call approx(x(6:6),[merge(holding_times(s)*steady,deficit,s==1)],2e-14_dp,file//' slab half-space deficit')
   ! Image truncation at 2000/4000 causes up to 3.28e-9 steady and 3.28e-8 at t=10.
   call approx(x(5:5),slab_ref(1:1,s),4e-9_dp,file//' slab quantitative reference')
   call approx(x(7:7),slab_ref(2:2,s), &
     merge(4e-12_dp,4e-8_dp,s==1),file//' slab quantitative reference')
   call require(x(7)>0.and.x(7)<x(6),file//' slab deficit domain')
   call approx(x(8:8),[x(7)/x(6)-1],2e-13_dp,file//' slab relative shift')
   call approx(x(5:5),[merge(.12142005867377248_dp,.12142005621790412_dp,r==1)], &
       3e-13_dp,file//' slab cutoff steady value')
   if(r==2) call approx([prev_slab(s)-x(7)],[holding_times(s)*2.45586836e-9_dp], &
       4e-13_dp*holding_times(s),file//' slab cutoff difference')
   if(r==1) prev_slab(s)=x(7)
   call approx(x(7:7),[prev_slab(s)],3e-8_dp,file//' slab image convergence')
  end do
 end do

 call record(unit,'5.4.5 Physical and steady PCB null witness,')
 call record(unit,'witness_coefficients:')
 call record(unit,'witness_coefficients',x(:5))
 call require(x(1)>0.and.x(2)<0.and.abs(x(3))>1e-3_dp,file//' witness coefficients and determinant')
 call require(maxval(abs(x(4:5)))<=2e-14_dp,file//' physical and steady witness residuals')
 call record(unit,'power_ceiling:')
 do r=1,2
  do s=1,2
   call record(unit,'power_ceiling',x)
   call approx(x(:3),[pcb(r,1),real(2+8*s,dp),power_goals(r)],0._dp,file//' power ceiling design')
   call approx(x(4:5),pcb(r,3:4),2e-12_dp,file//' witness mean and sd')
   mu=x(4); sd=x(5); bias=x(6); max_b=x(7)
   call require(sd>0.and.max_b>0.and.bias>max_b,file//' witness bias exceeds tolerance')
   call require(x(8)>0.and.x(8)<power_goals(r),file//' additive power below target')
   call approx(x(8:8),[tail(z+bias/sd,mu/sd)],2e-12_dp,file//' power ceiling identity')
   call approx(x(3:3),[tail(z+max_b/sd,mu/sd)],2e-12_dp,file//' power tolerance identity')
   if(s==1) prev_power=x(4:8)
   call approx(x(4:8),prev_power,2e-12_dp,file//' witness convergence')
  end do
 end do
 call end_report(unit,file,'Experiment checks passed.')
end subroutine

subroutine check_independent(analytic,sic)
 real(dp),intent(in)::analytic(:),sic(:,:)
 real(dp),parameter::radii(3)=[.5_dp,1._dp,1.7_dp]
 real(dp),parameter::time_factors(3)=[.1175754293984625859_dp,.4408249645252600053_dp,1.156977441415895818_dp]
 real(dp),parameter::conditions(2)=[1.806427053204482e11_dp,7.701182605382241e14_dp]
 real(dp),parameter::ratios(4)=[.993329628674_dp,.977481834407_dp,1.011889466801_dp,1.031294129596_dp]
 integer,parameter::designs(2,3)=reshape([16,4,23,12,30,15],[2,3])
 character(*),parameter::file='checks.txt'
 integer::unit,stat,r,s
 real(dp)::x(5)
 character(64)::key
 open(newunit=unit,file=file,status='old',action='read',iostat=stat)
 call require(stat==0,file//' open')
 call record(unit,'Eq. (8) positive time integral in binary128')
 do r=1,3
  call record(unit,'R, time factor, abs differences at orders 22 and 28:',x(:4))
  call approx(x(:2),[radii(r),time_factors(r)],1e-15_dp,file//' time integration')
  call require(all(x(3:4)>=0).and.all(x(3:4)<5e-31_dp),file//' time integration residuals')
 end do
 call record(unit,'Reference calculations at (16,4,4)')
 call record(unit,'Direct quadrature, dense covariance and tensor product:',x(:2))
 call require(all(x(:2)>0),file//' positive covariance estimates')
 call approx(x(:1),x(2:2),1e-12_dp*x(2),file//' dense and tensor covariance agreement')
 call approx(x(2:2),[1.321876034e-5_dp],1e-14_dp,file//' direct quadrature covariance')
 do r=1,2
  call record(unit,'ell, product of axis condition numbers:',x(:2))
  call approx(x(:1),[r*.25_dp],0._dp,file//' covariance length')
  call approx(x(2:2)/conditions(r),[1._dp],1e-6_dp,file//' condition numbers')
 end do
 call record(unit,'eta=0.001, fitted coverage with original pure GLS interval:',x(:1))
 call approx(x(:1),[.76854_dp],1e-5_dp,file//' nugget coverage')
 call record(unit,'Q order 5 vs 8, maximum absolute weight difference:',x(:1))
 call require(x(1)>=0.and.x(1)<=2e-16_dp,file//' Q weight difference')
 call record(unit,'Section 4.5, integral K^2 and variance ratios:',x)
 call approx(x(:1),[.004511493942_dp],5e-12_dp,file//' squared kernel integral')
 call approx(x(2:5),[.887_dp,.922_dp,.946_dp,.963_dp],.0005_dp,file//' variance ratios')
 call record(unit,'GLS B_safe at F=8, Eq. (79):',x(:1))
 call approx(x(:1),[1.685_dp],.0005_dp,file//' GLS safe bound')
 do r=1,3
  do s=1,2
   write(key,'(a,2(1x,i0),1x,a)') 'Affine residuals (1,x,y):',designs(:,r),trim(joint_methods(s))
   call record(unit,trim(key),x(:3))
   call require(maxval(abs(x(:3)))<=2e-15_dp,file//' affine residuals')
  end do
 end do
 call record(unit,'SiC, reference deficit at 96 points per axis:',x(:1))
 call approx(x(:1),[.05186771200078_dp],1e-13_dp,file//' SiC reference deficit')
 do r=1,2
  call record(unit,'SiC, regions, bias, variance, MSE, within:',x)
  call approx(x(:1),[real(2*r-1,dp)],0._dp,file//' SiC region count')
  call approx(x(2:4),sic(r,:3),3e-15_dp,file//' SiC bias, variance and MSE')
  call approx(x(5:5),sic(2*r-1,4:4),3e-15_dp,file//' SiC within variance')
 end do
 call record(unit,'Independent MRG32k3a, Box-Muller normals,')
 call record(unit,'cells analytic_variance sample_variance sample_over_analytic')
 do r=1,4
  call record(unit,'',x(:4))
  call approx(x(:1),[real(32*4**(r-1),dp)],0._dp,file//' simulation design')
  call approx(x(2:2),analytic(r:r),1e-19_dp,file//' analytic simulation variance')
  call require(all(x(2:3)>0),file//' positive simulation variances')
  call approx(x(4:4),[x(3)/x(2)],2e-13_dp,file//' simulation variance ratio identity')
  call approx(x(4:4),ratios(r:r),5e-10_dp,file//' simulation ratio')
 end do
 call end_report(unit,file,'PASS. Independent time, spatial, SiC and simulation checks.')
end subroutine

subroutine check_gls_precision()
 integer,parameter::grids(4)=[8,16,32,64]
 real(dp),parameter::lengths(3)=[.05_dp,.25_dp,.50_dp]
 character(*),parameter::file='gls_precision.txt'
 integer::unit,stat,r,s
 real(dp)::x(5),biases(3,4),limits(3),distance(3,4)
 character(64)::label
 open(newunit=unit,file=file,status='old',action='read',iostat=stat)
 call require(stat==0,file//' open')
 call record(unit,'D.2 coefficient equivalence with binary128')
 call record(unit,'Relative Frobenius difference, nearest-rounded infinity-norm condition estimate, nearest-rounded relative solve diagnostic (internal bound before rounding)')
 do r=1,3
  call gls_coefficients(unit,'reference 16 x axis',.125_dp,lengths(r))
  call gls_coefficients(unit,'reference 4 y axis',.25_dp,lengths(r))
 end do
 do r=1,4
  write(label,'(a,i0)') 'refinement Nx=',grids(r)
  do s=1,2
   call gls_coefficients(unit,trim(label),2._dp/grids(r),.25_dp/s)
  end do
 end do
 call record(unit,'Bias estimates for Ny=Nx/2, m=4')
 call record(unit,'Nx x^2 Gaussian x^2 y^2 Eq. (B.16)')
 do r=1,4
  call record(unit,'',x)
  call approx(x(:1),[real(grids(r),dp)],0._dp,file//' bias grid')
  biases(:,r)=x(2:4)
  call require(x(2)>0.and.x(3)<0.and.all(x(4:5)>0),file//' signed finite-grid biases')
 end do
 call record(unit,'Analytic limits')
 call record(unit,'Eq. (82a), x^2',limits(1:1))
 call record(unit,'Eq. (85), Gaussian',limits(2:2))
 call record(unit,'Eq. (85), x^2 y^2',limits(3:3))
 call approx(limits(1:1),[.003733_dp],5e-7_dp,file//' quadratic limit')
 call approx(limits(2:2),[-.003214_dp],5e-7_dp,file//' Gaussian limit')
 call approx(limits(3:3),[.0006133_dp],5e-8_dp,file//' mixed-profile limit')
 distance=abs(biases-spread(limits,dim=2,ncopies=4))
 call require(all(distance(:,2:4)<distance(:,1:3)),file//' fixed-profile convergence')
 call record(unit,'Eq. (85), mixed term',x(:1))
 call approx(x(:1),[3.89e-5_dp],5e-8_dp,file//' mixed contribution')
 call record(unit,'Maximum 5-to-8-point shift per axis per quadrant:',x(:1))
 call require(x(1)>=0.and.x(1)<=1e-11_dp,file//' quadrature shift')
 call end_report(unit,file,'PASS. Coefficient equivalence, finite-grid values and fixed-profile limits.')
end subroutine

subroutine gls_coefficients(unit,label,width,length)
 integer,intent(in)::unit
 character(*),intent(in)::label
 real(dp),intent(in)::width,length
 character(256)::body
 real(dp)::h(1),x(4),cond,estimate
 character(14)::shown
 integer::sep
 call record(unit,label//' h=',remainder=body)
 sep=index(body,' ell= ')
 call require(sep>1,'gls_precision.txt ell field')
 call row_values(body(:sep-1),h,'gls_precision.txt h')
 call row_values(body(sep+6:),x,'gls_precision.txt coefficient values')
 call approx([h,x(1)],[width,length],0._dp,'gls_precision.txt coefficient design')
 call require(x(2)>=0.and.x(2)<1e-22_dp,'gls_precision.txt relative coefficient difference')
 ! The bounded inverse correction is smaller than the ES14.4 reporting unit
 ! in these 14 cases. Compare the independently reconstructed displayed value.
 call axis_diagnostics(width,length,cond,estimate)
 write(shown,'(es14.4)')cond
 read(shown,*)cond
 call approx(x(3:3),[cond],0._dp,'gls_precision.txt condition reference')
 call require(x(4)>=0.and.x(4)<1e-21_dp,'gls_precision.txt relative solve error')
 call require(abs(x(4)/estimate-1)<0.05_dp, &
  'gls_precision.txt relative solve diagnostic')
end subroutine

subroutine exact_line(file,expected)
 character(*),intent(in)::file,expected
 character(8192)::l
 integer::unit,s,count
 count=0
 open(newunit=unit,file=file,status='old',iostat=s)
 call require(s==0,file//' open')
 do
  read(unit,'(a)',iostat=s) l
  if(s/=0) exit
  if(trim(l)==expected) count=count+1
 end do
 close(unit)
 call require(count==1,file//' endpoint: '//expected)
end subroutine

! The independent comparison below decodes the marker centres from our SVG
! dialect. Axes, fitting lines and typography are also covered by the manifest.
subroutine check_markers(fig,file)
 integer,intent(in)::fig
 character(*),intent(in)::file
 real(dp),parameter::xmin(3)=[-3.62_dp,3.38_dp,-2.87_dp],xmax(3)=[-1.25_dp,7.75_dp,-.5_dp]
 real(dp),parameter::ymin(3)=[-17.35_dp,-20.35_dp,-19.35_dp],ymax(3)=[-9.35_dp,-15.35_dp,-8.35_dp]
 integer,parameter::counts(4)=[15,5,15,16]
 real(dp)::data(100,20),mix(100,20),xy(2),target(2),xvalue,yvalue
 integer::nr,unit,stat,idx,series,row,kind,expected,lo,hi,axis
 character(512)::tag
 select case(fig)
 case(1)
  call csv('figure1.csv',5,data,nr)
 case(2)
  call csv('figure2.csv',4,data,nr)
 case(3)
  call csv('figure3.csv',4,data,nr)
 case(4)
  call csv('figure4a.csv',5,data,nr)
  call csv('figure4b.csv',3,mix,nr)
 end select
 open(newunit=unit,file=file,status='old',action='read')
 idx=0
 do
  read(unit,'(a)',iostat=stat) tag
  if(stat/=0) exit
  if(index(tag,'<circle cx=')==1) then
   kind=0
  else if(index(tag,'<rect x=')==1) then
   kind=1
  else if(index(tag,'<polygon points=')==1) then
   kind=2
  else
   cycle
  end if
  idx=idx+1
  call require(idx<=counts(fig),file//' extra marker')
  lo=1
  do axis=1,2
   lo=lo+index(tag(lo:),'"')
   hi=lo+index(tag(lo:),'"')-2
   call require(hi>=lo,file//' marker attribute')
   if(kind==2) then
    read(tag(lo:hi),*,iostat=stat) xy
    call require(stat==0,file//' triangle')
    xy(2)=xy(2)+6
    exit
   end if
   read(tag(lo:hi),*,iostat=stat) xy(axis)
   call require(stat==0,file//' marker attribute value')
   lo=hi+2
  end do
  if(kind==1) xy=xy+4.5_dp
  if(fig<=3) then
   series=(idx-1)/5
   expected=merge(0,series,fig==2)
   call require(kind==expected,file//' marker type')
   row=mod(idx-1,5)
   if(row==0) cycle ! Legend before each set of four observations
   select case(fig)
   case(1)
    row=row+4*series
    xvalue=data(row,2)
    yvalue=abs(data(row,3))
   case(2)
    xvalue=data(row,1)
    yvalue=data(row,4)
   case(3)
    if(series==2) row=row+4
    xvalue=data(row,2)
    yvalue=data(row,min(series+3,4))
   end select
   call require(xvalue>0.and.yvalue>0,file//' logarithm argument')
   target=[88+665*(log(xvalue)-xmin(fig))/(xmax(fig)-xmin(fig)), &
           438-360*(log(yvalue)-ymin(fig))/(ymax(fig)-ymin(fig))]
  else if(idx<=10) then
   series=(idx-1)/5
   call require(kind==series,file//' panel a marker type')
   row=mod(idx,5)
   if(row==0) cycle ! Legend after each series
   target=[98+650*(row-.85_dp)/3.3_dp,285-203*data(row,5-series)/1.06_dp]
  else
   row=idx-10
   call require(kind==0,file//' panel b marker type')
   target=[98+650*(row-.6_dp)/5.8_dp,660-230*(mix(row,2)-.88_dp)/.76_dp]
  end if
  ! SVG units. Allows for five-place output and single-precision axis literals.
  call approx(xy,target,.0002_dp,file//' marker coordinates')
 end do
 close(unit)
 call require(idx==counts(fig),file//' missing marker')
end subroutine

subroutine svg_count(file,tag,minimum)
 character(*),intent(in)::file,tag
 integer,intent(in)::minimum
 character(8192)::l
 integer::unit,s,count,p,q
 count=0
 open(newunit=unit,file=file,status='old',iostat=s)
 call require(s==0,file//' open')
 do
  read(unit,'(a)',iostat=s) l
  if(s/=0) exit
  p=1
  do
   q=index(l(p:),tag)
   if(q==0) exit
   count=count+1
   p=p+q-1+len(tag)
   if(p>len_trim(l)) exit
  end do
 end do
 close(unit)
 call require(count>=minimum,file//' missing plotted structures: '//tag)
end subroutine

subroutine contains_text(file,needle)
 character(*),intent(in)::file,needle
 integer::unit,s
 logical::found
 character(8192)::l
 found=.false.; open(newunit=unit,file=file,status='old',iostat=s); call require(s==0,file)
 do
  read(unit,'(a)',iostat=s) l; if(s/=0) exit
  if(index(l,needle)>0) found=.true.
 end do
 close(unit); call require(found,file//' missing '//needle)
end subroutine
subroutine scan(file)
 character(*),intent(in)::file
 character(8192)::l,t
 integer::unit,s,p,q,k,code
 real(dp)::val
 open(newunit=unit,file=file,status='old',iostat=s); call require(s==0,file)
 do
  read(unit,'(a)',iostat=s) l; if(s/=0) exit
  do k=1,len_trim(l)
   if(index(',"',l(k:k))>0) l(k:k)=' '
  end do
  p=1
  do while(p<=len_trim(l))
   if(l(p:p)==' ') then
    p=p+1; cycle
   end if
   q=p
   do while(q<=len_trim(l))
    if(l(q:q)==' ') exit
    q=q+1
   end do
   t=l(p:q-1); val=0._dp
   read(t,*,iostat=code) val
   if(code==0) call require(ieee_is_finite(val),file//' nonfinite')
   p=q+1
  end do
 end do
 close(unit)
end subroutine
subroutine numeric(file,cols,out,count)
 character(*),intent(in)::file
 integer,intent(in)::cols
 real(dp),intent(out)::out(:,:)
 integer,intent(out)::count
 integer::unit,s,jj,kk,fields
 character(8192)::l
 character(128)::token
 real(dp)::temp(20),v0
 logical::good
 count=0; open(newunit=unit,file=file,status='old',iostat=s); call require(s==0,file)
 do
  read(unit,'(a)',iostat=s) l; if(s/=0) exit
  fields=0; jj=1; good=.true.
  do while(jj<=len_trim(l))
   if(l(jj:jj)==' ') then
    jj=jj+1; cycle
   end if
   kk=jj
   do while(kk<=len_trim(l))
    if(l(kk:kk)==' ') exit
    kk=kk+1
   end do
   token=l(jj:kk-1); read(token,*,iostat=s) v0
   if(s/=0) then
    good=.false.; exit
   end if
   fields=fields+1; if(fields<=20) temp(fields)=v0
   jj=kk+1
  end do
  if(good.and.fields==cols) then
   count=count+1; call require(count<=size(out,1),file//' too many rows')
   out(count,1:cols)=temp(1:cols)
  end if
 end do
 close(unit)
end subroutine
subroutine certificate15()
 character(8192)::l
 integer::unit,s,i,p
 real(dp)::x,expected(8)
 expected=[3.19479992656535e-2_dp,4.51277807837769e-7_dp,4.51496345572557e-7_dp, &
  2.28093294947303e-4_dp,4.81064443593344e-6_dp,5.72755492913254e-3_dp, &
  1.97244242990706e-4_dp,1.93968683422674e-6_dp]
 open(newunit=unit,file='15.txt',status='old',iostat=s); call require(s==0,'15 open')
 do i=1,12
  read(unit,'(a)',iostat=s) l; call require(s==0,'15 lines')
  if(i<4) cycle
  p=len_trim(l)
  do while(p>0)
   if(l(p:p)==' ') exit
   p=p-1
  end do
  read(l(p+1:),*,iostat=s) x; call require(s==0,'15 number')
  call require(ieee_is_finite(x),'15 finite')
  if(i<=11) then
   call require(abs(x-expected(i-3))<=1e-16_dp+abs(expected(i-3))*2e-10_dp,'15 reference')
  else
   call require(abs(x-2.02031628993526_dp)<=4.1e-10_dp,'15 lower bound')
  end if
 end do
 close(unit)
end subroutine
subroutine ols06(out)
 real(dp),intent(out)::out(:,:)
 integer::unit,s,k
 real(dp)::x,y,z0
 character(8192)::l
 k=0; open(newunit=unit,file='06.txt',status='old',iostat=s); call require(s==0,'06 open')
 do
  read(unit,'(a)',iostat=s) l; if(s/=0) exit
  l=adjustl(l); if(index(l,'OLS:')/=1) cycle
  read(l(5:),*,iostat=s) x,y,z0; if(s/=0) cycle
  k=k+1
  if(k==2) out(1,1:2)=[x,z0]
 end do
 close(unit); call require(k>=2,'06 OLS rows')
end subroutine
subroutine model11(out)
 real(dp),intent(out)::out(:,:)
 character(8192)::l
 character(32)::name
 character(16), parameter :: models(3)=[character(16)::'iid','AR(1)','contaminated']
 integer::unit,s,k,p
 call exact_line('11.txt'," Scan order (i,j,k,k'), k' varies fastest")
 call exact_line('11.txt',' Model                 Analytic mean           Analytic SD               MC mean                 MC SD')
 k=0; open(newunit=unit,file='11.txt',status='old',iostat=s); call require(s==0,'11 open')
 do
  read(unit,'(a)',iostat=s) l; if(s/=0) exit
  name=''; read(l,*,iostat=s) name; if(s/=0) cycle
  if(index(l,'rho:')>0) cycle
  if(trim(name)=='iid'.or.trim(name)=='AR(1)'.or.trim(name)=='contaminated') then
   k=k+1; call require(k<=3,'11 extra rows')
   l=adjustl(l); p=index(l,' ')
   call require(l(:p-1)==models(k),'11 noise model label')
   call row_values(l(p:),out(k,1:4),'11 noise moments')
  end if
 end do
 close(unit); call require(k==3,'11 rows')
end subroutine
subroutine power13(out)
 real(dp),intent(out)::out(:,:)
 character(8192)::l
 integer::unit,s,k,p
 k=0; open(newunit=unit,file='13.txt',status='old',iostat=s); call require(s==0,'13 open')
 do
  read(unit,'(a)',iostat=s) l; if(s/=0) exit
  p=index(l,'power displaced'); if(p==0) cycle
  p=index(l(p:),'=')+p; k=k+1; call require(k<=4,'13 extra rows')
  read(l(p:),*,iostat=s) out(k,1); call require(s==0,'13 value')
 end do
 close(unit); call require(k==4,'13 rows')
end subroutine
! Integrate the slab impulse response independently of the steady image sum.
! n=120 Gauss-Legendre nodes in each spatial axis and each time segment;
! integrate time via u=1/sqrt(time), switching to axial eigenmodes for time >= 0.1.
subroutine slab_impulse(t,result)
 integer,parameter::n=120
 real(dp),intent(in)::t
 real(dp),intent(out)::result(2)
 real(dp),parameter::pi=acos(-1._dp),lx=1._dp,ly=.5_dp
 real(dp)::x(n),w(n),gx(n),gy(n),edges(6),z,p,pm,pp,d,change,u,h,time,lat,ax,weight
 integer::i,j,k,segment
 do i=1,(n+1)/2
  z=cos(pi*(i-.25_dp)/(n+.5_dp))
  do
   pm=0; p=1
   do k=1,n
    pp=((2*k-1)*z*p-(k-1)*pm)/k; pm=p; p=pp
   end do
   d=n*(z*p-pm)/(z*z-1); change=p/d; z=z-change
   if(abs(change)<=2*epsilon(z)) exit
  end do
  x(i)=-z; x(n+1-i)=z
  w(i)=2/((1-z*z)*d*d); w(n+1-i)=w(i)
 end do
 gx=w*exp(-(lx*x/.5_dp)**2)*lx; gy=w*exp(-(ly*x/.5_dp)**2)*ly
 edges=[0._dp,min(sqrt(10._dp),1/sqrt(t)),max(sqrt(10._dp),1/sqrt(t)),40._dp,200._dp,350._dp]
 result=0
 do segment=1,5
  h=(edges(segment+1)-edges(segment))/2
  do k=1,n
   u=(edges(segment)+edges(segment+1))/2+h*x(k); time=1/u**2
   lat=sum(gx*exp(-((lx*x-.5_dp)*u/2)**2))*sum(gy*exp(-(ly*x*u/2)**2))*u*u/(4*pi)
   ax=0
   if(time>=.1_dp) then
    do j=1,39,2
     ax=ax+(-1)**((j-1)/2)*j*exp(-(j*pi)**2*time)
    end do
    ax=2*pi*ax
   else
    ax=.5_dp*exp(-(.5_dp*u/2)**2)
    do j=-5,5
     if(j==0) cycle
     d=.5_dp+2*j; ax=ax+d*exp(-(d*u/2)**2)
    end do
    ax=ax*u**3/(2*sqrt(pi))
   end if
   weight=h*w(k)*lat*ax*(2/u**3)
   result=result+[weight,weight*min(t,time)]
  end do
 end do
end subroutine
subroutine table3_raw_labels()
 integer::unit,stat,idx
 character(8192)::l
 open(newunit=unit,file='09.txt',status='old',iostat=stat); call require(stat==0,'table3 raw file')
 do idx=1,3
  read(unit,'(a)',iostat=stat) l; call require(stat==0,'table3 raw lines')
 end do
 call require(trim(adjustl(l))=='Method                Bias       True variance   Interval variance'// &
   '           MSE x 1e5   Physical coverage','table3 raw header')
 do idx=1,7
  read(unit,'(a)',iostat=stat) l; call require(stat==0,'table3 raw lines')
  call require(l(:27)==table3_names(idx),'table3 method label')
 end do
 close(unit)
end subroutine
subroutine figure3_labels(data)
 real(dp),intent(in)::data(:,:)
 real(dp)::xx(4),yy(4),slope
 integer::idx,col,start,unit,stat,count
 character(100)::label,summary(3),legend(3)
 character(8192)::l,expected
 call require(all(ieee_is_finite(data(1:8,2:4))).and.all(data(1:8,2:4)>0._dp), &
   'figure3 positive finite log inputs')
 do idx=1,3
  start=1; col=idx+2
  if(idx==3) then
   start=5; col=4
  endif
  xx=log(data(start:start+3,2)); yy=log(data(start:start+3,col))
  slope=sum((xx-sum(xx)/4)*(yy-sum(yy)/4))/sum((xx-sum(xx)/4)**2)
  if(idx==1) then
   label='Independent'; legend(idx)='Independent errors'
  else
   write(label,'("ell = ",f4.2)') data(start,1)
   write(legend(idx),'("Correlated, &#8467; = ",f4.2)') data(start,1)
  endif
  write(summary(idx),'("Figure 3, ",a,", log-log least-squares slope ",f14.10)') trim(label),slope
 enddo
 open(newunit=unit,file='07.txt',status='old',iostat=stat); call require(stat==0,'figure3 raw file')
 do idx=1,3
  read(unit,'(a)',iostat=stat) l; call require(stat==0,'figure3 raw lines')
 end do
 call require(trim(adjustl(l))=='l h uncorrelated correlated','figure3 raw header')
 close(unit)
 open(newunit=unit,file='figure3.svg',status='old',iostat=stat); call require(stat==0,'figure3.svg')
 count=0
 do
  read(unit,'(a)',iostat=stat) l; if(stat/=0) exit
  if(index(l,'<text x=')/=1.or.index(l,'y="38.00000"')==0) cycle
  count=count+1; call require(count<=3,'figure3 legend count')
  select case(count)
  case(1); expected='<text x="137.00000"'
  case(2); expected='<text x="368.00000"'
  case(3); expected='<text x="599.00000"'
  end select
  expected=trim(expected)//' y="38.00000" font-family="Arial,sans-serif" font-size="19.00000" text-anchor="start">'// &
    trim(legend(count))//'</text>'
  call require(trim(l)==trim(expected),'figure3 legend order')
 end do
 close(unit); call require(count==3,'figure3 legend count')
 open(newunit=unit,file='figures.txt',status='old',iostat=stat); call require(stat==0,'figures.txt')
 count=0
 do
  read(unit,'(a)',iostat=stat) l; if(stat/=0) exit
  if(index(l,'Figure 3,')/=1) cycle
  count=count+1; call require(count<=3,'figure3 summary count')
  call require(trim(l)==trim(summary(count)),'figure3 summary order')
 enddo
 close(unit); call require(count==3,'figure3 summary count')
end subroutine
subroutine suffix(file,start,count,out)
 character(*),intent(in)::file
 integer,intent(in)::start,count
 real(dp),intent(out)::out(:,:)
 integer::unit,s,idx,ends(5),begins(5),pos,jj,kk
 character(8192)::l
 open(newunit=unit,file=file,status='old',iostat=s); call require(s==0,file)
 do idx=1,start+count-1
  read(unit,'(a)',iostat=s) l; call require(s==0,file//' lines')
  if(idx<start) cycle
  pos=len_trim(l)
  do jj=5,1,-1
   do while(pos>0)
    if(l(pos:pos)/=' ') exit
    pos=pos-1
   end do
   ends(jj)=pos
   do while(pos>0)
    if(l(pos:pos)==' ') exit
    pos=pos-1
   end do
   begins(jj)=pos+1
  end do
  do jj=1,5
   call require(begins(jj)<=ends(jj),file//' suffix')
   read(l(begins(jj):ends(jj)),*,iostat=s) out(idx-start+1,jj)
   call require(s==0,file//' suffix number')
  end do
 end do
 close(unit)
end subroutine
subroutine csv(file,cols,out,count,named,labels)
 character(*),intent(in)::file
 integer,intent(in)::cols
 real(dp),intent(out)::out(:,:)
 integer,intent(out)::count
 logical,intent(in),optional::named
 character(*),intent(in),optional::labels(:)
 integer::unit,s,p,commas,jj,fields,first,last
 character(8192)::l
 logical::quoted,hasname
 hasname=.false.; if(present(named)) hasname=named
 if(present(labels)) hasname=.true.
 open(newunit=unit,file=file,status='old',iostat=s); call require(s==0,file)
 read(unit,'(a)',iostat=s) l; call require(s==0,file//' header')
 select case(file)
 case('table2.csv')
  call require(trim(l)=='scenario,fitted_coverage,physical_coverage,relative_width,true_variance,interval_variance',file//' header')
 case('table4.csv')
  call require(trim(l)=='length_ratio,true_variance,reported_variance,variance_ratio,oracle_factor,coverage,adjusted_coverage',file//' header')
 case('table3.csv')
  call require(trim(l)=='method,signed_bias,true_variance,interval_variance,mse_times_1e5,physical_coverage',file//' header')
 case('figure3.csv')
  call require(trim(l)=='length,h,independent,correlated',file//' header')
 end select
 count=0
 do
  read(unit,'(a)',iostat=s) l; if(s/=0) exit
  if(len_trim(l)==0) cycle
  quoted=.false.; commas=0; p=1
  do jj=1,len_trim(l)
   if(l(jj:jj)=='"') quoted=.not.quoted
   if(l(jj:jj)==','.and..not.quoted) then
    commas=commas+1
    if(hasname.and.commas==1) p=jj+1
   end if
  end do
  fields=cols; if(hasname) fields=fields+1
  call require(.not.quoted.and.commas==fields-1,file//' columns')
  count=count+1; call require(count<=size(out,1),file//' too many rows')
  if(present(labels)) then
   call require(count<=size(labels),file//' label count')
   call require(adjustl(l(:p-2))==labels(count),file//' method label')
  end if
  first=p
  do jj=1,cols
   last=len_trim(l)
   if(jj<cols) last=first+index(l(first:),',')-2
   call row_values(l(first:last),out(count,jj:jj),file//' CSV field')
   first=last+2
  end do
 end do
 close(unit)
end subroutine
end program
