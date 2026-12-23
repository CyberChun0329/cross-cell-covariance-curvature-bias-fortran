subroutine check_plot_labels()
 call check_ordinate_ticks()
 call check_fig1_fit_endpoints()
 call check_figure4_ticks()
 call check_key_and_ratio_axis()
end subroutine

subroutine check_ordinate_ticks()
 real(dp)::v,y,ymin,span
 integer::f,i,n,first,step
 character(16)::file,label,context
 do f=1,3
  select case(f)
  case(1)
   first=-17; step=1; n=8; ymin=-17.35_dp; span=8._dp
  case(2)
   first=-20; step=1; n=5; ymin=-20.35_dp; span=5._dp
  case(3)
   first=-19; step=2; n=6; ymin=-19.35_dp; span=11._dp
  end select
  write(file,'("figure",i0,".svg")') f
  write(context,'("figure",i0," y tick")') f
  do i=1,n
   v=real(first+(i-1)*step,dp)
   y=438._dp-360._dp*(v-ymin)/span
   write(label,'(i0)') int(v)
   call plot_line(trim(file),[83._dp,y,88._dp,y],.false.,trim(context)//' line')
   call plot_text(trim(file),[78._dp,y+6._dp],trim(label),trim(context)//' label','end')
  end do
 end do
end subroutine

subroutine check_key_and_ratio_axis()
 real(dp)::ordinate
 character(4)::label
 integer::i
 call plot_line('figure2.svg',[99._dp,32._dp,128._dp,32._dp],.false.,'figure2 analytical legend line')
 call plot_text('figure2.svg',[137._dp,38._dp],'Analytical fit to Eq. (45)', &
  'figure2 analytical legend','start')
 call plot_marker('figure2.svg',459._dp,32._dp,0,'figure2 Monte Carlo legend marker')
 call plot_text('figure2.svg',[483._dp,38._dp],'Monte Carlo (Park&#8211;Miller)', &
  'figure2 Monte Carlo legend','start')
 call plot_text('figure4.svg',[39._dp,545._dp],'GLS / OLS MSE','figure4b MSE axis', &
  'middle','rotate(-90 39.00000 545.00000)')
 ! Use the same physical axis range to locate the unit and nonunit ticks.
 do i=0,3
  ordinate=660-230*((1._dp+i/5._dp)-.88_dp)/.76_dp
  write(label,'(f4.2)')1._dp+i/5._dp
  call plot_line('figure4.svg',[93._dp,ordinate,98._dp,ordinate],.false.,'figure4b y tick line')
  if(i==0)then
   call plot_text('figure4.svg',[88._dp,ordinate+6],label,'figure4b unit tick','end')
  else
   call plot_text('figure4.svg',[88._dp,ordinate+6],label,'figure4b y tick','end')
  endif
 end do
end subroutine

subroutine check_fig1_fit_endpoints()
 real(dp), parameter :: svg_tolerance=5.1e-6_dp
 real(dp) :: data(100,20),x(4),y(4),xend(2),yend(2),expected(4),actual(4),slope,intercept
 integer :: n,unit,stat,count,series,i
 character(2048) :: row
 call csv('figure1.csv',5,data,n)
 call require(n==12,'figure1 fit input rows')
 call require(all(data(1:n,2)>0).and.all(abs(data(1:n,3))>0),'figure1 fit log inputs')
 open(newunit=unit,file='figure1.svg',status='old',action='read',iostat=stat)
 call require(stat==0,'figure1 fit SVG open')
 count=0
 do
  read(unit,'(a)',iostat=stat) row
  if(stat==iostat_end) exit
  call require(stat==0,'figure1 fit SVG read')
  if(index(row,'<line ')/=1) cycle
  count=count+1
  ! Two axes and thirteen ticks precede the three alternating fit and legend lines.
  if(count<16.or.count>20.or.mod(count,2)/=0) cycle
  series=(count-16)/2
  call require(index(row,' stroke="black" stroke-width="2"')>0,'figure1 fitted line style')
  if(series==0) then
   call require(index(row,' stroke-dasharray=')==0,'figure1 fitted line solid')
  else
   call require(index(row,' stroke-dasharray="8 5"')>0,'figure1 fitted line dash')
  end if
  i=4*series+1
  x=log(data(i:i+3,2))
  y=log(abs(data(i:i+3,3)))
  slope=(4*sum(x*y)-sum(x)*sum(y))/(4*sum(x*x)-sum(x)**2)
  intercept=(sum(y)-slope*sum(x))/4
  xend=[minval(x)-.04_dp,maxval(x)+.04_dp]
  yend=slope*xend+intercept
  expected(1:3:2)=88+665*(xend+3.62_dp)/2.37_dp
  expected(2:4:2)=438-45*(yend+17.35_dp)
  call fc_attr(row,'x1',actual(1),'figure1 SVG fit')
  call fc_attr(row,'y1',actual(2),'figure1 SVG fit')
  call fc_attr(row,'x2',actual(3),'figure1 SVG fit')
  call fc_attr(row,'y2',actual(4),'figure1 SVG fit')
  call approx(actual,expected,svg_tolerance,'figure1 fitted line endpoints')
 end do
 close(unit)
 call require(count==21,'figure1 fit line count')
end subroutine

subroutine check_figure4_ticks()
 real(dp) :: grid(100,20),xa(4),xb(6)
 integer :: n,i
 character(32)::label_a(4),label_b(6)
 call csv('figure4a.csv',5,grid,n)
 call require(n==4,'figure4a tick input rows')
 call approx(grid(1:4,1),[8._dp,16._dp,32._dp,64._dp],0._dp,'figure4a x cell counts')
 do i=1,n
  write(label_a(i),'(i0)') nint(grid(i,1))
  xa(i)=98+650*(i-.85_dp)/3.3_dp
 end do
 call check_category_ticks('panel-a-x-ticks','figure4a',label_a,xa,285._dp)
 call csv('figure4b.csv',3,grid,n)
 call require(n==6,'figure4b tick input rows')
 do i=1,n
  write(label_b(i),'(f7.3)') grid(i,1)
  xb(i)=98+650*(i-.6_dp)/5.8_dp
 end do
 call check_category_ticks('panel-b-x-ticks','figure4b',label_b,xb,660._dp)
end subroutine

subroutine check_category_ticks(group,context,labels,x,bottom)
 character(*),intent(in)::group,context,labels(:)
 real(dp),intent(in)::x(:),bottom
 real(dp),parameter::svg_tolerance=5.1e-6_dp
 real(dp)::line_xy(4),text_xy(2)
 character(2048)::row
 integer::unit,stat,i,p,q,groups
 open(newunit=unit,file='figure4.svg',status='old',action='read',iostat=stat)
 call require(stat==0,context//' tick SVG open')
 groups=0
 do
  read(unit,'(a)',iostat=stat) row
  if(stat==iostat_end) exit
  call require(stat==0,context//' tick SVG read')
  if(row/='<g id="'//group//'">') cycle
  groups=groups+1
  call require(groups==1,context//' duplicate x-axis tick group')
  do i=1,size(labels)
   read(unit,'(a)',iostat=stat) row
   call require(stat==0.and.index(row,'<line ')==1,context//' x-axis tick line')
   call fc_attr(row,'x1',line_xy(1),context//' x-axis tick')
   call fc_attr(row,'y1',line_xy(2),context//' x-axis tick')
   call fc_attr(row,'x2',line_xy(3),context//' x-axis tick')
   call fc_attr(row,'y2',line_xy(4),context//' x-axis tick')
   call approx(line_xy,[x(i),bottom,x(i),bottom+5],svg_tolerance,context//' x-axis tick line position')
   read(unit,'(a)',iostat=stat) row
   call require(stat==0.and.index(row,'<text ')==1,context//' x-axis tick text')
   call fc_attr(row,'x',text_xy(1),context//' x-axis tick label')
   call fc_attr(row,'y',text_xy(2),context//' x-axis tick label')
   call approx(text_xy,[x(i),bottom+27],svg_tolerance,context//' x-axis tick label position')
   call require(index(row,' text-anchor="middle"')>0,context//' x-axis tick label anchor')
   p=index(row,'>'); q=index(row,'</text>')
   call require(p>0.and.q>p+1,context//' x-axis tick label element')
   call require(row(p+1:q-1)==trim(adjustl(labels(i))),context//' x-axis tick label')
  end do
  read(unit,'(a)',iostat=stat) row
  call require(stat==0.and.row=='</g>',context//' extra x-axis tick')
 end do
 close(unit)
 call require(groups==1,context//' missing x-axis tick group')
end subroutine

subroutine check_plot_annotations()
 real(dp):: a(100,20), b(100,20), x(4), y(4), baseline, yy
 integer:: n,i,j
 character(80):: label
 call csv('figure1.csv',5,a,n)
 call require(n==12,'figure1 legend input')
 do i=1,3
  write(label,'("&#969; = ",f4.2)') a(4*i-3,1)
  call plot_text('figure1.svg', [137._dp+231*(i-1),38._dp],trim(label),'figure1 legend')
  call plot_line('figure1.svg',[99._dp+231*(i-1),32._dp,128._dp+231*(i-1),32._dp], &
   i>1,'figure1 legend line')
  call plot_marker('figure1.svg',113._dp+231*(i-1),32._dp,i-1,'figure1 legend marker')
 end do
 call csv('figure4a.csv',5,a,n)
 call require(n==4,'figure4a legend input')
 do i=1,2
  x=[(98+650*(j-.85_dp)/3.3_dp,j=1,4)]
  y=285-203*a(1:4,6-i)/1.06_dp
  do j=1,3
   call plot_line('figure4.svg',[x(j),y(j),x(j+1),y(j+1)],i==2,'figure4a series line')
  end do
  call plot_line('figure4.svg',[215._dp+225*(i-1),55._dp,248._dp+225*(i-1),55._dp], &
   i==2,'figure4a legend line')
  call plot_marker('figure4.svg',231._dp+225*(i-1),55._dp,i-1,'figure4a legend marker')
  if(i==1) label='Cross-cell share'
  if(i==2) label='Relative variance'
  call plot_text('figure4.svg',[258._dp+225*(i-1),61._dp],trim(label),'figure4a legend')
 end do
 call csv('figure4b.csv',3,b,n)
 call require(n==6,'figure4b label input')
 baseline=660-230*(1._dp-.88_dp)/.76_dp
 call plot_line('figure4.svg',[98._dp,baseline,748._dp,baseline],.true.,'figure4b unit baseline')
 do i=1,6
  yy=660-230*(b(i,2)-.88_dp)/.76_dp
  if(b(i,2)>1) then
   yy=yy-15
  else
   yy=yy+25
  end if
  write(label,'(f6.3)') b(i,2)
  call plot_text('figure4.svg',[98+650*(i-.6_dp)/5.8_dp,yy],trim(adjustl(label)),'figure4b MSE label')
 end do
end subroutine

subroutine plot_text(file,xy,label,context,anchor,transform)
 character(*),intent(in)::file,label,context
 character(*),intent(in),optional::anchor,transform
 real(dp),intent(in)::xy(2)
 real(dp)::v(2)
 character(2048)::row
 integer::u,s,c,p,q
 c=0
 open(newunit=u,file=file,status='old',iostat=s); call require(s==0,context//' open')
 do
  read(u,'(a)',iostat=s) row
  if(s==iostat_end) exit
  call require(s==0,context//' read')
  if(index(row,'<text ')/=1) cycle
  call fc_attr(row,'x',v(1),context); call fc_attr(row,'y',v(2),context)
  if(maxval(abs(v-xy))>0.0002_dp) cycle
  p=index(row,'>'); q=index(row,'</text>')
  call require(p>0.and.q>p,context//' element')
  call require(row(p+1:q-1)==label,context//' value')
  if(present(anchor)) call require(index(row,' text-anchor="'//anchor//'"')>0,context//' anchor')
  if(present(transform)) call require(index(row,' transform="'//transform//'"')>0,context//' transform')
  c=c+1
 end do
 close(u)
 call require(c==1,context//' count')
end subroutine

subroutine plot_line(file,xy,dashed,context)
 character(*),intent(in)::file,context
 real(dp),intent(in)::xy(4)
 logical,intent(in)::dashed
 real(dp)::v(4)
 character(2048)::row
 integer::u,s,c
 c=0
 open(newunit=u,file=file,status='old',iostat=s); call require(s==0,context//' open')
 do
  read(u,'(a)',iostat=s) row
  if(s==iostat_end) exit
  call require(s==0,context//' read')
  if(index(row,'<line ')/=1) cycle
  call fc_attr(row,'x1',v(1),context); call fc_attr(row,'y1',v(2),context)
  call fc_attr(row,'x2',v(3),context); call fc_attr(row,'y2',v(4),context)
  if(maxval(abs(v-xy))>0.0002_dp) cycle
  call require(index(row,' stroke="black"')>0.and.index(row,' stroke-width="2"')>0,context//' style')
  if(dashed) then
   call require(index(row,' stroke-dasharray="8 5"')>0,context//' dash')
  else
   call require(index(row,' stroke-dasharray=')==0,context//' solid')
  end if
  c=c+1
 end do
 close(u)
 call require(c==1,context//' count')
end subroutine

subroutine plot_marker(file,x,y,kind,context)
 character(*),intent(in)::file,context
 real(dp),intent(in)::x,y
 integer,intent(in)::kind
 real(dp)::v(2)
 character(2048)::row
 integer::u,s,c
 c=0
 open(newunit=u,file=file,status='old',iostat=s); call require(s==0,context//' open')
 do
  read(u,'(a)',iostat=s) row
  if(s==iostat_end) exit
  call require(s==0,context//' read')
  if(kind==0.and.index(row,'<circle ')==1) then
   call fc_attr(row,'cx',v(1),context); call fc_attr(row,'cy',v(2),context)
  else if(kind==1.and.index(row,'<rect ')==1) then
   call fc_attr(row,'x',v(1),context); call fc_attr(row,'y',v(2),context); v=v+4.5_dp
  else if(kind==2.and.index(row,'<polygon points="')==1) then
   read(row(18:),*,iostat=s) v
   call require(s==0,context//' polygon'); v(2)=v(2)+6
  else
   cycle
  end if
  if(maxval(abs(v-[x,y]))>0.0002_dp) cycle
  if(kind==0) then
   call require(index(row,' r="4.7" fill="black"')>0,context//' style')
  else
   call require(index(row,' stroke="black" stroke-width="2" fill="white"')>0,context//' style')
   if(kind==1) call require(index(row,' width="9" height="9"')>0,context//' size')
  end if
  c=c+1
 end do
 close(u)
 call require(c==1,context//' count')
end subroutine

subroutine check_figure_axes_and_stems()
 real(dp):: data(100,20),v,x,y,base
 integer::n,i
 character(16)::label
 call csv('figure1.csv',5,data,n)
 call require(n==12.and.all(data(1:4,2)>0), 'figure1 x-axis inputs')
 ! Tick coordinates use the same natural-log scale as the CSV marker positions.
 call require(log(minval(data(1:4,2))) < -3.4_dp.and. &
  log(maxval(data(1:4,2))) > -1.5_dp,'figure1 x-axis range')
 do i=0,4
  v=-3.5_dp+i*.5_dp
  x=88+665*(v+3.62_dp)/2.37_dp
  write(label,'(f5.2)')v
  call plot_line('figure1.svg',[x,438._dp,x,443._dp],.false.,'figure1 x tick')
  call plot_text('figure1.svg',[x,465._dp],trim(adjustl(label)),'figure1 x tick label','middle')
 end do
 call plot_text('figure1.svg',[420.5_dp,493._dp],'ln h','figure1 x axis','middle')
 call plot_text('figure2.svg',[420.5_dp,493._dp],'ln cell count','figure2 x axis','middle')
 call plot_text('figure2.svg',[29._dp,258._dp],'ln variance','figure2 y axis','middle', &
  'rotate(-90 29.00000 258.00000)')
 do i=0,4
  v=3.5_dp+i
  x=88+665*(v-3.38_dp)/4.37_dp
  write(label,'(f4.2)')v
  call plot_line('figure2.svg',[x,438._dp,x,443._dp],.false.,'figure2 x tick')
  call plot_text('figure2.svg',[x,465._dp],trim(adjustl(label)),'figure2 x tick label','middle')
 end do
 call plot_marker('figure3.svg',113._dp,32._dp,0,'figure3 independent legend marker')
 call plot_marker('figure3.svg',344._dp,32._dp,1,'figure3 0.25 legend marker')
 call plot_marker('figure3.svg',575._dp,32._dp,2,'figure3 1.00 legend marker')
 call plot_text('figure3.svg',[137._dp,38._dp],'Independent errors','figure3 independent legend','start')
 call plot_text('figure3.svg',[368._dp,38._dp],'Correlated, &#8467; = 0.25','figure3 0.25 legend','start')
 call plot_text('figure3.svg',[599._dp,38._dp],'Correlated, &#8467; = 1.00','figure3 1.00 legend','start')
 call csv('figure4b.csv',3,data,n)
 call require(n==6,'figure4b stem inputs')
 base=660-230*(1._dp-.88_dp)/.76_dp
 do i=1,n
  x=98+650*(i-.6_dp)/5.8_dp
  y=660-230*(data(i,2)-.88_dp)/.76_dp
  call plot_line('figure4.svg',[x,base,x,y],.false.,'figure4b stem')
 end do
end subroutine
