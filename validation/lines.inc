! Reconstruct Figure 3 fits from CSV, including intercepts and displayed endpoints.
subroutine check_fitted_lines()
 real(dp) :: data(100,20), x(4), y(4), slope, intercept, ends(2), expected(4), actual(4)
 integer :: rows, unit, stat, count, series, k, p, q
 character(2048) :: textline
 character(3), parameter :: attr(4)=[character(3)::'x1=', 'y1=', 'x2=', 'y2=']
 call csv('figure3.csv',4,data,rows)
 call require(rows==8,'figure3 fit input rows')
 call require(all(data(1:8,2:4)>0._dp),'figure3 fit positive inputs')
 open(newunit=unit,file='figure3.svg',status='old',action='read',iostat=stat)
 call require(stat==0,'figure3 fit SVG open')
 count=0
 do
  read(unit,'(a)',iostat=stat) textline
  if(stat==iostat_end) exit
  call require(stat==0,'figure3 fit SVG read')
  if(index(adjustl(textline),'<line ')/=1) cycle
  count=count+1
  ! Two axes and eleven ticks precede the three data/legend pairs.
  if(count<14.or.count>19) cycle
  series=(count-14)/2+1
  do k=1,4
   p=index(textline,attr(k)//'"')
   call require(p>0,'figure3 fit line attribute')
   p=p+len(attr(k))+1
   q=index(textline(p:),'"')
   call require(q>1,'figure3 fit line attribute end')
   read(textline(p:p+q-2),*,iostat=stat) actual(k)
   call require(stat==0,'figure3 fit line attribute value')
  end do
  call require(index(textline,'stroke="black"')>0.and.index(textline,'stroke-width="2"')>0, &
   'figure3 fit line stroke')
  if(series==1) then
   call require(index(textline,'stroke-dasharray=')==0,'figure3 fit line style/order')
  else
   call require(index(textline,'stroke-dasharray="8 5"')>0,'figure3 fit line style/order')
  end if
  if(mod(count-14,2)==0) then
   if(series<3) then
    x=log(data(1:4,2)); y=log(data(1:4,series+2))
   else
    x=log(data(5:8,2)); y=log(data(5:8,4))
   end if
   slope=sum((x-sum(x)/4._dp)*(y-sum(y)/4._dp))/sum((x-sum(x)/4._dp)**2)
   intercept=sum(y)/4._dp-slope*sum(x)/4._dp
   ends=[minval(x)-.04_dp,maxval(x)+.04_dp]
   expected=[88._dp+665._dp*(ends(1)+2.87_dp)/2.37_dp, &
    438._dp-360._dp*(slope*ends(1)+intercept+19.35_dp)/11._dp, &
    88._dp+665._dp*(ends(2)+2.87_dp)/2.37_dp, &
    438._dp-360._dp*(slope*ends(2)+intercept+19.35_dp)/11._dp]
   call approx(actual,expected,5.1e-6_dp,'figure3 fitted line endpoints/order')
  else
   expected=[real(99+693*(series-1)/3,dp),32._dp,real(128+693*(series-1)/3,dp),32._dp]
   call approx(actual,expected,5.1e-6_dp,'figure3 fit legend line/order')
  end if
 end do
 close(unit)
 call require(count==19,'figure3 fit line count')
end subroutine check_fitted_lines
