! Negative controls. Only run in the disposable directory made by reject.sh.
program inject
    use iso_fortran_env, only: real64, iostat_end
    implicit none
    character(32) :: scenario
    integer :: i, u, line_no, ios, rows, n, images
    real(real64) :: slab_values(6), fig_values(4)
    real(real64) :: a(7)
    character(128) :: name
    character(4096) :: lines(100)
    call get_command_argument(1,scenario)
    select case (scenario)
    case ('slab_coherent')
        call load('experiments.txt')
        n=0
        do i=1,rows
            if (index(lines(i),'slab ')/=1) cycle
            read(lines(i)(6:),*) n,images,slab_values
            slab_values(5)=0.99_real64*slab_values(5)+0.01_real64*slab_values(1)*slab_values(3)
            slab_values(6)=slab_values(5)/slab_values(4)-1.0_real64
            write(lines(i),'(a,2(1x,i0),6(1x,es24.16e3))') 'slab',n,images,slab_values
        end do
        if (n==0) error stop 'missing slab rows'
        call save('experiments.txt')
    case ('ols_swap')
        call swap_ols('09.txt')
        call swap_ols('table3.csv')
    case ('figure3_design')
        call load('07.txt')
        do i=8,11
            read(lines(i),*) fig_values
            fig_values(1)=0.5_real64
            write(lines(i),'(4(2x,es22.14e3))') fig_values
        end do
        call save('07.txt')
        call load('figure3.csv')
        do i=6,9
            read(lines(i),*) fig_values
            fig_values(1)=0.5_real64
            write(lines(i),'(*(es26.17e3,:,","))') fig_values
        end do
        call save('figure3.csv')
    case ('blank')
        do i=1,4
            write(name,'("figure",i1,".svg")') i
            open(newunit=u,file=name,status='old',action='write')
            write(u,'(a)') '<svg/>'
            close(u)
        end do
    case ('coordinate')
        call load('figure2.svg')
        do i=1,rows
            if (index(lines(i),'<circle cx="')/=1) cycle
            if (index(lines(i),'cy="32.00000"')/=0) cycle
            lines(i)(13:14)='44'
            call save('figure2.svg')
            stop
        end do
        error stop 'missing figure2 marker'
    case ('scale2')
        call scale('figure2.csv',2,5,4,3,4,.true.)
    case ('absolute4a')
        call scale('figure4a.csv',2,5,5,3,3,.true.)
    case ('bias15')
        call load('15.txt')
        if (index(lines(5),'bias')==0) error stop 'missing program 15 bias'
        lines(5)=lines(5)(:index(lines(5),'(60,30,4)')+8)//'    1.00000000000000D+10'
        call save('15.txt')
    case ('endpoint')
        call load('bounds.txt')
        do i=1,rows
            if (index(lines(i),'(B.12) B_Q ')>0) then
                lines(i)='(B.12) B_Q  [9.3028476798429, 9.3028476798430]'
                call save('bounds.txt')
                stop
            end if
        end do
        error stop 'missing Q result'
    case ('scale4')
        call scale('10.txt',4,10,5,2,3,.false.)
    case ('table4')
        call scale('table4.csv',2,8,7,2,3,.true.)
    case ('status')
        open(newunit=u,file='bounds.txt',status='old',action='write')
        write(u,'(a)') 'FAIL. The manuscript enclosures did not PASS.'
        close(u)
    case ('nonfinite')
        call load('12.txt')
        do i=1,rows-1
            if (trim(adjustl(lines(i))) == 'single bounding') then
                lines(i+1)=adjustl(lines(i+1))
                lines(i+1)='-Infinity '//lines(i+1)(index(lines(i+1),' '):)
                call save('12.txt')
                stop
            end if
        end do
        error stop 'missing SiC row'
    case ('ceiling')
        call last_field('experiments.txt','power_ceiling 7200 18 ', '0.999999')
    case ('slab')
        call last_field('experiments.txt','slab 64 4000 ', '0.25')
    case ('root')
        call last_field('experiments.txt','concentric_zero ', '9.0')
    case ('glserr')
        call last_field('gls_precision.txt','Eq. (85), Gaussian ', '1.0')
    case ('truncation')
        call load('checks.txt')
        if (rows<2.or.index(lines(rows),'PASS. ')/=1) error stop 'missing checks report'
        lines(1)=lines(rows)
        rows=1
        call save('checks.txt')
    case ('additive')
        call alter_csv('joint_refined.csv',2,8,'0.5')
    case ('label')
        call load('pcb.csv')
        do i=2,rows
            if (index(lines(i),'OLS,')==1) lines(i)='INVALID'//trim(lines(i)(4:))
        end do
        call save('pcb.csv')
    case ('sign')
        call alter_csv('figure1.csv',2,3,'-4.6049257696693241E-006')
    case ('series')
        call alter_csv('figure4b.csv',3,1,'0.999')
    case ('integer_end')
        call last_field('bounds.txt','OLS upper in 1e-12 units ', '144361999')
    case ('axis_label')
        call load('figure4.svg')
        do i=1,rows
            line_no=index(lines(i),'>0.001</text>')
            if (line_no==0) cycle
            lines(i)(line_no+1:line_no+5)='0.999'
            call save('figure4.svg')
            stop
        end do
        error stop 'missing fraction label'
    case ('gls_weight')
        call load('gls_audit.txt')
        lines(6)(27:42)='      1.0000E-04'
        call save('gls_audit.txt')
    case ('power_root')
        call load('pcb_thresholds.csv')
        lines(2)='OLS,4416,0.80,0.39570059535070956,0.43,0.39570061342411944,0.43'
        call save('pcb_thresholds.csv')
    case default
        error stop 'bad negative control'
    end select
contains
    subroutine swap_ols(file)
        character(*), intent(in) :: file
        integer :: r, pos, count
        character(24) :: replacement
        call load(file)
        count=0
        do r=1,rows
            pos=index(lines(r),'OLS, within-only')
            if (pos>0) then
                replacement='OLS, full'
                lines(r)=lines(r)(:pos-1)//trim(replacement)//lines(r)(pos+16:)
                count=count+1
            else
                pos=index(lines(r),'OLS, full')
                if (pos==0) cycle
                replacement='OLS, within-only'
                lines(r)=lines(r)(:pos-1)//trim(replacement)//lines(r)(pos+9:)
                count=count+1
            end if
        end do
        if (count/=2) error stop 'missing OLS labels'
        call save(file)
    end subroutine
    subroutine load(file)
        character(*), intent(in) :: file
        open(newunit=u,file=file,status='old',action='read')
        do line_no=1,size(lines)
            read(u,'(a)',iostat=ios) lines(line_no)
            if (ios==iostat_end) exit
            if (ios/=0) error stop 'read control'
        end do
        rows=line_no-1
        if (rows==size(lines)) error stop 'oversized fixture'
        close(u)
    end subroutine
    subroutine save(file)
        character(*), intent(in) :: file
        open(newunit=u,file=file,status='replace',action='write')
        do line_no=1,rows
            write(u,'(a)') trim(lines(line_no))
        end do
        close(u)
    end subroutine
    subroutine last_field(file,prefix,value)
        character(*),intent(in) :: file,prefix,value
        integer :: r, last_space, changed
        call load(file)
        changed=0
        do r=1,rows
            if (index(lines(r),prefix)/=1) cycle
            last_space=index(trim(lines(r)),' ',back=.true.)
            if (last_space==0) error stop 'missing last field'
            if (lines(r)(last_space+1:)==value) error stop 'unchanged last field'
            lines(r)=lines(r)(:last_space)//value
            changed=changed+1
        end do
        if (changed==0) error stop 'missing keyed test row'
        call save(file)
    end subroutine
    subroutine alter_csv(file,row,column,value)
        character(*),intent(in) :: file,value
        integer,intent(in) :: row,column
        integer :: k, first, delimiter
        call load(file)
        if (rows<row) error stop 'missing CSV test row'
        first=1
        do k=1,column-1
            delimiter=index(lines(row)(first:),',')
            if (delimiter==0) error stop 'missing CSV field'
            first=first+delimiter
        end do
        delimiter=index(lines(row)(first:),',')
        if (delimiter==0) error stop 'missing next CSV field'
        lines(row)=lines(row)(:first-1)//value//trim(lines(row)(first+delimiter-1:))
        call save(file)
    end subroutine
    subroutine scale(file,first,last,n,j,k,comma)
        character(*), intent(in) :: file
        integer, intent(in) :: first,last,n,j,k
        logical, intent(in) :: comma
        integer :: r
        call load(file)
        if (rows<last) error stop 'incomplete test fixture'
        do r=first,last
            read(lines(r),*) a(:n)
            a(j:k)=100.0_real64*a(j:k)
            if (comma) then
                write(lines(r),'(*(es26.17e3,:,","))') a(:n)
            else
                write(lines(r),'(*(es26.17e3,1x))') a(:n)
            end if
        end do
        call save(file)
    end subroutine
end program
