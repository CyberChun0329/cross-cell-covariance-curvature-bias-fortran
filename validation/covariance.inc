    subroutine check_covariance()
        use verification_math, only: qp
        real(qp), parameter :: sigma2=.01_qp, ell=.25_qp, z_critical=1.959963984540054_qp
        integer, parameter :: nx=16, ny=4, sites_per_axis=4, ngx=64, ngy=16
        real(qp) :: q(4,nx,ny), ols(ngx,ngy), h, fitted, actual_variance, reported
        real(qp), parameter :: ratios(7)=[.50_qp,.70_qp,.85_qp,1._qp,1.15_qp,1.30_qp,1.50_qp]
        real(qp), parameter :: lengths(3) = [.05_qp,.25_qp,.50_qp]
        integer, parameter :: designs(3,3) = reshape([24,12,4,16,8,6,12,6,8],[3,3])
        real(qp) :: w(ngx,ngy), actual(3), within, full, length
        real(qp) :: wr(96,48), recomputed(2)
        integer :: i, j, unit, design(3)
        character(32) :: label
        character(160) :: line
        q=cov_moments(nx,ny,12)
        ols=cov_local_weights(q,sites_per_axis,ell,ell,1._qp)
        open(newunit=unit,file='06.txt',status='old')
        do i = 1, 4
            read(unit,*)
        end do
        do i = 1, 3
            read(unit,*) length, actual
            call cov_agree('06 grid length',lengths(i:i),[length],0._qp,1e-16_qp)
            w = cov_local_weights(q,sites_per_axis,length,length,0._qp)
            within = cov_variance(w,length,length,sites_per_axis)
            full = cov_variance(w,length,length)
            call cov_agree('06 GLS partition',[within,full-within,full],actual,1e-8_qp,1e-18_qp)
            read(unit,*) label, actual
            call require(label=='OLS:','06 OLS label')
            within = cov_variance(ols,length,length,sites_per_axis)
            full = cov_variance(ols,length,length)
            call cov_agree('06 OLS partition',[within,full-within,full],actual,1e-9_qp,1e-18_qp)
        end do
        close(unit)

        open(newunit=unit,file='07.txt',status='old')
        do i = 1, 14
            read(unit,*)
        end do
        do i = 1, 3
            read(unit,'(a)') line
            read(line(index(line,'=')+1:),*) design
            call require(all(design==designs(:,i)),'07 Appendix E.1 design')
            do j = 1, 2
                read(unit,'(a)') line
                read(line(index(line,'=')+1:),*) actual(j)
            end do
            wr = cov_local_weights(cov_moments(design(1),design(2),8),design(3),ell,ell,1._qp)
            recomputed = [sigma2*sum(wr*wr),cov_variance(wr,ell,ell)]
            call cov_agree('07 Appendix E.1 variances',recomputed,actual(:2),1e-9_qp,1e-18_qp)
        end do
        close(unit)

        open(newunit=unit,file='10.txt',status='old')
        do i=1,16
            read(unit,*)
        end do
        do i=1,7
            read(unit,*) actual, recomputed
            w=cov_local_weights(q,sites_per_axis,ratios(i)*.05_qp,ratios(i)*.05_qp,0._qp)
            actual_variance=cov_variance(w,.05_qp,.05_qp)
            reported=cov_variance(w,ratios(i)*.05_qp,ratios(i)*.05_qp)
            h=z_critical*sqrt(reported)
            fitted=max(1._qp,sqrt(actual_variance/reported))
            call cov_agree('10 raw widths',[2*h,2*fitted*h],recomputed,1e-9_qp,1e-18_qp)
        end do
        close(unit)
    end subroutine

    function cov_coordinates(count, span) result(points)
        use verification_math, only: qp, gauss_quad, solve

        integer, intent(in) :: count
        real(qp), intent(in) :: span
        real(qp) :: points(count)
        integer :: i
        points = [(span*((i-.5_qp)/count-.5_qp), i=1,count)]
    end function

    elemental real(qp) function cov_kernel(u, v) result(k)
        use verification_math, only: qp, gauss_quad, solve

        real(qp), intent(in) :: u, v
        real(qp) :: radius, t
        real(qp), parameter :: pi=acos(-1._qp)
        radius = sqrt((u-.5_qp)**2+v*v+.25_qp)
        t = radius/(2*sqrt(10._qp))
        k = (10*(erf(t)-2*t*exp(-t*t)/sqrt(pi))+radius**2*erfc(t)/2)/(4*pi*radius**3)
    end function

    function cov_moments(cx, cy, order, global) result(values)
        use verification_math, only: qp, gauss_quad, solve

        integer, intent(in) :: cx, cy, order
        real(qp), intent(out), optional :: global(8)
        real(qp) :: values(4,cx,cy), nodes(order), quad(order), centers(cx), rows(cy), u, v, wk
        integer :: i, j, a, b
        centers = cov_coordinates(cx, 2._qp)
        rows = cov_coordinates(cy, 1._qp)
        call gauss_quad(order, nodes, quad)
        values = 0
        if (present(global)) global = 0
        do j = 1, cy
            do i = 1, cx
                do b = 1, order
                    v = rows(j)+nodes(b)/(2*cy)
                    do a = 1, order
                        u = centers(i)+nodes(a)/cx
                        wk = quad(a)*quad(b)*cov_kernel(u,v)/(2*cx*cy)
                        values(:,i,j) = values(:,i,j)+wk*[1._qp,nodes(a),nodes(b),nodes(a)*nodes(b)]
                        if (present(global)) global = global+wk*[1._qp,u,v,u*u,u*v,v*v,exp(-4*(u*u+v*v)),(u*v)**2]
                    end do
                end do
            end do
        end do
    end function

    function cov_local_weights(values, sites, lx, ly, eta) result(w)
        use verification_math, only: qp, gauss_quad, solve

        real(qp), intent(in) :: values(:,:,:), lx, ly, eta
        integer, intent(in) :: sites
        real(qp) :: w(sites*size(values,2),sites*size(values,3))
        integer :: count, cx, cy, i, j, a, b
        real(qp) :: offsets(sites), xy(sites**2,2), system(sites**2+4,sites**2+4)
        real(qp) :: rhs(sites**2+4,4), map(sites**2+4,4), dx, dy
        cx = size(values,2)
        cy = size(values,3)
        count = sites**2
        offsets = cov_coordinates(sites, 2._qp)
        do i = 1, count
            xy(i,:) = [offsets(1+mod(i-1,sites)),offsets(1+(i-1)/sites)]
        end do
        system = 0
        rhs = 0
        do i = 1, count
            do j = 1, count
                dx = (xy(i,1)-xy(j,1))/(cx*lx)
                dy = (xy(i,2)-xy(j,2))/(2*cy*ly)
                system(i,j) = (1-eta)*exp(-(dx*dx+dy*dy)/2)
            end do
            system(i,i) = system(i,i)+eta
            system(i,count+1:) = [1._qp,xy(i,:),product(xy(i,:))]
            system(count+1:,i) = system(i,count+1:)
        end do
        do i = 1, 4
            rhs(count+i,i) = 1
        end do
        map = solve(system,rhs)
        do j = 1, cy
            b = (j-1)*sites
            do i = 1, cx
                a = (i-1)*sites
                w(a+1:a+sites,b+1:b+sites) = reshape(matmul(map(:count,:),values(:,i,j)),[sites,sites])
            end do
        end do
    end function

    real(qp) function cov_variance(w, lx, ly, cell_size) result(value)
        use verification_math, only: qp, gauss_quad, solve

        real(qp), intent(in) :: w(:,:), lx, ly
        integer, optional, intent(in) :: cell_size
        real(qp), parameter :: sigma2=.01_qp
        integer :: a, b, i, j
        real(qp) :: rx(size(w,1),size(w,1)), ry(size(w,2),size(w,2))
        a = size(w,1)
        b = size(w,2)
        do i = 1, a
            rx(:,i) = [(exp(-.5_qp*(2._qp*(i-j)/(a*lx))**2), j=1,a)]
        end do
        do i = 1, b
            ry(:,i) = [(exp(-.5_qp*((i-j)/(b*ly))**2), j=1,b)]
        end do
        if (present(cell_size)) then
            do i = 1, a
                do j = 1, a
                    if ((i-1)/cell_size /= (j-1)/cell_size) rx(j,i) = 0
                end do
            end do
            do i = 1, b
                do j = 1, b
                    if ((i-1)/cell_size /= (j-1)/cell_size) ry(j,i) = 0
                end do
            end do
        end if
        value = sigma2*sum(w*matmul(rx,matmul(w,ry)))
    end function

    subroutine cov_agree(label, replayed, observed, relative, absolute)
        use verification_math, only: qp, gauss_quad, solve

        character(*), intent(in) :: label
        real(qp), intent(in) :: replayed(:), observed(:), relative, absolute
        call require(all(ieee_is_finite(observed)),label//' nonfinite')
        if (any(abs(replayed-observed)>absolute+relative*abs(replayed))) then
            print '(a,*(1x,es18.9))', 'Replayed '//label, replayed
            print '(a,*(1x,es18.9))', 'Observed '//label, observed
            call require(.false.,label)
        end if
    end subroutine
