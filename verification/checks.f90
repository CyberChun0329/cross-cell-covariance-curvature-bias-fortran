! Independent Appendix D time, covariance, SiC and Monte Carlo calculations.
program checks
    use iso_fortran_env, only: int64
    use verification_math
    implicit none
    integer, parameter :: grids(4) = [8,16,32,64]
    real(dp), parameter :: observer = 0.5_dp, nominal_length = 0.25_dp, sigma = 0.1_dp
    real(dp), parameter :: ols_rows(4,2) = reshape([0.25_dp,0.25_dp,0.25_dp,0.25_dp, &
                                                   -0.6_dp,-0.2_dp,0.2_dp,0.6_dp],[4,2])
    call check_time()
    call check_spatial()
    call check_sic()
    call check_fig2()
    print '(a)', 'PASS. Independent time, spatial, SiC and simulation checks.'
contains
    subroutine check_time()
        real(qp), parameter :: radii(3) = [0.5_qp,1.0_qp,1.7_qp], pulse = 10.0_qp
        ! Stored reference values from an independent 60-digit decimal evaluation.
        real(qp), parameter :: reference(3) = [0.117575429398462585947290791493898423249_qp, &
                                               0.440824964525260005280321221370906925126_qp, &
                                               1.156977441415895817608310042536060053439_qp]
        integer, parameter :: orders(2) = [22,28]
        real(qp) :: radius, v, root_pi, closed, u, half, edges(0:14), total
        real(qp) :: nodes(28), weights(28), differences(2)
        integer :: j, k, q, n, i

        print '(a,i0,a)', 'Eq. (8) positive time integral in binary128 (', precision(1.0_qp), ' decimal digits)'
        root_pi = sqrt(acos(-1.0_qp))
        do j = 1, size(radii)
            radius = radii(j)
            v = radius/(2*sqrt(pulse))
            closed = pulse*(erf(v)-2*v*exp(-v*v)/root_pi)+radius**2*erfc(v)/2
            edges = [0.0_qp,v,(real(i,qp),i=1,13)]
            do k = 1, size(orders)
                n = orders(k)
                call gauss_quad(n,nodes(:n),weights(:n))
                total = 0.0_qp
                ! Integrate time first inside the nonnegative double integral
                ! and split at v. The omitted tail is <= R^2 exp(-169)/(26 sqrt(pi)).
                do i = 1, ubound(edges,1)
                    half = (edges(i)-edges(i-1))/2
                    do q = 1, n
                        u = (edges(i)+edges(i-1))/2+half*nodes(q)
                        total = total+weights(q)*half*min(pulse*u*u,radius**2/4)*exp(-u*u)
                    end do
                end do
                differences(k) = abs(4*total/root_pi-closed)
            end do
            print '(a,f3.1,es41.32,2es12.3)', 'R, time factor, abs differences at orders 22 and 28: ', &
                radius, closed, differences
            call require(maxval(differences) < 5e-31_qp, 'Eq. (8) time factor: independent quadrature')
            call require(abs(closed-reference(j)) < 5e-32_qp, 'Eq. (8) time factor: decimal reference')
        end do
    end subroutine

    function cell_moments(x, y, hx, hy, nodes, weights, xobs) result(moments)
        real(dp), intent(in) :: x, y, hx, hy, nodes(:), weights(:), xobs
        real(dp) :: moments(4), u, v, value
        integer :: i, j

        moments = 0.0_dp
        do i = 1, size(nodes)
            u = nodes(i)
            do j = 1, size(nodes)
                v = nodes(j)
                value = weights(i)*weights(j)*kernel(x+hx*u/2,y+hy*v/2,xobs)
                moments = moments+value*[1.0_dp,u,v,u*v]
            end do
        end do
        moments = moments*hx*hy/4
    end function

    function bilinear_weights(nx, ny, xrows, yrows) result(w)
        integer, intent(in) :: nx, ny
        real(dp), intent(in) :: xrows(4,2), yrows(4,2)
        real(dp) :: w(4*nx,4*ny), quadrature(12), nodes(12), moments(4), coeff(4,4,4)
        real(dp) :: hx, hy
        integer :: x, y, i, j

        call gauss(12,nodes,quadrature)
        hx = 2.0_dp/nx
        hy = 1.0_dp/ny
        do i = 1, 4
            do j = 1, 4
                coeff(:,i,j) = [xrows(i,1)*yrows(j,1),xrows(i,2)*yrows(j,1), &
                                xrows(i,1)*yrows(j,2),xrows(i,2)*yrows(j,2)]
            end do
        end do
        do x = 1, nx
            do y = 1, ny
                moments = cell_moments(midpoint(x,nx,2.0_dp),midpoint(y,ny,1.0_dp),hx,hy,nodes,quadrature,observer)
                w(4*x-3:4*x,4*y-3:4*y) = reshape(matmul(moments,reshape(coeff,[4,16])),[4,4])
            end do
        end do
    end function

    function q_weights(nx, ny, order) result(w)
        integer, intent(in) :: nx, ny, order
        real(dp) :: w(nx,ny), nodes(order), weights(order), moment(4), sx(nx,ny), sy(nx,ny), c(nx,ny)
        real(dp) :: face_x(nx-1,ny), face_y(nx,ny-1), hx, hy, x, y
        integer :: i, j

        call gauss(order,nodes,weights)
        hx = 2.0_dp/nx
        hy = 1.0_dp/ny
        do i = 1, nx
            x = midpoint(i,nx,2.0_dp)
            do j = 1, ny
                y = midpoint(j,ny,1.0_dp)
                moment = cell_moments(x,y,hx,hy,nodes,weights,observer)
                w(i,j) = moment(1)
                sx(i,j) = moment(2)/4
                sy(i,j) = moment(3)/4
                c(i,j) = hx*hy*kernel(x,y,observer)/32
            end do
        end do
        face_x = sx(2:,:)+sx(:nx-1,:)+c(:nx-1,:)-c(2:,:)
        face_x(1,:) = face_x(1,:)+sx(1,:)-c(1,:)
        face_x(nx-1,:) = face_x(nx-1,:)+sx(nx,:)+c(nx,:)
        w(2:,:) = w(2:,:)+face_x
        w(:nx-1,:) = w(:nx-1,:)-face_x
        face_y = sy(:,2:)+sy(:,:ny-1)+c(:,:ny-1)-c(:,2:)
        face_y(:,1) = face_y(:,1)+sy(:,1)-c(:,1)
        face_y(:,ny-1) = face_y(:,ny-1)+sy(:,ny)+c(:,ny)
        w(:,2:) = w(:,2:)+face_y
        w(:,:ny-1) = w(:,:ny-1)-face_y
    end function

    pure function correlation(n, span, ell) result(r)
        integer, intent(in) :: n
        real(dp), intent(in) :: span, ell
        real(dp) :: r(n,n)
        integer :: i,j
        do i = 1, n
            do j = 1, n
                r(j,i) = exp(-0.5_dp*(((i-j)*span/n)/ell)**2)
            end do
        end do
    end function

    pure real(dp) function variance(w, ell, eta) result(v)
        real(dp), intent(in) :: w(:,:), ell, eta
        real(dp) :: rx(size(w,1),size(w,1)), ry(size(w,2),size(w,2))
        rx = correlation(size(w,1),2.0_dp,ell)
        ry = correlation(size(w,2),1.0_dp,ell)
        v = sigma**2*((1-eta)*sum(w*matmul(matmul(rx,w),ry))+eta*sum(w*w))
    end function

    pure real(qp) function axis_condition(span, ell) result(condition)
        real(qp), intent(in) :: span, ell
        real(qp) :: r1, r2, r3, u, a, b, d, large, small, sign_parity
        real(qp) :: largest, smallest
        integer :: parity

        u = (span/(4*ell))**2/2
        r1 = exp(-u)
        r2 = exp(-4*u)
        r3 = exp(-9*u)
        largest = 0.0_qp
        smallest = huge(1.0_qp)
        ! Symmetric and antisymmetric two-dimensional subspaces of the four-site covariance.
        do parity = -1, 1, 2
            sign_parity = real(parity,qp)
            a = 1+sign_parity*r3
            b = r1+sign_parity*r2
            d = 1+sign_parity*r1
            large = (a+d+sqrt((a-d)**2+4*b*b))/2
            small = (a*d-b*b)/large
            largest = max(largest,large)
            smallest = min(smallest,small)
        end do
        condition = largest/smallest
    end function

    real(dp) function absolute_moment(order) result(t)
        integer, intent(in) :: order
        real(dp) :: nodes(order), weights(order), x, y, dx, dy, hx, hy, u(2*order), w(2*order)
        integer :: i,j,a,b

        call gauss(order,nodes,weights)
        u = [(nodes-1)/2,(nodes+1)/2]
        w = [weights,weights]/2
        hx = 2.0_dp/16
        hy = 1.0_dp/4
        t = 0.0_dp
        do i = 1, 16
            x = midpoint(i,16,2.0_dp)
            do j = 1, 4
                y = midpoint(j,4,1.0_dp)
                do a = 1, size(u)
                    dx = hx*u(a)/2
                    do b = 1, size(u)
                        dy = hy*u(b)/2
                        t = t+w(a)*w(b)*kernel(x+dx,y+dy,observer)*(abs(dx)+abs(dy))**2
                    end do
                end do
            end do
        end do
        t = t*hx*hy/4
    end function

    subroutine check_spatial()
        real(dp), parameter :: lengths(2) = [0.25_dp,0.50_dp]
        real(dp), parameter :: condition_reference(2) = [1.806427053204482e11_dp,7.701182605382241e14_dp]
        real(dp), parameter :: ratios(4) = [0.887_dp,0.922_dp,0.946_dp,0.963_dp]
        integer, parameter :: designs(2,3) = reshape([16,4,23,12,30,15],[2,3])
        real(dp) :: direct(64,16), gls(64,16), rx(64,64), ry(16,16), full, tensor, ell, coverage, shift
        real(dp) :: nodes(100), quad(100), x, y, k, wk, integral_square, exact(3), measured(4)
        real(dp) :: continuous, nodal, safe, residual(3)
        real(dp), allocatable :: weights(:,:)
        integer :: i,j,a,b,n,d,m,nx,ny
        character(3), parameter :: method(2) = [character(3):: 'OLS','Q']
        real(qp) :: condition

        print '(a)', 'Reference calculations at (16,4,4)'
        do i = 1, 64
            do j = 1, 16
                direct(i,j) = kernel(midpoint(i,64,2.0_dp),midpoint(j,16,1.0_dp),observer)*2/1024
            end do
        end do
        rx = correlation(64,2.0_dp,nominal_length)
        ry = correlation(16,1.0_dp,nominal_length)
        full = 0.0_dp
        do i = 1, 64
            do j = 1, 16
                do a = 1, 64
                    do b = 1, 16
                        full = full+direct(i,j)*rx(i,a)*ry(j,b)*direct(a,b)
                    end do
                end do
            end do
        end do
        full = sigma**2*full
        tensor = variance(direct,nominal_length,0.0_dp)
        call check(full,tensor,1e-12_dp*tensor,'Dense vs tensor covariance')
        print '(a,2es24.15)', 'Direct quadrature, dense covariance and tensor product: ',full,tensor
        do i = 1, size(lengths)
            condition = axis_condition(2.0_qp/16,real(lengths(i),qp))*axis_condition(1.0_qp/4,real(lengths(i),qp))
            print '(a,f4.2,es24.15)', 'ell, product of axis condition numbers: ', lengths(i),condition
            ! NumPy's SVD reference is sensitive to rounding in the smallest eigenvalue.
            call require(condition > 0, 'Covariance condition values must be positive')
            call check(real(condition,dp),condition_reference(i),1e-6_dp*condition_reference(i),'Axis condition products')
        end do
        gls = bilinear_weights(16,4,real(closed_rows(2.0_qp/16,0.25_qp),dp), &
                                    real(closed_rows(1.0_qp/4,0.25_qp),dp))
        coverage = erf(1.959963984540054_dp*sqrt(variance(gls,nominal_length,0.0_dp) &
                                              /variance(gls,nominal_length,0.001_dp)/2))
        call check(coverage,0.76854_dp,1e-5_dp,'Coverage under unmodelled nugget')
        print '(a,f14.10)', 'eta=0.001, fitted coverage with original pure GLS interval: ', coverage
        shift = maxval(abs(q_weights(64,16,5)-q_weights(64,16,8)))
        call check(shift,0.0_dp,2e-16_dp,'Order 5 vs 8 Q quadrature')
        print '(a,es12.4)', 'Q order 5 vs 8, maximum absolute weight difference: ', shift

        call gauss(100,nodes,quad)
        exact = 0.0_dp
        integral_square = 0.0_dp
        do i = 1, 100
            x = nodes(i)
            do j = 1, 100
                y = nodes(j)/2
                k = kernel(x,y,observer)
                wk = k*quad(i)*quad(j)/2
                exact = exact+wk*[1.0_dp,x,y]
                integral_square = integral_square+wk*k
            end do
        end do
        do d = 1, size(grids)
            n = grids(d)
            ell = sqrt(2.0_dp/n)/4
            weights = bilinear_weights(n,n/2,ols_rows,ols_rows)
            measured(d) = variance(weights,ell,0.0_dp)/(2*pi*sigma**2*ell**2*integral_square)
            call check(measured(d),ratios(d),0.0005_dp,'Section 4.5 variance ratios')
        end do
        print '(a,5es24.15)', 'Section 4.5, integral K^2 and variance ratios: ',integral_square,measured

        nodal = 0.0_dp
        do i = 1, 64
            do j = 1, 16
                nodal = nodal+abs(gls(i,j))*(abs(midpoint(mod(i-1,4)+1,4,2.0_dp/16)) &
                                           +abs(midpoint(mod(j-1,4)+1,4,1.0_dp/4)))**2
            end do
        end do
        continuous = absolute_moment(14)
        call check(continuous,absolute_moment(10),1e-12_dp*continuous,'Eq. (79) order 14 vs 10 quadrature')
        safe = 4*(nodal+continuous)
        call check(safe,1.685_dp,0.0005_dp,'GLS safe bound at F=8')
        print '(a,es24.15)', 'GLS B_safe at F=8, Eq. (79): ',safe
        do d = 1, size(designs,2)
            nx = designs(1,d)
            ny = designs(2,d)
            do m = 1, size(method)
                if (m == 1) then
                    weights = bilinear_weights(nx,ny,ols_rows,ols_rows)
                else
                    weights = q_weights(4*nx,4*ny,12)
                end if
                residual = -exact
                do i = 1, 4*nx
                    do j = 1, 4*ny
                        residual = residual+weights(i,j)*[1.0_dp,midpoint(i,4*nx,2.0_dp),midpoint(j,4*ny,1.0_dp)]
                    end do
                end do
                call check(maxval(abs(residual)),0.0_dp,2e-15_dp,'Affine reproduction')
                print '(a,2i4,1x,a,3es14.5)', 'Affine residuals (1,x,y): ',nx,ny,method(m),residual
            end do
        end do
    end subroutine

    subroutine check_sic()
        real(dp), parameter :: xobs = 0.1_dp
        ! Columns are (left, right, lower, upper).
        real(dp), parameter :: rect(4,3) = reshape([-1.0_dp,-0.2_dp,-0.4_dp,0.4_dp, 0.1_dp,0.7_dp,-0.3_dp,0.3_dp, &
                                                    0.5_dp,1.0_dp,0.3_dp,0.5_dp],[4,3])
        real(dp), parameter :: single_box(4) = [-1.0_dp,1.0_dp,-0.4_dp,0.5_dp]
        real(dp), parameter :: expected(3,2) = reshape([0.000887715545879_dp,1.32722502764121e-5_dp, &
            1.32722502764121e-5_dp,0.0_dp,5.37617986923358e-6_dp,4.91525578725731e-6_dp],[3,2])
        real(dp) :: truth(2), nodes(96), quad(96), cols(16,4), t(4,4), temp(16), rhs(4)
        real(dp) :: box(4), px(1200), py(1200), w(1200), x, y, hx, hy, bias, v, within, term
        integer :: region(1200), check_order(2), k,n,p,i,j,a,b,s,count_sites,nx,regions,design

        check_order = [48,96]
        do k = 1, size(check_order)
            n = check_order(k)
            call gauss(n,nodes(:n),quad(:n))
            truth(k) = 0.0_dp
            do p = 1, size(rect,2)
                box = rect(:,p)
                rhs = cell_moments(sum(box(:2))/2,sum(box(3:))/2,box(2)-box(1),box(4)-box(3), &
                                   nodes(:n),quad(:n),xobs)
                truth(k) = truth(k)+rhs(1)
            end do
        end do
        call check(truth(1),truth(2),2e-15_dp,'SiC reference quadrature orders')
        print '(a,es24.15)', 'SiC, reference deficit at 96 points per axis: ',truth(2)

        do i = 1, 4
            do j = 1, 4
                x = real(z(i),dp)
                y = real(z(j),dp)
                cols(4*(i-1)+j,:) = [1.0_dp,x,y,x*y]
            end do
        end do
        ! QR makes the local minimum-norm solution of design^T w = moments.
        t = 0.0_dp
        do i = 1, size(cols,2)
            do j = 1, i-1
                t(j,i) = dot_product(cols(:,j),cols(:,i))
                cols(:,i) = cols(:,i)-t(j,i)*cols(:,j)
            end do
            t(i,i) = norm2(cols(:,i))
            cols(:,i) = cols(:,i)/t(i,i)
        end do

        call gauss(12,nodes(:12),quad(:12))
        do design = 1, 2
            regions = 2*design-1
            nx = 15/regions
            count_sites = 0
            do p = 1, regions
                box = single_box
                if (regions == 3) box = rect(:,p)
                hx = (box(2)-box(1))/nx
                hy = (box(4)-box(3))/5
                do i = 1, nx
                    do j = 1, 5
                        x = box(1)+(i-0.5_dp)*hx
                        y = box(3)+(j-0.5_dp)*hy
                        rhs = cell_moments(x,y,hx,hy,nodes(:12),quad(:12),xobs)
                        do a = 1, 4
                            rhs(a) = (rhs(a)-dot_product(t(:a-1,a),rhs(:a-1)))/t(a,a)
                        end do
                        temp = matmul(cols,rhs)
                        do a = 1, 4
                            do b = 1, 4
                                s = count_sites+4*(a-1)+b
                                px(s) = x+real(z(a),dp)*hx/2
                                py(s) = y+real(z(b),dp)*hy/2
                                w(s) = temp(4*(a-1)+b)
                                region(s) = p
                            end do
                        end do
                        count_sites = count_sites+16
                    end do
                end do
            end do
            call require(count_sites == size(w),'SiC site count')
            bias = -truth(2)
            v = 0.0_dp
            within = 0.0_dp
            do i = 1, count_sites
                if (any(px(i)>=rect(1,:) .and. px(i)<=rect(2,:) .and. py(i)>=rect(3,:) .and. py(i)<=rect(4,:))) then
                    bias = bias+w(i)
                end if
                do j = 1, count_sites
                    term = sigma**2*w(i)*w(j)*exp(-((px(i)-px(j))**2+(py(i)-py(j))**2)/(2*nominal_length**2))
                    v = v+term
                    if (region(i) == region(j)) within = within+term
                end do
            end do
            print '(a,i2,4es24.15)', 'SiC, regions, bias, variance, MSE, within: ',regions,bias,v,v+bias**2,within
            call check(bias,expected(1,design),3e-15_dp,'SiC bias')
            call check(v,expected(2,design),3e-15_dp,'SiC total variance')
            call check(within,expected(3,design),3e-15_dp,'SiC within-patch variance')
        end do
    end subroutine

    real(dp) function uniform(state)
        ! L'Ecuyer's MRG32k3a, using two third-order recurrences. int64 contains all products.
        integer(int64), intent(inout) :: state(6)
        integer(int64), parameter :: m1 = 4294967087_int64, m2 = 4294944443_int64
        integer(int64) :: p1, p2, difference

        p1 = modulo(1403580_int64*state(2)-810728_int64*state(1),m1)
        p2 = modulo(527612_int64*state(6)-1370589_int64*state(4),m2)
        state = [state(2),state(3),p1,state(5),state(6),p2]
        difference = p1-p2
        if (difference <= 0) difference = difference+m1
        uniform = real(difference,dp)/real(m1+1,dp)
    end function

    subroutine check_fig2()
        integer, parameter :: repetitions = 5000
        integer(int64), parameter :: seed = 20261214_int64
        real(dp), parameter :: expected(4) = [0.993329628674_dp,0.977481834407_dp,1.011889466801_dp,1.031294129596_dp]
        real(dp), allocatable :: w(:,:)
        real(dp) :: analytic, estimate, sample, mean, sum_squares, shift, radial, angle, u, ratio
        integer(int64) :: state(6)
        integer :: g,n,i,j,r

        state = seed
        print '(a,i0,a)', 'Independent MRG32k3a, Box-Muller normals, all six initial state components ',seed, &
                          '; 5000 repetitions, y index fastest'
        print '(a)', 'cells  analytic_variance  sample_variance  sample_over_analytic'
        do g = 1, size(grids)
            n = grids(g)
            w = bilinear_weights(n,n/2,ols_rows,ols_rows)
            analytic = sigma**2*sum(w*w)
            mean = 0.0_dp
            sum_squares = 0.0_dp
            do r = 1, repetitions
                sample = 0.0_dp
                do i = 1, size(w,1)
                    do j = 1, size(w,2), 2
                        u = uniform(state)
                        radial = sqrt(-2*log(u))
                        angle = 2*pi*uniform(state)
                        sample = sample+radial*(w(i,j)*cos(angle)+w(i,j+1)*sin(angle))
                    end do
                end do
                sample = sigma*sample
                shift = sample-mean
                mean = mean+shift/r
                sum_squares = sum_squares+shift*(sample-mean)
            end do
            estimate = sum_squares/(repetitions-1)
            ratio = estimate/analytic
            print '(i5,3es24.15)', n*n/2,analytic,estimate,ratio
            ! Check reproducibility of the specified stream separately from its sampling error.
            call check(ratio,expected(g),5e-10_dp,'Reproducibility of the independent simulation')
        end do
    end subroutine
end program
