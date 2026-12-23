program thermal_deficit_analysis
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none

    integer, parameter :: qp = selected_real_kind(30)
    integer, parameter :: m = 4
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: z95 = 1.9599639845400536_dp
    real(dp), parameter :: sites(m) = [-0.75_dp, -0.25_dp, 0.25_dp, 0.75_dp]
    real(dp), parameter :: etas(6) = [0.0_dp, 0.001_dp, 0.01_dp, 0.1_dp, 0.2_dp, 1.0_dp]
    real(dp), parameter :: sigmas(2) = [0.4_dp, 0.408_dp]
    integer, parameter :: figure_grids(4) = [8, 16, 32, 64]
    integer, parameter :: pcb_nx(2) = [23, 30], pcb_ny(2) = [12, 15]
    character(3), parameter :: methods(2) = ['OLS', 'Q  ']
    character(*), parameter :: joint_header = &
        'method,min_weight,nominal_sd,U_squared,U,U_over_nominal_sd,B,additive_half_width,calibrated_half_width'
    character(*), parameter :: pcb_header = &
        'method,sites_per_map,sigma,abs_mean,sd,B,calibrated_cutoff,additive_power,calibrated_power'
    real(dp) :: panel_a(3,4), panel_b(3,6), first_a(3,4), first_b(3,6)
    real(dp) :: joint(8,2), joint_check(8,2), joint_refined(8,2), caps(2)
    real(dp) :: pcb(7,2,2,2), pcb_check(7,2,2,2), amplitudes(2)
    integer :: i, j, k, unit

    call read_pair('caps.dat', caps)
    call read_pair('pcb_amplitudes.dat', amplitudes)

    call figure4(6, 80, first_a, first_b)
    call figure4(12, 100, panel_a, panel_b)
    if (any(abs(panel_a - first_a) > 1.0e-12_dp + 1.0e-9_dp * abs(first_a)) .or. &
        any(abs(panel_b - first_b) > 1.0e-12_dp + 1.0e-9_dp * abs(first_b))) &
        error stop 'Figure 4 quadrature-order check failed.'

    call joint_example(12, 14, joint)
    call joint_example(6, 20, joint_check)
    if (any(abs(joint - joint_check) > 1.0e-12_dp + 2.0e-5_dp * abs(joint_check))) &
        error stop 'Joint example quadrature-order check failed.'
    joint_refined = joint
    do i = 1, 2
        call joint_widths(caps(i), joint_refined(:,i))
    end do

    call check_amplitudes(100, amplitudes)
    call check_amplitudes(80, amplitudes)
    call pcb_example(12, 14, amplitudes, pcb)
    call pcb_example(6, 20, amplitudes, pcb_check)
    if (any(abs(pcb - pcb_check) > 1.0e-12_dp + 2.0e-5_dp * abs(pcb_check))) &
        error stop 'PCB quadrature-order check failed.'

    print '(a)', 'Floating-point numerical evaluations without guaranteed quadrature or rounding allowances.'
    print '(a)', 'The refined joint example uses the externally enclosed bias caps in caps.dat.'
    print '(a)', 'Figure 4(a): nx ny variance relative_variance cross_cell_share'
    open(newunit=unit, file='figure4a.csv', status='replace', action='write')
    write(unit, '(a)') 'nx,ny,variance,relative_variance,cross_cell_share'
    do i = 1, size(figure_grids)
        write(unit, '(i0,",",i0,3(",",g0.17))') figure_grids(i), figure_grids(i)/2, panel_a(:,i)
        print '(i0,1x,i0,3(1x,g0.12))', figure_grids(i), figure_grids(i)/2, panel_a(:,i)
    end do
    close(unit)
    print '(a)', 'Figure 4(b): eta mse_ratio absolute_weight_sum'
    open(newunit=unit, file='figure4b.csv', status='replace', action='write')
    write(unit, '(a)') 'eta,mse_ratio,absolute_weight_sum'
    do i = 1, size(etas)
        write(unit, '(g0.17,2(",",g0.17))') panel_b(:,i)
        print '(g0.12,2(1x,g0.12))', panel_b(:,i)
    end do
    close(unit)
    print '(a)', 'Figure 4 data written to figure4a.csv and figure4b.csv.'

    print '(a)', 'Joint example (16,4,4), F=8, sigma=0.1, lengths in [0.175,0.325] on both axes'
    call write_joint('joint.csv', joint)
    print '(a)', 'Joint example with enclosed caps'
    call write_joint('joint_refined.csv', joint_refined)
    print '(a)', 'PCB displaced alternative, independent errors and maps, F=14'
    print '(a)', 'method sites_per_map sigma abs_mean sd B calibrated_cutoff additive_power calibrated_power'
    open(newunit=unit, file='pcb.csv', status='replace', action='write')
    write(unit, '(a)') pcb_header
    do i = 1, size(pcb_nx)
        do j = 1, size(methods)
            do k = 1, size(sigmas)
                write(unit, '(a,",",i0,7(",",g0.17))') trim(methods(j)), m*m*pcb_nx(i)*pcb_ny(i), pcb(:,k,j,i)
                print '(a,1x,i0,7(1x,g0.12))', trim(methods(j)), m*m*pcb_nx(i)*pcb_ny(i), pcb(:,k,j,i)
            end do
        end do
    end do
    close(unit)

    call pcb_margins(pcb,amplitudes)
    call fixed_gls_check()
    print '(a)', 'Quadrature-order and calibration checks passed.'

contains

    subroutine read_pair(filename, values)
        character(*), intent(in) :: filename
        real(dp), intent(out) :: values(2)
        integer :: file_unit, status_code

        open(newunit=file_unit, file=filename, status='old', action='read', iostat=status_code)
        if (status_code /= 0) error stop 'Cannot open '//filename
        values = 0
        read(file_unit, *, iostat=status_code) values
        close(file_unit)
        if (status_code /= 0) error stop 'Expected two values in '//filename
        if (any(.not. ieee_is_finite(values)) .or. any(values <= 0)) &
            error stop 'Expected two positive finite values in '//filename
    end subroutine read_pair

    subroutine gauss_legendre(nodes, weights)
        real(dp), intent(out) :: nodes(:), weights(:)
        real(dp) :: x, last, previous, current, derivative, update
        integer :: order, root, iteration, n

        order = size(nodes)
        do root = 1, (order + 1)/2
            x = cos(pi*(root - 0.25_dp)/(order + 0.5_dp))
            do iteration = 1, 30
                previous = 0
                current = 1
                do n = 1, order
                    last = previous
                    previous = current
                    current = ((2*n - 1)*x*previous - (n - 1)*last)/n
                end do
                derivative = order*(previous - x*current)/(1 - x*x)
                update = current/derivative
                if (abs(update) <= epsilon(x)) exit
                x = x - update
            end do
            if (iteration > 30) error stop 'Gauss-Legendre node did not converge.'
            if (2*root == order + 1) x = 0
            nodes(root) = -x
            nodes(order + 1 - root) = x
            weights(root) = 2/((1 - x*x)*derivative**2)
            weights(order + 1 - root) = weights(root)
        end do
        if (abs(sum(weights) - 2) > 1.0e-13_dp) error stop 'Invalid Gauss-Legendre weight sum.'
    end subroutine gauss_legendre

    pure function midpoints(count, span) result(x)
        integer, intent(in) :: count
        real(dp), intent(in) :: span
        real(dp) :: x(count)
        integer :: p

        x = [(((p - 0.5_dp)/count - 0.5_dp)*span, p=1,count)]
    end function midpoints

    elemental real(dp) function kernel(x, y)
        real(dp), intent(in) :: x, y
        real(dp) :: r, v, transient

        r = sqrt((x - 0.5_dp)**2 + y**2 + 0.25_dp)
        v = r/(2*sqrt(10.0_dp))
        transient = erf(v) - 2*v/sqrt(pi)*exp(-v*v)
        kernel = (10*transient + r*r/2*erfc(v))/(4*pi*r**3)
    end function kernel

    function kernel_moments(nx, ny, order) result(moments)
        integer, intent(in) :: nx, ny, order
        real(dp) :: moments(4,nx,ny)
        real(dp) :: x(nx), y(ny), nodes(order), weights(order), u, v, weighted, basis(4)
        integer :: a, b, p, q

        call gauss_legendre(nodes, weights)
        x = midpoints(nx, 2.0_dp)
        y = midpoints(ny, 1.0_dp)
        moments = 0
        do b = 1, order
            v = nodes(b)
            do a = 1, order
                u = nodes(a)
                basis = [1.0_dp, u, v, u*v] * weights(a)*weights(b)/(2*nx*ny)
                do q = 1, ny
                    do p = 1, nx
                        weighted = kernel(x(p) + u/nx, y(q) + v/(2*ny))
                        moments(:,p,q) = moments(:,p,q) + weighted*basis
                    end do
                end do
            end do
        end do
    end function kernel_moments

    function gaussian_correlation(x, length) result(corr)
        real(dp), intent(in) :: x(:), length
        real(dp) :: corr(size(x),size(x))
        integer :: p

        do p = 1, size(x)
            corr(:,p) = exp(-0.5_dp*((x - x(p))/length)**2)
        end do
    end function gaussian_correlation

    function gaussian_gls_rows(spacing, length) result(rows)
        real(dp), intent(in) :: spacing, length
        real(dp) :: rows(2,m), g, h
        real(qp) :: exponent, a, b, c

        ! B.10 and B.15 use cancellation-prone differences of exponentials.
        exponent = (real(spacing, qp)/real(length, qp))**2/2
        a = exp(-exponent)
        b = exp(-4*exponent)
        c = exp(-9*exponent)
        g = real((1 - b)/(2*(2 + c - a - 2*b)), dp)
        h = real((6 - 8*a + 2*b)/(10 - 15*a + 6*b - c), dp)
        rows(1,:) = [g, 0.5_dp - g, 0.5_dp - g, g]
        rows(2,:) = [-h, 3*h - 2, 2 - 3*h, h]
    end function gaussian_gls_rows

    function solve_spd(matrix, rhs) result(solved)
        real(dp), intent(in) :: matrix(:,:), rhs(:,:)
        real(dp) :: solved(size(rhs,1),size(rhs,2)), lower(size(matrix,1),size(matrix,2))
        real(dp) :: diagonal
        integer :: n, p, q

        n = size(matrix,1)
        lower = 0
        do p = 1, n
            diagonal = matrix(p,p) - sum(lower(p,:p-1)**2)
            if (diagonal <= 0) error stop 'GLS system lost positive definiteness.'
            lower(p,p) = sqrt(diagonal)
            do q = p + 1, n
                lower(q,p) = (matrix(q,p) - dot_product(lower(q,:p-1), lower(p,:p-1)))/lower(p,p)
            end do
        end do
        do p = 1, n
            solved(p,:) = (rhs(p,:) - matmul(lower(p,:p-1),solved(:p-1,:)))/lower(p,p)
        end do
        do p = n, 1, -1
            solved(p,:) = (solved(p,:) - matmul(lower(p+1:,p),solved(p+1:,:)))/lower(p,p)
        end do
    end function solve_spd

    function bilinear_weights(moments, eta) result(w)
        real(dp), intent(in) :: moments(:,:,:), eta
        real(dp) :: w(m*size(moments,2),m*size(moments,3))
        real(dp) :: rows_x(2,m), rows_y(2,m), coefficients(m*m,4), design(m*m,4)
        real(dp) :: cov_x(m,m), cov_y(m,m), mixed(m*m,m*m), normal_rows(4,m*m)
        real(dp), parameter :: length = 0.25_dp
        integer :: nx, ny, p, q, a, b, c, d, index, index2

        nx = size(moments,2)
        ny = size(moments,3)
        if (eta <= 0) then
            rows_x = gaussian_gls_rows(2.0_dp/(nx*m), length)
            rows_y = gaussian_gls_rows(1.0_dp/(ny*m), length)
            do b = 1, m
                do a = 1, m
                    index = a + (b-1)*m
                    coefficients(index,:) = [rows_x(1,a)*rows_y(1,b), rows_x(2,a)*rows_y(1,b), &
                        rows_x(1,a)*rows_y(2,b), rows_x(2,a)*rows_y(2,b)]
                end do
            end do
        else
            cov_x = gaussian_correlation(sites/nx, length)
            cov_y = gaussian_correlation(sites/(2*ny), length)
            do b = 1, m
                do a = 1, m
                    index = a + (b-1)*m
                    design(index,:) = [1.0_dp, sites(a), sites(b), sites(a)*sites(b)]
                    do d = 1, m
                        do c = 1, m
                            index2 = c + (d-1)*m
                            mixed(index2,index) = (1 - eta)*cov_x(c,a)*cov_y(d,b)
                        end do
                    end do
                    mixed(index,index) = mixed(index,index) + eta
                end do
            end do
            normal_rows = transpose(solve_spd(mixed, design))
            coefficients = transpose(solve_spd(matmul(normal_rows, design), normal_rows))
        end if

        do q = 1, ny
            do p = 1, nx
                w(m*(p-1)+1:m*p,m*(q-1)+1:m*q) = reshape(matmul(coefficients,moments(:,p,q)), [m,m])
            end do
        end do
    end function bilinear_weights

    function neighbor_weights(nx, ny, order) result(w)
        integer, intent(in) :: nx, ny, order
        real(dp) :: w(nx,ny), moments(4,nx,ny), centers(nx,ny), slopes(nx,ny)
        real(dp) :: x(nx), y(ny), face_x(nx-1,ny), face_y(nx,ny-1)
        integer :: q

        moments = kernel_moments(nx, ny, order)
        x = midpoints(nx, 2.0_dp)
        y = midpoints(ny, 1.0_dp)
        do q = 1, ny
            centers(:,q) = kernel(x, y(q)) / (16*nx*ny)
        end do

        ! Shared secants in (84). Endpoint cells use a one-sided slope.
        w = moments(1,:,:)
        slopes = moments(2,:,:)/4
        face_x = slopes(2:,:) + slopes(:nx-1,:) + centers(:nx-1,:) - centers(2:,:)
        face_x(1,:) = face_x(1,:) + slopes(1,:) - centers(1,:)
        face_x(nx-1,:) = face_x(nx-1,:) + slopes(nx,:) + centers(nx,:)
        w(2:,:) = w(2:,:) + face_x
        w(:nx-1,:) = w(:nx-1,:) - face_x

        slopes = moments(3,:,:)/4
        face_y = slopes(:,2:) + slopes(:,:ny-1) + centers(:,:ny-1) - centers(:,2:)
        face_y(:,1) = face_y(:,1) + slopes(:,1) - centers(:,1)
        face_y(:,ny-1) = face_y(:,ny-1) + slopes(:,ny) + centers(:,ny)
        w(:,2:) = w(:,2:) + face_y
        w(:,:ny-1) = w(:,:ny-1) - face_y
    end function neighbor_weights

    real(dp) function variance(w, length, eta, within_cells)
        real(dp), intent(in) :: w(:,:), length, eta
        logical, intent(in), optional :: within_cells
        real(dp) :: corr_x(size(w,1),size(w,1)), corr_y(size(w,2),size(w,2)), spatial
        integer :: nx, ny, p

        if (eta >= 1) then
            variance = 0.01_dp*sum(w**2)
            return
        end if
        nx = size(w,1)
        ny = size(w,2)
        corr_x = gaussian_correlation(midpoints(nx, 2.0_dp), length)
        corr_y = gaussian_correlation(midpoints(ny, 1.0_dp), length)
        if (present(within_cells)) then
            if (within_cells) then
                do p = 1, nx, m
                    corr_x(:p-1,p:p+m-1) = 0
                    corr_x(p+m:,p:p+m-1) = 0
                end do
                do p = 1, ny, m
                    corr_y(:p-1,p:p+m-1) = 0
                    corr_y(p+m:,p:p+m-1) = 0
                end do
            end if
        end if
        ! MATMUL may round the correlations of sign-changing GLS weights
        ! differently from a dense 2-D covariance product.
        spatial = sum(w*matmul(matmul(corr_x,w),corr_y))
        variance = 0.01_dp*((1 - eta)*spatial + eta*sum(w**2))
    end function variance

    real(dp) function projection_bound(moments, curvature, order) result(bound)
        real(dp), intent(in) :: moments(:,:,:), curvature
        integer, intent(in) :: order
        real(dp) :: c0(size(moments,2),size(moments,3)), cx(size(moments,2),size(moments,3))
        real(dp) :: cy(size(moments,2),size(moments,3)), cxy(size(moments,2),size(moments,3))
        real(dp) :: x(size(moments,2)), y(size(moments,3)), h_max(size(moments,2),size(moments,3))
        real(dp) :: nodes(order), weights(order), split(2*order), split_weights(2*order)
        real(dp) :: hx, hy, sx, sy, area, slope, midpoint_term, residual_term, residual, dx, dy, u, v
        integer :: a, b, q, nx, ny

        nx = size(moments,2)
        ny = size(moments,3)
        hx = 2.0_dp/nx
        hy = 1.0_dp/ny
        sx = hx/m
        sy = hy/m
        area = hx*hy
        c0 = moments(1,:,:)/area
        cx = 3*moments(2,:,:)/area
        cy = 3*moments(3,:,:)/area
        cxy = 9*moments(4,:,:)/area
        slope = (hx + hy)*sum(abs(1 + sites/(sum(sites**2)/m)))/m
        h_max = abs(c0) + abs(cx) + abs(cy) + abs(cxy)
        midpoint_term = area*curvature/24 * sum( &
            sx**2*(h_max + 4*slope/hx*(abs(cx) + abs(cxy))) + &
            sy**2*(h_max + 4*slope/hy*(abs(cy) + abs(cxy))))

        ! Split at each centre line for the absolute-coordinate factors in D_C.
        call gauss_legendre(nodes, weights)
        split = [(nodes - 1)/2, (nodes + 1)/2]
        split_weights = [weights/2, weights/2]
        x = midpoints(nx, 2.0_dp)
        y = midpoints(ny, 1.0_dp)
        residual_term = 0
        do b = 1, 2*order
            v = split(b)
            dy = hy*v/2
            do a = 1, 2*order
                u = split(a)
                dx = hx*u/2
                residual = 0
                do q = 1, ny
                    residual = residual + sum(abs(kernel(x + dx, y(q) + dy) - &
                        (c0(:,q) + cx(:,q)*u + cy(:,q)*v + cxy(:,q)*u*v)))
                end do
                residual_term = residual_term + split_weights(a)*split_weights(b)*(abs(dx) + abs(dy))**2*residual
            end do
        end do
        bound = curvature*area/8*residual_term + midpoint_term
    end function projection_bound

    real(dp) function neighbor_bound(nx, ny, curvature) result(bound)
        integer, intent(in) :: nx, ny
        real(dp), intent(in) :: curvature
        real(dp) :: sx, sy, x(nx), y(ny), center(nx,ny), high(nx), low(nx)
        real(dp) :: rho, variation_x, variation_y, spacing_squared
        integer :: q

        sx = 2.0_dp/nx
        sy = 1.0_dp/ny
        x = midpoints(nx, 2.0_dp)
        y = midpoints(ny, 1.0_dp)
        rho = 0
        do q = 1, ny
            center(:,q) = kernel(x, y(q))
            high = kernel(min(max(0.5_dp, x - sx/2), x + sx/2), min(max(0.0_dp, y(q) - sy/2), y(q) + sy/2))
            low = kernel(0.5_dp + abs(x - 0.5_dp) + sx/2, abs(y(q)) + sy/2)
            rho = rho + sum(max(high - center(:,q), center(:,q) - low))
        end do
        variation_x = sum(center(1,:) + center(nx,:)) + sum(abs(center(2:,:) - center(:nx-1,:)))
        variation_y = sum(center(:,1) + center(:,ny)) + sum(abs(center(:,2:) - center(:,:ny-1)))
        spacing_squared = sx*sx + sy*sy
        bound = curvature*sx*sy*(spacing_squared/32*sum(center) + &
            (spacing_squared/6 + sx*sy/16)*rho + (sx + sy)/32*(sx*variation_x + sy*variation_y))
    end function neighbor_bound

    elemental real(dp) function gaussian_profile(x, y)
        real(dp), intent(in) :: x, y
        gaussian_profile = exp(-4*(x*x + y*y))
    end function gaussian_profile

    elemental real(dp) function wider_profile(x, y, shift)
        real(dp), intent(in) :: x, y, shift
        wider_profile = exp(-((x - shift)**2 + y*y)/0.55_dp**2)
    end function wider_profile

    real(dp) function two_sided_tail(cutoff, shift)
        real(dp), intent(in) :: cutoff, shift
        real(dp), parameter :: scale = sqrt(2.0_dp)
        two_sided_tail = (erfc((cutoff - shift)/scale) + erfc((cutoff + shift)/scale))/2
    end function two_sided_tail

    real(dp) function calibrated_cutoff(bias_ratio) result(upper)
        real(dp), intent(in) :: bias_ratio
        real(dp) :: lower, midpoint
        integer :: iteration

        lower = bias_ratio
        upper = z95 + bias_ratio
        do iteration = 1, 60
            midpoint = (lower + upper)/2
            if (two_sided_tail(midpoint, bias_ratio) > 0.05_dp) then
                lower = midpoint
            else
                upper = midpoint
            end if
        end do
        if (abs(two_sided_tail(upper, bias_ratio) - 0.05_dp) > 2.0e-15_dp) &
            error stop 'Gaussian tail calibration check failed.'
    end function calibrated_cutoff

    subroutine figure4(order, reference_order, a, b)
        integer, intent(in) :: order, reference_order
        real(dp), intent(out) :: a(3,4), b(3,6)
        real(dp), allocatable :: w(:,:), ols(:,:)
        real(dp) :: moments(4,16,4), samples(64,16), x(64), y(16)
        real(dp) :: nodes(reference_order), quad(reference_order), truth, length, full, within, mse_ols, mse_gls
        integer :: p, q, nx, ny

        do p = 1, size(figure_grids)
            nx = figure_grids(p)
            ny = nx/2
            w = bilinear_weights(kernel_moments(nx, ny, order), 1.0_dp)
            length = sqrt(2.0_dp/nx)/4
            full = variance(w, length, 0.0_dp)
            within = variance(w, length, 0.0_dp, within_cells=.true.)
            a(1,p) = full
            a(2,p) = full/a(1,1)
            a(3,p) = 1 - within/full
        end do

        call gauss_legendre(nodes, quad)
        truth = 0
        do q = 1, reference_order
            truth = truth + 0.5_dp*quad(q)*sum(quad*kernel(nodes, nodes(q)/2)*gaussian_profile(nodes, nodes(q)/2))
        end do
        moments = kernel_moments(16, 4, order)
        ols = bilinear_weights(moments, 1.0_dp)
        x = midpoints(64, 2.0_dp)
        y = midpoints(16, 1.0_dp)
        do q = 1, size(y)
            samples(:,q) = gaussian_profile(x, y(q))
        end do
        do p = 1, size(etas)
            w = bilinear_weights(moments, etas(p))
            mse_ols = (sum(ols*samples) - truth)**2 + variance(ols, 0.25_dp, etas(p))
            mse_gls = (sum(w*samples) - truth)**2 + variance(w, 0.25_dp, etas(p))
            b(:,p) = [etas(p), mse_gls/mse_ols, sum(abs(w))]
        end do
    end subroutine figure4

    subroutine joint_example(order, projection_order, results)
        integer, intent(in) :: order, projection_order
        real(dp), intent(out) :: results(8,2)
        real(dp) :: moments(4,16,4), w(64,16), bound, nominal, upper
        integer :: method

        moments = kernel_moments(16, 4, order)
        do method = 1, size(methods)
            if (method == 1) then
                w = bilinear_weights(moments, 1.0_dp)
                bound = projection_bound(moments, 8.0_dp, projection_order)
            else
                w = neighbor_weights(64, 16, order)
                bound = neighbor_bound(64, 16, 8.0_dp)
            end if

            if (minval(w) <= 0) error stop 'Positive weights are required for the corner variance calculation.'
            nominal = sqrt(variance(w, 0.25_dp, 0.0_dp))
            ! Each covariance term increases with length for positive weights.
            upper = variance(w, 0.325_dp, 0.0_dp)
            results(1:5,method) = [minval(w), nominal, upper, sqrt(upper), sqrt(upper)/nominal]
            call joint_widths(bound, results(:,method))
        end do
    end subroutine joint_example

    subroutine joint_widths(bound, row)
        real(dp), intent(in) :: bound
        real(dp), intent(inout) :: row(8)

        row(6) = bound
        row(7) = z95*row(4) + bound
        row(8) = row(4)*calibrated_cutoff(bound/row(4))
    end subroutine joint_widths

    subroutine write_joint(filename, results)
        character(*), intent(in) :: filename
        real(dp), intent(in) :: results(8,2)
        integer :: file_unit, method

        print '(a)', 'method min_weight nominal_sd U_squared U U_over_nominal_sd B additive_half_width calibrated_half_width'
        open(newunit=file_unit, file=filename, status='replace', action='write')
        write(file_unit, '(a)') joint_header
        do method = 1, size(methods)
            write(file_unit,'(a,8(",",g0.17))') trim(methods(method)), results(:,method)
            print '(a,8(1x,g0.12))', trim(methods(method)), results(:,method)
        end do
        close(file_unit)
    end subroutine write_joint

    subroutine check_amplitudes(order, supplied)
        integer, intent(in) :: order
        real(dp), intent(in) :: supplied(2)
        real(dp) :: nodes(order), weights(order), steady(order), a, b, c, y
        integer :: q

        call gauss_legendre(nodes, weights)
        a = 0
        b = 0
        c = 0
        do q = 1, order
            y = nodes(q)/2
            steady = weights*weights(q)/((nodes - 0.5_dp)**2 + y*y + 0.25_dp)**1.5_dp
            a = a + sum(steady*gaussian_profile(nodes, y))
            b = b + sum(steady*wider_profile(nodes, y, 0.0_dp))
            c = c + sum(steady*wider_profile(nodes, y, 0.1_dp))
        end do
        if (any(abs([a/b, a/c] - supplied) > 5.0e-14_dp)) &
            error stop 'PCB amplitudes disagree with independent quadrature.'
        print '(a,i0,a,2(1x,g0.17))', 'PCB steady amplitudes by order ', order, ' quadrature', a/b, a/c
    end subroutine check_amplitudes

    subroutine pcb_example(order, projection_order, supplied, results)
        integer, intent(in) :: order, projection_order
        real(dp), intent(in) :: supplied(2)
        real(dp), intent(out) :: results(7,2,2,2)
        real(dp), allocatable :: x(:), y(:), contrast(:,:), moments(:,:,:), w(:,:)
        real(dp) :: bound, mean, sd, ratio, cutoff, ss
        integer :: design, method, noise, nx, ny, q

        do design = 1, size(pcb_nx)
            nx = m*pcb_nx(design)
            ny = m*pcb_ny(design)
            x = midpoints(nx, 2.0_dp)
            y = midpoints(ny, 1.0_dp)
            allocate(contrast(nx,ny))
            do q = 1, ny
                contrast(:,q) = gaussian_profile(x, y(q)) - supplied(2)*wider_profile(x, y(q), 0.1_dp)
            end do
            moments = kernel_moments(pcb_nx(design), pcb_ny(design), order)
            do method = 1, size(methods)
                if (method == 1) then
                    w = bilinear_weights(moments, 1.0_dp)
                    bound = projection_bound(moments, 14.0_dp, projection_order)
                else
                    w = neighbor_weights(nx, ny, order)
                    bound = neighbor_bound(nx, ny, 14.0_dp)
                end if
                mean = abs(sum(w*contrast))
                ss = sqrt(2*sum(w**2))
                do noise = 1, size(sigmas)
                    sd = sigmas(noise)*ss
                    ratio = bound/sd
                    cutoff = calibrated_cutoff(ratio)
                    results(:,noise,method,design) = [sigmas(noise), mean, sd, bound, cutoff, &
                        two_sided_tail(z95 + ratio, mean/sd), two_sided_tail(cutoff, mean/sd)]
                end do
            end do
            deallocate(contrast)
        end do
    end subroutine pcb_example

    ! Invert the displaced-alternative power as sigma varies. The contrast,
    ! sampling weights and curvature allowance stay fixed. Both map standard
    ! deviations change together. Recalibrate the two-sided cutoff at each trial.
    real(dp) function power_at_sigma(row,sigma,rule) result(probability)
        real(dp), intent(in) :: row(7), sigma
        integer, intent(in) :: rule
        real(dp) :: sd, r, c
        sd = row(3)*(sigma/row(1))
        r = row(4)/sd
        if (rule == 1) then
            c = z95 + r
        else
            c = calibrated_cutoff(r)
        end if
        probability = two_sided_tail(c,row(2)/sd)
    end function power_at_sigma

    real(dp) function sigma_crossing(row,target,rule) result(root)
        real(dp), intent(in) :: row(7), target
        integer, intent(in) :: rule
        real(dp) :: lo, hi, mid, probability
        integer :: step
        lo=0.36_dp
        hi=0.44_dp
        if (power_at_sigma(row,lo,rule)<=target .or. power_at_sigma(row,hi,rule)>=target) &
            error stop 'Unbracketed PCB power target'
        do step=1,55
            mid=(lo+hi)/2
            probability=power_at_sigma(row,mid,rule)
            if (probability>target) then
                lo=mid
            else
                hi=mid
            end if
        end do
        root=(lo+hi)/2
        probability=power_at_sigma(row,root,rule)
        if (.not.ieee_is_finite(probability) .or. abs(probability-target)>1.e-12_dp) &
            error stop 'PCB power residual at crossing'
    end function sigma_crossing

    subroutine pcb_margins(base,amp)
        real(dp), intent(in) :: base(7,2,2,2), amp(2)
        real(dp), parameter :: targets(2)=[0.80_dp,0.95_dp]
        real(dp) :: refined(7,2,2,2), roots(2), roots_check(2)
        integer :: u, d, w, rule
        call pcb_example(18,48,amp,refined)
        open(newunit=u,file='pcb_thresholds.csv',status='replace',action='write')
        write(u,'(a)') 'method,sites_per_map,target,additive_sigma,joint_sigma,additive_sigma_refined,joint_sigma_refined'
        do d=1,2
            do w=1,2
                do rule=1,2
                    roots(rule)=sigma_crossing(base(:,1,w,d),targets(d),rule)
                    roots_check(rule)=sigma_crossing(refined(:,1,w,d),targets(d),rule)
                end do
                if (any(abs(roots-roots_check)>3.e-8_dp)) error stop 'PCB crossing sensitive to quadrature'
                write(u,'(a,",",i0,5(",",g0.17))') trim(methods(w)),m*m*pcb_nx(d)*pcb_ny(d),targets(d),roots,roots_check
            end do
        end do
        close(u)
    end subroutine pcb_margins


    subroutine fixed_gls_check()
        real(dp) :: gls(64,16), nominal_width, true_sd, fitted_coverage

        ! Reuse the pure-Gaussian fit and interval with eta=0.001 in the data.
        gls = bilinear_weights(kernel_moments(16, 4, 12), 0.0_dp)
        nominal_width = z95*sqrt(variance(gls, 0.25_dp, 0.0_dp))
        true_sd = sqrt(variance(gls, 0.25_dp, 0.001_dp))
        fitted_coverage = erf(nominal_width/(sqrt(2.0_dp)*true_sd))
        print '(a,1x,g0.17)', 'eta=0.001, fitted coverage with original pure GLS interval', fitted_coverage
        if (abs(fitted_coverage - 0.76854_dp) > 1.0e-5_dp) error stop 'Coverage check failed for fixed GLS weights.'
    end subroutine fixed_gls_check

end program thermal_deficit_analysis
