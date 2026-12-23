! Appendix D.2: compare the closed Gaussian GLS rows with independent bordered solves.
! Use binary128 for coefficients and binary64 for spatial bias calculations.
program gls_precision
    use verification_math
    implicit none
    integer, parameter :: grids(4) = [8,16,32,64]
    real(dp), parameter :: observer = 0.5_dp, omega = 0.5_dp
    real(qp), parameter :: lengths(3) = [0.05_qp,0.25_qp,0.50_qp]
    ! In each column: width/length, the outer intercept weight and positive outer
    ! slope weight from an independent 60-digit solve of the bordered system.
    real(qp), parameter :: references(3,7) = reshape([ &
        5.0_qp,     3.2850413762771701007227313710223e-1_qp, 7.1429674095942135687593789654862e-1_qp, &
        2.5_qp,     6.2436082084102184908848262900210e-1_qp, 1.4201982369009479408026951113299e0_qp, &
        2.0_qp,     8.5874994303946694442129005511380e-1_qp, 1.9861204726031832135929496623331e0_qp, &
        1.0_qp,     2.8502787634409574714508983543738e0_qp,  6.7717117487384490571309143928815e0_qp, &
        0.5_qp,     1.0847996538681475735532707186530e1_qp,  2.5967939038168316782276845042085e1_qp, &
        0.25_qp,    4.2847416424142495678707254394702e1_qp,  1.0276698544807410476676421888458e2_qp, &
        0.125_qp,   1.7084727081140861996319002633342e2_qp,  4.0996674640496372211342986504499e2_qp],[3,7])
    real(qp) :: rows(4,2,2,4), h, checked(4,2)
    character(24) :: label
    integer :: i

    print '(a,i0,a)', 'D.2 coefficient equivalence with binary128 (',precision(1.0_qp),' decimal digits)'
    print '(a)', 'Relative Frobenius difference, nearest-rounded infinity-norm condition estimate, nearest-rounded relative solve diagnostic (internal bound before rounding)'
    do i = 1, size(lengths)
        call check_rows('reference 16 x axis',0.125_qp,lengths(i),checked)
        call check_rows('reference 4 y axis',0.25_qp,lengths(i),checked)
    end do
    do i = 1, size(grids)
        h = 2.0_qp/grids(i)
        write (label,'(a,i0)') 'refinement Nx=',grids(i)
        call check_rows(label,h,0.25_qp,rows(:,:,1,i))
        call check_rows(label,h,0.125_qp,rows(:,:,2,i))
    end do
    call check_biases(real(rows,dp))
contains
    pure real(qp) function inf_norm(a)
        real(qp), intent(in) :: a(:,:)
        inf_norm = maxval(sum(abs(a),dim=2))
    end function

    subroutine check_rows(label, width, length, formula)
        character(*), intent(in) :: label
        real(qp), intent(in) :: width, length
        real(qp), intent(out) :: formula(4,2)
        real(qp) :: system(6,6), eye(6,6), rhs(6,2), solution(6,2), direct(4,2), inverse(6,6)
        real(qp) :: reference_rows(4,2), a, c, relative, scale, inverse_defect, inverse_bound, condition_bound
        real(qp) :: relative_error_bound, inverse_defect_terms(6,6), solve_defect_terms(6,2)
        ! Allow for rounded products and additions in the residual and norm computation.
        real(qp), parameter :: residue_allowance = 64*epsilon(1.0_qp)
        integer :: i,j,k

        formula = closed_rows(width,length)
        system = 0.0_qp
        eye = 0.0_qp
        do i = 1, 6
            eye(i,i) = 1.0_qp
        end do
        do i = 1, 4
            do j = 1, 4
                system(i,j) = exp(-((width*(z(i)-z(j))/2)/length)**2/2)
            end do
        end do
        system(:4,5) = 1
        system(5,:4) = 1
        system(:4,6) = z
        system(6,:4) = z
        rhs = eye(:,5:6)
        solution = solve(system,rhs)
        direct = solution(:4,:)
        scale = sqrt(sum(direct**2))
        relative = sqrt(sum((formula-direct)**2))/scale

        ! Neumann-series bound for the represented bordered matrix A:
        ! if D = ||I - A B||_inf < 1 then ||A^-1||_inf <= ||B||_inf/(1-D).
        inverse = solve(system,eye)
        inverse_defect_terms = abs(eye-matmul(system,inverse)) + &
            residue_allowance*(eye+matmul(abs(system),abs(inverse)))
        inverse_defect = inf_norm(inverse_defect_terms)
        call require(inverse_defect < 1e-20_qp, 'Bordered GLS approximate inverse defect')
        inverse_bound = (1+residue_allowance)*inf_norm(inverse)/(1-inverse_defect)
        condition_bound = (1+residue_allowance)*inf_norm(system)*inverse_bound
        solve_defect_terms = abs(rhs-matmul(system,solution)) + &
            residue_allowance*(abs(rhs)+matmul(abs(system),abs(solution)))
        relative_error_bound = (1+residue_allowance)*inverse_bound*inf_norm(solve_defect_terms)/inf_norm(solution)
        call require(relative_error_bound < 1, 'Bordered GLS solution must admit a relative bound')
        relative_error_bound = (1+residue_allowance)*relative_error_bound/(1-relative_error_bound)

        print '(a24,2(a,f8.5),3es14.4)', label,' h=',width,' ell=',length,relative,condition_bound,relative_error_bound
        call require(relative_error_bound < 1e-21_qp, 'Bordered GLS solution error bound')
        call require(relative < 1e-22_qp, 'Closed and direct GLS rows')
        call require(maxval(abs(sum(formula,dim=1)-[1,0])) < 1e-28_qp, 'Closed GLS intercept reproduction')
        call require(maxval(abs(matmul(z,formula)-[0,1])) < 1e-28_qp, 'Closed GLS slope reproduction')
        call require(maxval(abs(sum(direct,dim=1)-[1,0])) < 1e-28_qp, 'Direct GLS intercept reproduction')
        call require(maxval(abs(matmul(z,direct)-[0,1])) < 1e-28_qp, 'Direct GLS slope reproduction')

        k = minloc(abs(references(1,:)-width/length),dim=1)
        call require(abs(references(1,k)-width/length) < 2*epsilon(width), 'No corresponding decimal reference')
        a = references(2,k)
        c = references(3,k)
        reference_rows(:,1) = [a,0.5_qp-a,0.5_qp-a,a]
        reference_rows(:,2) = [-c,3*c-2,2-3*c,c]
        call require(sqrt(sum((formula-reference_rows)**2))/scale < 1e-22_qp, 'Closed GLS vs decimal reference')
        call require(sqrt(sum((direct-reference_rows)**2))/scale < 1e-22_qp, 'Direct GLS vs decimal reference')
    end subroutine

    pure elemental real(dp) function gaussian(x) result(g)
        real(dp), intent(in) :: x
        g = exp(-(x/omega)**2)
    end function

    pure elemental real(dp) function gaussian_second(x) result(gpp)
        real(dp), intent(in) :: x
        gpp = (4*x*x/omega**4-2/omega**2)*gaussian(x)
    end function

    subroutine continuous_quantities(integral_k, truth, limits, mixed)
        real(dp), intent(out) :: integral_k, truth(3), limits(3), mixed
        real(dp), parameter :: lx = 0.25_dp**2/3, ly = 0.125_dp**2/3
        real(dp) :: nodes(100), weights(100), x,y,k
        integer :: i,j

        call gauss(100,nodes,weights)
        integral_k = 0.0_dp
        truth = 0.0_dp
        limits = 0.0_dp
        do i = 1, 100
            x = nodes(i)
            do j = 1, 100
                y = nodes(j)/2
                k = weights(i)*weights(j)*kernel(x,y,observer)/2
                integral_k = integral_k+k
                truth = truth+k*[x*x,gaussian(x)*gaussian(y),x*x*y*y]
                limits(2) = limits(2)+k*lx*(gaussian_second(x)*gaussian(y)+gaussian(x)*gaussian_second(y) &
                                          +lx*gaussian_second(x)*gaussian_second(y))
                limits(3) = limits(3)+k*(2*lx*y*y+2*ly*x*x)
            end do
        end do
        mixed = 4*lx*ly*integral_k
        limits(1) = 2*lx*integral_k
        limits(3) = limits(3)+mixed
    end subroutine

    function axis_fit(n, span, coefficient, profile) result(fit)
        integer, intent(in) :: n, profile
        real(dp), intent(in) :: span, coefficient(4,2)
        real(dp) :: fit(2,n), x(4), value(4)
        integer :: i

        do i = 1, n
            x = midpoint(i,n,span)+(span/(2*n))*real(z,dp)
            select case (profile)
            case (1)
                value = x*x
            case (2)
                value = gaussian(x)
            case default
                value = 1
            end select
            fit(:,i) = matmul(value,coefficient)
        end do
    end function

    real(dp) function fitted_integral(xfit, yfit, width, order) result(integral)
        real(dp), intent(in) :: xfit(:,:), yfit(:,:), width
        integer, intent(in) :: order
        real(dp) :: nodes(order), weights(order), u(2*order), w(2*order)
        real(dp) :: x,y,xterm,yterm
        integer :: i,j,a,b,nx,ny

        call gauss(order,nodes,weights)
        u = [(nodes-1)/2,(nodes+1)/2]
        w = [weights,weights]/2
        nx = size(xfit,2)
        ny = size(yfit,2)
        integral = 0.0_dp
        do i = 1, nx
            do j = 1, ny
                do a = 1, size(u)
                    x = midpoint(i,nx,2.0_dp)+width*u(a)/2
                    xterm = w(a)*(xfit(1,i)+xfit(2,i)*u(a))
                    do b = 1, size(u)
                        y = midpoint(j,ny,1.0_dp)+width*u(b)/2
                        yterm = w(b)*(yfit(1,j)+yfit(2,j)*u(b))
                        integral = integral+xterm*yterm*kernel(x,y,observer)
                    end do
                end do
            end do
        end do
        integral = integral*width**2/4
    end function

    real(dp) function changing_bias(nx, outer_weight, integral_k) result(bias)
        integer, intent(in) :: nx
        real(dp), intent(in) :: outer_weight, integral_k
        real(dp) :: h, amplitude, t, nodes(20), weights(20), x, y
        integer :: i,j,a,b

        h = 2.0_dp/nx
        amplitude = 2*h*h/(pi*pi)
        call gauss(20,nodes,weights)
        weights = weights*cos(pi*(nodes+1))
        t = 0.0_dp
        do i = 1, nx
            do j = 1, nx/2
                do a = 1, size(nodes)
                    x = midpoint(i,nx,2.0_dp)+h*nodes(a)/2
                    do b = 1, size(nodes)
                        y = midpoint(j,nx/2,1.0_dp)+h*nodes(b)/2
                        t = t+weights(a)*weights(b)*kernel(x,y,observer)
                    end do
                end do
            end do
        end do
        bias = amplitude*(integral_k*(4*outer_weight-1)**2/2-h*h*t/4)
    end function

    subroutine check_biases(coefficient)
        real(dp), intent(in) :: coefficient(4,2,2,4)
        real(dp), parameter :: target(3) = [0.003733_dp,-0.003214_dp,0.0006133_dp]
        real(dp), parameter :: bias_ref(4,4) = reshape([0.003611_dp,-0.003127_dp,0.0005650_dp,0.0614_dp, &
            0.003701_dp,-0.003192_dp,0.0006000_dp,0.2549_dp, 0.003725_dp,-0.003208_dp,0.0006099_dp,1.0293_dp, &
            0.003731_dp,-0.003212_dp,0.0006124_dp,4.1274_dp],[4,4])
        real(dp), parameter :: tolerance(4) = [5e-7_dp,5e-7_dp,5e-8_dp,5e-5_dp]
        integer, parameter :: x_profiles(3) = [1,2,1], y_profiles(3) = [3,2,1], y_length(3) = [1,1,2]
        real(dp) :: integral_k, truth(3), limits(3), mixed, h, estimate, refined
        real(dp) :: max_drift, biases(4,4), distances(3,4)
        real(dp), allocatable :: xfit(:,:), yfit(:,:)
        integer :: i,p,nx,ny

        call continuous_quantities(integral_k,truth,limits,mixed)
        call check(integral_k,0.0895803165535_dp,5e-14_dp,'Integral of the kernel')
        do p = 1, size(limits)
            call check(limits(p),target(p),tolerance(p),'Analytic GLS bias limits')
        end do
        call check(1e4_dp*mixed,0.389_dp,5e-4_dp,'Mixed contribution')

        print '(/a)', 'Bias estimates for Ny=Nx/2, m=4 (double-precision spatial integration)'
        print '(a)', ' Nx             x^2                Gaussian             x^2 y^2           Eq. (B.16)'
        max_drift = 0.0_dp
        do i = 1, size(grids)
            nx = grids(i)
            ny = nx/2
            h = 2.0_dp/nx
            do p = 1, size(truth)
                xfit = axis_fit(nx,2.0_dp,coefficient(:,:,1,i),x_profiles(p))
                yfit = axis_fit(ny,1.0_dp,coefficient(:,:,y_length(p),i),y_profiles(p))
                estimate = fitted_integral(xfit,yfit,h,5)
                refined = fitted_integral(xfit,yfit,h,8)
                max_drift = max(max_drift,abs(estimate-refined))
                biases(p,i) = estimate-truth(p)
            end do
            biases(4,i) = changing_bias(nx,coefficient(1,1,1,i),integral_k)
            print '(i3,4es22.12)', nx,biases(:,i)
            do p = 1, size(tolerance)
                call check(biases(p,i),bias_ref(p,i),tolerance(p),'Finite-grid GLS bias')
            end do
        end do
        distances = abs(biases(:3,:)-spread(limits,dim=2,ncopies=size(grids)))
        call require(all(distances(:,2:) < distances(:,:size(grids)-1)),'Fixed-profile convergence')
        print '(/a)', 'Analytic limits (double-precision spatial integration)'
        print '(a,es22.12)', 'Eq. (82a), x^2       ', limits(1)
        print '(a,es22.12)', 'Eq. (85), Gaussian   ', limits(2)
        print '(a,es22.12)', 'Eq. (85), x^2 y^2    ', limits(3)
        print '(a,es22.12)', 'Eq. (85), mixed term ', mixed
        print '(a,es12.4)', 'Maximum 5-to-8-point shift per axis per quadrant: ',max_drift
        call check(max_drift,0.0_dp,1e-11_dp,'GLS profile quadrature drift')
        print '(a)', 'PASS. Coefficient equivalence, finite-grid values and fixed-profile limits.'
    end subroutine
end program
