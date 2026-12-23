! Numerical primitives for the two independent Appendix D evaluations.
module verification_math
    use iso_fortran_env, only: real64, real128
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    public :: dp, qp, pi, z, require, check, gauss, gauss_quad, midpoint, kernel, closed_rows, solve
    integer, parameter :: dp = real64, qp = real128
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(qp), parameter :: z(4) = [-0.75_qp, -0.25_qp, 0.25_qp, 0.75_qp]
contains
    subroutine require(condition, label)
        logical, intent(in) :: condition
        character(*), intent(in) :: label
        if (.not. condition) error stop label
    end subroutine

    subroutine check(actual, expected, tolerance, label)
        real(dp), intent(in) :: actual, expected, tolerance
        character(*), intent(in) :: label
        if (.not. ieee_is_finite(actual) .or. abs(actual-expected) > tolerance) then
            print '(a,3es24.14)', label//': computed, expected, tolerance = ', actual, expected, tolerance
            error stop 1
        end if
    end subroutine

    subroutine gauss(n, x, w)
        integer, intent(in) :: n
        real(dp), intent(out) :: x(n), w(n)
        real(qp) :: nodes(n), weights(n)

        call gauss_quad(n,nodes,weights)
        x = real(nodes,dp)
        w = real(weights,dp)
    end subroutine

    subroutine gauss_quad(n, x, w)
        integer, intent(in) :: n
        real(qp), intent(out) :: x(n), w(n)
        real(qp) :: t, p, p_old, p_prev, derivative, step
        integer :: i, j, iteration

        do i = 1, (n+1)/2
            t = cos(acos(-1.0_qp)*(real(i,qp)-0.25_qp)/(real(n,qp)+0.5_qp))
            do iteration = 1, 30
                p = 1.0_qp
                p_old = 0.0_qp
                do j = 1, n
                    p_prev = p_old
                    p_old = p
                    p = ((2*j-1)*t*p_old-(j-1)*p_prev)/j
                end do
                derivative = n*(p_old-t*p)/(1-t*t)
                step = p/derivative
                if (abs(step) <= 4*epsilon(t)) exit
                t = t-step
            end do
            call require(iteration <= 30, 'Gauss-Legendre root iteration failed')
            x(i) = -t
            x(n+1-i) = t
            w(i) = 2/((1-t*t)*derivative**2)
            w(n+1-i) = w(i)
        end do
        if (mod(n,2) == 1) x((n+1)/2) = 0.0_qp
        call require(abs(sum(w)-2) < 100*epsilon(t), 'Gauss-Legendre weights must sum to 2')
    end subroutine

    pure elemental real(dp) function midpoint(i, n, span) result(x)
        integer, intent(in) :: i, n
        real(dp), intent(in) :: span
        x = ((real(i,dp)-0.5_dp)/n-0.5_dp)*span
    end function

    pure elemental real(dp) function kernel(x, y, observer) result(k)
        real(dp), intent(in) :: x, y, observer
        real(dp) :: radius, u

        radius = sqrt((x-observer)**2 + y*y + 0.25_dp)
        u = radius/(2*sqrt(10.0_dp))
        k = (10*(erf(u)-2*u*exp(-u*u)/sqrt(pi)) + radius**2*erfc(u)/2)/(4*pi*radius**3)
    end function

    pure function closed_rows(width, length) result(rows)
        real(qp), intent(in) :: width, length
        real(qp) :: rows(4,2), a, c, r1, r2, r3, u

        u = ((width/4)/length)**2/2
        r1 = exp(-u)
        r2 = exp(-4*u)
        r3 = exp(-9*u)
        a = (1-r2)/(2*(2+r3-r1-2*r2))
        c = (6-8*r1+2*r2)/(10-15*r1+6*r2-r3)
        rows(:,1) = [a, 0.5_qp-a, 0.5_qp-a, a]
        rows(:,2) = [-c, 3*c-2, 2-3*c, c]
    end function

    function solve(a, b) result(x)
        real(qp), intent(in) :: a(:,:), b(:,:)
        real(qp) :: x(size(b,1),size(b,2)), augmented(size(a,1),size(a,2)+size(b,2))
        real(qp) :: row(size(a,2)+size(b,2)), factor
        integer :: i, k, p, n

        n = size(a,1)
        augmented(:,:n) = a
        augmented(:,n+1:) = b
        do k = 1, n
            p = k-1+maxloc(abs(augmented(k:n,k)),dim=1)
            call require(abs(augmented(p,k)) > tiny(1.0_qp), 'Singular system in partial-pivot elimination')
            row = augmented(k,:)
            augmented(k,:) = augmented(p,:)
            augmented(p,:) = row
            do i = k+1, n
                factor = augmented(i,k)/augmented(k,k)
                augmented(i,k+1:) = augmented(i,k+1:)-factor*augmented(k,k+1:)
            end do
        end do
        do i = n, 1, -1
            x(i,:) = (augmented(i,n+1:)-matmul(augmented(i,i+1:n),x(i+1:n,:)))/augmented(i,i)
        end do
    end function
end module
