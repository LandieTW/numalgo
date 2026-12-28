! SLAE - Solution of Linear Algebraic Equations 
!
!
!
!

module cholesky

    implicit none
    private
    public :: cholesky_decomposition, cholesky_solver

contains

    ! Given a positive-definite symmetric matrix A(1:n, 1:n), with physical
    ! dimension np, constructs its Cholesky decomposition, A = L.L^T
    ! On input, only the upper triangle needs to be given, and it is not modified.
    ! The Cholesky factor L is returned in the lower triangle of a, except for its
    ! diagonal elements which are returned in p(1: n)
    subroutine cholesky_decomposition(a, n, np, p)
    
        implicit none

        integer, parameter :: dp = KIND(1.0d0)

        integer, intent(in) :: n, np
        
        real(dp), intent(inout) :: a(np, np)

        real(dp), intent(out) :: p(n)

        integer :: i, j, k
        real(dp) :: sum

        do i = 1, n
            do j = i, n
                sum = a(i, j)
                do k = i - 1, 1, -1
                    sum = sum - a(i, k) * a(j, k)
                end do

                if (i == j) then
                    if (sum <= 0.0_dp) then
                        error stop 'matrix is not positive definite'
                    end if
                    p(i) = sqrt(sum)
                else
                    a(j, i) = sum / p(i)
                end if
            end do
        end do

    end subroutine cholesky_decomposition


    ! Solves the set of n linear equations A.x = b where 'a' is a
    ! positive-definite symmetric matrix with physical dimension 'np'.
    ! 'a' and 'p' are input as the output of the routine cholesky_decomposition
    ! Only the lower triangle of 'a' is accessed.
    ! b(1: n) is input as the right-hand side vector.
    ! The solution vector is returned in x(1: n).
    ! 'a', 'n', 'np' and 'p' are not modified and can be left in place for
    ! successive calls with different right-hand sides 'b'.
    ! 'b' is not modified unless you identify 'b' and 'x' in the calling sequence
    subroutine cholesky_solver(a, n, np, p, b, x)

        implicit none

        integer, parameter :: dp = KIND(1.0d0)

        integer, intent(in) :: n, np
        real(dp), intent(in) :: a(np, np), p(n), b(n)

        real(dp), intent(out) :: x(n)

        integer :: i, k
        real(dp) :: sum

        do i = 1, n
            sum = b(i)
            do k = i - 1, 1, -1
                sum = sum - a(i, k) * x(k)
            end do
            x(i) = sum / p(i)
        end do

        do i = n, 1, -1
            sum = x(i)
            do k = i + 1, n
                sum = sum - a(k, i) * x(k)
            end do
            x(i) = sum / p(i)
        end do

    end subroutine cholesky_solver

end module cholesky