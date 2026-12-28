! SLAE - Solution of Linear Algebraic Equations 
!
!
!
!

module qr_routines

    implicit none
    integer, parameter :: dp = KIND(1.0d0)

contains

    ! Applyes Jacobi Rotation in rows i and i + 1
    ! from matrices r and qt
    subroutine rotate(r, qt, n, np, i, a, b)

        implicit none
        
        integer, intent(in) :: n, np, i
        real(dp), intent(in) :: a, b

        real(dp), intent(inout) :: r(np, np), qt(np, np)

        integer :: j
        real(dp) :: c, fact, s, w, y

        if (a == 0.0_dp) then
            c = 0.0_dp
            s = sign(1.0_dp, b)
        else if (abs(a) > abs(b)) then
            fact = b / a
            c = sign(1.0_dp / sqrt(1.0_dp + fact ** 2), a)
            s = fact * c
        else
            fact = a / b
            s = sign(1.0_dp / sqrt(1.0_dp + fact ** 2), b)
            c = fact * s
        end if

        do j = i, n
            y = r(i, j)
            w = r(i + 1, j)
            r(i, j) = c * y - s * w
            r(i + 1, j) = s * y + c * w
        end do

        do j = 1, n
            y = qt(i, j)
            w = qt(i + 1, j)
            qt(i, j) = c * y - s * w
            qt(i + 1, j) = s * y + c * w
        end do

    end subroutine rotate


    ! Constructs the QR decomposition of a(1:n, 1:n) with physical dimension 'np'
    ! The upper triangular matrix R is returned in the upper triangle of a, except
    ! for the diagonal elementos of R which are returned in d(1:n).
    ! The orthogonal matrix Q is represented as a product of n-1 householder
    ! matrices Q_1 ... Q_N-1, where Qj = 1 − uj ⊗ uj / cj.
    ! The ith component of uj is zero for i = 1, ..., j-1 while the nonzero
    ! components are returned in a(i, j) for i = j, ..., n
    ! 'singularity' returns as true if singularity is encountered during the 
    ! decomposition, but the decomposition is still completed in this case.
    subroutine qr_decomposition(a, n, np, c, d, sing)

        implicit none

        integer, intent(in) :: n, np

        real(dp), intent(inout) :: a(np, np)

        real(dp), intent(out) :: c(n), d(n)
        logical, intent(out) :: sing

        integer :: i, j, k
        real(dp) :: scale, sigma, sum, tau

        sing = .FALSE.

        do k = 1, n - 1
            scale = 0.0_dp
            do i = k, n
                scale = MAX(scale, abs(a(i, k)))
            end do

            if (scale == 0.0_dp) then
                sing = .TRUE.
                c(k) = 0.0_dp
                d(k) = 0.0_dp
            else
                do i = k, n
                    a(i, k) = a(i, k) / scale
                end do

                sum = 0.0_dp
                do i = k, n
                    sum = sum + a(i, k) ** 2
                end do

                sigma = sign(sqrt(sum), a(k, k))
                a(k, k) = a(k, k) + sigma

                c(k) = sigma * a(k, k)
                d(k) = -scale * sigma

                do j = k + 1, n
                    sum = 0.0_dp
                    do i = k, n
                        sum = sum + a(i, k) * a(i, j)
                    end do

                    tau = sum / c(k)

                    do i = k, n
                        a(i, j) = a(i, j) - tau * a(j, k)
                    end do
                end do
            end if
        end do

    end subroutine qr_decomposition


    ! Solves the set of n linear equations R.x = b where R is an upper triangular
    ! matrix stored in 'a' and 'd'.
    subroutine r_solver(a, n, np, d, b)
    
        implicit none

        integer, intent(in) :: n, np
        real(dp), intent(in) :: a(np, np), d(n)

        real(dp), intent(inout) :: b(n)

        integer :: i, j
        real(dp) :: sum

        b(n) = b(n) / d(n)
        do i = n - 1, 1, -1
            sum = 0.0_dp
            do j = i + 1, n
                sum = sum + a(i, j) * b(j)
            end do
            b(i) = (b(i) - sum) / d(i)
        end do

    end subroutine r_solver


    ! Solves the set of n linear equations A.x = b, where 'a' is a matrix with
    ! physical dimension 'np'.
    subroutine qr_solver(a, n, np, c, d, b)

        implicit none

        integer, intent(in) :: n, np
        real(dp), intent(in) :: a(np, np), c(n), d(n)

        real(dp), intent(inout) :: b(n)

        integer :: i, j
        real(dp) :: sum, tau

        do j = 1, n - 1
            sum = 0.0_dp
            do i = j, n
                sum = sum + a(i, j) * b(i)
            end do 
            tau = sum / c(j)
            do i = j, n
                b(i) = b(i) - tau * a(i, j)
            end do
        end do

        call r_solver(a, n, np, d, b)

    end subroutine qr_solver


    ! Given the QR decomposition of some n x n matrix, calculates the QR
    ! decomposition of the matrix Q·(R + u ⊗ v)
    ! The matrices r and qt have physical dimension np
    ! Note that Q^T is input and returned in qt
    subroutine qr_update(r, qt, n, np, u, v)

        implicit none
        
        integer, intent(in) :: n, np
        real(dp), intent(in) :: v(np)

        real(dp), intent(inout) :: r(np, np), qt(np, np)
        real(dp), intent(inout) :: u(np)

        integer :: i, j, k

        k = 1
        do i = n, 1, -1
            if (u(i) /= 0.0_dp) then
                k = 1
                exit
            end if
        end do

        do i = k - 1, 1, -1
            call rotate(r, qt, n, np, i, u(i), -u(i + 1))
            if (u(i) == 0.0_dp) then
                u(i) = abs(u(i + 1))
            else if (abs(u(i)) > abs(u(i + 1))) then
                u(i) = abs(u(i)) * sqrt(1.0_dp + (u(i + 1) / u(i)) ** 2)
            else
                u(i) = abs(u(i + 1)) * sqrt(1.0_dp + (u(i) / u(i + 1)) ** 2)
            end if 
        end do 

        do j = 1, n 
            r(1, j) = r(1, j) + u(1) * v(j)
        end do 

        do i = 1, k - 1
            call rotate(r, qt, n, np, i, r(i, i), -r(i + 1, i))
        end do

    end subroutine qr_update

end module qr_routines

