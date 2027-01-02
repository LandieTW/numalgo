! SLAE - Solution of Linear Algebraic Equations
! L. U. factorization by Doolittle's method with scaled partial pivoting.
! 
! 
! 

module slae_02
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none
    private
    public :: dp, lu_factorization, backsubstitution

    integer,  parameter :: dp = real64
    real(dp), parameter :: min_pivot = 1.0e-12_dp

contains

    ! ----------------------------------------------------------------------------
    ! Given an n x n matrix A, replaces it by the LU factorization of a rowwise
    ! permutation of itself.
    ! indx(:) - permutation record; row j was interchanged with row index(j)
    ! d - sign of the permutation (+1 or -1); det(A) = d * prod(diag(U))
    ! info - 0 on success; i > 0 if row i of A is (numerically) zero
    ! ----------------------------------------------------------------------------
    subroutine lu_factorization(a, indx, d, info)
        
        real(dp), intent(inout) :: A(:, :)
        
        integer, intent(out) :: indx(:)
        integer, intent(out) :: d
        integer, intent(out) :: info

        integer :: i, j, n_rows, imax

        real(dp) :: aamax, dum
        real(dp) :: vv(size(A, 1))

        ! Dimension check
        n_rows = size(A, 1)
        if (size(A, 2) /= n_rows) then
            info = -1
            return
        end if
        if (size(indx) /= n_rows) then
            info = -2
            return
        end if

        d = 1
        info = 0

        ! Implicit scaling information: for each row compute 1/max[a_ij]
        ! Scaled partial pivoting weight
        do i = 1, n_rows
            aamax = maxval(abs(A(i, :)))
            if (aamax <= tiny(1.0_dp)) then
                info = i
                return
            end if
            vv(i) = 1.0_dp / aamax
        end do

        ! Main elimination loop over columns j
        do j = 1, n_rows

            ! Update column j for rows above the diagonal (U part)
            do i = 1, j - 1
                A(i, j) = A(i, j) - dot_product(A(i, 1:i-1), A(1:i-1, j))
            end do
            
            ! Update column j for rows i >= j and find the pivot
            ! Pivot is chosen to maximize |A(i,j)| * vv(i)
            aamax = 0.0_dp
            imax  = j
            do i = j, n_rows
                A(i, j) = A(i, j) - dot_product(A(i, 1:j-1), A(1:j-1, j))
                dum = vv(i) * abs(A(i, j))
                if (dum >= aamax) then
                    imax  = i
                    aamax = dum
                end if
            end do

            ! Row interchange if the pivot is not on the diagonal
            if (j /= imax) then
                ! Swap rows j and imax element by element (avoids temporaries).
                do i = 1, n_rows
                    dum = A(j, i)
                    A(j, i) = A(imax, i)
                    A(imax, i) = dum
                end do
                d = -d
                vv(imax) = vv(j)
            end if
            indx(j) = imax

            ! Guard against a (near) zero pivot
            if (abs(A(j, j)) <= min_pivot) then
                if (A(j, j) == 0.0_dp) then
                    A(j, j) = min_pivot
                else
                    A(j, j) = sign(min_pivot, A(j, j))
                end if
            end if

            ! Compute the multipliers for column j (L part)
            if (j < n_rows) A(j+1:n_rows, j) = A(j+1:n_rows, j) / A(j, j)
        end do

    end subroutine lu_factorization

    ! ----------------------------------------------------------------------------
    ! Solves A.x = b using the LU factorization computed by lu_factorization (i.e.
    ! P.A = L.U). On entry b holds right-hand side; on exit b holds solution.
    ! ----------------------------------------------------------------------------
    subroutine backsubstitution(a, indx, b)

        real(dp), intent(in) :: A(:, :)

        integer, intent(in) :: indx(:)

        real(dp), intent(inout) :: b(:)

        integer  :: p, b_i, pr_i, n_rows

        real(dp) :: total

        n_rows  = size(b)
        b_i = 0

        ! Forward substitution: apply the row permutation and solve L.y = P.b
        do p = 1, n_rows
            pr_i = indx(p)
            total = b(pr_i)
            b(pr_i) = b(p)
            if (b_i /= 0) then
                ! Only accumulate from the first nonzero entry of b.
                if (p > b_i) then
                    total = total - dot_product(A(p, b_i:p-1), b(b_i:p-1))
                end if
            else if (abs(total) > tiny(1.0_dp)) then
                b_i = p
            end if
            b(p) = total
        end do

        ! Back substitution: Solve U.x = y
        do p = n_rows, 1, -1
            if (p < n_rows) then
                b(p) = (b(p) \
                - dot_product(A(p, p+1:n_rows), b(p+1:n_rows))) / A(p, p)
            else
                b(p) = b(p) / A(p, p)
            end if
        end do

    end subroutine backsubstitution

end module slae_02

