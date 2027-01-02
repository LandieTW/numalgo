! SLAE - Solution of Linear Algebraic Equations
! Gauss-Jordan elimination with interchanging rows and columns (full pivoting), so
! as to put a particularly desireable element in the diagonal position from which
! the pivot is about to be selected.
!

module slae_01
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private
    public :: gauss_jordan

contains

    ! ----------------------------------------------------------------------------
    ! Solves A*x = B by Gauss-Jordan with full pivoting
    ! param a: Matrix n x n (becomes Identity)
    ! param b: Matrix n x n (ouput with X)
    ! Note: Requires A as squared matrix and size(B, 1) == size(A, 1)
    ! ----------------------------------------------------------------------------
    subroutine gauss_jordan(a, b)

        real(dp), intent(in out) :: A(:, :)
        real(dp), intent(in out) :: B(:, :)

        integer :: n
        integer :: i, j, k, l, idx_row_reduced, pivot_row, pivot_col

        integer, allocatable :: save_row(:), save_col(:), idx_pivot(:)

        real(dp) :: big, elimination_factor, piv_inv
        real(dp) :: tol

        n = size(A, 1)

        tol = epsilon(1.0_dp) * maxval(abs(A)) * n

        if (size(A, 2) /= n) error stop 'A must be squared'
        if (size(B, 1) /= n) error stop 'B has incompatible lines'

        ! Allocate vectors on memory
        allocate(idx_pivot(n), save_row(n), save_col(n))

        idx_pivot = 0; save_row = 0; save_col = 0

        do i = 1, n
            ! Pivot searching
            big = 0.0_dp; pivot_row = 0; pivot_col = 0
            do j = 1, n
                if (idx_pivot(j) == 1) cycle
                do k = 1, n
                    if (idx_pivot(k) == 0) then
                        if (abs(A(j, k)) > big) then
                            big  = abs(A(j, k))
                            pivot_row = j; pivot_col = k
                        end if
                    end if
                end do
            end do

            ! Pivot matching and rows changing
            if (pivot_row /= pivot_col) then
                call swap_rows(A, pivot_row, pivot_col)
                call swap_rows(B, pivot_row, pivot_col)
            end if

            save_row(i) = pivot_row; save_col(i) = pivot_col

            if (pivot_col == 0 .or. pivot_row == 0) error stop 'no pivot found'
            if (abs(A(pivot_row, pivot_col)) < tol) error stop 'singular matrix'
            idx_pivot(pivot_col) = idx_pivot(pivot_col) + 1

            ! Pivot row normalization
            piv_inv = 1.0_dp / A(pivot_col,pivot_col)
            A(pivot_col, :) = A(pivot_col, :) * piv_inv
            B(pivot_col, :) = B(pivot_col, :) * piv_inv

            ! Gauss-Jordan elimination
            do idx_row_reduced = 1, n
                if (idx_row_reduced == pivot_col) cycle
                elimination_factor = A(idx_row_reduced, pivot_col)
                A(idx_row_reduced, pivot_col) = 0.0_dp
                A(idx_row_reduced, :) = A(idx_row_reduced, :) - A(pivot_col, :) * elimination_factor
                B(idx_row_reduced, :) = B(idx_row_reduced, :) - B(pivot_col, :) * elimination_factor
            end do
        end do

        if (any(idx_pivot /= 1)) error stop 'not all columns pivoted'

        ! while full pivoting, when pivot_row /= pivot_col, A and b rows are
        ! changed - equation permutation, not variable permutation. That's done
        ! to guarantee that A becomes identity. But, the row changes are made
        ! based on the pivot_col, so result columns changes also...
        ! This loop unmade these permutations in a inverse order
        do l = n, 1, -1
            if (save_row(l) /= save_col(l)) then
                call swap_cols(A, save_row(l), save_col(l))
            end if
        end do

        ! Deallocate vectors from memory
        deallocate(idx_pivot, save_row, save_col)

    end subroutine gauss_jordan


    pure subroutine swap_rows(mat, i, j)

        real(dp), intent(in out) :: mat(:, :)
        integer, intent(in) :: i, j
        integer :: c
        real(dp) :: tmp

        if (i == j) return

        do c = 1, size(mat, 2)
            tmp = mat(i, c)
            mat(i, c) = mat(j, c)
            mat(j, c) = tmp
        end do

    end subroutine swap_rows


    pure subroutine swap_cols(mat, i, j)

        real(dp), intent(in out) :: mat(:, :)
        integer, intent(in) :: i, j
        integer :: r
        real(dp) :: tmp

        if (i == j) return
        
        do r = 1, size(mat, 1)
            tmp = mat(r, i)
            mat(r, i) = mat(r, j)
            mat(r, j) = tmp
        end do

    end subroutine swap_cols

end module slae_01