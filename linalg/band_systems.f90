! SLAE - Solution of Linear Algebraic Equations
! Solves special cases of linear equations systems such as:
! tridiagonal - main diagonal +/- 1
! banded - main diagonal +/- m1, m2
! (m1 - number of subdiagonals; m2 - number of superdiagonals)

module slae_03

    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    private

    real(dp), parameter :: TOL = 100.0_dp * epsilon(1.0_dp)
    real(dp), parameter :: TINY = 1.0e-12_dp

    public :: tridiagonal, band_multiply, band_decomposition
    public :: band_backsubstitution

contains


    ! ----------------------------------------------------------------------------
    ! Solves A.u = r for tridiagonal matrix A with Gaussian elimination
    ! a(2: n) - subdiagonal
    ! b(1: n) - main diagonal
    ! c(1: n-1) - superdiagonal
    ! r(1: n) - independent term
    ! u(1: n) - solution vector
    ! ----------------------------------------------------------------------------
    pure subroutine tridiagonal(a, b, c, r, u)

        real(dp), intent(in) :: a(:), b(:), c(:), r(:)
        
        real(dp), intent(out) :: u(:)

        integer :: j, n

        real(dp) :: curr_pivot
        real(dp) :: gam(size(b))

        n = size(b)

        if (n < 1) error stop 'empty system'

        ! Initial pivot check
        curr_pivot = b(1)
        if (abs(curr_pivot) <= TOL * max(abs(b(1)), abs(a(1)), abs(c(1)))) &
            error stop 'Initial pivot is zero'

        u(1) = r(1) / curr_pivot

        ! Decomposition and forward substitution
        do j = 2, n
            gam(j) = c(j-1) / curr_pivot
            curr_pivot = b(j) - a(j) * gam(j)
            
            if (abs(curr_pivot) <= TOL * max(abs(b(j)), abs(a(j)), abs(c(j-1)))) &
                error stop 'null pivot'

            u(j) = (r(j) - a(j) * u(j-1)) / curr_pivot
        end do

        ! Back substitution
        do j = n-1, 1, -1
            u(j) = u(j) - gam(j+1) * u(j+1)
        end do

    end subroutine tridiagonal


    ! ---------------------------------------------------------------------------
    ! Solves b = A.x for banded compacted matrix A
    ! Implemented diagonal-per-diagonal (cache-friendly)
    ! ---------------------------------------------------------------------------
    pure subroutine band_multiply(a, x, b, m1, m2, n)

        real(dp), intent(in) :: a(:,:), x(:)
 
        integer, intent(in) :: m1, m2, n

        real(dp), intent(out) :: b(:)

        integer :: d, i, i_lo, i_hi, col, bw, nr, nc

        nr = size(a,1); nc = size(a,2); bw = m1 + m2 + 1
        if (nr < n) error stop 'a has less rows than n'
        if (nc < bw) error stop 'a has less columns than m1+m2+1'
        if (size(x) < n) error stop 'x short'
        if (size(b) < n) error stop 'b short'

        ! Sum diagonal-per-diagonal
        ! d - diagonal displacement (d < 0: sub; d > 0: super)
        do d = -m1, m2
            col  = d + m1 + 1
            i_lo = max(1, 1 - d)
            i_hi = min(n, n - d)
            do i = i_lo, i_hi
                b(i) = b(i) + a(i, col) * x(i + d)
            end do
        end do

    end subroutine band_multiply


    ! ----------------------------------------------------------------------------
    ! Decomposes banded matrix LU with partial pivoting
    ! a(:, :) - banded compacted matrix (main diagonal in m1+1)
    !           overlapped U factors + diagonals
    ! al(:, :) - L multipliers (al(k, i-k) for k < i)
    ! indx(:) - permutation vector (k steps pivoting)
    ! det_sign - determinant sign (+/- 1)
    ! ----------------------------------------------------------------------------
    subroutine band_decomposition(a, al, indx, det_sign, m1, m2, n)

        integer, intent(in) :: m1, m2, n

        real(dp), intent(inout) :: a(:, :)
        
        integer, intent(out) :: indx(:)

        real(dp), intent(out) :: det_sign
        real(dp), intent(out) :: al(:, :)

        integer :: i, j, k, lb, bw, pivot_row, nr, nc, nl
        real(dp) :: pivot_value, temp

        nr = size(a,1); nc = size(a,2); nl = size(al,2)
        bw = m1 + m2 + 1
        if (nr < n) error stop 'a rows < n'
        if (nc < bw) error stop 'a columns < bw'
        if (nl < m1) error stop 'al columns < m1'
        if (size(indx) < n) error stop 'indx short'

        ! Initial band displacement
        ! move main diagonal (column m1+1) for column 1 in initial rows,
        ! filling with zeros the rest of the row
        do i = 1, m1
            do j = m1 + 2 - i, bw
                a(i, j - i + 1) = a(i, j)
            end do
            do j = bw - i + 1, bw
                a(i, j) = 0.0_dp
            end do
        end do

        ! Gaussian elimination with partial pivoting
        det_sign = 1.0_dp
        lb = m1
        do k = 1, n
            lb = min(lb + 1, n) 

            ! Pivot search
            pivot_value = a(k, 1)
            pivot_row = k
            do j = k + 1, lb
                if (abs(a(j, 1)) > abs(pivot_value)) then
                    pivot_value = a(j, 1)
                    pivot_row   = j
                end if
            end do
            indx(k) = pivot_row

            ! Pivot match
            if (abs(pivot_value) <= TINY) then
                pivot_value = sign(TINY, pivot_value)
                a(k, 1) = pivot_value
            end if

            ! row swap if necessary
            if (pivot_row /= k) then
                det_sign = -det_sign
                do j = 1, bw    
                    temp = a(k, j)
                    a(k, j) = a(pivot_row, j)
                    a(pivot_row, j) = temp
                end do
            end if

            ! Elimination below the pivot row
            do i = k + 1, lb
                temp = a(i, 1) / a(k, 1)
                al(k, i - k) = temp
                do j = 2, min(bw, n - k + 1 + m2)
                    a(i, j - 1) = a(i, j) - temp * a(k, j)
                end do
                a(i, bw) = 0.0_dp
            end do
        end do

    end subroutine band_decomposition


    ! ----------------------------------------------------------------------------
    ! Solves the system after band decomposition (L.y = P.b; U.x = y)
    ! a, al, indx - from band_decomposition
    ! b - solution vector
    ! ----------------------------------------------------------------------------
    subroutine band_backsubstitution(a, al, indx, b, m1, m2, n)

        real(dp), intent(in) :: a (:, :), al(:, :)

        integer, intent(in) :: indx(:)
        integer, intent(in) :: m1, m2, n

        real(dp), intent(inout) :: b(:)

        integer :: i, k, lb, bw, swap_index, nl, nr, nc
        
        real(dp) :: temp

        nr = size(a,1); nc = size(a,2); nl = size(al,2)
        bw = m1 + m2 + 1
        if (nr < n) error stop 'a rows < n'
        if (nc < bw) error stop 'a columns < bw'
        if (nl < m1) error stop 'al columns < m1'
        if (size(indx) < n) error stop 'indx short'
        if (size(b) < n) error stop 'b short'

        ! Forward substitution (L.y = P.b)
        lb = m1
        do k = 1, n
            swap_index = indx(k)
            if (swap_index /= k) then
                temp = b(k)
                b(k) = b(swap_index)
                b(swap_index) = temp
            end if
            
            if (lb < n) then 
                lb = min(lb + 1, n)
            end if

            do i = k + 1, lb
                b(i) = b(i) - al(k, i - k) * b(k)
            end do
        end do

        ! Back substitution (U.x = y)
        lb = 1
        do i = n, 1, -1
            temp = b(i)
            do k = 2, min(lb, bw)
                temp = temp - a(i, k) * b(k + i - 1)
            end do
            b(i) = temp / a(i, 1)

            if (lb < bw) then
                lb = lb + 1
            end if

        end do

    end subroutine band_backsubstitution

end module slae_03