! SLAE 07 - Solution of Linear Algebraic Equations
! Yale Sparse Matrix Package (IMSL) - https://help.imsl.com/fortran/
! ITPACK - https://web.ma.utexas.edu/CNA/ITPACK/ and https://web.ma.utexas.edu/CNA/ITPACK/manuals/user2c/user2c.html
!
!

module sparse

    use, intrinsic :: iso_fortran_env, only: dp => real64
    use special_slae, only: tridiagonal

    implicit none
    private
    public :: dp, cyclic, sparse_indexed, sparse_array_multiply
    public :: sparse_transpose_multiply, sparse_transpose
    public :: sparse_pattern_multiply, sparse_threshold_multiply
    public :: vector_norms, ibg_method

contains

    ! Cyclic tridiagonal systems can be solved by Sherman-Morrison formula,
    ! treating the system as tridiagonal plus a correction term.

    ! [b_1   c_1 0   ...             beta ]   [x_1  ]   [r_1  ]
    ! [a_2   b_2 c_2 ...                  ]   [x_2  ]   [r_2  ]
    ! [              ...                  ] . [...  ] = [...  ]
    ! [              ... a_N−1 b_N−1 c_N−1]   [x_N−1]   [r_N−1]
    ! [alpha         ... 0     a_N   b_N  ]   [x_N  ]   [r_N  ]
    
    ! Since the change is of the form: A -> A + u ⊗ v,
    ! The Sherman-Morrison formula states that the change in the inverse is:
    ! A^-1 -> A^-1 - ((A^-1 * u) ⊗ (v * (A^-1)^T)) / (1 + v ⊗ (A^-1 * u))

    ! In this case, u and v are defined as follows:
    ! u = [gamma 0 ... 0 alpha     ]
    ! v = [1     0 ... 0 beta/gamma]

    ! gamma is being arbitrarily chosen for the moment
    ! A is the tridiagonal part of the matrix with 2 terms modified:
    ! b'_1 = b_1 - gamma
    ! b'_N = b_N - alpha * beta / gamma
    subroutine cyclic(a, b, c, alpha, beta, r, x)

        real(8), intent(in)  :: a(:), b(:), c(:), r(:), alpha, beta
        real(8), intent(out) :: x(:)

        integer :: n, i
        real(8) :: fact, gamma
        real(8), allocatable :: bb(:), u(:), z(:)

        n = size(b)

        if (size(a) /= n .or. size(c) /= n .or. size(r) /= n .or. size(x) /= n) then
            error stop "input vectors with incompatible sizes."
        end if

        if (n <= 2) then
            error stop "n too small in cyclic."
        end if

        allocate(bb(n), u(n), z(n))

        gamma = -b(1)
        bb(1) = b(1) - gamma
        bb(n) = b(n) - alpha * beta / gamma

        do i = 2, n - 1
            bb(i) = b(i)
        end do

        call tridiagonal(a, bb, c, r, x)    ! Solves A * x = r

        u(1) = gamma
        u(n) = alpha
        do i = 2, n - 1
            u(i) = 0.0
        end do

        call tridiagonal(a, bb, c, u, z)    ! Solves A * z = u

        ! Forms v . x / (1 + v . z)
        fact = (x(1) + beta * x(n) / gamma) / (1.0 + z(1) + beta * z(n) / gamma)

        ! Solution
        do i = 1, n
            x(i) = x(i) - fact * z(i)
        end do

    end subroutine cyclic

    
    ! Converts a square matrix a(n, n) for sparse storage mode with indexed rows
    subroutine sparse_indexed(a, n, threshold, sa, ija, info)

        real(dp), intent(in) :: a(:, :)
        integer, intent(in) :: n
        real(dp), intent(in) :: threshold

        real(dp), allocatable, intent(out) :: sa(:)
        integer, allocatable, intent(out) :: ija(:)
        integer, intent(out) :: info

        integer :: i, j, k, nnz, max_dim
        
        info = 0

        if (size(a, 1) < n .or. size(a, 2) < n) then
            info = -1
            error stop "Matrix a is smaller than specified dimension n."
        end if

        ! previous count of non-zero elements for sa and ija positionning
        nnz = 0
        do i = 1, n
            do j = 1, n
                if (i /= j .and. abs(a(i, j)) >= threshold) then
                    nnz = nnz + 1
                end if
            end do
        end do

        max_dim = n + nnz + n + 2

        allocate(sa(max_dim), ija(max_dim))
        sa = 0.0_dp
        ija = 0

        ! Saving diagonals
        do j = 1, n
            sa(j) = a(j, j)
        end do

        ! First off-diagonal element index at the first row
        ija(1) = n + 2
        k = n + 1

        do i = 1, n
            do j = 1, n
                if (abs(a(i, j)) >= threshold) then
                    if (i /= j) then
                        ! Saves offdiagonal elements and their columns
                        k = k + 1
                        if (k > max_dim) then
                            info = 1
                            error stop "Maximum dimension exceeded."
                        end if
                        sa(k) = a(i, j)
                        ija(k) = j
                    end if
                end if
            end do
            ! Saves first offdiagonal element index for the next row
            ija(i + 1) = k + 1
        end do

        ! Real logical size vector adjustment
        if (n >= 1) then
            associate (logical_size => ija(ija(1) - 1) - 1)
            end associate
            end if

    end subroutine sparse_indexed


    ! Multiplyes a matrix in row-index sparse storage arrays 'sa' and 'ija' by a
    ! vector x(1:n), giving a vector b(1:n).
    subroutine sparse_array_multiply(sa, ija, x, b, n)
    
        real(dp), intent(in) :: sa(:)
        integer, intent(in) :: ija(:)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: n

        real(dp), intent(out) :: b(:)

        integer :: i, k

        if (size(x) < n .or. size(b) < n) then
            error stop "Input vectors x or b are smaller than specified dimension n."
        end if

        if (size(ija) < 1 .or. size(sa) < 1) then
            error stop "Input vectors sa or ija are empty."
        end if

        if (ija(1) /= n + 2) then
            error stop "Mismatched vector and matrix."
        end if

        do i = 1, n
            b(i) = sa(i) * x(i)
            do k = ija(i), ija(i + 1) - 1
                b(i) = b(i) + sa(k) * x(ija(k))
            end do
        end do

    end subroutine sparse_array_multiply

    ! Multiply the transpose of a matrix in row-index sparse storage arrays 'sa'
    ! and 'ija' by a vector x(1:n), giving a vector b(1:n).
    subroutine sparse_transpose_multiply(sa, ija, x, b, n)

        integer, intent(in) :: n
        integer, intent(in) :: ija(:)
        real, intent(in) :: sa(:), x(:)

        real, intent(out) :: b(:)

        integer :: i, j, k

        if (ija(1) /= n + 2) then
            error stop "Mismatched vector and matrix."
        end if

        do i = 1, n
            b(i) = sa(i) * x(i)
        end do

        do i = 1, n
            do k = ija(i), ija(i + 1) - 1
                j = ija(k)
                b(j) = b(j) + sa(k) * x(i)
            end do
        end do

    end subroutine sparse_transpose_multiply

    ! Sorts column indexes of a sparse matrix in row-index sparse storage arrays 
    ! 'sa' and 'ija'.
    subroutine iindexx(n, arr, indx)

        integer, intent(in) :: n
        integer, intent(in) :: arr(n)

        integer, intent(out) :: indx(n)

        integer, parameter :: M = 7, NSTACK = 50
        integer :: i, indxt, ir, itemp, j, jstack, k, l, a
        integer :: istack(NSTACK)

        do j = 1, n
            indx(j) = j
        end do

        jstack = 0
        l = 1
        ir = n

        do
            if (ir - l < M) then
                
                do j = l + 1, ir
                    indxt = indx(j)
                    a = arr(indxt)
                    
                    do i = j - 1, 1, -1
                        if (arr(indx(i)) <= a) exit
                        indx(i + 1) = indx(i)
                    end do

                    indx(i + 1) = indxt
                end do
                
                if (jstack == 0) return
                ir = istack(jstack)
                l  = istack(jstack - 1)
                jstack = jstack - 2
            else
                k = (l + ir) / 2
                itemp = indx(k)
                indx(k) = indx(l + 1)
                indx(l + 1) = itemp
                
                if (arr(indx(l + 1)) > arr(indx(ir))) then
                    itemp = indx(l + 1)
                    indx(l + 1) = indx(ir)
                    indx(ir) = itemp
                end if
                
                if (arr(indx(l)) > arr(indx(ir))) then
                    itemp = indx(l)
                    indx(l) = indx(ir)
                    indx(ir) = itemp
                end if
                
                if (arr(indx(l + 1)) > arr(indx(l))) then
                    itemp = indx(l + 1)
                    indx(l + 1) = indx(l)
                    indx(l) = itemp
                end if
                
                i = l + 1
                j = ir
                indxt = indx(l)
                a = arr(indxt)
                
                do
                    do
                        i = i + 1
                        if (arr(indx(i)) >= a) exit
                    end do
                    
                    do
                        j = j - 1
                        if (arr(indx(j)) <= a) exit
                    end do
                    
                    if (j < i) exit
                    
                    itemp = indx(i)
                    indx(i) = indx(j)
                    indx(j) = itemp
                end do
                
                indx(l) = indx(j)
                indx(j) = indxt
                
                jstack = jstack + 2
                if (ir - i + 1 >= j - l) then
                    istack(jstack)     = ir
                    istack(jstack - 1) = i
                    ir = j - 1
                else
                    istack(jstack)     = j - 1
                    istack(jstack - 1) = l
                    l = i
                end if
            end if
        end do

    end subroutine iindexx


    ! Construct the transpose of a sparse square matrix, from row-index sparse
    ! storage arrays 'sa' and 'ija' into arrays 'sb' and 'ijb'.
    subroutine sparse_transpose(sa, ija, sb, ijb)

        integer, intent(in) :: ija(:)
        real, intent(in) :: sa(:)

        integer, intent(out) :: ijb(:)
        real, intent(out) :: sb(:)

        integer :: j, jl, jm, jp, ju, k, m, n2, noff, inc, iv
        real :: v

        ! Matrix linear size plus 2
        n2 = ija(1)

        ! Diagonals
        do j = 1, n2 - 2
            sb(j) = sa(j)
        end do

        ! Indexes off-diagonal elements by its columns
        call iindexx(ija(n2 -1 ) - ija(1), ija(n2:), ijb(n2:))

        jp = 0
        ! Loop over off-diagonal elements to fill sb and ijb
        do k = ija(1), ija(n2 - 1) - 1
            
            ! Use index table to store by columns
            m = ijb(k) + n2 - 1
            sb(k) = sa(m)

            ! Fill the index for any unmentioned row
            do j = jp + 1, ija(m)
                ijb(j) = k
            end do
            jp = ija(m)

            ! bisection to find where 'm' element is
            jl = 1
            ju = n2 - 1
            do while (ju - jl > 1)
                jm = (ju + jl) / 2

                if (ija(jm) > m) then
                    ju = jm
                else
                    jl = jm
                end if
            end do
            ijb(m) = jl     ! saves 'm' element into ijb(k)
        end do

        ! Fill others indexes
        do j = jp + 1, n2 - 1
            ijb(j) = ija(n2 - 1)
        end do

        ! Shell sort - sorts the off-diagonal elements by its rows
        do j = 1, n2 - 2
            jl = ijb(j + 1) - ijb(j)
            noff = ijb(j) - 1
            inc = 1

            do  ! Initial increment sequence for shell sort
                inc = 3 * inc + 1
                if (inc <= jl) cycle
                exit
            end do

            inc = 1
            do while (inc <= jl)
                inc = 3 * inc + 1
            end do

            do while (inc > 1)
                inc = inc / 3
                do k = noff + inc + 1, noff + jl
                    iv = ijb(k)
                    v = sb(k)
                    m = k

                    do while (ijb(m - inc) > iv)
                        ijb(m) = ijb(m - inc)
                        sb(m) = sb(m - inc)
                        m = m - inc
                        if (m - noff <= inc) exit
                    end do

                    ijb(m) = iv
                    sb(m) = v
                end do
            end do
        end do
    
    end subroutine sparse_transpose


    ! Matrix multiply A.B^T
    ! where A and B are two sparse matrices in row-index storage mode,
    ! matrix B^T is the transpose of B.
    ! 'sa' and 'ija' store the matrix A
    ! 'sb' and 'ijb' store the matrix B.
    ! Computes only those components of the matrix product that are pre-specified
    ! by the input index array 'ijc', which is not modified.
    ! On output, the arrays 'sc' and 'ijc' give the product matrix in row-index
    ! storage mode.
    ! For sparse matrix multiplication, this routine will ofte be preceded by a
    ! call to sparse_transpose, so as to construct the transpose of a known matrix
    ! into 'sb' and 'ijb'
    subroutine sparse_pattern_multiply(sa, ija, sb, ijb, sc, ijc)

        integer, intent(in) :: ija(:), ijb(:)
        real, intent(in) :: sa(:), sb(:)

        integer, intent(inout) :: ijc(:)

        real, intent(out) :: sc(:)

        integer :: i, ijma, ijmb, j, m, ma, mb, mbb, mn
        real :: sum

        if (ija(1) /= ijb(1) .or. ija(1) /= ijc(1)) then
            error stop 'sizes do not match'
        end if

        do i = 1, ijc(1) - 2
            j = i
            m = i
            mn = ijc(i)
            sum = sa(i) * sb(i)
            
            do
                mb = ijb(j)
                
                do ma = ija(i), ija(i+1) - 1
                    ijma = ija(ma)
                    
                    if (ijma == j) then
                        sum = sum + sa(ma) * sb(j)
                    else
                        do while (mb < ijb(j+1))
                            ijmb = ijb(mb)
                            
                            if (ijmb == i) then
                                sum = sum + sa(i) * sb(mb)
                                mb = mb + 1
                            else if (ijmb < ijma) then
                                mb = mb + 1
                            else if (ijmb == ijma) then
                                sum = sum + sa(ma) * sb(mb)
                                mb = mb + 1
                                exit 
                            else
                                exit 
                            end if
                        end do
                    end if
                end do
                
                do mbb = mb, ijb(j+1) - 1
                    if (ijb(mbb) == i) then
                        sum = sum + sa(i) * sb(mbb)
                    end if
                end do
                
                sc(m) = sum
                sum = 0.0e0
                
                if (mn >= ijc(i+1)) exit
                
                m  = mn
                mn = mn + 1
                j  = ijc(m)
            end do
        end do

    end subroutine sparse_pattern_multiply


    ! Matrix multiply A.B^T where A and B are two sparse matrices in row-index
    ! storage mode, and B^T is the transpose of B.
    ! 'sa' and 'ija' stores the matrix A;
    ! 'sb' and 'ijb' stores the matrix B;
    ! Computes all components of the matrix product (which may be non-sparse),
    ! but stores only those whose magnitude exceeds thresh
    ! On output, the arrays 'sc' and 'ijc' (whose maximum size is input as nmax)
    ! give the product matrix in row-index storage mode.
    ! For sparse matrix multiplication, this routine will often be preceded by a
    ! call to sparse_transpose, so as to construct the transpose of a known matrix
    ! into 'sb' and 'ijb'
    subroutine sparse_threshold_multiply(sa, ija, sb, ijb, thresh, nmax, sc, ijc)

        integer, intent(in) :: nmax
        integer, intent(in) :: ija(:), ijb(:)
        real, intent(in) :: thresh, sa(:), sb(:)

        integer, intent(out) :: ijc(nmax)
        real, intent(out) :: sc(nmax)

        integer :: i, ijma, ijmb, j, k, ma, mb, mbb
        real :: sum

        if (ija(1) /= ijb(1)) then
            error stop 'sizes do not match'
        end if
        
        k = ija(1)
        ijc(1) = k
        
        do i = 1, ija(1) - 2
            do j = 1, ijb(1) - 2
                
                if (i == j) then
                    sum = sa(i) * sb(j)
                else
                    sum = 0.0e0
                end if
                
                mb = ijb(j)
                
                do ma = ija(i), ija(i+1) - 1
                    ijma = ija(ma)
                    
                    if (ijma == j) then
                        sum = sum + sa(ma) * sb(j)
                    else
                        do while (mb < ijb(j+1))
                            ijmb = ijb(mb)
                            
                            if (ijmb == i) then
                                sum = sum + sa(i) * sb(mb)
                                mb = mb + 1
                            else if (ijmb < ijma) then
                                mb = mb + 1
                            else if (ijmb == ijma) then
                                sum = sum + sa(ma) * sb(mb)
                                mb = mb + 1
                                exit
                            else
                                exit
                            end if
                        end do
                    end if
                end do
                
                do mbb = mb, ijb(j+1) - 1
                    if (ijb(mbb) == i) then
                        sum = sum + sa(i) * sb(mbb)
                    end if
                end do
                
                if (i == j) then
                    sc(i) = sum
                else if (abs(sum) > thresh) then
                    if (k > nmax) then
                        error stop 'nmax too small'
                    end if
                    sc(k)  = sum
                    ijc(k) = j
                    k = k + 1
                end if
                
            end do
            ijc(i+1) = k
        end do

    end subroutine sparse_threshold_multiply

    ! Auxiliar function for computing one or two vector norms, as signaled by itol
    function vector_norms(n, sx, itol) result(snrm_val)
    
        implicit none

        integer, intent(in) :: n, itol
        real(8), intent(in) :: sx(n)
        real(8) :: snrm_val

        integer :: i, isamax

        if (itol <= 3) then
            snrm_val = 0.0d0
            do i = 1, n
                snrm_val = snrm_val + sx(i)**2
            end do
            snrm_val = sqrt(snrm_val)
        else
            isamax = 1
            do i = 1, n
                if (abs(sx(i)) > abs(sx(isamax))) isamax = i
            end do
            snrm_val = abs(sx(isamax))
        end if
    
    end function vector_norms


    ! Solves A . x = b for x(1: n) given b(1: n), by the iterative biconjugate
    ! gradient method.
    ! On input x(1: n) should be set to an initial guess of the solution (or all
    ! zeros)
    ! 'itol' is 1, 2, 3, or 4, specifying which convergence test is applied
    ! 'itmax' is the maximum number allowed iterations
    ! 'tol' is the desired convergence tolerance.
    ! On output, x(1: n) is reset to the improved solution, 'iter' is the number of
    ! iterations actually taken, and 'err' is the estimated error.
    ! The matrix A is referenced only through the user-supplied routines atimes,
    ! which computes the product of either A or its transpose on a vector and
    ! asolve, which solves A . x = b or A^T . x = b for some preconditioner matrix
    ! A (possibly the trivial diagonal part of A)
    subroutine ibg_method(n, b, x, itol, tol, itmax, iter, err)
    
        implicit none

        integer, intent(in) :: n, itol, itmax
        real(8), intent(in) :: b(n), tol

        real(8), intent(inout) :: x(n)
    
        integer, intent(out) :: iter
        real(8), intent(out) :: err

        integer, parameter :: NMAX = 1024
        real(8), parameter :: EPS = 1.0d-14

        integer :: j
        real(8) :: ak, akden, bk, bkden, bknum, bnrm, dxnrm, xnrm, zminrm, znrm
        real(8) :: p(NMAX), pp(NMAX), r(NMAX), rr(NMAX), z(NMAX), zz(NMAX)
        real(8), external :: snrm

        interface
    
            subroutine atimes(n_dim, x_at, r_at, itrn)
                integer, intent(in) :: n_dim, itrn
                real(8), intent(in) :: x_at(n_dim)
                real(8), intent(out) :: r_at(n_dim)
            end subroutine atimes

            subroutine asolve(n_dim, b_as, x_as, itrn)
                integer, intent(in) :: n_dim, itrn
                real(8), intent(in) :: b_as(n_dim)
                real(8), intent(out) :: x_as(n_dim)
            end subroutine asolve
        
        end interface
    
        iter = 0

        ! calculating initial residual
        call atimes(n, x, r, 0)
        do j = 1, n
            r(j) = b(j) - r(j)
            rr(j) = r(j)
        end do

        ! calculating the minimum residual
        call atimes(n, r, rr, 0)

        if (itol == 1) then
            bnrm = snrm(n, b, itol)
            call asolve(n, r, z, 0)
        else if (itol == 2) then
            call asolve(n, b, z, 0)
            bnrm = snrm(n, z, itol)
            call asolve(n, r, z, 0)
        else if (itol == 3 .OR. itol == 4) then
            call asolve(n, b, z, 0)
            bnrm = snrm(n, z, itol)
            call asolve(n, r, z, 0)
            znrm = snrm(n, z, itol)
        else
            error stop 'illegal itol'
        end if

    do while (iter <= itmax)
        
        iter = iter + 1
        
        call asolve(n, rr, zz, 1)

        bknum = 0.0d0
        do j = 1, n
            bknum = bknum + z(j) * rr(j)
        end do

        if (iter == 1) then
            do j = 1, n
                p(j) = z(j)
                pp(j) = zz(j)
            end do
        else
            bk = bknum / bkden
            do j = 1, n
                p(j) = bk * p(j) + z(j)
                pp(j) = bk * pp(j) + zz(j)
            end do
        end if

        bkden = bknum

        call atimes(n, p, z, 0)
        
        akden = 0.0d0
        do j = 1, n
            akden = akden + z(j) * pp(j)
        end do

        ak = bknum / akden

        call atimes(n, pp, zz, 1)

        do j = 1, n
            x(j) = x(j) + ak * p(j)
            r(j) = r(j) - ak * z(j)
            rr(j) = rr(j) - ak * zz(j)
        end do

        call asolve(n, r, z, 0)

        if (itol == 1) then
            err = snrm(n, r, itol) / bnrm
        else if (itol == 2) then
            err = snrm(n, z, itol) / bnrm
        else if (itol == 3 .OR. itol == 4) then
            zminrm = znrm
            znrm = snrm(n, z, itol)
            if (ABS(zminrm - znrm) > EPS * znrm) then
                dxnrm = ABS(ak) * snrm(n, p, itol)
                err = znrm / ABS(zminrm - znrm) * dxnrm
            else
                err = znrm / bnrm
                cycle ! Error may not be accurate, so loop again.
            end if
            xnrm = snrm(n, x, itol)
            if (err <= 0.5d0 * xnrm) then
                err = err / xnrm
            else
                err = znrm / bnrm
                cycle ! Error may not be accurate, so loop again.
            end if
        end if

        write (*, *) 'iter=', iter, 'err=', err
        if (err <= tol) exit
    end do

    end subroutine ibg_method

end module sparse

