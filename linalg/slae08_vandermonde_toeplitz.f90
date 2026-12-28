! SLAE - Solution of Linear Algebraic Equations 
!
!
!
!

module vandermonde_toeplitz

    implicit none
    private
    public :: vandermonde, toeplitz

contains

    ! [1       1       1   1      ]   [w_1]   [q_1]
    ! [x_1     x_2     ... x_N    ]   [w_2]   [q_2]
    ! [x_1^2   x_2^2   ... x_N^2  ] . [w_3] = [q_3]
    ! [...     ...     ... ...    ]   [...]   [...]
    ! [x_1^N-1 x_2^N-1 ... x_N^N-1]   [w_N]   [q_N]
    subroutine vandermonde(x, w, q, n)

        integer, intent(in) :: n
        real(8), intent(in) :: x(n), q(n)

        real(8), intent(out) :: w(n)

        integer, parameter :: NMAX = 100

        integer :: i, j, k
        real(8) :: b, s, t, xx
        real(8) :: c(NMAX)

        if (n == 1) then
            w(1) = q(1)
        else
            do i = 1, n
                c(i) = 0.0d0
            end do

            c(n) = -x(1)
            do i = 2, n
                xx = -x(i)
                do j = n + 1 - i, n - 1
                    c(j) = c(j) + xx * c(j + 1)
                end do
                c(n) = c(n) + xx
            end do

            do i = 1, n
                xx = x(i)
                t = 1.0d0
                b = 1.0d0
                s = q(n)

                do k = n, 2, -1
                    b = c(k) + xx * b
                    s = s + q(k - 1) * b
                    t = xx * t + b
                end do
                w(i) = s/t
            end do
        end if

    end subroutine vandermonde


    ! [R_0   R_-1  R_-2  ... R_N-2 R_N-1]
    ! [R_1   R_0   R_-1  ... R_N-3 R_N-2]
    ! [R_2   R_1   R_0   ... R_N-4 R_N-3]
    ! [...   ...   ...   ... ...   ...  ]
    ! [R_N-2 R_N-3 R_N-4 ... R_0   R_-1 ]
    ! [R_N-1 R_N-2 R_N-3 ... R_1   R_0  ]
    subroutine toeplitz(r, x, y, n)

        implicit none

        integer, intent(in) :: n
        real, intent(in) :: r(2 * n - 1), y(n)
        
        real, intent(out) :: x(n)

        integer, parameter :: NMAX = 100

        integer :: j, k, m, m1, m2
        real :: pp, pt1, pt2, qq, qt1, qt2
        real :: sd, sgd, sgn, shn, sxn
        real :: g(NMAX), h(NMAX)

        if (r(n) == 0.0) then
            error stop 'singular principal minor (r(n) == 0)'
        end if

        x(1) = y(1) / r(n)
        if (n == 1) return

        g(1) = r(n - 1) / r(n)
        h(1) = r(n + 1) / r(n)

        do m = 1, n
            m1 = m + 1
            sxn = -y(m1)
            sd = -r(n)

            do j = 1, m
                sxn = sxn + r(n + m1 - j) * x(j)
                sd = sd + r(n + m1 - j) * g(m - j + 1)
            end do

            if (sd == 0.0) then
                error stop 'singular principal minor (sd == 0)'
            end if

            x(m1) = sxn / sd
            
            do j = 1, m
                x(j) = x(j) - x(m1) * g(m - j + 1)
            end do

            if (m1 == n) return

            sgn = -r(n - m1)
            shn = -r(n + m1)
            sgd = -r(n)

            do j = 1, m
                sgn = sgn + r(n + j - m1) * g(j)
                shn = shn + r(n + m1 - j) * h(j)
                sgd = sgd + r(n + j - m1) * h(m - j + 1)
            end do

            if (sd == 0.0 .or. sgd == 0.0) then
                error stop 'singular principal minor (tgd == 0)'
            end if

            g(m1) = sgn / sgd
            h(m1) = shn / sd

            k = m
            m2 = (m + 1) / 2
            pp = g(m1)
            qq = h(m1)

            do j = 1, m2
                pt1 = g(j)
                pt2 = g(k)
                qt1 = h(j)
                qt2 = h(k)

                g(j) = pt1 - pp * qt2
                g(k) = pt2 - pp * qt1
                h(j) = qt1 - qq * pt2
                h(k) = qt2 - qq * pt1

                k = k - 1
            end do
        end do

    end subroutine toeplitz

end module vandermonde_toeplitz