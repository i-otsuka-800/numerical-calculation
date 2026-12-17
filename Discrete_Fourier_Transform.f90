program DFT
    implicit none
    double precision, parameter :: pi = acos(-1.0d0)
    complex(kind(0d0)), parameter :: iu = (0.0d0, 1.0d0)
    integer, parameter :: N = 200!サンプリング点数
    double precision, parameter :: L = 2 * pi !周期

    double precision :: signal(0:N-1)
    complex(kind(0d0)) :: f_k(0:N-1)
    double precision :: goal(0:N-1)

    integer :: itr
    !関数の離散化
    signal = f([(dble(itr)*L/N, itr=0,N-1)])

    !フーリエ変換
    f_k = translate(signal)
    !write(*,*) abs(f_k)

    !フーリエ逆変換
    goal = trans_inv(f_k)
    !write(*,*) goal

    !変換・逆変換で生じた差を表示
    write(*,*) maxval(abs(signal - goal))
contains
    elemental function f(x) result(s)
        implicit none
        double precision, intent(in) :: x
        double precision :: s
        s = 3.0d0*sin(3.0d0*x) + 2.0d0*(cos(5.0d0*x))
    end function

    pure function translate(signal) result(f_k)
        implicit none
        double precision, intent(in) :: signal(0:)
        complex(kind(0d0)) :: f_k(0:size(signal)-1)
        integer :: itr1, itr2, N
        integer :: idx(0:size(signal)-1)
        N = size(signal)
        idx = [(itr1, itr1 = 0, N-1)]
        do concurrent (itr2 = 0:N-1)
            f_k(itr2) = sum(signal / dble(N) * &
            & exp(-iu*2.0d0*pi*idx*dble(itr2)/dble(N)))
        end do
    end function

    pure function trans_inv(f_k) result(signal)
        implicit none
        complex(kind(0d0)), intent(in) :: f_k(0:)
        double precision :: signal(0:size(f_k)-1)
        integer :: itr1, itr2, N  
        integer :: idx(0:size(f_k)-1)
        N = size(f_k)
        idx = [(itr1, itr1=0,N-1)]
        do concurrent(itr2 = 0:N-1)
            signal(itr2) = dble(sum(f_k * &
            & exp(iu*2.0d0*pi*idx*dble(itr2)/dble(N))))
        end do
    end function
end program