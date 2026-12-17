program plu_solve
  implicit none
  double precision, allocatable :: A(:,:), B(:), x(:)
  double precision, allocatable :: L(:,:), U(:,:)
  integer, allocatable :: perm(:)
  integer :: N
  !ファイルを読み込むなら順番変える
  N = 3
  allocate(A(N, N), B(N), x(N))
  allocate(L(N, N), U(N, N), perm(N))

  !A = read_matrix(matrix.dat)
  A = reshape([ 0.0d0,  2.0d0,  1.0d0, &
              & 1.0d0,  2.0d0,  3.0d0, &
              & 2.0d0,  1.0d0,  1.0d0], [N,N])
  call LU_decomposition(A, L, U, perm)

  !B = read_vector(vector.dat)
  B = [8.0d0, 9.0d0, 10.0d0]  

  x = solve(L, U, B, perm)
  write(*,*) x
contains
  function solve(L, U, B, perm) result(x)
    implicit none
    double precision, intent(in) :: L(:,:), U(:,:), B(:)
    integer, intent(in) :: perm(:)
    double precision :: x(size(B)), y(size(B))

    y = forward_substitution(L, B(perm))

    x = backward_substitution(U, y)
  end function

  subroutine LU_decomposition(A, L, U, perm)
    implicit none
    double precision, intent(in) :: A(:,:)
    double precision, intent(out) :: L(:,:), U(:,:)
    integer, intent(out) :: perm(:)
    integer :: N
    integer :: i, j
    double precision :: tol 

    N = size(A,1)
    U = A
    L = 0.0d0
    perm = [(i, i=1,N)]

    do i = 1, N
      L(i, i) = 1.0d0
    end do

    tol = N * epsilon(1.0d0) * maxval(abs(A))
    do i = 1, N !消去する行
      call partial_pivoting(U, L, perm, i)
      if (abs(U(i,i)) .le. tol) then
        error stop "Singular matrix"
      end if
      L(i+1:N, i) = U(i+1:N, i) / U(i, i)
      do j = i+1, N !更新される列
        U(i+1:N, j) = U(i+1:N, j) &
        & -L(i+1:N, i)*U(i, j)
      end do
      U(i+1:N, i) = 0.0d0
    end do
  end subroutine

  function forward_substitution(L, B) result(y)
    implicit none
    double precision, intent(in):: L(:,:), B(:)
    double precision :: y(size(B))
    integer :: N, i

    N = size(B)

    do i = 1, N !消去する行
      y(i) = b(i) - sum(L(i,1:i-1)*y(1:i-1))
    end do
  end function

  function backward_substitution(A, B) result(x)
    implicit none
    double precision, intent(in) :: A(:,:), B(:)
    double precision, allocatable :: x(:)
    integer :: N
    integer :: i

    N = size(B)
    allocate(x(N))

    do i = N, 1, -1 !消去する行
      x(i) = (B(i) - sum(A(i, i+1:N)*x(i+1:N))) / A(i,i)
    end do
  end function
  
  subroutine partial_pivoting(U, L, perm, i)
    implicit none
    double precision, intent(inout) :: U(:,:), L(:,:)
    integer, intent(inout) :: perm(:)
    integer, intent(in) :: i
    double precision :: Temp1(size(U,1)), Temp2(i-1)
    integer :: T
    integer :: N
    integer :: p
    N = size(U,1)

    p = maxloc(abs((U(i:N, i))), dim=1) + i -1
    if (p .ne. i) then
      Temp1 = U(i,:)
      U(i,:) = U(p,:)
      U(p,:) = Temp1
      Temp2 = L(i,1:i-1)
      L(i,1:i-1) = L(p,1:i-1)
      L(p,1:i-1) = Temp2
      T = perm(i)
      perm(i) = perm(p)
      perm(p) = T
    end if
  end subroutine

  function read_matrix(filename) result(A)
    implicit none
    character(*), intent(in) :: filename
    double precision, allocatable :: A(:,:)
    integer :: N, itr
    integer :: unit
    open(newunit=unit, file=filename, status="old", action="read")
    read(unit,*) N
    allocate(A(N,N))
    do itr = 1, N
      read(unit,*) A(itr,:)
    end do
    close(unit)
  end function

  function read_vector(filename) result(B)
    implicit none
    character(*), intent(in) :: filename
    double precision, allocatable :: b(:)
    integer :: N, itr
    integer :: unit
    open(newunit=unit, file=filename, status="old", action="read")
    read(unit,*) N
    allocate(B(N))
    do itr = 1, N
      read(unit,*) B(itr)
    end do
    close(unit)
  end function
end program