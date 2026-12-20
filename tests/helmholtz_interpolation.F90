program helmholtz_interpolation
    use kinds, only: rk => real_kind
    use interpolation, only: midpoints, prolong_latlon, prolong_potentials
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    implicit none
    real(rk), parameter :: half_pi = acos(-1.0_rk)/2, tol = 1.0e-12_rk
    real(rk) :: q(4), faces(4), x(4), y(5), xf(8), yf(9)
    real(rk) :: phi(4,5), psi(4,5), fp(8,9), fs(8,9), point(1,1)
    logical :: wet(4,5)
    integer :: i, j

    block
        real(rk) :: samples(8), edges(7)
        logical :: valid(8)
        integer :: order
        valid = .true.
        do order=6,8,2
            samples = [(real(i,rk)**(order-1),i=1,8)]
            edges = midpoints(samples,valid,order,.false.)
            if (abs(edges(4)-4.5_rk**(order-1)) > tol) error stop 'high-order midpoint'
            if (edges(1)/=(samples(1)+samples(2))/2) error stop 'open edge fallback'
        end do
        valid(1)=.false.
        edges=midpoints(samples,valid,8,.false.)
        if (any(edges/=midpoints(samples,valid,6,.false.))) error stop 'eighth-order dry fallback'
    end block

    q = [0,1,8,27]
    wet = .true.
    faces(:3) = midpoints(q,wet(:,1),4,.false.)
    if (any(abs(faces(:3)-[0.5_rk,3.375_rk,17.5_rk]) > tol)) error stop 'edge or cubic midpoint'
    faces = midpoints(q,wet(:,1),4,.true.)
    if (abs(faces(4)-(9*27-8-1)/16.0_rk) > tol) error stop 'periodic midpoint'
    faces = midpoints(q,wet(:,1),2,.true.)
    if (abs(faces(4)-13.5_rk) > tol) error stop 'second-order midpoint'

    wet(1,1) = .false.
    q(4) = ieee_value(0.0_rk,ieee_quiet_nan)
    faces = midpoints(q,wet(:,1),4,.true.)
    if (.not. all(ieee_is_finite(faces))) error stop 'nonfinite midpoint'
    if (any(abs(faces-[1.0_rk,4.5_rk,8.0_rk,0.0_rk]) > tol)) error stop 'masked midpoint'

    ! One-sided cubic on an open, nonuniform grid, then a coastal fallback.
    x = [0,1,2,4]
    y = [0,1,2,3,4]
    wet = .true.
    do j = 1, 5
        phi(:,j) = x**3 + y(j)**2
    end do
    call prolong_latlon(x,y,phi,wet,[0.5_rk],[1.5_rk],point,4,.false.)
    if (abs(point(1,1)-2.375_rk) > tol) error stop 'one-sided cubic'
    wet(4,:) = .false.
    call prolong_latlon(x,y,phi,wet,[0.5_rk],[1.5_rk],point,4,.false.)
    if (abs(point(1,1)-2.75_rk) > tol) error stop 'coastal linear fallback'

    ! At odd fine corner indices longitude is a quarter coarse step west
    ! of the coarse corner. Make any use of the padded psi row detectable.
    x = [(half_pi*(i-1), i=1,4)]
    xf = [(half_pi*(i-1)/2, i=1,8)]
    y = [(half_pi*(j-3)/2, j=1,5)]
    yf = [(half_pi*(j-5)/4, j=1,9)]
    wet = .true.
    phi = 10
    phi(:,5) = 12
    do j = 1, 4
        psi(:,j) = [1,2,3,4] + 0.5_rk*(y(j)+y(j+1))
    end do
    psi(:,5) = 1.0e12_rk
    call prolong_potentials(x,y,phi,psi,wet,xf,yf,fp,fs,2,.true.)
    if (any(abs(fp(:,1)) > tol) .or. any(abs(fp(:,9)-2) > tol)) error stop 'pole gauge'
    if (abs(fs(1,1)) > tol .or. abs(fs(2,1)+0.5_rk) > tol) error stop 'longitude staggering'
    if (abs(fs(1,8)-7*half_pi/4) > tol .or. any(fs(:,9) /= 0)) error stop 'padded psi row'
    call prolong_potentials(x,y,phi,psi,wet,xf,yf,fp,fs,4,.true.)
    if (any(abs(fs(1,:8)-(yf(:8)-yf(1))) > tol)) error stop 'latitude staggering'
    ! For the periodic sequence 1,2,3,4 the cubics give 27/16 and 33/32.
    if (abs(fs(2,1)+21.0_rk/32) > tol) error stop 'cubic seam'
    print *, 'Helmholtz interpolation tests passed'
end program
