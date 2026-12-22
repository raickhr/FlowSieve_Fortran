! Finite-volume and finite-difference differential operators on the grid.
module operators
    use kinds
    use constants
    use configurationMod
    implicit none

    type :: fv_face
        real(real_kind) :: distance, length, weight
    end type

    contains

    subroutine fromFaceCenterToEdge(phi, leftEdgePhi, rightEdgePhi, bottomEdgePhi, topEdgePhi)
        ! Convert cell-center values into values on the four surrounding faces.
        real(kind = real_kind), intent(in) :: phi(:,:)
        real(kind = real_kind), allocatable, dimension(:,:), intent(out) :: leftEdgePhi, rightEdgePhi, &
                                                                         &  bottomEdgePhi, topEdgePhi

        real(kind = real_kind), allocatable, dimension(:,:) :: dummy

        integer :: nx, ny, ierr, shapeArr(2)

        shapeArr = shape(phi)
        nx = shapeArr(1)
        ny = shapeArr(2)

        if (allocated(leftEdgePhi)) then
            deallocate(leftEdgePhi)    
            deallocate(rightEdgePhi)    
            deallocate(bottomEdgePhi)    
            deallocate(topEdgePhi)    
        endif

        allocate(leftEdgePhi(nx, ny), stat= ierr)
        allocate(rightEdgePhi(nx, ny), stat= ierr)
        allocate(bottomEdgePhi(nx, ny), stat= ierr)
        allocate(topEdgePhi(nx, ny), stat= ierr)

        allocate(dummy(nx, ny), stat= ierr)

        dummy = cshift(phi, shift=-1, dim=1) ! left values
        call setBoundary(dummy, boundary='left', boundaryType='linear')
        leftEdgePhi = 0.5 * (dummy + phi)

        dummy = cshift(phi, shift=1, dim=1) ! right values
        call setBoundary(dummy, boundary='right', boundaryType='linear')
        rightEdgePhi = 0.5 * (dummy + phi)

        dummy = cshift(phi, shift=-1, dim=2) ! bottom values
        call setBoundary(dummy, boundary='left', boundaryType='linear')
        bottomEdgePhi = 0.5 * (dummy + phi)

        dummy = cshift(phi, shift=1, dim=2) ! top values
        call setBoundary(dummy, boundary='right', boundaryType='linear')
        topEdgePhi = 0.5 * (dummy + phi)
        deallocate(dummy)
    end subroutine

    subroutine setBoundary(phi, boundary, boundaryType)
        ! Apply the selected boundary condition to a two-dimensional field.
        real(kind=real_kind), intent(inout) :: phi(:,:)
        character(len=*), optional, intent(in) :: boundary, boundaryType
        character(len=50) :: bdry, bdryType

        integer :: nx, ny, shapeArr(2)
        
        shapeArr = shape(phi)
        nx = shapeArr(1)
        ny = shapeArr(2)

        if (present(boundary)) then
            bdry=boundary
        else
            bdry='all'
        endif

        if (present(boundaryType)) then
            bdryType=boundaryType
        else
            bdryType='linear'
        endif
    
        if (trim(adjustl(bdryType)) == 'linear') then
            if (trim(adjustl(bdry)) == 'all' .OR. trim(adjustl(bdry)) == 'left') then
                phi(1,:) = 2 * phi(2,:) - phi(1,:)
            endif

            if (trim(adjustl(bdry)) == 'all' .OR. trim(adjustl(bdry)) == 'right') then
                phi(nx,:) = 2 * phi(nx-1,:) - phi(nx-2,:)
            endif

            if (trim(adjustl(bdry)) == 'all' .OR. trim(adjustl(bdry)) == 'bottom') then
                phi(:, 1) = 2 * phi(:, 2) - phi(:, 1)
            endif

            if (trim(adjustl(bdry)) == 'all' .OR. trim(adjustl(bdry)) == 'top') then
                phi(:, ny) = 2 * phi(:, ny-1) - phi(:, ny-2)
            endif

        elseif (trim(adjustl(bdryType)) == 'zerograd') then
            if (trim(adjustl(bdry)) == 'all' .OR. trim(adjustl(bdry)) == 'left') then
                phi(1,:) = phi(2,:)
            endif

            if (trim(adjustl(bdry)) == 'all' .OR. trim(adjustl(bdry)) == 'right') then
                phi(nx,:) = phi(nx-1,:)
            endif

            if (trim(adjustl(bdry)) == 'all' .OR. trim(adjustl(bdry)) == 'bottom') then
                phi(:, 1) = phi(:, 2)
            endif

            if (trim(adjustl(bdry)) == 'all' .OR. trim(adjustl(bdry)) == 'top') then
                phi(:, ny) = phi(:, ny-1)
            endif
        endif
        
        
    end subroutine

    subroutine calcGradFV(phi, dxBottom, dxTop, dyLeft, dyRight, cellArea, gradX, grady)
        ! Compute a finite-volume gradient from face values and cell geometry.
        real(kind=real_kind), intent(in), dimension(:,:) :: phi, dxBottom, dxTop, dyLeft, dyRight, cellArea
        real(kind=real_kind), intent(out), allocatable, dimension(:,:) :: gradX, grady

        integer :: nx, ny, ierr, shapeArr(2)
        real(kind=real_kind), allocatable, dimension(:,:) :: leftEdgePhi, rightEdgePhi, bottomEdgePhi, topEdgePhi

        shapeArr = shape(phi)

        nx = shapeArr(1)
        ny = shapeArr(2)

        !Make sure the shape of the arrays match

        if (.NOT. all(shape(dxBottom) .EQ. shapeArr) .OR. &
            .NOT. all(shape(dxTop) .EQ. shapeArr) .OR. & 
            .NOT. all(shape(dyLeft) .EQ. shapeArr) .OR. &
            .NOT. all(shape(dyRight) .EQ. shapeArr) .OR. &
            .NOT. all(shape(cellArea) .EQ.shapeArr)) then

                stop "calcGradFV:: shape of array inconsistent"
        endif

        if (allocated(gradX)) then
            deallocate(gradX)
            deallocate(gradY)
        endif

        allocate(gradX(nx, ny), stat = ierr)
        allocate(gradY(nx, ny), stat = ierr)

        call fromFaceCenterToEdge(phi, leftEdgePhi, rightEdgePhi, bottomEdgePhi, topEdgePhi)

        gradX = (rightEdgePhi * dyRight - leftEdgePhi * dyLeft)/cellArea
        gradY = (topEdgePhi * dxTop - bottomEdgePhi * dxBottom)/cellArea

        deallocate (leftEdgePhi, rightEdgePhi, bottomEdgePhi, topEdgePhi)
    end subroutine

    subroutine calcGradFD(phi, dx, dy, gradX, grady)
        ! Compute a second-order finite-difference gradient.
        real(kind=real_kind), intent(in), dimension(:,:) :: phi, dx, dy
        real(kind=real_kind), intent(out), dimension(:,:) :: gradX, grady

        real(kind=real_kind), allocatable, dimension(:,:) :: dummy

        integer :: nx, ny, ierr, shapeArr(2)


        shapeArr = shape(phi)

        nx = shapeArr(1)
        ny = shapeArr(2)

        !Make sure the shape of the arrays match

        if (.NOT. all(shape(dx) .EQ. shapeArr) .OR. &
            .NOT. all(shape(dy) .EQ. shapeArr)) then
                stop "calcGradFD:: shape of array inconsistent"
        endif
        
        allocate(dummy(nx, ny), stat = ierr)
        
        gradX = 1./12. * cshift(phi, shift = -2, dim=1)
        gradX = gradX - 2./3.  * cshift(phi, shift = -1, dim=1)
        gradX = gradX + 2./3.  * cshift(phi, shift =  1, dim=1)
        gradX = gradX - 1./12. * cshift(phi, shift =  2, dim=1) 
        
        dummy = -1./2. * cshift(phi, shift = -1, dim=1)
        dummy = dummy + 1./2.  * cshift(phi, shift =  1, dim=1) 
        
        gradX(2,:) = dummy(2,:)
        gradX(nx-2, :) = dummy(nx-2,:)

        dummy = phi - cshift(phi, shift = -1, dim=1) 
        gradX(nx,:) = dummy(nx,:)

        dummy = cshift(phi, shift = 1, dim=1) - phi
        gradX(1,:) = dummy(1,:)

        gradX = gradX/dx

        
        gradY = 1./12. * cshift(phi, shift = -2, dim=2) &
               -2./3.  * cshift(phi, shift = -1, dim=2) &
               +2./3.  * cshift(phi, shift =  1, dim=2) &
               -1./12. * cshift(phi, shift =  2, dim=2) 
        
        dummy = -1./2. * cshift(phi, shift = -1, dim=2) &
                +1./2.  * cshift(phi, shift =  1, dim=2) 
       
        gradY(:, 2) = dummy(:, 2)
        gradY(:, ny-2) = dummy(:, ny-2)

        dummy = phi - cshift(phi, shift = -1, dim=2) 
        gradY(:, ny) = dummy(:, ny)

        dummy = cshift(phi, shift = 1, dim=2) - phi
        gradY(:, 1) = dummy(:, 1)

        gradY = gradY/dy

        deallocate(dummy)
    end subroutine

    subroutine calcGradFD2(phi, dx, dy, gradX, grady, accuracyOrder)
        ! Compute a configurable-order finite-difference gradient.
        real(kind=real_kind), intent(in), dimension(:,:) :: phi, dx, dy
        real(kind=real_kind), intent(out), allocatable, dimension(:,:) :: gradX, grady
        integer, optional :: accuracyOrder 

        integer :: nx, ny, ierr, shapeArr(2), i, derorder

        integer, allocatable ::  relPos(:)
        real(kind=real_kind), allocatable :: coefficients(:), dummy(:,:) 

        integer, parameter :: CENTRAL = 0, FORWARD = 1, BACKWARD = -1

        derorder = 1
        shapeArr = shape(phi)

        nx = shapeArr(1)
        ny = shapeArr(2)

        !Make sure the shape of the arrays match

        if (.NOT. all(shape(dx) .EQ. shapeArr) .OR. &
            .NOT. all(shape(dy) .EQ. shapeArr)) then
                stop "calcGradFD:: shape of array inconsistent"
        endif

        if (allocated(gradX)) then
            deallocate(gradY)
        endif

        if (allocated(gradY)) then
            deallocate(gradY)
        endif

        allocate(gradX(nx, ny), stat = ierr)
        allocate(gradY(nx, ny), stat = ierr)
        allocate(dummy(nx, ny), stat = ierr)
        
        if (present(accuracyOrder)) then
            call getFDcoefficients(coefficients, relPos, derOrder, accuracyOrder, scheme=CENTRAL)
        else
            call getFDcoefficients(coefficients, relPos, derOrder, 4, scheme=CENTRAL)
        endif

        gradX = 0
        do i = 1, size(coefficients)
            gradX = gradX + coefficients(i) * cshift(phi, shift = relPos(i), dim=1)
        end do

        gradY = 0
        do i = 1, size(coefficients)
            gradY = gradY + coefficients(i) * cshift(phi, shift = relPos(i), dim=2)
        end do

        if (present(accuracyOrder)) then
            call getFDcoefficients(coefficients, relPos, derOrder, accuracyOrder, scheme=FORWARD)
        else
            call getFDcoefficients(coefficients, relPos, derOrder, 4, scheme=FORWARD)
        endif

        dummy = 0
        do i = 1, size(coefficients)
            dummy = dummy + coefficients(i) * cshift(phi, shift = relPos(i), dim=1)
        end do
        gradX(1:size(coefficients),:) = dummy(1:size(coefficients),:)

        dummy = 0
        do i = 1, size(coefficients)
            dummy = dummy + coefficients(i) * cshift(phi, shift = relPos(i), dim=2)
        end do
        gradY(:,1:size(coefficients)) = dummy(:,1:size(coefficients))

        if (present(accuracyOrder)) then
            call getFDcoefficients(coefficients, relPos, derOrder, accuracyOrder, scheme=BACKWARD)
        else
            call getFDcoefficients(coefficients, relPos, derOrder, 4, scheme=BACKWARD)
        endif

        dummy = 0
        do i = 1, size(coefficients)
            dummy = dummy + coefficients(i) * cshift(phi, shift = relPos(i), dim=1)
        end do
        gradX(nx-size(coefficients)+1:nx,:) = dummy(nx-size(coefficients)+1:nx,:)
        
        dummy = 0
        do i = 1, size(coefficients)
            dummy = dummy + coefficients(i) * cshift(phi, shift = relPos(i), dim=2)
        end do
        gradY(:,ny-size(coefficients)+1:ny) = dummy(:,ny-size(coefficients)+1:ny)

        deallocate(dummy)
        gradX = gradX/dx
        gradY = gradY/dy

    end subroutine

    subroutine calcHozDivVertCurl(uvel, vvel, dxBottom, dxTop, dyLeft, dyRight, cellArea, horzDiv, vertCurl)
        ! Compute horizontal divergence and vertical curl using finite volumes.
        real(kind=real_kind), intent(in), dimension(:,:) :: uvel, vvel, dxBottom, dxTop, dyLeft, dyRight, cellArea
        real(kind=real_kind), intent(out), allocatable, dimension(:,:) :: horzDiv, vertCurl

        real(kind=real_kind), allocatable, dimension(:,:) :: gradX_uvel, gradY_uvel, gradX_vvel, gradY_vvel
        integer :: nx, ny, ierr, shapeArr(2)

        shapeArr = shape(uvel)

        nx = shapeArr(1)
        ny = shapeArr(2)

        !Make sure the shape of the arrays match

        if (.NOT. all(shape(vvel) .EQ. shapeArr) .OR. &
            .NOT. all(shape(dxBottom) .EQ. shapeArr) .OR. &
            .NOT. all(shape(dxTop) .EQ. shapeArr) .OR. & 
            .NOT. all(shape(dyLeft) .EQ. shapeArr) .OR. &
            .NOT. all(shape(dyRight) .EQ. shapeArr) .OR. &
            .NOT. all(shape(cellArea) .EQ.shapeArr)) then

                stop "calcHozDivVertCurl:: shape of array inconsistent"
        endif

        if (allocated(horzDiv)) then
            deallocate(horzDiv)
        endif

        if (allocated(vertCurl)) then
            deallocate(vertCurl)
        endif

        allocate(horzDiv(nx, ny), stat = ierr)
        allocate(vertCurl(nx, ny), stat = ierr)

        call calcGradFV(uvel, dxBottom, dxTop, dyLeft, dyRight, cellArea, gradX_uvel, gradY_uvel)
        call calcGradFV(vvel, dxBottom, dxTop, dyLeft, dyRight, cellArea, gradX_vvel, gradY_vvel)

        horzDiv = gradX_uvel + gradY_vvel
        vertCurl = gradX_vvel - gradY_uvel
        
        deallocate(gradX_uvel, gradY_uvel, gradX_vvel, gradY_vvel, stat=ierr)
    end subroutine

    subroutine calcCGridDivCurl(uvel, vvel, lon, lat, horzDiv, vertCurl)
        ! Compute conservative divergence and circulation curl on a spherical
        ! Arakawa C grid.  For a global grid, uvel and vvel both contain nx
        ! longitude faces and the east-west seam is wrapped periodically.
        real(kind=real_kind), intent(in) :: uvel(:,:), vvel(:,:), lon(:), lat(:)
        real(kind=real_kind), allocatable, intent(out) :: horzDiv(:,:), vertCurl(:,:)
        integer :: nx, ny, i, j
        real(kind=real_kind) :: dlon, dlat, latSouth, latNorth, area
        real(kind=real_kind) :: dyCell, dxSouth, dxNorth, dyV
        real(kind=real_kind) :: dxSouthCurl, dxNorthCurl

        nx = size(lon)
        ny = size(lat)
        if (size(uvel,1) /= nx .or. size(uvel,2) /= ny .or. &
            size(vvel,1) /= nx .or. size(vvel,2) /= ny-1) then
            error stop 'calcCGridDivCurl: inconsistent C-grid dimensions'
        endif

        dlon = lon(2)-lon(1)
        dlat = lat(2)-lat(1)
        allocate(horzDiv(nx,ny-2), vertCurl(nx,ny-1))

        ! rho-cell flux divergence: total face flux divided by exact
        ! spherical cell area.
        do j=2,ny-1
            latSouth = 0.5_real_kind*(lat(j-1)+lat(j))
            latNorth = 0.5_real_kind*(lat(j)+lat(j+1))
            dyCell = real(radius,real_kind)*(latNorth-latSouth)
            dxSouth = real(radius,real_kind)*cos(latSouth)*dlon
            dxNorth = real(radius,real_kind)*cos(latNorth)*dlon
            area = real(radius,real_kind)**2 * dlon * (sin(latNorth)-sin(latSouth))
            do i=1,nx
                horzDiv(i,j-1) = ((uvel(i,j)-uvel(mod(i-2+nx,nx)+1,j))*dyCell + &
                    vvel(i,j)*dxNorth - vvel(i,j-1)*dxSouth) / area
            enddo
        enddo

        ! psi-corner circulation curl divided by the exact dual-cell area.
        do j=1,ny-1
            dyV = real(radius,real_kind)*(lat(j+1)-lat(j))
            do i=1,nx
                dxSouthCurl = real(radius,real_kind)*cos(lat(j))*dlon
                dxNorthCurl = real(radius,real_kind)*cos(lat(j+1))*dlon
                area = real(radius,real_kind)**2 * dlon * (sin(lat(j+1))-sin(lat(j)))
                vertCurl(i,j) = ((vvel(mod(i,nx)+1,j)-vvel(i,j))*dyV + &
                    uvel(i,j)*dxSouthCurl - uvel(i,j+1)*dxNorthCurl) / area
            enddo
        enddo
    end subroutine

    subroutine calcHozDivVertCurlFD(uvel, vvel, dx, dy, lat, horzDiv, vertCurl)
        ! Compute spherical divergence and relative vertical curl with finite differences.
        !
        ! uvel and vvel are eastward and northward components, while dx and dy
        ! are physical distances.  The latitude-dependent connection terms are
        ! therefore -v*tan(lat)/R in divergence and +u*tan(lat)/R in curl.
        real(kind=real_kind), intent(in), dimension(:,:) :: uvel, vvel, dx, dy, lat
        real(kind=real_kind), intent(out), dimension(:,:) :: horzDiv, vertCurl

        real(kind=real_kind), allocatable, dimension(:,:) :: gradX_uvel, gradY_uvel, gradX_vvel, gradY_vvel
        integer :: nx, ny, ierr, shapeArr(2)

        shapeArr = shape(uvel)

        nx = shapeArr(1)
        ny = shapeArr(2)

        !Make sure the shape of the arrays match

        if (.NOT. all(shape(vvel) .EQ. shapeArr) .OR. &
            .NOT. all(shape(dx) .EQ. shapeArr) .OR. &
            .NOT. all(shape(dy) .EQ.shapeArr) .OR. &
            .NOT. all(shape(lat) .EQ.shapeArr)) then
                print *, shapeArr, shape(vvel), shape(dx), shape(dy), shape(lat)
                stop "calcHozDivVertCurl:: shape of array inconsistent"
        endif

        allocate(gradX_uvel(nx, ny), gradY_uvel(nx, ny))
        allocate(gradX_vvel(nx, ny), gradY_vvel(nx, ny))

        call calcGradFD(uvel, dx, dy, gradX_uvel, gradY_uvel)
        call calcGradFD(vvel, dx, dy, gradX_vvel, gradY_vvel)

        horzDiv = gradX_uvel + gradY_vvel - vvel * tan(lat) / radius
        vertCurl = gradX_vvel - gradY_uvel + uvel * tan(lat) / radius
        
        deallocate(gradX_uvel, gradY_uvel, gradX_vvel, gradY_vvel, stat=ierr)
    end subroutine

    ! Recover poloidal and toroidal velocity components from potentials.
    subroutine getPolTorVel(psi, phi, centerDX, centerDy, dxBottom, dxTop, dyLeft, dyRight, cellArea, &
                            polUvel, torUvel, polVvel, torVvel)
        real(kind=real_kind), intent(in), dimension(:,:) :: psi, phi, centerDX, centerDy, dxBottom, &
                                                            dxTop, dyLeft, dyRight, cellArea
        real(kind=real_kind), intent(out), dimension(:,:) :: polUvel, torUvel, polVvel, torVvel

        real(kind=real_kind), allocatable, dimension(:,:) :: gradX_psi, gradY_psi, gradX_phi, gradY_phi

        !call calcGradFV(psi, dxBottom, dxTop, dyLeft, dyRight, cellArea, gradX_psi, gradY_psi)

        call calcGradFD(psi, centerDx, centerDy, gradX_psi, gradY_psi)
        print*, 'gradients psi calculation complete'
        
        !call calcGradFV(phi, dxBottom, dxTop, dyLeft, dyRight, cellArea, gradX_phi, gradY_phi)

        call calcGradFD(phi, centerDx, centerDy, gradX_phi, gradY_phi)

        print*, 'gradients calculation complete'

        polUvel = -gradX_phi
        polVvel = -gradY_phi

        torUvel = gradY_psi
        torVvel = -gradX_psi
    end subroutine

    pure subroutine biased_derivative(k,n,step,wrap,index,weight)
        ! Third-order D+ = (-2,-3,6,-1)/(6h) at offsets -1:2.
        ! D- is its negative reflection. Unlike centered differences both
        ! see the alternating mode. Use first differences at open ends.
        integer, intent(in) :: k,n,step
        logical, intent(in) :: wrap
        integer, intent(out) :: index(4)
        real(real_kind), intent(out) :: weight(4)
        index = k + step*[-1,0,1,2]
        weight = step*[-2,-3,6,-1]/6.0_real_kind
        if (wrap) then
            index = modulo(index-1,n)+1
        else if (minval(index)<1 .or. maxval(index)>n) then
            weight = step*[0,-1,1,0]
            ! Regional exterior ghosts: phi=0 east/north, psi=0 west/south.
            where (index<1 .or. index>n)
                weight = 0
                index = k
            end where
        endif
    end subroutine

    pure subroutine native_row(i,j,nx,ny,global,east,dx,dy,cols,w)
        ! Shared by PETSc assembly and output. First four coefficients
        ! act on phi, last four on psi. Columns are zero-based.
        integer, intent(in) :: i,j,nx,ny
        logical, intent(in) :: global,east
        real(real_kind), intent(in) :: dx,dy
        integer, intent(out) :: cols(8)
        real(real_kind), intent(out) :: w(8)
        integer :: a(4),b(4)
        if (east) then
            call biased_derivative(i,nx,1,global,a,w(:4))
            call biased_derivative(j,ny-merge(1,0,global),-1,.false.,b,w(5:))
            cols(:4) = a-1+(j-1)*nx
            cols(5:) = nx*ny+i-1+(b-1)*nx
            w(:4) = -w(:4)/dx
            w(5:) = w(5:)/dy
        else
            call biased_derivative(j,ny,1,.false.,a,w(:4))
            call biased_derivative(i,nx,-1,global,b,w(5:))
            cols(:4) = i-1+(a-1)*nx
            cols(5:) = nx*ny+b-1+(j-1)*nx
            w(:4) = -w(:4)/dy
            w(5:) = -w(5:)/dx
        endif
    end subroutine

    pure function native_dx(dx,latitude,j,nx,global) result(width)
        ! The auxiliary southern cap equation needs a finite zonal scale.
        real(real_kind), intent(in) :: dx,latitude(:)
        integer, intent(in) :: j,nx
        logical, intent(in) :: global
        real(real_kind) :: width
        width = dx
        if (global) then
            width = radius*2*acos(-1.0_real_kind)/nx
            if (j==1) then
                width = width*cos(0.5_real_kind*(latitude(1)+latitude(2)))
            else
                width = width*cos(latitude(j))
            endif
        endif
    end function

    subroutine native_velocity(phi,psi,dx,dy,lat,global,pu,tu,pv,tv)
        real(real_kind), intent(in) :: phi(:,:),psi(:,:),dx(:,:),dy(:,:),lat(:,:)
        logical, intent(in) :: global
        real(real_kind), intent(out) :: pu(:,:),tu(:,:),pv(:,:),tv(:,:)
        real(real_kind), allocatable :: potentials(:)
        real(real_kind) :: w(8),width
        integer :: nx,ny,i,j,cols(8)
        nx=size(phi,1)
        ny=size(phi,2)
        allocate(potentials(0:2*nx*ny-1))
        ! Avoid full-domain RESHAPE temporaries on rank zero's stack.
        do j=1,ny
            potentials((j-1)*nx:j*nx-1)=phi(:,j)
            potentials((ny+j-1)*nx:(ny+j)*nx-1)=psi(:,j)
        end do
        pu=0; tu=0; pv=0; tv=0
        do j=1,ny-merge(1,0,global)
            do i=1,nx
                width=native_dx(dx(i,j),lat(i,:),j,nx,global)
                if (.not.global .or. j>1) then
                    call native_row(i,j,nx,ny,global,.true.,width,dy(i,j),cols,w)
                    pu(i,j)=dot_product(w(:4),potentials(cols(:4)))
                    tu(i,j)=dot_product(w(5:),potentials(cols(5:)))
                endif
                call native_row(i,j,nx,ny,global,.false.,width,dy(i,j),cols,w)
                pv(i,j)=dot_product(w(:4),potentials(cols(:4)))
                tv(i,j)=dot_product(w(5:),potentials(cols(5:)))
            end do
        end do
    end subroutine

    pure function regional_fv_face(latitude, dx, j, east) result(face)
        ! Normal center distance and tangential face length on a regional lon/lat grid.
        ! Extend the first/last latitude spacing by half a cell at open ends.
        real(real_kind), intent(in) :: latitude(:), dx
        integer, intent(in) :: j
        logical, intent(in) :: east
        type(fv_face) :: face
        integer :: lo, hi

        if (east) then
            lo = max(1,j-1)
            hi = min(size(latitude),j+1)
            face%distance = dx
            face%length = radius*(latitude(hi)-latitude(lo))/(hi-lo)
        else
            face%distance = radius*(latitude(j+1)-latitude(j))
            face%length = dx*cos(0.5_real_kind*(latitude(j)+latitude(j+1)))/cos(latitude(j))
        endif
        ! Squared row weight gives integrated flux and circulation in A^T b.
        face%weight = sqrt(face%distance*face%length)
    end function regional_fv_face

    subroutine getPolTorVelFD(psi, phi, centerDX, centerDy, lat, targetU, targetV, polUvel, torUvel, polVvel, torVvel, &
                              active, return_faces)
        ! Apply the same velocity operator used by the solve, then return A-grid data to centers.
        use interpolation, only: midpoints
        real(real_kind), intent(in) :: psi(:,:), phi(:,:), centerDX(:,:), centerDy(:,:), lat(:,:), targetU(:,:), targetV(:,:)
        logical, intent(in) :: active(:,:)
        logical, optional, intent(in) :: return_faces
        real(real_kind), intent(out) :: polUvel(:,:), torUvel(:,:), polVvel(:,:), torVvel(:,:)
        real(real_kind), allocatable :: cpol_u(:,:), ctor_u(:,:), cpol_v(:,:), ctor_v(:,:)
        logical, allocatable :: wet_face(:)
        logical :: periodic, faces
        integer :: nx, ny, i, j, ip, im, nu, order
        real(real_kind) :: dx_face, dy_face, dlon, dlat
        type(fv_face) :: face

        nx = size(phi,1)
        ny = size(phi,2)
        periodic = config%domain_type == 'global'
        faces = config%grid_type == 'C'
        if (present(return_faces)) faces = return_faces
        order = config%velocity_interpolation_order
        nu = merge(nx,nx-1,periodic)
        dlon = 2*acos(-1.0_real_kind)/nx
        dlat = sum(lat(1,2:ny)-lat(1,1:ny-1))/(ny-1)

        if (config%discretization == 'native_a') then
            call native_velocity(phi,psi,centerDX,centerDY,lat,periodic,polUvel,torUvel,polVvel,torVvel)
            if (periodic) then
                ! Unsolved coordinate-singular components, excluded from norms.
                polUvel(:,[1,ny]) = targetU(:,[1,ny])
                polVvel(:,ny) = targetV(:,ny)
            endif
            return
        endif

        ! Differentiate at the same faces and with the same metrics as the
        ! C-grid system, regardless of the requested output placement.
        allocate(cpol_u(nu,ny), ctor_u(nu,ny), cpol_v(nx,ny-1), ctor_v(nx,ny-1))
        cpol_u = 0
        ctor_u = 0
        cpol_v = 0
        ctor_v = 0
        do j = merge(2,1,periodic), merge(ny-1,ny,periodic)
            do i = 1, nu
                ip = mod(i,nx)+1
                if (periodic) then
                    dx_face = radius*cos(lat(i,j))*dlon
                    dy_face = radius*dlat
                else
                    if (.not. active(i,j) .or. .not. active(ip,j)) cycle
                    dx_face = centerDX(i,j)
                    dy_face = centerDy(i,j)
                    if (config%discretization == 'finite_volume') then
                        face = regional_fv_face(lat(i,:),centerDX(i,j),j,.true.)
                        dx_face = face%distance
                        dy_face = face%length
                    endif
                endif
                cpol_u(i,j) = -(phi(ip,j)-phi(i,j))/dx_face
                ! Outside the regional patch psi is zero, not periodic.
                ctor_u(i,j) = psi(i,j)/dy_face
                if (j > 1) ctor_u(i,j) = (psi(i,j)-psi(i,j-1))/dy_face
            end do
        end do
        do j = 1, ny-1
            do i = 1, nx
                if (periodic) then
                    dx_face = radius*cos(0.5_real_kind*(lat(i,j)+lat(i,j+1)))*dlon
                    dy_face = radius*dlat
                else
                    if (.not. active(i,j) .or. .not. active(i,j+1)) cycle
                    dx_face = 0.5_real_kind*(centerDX(i,j)+centerDX(i,j+1))
                    dy_face = 0.5_real_kind*(centerDy(i,j)+centerDy(i,j+1))
                    if (config%discretization == 'finite_volume') then
                        face = regional_fv_face(lat(i,:),centerDX(i,j),j,.false.)
                        dx_face = face%length
                        dy_face = face%distance
                    endif
                endif
                cpol_v(i,j) = -(phi(i,j+1)-phi(i,j))/dy_face
                if (.not. periodic .and. i == 1) then
                    ctor_v(i,j) = -psi(i,j)/dx_face
                    cycle
                endif
                im = modulo(i-2,nx)+1
                ctor_v(i,j) = -(psi(i,j)-psi(im,j))/dx_face
            end do
        end do

        polUvel = 0
        torUvel = 0
        polVvel = 0
        torVvel = 0
        if (faces) then
            polUvel(:nu,:) = cpol_u
            torUvel(:nu,:) = ctor_u
            polVvel(:,:ny-1) = cpol_v
            torVvel(:,:ny-1) = ctor_v
            return
        endif

        ! The midpoint between east faces i and i+1 is center i+1.
        allocate(wet_face(max(nu,ny-1)))
        do j = merge(2,1,periodic), merge(ny-1,ny,periodic)
            wet_face(:nx-1) = active(:nx-1,j) .and. active(2:,j)
            if (periodic) then
                wet_face(nx) = active(nx,j) .and. active(1,j)
                polUvel(:,j) = cshift(midpoints(cpol_u(:,j),wet_face(:nu),order,.true.),-1)
                torUvel(:,j) = cshift(midpoints(ctor_u(:,j),wet_face(:nu),order,.true.),-1)
            else
                polUvel(2:nx-1,j) = midpoints(cpol_u(:,j),wet_face(:nu),order,.false.)
                torUvel(2:nx-1,j) = midpoints(ctor_u(:,j),wet_face(:nu),order,.false.)
                polUvel([1,nx],j) = cpol_u([1,nu],j)
                torUvel([1,nx],j) = ctor_u([1,nu],j)
            endif
        end do
        do i = 1, nx
            wet_face(:ny-1) = active(i,:ny-1) .and. active(i,2:)
            polVvel(i,2:ny-1) = midpoints(cpol_v(i,:),wet_face(:ny-1),order,.false.)
            torVvel(i,2:ny-1) = midpoints(ctor_v(i,:),wet_face(:ny-1),order,.false.)
        end do
        if (periodic) then
            ! At the poles alone the local basis is singular. Keep the input
            ! convention there, but never overwrite the first interior rows.
            polUvel(:,[1,ny]) = targetU(:,[1,ny])
            polVvel(:,[1,ny]) = targetV(:,[1,ny])
        else
            polVvel(:,[1,ny]) = cpol_v(:,[1,ny-1])
            torVvel(:,[1,ny]) = ctor_v(:,[1,ny-1])
        endif
        where (.not. active)
            polUvel = 0
            polVvel = 0
            torUvel = 0
            torVvel = 0
        end where
    end subroutine getPolTorVelFD


    subroutine getFDcoefficients(coefficients, relPos, derOrder, accuracyOrder, scheme)
        ! Construct finite-difference coefficients for the requested stencil.
        integer, intent(in) :: derOrder, accuracyOrder, scheme
        ! scheme are for the edge of the grid, 
        ! if 1 provides forward, if -1 backward FD scheme, if 0  use centeral FD scheme

        real(kind=real_kind), intent(out), allocatable :: coefficients(:)
        integer, intent(out), allocatable :: relPos(:)

        integer :: ncoeffs, ierr

        ncoeffs = derOrder + accuracyOrder
        if (allocated(coefficients)) then
            deallocate(coefficients, relPos)
        endif
        
        allocate(coefficients(ncoeffs), relPos(ncoeffs), stat=ierr)

        coefficients(:) = 0.0

        select case (derOrder) ! first or second derivative
        case (1) ! First derivative
            select case(scheme) ! forward central or backward scheme
            case(0) ! central scheme
                select case (accuracyOrder)
                case (2)
                    coefficients(1) = -0.5
                    coefficients(2) = 0.0
                    coefficients(3) = 0.5

                    relPos(1) = -1
                    relPos(2) = 0
                    relPos(3) = 1

                case (4)
                    coefficients(1) = 1.0/12.0
                    coefficients(2) = -2.0/3.0
                    coefficients(3) = 0.0
                    coefficients(4) = 2.0/3.0
                    coefficients(5) = -1.0/12.0

                    relPos(1) = -2
                    relPos(2) = -1
                    relPos(3) = 0
                    relPos(4) = 1
                    relPos(5) = 2

                case (6)
                    coefficients(1) = -1.0/60.0
                    coefficients(2) = 3.0/20.0
                    coefficients(3) = -3.0/4.0
                    coefficients(4) = 0.0
                    coefficients(5) = 3.0/4.0
                    coefficients(6) = -3.0/20.0
                    coefficients(7) = 1.0/60.0


                    relPos(1) = -3
                    relPos(2) = -2
                    relPos(3) = -1
                    relPos(4) = 0
                    relPos(5) = 1
                    relPos(6) = 2
                    relPos(7) = 3
                    
                end select

            case(1) ! Forward Scheme
                select case (accuracyOrder)
                case (2)
                    coefficients(1) = -3.0/2.0
                    coefficients(2) = 2.0
                    coefficients(3) = -1.0/2.0

                    relPos(1) = 0
                    relPos(2) = 1
                    relPos(3) = 2

                case (4)
                    coefficients(1) = -25/12
                    coefficients(2) = 4.0
                    coefficients(3) = -3.0
                    coefficients(4) = 4.0/3.0
                    coefficients(5) = -1.0/4.0

                    relPos(1) = 0
                    relPos(2) = 1
                    relPos(3) = 2
                    relPos(4) = 3
                    relPos(5) = 4

                case (6)
                    coefficients(1) = -49.0/20.0
                    coefficients(2) = 6.0
                    coefficients(3) = -15.0/2.0
                    coefficients(4) = 20.0/3.0
                    coefficients(5) = -15.0/4.0
                    coefficients(6) = 6.0/5.0
                    coefficients(7) = -1.0/6.0

                    relPos(1) = 0
                    relPos(2) = 1
                    relPos(3) = 2
                    relPos(4) = 3
                    relPos(5) = 4
                    relPos(6) = 5
                    relPos(7) = 6
                end select


            case(-1)! Backward Scheme
                select case (accuracyOrder)
                case (2)
                    coefficients(3) = 3.0/2.0
                    coefficients(2) = -2.0
                    coefficients(1) = 1.0/2.0

                    relPos(1) = -2
                    relPos(2) = -1
                    relPos(3) = 0

                case (4)
                    coefficients(5) = 25/12
                    coefficients(4) = -4.0
                    coefficients(3) = 3.0
                    coefficients(2) = -4.0/3.0
                    coefficients(1) = 1.0/4.0

                    relPos(1) = -4
                    relPos(2) = -3
                    relPos(3) = -2
                    relPos(4) = -1
                    relPos(5) = 0

                case (6)
                    coefficients(7) = 49.0/20.0
                    coefficients(6) = -6.0
                    coefficients(5) = 15.0/2.0
                    coefficients(4) = -20.0/3.0
                    coefficients(3) = 15.0/4.0
                    coefficients(2) = -6.0/5.0
                    coefficients(1) = 1.0/6.0

                    relPos(1) = -6
                    relPos(2) = -5
                    relPos(3) = -4
                    relPos(4) = -3
                    relPos(5) = -2
                    relPos(6) = -1
                    relPos(7) = 0
                end select
            end select

        case (2) ! Second Derivative
            select case(scheme) ! forward central or backward scheme
            case(0) ! Cenbtral Scheme
                deallocate(coefficients)
                allocate(coefficients(derOrder + accuracyOrder - 1))
                deallocate(relPos)
                allocate(relPos(derOrder + accuracyOrder - 1))
                select case (accuracyOrder)
                case (2)
                    coefficients(1) = 1.0
                    coefficients(2) = -2.0
                    coefficients(3) = 1.0

                    relPos(1) = -1
                    relPos(2) = 0
                    relPos(3) = 1

                case (4)
                    coefficients(1) = -1.0/12.0
                    coefficients(2) = 4.0/3.0
                    coefficients(3) = -5.0/2.0
                    coefficients(4) = 4.0/3.0
                    coefficients(5) = -1.0/12.0

                    relPos(1) = -2
                    relPos(2) = -1
                    relPos(3) = 0
                    relPos(4) = 1
                    relPos(5) = 2

                case (6)
                    coefficients(1) = 1.0/90.0
                    coefficients(2) = -3.0/20.0
                    coefficients(3) = 3.0/2.0
                    coefficients(4) = -49.0/18.0
                    coefficients(5) = 3.0/2.0
                    coefficients(6) = -3.0/20.0
                    coefficients(7) = 1.0/90.0

                    relPos(1) = -3
                    relPos(2) = -2
                    relPos(3) = -1
                    relPos(4) = 0
                    relPos(5) = 1
                    relPos(6) = 2
                    relPos(7) = 3
                end select
            case(1) ! Forward Scheme
                select case (accuracyOrder)
                case (2)
                    coefficients(1) = 2.0
                    coefficients(2) = -5.0
                    coefficients(3) = 4.0
                    coefficients(4) = -1.0

                    relPos(1) = 0
                    relPos(2) = 1
                    relPos(3) = 2
                    relPos(4) = 3

                case (4)
                    coefficients(1) = 15.0/4.0
                    coefficients(2) = -77.0/6.0
                    coefficients(3) = 107.0/6.0
                    coefficients(4) = -13
                    coefficients(5) = 61.0/12.0
                    coefficients(6) = -5.0/6.0

                    relPos(1) = 0
                    relPos(2) = 1
                    relPos(3) = 2
                    relPos(4) = 3
                    relPos(5) = 4
                    relPos(6) = 5

                case (6)
                    coefficients(1) = 469.0/90.0
                    coefficients(2) = -223.0/10.0
                    coefficients(3) = 879.0/20.0
                    coefficients(4) = -949.0/18.0
                    coefficients(5) = 41.0
                    coefficients(6) = -201/10.0
                    coefficients(7) = 1019.0/180.0
                    coefficients(8) = -7.0/10.0

                    relPos(1) = 0
                    relPos(2) = 1
                    relPos(3) = 2
                    relPos(4) = 3
                    relPos(5) = 4
                    relPos(6) = 5
                    relPos(7) = 6
                    relPos(8) = 7
                end select
            case(-1)! Backward Scheme
                select case (accuracyOrder)
                case (2)
                    coefficients(4) = 2.0
                    coefficients(3) = -5.0
                    coefficients(2) = 4.0
                    coefficients(1) = -1.0

                    relPos(1) = -3
                    relPos(2) = -2
                    relPos(3) = -1
                    relPos(4) = 0

                case (4)
                    coefficients(6) = 15.0/4.0
                    coefficients(5) = -77.0/6.0
                    coefficients(4) = 107.0/6.0
                    coefficients(3) = -13
                    coefficients(2) = 61.0/12.0
                    coefficients(1) = -5.0/6.0

                    relPos(1) = -5
                    relPos(2) = -4
                    relPos(3) = -3
                    relPos(4) = -2
                    relPos(5) = -1
                    relPos(6) = 0

                case (6)
                    coefficients(8) = 469.0/90.0
                    coefficients(7) = -223.0/10.0
                    coefficients(6) = 879.0/20.0
                    coefficients(5) = -949.0/18.0
                    coefficients(4) = 41.0
                    coefficients(3) = -201/10.0
                    coefficients(2) = 1019.0/180.0
                    coefficients(1) = -7.0/10.0

                    relPos(1) = -7
                    relPos(2) = -6
                    relPos(3) = -5
                    relPos(4) = -4
                    relPos(5) = -3
                    relPos(6) = -2
                    relPos(7) = -1
                    relPos(8) = 0
                end select
            end select
        
        end select
    end subroutine

    ! Build an output filename by replacing the input-file suffix.
    SUBROUTINE makeFileName(readFileName, suffix)
        IMPLICIT NONE
        CHARACTER(LEN=*), INTENT(IN) :: readFileName
        CHARACTER(LEN=filename_len), INTENT(OUT) :: suffix
        INTEGER :: length
    
        ! Get the length of the string excluding trailing spaces
        length = LEN_TRIM(trim(adjustl(readFileName)))
    
        ! Trim the last three characters if the string is longer than three characters
        IF (length > 3) THEN
            suffix = trim(adjustl(readFileName(:length-3)))//trim(adjustl(suffix))
        ELSE
            suffix = trim(adjustl(readFileName))//trim(adjustl(suffix))
        ENDIF
        
    END SUBROUTINE makeFileName
end module
