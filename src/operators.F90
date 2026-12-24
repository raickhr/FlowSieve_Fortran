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

    logical function collocated_a()
        ! A -> C transfers the RHS to faces before solving. C -> A transfers
        ! the result back to centers only after the staggered solve.
        collocated_a = config%grid_type == 'A' .and. config%output_grid == 'A'
    end function

    pure subroutine potential_derivative(k,n,step,wrap,index,weight)
        integer, intent(in) :: k,n,step
        logical, intent(in) :: wrap
        integer, intent(out) :: index(2)
        real(real_kind), intent(out) :: weight(2)
        weight = [-0.5_real_kind,0.5_real_kind]
        if (wrap) then
            index = modulo([k-2,k],n)+1
            return
        endif
        ! Same D0 for both potentials. At the outer half-cell boundaries
        ! reflect phi evenly west/south and oddly east/north, psi oppositely.
        ! This pairs D_psi = -transpose(D_phi) and removes the odd-grid null mode.
        index = [max(1,k-1),min(n,k+1)]
        if (k==1) weight(1) = -0.5_real_kind*step
        if (k==n) weight(2) = -0.5_real_kind*step
    end subroutine

    pure subroutine centered_row(i,j,nx,ny,global,east,dx,dy,cols,w)
        ! First pair acts on phi, second on psi. PETSc columns are zero-based.
        integer, intent(in) :: i,j,nx,ny
        logical, intent(in) :: global,east
        real(real_kind), intent(in) :: dx,dy
        integer, intent(out) :: cols(4)
        real(real_kind), intent(out) :: w(4)
        integer :: a(2),b(2),cap
        cap=merge(1,0,global)
        if (east) then
            call potential_derivative(i,nx,1,global,a,w(:2))
            call potential_derivative(j-cap,ny-2*cap,-1,.false.,b,w(3:))
            cols(:2) = a-1+(j-1)*nx
            cols(3:) = nx*ny+i-1+(b+cap-1)*nx
            w(:2) = -w(:2)/dx
            w(3:) = w(3:)/dy
        else
            call potential_derivative(j-cap,ny-2*cap,1,.false.,a,w(:2))
            call potential_derivative(i,nx,-1,global,b,w(3:))
            cols(:2) = i-1+(a+cap-1)*nx
            cols(3:) = nx*ny+b-1+(j-1)*nx
            w(:2) = -w(:2)/dy
            w(3:) = -w(3:)/dx
        endif
    end subroutine

    subroutine centered_velocity(phi,psi,dx,dy,global,pu,tu,pv,tv)
        real(real_kind), intent(in) :: phi(:,:),psi(:,:),dx(:,:),dy(:,:)
        logical, intent(in) :: global
        real(real_kind), intent(out) :: pu(:,:),tu(:,:),pv(:,:),tv(:,:)
        real(real_kind), allocatable :: potentials(:)
        real(real_kind) :: w(4)
        integer :: nx,ny,i,j,cols(4),cap
        nx=size(phi,1)
        ny=size(phi,2)
        cap=merge(1,0,global)
        allocate(potentials(0:2*nx*ny-1))
        do j=1,ny
            potentials((j-1)*nx:j*nx-1)=phi(:,j)
            potentials((ny+j-1)*nx:(ny+j)*nx-1)=psi(:,j)
        end do
        pu=0; tu=0; pv=0; tv=0
        do j=1+cap,ny-cap
            do i=1,nx
                call centered_row(i,j,nx,ny,global,.true.,dx(i,j),dy(i,j),cols,w)
                pu(i,j)=dot_product(w(:2),potentials(cols(:2)))
                tu(i,j)=dot_product(w(3:),potentials(cols(3:)))
                call centered_row(i,j,nx,ny,global,.false.,dx(i,j),dy(i,j),cols,w)
                pv(i,j)=dot_product(w(:2),potentials(cols(:2)))
                tv(i,j)=dot_product(w(3:),potentials(cols(3:)))
            end do
        end do
    end subroutine

    pure function cgrid_face(latitude, dx, j, east, nx) result(face)
        ! Normal center distance and tangential face length on a rectilinear lon/lat grid.
        ! Extend the first/last latitude spacing by half a cell at open ends.
        real(real_kind), intent(in) :: latitude(:), dx
        integer, intent(in) :: j,nx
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
            if (config%domain_type == 'global') then
                face%length = radius*2*acos(-1.0_real_kind)/nx
            else
                face%length = dx/cos(latitude(j))
            endif
            face%length = face%length*cos(0.5_real_kind*(latitude(j)+latitude(j+1)))
        endif
        ! Squared row weight gives integrated flux and circulation in A^T b.
        face%weight = sqrt(face%distance*face%length)
    end function cgrid_face

    subroutine input_faces(u,v,wet,uf,vf)
        ! Shared transfer for the velocity RHS and the saved reconstruction target.
        use interpolation, only: midpoints
        real(real_kind), intent(in) :: u(:,:),v(:,:)
        logical, intent(in) :: wet(:,:)
        real(real_kind), intent(out) :: uf(:,:),vf(:,:)
        integer :: i,j,order
        logical :: periodic
        if (config%grid_type == 'C') then
            uf=u(:size(uf,1),:)
            vf=v(:,:size(vf,2))
            return
        endif
        periodic=config%domain_type=='global'
        order=config%velocity_interpolation_order
        do j=1,size(u,2)
            uf(:,j)=midpoints(u(:,j),wet(:,j),order,periodic)
        end do
        do i=1,size(v,1)
            vf(i,:)=midpoints(v(i,:),wet(i,:),order,.false.)
        end do
    end subroutine

    subroutine getPolTorVelFD(psi, phi, centerDX, centerDy, lat, targetU, targetV, polUvel, torUvel, polVvel, torVvel, active)
        real(real_kind), intent(in) :: psi(:,:), phi(:,:), centerDX(:,:), centerDy(:,:), lat(:,:), targetU(:,:), targetV(:,:)
        logical, intent(in) :: active(:,:)
        real(real_kind), intent(out) :: polUvel(:,:), torUvel(:,:), polVvel(:,:), torVvel(:,:)
        logical :: periodic
        integer :: nx, ny, i, j, ip, im, nu
        type(fv_face) :: face
        nx=size(phi,1)
        ny=size(phi,2)
        periodic=config%domain_type=='global'
        if (collocated_a()) then
            call centered_velocity(phi,psi,centerDX,centerDy,periodic,polUvel,torUvel,polVvel,torVvel)
            if (periodic) then
                ! Coordinate singularities are not fitted or included in diagnostics.
                polUvel(:,[1,ny])=targetU(:,[1,ny])
                polVvel(:,[1,ny])=targetV(:,[1,ny])
            endif
            return
        endif
        nu=merge(nx,nx-1,periodic)
        polUvel=0; torUvel=0; polVvel=0; torVvel=0
        do j=merge(2,1,periodic),merge(ny-1,ny,periodic)
            do i=1,nu
                ip=mod(i,nx)+1
                if (.not.active(i,j).or..not.active(ip,j)) cycle
                face=cgrid_face(lat(i,:),centerDX(i,j),j,.true.,nx)
                polUvel(i,j)=(phi(i,j)-phi(ip,j))/face%distance
                torUvel(i,j)=psi(i,j)/face%length
                if (j>1) torUvel(i,j)=(psi(i,j)-psi(i,j-1))/face%length
            end do
        end do
        do j=1,ny-1
            do i=1,nx
                if (.not.active(i,j).or..not.active(i,j+1)) cycle
                face=cgrid_face(lat(i,:),centerDX(i,j),j,.false.,nx)
                polVvel(i,j)=(phi(i,j)-phi(i,j+1))/face%distance
                im=modulo(i-2,nx)+1
                torVvel(i,j)=(psi(im,j)-psi(i,j))/face%length
            end do
        end do
    end subroutine getPolTorVelFD


    SUBROUTINE makeFileName(readFileName, suffix)
        IMPLICIT NONE
        CHARACTER(LEN=*), INTENT(IN) :: readFileName
        CHARACTER(LEN=filename_len), INTENT(INOUT) :: suffix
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
