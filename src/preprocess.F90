! Extend input fields before restriction, velocity interpolation and filtering.
module preprocess
    use, intrinsic :: ieee_arithmetic
    use kinds
    use constants
    use gridModule
    use mpiwrapper
    use fields
    use input_data_info
    implicit none
    
    contains

    


    subroutine laplaceSmoothLand()
        ! Apply the configured invalid/land fill independently to every field.
        integer :: counter, z_count

        call sanitize_invalid_fields()
        do counter = 1, num_scalar2D_fields
            call fill2d(scalar2D_fields(:,:,counter), config%scalar2D_fill_method(counter), config%scalar2D_fill_value(counter))
        end do
        do counter = 1, num_scalar3D_fields
            do z_count = 1, nzu
                call fill2d(scalar3D_fields(:,:,z_count,counter), config%scalar3D_fill_method(counter), config%scalar3D_fill_value(counter))
            end do
        end do
        do counter = 1, num_vector2D_fields
            call fill2d(vector2DX_fields(:,:,counter), config%vector2DX_fill_method(counter), config%vector2DX_fill_value(counter))
            call fill2d(vector2DY_fields(:,:,counter), config%vector2DY_fill_method(counter), config%vector2DY_fill_value(counter))
        end do
        do counter = 1, num_vector3D_fields
            do z_count = 1, nzu
                call fill2d(vector3DX_fields(:,:,z_count,counter), config%vector3DX_fill_method(counter), config%vector3DX_fill_value(counter))
                call fill2d(vector3DY_fields(:,:,z_count,counter), config%vector3DY_fill_method(counter), config%vector3DY_fill_value(counter))
                call fill2d(vector3DZ_fields(:,:,z_count,counter), config%vector3DZ_fill_method(counter), config%vector3DZ_fill_value(counter))
            end do
        end do
        if (taskid == MASTER) print *, 'configured land/invalid fill complete'
    end subroutine laplaceSmoothLand

    subroutine fill2d(field, method, value)
        ! Apply the component's fill rule to one horizontal slice; positive mask entries denote wet cells.
        real(kind=real_kind), intent(inout) :: field(:,:)
        character(len=*), intent(in) :: method
        real(kind=real_kind), intent(in) :: value
        real(real_kind), allocatable :: next(:,:)
        logical, allocatable :: known(:,:), updated(:,:)
        integer :: i, j, iteration, nx, ny, n
        real(real_kind) :: total

        nx = size(field,1)
        ny = size(field,2)
        where (.not. ieee_is_finite(field)) field = value
        where (grid_mask <= 0) field = value
        select case (trim(adjustl(method)))
        case ('constant', 'value')
            return
        case ('zero')
            where (grid_mask <= 0) field = 0
        case ('nearest')
            ! Propagate exactly one layer per sweep. A false halo keeps
            ! boundary lookups in bounds without relying on short circuiting.
            allocate(known(0:nx+1,0:ny+1), updated(nx,ny), next(nx,ny))
            known = .false.
            known(1:nx,1:ny) = grid_mask > 0
            do iteration = 1, nx + ny
                if (all(known(1:nx,1:ny))) exit
                next = field
                updated = known(1:nx,1:ny)
                do j = 1, ny
                    do i = 1, nx
                        if (known(i,j)) cycle
                        if (known(i-1,j)) then
                            next(i,j) = field(i-1,j)
                        else if (known(i+1,j)) then
                            next(i,j) = field(i+1,j)
                        else if (known(i,j-1)) then
                            next(i,j) = field(i,j-1)
                        else if (known(i,j+1)) then
                            next(i,j) = field(i,j+1)
                        else
                            cycle
                        endif
                        updated(i,j) = .true.
                    end do
                end do
                field = next
                known(1:nx,1:ny) = updated
            end do
        case ('harmonic', 'laplacian')
            ! Jacobi sweeps use the previous iterate, with fixed water
            ! values. Only longitude on a global grid can wrap.
            if (all(grid_mask > 0)) return
            allocate(next(nx,ny))
            next = field
            do iteration = 1, niter_laplace_smooth
                do j = 1, ny
                    do i = 1, nx
                        if (grid_mask(i,j) > 0) cycle
                        total = 0
                        n = 0
                        if (i > 1 .or. config%domain_type == 'global') then
                            total = total + field(modulo(i-2,nx)+1,j)
                            n = n+1
                        endif
                        if (i < nx .or. config%domain_type == 'global') then
                            total = total + field(mod(i,nx)+1,j)
                            n = n+1
                        endif
                        if (j > 1) then
                            total = total + field(i,j-1)
                            n = n+1
                        endif
                        if (j < ny) then
                            total = total + field(i,j+1)
                            n = n+1
                        endif
                        if (n > 0) next(i,j) = total/n
                    end do
                end do
                field = next
            end do
        case default
            error stop 'Unknown fill method: use nearest, harmonic, zero or constant'
        end select
    end subroutine fill2d

    subroutine laplaceSmoothLand_legacy()
        ! Smooth land-point values while preserving ocean values.
        integer :: num2D_fields, avg_num2D_fields, rem_num2D_fields, &
                   counter, z_count, iti, offset, procid, ii, jj

        integer, allocatable :: start_indices(:),&
                                end_indices(:), &
                                arr_num2D_fields_in_thisproc(:)

        real(kind=real_kind), allocatable :: all2D_fields(:,:,:), &
                                             dummy2D(:,:), &
                                             dummy2D_new(:,:)
        
        call sanitize_invalid_fields()
        num2D_fields = num_scalar2D_fields + (num_scalar3D_fields * nzu) + &
                       2*num_vector2D_fields + (3*num_vector3D_fields*nzu)

        if (taskid .EQ. 0) print *,' extending values at land points by laplace smoothing'

        allocate(start_indices(numtasks), &
                 end_indices(numtasks), &
                 arr_num2D_fields_in_thisproc(numtasks))

        allocate(all2D_fields(nxu, nyu, num2D_fields), &
                 dummy2D(nxu, nyu), &
                 dummy2D_new(nxu, nyu))

        offset = 1
        do counter=1, num_scalar2D_fields
            all2D_fields(:,:, offset) = scalar2D_fields(:,:, counter)
            offset = offset+1
        end do
        
        ! if (taskid .EQ. 0) print *,' 2d scalar fields'
        do counter=1, num_scalar3D_fields
            do z_count=1, nzu
                all2D_fields(:,:, offset) = scalar3D_fields(:, :, z_count, counter)
                offset = offset+1
            end do
        end do
        do counter=1, num_vector2D_fields
            all2D_fields(:,:, offset) = vector2DX_fields(:,:,counter)
            offset = offset + 1
            all2D_fields(:,:, offset) = vector2DY_fields(:,:,counter)
            offset = offset + 1
        end do
        do counter=1, num_vector3D_fields
            do z_count=1, nzu
                all2D_fields(:,:, offset) = vector3DX_fields(:,:,z_count,counter)
                offset = offset + 1
            end do
            do z_count=1, nzu
                all2D_fields(:,:, offset) = vector3DY_fields(:,:,z_count,counter)
                offset = offset + 1
            end do
            do z_count=1, nzu
                all2D_fields(:,:, offset) = vector3DZ_fields(:,:,z_count,counter)
                offset = offset + 1
            end do
        end do
        ! print *, 'num 2d fields', offset-1
        ! if (taskid .EQ. 0) print *,' 3d scalar fields'

        avg_num2D_fields = num2D_fields/numtasks
        rem_num2D_fields = mod(num2D_fields, numtasks)

        offset = 1

        do counter =1, numtasks
            if (counter .LE. rem_num2D_fields) then
                arr_num2D_fields_in_thisproc(counter) =  avg_num2D_fields + 1
            else
                arr_num2D_fields_in_thisproc(counter) = avg_num2D_fields
            endif
            
            if (arr_num2D_fields_in_thisproc(counter) > 0 ) then
                start_indices(counter) = offset
                end_indices(counter) = offset + arr_num2D_fields_in_thisproc(counter) -1
                offset = offset + arr_num2D_fields_in_thisproc(counter)
                
            else 
                start_indices(counter) = 0
                end_indices(counter) = 0 
            endif
        end do  
        
        call MPI_Barrier(MPI_COMM_WORLD, i_err)  
        ! Harmonic relaxation reference implementation.
        if (arr_num2D_fields_in_thisproc(taskid + 1) > 0 ) then
            do counter = start_indices(taskid + 1), end_indices(taskid + 1)
                dummy2D = all2D_fields(:,:, counter)
                do iti =1, niter_laplace_smooth
                    dummy2D_new = 0.0
                    dummy2D_new = dummy2D_new + 0.25* cshift(dummy2D, shift= 1, dim=1) 
                    dummy2D_new = dummy2D_new + 0.25* cshift(dummy2D, shift=-1, dim=1)
                    dummy2D_new = dummy2D_new + 0.25* cshift(dummy2D, shift= 1, dim=2)
                    dummy2D_new = dummy2D_new + 0.25* cshift(dummy2D, shift=-1, dim=2)
                    
                    dummy2D = dummy2D_new
                    dummy2D(1,:) = dummy2D(2,:)
                    dummy2D(nxu,:) = dummy2D(nxu-1,:)
                    dummy2D(:,1) = dummy2D(:,2)
                    dummy2D(:,nyu) = dummy2D(:,nyu-1)
                    
                    where(grid_mask > 0)
                        dummy2D(:,:) = all2D_fields(:,:, counter)
                    endwhere
                end do
                all2D_fields(:,:, counter) = dummy2D(:,:)
            end do
        endif

        call MPI_Barrier(MPI_COMM_WORLD, i_err)
        if (taskid == 0) print *, 'smooth complete'

        ! Broadcasting smoothed fields
        do procid = 0, numtasks-1
            if (arr_num2D_fields_in_thisproc(procid + 1) > 0 ) then
                do counter = start_indices(procid + 1), end_indices(procid + 1)
                    call MPI_BCAST(all2D_fields(:,:, counter), nxu * nyu, MPI_DOUBLE_PRECISION , procid, MPI_COMM_WORLD, i_err)
                    call MPI_Barrier(MPI_COMM_WORLD, i_err)
                end do
            endif
        end do

        ! reassigning smoothed fields
        offset = 1
        do counter=1, num_scalar2D_fields
            scalar2D_fields(:,:, counter) = all2D_fields(:,:, offset)
            offset = offset+1
        end do
        do counter=1, num_scalar3D_fields
            do z_count=1, nzu
                scalar3D_fields(:, :, z_count, counter) = all2D_fields(:,:, offset)
                offset = offset+1
            end do
        end do
        do counter=1, num_vector2D_fields
            vector2DX_fields(:,:,counter) = all2D_fields(:,:,offset)
            offset = offset + 1
            vector2DY_fields(:,:,counter) = all2D_fields(:,:,offset)
            offset = offset + 1
        end do
        do counter=1, num_vector3D_fields
            do z_count=1, nzu
                vector3DX_fields(:,:,z_count,counter) = all2D_fields(:,:,offset)
                offset = offset + 1
            end do
            do z_count=1, nzu
                vector3DY_fields(:,:,z_count,counter) = all2D_fields(:,:,offset)
                offset = offset + 1
            end do
            do z_count=1, nzu
                vector3DZ_fields(:,:,z_count,counter) = all2D_fields(:,:,offset)
                offset = offset + 1
            end do
        end do

        deallocate(start_indices, end_indices, arr_num2D_fields_in_thisproc)
        deallocate(all2D_fields, dummy2D, dummy2D_new)

        if (taskid .EQ. 0) print *,' extending values at land points by laplace smoothing DONE!'


    end subroutine

    subroutine sanitize_invalid_fields()
        ! Replace NaN and Inf values before harmonic land-point filling.
        integer :: counter, z_count

        do counter = 1, num_scalar2D_fields
            where (.not. ieee_is_finite(scalar2D_fields(:,:,counter))) scalar2D_fields(:,:,counter) = 0.0_real_kind
        end do
        do counter = 1, num_scalar3D_fields
            do z_count = 1, nzu
                where (.not. ieee_is_finite(scalar3D_fields(:,:,z_count,counter))) &
                    scalar3D_fields(:,:,z_count,counter) = 0.0_real_kind
            end do
        end do
        do counter = 1, num_vector2D_fields
            where (.not. ieee_is_finite(vector2DX_fields(:,:,counter))) vector2DX_fields(:,:,counter) = 0.0_real_kind
            where (.not. ieee_is_finite(vector2DY_fields(:,:,counter))) vector2DY_fields(:,:,counter) = 0.0_real_kind
        end do
        do counter = 1, num_vector3D_fields
            do z_count = 1, nzu
                where (.not. ieee_is_finite(vector3DX_fields(:,:,z_count,counter))) vector3DX_fields(:,:,z_count,counter) = 0.0_real_kind
                where (.not. ieee_is_finite(vector3DY_fields(:,:,z_count,counter))) vector3DY_fields(:,:,z_count,counter) = 0.0_real_kind
                where (.not. ieee_is_finite(vector3DZ_fields(:,:,z_count,counter))) vector3DZ_fields(:,:,z_count,counter) = 0.0_real_kind
            end do
        end do
    end subroutine sanitize_invalid_fields
end module
