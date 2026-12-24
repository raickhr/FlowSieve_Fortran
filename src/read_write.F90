! Application-level NetCDF input, intermediate, and output operations.
module read_write
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use kinds
    use ncdf_wrapper
    use netcdf_io
    use fields
    use input_data_info
    use gridModule
    use filterparallel
    use constants
    use operators, only: getPolTorVelFD
    implicit none

    contains

    subroutine infer_input_dimensions()
        ! Infer grid, vertical, and time dimensions from the first input file.
        character(len=fullfilename_len) :: filename
        integer :: file_id, ncerr, var_id, ndims, dimids(4), dimlen
        integer :: time_dimid, z_dimid, coord_dimids(2), coord_len(2)
        character(len=varname_len) :: dim_name
        character(len=varname_len) :: first_3d_name

        if (taskid /= MASTER) return
        filename = trim(adjustl(config%InputPath))//'/'//trim(adjustl(config%list_filenames(1)))
        ncerr = nf90_open(filename, nf90_nowrite, file_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'opening first input file for dimension inference')

        ncerr = nf90_inq_varid(file_id, trim(adjustl(config%longitude_name)), var_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'longitude coordinate missing during dimension inference')
        ncerr = nf90_inquire_variable(file_id, var_id, ndims=ndims, dimids=coord_dimids)
        config%longitude_is_2d = (ndims == 2)
        ncerr = nf90_get_att(file_id, var_id, 'units', config%longitude_units_attr)
        if (ncerr /= nf90_noerr) then
            if (trim(adjustl(config%coordinate_units)) == 'degrees') then
                config%longitude_units_attr = 'degrees_east'
            else
                config%longitude_units_attr = 'radian'
            endif
        endif
        ncerr = nf90_get_att(file_id, var_id, 'long_name', config%longitude_long_name_attr)
        if (ncerr /= nf90_noerr) config%longitude_long_name_attr = trim(adjustl(config%longitude_name))
        if (ndims == 1) then
            call inquire_dim_length(file_id, coord_dimids(1), config%nx)
            call inquire_dim_name(file_id, coord_dimids(1), config%x_dim_name)
        else if (ndims == 2) then
            call inquire_dim_length(file_id, coord_dimids(1), coord_len(1))
            call inquire_dim_length(file_id, coord_dimids(2), coord_len(2))
            config%nx = coord_len(1)
            config%ny = coord_len(2)
            call inquire_dim_name(file_id, coord_dimids(1), config%x_dim_name)
            call inquire_dim_name(file_id, coord_dimids(2), config%y_dim_name)
        else
            error stop 'longitude coordinate must have one or two dimensions'
        endif

        ncerr = nf90_inq_varid(file_id, trim(adjustl(config%latitude_name)), var_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'latitude coordinate missing during dimension inference')
        ncerr = nf90_inquire_variable(file_id, var_id, ndims=ndims, dimids=coord_dimids)
        config%latitude_is_2d = (ndims == 2)
        ncerr = nf90_get_att(file_id, var_id, 'units', config%latitude_units_attr)
        if (ncerr /= nf90_noerr) then
            if (trim(adjustl(config%coordinate_units)) == 'degrees') then
                config%latitude_units_attr = 'degrees_north'
            else
                config%latitude_units_attr = 'radian'
            endif
        endif
        ncerr = nf90_get_att(file_id, var_id, 'long_name', config%latitude_long_name_attr)
        if (ncerr /= nf90_noerr) config%latitude_long_name_attr = trim(adjustl(config%latitude_name))
        if (ndims == 1) then
            call inquire_dim_length(file_id, coord_dimids(1), config%ny)
            call inquire_dim_name(file_id, coord_dimids(1), config%y_dim_name)
        endif

        ncerr = nf90_inq_varid(file_id, trim(adjustl(config%timevar_name)), var_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'time coordinate missing during dimension inference')
        ncerr = nf90_inquire_variable(file_id, var_id, ndims=ndims, dimids=dimids)
        if (ndims /= 1) error stop 'time coordinate must have one dimension'
        call inquire_dim_length(file_id, dimids(1), config%nt)
        config%startTimeIndex = 1
        config%endTimeIndex = config%nt

        config%nz = 1
        first_3d_name = first_configured_3d_field()
        if (len_trim(first_3d_name) > 0) then
            ncerr = nf90_inq_varid(file_id, trim(first_3d_name), var_id)
            if (ncerr /= nf90_noerr) call handle_err(ncerr, '3-D field missing during dimension inference')
            ncerr = nf90_inquire_variable(file_id, var_id, ndims=ndims, dimids=dimids)
            if (ndims < 3) error stop 'configured 3-D field has fewer than three dimensions'
            call inquire_dim_length(file_id, dimids(3), config%nz)
        endif
        ncerr = nf90_close(file_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'closing input file after dimension inference')
        write(*,'(A,I0,A,I0,A,I0,A,I0)') 'Inferred dimensions: nx=', config%nx, ', ny=', config%ny, &
            ', nz=', config%nz, ', nt=', config%nt
    end subroutine infer_input_dimensions

    subroutine inquire_dim_length(file_id, dim_id, length)
        ! Look up the number of points along a NetCDF dimension.
        integer, intent(in) :: file_id, dim_id
        integer, intent(out) :: length
        integer :: ncerr
        ncerr = nf90_inquire_dimension(file_id, dim_id, len=length)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'reading input dimension length')
    end subroutine inquire_dim_length

    subroutine inquire_dim_name(file_id, dim_id, name)
        ! Retain the source dimension name for the output grid.
        integer, intent(in) :: file_id, dim_id
        character(len=*), intent(out) :: name
        integer :: ncerr
        ncerr = nf90_inquire_dimension(file_id, dim_id, name=name)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'reading input dimension name')
    end subroutine inquire_dim_name

    function first_configured_3d_field() result(field_name)
        ! Select a scalar or X component for level inference; an empty name means a 2-D-only case.
        character(len=varname_len) :: field_name
        field_name = ''
        if (config%num_of_scalar3D_fields_to_read > 0) then
            field_name = config%list_scalar3D_fieldsNames(1)
        else if (config%num_of_vector3D_fields_to_read > 0) then
            field_name = config%list_vector3DX_fieldsNames(1)
        endif
    end function first_configured_3d_field

    subroutine get_grid_nc(path, field_filename)
        ! Read coordinates from the input field file and derive grid metrics.

        character(len=*) :: path
        character(len=*) :: field_filename

        ! local variables
        character(len=fullfilename_len) :: file_netcdf

        integer :: ncerr, file_id, lon_varid, lat_varid
        integer :: i, j
        character(len=units_len) :: units
        character(len=longname_len) :: long_name
        real(kind=real_kind), allocatable :: lon(:,:), lat(:,:), c_u(:,:), c_v(:,:)
        logical, allocatable :: wet_u(:,:), wet_v(:,:)
        real(kind=real_kind) :: dlon, dlat, lon_scale, lat_scale

        !---- Open file
        file_netcdf = trim(adjustl(path)) // '/' // trim(adjustl(field_filename))
        print *,'Opening input field file for grid derivation : ',trim(adjustl(file_netcdf))

        ncerr = nf90_open(trim(adjustl(file_netcdf)), nf90_nowrite, file_id)
        if ( ncerr .NE. nf90_noerr )  call handle_err(ncerr, 'nf90_open')

        print *,'File ',trim(adjustl(file_netcdf)), ' opened ..'
        print *,' '

        ncerr = nf90_inq_varid(file_id, trim(adjustl(config%longitude_name)), lon_varid)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'longitude coordinate missing from input file')
        ncerr = nf90_inq_varid(file_id, trim(adjustl(config%latitude_name)), lat_varid)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'latitude coordinate missing from input file')
        allocate(lon(nxu,nyu), lat(nxu,nyu))
        call read_coordinate_field(file_id, lon_varid, nxu, nyu, .true., lon)
        call read_coordinate_field(file_id, lat_varid, nxu, nyu, .false., lat)

        if (trim(adjustl(config%coordinate_units)) == 'degrees') then
            lon_scale = acos(-1.0_real_kind) / 180.0_real_kind
            lat_scale = lon_scale
        else
            lon_scale = 1.0_real_kind
            lat_scale = 1.0_real_kind
        endif
        lon = lon * lon_scale
        lat = lat * lat_scale

        ! Coarsening and spherical interpolation use increasing latitude.
        ! ERA5 commonly stores latitude north-to-south, so reverse the grid
        ! internally and reverse fields back when writing diagnostics.
        latitude_reversed = (lat(1,1) > lat(1,nyu))
        if (latitude_reversed) then
            call reverse_y(lat)
            if (config%longitude_is_2d) call reverse_y(lon)
        endif
        if (config%domain_type == 'global') then
            dlon = 2.0_real_kind * acos(-1.0_real_kind) / real(nxu,real_kind)
        else
            dlon = sum(lon(2:nxu,nyu/2)-lon(1:nxu-1,nyu/2)) / real(max(1,nxu-1),real_kind)
        endif
        dlat = sum(lat(1,2:nyu)-lat(1,1:nyu-1)) / real(max(1,nyu-1),real_kind)
        do j = 1, nyu
            do i = 1, nxu
                grid_lon(i,j) = lon(i,j)
                grid_lat(i,j) = lat(i,j)
                grid_dx(i,j) = real(radius,real_kind) * max(cos(lat(i,j)), 1.0e-8_real_kind) * dlon
                grid_dy(i,j) = real(radius,real_kind) * dlat
                grid_cell_area(i,j) = grid_dx(i,j) * grid_dy(i,j)
                ! Regional velocities below supply the static wet mask.
                grid_mask(i,j) = 1.0_real_kind
                grid_depth(i,j) = 1.0_real_kind
                grid_coriolis(i,j) = 2.0_real_kind * real(omega,real_kind) * sin(lat(i,j))
            end do
        end do

        if (config%domain_type == 'regional') then
            ! Metrics here describe a regular lon/lat patch, not a rotated grid.
            if (dlon <= 0 .or. dlat <= 0 .or. maxval(abs(lat)) >= acos(0.0_real_kind) .or. &
                maxval(abs(lon(2:,:)-lon(:nxu-1,:)-dlon)) > 0.001_real_kind*dlon .or. &
                maxval(abs(lat(:,2:)-lat(:,:nyu-1)-dlat)) > 0.001_real_kind*dlat .or. &
                maxval(abs(lon(:,2:)-lon(:,:nyu-1))) > 0.001_real_kind*dlon .or. &
                maxval(abs(lat(2:,:)-lat(:nxu-1,:))) > 0.001_real_kind*dlat) &
                error stop 'regional solver requires regular longitude and latitude axes'
            if (config%grid_type=='A') then
                call read_regional_mask(file_id)
            else
                block
                    integer :: id
                    ncerr=nf90_inq_varid(file_id,'wet_mask',id)
                    if (ncerr==nf90_noerr) then
                        ncerr=nf90_get_var(file_id,id,grid_mask)
                        if (ncerr/=nf90_noerr) call handle_err(ncerr,'reading C-grid center mask')
                        if (latitude_reversed) call reverse_y(grid_mask)
                    else
                        ! MOM6 C-grid files do not always carry a center mask.
                        ! read_c_component returns just the computational faces.
                        allocate(c_u(nxu-1,nyu),c_v(nxu,nyu-1), &
                                 wet_u(nxu-1,nyu),wet_v(nxu,nyu-1))
                        call read_c_component(file_id,trim(config%list_vector2DX_fieldsNames(1)),'u',1, &
                                             c_u,units,long_name)
                        call read_c_component(file_id,trim(config%list_vector2DY_fieldsNames(1)),'v',1, &
                                             c_v,units,long_name)
                        wet_u=ieee_is_finite(c_u).and.abs(c_u)<=1d20
                        wet_v=ieee_is_finite(c_v).and.abs(c_v)<=1d20
                        grid_mask=0
                        where (wet_u) grid_mask(:nxu-1,:)=1
                        where (wet_u) grid_mask(2:,:)=1
                        where (wet_v) grid_mask(:,:nyu-1)=1
                        where (wet_v) grid_mask(:,2:)=1
                        deallocate(c_u,c_v,wet_u,wet_v)
                    endif
                end block
            endif
        endif

        ! closing the grid file
        ncerr = nf90_close(file_id)

        deallocate(lon, lat)
        print *,'Derived grid metrics from input coordinates ..'
        print *,' '

        
    end subroutine get_grid_nc

    subroutine regional_mask(file_id, name, values, wet)
        ! A valid zero velocity is water. Test the actual NetCDF sentinel.
        integer, intent(in) :: file_id
        character(*), intent(in) :: name
        real(real_kind), intent(in) :: values(:,:)
        logical, intent(out) :: wet(:,:)
        integer :: varid, status
        real(real_kind) :: fill
        status = nf90_inq_varid(file_id, trim(name), varid)
        if (status /= nf90_noerr) call handle_err(status, 'finding regional velocity')
        wet = ieee_is_finite(values) .and. abs(values) <= 1d20
        status = nf90_get_att(file_id, varid, '_FillValue', fill)
        if (status == nf90_noerr) then
            if (ieee_is_finite(fill)) wet = wet .and. values /= fill
        else if (status /= nf90_enotatt) then
            call handle_err(status, 'reading regional velocity fill value')
        endif
    end subroutine

    subroutine read_regional_mask(file_id)
        ! PETSc assembly precedes the time loop. Read one slice for the
        ! topology, then check each component against it before solving.
        integer, intent(in) :: file_id
        character(varname_len) :: name
        character(units_len) :: units
        character(longname_len) :: label
        real(real_kind), allocatable :: values(:,:)
        logical, allocatable :: wet(:,:)
        allocate(values(nxu,nyu),wet(nxu,nyu))
        if (config%num_of_vector2D_fields_to_read > 0) then
            name = config%list_vector2DX_fieldsNames(1)
            call getVar2D_WithAttrs_real(file_id, trim(name), 1, values, units, label, 'reading mask')
        else if (config%num_of_vector3D_fields_to_read > 0) then
            name = config%list_vector3DX_fieldsNames(1)
            call getVar3DatZlevel_real(file_id, trim(name), 1, 1, values, units, label, 'reading mask')
        else
            return
        endif
        call regional_mask(file_id, name, values, wet)
        if (.not. any(wet)) error stop 'no wet cells in regional velocity'
        grid_mask = merge(1.0_real_kind, 0.0_real_kind, wet)
        if (latitude_reversed) call reverse_y(grid_mask)
        print *, 'Regional wet, dry cells:', count(wet), count(.not. wet)
    end subroutine

    subroutine check_regional_mask(file_id, name, values)
        integer, intent(in) :: file_id
        character(*), intent(in) :: name
        real(real_kind), intent(inout) :: values(:,:)
        logical, allocatable :: wet(:,:)
        integer :: first, last, step
        if (config%domain_type /= 'regional' .or. config%grid_type == 'C') return
        allocate(wet(nxu,nyu))
        call regional_mask(file_id, name, values, wet)
        first = merge(nyu,1,latitude_reversed)
        last = merge(1,nyu,latitude_reversed)
        step = merge(-1,1,latitude_reversed)
        if (any(wet .neqv. (grid_mask(:,first:last:step) > 0))) &
            error stop 'regional A-grid solve requires the same wet mask for all components and records'
        where (.not. wet) values = 0
    end subroutine

    subroutine read_coordinate_field(file_id, var_id, nx, ny, is_longitude, values)
        ! Read either a 1-D coordinate vector or a 2-D curvilinear coordinate.
        integer, intent(in) :: file_id, var_id, nx, ny
        logical, intent(in) :: is_longitude
        real(kind=real_kind), intent(out) :: values(nx,ny)
        integer :: ncerr, ndims, dimids(2), dimlen, i, j
        real(kind=real_kind), allocatable :: vector(:)

        ncerr = nf90_inquire_variable(file_id, var_id, ndims=ndims, dimids=dimids)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error inspecting coordinate variable')
        if (ndims == 1) then
            ncerr = nf90_inquire_dimension(file_id, dimids(1), len=dimlen)
            if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error inspecting coordinate dimension')
            allocate(vector(dimlen))
            ncerr = nf90_get_var(file_id, var_id, vector)
            if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error reading coordinate vector')
            if (is_longitude .and. dimlen == nx) then
                do j = 1, ny
                    values(:,j) = vector
                end do
            else if ((.not. is_longitude) .and. dimlen == ny) then
                do i = 1, nx
                    values(i,:) = vector
                end do
            else
                error stop 'coordinate vector length does not match configured grid dimensions'
            endif
            deallocate(vector)
        else if (ndims == 2) then
            ncerr = nf90_get_var(file_id, var_id, values)
            if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error reading curvilinear coordinate')
        else
            error stop 'coordinate variable must have one or two dimensions'
        endif
    end subroutine read_coordinate_field

    subroutine read_fields(filename, &
                           time_index)
        ! Read the configured scalar and vector fields for one time step.

        character(len=*) , intent(in) :: filename
        integer(kind=int_kind) :: time_index

        integer(kind=int_kind) :: f_error, ierr, file_id, ncerr, nfields, nzlevels, &
                                  z_index, field_count, z_count, field_count3, fieldIndex

        print *,''
        print *, 'Opening file  ', trim(adjustl(filename)), ' ... '

        ierr = nf90_open(trim(adjustl(filename)), nf90_nowrite, file_id)
        if ( ierr .NE. nf90_noerr )  call handle_err(ierr, 'nf90_open')

        print *,''
        print *, 'Opened  ', trim(adjustl(filename))

        if (taskid .EQ. MASTER) then
            call getTimeVar(file_id, trim(adjustl(timevar_name)), &
                                                  timevar_units, timevar_calendar, time_index, &
                                                  timevar_val, "error getting time variable info "//timevar_name)
            if (config%num_of_scalar3D_fields_to_read > 0 .or. &
                config%num_of_vector3D_fields_to_read > 0) then
                call getVertDimVals(file_id, nzu, trim(adjustl(vertdim_name)), arr_z_index, vertdim_vals, &
                                    "error getting vertical dim ")
            endif
        endif

        do field_count =1, num_scalar2D_fields
            call getVar2D_WithAttrs_real(file_id, trim(adjustl(scalar2D_fields_info(field_count)%varname)), &
                        &       time_index, &
                        &       scalar2D_fields(:,:, field_count), &
                        &       scalar2D_fields_info(field_count)%units, &
                        &       scalar2D_fields_info(field_count)%long_name, &
                        &       "getVar2D_real" )
            where (abs(scalar2D_fields(:,:,field_count)) > 1d20)
                scalar2D_fields(:,:, field_count) = 0
            end where
        end do

        do field_count =1, num_scalar3D_fields
            do z_count =1, num_zlevels
                z_index = arr_z_index(z_count)
                call getVar3DatZlevel_real(file_id, trim(adjustl(scalar3D_fields_info(field_count)%varname)), &
                                    &       z_index, time_index, &
                                    &       scalar3D_fields(:,:,z_count, field_count), &
                                    &       scalar3D_fields_info(field_count)%units, &
                                    &       scalar3D_fields_info(field_count)%long_name, &
                                    &       "getVar3DatZlevel_real" )
                where (abs(scalar3D_fields(:,:,z_count, field_count)) > 1d20)
                    scalar3D_fields(:,:,z_count, field_count) = 0
                end where
            end do
        end do

        do field_count=1, num_vector2D_fields
            if (trim(adjustl(config%grid_type)) == 'C') then
                call read_c_component(file_id, trim(adjustl(vector2DX_fields_info(field_count)%varname)), 'u', &
                        time_index, vector2DX_fields(:,:, field_count), &
                        vector2DX_fields_info(field_count)%units, vector2DX_fields_info(field_count)%long_name)
                call read_c_component(file_id, trim(adjustl(vector2DY_fields_info(field_count)%varname)), 'v', &
                        time_index, vector2DY_fields(:,:, field_count), &
                        vector2DY_fields_info(field_count)%units, vector2DY_fields_info(field_count)%long_name)
            else
            call getVar2D_WithAttrs_real(file_id, trim(adjustl(vector2DX_fields_info(field_count)%varname)), &
                        &       time_index, &
                        &       vector2DX_fields(:,:, field_count), &
                        &       vector2DX_fields_info(field_count)%units, &
                        &       vector2DX_fields_info(field_count)%long_name, &
                        &       "getVar2D_real vector2dx" )

            call getVar2D_WithAttrs_real(file_id, trim(adjustl(vector2DY_fields_info(field_count)%varname)), &
                        &       time_index, &
                        &       vector2DY_fields(:,:, field_count), &
                        &       vector2DY_fields_info(field_count)%units, &
                        &       vector2DY_fields_info(field_count)%long_name, &
                        &       "getVar2D_real vector2dy" )

            endif

            call check_regional_mask(file_id, vector2DX_fields_info(field_count)%varname, &
                                     vector2DX_fields(:,:,field_count))
            call check_regional_mask(file_id, vector2DY_fields_info(field_count)%varname, &
                                     vector2DY_fields(:,:,field_count))
            where (abs(vector2DX_fields(:,:, field_count)) > 1d20)
                vector2DX_fields(:,:, field_count) = 0
            end where

            where (abs(vector2DY_fields(:,:, field_count)) > 1d20)
                vector2DY_fields(:,:, field_count) = 0
            end where
        end do

        do field_count=1, num_vector3D_fields
            do z_count =1, num_zlevels
                z_index = arr_z_index(z_count)
                if (config%grid_type=='C') then
                    associate(x=>vector3DX_fields_info(field_count),y=>vector3DY_fields_info(field_count))
                        call read_c_component(file_id,trim(x%varname),'u',time_index, &
                            vector3DX_fields(:,:,z_count,field_count),x%units,x%long_name,z_index)
                        call read_c_component(file_id,trim(y%varname),'v',time_index, &
                            vector3DY_fields(:,:,z_count,field_count),y%units,y%long_name,z_index)
                    end associate
                else
                call getVar3DatZlevel_real(file_id, trim(adjustl(vector3DX_fields_info(field_count)%varname)), &
                                    &       z_index, time_index, &
                                    &       vector3DX_fields(:,:,z_count, field_count), &
                                    &       vector3DX_fields_info(field_count)%units, &
                                    &       vector3DX_fields_info(field_count)%long_name, &
                                    &       "getVar3DatZlevel_real vector3dx" )

                call getVar3DatZlevel_real(file_id, trim(adjustl(vector3DY_fields_info(field_count)%varname)), &
                                    &       z_index, time_index, &
                                    &       vector3DY_fields(:,:,z_count, field_count), &
                                    &       vector3DY_fields_info(field_count)%units, &
                                    &       vector3DY_fields_info(field_count)%long_name, &
                                    &       "getVar3DatZlevel_real vector3dy" )               

                endif
                call check_regional_mask(file_id, vector3DX_fields_info(field_count)%varname, &
                                         vector3DX_fields(:,:,z_count,field_count))
                call check_regional_mask(file_id, vector3DY_fields_info(field_count)%varname, &
                                         vector3DY_fields(:,:,z_count,field_count))
                where (abs(vector3DX_fields(:,:, z_count, field_count)) > 1d20)
                    vector3DX_fields(:,:, z_count, field_count) = 0
                end where
                where (abs(vector3DY_fields(:,:, z_count, field_count)) > 1d20)
                    vector3DY_fields(:,:, z_count, field_count) = 0
                end where
            end do
            ! A horizontal decomposition does not require a vertical velocity.
            if (len_trim(vector3DZ_fields_info(field_count)%varname) == 0 .and. .not. config%do_filtering) then
                vector3DZ_fields(:,:,:,field_count) = 0
                cycle
            endif
            do z_count =1, num_zlevels
                z_index = arr_z_index(z_count)
                call getVar3DatZlevel_real(file_id, trim(adjustl(vector3DZ_fields_info(field_count)%varname)), &
                                    &       z_index, time_index, &
                                    &       vector3DZ_fields(:,:,z_count, field_count), &
                                    &       vector3DZ_fields_info(field_count)%units, &
                                    &       vector3DZ_fields_info(field_count)%long_name, &
                                    &       "getVar3DatZlevel_real vector3dz" )
                where (abs(vector3DZ_fields(:,:, z_count, field_count)) > 1d20)
                    vector3DZ_fields(:,:, z_count, field_count) = 0
                end where
            end do
        end do

        if (latitude_reversed) call reverse_input_fields_latitude()

        ncerr = nf90_close(file_id)
        print *, 'closed file  ', trim(adjustl(filename)), ' ... '
        
    end subroutine

    subroutine reverse_input_fields_latitude()
        ! Reverse physical rows only, excluding V padding.
        integer :: field_count, z_count,nv
        nv=merge(nyu-1,nyu,config%grid_type=='C')
        do field_count = 1, num_scalar2D_fields
            call reverse_y(scalar2D_fields(:,:,field_count))
        end do
        do field_count = 1, num_scalar3D_fields
            do z_count = 1, nzu
                call reverse_y(scalar3D_fields(:,:,z_count,field_count))
            end do
        end do
        do field_count = 1, num_vector2D_fields
            call reverse_y(vector2DX_fields(:,:,field_count))
            call reverse_y(vector2DY_fields(:,:nv,field_count))
        end do
        do field_count = 1, num_vector3D_fields
            do z_count = 1, nzu
                call reverse_y(vector3DX_fields(:,:,z_count,field_count))
                call reverse_y(vector3DY_fields(:,:nv,z_count,field_count))
                call reverse_y(vector3DZ_fields(:,:,z_count,field_count))
            end do
        end do
    end subroutine reverse_input_fields_latitude

    subroutine reverse_y(field)
        ! Reverse the latitude index of one horizontal slice without changing longitude order.
        real(kind=real_kind), intent(inout) :: field(:,:)
        real(kind=real_kind), allocatable :: work(:,:)
        allocate(work(size(field,1),size(field,2)))
        work = field(:,size(field,2):1:-1)
        field = work
        deallocate(work)
    end subroutine reverse_y

    subroutine reverse_helmholtz_output_latitude()
        ! Convert between input latitude order and the internal ascending order.
        integer :: field_count, z_count
        do field_count = 1, num_vector2D_fields
            call reverse_y(phi2D_fields(:,:,field_count))
            call reverse_y(psi2D_fields(:,:,field_count))
            call reverse_y(vector2DX_phi_fields(:,:,field_count))
            call reverse_y(vector2DY_phi_fields(:,:,field_count))
            call reverse_y(vector2DX_psi_fields(:,:,field_count))
            call reverse_y(vector2DY_psi_fields(:,:,field_count))
        end do
        do field_count = 1, num_vector3D_fields
            do z_count = 1, nzu
                call reverse_y(phi3D_fields(:,:,z_count,field_count))
                call reverse_y(psi3D_fields(:,:,z_count,field_count))
                call reverse_y(vector3DX_phi_fields(:,:,z_count,field_count))
                call reverse_y(vector3DY_phi_fields(:,:,z_count,field_count))
                call reverse_y(vector3DX_psi_fields(:,:,z_count,field_count))
                call reverse_y(vector3DY_psi_fields(:,:,z_count,field_count))
            end do
        end do
    end subroutine reverse_helmholtz_output_latitude

    subroutine finish_output_definition(file_id, xdim, ydim, varids, reverse, dry)
        ! Only data variables get missing values. Keep the coordinates and
        ! the original wet mask even when land was active during the solve.
        integer, intent(in) :: file_id, xdim, ydim, varids(:)
        logical, intent(in) :: reverse
        logical, allocatable, intent(out) :: dry(:,:)
        integer :: status, mask_id, k, xtype
        integer, allocatable :: wet(:,:)
        if (config%domain_type == 'regional' .and. config%output_grid == 'A') then
            status = nf90_def_var(file_id, 'wet_mask', nf90_int, [xdim,ydim], mask_id)
            if (status /= nf90_noerr) call handle_err(status, 'defining wet mask')
            do k = 1, size(varids)
                status = nf90_inquire_variable(file_id, varids(k), xtype=xtype)
                if (status /= nf90_noerr) call handle_err(status, 'checking output type')
                if (xtype == nf90_float) then
                    status = nf90_put_att(file_id, varids(k), '_FillValue', nf90_fill_float)
                else
                    status = nf90_put_att(file_id, varids(k), '_FillValue', nf90_fill_double)
                endif
                if (status /= nf90_noerr) call handle_err(status, 'defining land fill value')
            end do
            allocate(dry(nxu,nyu),wet(nxu,nyu))
            if (reverse) then
                dry = grid_mask(:,nyu:1:-1) <= 0
            else
                dry = grid_mask <= 0
            endif
            wet = merge(0,1,dry)
        endif
        status = nf90_enddef(file_id)
        if (status /= nf90_noerr) call handle_err(status, 'ending output definition')
        if (allocated(dry)) then
            status = nf90_put_var(file_id, mask_id, wet)
            if (status /= nf90_noerr) call handle_err(status, 'writing wet mask')
        endif
    end subroutine

    subroutine mask_output(buffer, dry)
        ! Never overwrite in-memory fields: filtering still needs the land extension.
        real(real_kind), intent(inout) :: buffer(:,:,:)
        logical, intent(in) :: dry(:,:)
        integer :: k
        do k = 1, size(buffer,3)
            where (dry) buffer(:,:,k) = nf90_fill_double
        end do
    end subroutine

    subroutine writeDirectFilteredFields(fullfilename, x_dimname, y_dimname, z_dimname, filter_dimname, time_dimname)
        ! Write fields produced by the direct filtering path.
        character(len=*) , intent(in) :: fullfilename, x_dimname, y_dimname, z_dimname, filter_dimname, time_dimname
        integer :: file_id, xdim_id, ydim_id, zdim_id, filterdim_id, timedim_id, coords_2d(4), coords_3d(5), ncerr , &
                   timevar_id, latvar_id, lonvar_id, zvar_id, filtervar_id, field_count, numvars, var_index, counter
    
        character(len=longname_len) :: att_names(2), att_values(2)
        character(len=varname_len) :: varname

        integer(kind=int_kind), allocatable :: varids(:)
        logical, allocatable :: dry(:,:)

        real(kind=real_kind) , allocatable:: dummy2d(:,:,:,:), dummy3d(:,:,:,:,:)  ! x, y, z, filterlength, time

        integer, parameter :: INT_TYPE = 1, DOUBLE_TYPE=3


        numvars = num_scalar2D_fields + num_scalar3D_fields + 2*num_vector2D_fields + 3*num_vector3D_fields

        

        allocate(varids(numvars))
        allocate(dummy2d(nxu,nyu,1,1), dummy3d(nxu,nyu,nzu,1,1))
    
        print *, 'writing file ', trim(adjustl(fullfilename))
        
        !-------------------------------------------------------------------
        !  open netcdf file
        !-------------------------------------------------------------------
    
        ncerr = nf90_create(fullfilename, nf90_clobber, file_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'nf90_open to write')
    
        !-------------------------------------------------------------------
        !  define dimensions
        !-------------------------------------------------------------------
    
        call defineDimension(file_id, nxu, xdim_id, x_dimname, 'error in defining xdim')
        call defineDimension(file_id, nyu, ydim_id, y_dimname, 'error in defining ydim')
        call defineDimension(file_id, nzu, zdim_id, z_dimname, 'error in defining zdim')
        call defineDimension(file_id, num_filterlengths, filterdim_id, filter_dimname, 'error in defining filterdim')
        !call defineDimension(file_id, 1, timedim_id, timedim_name, 'error in defining timedim')
    
        ncerr = nf90_def_dim(file_id, trim(adjustl(time_dimname)), 1, timedim_id) !NF90_UNLIMITED
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error in defining time dimension')
    
        !-------------------------------------------------------------------
        !  define coordinates
        !-------------------------------------------------------------------
        !-- time
    
        att_names(1) = 'units'
        att_values(1) = timevar_units
    
        att_names(2) = 'calendar'
        att_values(2) = timevar_calendar
        call defineVariables(file_id, time_dimname, DOUBLE_TYPE, (/timedim_id/), timevar_id, att_names, att_values )
    
        !-------------------------------------------------------------------
        !-- filterlength
        att_names(1) = 'units'
        att_values(1) = 'kilometers'
    
        att_names(2) = 'long_name'
        att_values(2) = 'coarse graining filtering isotropic xy kernel'
        call defineVariables(file_id, filter_dimname, DOUBLE_TYPE, (/filterdim_id/), filtervar_id, att_names, att_values )
    
        !-------------------------------------------------------------------
        !-- vertical level
    
        att_names(1) = 'units'
        att_values(1) = ' '
    
        att_names(2) = 'long_name'
        att_values(2) = 'ROMS vertical co-ordinate(s-rho), 0 at surface -1 at bottom'
        call defineVariables(file_id, z_dimname, DOUBLE_TYPE, (/zdim_id/), zvar_id, att_names, att_values )

        ! Preserve the horizontal coordinates in the output file.  The
        ! coordinate names and whether they are one- or two-dimensional are
        ! inherited from the input configuration.
        att_names(1) = 'units'
        att_values(1) = trim(adjustl(config%longitude_units_attr))
        att_names(2) = 'long_name'
        att_values(2) = trim(adjustl(config%longitude_long_name_attr))
        if (config%longitude_is_2d) then
            call defineVariables(file_id, trim(adjustl(config%longitude_name)), DOUBLE_TYPE, &
                                 (/xdim_id, ydim_id/), lonvar_id, att_names, att_values)
        else
            call defineVariables(file_id, trim(adjustl(config%longitude_name)), DOUBLE_TYPE, &
                                 (/xdim_id/), lonvar_id, att_names, att_values)
        endif

        att_names(1) = 'units'
        att_values(1) = trim(adjustl(config%latitude_units_attr))
        att_names(2) = 'long_name'
        att_values(2) = trim(adjustl(config%latitude_long_name_attr))
        if (config%latitude_is_2d) then
            call defineVariables(file_id, trim(adjustl(config%latitude_name)), DOUBLE_TYPE, &
                                 (/xdim_id, ydim_id/), latvar_id, att_names, att_values)
        else
            call defineVariables(file_id, trim(adjustl(config%latitude_name)), DOUBLE_TYPE, &
                                 (/ydim_id/), latvar_id, att_names, att_values)
        endif
    
    
        coords_2d(1)=xdim_id
        coords_2d(2)=ydim_id
        coords_2d(3)=filterdim_id
        coords_2d(4)=timedim_id
    
    
        coords_3d(1)=xdim_id
        coords_3d(2)=ydim_id
        coords_3d(3)=zdim_id
        coords_3d(4)=filterdim_id
        coords_3d(5)=timedim_id


        var_index = 1
        do field_count =1, num_scalar2D_fields
            varname = trim(adjustl(scalar2D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(scalar2D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(scalar2D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1
            
        end do

        do field_count =1, num_scalar3D_fields
            varname = trim(adjustl(scalar3D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(scalar3D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(scalar3D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1
            
        end do

        do field_count=1, num_vector2D_fields
            varname = trim(adjustl(vector2DX_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DX_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DX_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector2DY_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DY_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DY_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1
        end do

        do field_count=1, num_vector3D_fields
            varname = trim(adjustl(vector3DX_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DX_fields_info(field_count)%units))    
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DX_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector3DY_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DY_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DY_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1


            varname = trim(adjustl(vector3DZ_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DZ_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DZ_fields_info(field_count)%long_name))
            
            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1
            
        end do

        call finish_output_definition(file_id, xdim_id, ydim_id, varids, .false., dry)

        ! Put time, lengthscale and z co-ordinates value

        do counter = 1, num_zlevels
            ncerr = nf90_put_var(file_id, zvar_id,(/vertDim_vals(counter)/),       &
                      start = (/counter/), &
                      count = (/1/))
            if(ncerr /= nf90_noerr) call handle_err(ncerr, 'writing z co-ordinate vals')
        end do

        do counter = 1, num_filterlengths
            ncerr = nf90_put_var(file_id, filtervar_id,(/arr_filterlengths(counter)/),       &
                      start = (/counter/), &
                      count = (/1/))
            if(ncerr /= nf90_noerr) call handle_err(ncerr, 'writing filterlength co-ordinate vals')
        end do

        ncerr = nf90_put_var(file_id, timevar_id, (/timevar_val(1)/),       &
                 start = (/1/), &
                 count = (/1/))
        if(ncerr /= nf90_noerr) call handle_err(ncerr, 'time co-ordinate vals')

        if (trim(adjustl(config%coordinate_units)) == 'degrees') then
            if (config%longitude_is_2d) then
                dummy2d(:,:,1,1) = grid_lon * 180.0_real_kind / acos(-1.0_real_kind)
                ncerr = nf90_put_var(file_id, lonvar_id, dummy2d(:,:,1,1))
            else
                ncerr = nf90_put_var(file_id, lonvar_id, grid_lon(:,1) * 180.0_real_kind / acos(-1.0_real_kind))
            endif
            if (config%latitude_is_2d) then
                dummy2d(:,:,1,1) = grid_lat * 180.0_real_kind / acos(-1.0_real_kind)
                ncerr = nf90_put_var(file_id, latvar_id, dummy2d(:,:,1,1))
            else
                ncerr = nf90_put_var(file_id, latvar_id, grid_lat(1,:) * 180.0_real_kind / acos(-1.0_real_kind))
            endif
        else
            if (config%longitude_is_2d) then
                ncerr = nf90_put_var(file_id, lonvar_id, grid_lon)
            else
                ncerr = nf90_put_var(file_id, lonvar_id, grid_lon(:,1))
            endif
            if (config%latitude_is_2d) then
                ncerr = nf90_put_var(file_id, latvar_id, grid_lat)
            else
                ncerr = nf90_put_var(file_id, latvar_id, grid_lat(1,:))
            endif
        endif
        if(ncerr /= nf90_noerr) call handle_err(ncerr, 'writing horizontal coordinate values')


        ! Start writing variables
        do counter = 1, num_filterlengths
            var_index = 1
            do field_count =1, num_scalar2D_fields
                dummy2d(:,:, 1,1) = OL_scalar2D_fields(:,:, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1    
            end do

            do field_count =1, num_scalar3D_fields
                dummy3d(:,:, :, 1,1) = OL_scalar3D_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1    
            end do

            do field_count=1, num_vector2D_fields
                dummy2d(:, :, 1,1) = OL_vector2DX_fields(:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1

                dummy2d(:, :, 1,1) = OL_vector2DY_fields(:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1
            end do

            do field_count=1, num_vector3D_fields
                dummy3d(:,:,:, 1,1) = OL_vector3DX_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1

                dummy3d(:,:,:, 1,1) = OL_vector3DY_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1
                
                dummy3d(:,:,:, 1,1) = OL_vector3DZ_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1
                
            end do
        end do

        ncerr = nf90_close(file_id)
        if (ncerr /= nf90_noerr) stop 'at close'
    
    
    end subroutine

    subroutine write_fv_cgrid(filename)
        ! Staggered rectilinear grid. Keep the internal south-to-north layout
        ! until each slice is packed: corners and V have one fewer latitude.
        use operators, only: getPolTorVelFD, input_faces
        character(*), intent(in) :: filename
        logical :: periodic
        integer :: nu, qnu, qnv, nc, tdim, zdim, tid, zid, maskid, k, level, order
        integer :: xd(2), yd(2), xid(2), yid(2), ids(8,num_vector2D_fields+num_vector3D_fields)
        integer :: first, last, stride
        real(real_kind) :: factor
        real(real_kind), allocatable :: x(:), y(:), xq(:), yq(:), cu(:,:), cv(:,:), du(:,:), dv(:,:)
        real(real_kind), allocatable, target :: buffer(:)
        logical, allocatable :: wet(:,:), wet_u(:,:), wet_v(:,:), wet_psi(:,:)
        integer, allocatable :: mask(:,:)
        character(len=varname_len) :: xn(2), yn(2)

        periodic=config%domain_type=='global'
        nu=merge(nxu,nxu-1,periodic)
        ! Full MOM6 q axes on disk, independent of the input layout.
        qnu=nxu+1
        qnv=nyu+1
        order = config%velocity_interpolation_order
        xn(1) = config%longitude_name
        yn(1) = config%latitude_name
        xn(2) = 'lon_u'
        yn(2) = 'lat_v'
        call check(nf90_create(filename, nf90_clobber, nc))
        call check(nf90_put_att(nc,nf90_global,'discretization',trim(config%discretization)))
        call check(nf90_put_att(nc,nf90_global,'output_grid','C'))
        call check(nf90_put_att(nc,nf90_global,'input_grid',trim(config%grid_type)))
        if (config%grid_type=='A') call check(nf90_put_att(nc,nf90_global,'velocity_interpolation_order',order))
        call axis(timevar_name,1,timevar_units,tdim,tid)
        call check(nf90_put_att(nc,tid,'calendar',trim(timevar_calendar)))
        if (num_vector3D_fields > 0) call axis(vertdim_name,nzu,'',zdim,zid)
        do k=1,2
            call axis(xn(k),merge(nxu,qnu,k==1),config%longitude_units_attr,xd(k),xid(k))
            call axis(yn(k),merge(nyu,qnv,k==1),config%latitude_units_attr,yd(k),yid(k))
        end do
        call check(nf90_def_var(nc,'wet_mask',nf90_int,[xd(1),yd(1)],maskid))
        do k=1,num_vector2D_fields
            call define_pair(ids(:,k),vector2DX_fields_info(k),vector2DY_fields_info(k),[tdim])
        end do
        do k=1,num_vector3D_fields
            call define_pair(ids(:,num_vector2D_fields+k),vector3DX_fields_info(k),vector3DY_fields_info(k),[zdim,tdim])
        end do
        call check(nf90_enddef(nc))
        call check(nf90_put_var(nc,tid,timevar_val))
        if (num_vector3D_fields > 0) call check(nf90_put_var(nc,zid,vertDim_vals))
        first = merge(nyu,1,latitude_reversed)
        last = merge(1,nyu,latitude_reversed)
        stride = merge(-1,1,latitude_reversed)
        factor = merge(180.0_real_kind/acos(-1.0_real_kind),1.0_real_kind,config%coordinate_units=='degrees')
        x = grid_lon(:,1)*factor
        y = grid_lat(1,first:last:stride)*factor
        allocate(xq(qnu),yq(qnv))
        xq(2:nxu)=0.5_real_kind*(x(:nxu-1)+x(2:))
        xq(1)=x(1)-0.5_real_kind*(x(2)-x(1))
        xq(qnu)=x(nxu)+0.5_real_kind*(x(nxu)-x(nxu-1))
        yq(2:nyu)=0.5_real_kind*(y(:nyu-1)+y(2:))
        if (periodic) then
            ! The global center grid already includes both poles.
            yq(1)=y(1)
            yq(qnv)=y(nyu)
        else
            yq(1)=y(1)-0.5_real_kind*(y(2)-y(1))
            yq(qnv)=y(nyu)+0.5_real_kind*(y(nyu)-y(nyu-1))
        endif
        call check(nf90_put_var(nc,xid(1),x))
        call check(nf90_put_var(nc,yid(1),y))
        call check(nf90_put_var(nc,xid(2),xq))
        call check(nf90_put_var(nc,yid(2),yq))
        wet = grid_mask > 0
        allocate(wet_u(nu,nyu))
        wet_u(:nxu-1,:) = wet(:nxu-1,:) .and. wet(2:,:)
        if (periodic) wet_u(nxu,:)=wet(nxu,:).and.wet(1,:)
        wet_v = wet(:,:nyu-1) .and. wet(:,2:)
        wet_psi = wet_u(:,:nyu-1) .and. wet_u(:,2:)
        allocate(mask(nxu,nyu))
        mask = merge(1,0,wet(:,first:last:stride))
        call check(nf90_put_var(nc,maskid,mask))
        allocate(cu(nu,nyu),du(nu,nyu),cv(nxu,nyu-1),dv(nxu,nyu-1),buffer(qnu*qnv))
        do k=1,num_vector2D_fields
            call write_pair(ids(:,k),phi2D_fields(:,:,k),psi2D_fields(:,:,k), &
                            vector2DX_fields(:,:,k),vector2DY_fields(:,:,k),[1])
        end do
        do k=1,num_vector3D_fields
            do level=1,nzu
                call write_pair(ids(:,num_vector2D_fields+k),phi3D_fields(:,:,level,k),psi3D_fields(:,:,level,k), &
                                vector3DX_fields(:,:,level,k),vector3DY_fields(:,:,level,k),[level,1])
            end do
        end do
        deallocate(xq,yq)
        call check(nf90_close(nc))
    contains
        subroutine check(status)
            integer, intent(in) :: status
            if (status /= nf90_noerr) call handle_err(status,'writing FV C grid: '//trim(filename))
        end subroutine

        subroutine axis(name,n,units,dim,id)
            character(*), intent(in) :: name, units
            integer, intent(in) :: n
            integer, intent(out) :: dim,id
            call check(nf90_def_dim(nc,trim(name),n,dim))
            call check(nf90_def_var(nc,trim(name),nf90_double,[dim],id))
            if (len_trim(units)>0) call check(nf90_put_att(nc,id,'units',trim(units)))
        end subroutine

        subroutine define_pair(var,u,v,extra)
            integer, intent(out) :: var(8)
            type(fieldInfo), intent(in) :: u,v
            integer, intent(in) :: extra(:)
            character(len=:), allocatable :: pair
            pair = trim(u%varname)//'_'//trim(v%varname)
            call field(var(1),'phi_'//pair,trim(u%units)//'.meter',[xd(1),yd(1),extra])
            call field(var(2),'psi_'//pair,trim(u%units)//'.meter',[xd(2),yd(2),extra])
            call field(var(3),'curlFree_'//trim(u%varname),u%units,[xd(2),yd(1),extra])
            call field(var(4),'curlFree_'//trim(v%varname),v%units,[xd(1),yd(2),extra])
            call field(var(5),'divFree_'//trim(u%varname),u%units,[xd(2),yd(1),extra])
            call field(var(6),'divFree_'//trim(v%varname),v%units,[xd(1),yd(2),extra])
            call field(var(7),'input_'//trim(u%varname),u%units,[xd(2),yd(1),extra])
            call field(var(8),'input_'//trim(v%varname),v%units,[xd(1),yd(2),extra])
        end subroutine

        subroutine field(id,name,units,dims)
            integer, intent(out) :: id
            character(*), intent(in) :: name,units
            integer, intent(in) :: dims(:)
            call check(nf90_def_var(nc,name,nf90_double,dims,id))
            call check(nf90_put_att(nc,id,'units',trim(units)))
            call check(nf90_put_att(nc,id,'long_name',name))
            call check(nf90_put_att(nc,id,'_FillValue',nf90_fill_double))
        end subroutine

        subroutine write_pair(var,phi,psi,u,v,record)
            integer, intent(in) :: var(8),record(:)
            real(real_kind), intent(in) :: phi(:,:),psi(:,:),u(:,:),v(:,:)
            call getPolTorVelFD(psi,phi,grid_dx,grid_dy,grid_lat,u,v,cu,du,cv,dv,grid_active)
            call put(var(1),phi,wet,record,.false.,.false.)
            call put(var(2),psi(:nu,:nyu-1),wet_psi,record,.true.,.true.)
            call put(var(3),cu,wet_u,record,.true.,.false.)
            call put(var(4),cv,wet_v,record,.false.,.true.)
            call put(var(5),du,wet_u,record,.true.,.false.)
            call put(var(6),dv,wet_v,record,.false.,.true.)
            call input_faces(u,v,grid_active,cu,cv)
            call put(var(7),cu,wet_u,record,.true.,.false.)
            call put(var(8),cv,wet_v,record,.false.,.true.)
        end subroutine

        subroutine put(id,values,valid,record,on_xq,on_yq)
            integer, intent(in) :: id,record(:)
            real(real_kind), intent(in) :: values(:,:)
            logical, intent(in) :: valid(:,:),on_xq,on_yq
            integer :: i,j,m,n,ox,oy
            real(real_kind), contiguous, pointer :: work(:,:)
            ox=merge(1,0,on_xq)
            oy=merge(1,0,on_yq)
            m=nxu+ox
            n=nyu+oy
            ! Use the actual row width so NetCDF never needs a stack copy
            ! of a noncontiguous slice when m is smaller than qnu.
            work(1:m,1:n) => buffer(1:m*n)
            ! Exterior faces are not solved. Only the periodic seam has a
            ! physical value at both ends; never introduce an extra unknown.
            work=nf90_fill_double
            do j=1,size(values,2)
                i=merge(size(values,2)+1-j,j,latitude_reversed)
                work(1+ox:ox+size(values,1),j+oy)=merge(values(:,i),nf90_fill_double,valid(:,i))
            end do
            if (periodic.and.on_xq) work(1,:n)=work(m,:n)
            call check(nf90_put_var(nc,id,work,start=[1,1,record]))
        end subroutine
    end subroutine write_fv_cgrid

    subroutine convert_c_to_a_fields()
        ! Convert a native C-grid solution to collocated A-grid output only at
        ! the final write stage. The solve itself remains on the C grid.
        integer :: field_count, z_count
        do field_count = 1, num_vector2D_fields
            call convert_pair_to_a(phi2D_fields(:,:,field_count), psi2D_fields(:,:,field_count), &
                vector2DX_fields(:,:,field_count), vector2DY_fields(:,:,field_count), &
                vector2DX_phi_fields(:,:,field_count), vector2DX_psi_fields(:,:,field_count), &
                vector2DY_phi_fields(:,:,field_count), vector2DY_psi_fields(:,:,field_count))
        end do
        do field_count = 1, num_vector3D_fields
            do z_count = 1, nzu
                call convert_pair_to_a(phi3D_fields(:,:,z_count,field_count), psi3D_fields(:,:,z_count,field_count), &
                    vector3DX_fields(:,:,z_count,field_count), vector3DY_fields(:,:,z_count,field_count), &
                    vector3DX_phi_fields(:,:,z_count,field_count), vector3DX_psi_fields(:,:,z_count,field_count), &
                    vector3DY_phi_fields(:,:,z_count,field_count), vector3DY_psi_fields(:,:,z_count,field_count))
            end do
        end do
        ! C-grid face constraints do not provide a collocated velocity on the
        ! outer regional center row/column. Mark those extrapolated A points
        ! dry instead of presenting them as solved values.
        if (config%domain_type == 'regional') then
            grid_mask(1,:) = 0.0_real_kind
            grid_mask(nxu,:) = 0.0_real_kind
            grid_mask(:,1) = 0.0_real_kind
            grid_mask(:,nyu) = 0.0_real_kind
        endif
    contains
        subroutine convert_pair_to_a(phi, psi, u, v, cfu, dfu, cfv, dfv)
            real(real_kind), intent(in) :: phi(:,:), u(:,:), v(:,:)
            real(real_kind), intent(inout) :: psi(:,:)
            real(real_kind), intent(out) :: cfu(:,:), dfu(:,:), cfv(:,:), dfv(:,:)
            real(real_kind), allocatable :: cu(:,:), du(:,:), cv(:,:), dv(:,:), work(:,:)
            integer :: nu
            nu = merge(nxu, nxu-1, config%domain_type == 'global')
            allocate(cu(nu,nyu), du(nu,nyu), cv(nxu,nyu-1), dv(nxu,nyu-1))
            call getPolTorVelFD(psi, phi, grid_dx, grid_dy, grid_lat, u, v, cu, du, cv, dv, grid_active)
            call face_pair_to_centers(cu, cv, cfu, cfv)
            call face_pair_to_centers(du, dv, dfu, dfv)
            allocate(work(nxu,nyu))
            call corner_to_centers(psi, work)
            psi = work
            deallocate(cu, du, cv, dv, work)
        end subroutine convert_pair_to_a

        subroutine face_pair_to_centers(uface, vface, ucenter, vcenter)
            real(real_kind), intent(in) :: uface(:,:), vface(:,:)
            real(real_kind), intent(out) :: ucenter(:,:), vcenter(:,:)
            integer :: nx, ny
            nx = size(ucenter,1); ny = size(ucenter,2)
            if (config%domain_type == 'global') then
                ! Face i is east of center i; the west face is i-1, including the seam.
                ucenter = 0.5_real_kind*(uface + cshift(uface,-1,1))
            else
                ucenter(1,:) = uface(1,:)
                ucenter(nx,:) = uface(nx-1,:)
                ucenter(2:nx-1,:) = 0.5_real_kind*(uface(1:nx-2,:) + uface(2:nx-1,:))
            endif
            vcenter(:,1) = vface(:,1)
            vcenter(:,ny) = vface(:,ny-1)
            vcenter(:,2:ny-1) = 0.5_real_kind*(vface(:,1:ny-2) + vface(:,2:ny-1))
        end subroutine face_pair_to_centers

        subroutine corner_to_centers(corner, center)
            real(real_kind), intent(in) :: corner(:,:)
            real(real_kind), intent(out) :: center(:,:)
            integer :: nx, ny
            nx = size(center,1); ny = size(center,2)
            center = 0.0_real_kind
            if (config%domain_type == 'global') then
                center(:,2:ny-1) = 0.25_real_kind * &
                    (corner(:,1:ny-2) + corner(:,2:ny-1) + &
                     cshift(corner(:,1:ny-2),-1,1) + cshift(corner(:,2:ny-1),-1,1))
            else
                center(2:nx-1,2:ny-1) = 0.25_real_kind * &
                    (corner(1:nx-2,1:ny-2) + corner(2:nx-1,1:ny-2) + &
                     corner(1:nx-2,2:ny-1) + corner(2:nx-1,2:ny-1))
            endif
        end subroutine corner_to_centers
    end subroutine convert_c_to_a_fields

    subroutine writeUnfiltHelmHoltzDeompFields(fullfilename, x_dimname, y_dimname, z_dimname, time_dimname)
        ! Write unfiltered Helmholtz potentials and their metadata.
        character(len=*) , intent(in) :: fullfilename, x_dimname, y_dimname, z_dimname, time_dimname
        integer :: file_id, xdim_id, ydim_id, zdim_id, timedim_id, coords_2d(3), coords_3d(4), ncerr , &
                   timevar_id, latvar_id, lonvar_id, zvar_id, field_count, numvars, var_index, counter
        integer :: coords_phi(3), coords_psi(3), coords_u(3), coords_v(3)
        integer :: first_y, last_y, stride_y
        real(real_kind) :: coordinate_scale
    
        character(len=longname_len) :: att_names(2), att_values(2)
        character(len=varname_len) :: varname

        integer(kind=int_kind), allocatable :: varids(:)
        logical, allocatable :: dry(:,:)

        real(kind=real_kind) , allocatable:: dummy2d(:,:,:), & ! x, y, time
                                             dummy3d(:,:,:,:)  ! x, y, z, time

        integer, parameter :: INT_TYPE = 1, DOUBLE_TYPE=3

        numvars = 6*num_vector2D_fields + &  ! phi, psi, phi_x, phi_y, psi_x, psi_y
                  6*num_vector3D_fields      ! phi, psi, phi_x, phi_y, psi_x, psi_y

        allocate(varids(numvars))
        allocate(dummy2d(nxu, nyu, 1), dummy3d(nxu, nyu, nzu,1))
    
        print *, 'writing file ', trim(adjustl(fullfilename))
        
        !-------------------------------------------------------------------
        !  open netcdf file
        !-------------------------------------------------------------------
    
        ncerr = nf90_create(fullfilename, nf90_clobber, file_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'nf90_open to write')
    
        !-------------------------------------------------------------------
        !  define dimensions
        !-------------------------------------------------------------------
    
        call defineDimension(file_id, nxu, xdim_id, x_dimname, 'error in defining xdim')
        call defineDimension(file_id, nyu, ydim_id, y_dimname, 'error in defining ydim')
        call defineDimension(file_id, nzu, zdim_id, z_dimname, 'error in defining zdim')
        
        ncerr = nf90_def_dim(file_id, trim(adjustl(time_dimname)), 1, timedim_id) !NF90_UNLIMITED
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error in defining time dimension')
    
        !-------------------------------------------------------------------
        !  define coordinates
        !-------------------------------------------------------------------
        !-- time
    
        att_names(1) = 'units'
        att_values(1) = timevar_units
    
        att_names(2) = 'calendar'
        att_values(2) = timevar_calendar
        call defineVariables(file_id, time_dimname, DOUBLE_TYPE, (/timedim_id/), timevar_id, att_names, att_values )

    
        !-------------------------------------------------------------------
        !-- vertical level
    
        att_names(1) = 'units'
        att_values(1) = ' '
    
        att_names(2) = 'long_name'
        att_values(2) = 'ROMS vertical co-ordinate(s-rho), 0 at surface -1 at bottom'
        call defineVariables(file_id, z_dimname, DOUBLE_TYPE, (/zdim_id/), zvar_id, att_names, att_values )

        ! Preserve the horizontal coordinates in the decomposition output.
        att_names(1) = 'units'
        att_values(1) = trim(adjustl(config%longitude_units_attr))
        att_names(2) = 'long_name'
        att_values(2) = trim(adjustl(config%longitude_long_name_attr))
        if (config%longitude_is_2d) then
            call defineVariables(file_id, trim(adjustl(config%longitude_name)), DOUBLE_TYPE, &
                                 (/xdim_id, ydim_id/), lonvar_id, att_names, att_values)
        else
            call defineVariables(file_id, trim(adjustl(config%longitude_name)), DOUBLE_TYPE, &
                                 (/xdim_id/), lonvar_id, att_names, att_values)
        endif

        att_names(1) = 'units'
        att_values(1) = trim(adjustl(config%latitude_units_attr))
        att_names(2) = 'long_name'
        att_values(2) = trim(adjustl(config%latitude_long_name_attr))
        if (config%latitude_is_2d) then
            call defineVariables(file_id, trim(adjustl(config%latitude_name)), DOUBLE_TYPE, &
                                 (/xdim_id, ydim_id/), latvar_id, att_names, att_values)
        else
            call defineVariables(file_id, trim(adjustl(config%latitude_name)), DOUBLE_TYPE, &
                                 (/ydim_id/), latvar_id, att_names, att_values)
        endif
    
    
        coords_2d(1)=xdim_id
        coords_2d(2)=ydim_id
        coords_2d(3)=timedim_id
    
    
        coords_3d(1)=xdim_id
        coords_3d(2)=ydim_id
        coords_3d(3)=zdim_id
        coords_3d(4)=timedim_id
        coords_phi = (/xdim_id, ydim_id, timedim_id/)
        coords_psi = coords_phi
        coords_u = coords_phi
        coords_v = coords_phi
        var_index = 1
        do field_count=1, num_vector2D_fields

            varname = trim(adjustl(phi2D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(phi2D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(phi2D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_phi, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(psi2D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(psi2D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(psi2D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_psi, varids(var_index), att_names, att_values )
            var_index = var_index + 1


            varname = trim(adjustl(vector2DX_phi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DX_phi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DX_phi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_u, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector2DY_phi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DY_phi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DY_phi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_v, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector2DX_psi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DX_psi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DX_psi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_u, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector2DY_psi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DY_psi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DY_psi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_v, varids(var_index), att_names, att_values )
            var_index = var_index + 1
        end do

        do field_count=1, num_vector3D_fields

            varname = trim(adjustl(phi3D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(phi3D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(phi3D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(psi3D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(psi3D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(psi3D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1


            varname = trim(adjustl(vector3DX_phi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DX_phi_fields_info(field_count)%units))    
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DX_phi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector3DY_phi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DY_phi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DY_phi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector3DX_psi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DX_psi_fields_info(field_count)%units))    
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DX_psi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector3DY_psi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DY_psi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DY_psi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1
            
        end do

        ncerr = nf90_put_att(file_id, nf90_global, 'discretization', trim(config%discretization))
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'writing Helmholtz discretization')
        ncerr = nf90_put_att(file_id,nf90_global,'input_grid',trim(config%grid_type))
        if (ncerr /= nf90_noerr) call handle_err(ncerr,'writing input grid')
        ncerr = nf90_put_att(file_id,nf90_global,'output_grid','A')
        if (ncerr /= nf90_noerr) call handle_err(ncerr,'writing output grid')
        call finish_output_definition(file_id, xdim_id, ydim_id, varids, latitude_reversed, dry)

        ! Put time, lengthscale and z co-ordinates value

        do counter = 1, num_zlevels
            ncerr = nf90_put_var(file_id, zvar_id,(/vertDim_vals(counter)/),       &
                      start = (/counter/), &
                      count = (/1/))
            if(ncerr /= nf90_noerr) call handle_err(ncerr, 'writing z co-ordinate vals')
        end do

        ncerr = nf90_put_var(file_id, timevar_id, (/timevar_val(1)/),       &
                 start = (/1/), &
                 count = (/1/))
        if(ncerr /= nf90_noerr) call handle_err(ncerr, 'time co-ordinate vals')

        ! The fields have been restored to the input order. Write their
        ! coordinate axes in the same order without modifying the solver grid.
        first_y = merge(nyu,1,latitude_reversed)
        last_y = merge(1,nyu,latitude_reversed)
        stride_y = merge(-1,1,latitude_reversed)
        ! Reuse the heap buffer: passing an array expression to nf90_put_var
        ! creates a full-grid stack temporary (12 MB for a ROMS coordinate).
        coordinate_scale = 1.0_real_kind
        if (config%coordinate_units == 'degrees') coordinate_scale = 180.0_real_kind/acos(-1.0_real_kind)
        if (config%longitude_is_2d) then
            dummy2d(:,:,1) = grid_lon(:,first_y:last_y:stride_y)*coordinate_scale
            ncerr = nf90_put_var(file_id, lonvar_id, dummy2d(:,:,1))
        else
            ncerr = nf90_put_var(file_id, lonvar_id, grid_lon(:,1)*coordinate_scale)
        endif
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'writing longitude values')
        if (config%latitude_is_2d) then
            dummy2d(:,:,1) = grid_lat(:,first_y:last_y:stride_y)*coordinate_scale
            ncerr = nf90_put_var(file_id, latvar_id, dummy2d(:,:,1))
        else
            ncerr = nf90_put_var(file_id, latvar_id, grid_lat(1,first_y:last_y:stride_y)*coordinate_scale)
        endif
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'writing latitude values')

        ! Start writing variables
        var_index = 1

        do field_count=1, num_vector2D_fields
            dummy2d(:, :, 1) = phi2D_fields(:, :, field_count)
            if (allocated(dry)) call mask_output(dummy2d(:,:,:), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                    start = (/1, 1, 1/), &
                    count = (/nxu, nyu, 1 /))
            var_index = var_index + 1

            dummy2d(:, :, 1) = psi2D_fields(:, :, field_count)
            if (allocated(dry)) call mask_output(dummy2d(:,:,:), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                    start = (/1, 1, 1/), &
                    count = (/nxu, nyu, 1 /))
            var_index = var_index + 1

            dummy2d(:, :, 1) = vector2DX_phi_fields(:, :, field_count)
            if (allocated(dry)) call mask_output(dummy2d(:,:,:), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                    start = (/1, 1, 1/), &
                    count = (/nxu, nyu, 1 /))
            var_index = var_index + 1

            dummy2d(:, :, 1) = vector2DY_phi_fields(:, :, field_count)
            if (allocated(dry)) call mask_output(dummy2d(:,:,:), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                    start = (/1, 1, 1/), &
                    count = (/nxu, nyu, 1 /))
            var_index = var_index + 1

            dummy2d(:, :, 1) = vector2DX_psi_fields(:, :, field_count)
            if (allocated(dry)) call mask_output(dummy2d(:,:,:), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                    start = (/1, 1, 1/), &
                    count = (/nxu, nyu, 1 /))
            var_index = var_index + 1

            dummy2d(:, :, 1) = vector2DY_psi_fields(:, :, field_count)
            if (allocated(dry)) call mask_output(dummy2d(:,:,:), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                    start = (/1, 1, 1/), &
                    count = (/nxu, nyu, 1 /))
            var_index = var_index + 1
        end do

        do field_count=1, num_vector3D_fields
            dummy3d(:,:,:, 1) = phi3D_fields(:,:, :, field_count)
            if (allocated(dry)) call mask_output(dummy3d(:,:,:,1), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                    start = (/1, 1, 1, 1/), &
                    count = (/nxu, nyu, nzu, 1 /))
            var_index = var_index + 1

            dummy3d(:,:,:, 1) = psi3D_fields(:,:, :, field_count)
            if (allocated(dry)) call mask_output(dummy3d(:,:,:,1), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                    start = (/1, 1, 1, 1/), &
                    count = (/nxu, nyu, nzu, 1 /))
            var_index = var_index + 1

            dummy3d(:,:,:, 1) = vector3DX_phi_fields(:,:, :, field_count)
            if (allocated(dry)) call mask_output(dummy3d(:,:,:,1), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                    start = (/1, 1, 1, 1/), &
                    count = (/nxu, nyu, nzu, 1 /))
            var_index = var_index + 1

            dummy3d(:,:,:, 1) = vector3DY_phi_fields(:,:, :, field_count)
            if (allocated(dry)) call mask_output(dummy3d(:,:,:,1), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                    start = (/1, 1, 1, 1/), &
                    count = (/nxu, nyu, nzu, 1 /))
            var_index = var_index + 1

            dummy3d(:,:,:, 1) = vector3DX_psi_fields(:,:, :, field_count)
            if (allocated(dry)) call mask_output(dummy3d(:,:,:,1), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                    start = (/1, 1, 1, 1/), &
                    count = (/nxu, nyu, nzu, 1 /))
            var_index = var_index + 1

            dummy3d(:,:,:, 1) = vector3DY_psi_fields(:,:, :, field_count)
            if (allocated(dry)) call mask_output(dummy3d(:,:,:,1), dry)
            ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                    start = (/1, 1, 1, 1/), &
                    count = (/nxu, nyu, nzu, 1 /))
            var_index = var_index + 1
        end do

        ncerr = nf90_close(file_id)
        if (ncerr /= nf90_noerr) stop 'at close'

    end subroutine

    subroutine readHelmHoltzDeompFields(filename, time_index)
        ! Read previously saved Helmholtz potentials for one time step.

        character(len=*) , intent(in) :: filename
        integer(kind=int_kind) :: time_index

        integer(kind=int_kind) :: f_error, ierr, file_id, ncerr, nfields, nzlevels, &
                                  z_index, field_count, z_count, field_count3, fieldIndex

        character (len=units_len) :: check_timevar_units, check_timevar_calendar
        real (kind=real_kind) :: check_timevar_val(1)
        real (kind=real_kind) :: check_vertDim_vals(nzu)

        integer numvars, dummy_count

        print *,''
        print *, 'Opening file  ', trim(adjustl(filename)), ' ... '

        ierr = nf90_open(trim(adjustl(filename)), nf90_nowrite, file_id)
        if ( ierr .NE. nf90_noerr )  call handle_err(ierr, 'nf90_open')

        print *,''
        print *, 'Opened  ', trim(adjustl(filename))

        call getTimeVar(file_id, trim(adjustl(timevar_name)), &
                                                check_timevar_units, check_timevar_calendar, 1, &
                                                check_timevar_val, "error getting time variable info "//timevar_name)

        if (config%num_of_scalar3D_fields_to_read > 0 .or. &
            config%num_of_vector3D_fields_to_read > 0) then
            call getVertDimVals(file_id, nzu, trim(adjustl(vertdim_name)), &
                                (/(dummy_count, dummy_count=1,nzu, 1)/), &
                                check_vertdim_vals, "error getting vertical dim ")
        else
            check_vertdim_vals = 0.0_real_kind
        endif

        if (trim(adjustl(check_timevar_units)) .NE. trim(adjustl(timevar_units))) then
            print *, "TIME UNITS ARE DIFFERENT BETWEEN HELMHOLTZ DECOMP FILES AND MAIN INPUT FILES"
            stop 'ERROR'
        endif
        if (trim(adjustl(check_timevar_calendar)) .NE. trim(adjustl(timevar_calendar))) then
            print *, "TIME CALENDAR ARE DIFFERENT BETWEEN HELMHOLTZ DECOMP FILES AND MAIN INPUT FILES"
            stop 'ERROR'
        endif
        if (timevar_val(1) .NE. check_timevar_val(1)) then
            print *, 'TIME VALUE IS DIFFERENT BETWEEN HELMHOLTZ DECOMP FILES AND MAIN INPUT FILES'
            stop 'ERROR'
        endif

        do z_count = 1, nzu
            if (check_vertDim_vals(z_count) .NE. vertDim_vals(z_count)) stop 'ERROR, vertdim vals different HELMHOLTZ/MAIN INPUT'
        end do


        
        ! Only potentials are consumed by filtering. Read their actual
        ! physical extents, not the padded velocity workspace.
        do field_count=1,num_vector2D_fields
            call load_potential(phi2D_fields_info(field_count)%varname,phi2D_fields(:,:,field_count),.false.,[1])
            call load_potential(psi2D_fields_info(field_count)%varname,psi2D_fields(:,:,field_count),.true.,[1])
        end do
        do field_count=1,num_vector3D_fields
            do z_count=1,nzu
                call load_potential(phi3D_fields_info(field_count)%varname, &
                    phi3D_fields(:,:,z_count,field_count),.false.,[z_count,1])
                call load_potential(psi3D_fields_info(field_count)%varname, &
                    psi3D_fields(:,:,z_count,field_count),.true.,[z_count,1])
            end do
        end do
        ncerr=nf90_close(file_id)
        if (ncerr/=nf90_noerr) call handle_err(ncerr,'closing decomposition')
    contains
        subroutine load_potential(name,field,stream,record)
            character(*), intent(in) :: name
            real(real_kind), intent(out) :: field(:,:)
            logical, intent(in) :: stream
            integer, intent(in) :: record(:)
            integer :: id,m,n,rc,dims(4),mx,my,offset
            real(real_kind), allocatable :: values(:,:)
            m=nxu; n=nyu
            if (stream.and.config%output_grid=='C') then
                n=nyu-1
                if (config%domain_type=='regional') m=nxu-1
            endif
            allocate(values(m,n))
            rc=nf90_inq_varid(file_id,trim(name),id)
            if (rc/=nf90_noerr) call handle_err(rc,'finding '//name)
            offset=0
            if (stream.and.config%output_grid=='C') then
                rc=nf90_inquire_variable(file_id,id,dimids=dims)
                if (rc==nf90_noerr) rc=nf90_inquire_dimension(file_id,dims(1),len=mx)
                if (rc==nf90_noerr) rc=nf90_inquire_dimension(file_id,dims(2),len=my)
                if (rc/=nf90_noerr) call handle_err(rc,'reading corner dimensions')
                if (mx==nxu+1.and.my==nyu+1) then
                    offset=1
                else if (mx/=m.or.my/=n) then
                    error stop 'Unexpected streamfunction dimensions'
                endif
            endif
            rc=nf90_get_var(file_id,id,values,start=[1+offset,1+offset,record])
            if (rc/=nf90_noerr) call handle_err(rc,'reading '//name)
            if (latitude_reversed) call reverse_y(values)
            where (values==nf90_fill_double) values=0
            field=0
            field(:m,:n)=values
        end subroutine
    end subroutine

    ! Write gathered coarse-grained fields and coordinate metadata.
    subroutine writeCoarseGrainedFields(fullfilename, x_dimname, y_dimname, &
                                        z_dimname, filter_dimname, time_dimname)
        character(len=*) , intent(in) :: fullfilename, x_dimname, y_dimname, z_dimname, &
                                         filter_dimname, time_dimname

        integer :: file_id, xdim_id, ydim_id, zdim_id, filterdim_id, timedim_id, &
                   coords_2d(4), coords_3d(5), ncerr , &
                   timevar_id, latvar_id, lonvar_id, zvar_id, &
                   filtervar_id, field_count, numvars, var_index, counter
    
        character(len=longname_len) :: att_names(2), att_values(2)
        character(len=varname_len) :: varname

        integer(kind=int_kind), allocatable :: varids(:)
        logical, allocatable :: dry(:,:)

        real(kind=real_kind) , allocatable:: dummy2d(:,:,:,:), dummy3d(:,:,:,:,:) ! x, y, z, filterlength, time

        integer, parameter :: INT_TYPE = 1, DOUBLE_TYPE=3



        numvars = num_scalar2D_fields + num_scalar3D_fields + &
                  6*num_vector2D_fields + &  ! OL_psi, OL_phi, OL_phi_u, OL_phi_v , OL_psi_u, OL_psi_v 
                  7*num_vector3D_fields      ! OL_psi, OL_phi, OL_phi_u, OL_phi_v , OL_psi_u, OL_psi_v , OL_w

        

        allocate(varids(numvars))
        allocate(dummy2d(nxu,nyu,1,1), dummy3d(nxu,nyu,nzu,1,1))
    
        print *, 'writing file ', trim(adjustl(fullfilename))
        
        !-------------------------------------------------------------------
        !  open netcdf file
        !-------------------------------------------------------------------
    
        ncerr = nf90_create(fullfilename, IOR(NF90_CLOBBER, NF90_NETCDF4), file_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'nf90_open to write')
    
        !-------------------------------------------------------------------
        !  define dimensions
        !-------------------------------------------------------------------
    
        call defineDimension(file_id, nxu, xdim_id, x_dimname, 'error in defining xdim')
        call defineDimension(file_id, nyu, ydim_id, y_dimname, 'error in defining ydim')
        call defineDimension(file_id, nzu, zdim_id, z_dimname, 'error in defining zdim')
        call defineDimension(file_id, num_filterlengths, filterdim_id, filter_dimname, 'error in defining filterdim')
        !call defineDimension(file_id, 1, timedim_id, timedim_name, 'error in defining timedim')
    
        ncerr = nf90_def_dim(file_id, trim(adjustl(time_dimname)), 1, timedim_id) !NF90_UNLIMITED
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error in defining time dimension')
    
        !-------------------------------------------------------------------
        !  define coordinates
        !-------------------------------------------------------------------
        !-- time
    
        att_names(1) = 'units'
        att_values(1) = timevar_units
    
        att_names(2) = 'calendar'
        att_values(2) = timevar_calendar
        call defineVariables(file_id, time_dimname, DOUBLE_TYPE, (/timedim_id/), timevar_id, att_names, att_values )
    
        !-------------------------------------------------------------------
        !-- filterlength
        att_names(1) = 'units'
        att_values(1) = 'kilometers'
    
        att_names(2) = 'long_name'
        att_values(2) = 'coarse graining filtering isotropic xy kernel'
        call defineVariables(file_id, filter_dimname, DOUBLE_TYPE, (/filterdim_id/), filtervar_id, att_names, att_values )
    
        !-------------------------------------------------------------------
        !-- vertical level
    
        att_names(1) = 'units'
        att_values(1) = ' '
    
        att_names(2) = 'long_name'
        att_values(2) = 'ROMS vertical co-ordinate(s-rho), 0 at surface -1 at bottom'
        call defineVariables(file_id, z_dimname, DOUBLE_TYPE, (/zdim_id/), zvar_id, att_names, att_values )

        ! Preserve the input horizontal coordinates in the filtered file.  The
        ! coordinate names remain configurable (ROMS, MOM6, ERA5, GLORYS, ...).
        att_names(1) = 'units'
        att_values(1) = trim(adjustl(config%longitude_units_attr))
        att_names(2) = 'long_name'
        att_values(2) = trim(adjustl(config%longitude_long_name_attr))
        if (config%longitude_is_2d) then
            call defineVariables(file_id, trim(adjustl(config%longitude_name)), DOUBLE_TYPE, (/xdim_id, ydim_id/), &
                                 lonvar_id, att_names, att_values)
        else
            call defineVariables(file_id, trim(adjustl(config%longitude_name)), DOUBLE_TYPE, (/xdim_id/), &
                                 lonvar_id, att_names, att_values)
        endif

        att_names(1) = 'units'
        att_values(1) = trim(adjustl(config%latitude_units_attr))
        att_names(2) = 'long_name'
        att_values(2) = trim(adjustl(config%latitude_long_name_attr))
        if (config%latitude_is_2d) then
            call defineVariables(file_id, trim(adjustl(config%latitude_name)), DOUBLE_TYPE, (/xdim_id, ydim_id/), &
                                 latvar_id, att_names, att_values)
        else
            call defineVariables(file_id, trim(adjustl(config%latitude_name)), DOUBLE_TYPE, (/ydim_id/), &
                                 latvar_id, att_names, att_values)
        endif


    
    
        coords_2d(1)=xdim_id
        coords_2d(2)=ydim_id
        coords_2d(3)=filterdim_id
        coords_2d(4)=timedim_id
    
    
        coords_3d(1)=xdim_id
        coords_3d(2)=ydim_id
        coords_3d(3)=zdim_id
        coords_3d(4)=filterdim_id
        coords_3d(5)=timedim_id

        ! print *, 'coords definition complete'
        var_index = 1
        do field_count =1, num_scalar2D_fields
            varname = trim(adjustl(scalar2D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(scalar2D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(scalar2D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1
            
        end do
        ! print *, '2D scalar definition complete'

        do field_count =1, num_scalar3D_fields
            varname = trim(adjustl(scalar3D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(scalar3D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(scalar3D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1
            
        end do
        ! print *, '3D scalar definition complete'

        do field_count=1, num_vector2D_fields
            varname = trim(adjustl(phi2D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(phi2D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(phi2D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(psi2D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(psi2D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(psi2D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector2DX_phi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DX_phi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DX_phi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector2DY_phi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DY_phi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DY_phi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector2DX_psi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DX_psi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DX_psi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector2DY_psi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector2DY_psi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector2DY_psi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, DOUBLE_TYPE, coords_2d, varids(var_index), att_names, att_values )
            var_index = var_index + 1
        end do
        ! print *, '2D vector definition complete'

        do field_count=1, num_vector3D_fields
            varname = trim(adjustl(phi3D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(phi3D_fields_info(field_count)%units))    
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(phi3D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(psi3D_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(psi3D_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(psi3D_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector3DX_phi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DX_phi_fields_info(field_count)%units))    
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DX_phi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector3DY_phi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DY_phi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DY_phi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector3DX_psi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DX_psi_fields_info(field_count)%units))    
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DX_psi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1

            varname = trim(adjustl(vector3DY_psi_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DY_psi_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DY_psi_fields_info(field_count)%long_name))

            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1


            varname = trim(adjustl(vector3DZ_fields_info(field_count)%varname))
            att_names(1) = 'units'
            att_values(1) = trim(adjustl(vector3DZ_fields_info(field_count)%units))
            att_names(2) = 'long_name'
            att_values(2) = trim(adjustl(vector3DZ_fields_info(field_count)%long_name))
            
            call defineVariables(file_id, varname, 2, coords_3d, varids(var_index), att_names, att_values )
            var_index = var_index + 1
            
        end do
        ! print *, '3D scalar definition complete'

        call finish_output_definition(file_id, xdim_id, ydim_id, varids, .false., dry)

        ! Put time, lengthscale and z co-ordinates value

        do counter = 1, num_zlevels
            ncerr = nf90_put_var(file_id, zvar_id,(/vertDim_vals(counter)/),       &
                      start = (/counter/), &
                      count = (/1/))
            if(ncerr /= nf90_noerr) call handle_err(ncerr, 'writing z co-ordinate vals')
        end do
        ! print *, 's_rho write complete'

        ! print *, 's_w write complete'

        do counter = 1, num_filterlengths
            ncerr = nf90_put_var(file_id, filtervar_id,(/arr_filterlengths(counter)/),       &
                      start = (/counter/), &
                      count = (/1/))
            if(ncerr /= nf90_noerr) call handle_err(ncerr, 'writing filterlength co-ordinate vals')
        end do
        ! print *, 'filterlength write complete'

        ncerr = nf90_put_var(file_id, timevar_id, (/timevar_val(1)/),       &
                 start = (/1/), &
                 count = (/1/))
        if(ncerr /= nf90_noerr) call handle_err(ncerr, 'time co-ordinate vals')

        if (trim(adjustl(config%coordinate_units)) == 'degrees') then
            if (config%longitude_is_2d) then
                dummy2d(:,:,1,1) = grid_lon * 180.0_real_kind / acos(-1.0_real_kind)
                ncerr = nf90_put_var(file_id, lonvar_id, dummy2d(:,:,1,1))
            else
                ncerr = nf90_put_var(file_id, lonvar_id, grid_lon(:,1) * 180.0_real_kind / acos(-1.0_real_kind))
            endif
            if (config%latitude_is_2d) then
                dummy2d(:,:,1,1) = grid_lat * 180.0_real_kind / acos(-1.0_real_kind)
                ncerr = nf90_put_var(file_id, latvar_id, dummy2d(:,:,1,1))
            else
                ncerr = nf90_put_var(file_id, latvar_id, grid_lat(1,:) * 180.0_real_kind / acos(-1.0_real_kind))
            endif
        else
            if (config%longitude_is_2d) then
                ncerr = nf90_put_var(file_id, lonvar_id, grid_lon)
            else
                ncerr = nf90_put_var(file_id, lonvar_id, grid_lon(:,1))
            endif
            if (config%latitude_is_2d) then
                ncerr = nf90_put_var(file_id, latvar_id, grid_lat)
            else
                ncerr = nf90_put_var(file_id, latvar_id, grid_lat(1,:))
            endif
        endif
        if(ncerr /= nf90_noerr) call handle_err(ncerr, 'writing horizontal coordinate values')
        ! print *, 'time write complete'


        ! Start writing variables
        do counter = 1, num_filterlengths
            var_index = 1
            do field_count =1, num_scalar2D_fields
                dummy2d(:,:, 1,1) = OL_scalar2D_fields(:,:, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1    
            end do
            ! print *, '2d scalar write complete', counter, 'of', num_filterlengths

            do field_count =1, num_scalar3D_fields
                dummy3d(:,:, :, 1,1) = OL_scalar3D_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1    
            end do
            ! print *, '3d scalar write complete', counter, 'of', num_filterlengths

            do field_count=1, num_vector2D_fields
                dummy2d(:, :, 1,1) = OL_phi2D_fields(:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1

                dummy2d(:, :, 1,1) = OL_psi2D_fields(:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1

                dummy2d(:, :, 1,1) = OL_vector2DX_phi_fields(:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1

                dummy2d(:, :, 1,1) = OL_vector2DY_phi_fields(:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1

                dummy2d(:, :, 1,1) = OL_vector2DX_psi_fields(:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1

                dummy2d(:, :, 1,1) = OL_vector2DY_psi_fields(:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy2d(:,:,:,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy2d,       &
                        start = (/1, 1, counter, 1/), &
                        count = (/nxu, nyu, 1, 1 /))
                var_index = var_index + 1
            end do
            ! print *, '2d vector write complete', counter, 'of', num_filterlengths

            do field_count=1, num_vector3D_fields
                dummy3d(:,:,:, 1,1) = OL_phi3D_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1
                ! print *, '3d phi write complete'

                dummy3d(:,:,:, 1,1) = OL_psi3D_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1
                ! print *, '3d psi write complete'

                dummy3d(:,:,:, 1,1) = OL_vector3DX_phi_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1
                ! print *, '3d xvec phi write complete'

                dummy3d(:,:,:, 1,1) = OL_vector3DY_phi_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1
                ! print *, '3d yvec phi write complete'

                dummy3d(:,:,:, 1,1) = OL_vector3DX_psi_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1
                !print *, '3d xvec psi write complete'

                dummy3d(:,:,:, 1,1) = OL_vector3DY_psi_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1
                !print *, '3d yvec psi write complete'
                
                dummy3d(:,:,:, 1,1) = OL_vector3DZ_fields(:,:, :, field_count, counter)
                if (allocated(dry)) call mask_output(dummy3d(:,:,:,1,1), dry)
                ncerr = nf90_put_var(file_id, varids(var_index), dummy3d,       &
                        start = (/1, 1, 1, counter, 1/), &
                        count = (/nxu, nyu, nzu, 1, 1 /))
                var_index = var_index + 1
                !print *, '3d zvec write complete'
                
            end do
            ! print *, '3d vector write complete', counter, 'of', num_filterlengths
        end do

        deallocate(varids)
        deallocate(dummy2d, dummy3d)

        ncerr = nf90_close(file_id)
        if (ncerr /= nf90_noerr) stop 'at close'
    
    
    end subroutine


   


end module
