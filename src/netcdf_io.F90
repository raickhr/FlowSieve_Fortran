! Low-level NetCDF dimension, variable, coordinate, and metadata helpers.
module netcdf_io
    use gridModule
    use ncdf_wrapper
    use kinds
    use configurationMod
    implicit none

    contains

    subroutine getTimeVar(fileid, varname_in_ncfile, units, calendar, time_index, value, error_string)
        ! Read one time coordinate and its units/calendar metadata.
        integer, intent(in) :: fileid, time_index
        character(*), intent(in) :: varname_in_ncfile, error_string
        character(len=units_len), intent(out) :: units, calendar
        real(kind=real_kind), intent(out) :: value(1)

        integer :: ncerr, varid, startcount(1), endcount(1)

        startcount = (/time_index/)
        endcount = (/1/)
        ncerr = nf90_inq_varid(fileid, varname_in_ncfile, varid)
        if ( ncerr .NE. nf90_noerr )  call handle_err(ncerr, error_string)

        ncerr = nf90_get_att(fileid, varid, "units", units)
        if (ncerr .NE. nf90_noerr) call handle_err(ncerr, "error obtaining units of "//varname_in_ncfile)

        ncerr = nf90_get_att(fileid, varid, "calendar", calendar)
        if (ncerr .NE. nf90_noerr) call handle_err(ncerr, "error obtaining calendar of "//varname_in_ncfile)

        ncerr = nf90_get_var(fileid, varid, value, startcount, endcount)
        if (ncerr .NE. nf90_noerr) call handle_err(ncerr, "error obtaining value of "//varname_in_ncfile)

    end subroutine

    subroutine getVertDimVals(fileid, nz, varname_in_ncfile, vertdim_indices, vertdim_vals, error_string)
        ! Read selected cell-center vertical coordinate values.
        integer, intent(in) :: fileid, nz
        character(*), intent(in) :: varname_in_ncfile, error_string
        integer, intent(in) :: vertdim_indices(nz)
        real(kind=real_kind), intent(out) :: vertdim_vals(nz)

        integer :: ncerr, varid, vert_index, vert_index_count, startcount(1), endcount(1)
        real(kind=real_kind) :: readval(1)
        
        endcount = (/1/)
        do vert_index_count=1, nz
            vert_index = vertdim_indices(vert_index_count)
            startcount = (/vert_index/)

            ncerr = nf90_inq_varid(fileid, varname_in_ncfile, varid)
            if ( ncerr .NE. nf90_noerr )  call handle_err(ncerr, error_string)

            ncerr = nf90_get_var(fileid, varid, readval, startcount, endcount)
            if (ncerr .NE. nf90_noerr) call handle_err(ncerr, "error obtaining value of "//varname_in_ncfile)
            vertdim_vals(vert_index_count) = readval(1)

        end do


    end subroutine


    subroutine getVar2D_real(fileid, varname_in_ncfile, varArr,  error_string )
        ! Read a two-dimensional real variable from an open NetCDF file.
        integer, intent(in) :: fileid
        character (*), intent(in) :: varname_in_ncfile, error_string
        real (kind=real_kind), intent(out):: varArr(:,:)

        integer :: ncerr, varid
        real(kind=real_kind), allocatable :: tmp(:,:)

        ncerr = nf90_inq_varid(fileid, varname_in_ncfile, varid)
        if ( ncerr .NE. nf90_noerr )  call handle_err(ncerr, error_string)
        allocate(tmp(nyu,nxu))
        ncerr = nf90_get_var(fileid, varid, tmp)
        if (ncerr == nf90_noerr) varArr = transpose(tmp)
        deallocate(tmp)
        if ( ncerr .NE. nf90_noerr )  call handle_err(ncerr, error_string)
        print *,'complete reading ', varname_in_ncfile
    end subroutine

    subroutine getVar3DatZlevel_real(fileid, varname_in_ncfile, z_index, time_index, varArr, units, long_name, error_string )
        ! Read one vertical level of a three-dimensional time-varying variable.
        integer, intent(in) :: fileid, z_index, time_index
        character (*), intent(in) :: varname_in_ncfile, error_string
        character (len=units_len), intent(out) :: units
        character (len=longname_len), intent(out) :: long_name
        real (kind=real_kind), intent(out):: varArr(:,:)

        integer :: ncerr, varid, endcount(4), startcount(4), dims(4), ndims
        character(len=varname_len) :: first_dim
        real(kind=real_kind), allocatable :: tmp(:,:)

        ! check to see if variable is present
        ncerr = nf90_inq_varid(fileid, varname_in_ncfile, varid)
        if ( ncerr .NE. nf90_noerr )  call handle_err(ncerr, error_string)

        ! check to see if variable attribute units is present and get units string
        ncerr = nf90_get_att(fileid, varid, "units", units)
        if (ncerr .NE. nf90_noerr) call handle_err(ncerr, "error obtaining units of "//varname_in_ncfile)

        ! check to see if variable attribute long_name is present and get long_name string
        ncerr = nf90_get_att(fileid, varid, "long_name", long_name)
        if (ncerr .NE. nf90_noerr) call handle_err(ncerr, "error obtaining long_name of "//varname_in_ncfile)

        startcount = (/1, 1, z_index, time_index/) !x, y, z, time
        ! Fortran reverses CDL dimensions. ROMS (time,s,eta,xi) is
        ! already in x,y order; retain support for the transposed layout.
        ncerr = nf90_inquire_variable(fileid, varid, ndims=ndims, dimids=dims)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, error_string)
        if (ndims /= 4) error stop 'expected two horizontal dimensions, depth and time'
        ncerr = nf90_inquire_dimension(fileid, dims(1), name=first_dim)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, error_string)
        if (first_dim == config%x_dim_name) then
            endcount = (/nxu, nyu, 1, 1/)
            ncerr = nf90_get_var(fileid, varid, varArr, startcount, endcount)
        else
            endcount = (/nyu, nxu, 1, 1/)
            allocate(tmp(nyu,nxu))
            ncerr = nf90_get_var(fileid, varid, tmp, startcount, endcount)
            if (ncerr == nf90_noerr) varArr = transpose(tmp)
        endif
        if ( ncerr .NE. nf90_noerr )  call handle_err(ncerr, error_string)
        print *,'complete reading ', varname_in_ncfile
    end subroutine

    subroutine getVar2D_WithAttrs_real(fileid, varname_in_ncfile, time_index, varArr, units, long_name, error_string )
        ! Read a two-dimensional field and return its common attributes.
        integer, intent(in) :: fileid, time_index
        character (*), intent(in) :: varname_in_ncfile, error_string
        character (len=units_len), intent(out) :: units
        character (len=longname_len), intent(out) :: long_name
        real (kind=real_kind), intent(out):: varArr(:,:)

        integer :: ncerr, varid, ndims, dimids(3), dimlen(3), dim_index
        character(len=varname_len) :: dim_name
        real(kind=real_kind), allocatable :: tmp_time_first(:,:,:), tmp_time_last(:,:,:), tmp_2d(:,:)

        ! check to see if variable is present
        ncerr = nf90_inq_varid(fileid, varname_in_ncfile, varid)
        if ( ncerr .NE. nf90_noerr )  call handle_err(ncerr, error_string)

        ! check to see if variable attribute units is present and get units string
        ! ncerr = nf90_inq_att(fileid, varid, "units", &
        !                         len = unitlength)
        ! if ( ncerr .NE. nf90_noerr) call handle_err(ncerr, "error inq units of "//varname_in_ncfile)
        ncerr = nf90_get_att(fileid, varid, "units", units)
        if (ncerr .NE. nf90_noerr) call handle_err(ncerr, "error obtaining units of "//varname_in_ncfile)

        ! check to see if variable attribute long_name is present and get long_name string
        ! ncerr = nf90_inq_att(fileid, varid, "long_name", &
        !                         len = longnamelength)
        ! if ( ncerr .NE. nf90_noerr) call handle_err(ncerr, "error inq long_name of "//varname_in_ncfile)
        ncerr = nf90_get_att(fileid, varid, "long_name", long_name)
        if (ncerr .NE. nf90_noerr) call handle_err(ncerr, "error obtaining long_name of "//varname_in_ncfile)

        ncerr = nf90_inquire_variable(fileid, varid, ndims=ndims, dimids=dimids)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error inspecting dimensions of '//varname_in_ncfile)

        if (ndims == 2) then
            ! A true 2-D field has no time dimension; the caller still
            ! supplies a time index for the common field-processing loop.
            allocate(tmp_2d(nxu,nyu))
            ncerr = nf90_get_var(fileid, varid, tmp_2d)
            if (ncerr == nf90_noerr) varArr = tmp_2d
            deallocate(tmp_2d)
        else if (ndims == 3) then
            dim_index = 0
            do dim_index = 1, 3
                ncerr = nf90_inquire_dimension(fileid, dimids(dim_index), name=dim_name)
                if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error reading dimension name')
                ncerr = nf90_inquire_dimension(fileid, dimids(dim_index), len=dimlen(dim_index))
                if (ncerr /= nf90_noerr) call handle_err(ncerr, 'error reading dimension length')
                if (trim(adjustl(dim_name)) == trim(adjustl(config%timevar_name))) exit
            end do

            if (dim_index == 1) then
                ! The NetCDF-Fortran dimension list is reversed from the
                ! CDL declaration.  This is the common ROMS layout where
                ! time is first in the Fortran view: (time, x, y).
                allocate(tmp_time_first(dimlen(1),nxu,nyu))
                ncerr = nf90_get_var(fileid, varid, tmp_time_first)
                if (ncerr == nf90_noerr) varArr = tmp_time_first(time_index,:,:)
                deallocate(tmp_time_first)
            else if (dim_index == 3) then
                ! ERA5/CF layout has time first in the file, hence last in
                ! the Fortran view: (x, y, time).
                allocate(tmp_time_last(nxu,nyu,dimlen(3)))
                ncerr = nf90_get_var(fileid, varid, tmp_time_last)
                if (ncerr == nf90_noerr) varArr = tmp_time_last(:,:,time_index)
                deallocate(tmp_time_last)
            else
                error stop 'time dimension must be first or last for 2-D fields'
            endif
        else
            error stop 'configured 2-D field must have two or three dimensions'
        endif
        if ( ncerr .NE. nf90_noerr )  call handle_err(ncerr, error_string)
        print *,'complete reading ', varname_in_ncfile
    end subroutine

    subroutine read_c_component(fileid,name,component,time_index,values,units,long_name,level)
        ! Accept (time,[level,]y,x) and the analytical fixture's (y,x,time).
        integer, intent(in) :: fileid,time_index
        integer, optional, intent(in) :: level
        character(*), intent(in) :: name,component
        character(*), intent(out) :: units,long_name
        real(real_kind), intent(out) :: values(:,:)
        integer :: rc,id,m,n,ox,oy,dims(4),nd,shape_in(4),k,xy(2),tdim
        real(real_kind), allocatable :: buf(:,:)
        rc=nf90_inq_varid(fileid,name,id)
        if (rc/=nf90_noerr) call handle_err(rc,'finding '//name)
        rc=nf90_get_att(fileid,id,'units',units)
        if (rc/=nf90_noerr) call handle_err(rc,'reading units of '//name)
        rc=nf90_get_att(fileid,id,'long_name',long_name)
        if (rc/=nf90_noerr) long_name=name
        m=nxu
        n=nyu
        if (component=='u'.and.config%domain_type=='regional') m=nxu-1
        if (component=='v') n=nyu-1
        rc=nf90_inquire_variable(fileid,id,ndims=nd)
        if (rc/=nf90_noerr.or.nd/=merge(4,3,present(level))) error stop 'Bad staggered variable rank'
        rc=nf90_inquire_variable(fileid,id,dimids=dims)
        if (rc/=nf90_noerr) call handle_err(rc,'reading dimensions of '//name)
        do k=1,nd
            rc=nf90_inquire_dimension(fileid,dims(k),len=shape_in(k))
            if (rc/=nf90_noerr) call handle_err(rc,'reading shape of '//name)
        end do
        ! MOM6 has nx+1 U and ny+1 V faces. Keep just the solver faces:
        ! skip the west seam copy on a periodic grid, both ends otherwise.
        ! Older compact files already contain exactly m by n values.
        rc=nf90_inq_dimid(fileid,trim(config%timevar_name),tdim)
        if (rc/=nf90_noerr) call handle_err(rc,'finding time dimension of '//name)
        xy=shape_in(:2)
        if (nd==3.and.dims(1)==tdim) xy=shape_in(2:3)
        ox=1; oy=1
        if (component=='u'.and.all(xy==[nxu+1,nyu])) then
            ox=2
        else if (component=='v'.and.all(xy==[nxu,nyu+1])) then
            oy=2
        else if (any(xy/=[m,n])) then
            error stop 'Unexpected C-grid component dimensions'
        endif
        allocate(buf(m,n))
        if (present(level)) then
            rc=nf90_get_var(fileid,id,buf,start=[ox,oy,level,time_index],count=[m,n,1,1])
        else if (dims(3)==tdim) then
            rc=nf90_get_var(fileid,id,buf,start=[ox,oy,time_index],count=[m,n,1])
        else
            rc=nf90_get_var(fileid,id,buf,start=[time_index,ox,oy],count=[1,m,n])
        endif
        if (rc/=nf90_noerr) call handle_err(rc,'reading '//name)
        values=0
        values(:m,:n)=buf
    end subroutine

    subroutine defineDimension(file_id, dimlen, dim_id, dim_name, error_string)
        ! Define one output NetCDF dimension.
        integer, intent(in) :: file_id, dimlen
        integer, intent(out):: dim_id 
        character(len=*), intent(in) :: dim_name, error_string

        integer :: ncerr

        ncerr = nf90_def_dim(file_id, trim(adjustl(dim_name)), dimlen, dim_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, error_string)
    end subroutine

    subroutine defineVariables(file_id, varname, vartype, coords_ids, var_id, att_names, att_values )
        ! Define an output variable and attach its metadata.

        integer(kind=int_kind), intent(in) :: file_id, vartype
        character(len=*), intent(in) :: varname
        character(len=longname_len), intent(in) :: att_names(:), att_values(:)

        integer(kind=int_kind), intent(in) :: coords_ids(:)
        integer(kind=int_kind), intent(out) :: var_id

        integer(kind=int_kind) :: num_atts, num_coords, ncerr, counter

        select case (vartype)
        case (1) ! int var type
            ncerr = nf90_def_var(file_id, varname , nf90_int,&
            coords_ids, var_id)
        case (2) ! float var type
            ncerr = nf90_def_var(file_id, varname , nf90_float,&
            coords_ids, var_id)
        case (3) ! double var type
            ncerr = nf90_def_var(file_id, varname , nf90_double,&
            coords_ids, var_id)
        end select
        
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'defining variable '//varname)

        num_atts = size(att_names)
        
        do counter=1, num_atts
    
            ncerr = nf90_put_att(file_id, var_id, trim(adjustl(att_names(counter))), &
                                & trim(adjustl(att_values(counter))))
            if (ncerr /= nf90_noerr)  call handle_err(ncerr, 'defining '//varname//' '//trim(adjustl(att_names(counter))))
    
        end do
    
        
    end subroutine

    subroutine write2dVar(fileName, varName, varArr)
        ! Write a standalone two-dimensional real variable.
        character(len=*) , intent(in) :: fileName, varName
        integer :: arrshape(2), nx, ny
        real(kind=real_kind), intent(in) :: varArr(:, :)

        integer :: file_id, xdim_id, ydim_id, var_id, ncerr
    
        arrshape = shape(varArr)
        nx = arrshape(1)
        ny = arrshape(2)

        ncerr = nf90_create(fileName, nf90_clobber, file_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'nf90_open to write')
    
        !-------------------------------------------------------------------
        !  define dimensions
        !-------------------------------------------------------------------
        !print *, 'nx ny', nx, ny
        ncerr = nf90_def_dim(file_id, 'X' , nx, xdim_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'dimension X')

        ncerr = nf90_def_dim(file_id, 'Y', ny, ydim_id)
        if (ncerr /= nf90_noerr) call handle_err(ncerr, 'dimension Y')
    
        !-------------------------------------------------------------------
        !-- define variable 

        ncerr = nf90_def_var(file_id, varName , nf90_double, (/xdim_id, ydim_id/), var_id)
    
        ncerr = nf90_enddef(file_id)
        if (ncerr /= nf90_noerr) stop 'at enddef'

        !-------------------------------------------------------------------
        !-- write array to the variable

        ncerr = nf90_put_var(file_id, var_id, varArr,       &
                        start = (/1, 1/), &
                        count = (/nx, ny /))

        ncerr = nf90_close(file_id)

        if (ncerr /= nf90_noerr) stop 'at close'
    end subroutine


end module
