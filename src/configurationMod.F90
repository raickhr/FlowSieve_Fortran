! Runtime configuration type and namelist reader for FlowSieve Fortran.
module configurationMod
    use kinds
    use mpiwrapper

    implicit none

        type, public:: configuration
            ! Runtime inputs plus dimensions and metadata inferred from the first file.
            character (len=pathname_len) :: InputPath  
            character (len=16) :: grid_type       ! auto, A, or C
            character (len=16) :: domain_type     ! regional or global
            character (len=16) :: coordinate_units ! degrees or radians
            character (len=varname_len) :: longitude_name, latitude_name
            character (len=varname_len) :: longitude_u_name, latitude_u_name
            character (len=varname_len) :: longitude_v_name, latitude_v_name

            integer :: num_of_files_to_read   !Number of input flies excluding gridfile
            character (len = filename_len), allocatable :: list_filenames(:)

            integer :: num_of_scalar2D_fields_to_read !Number of 2D scalar fields to filter
            character (len = varname_len), allocatable :: list_scalar2D_fieldsNames(:)

            integer :: num_of_scalar3D_fields_to_read !Number of 3d scalar fields to filter
            character (len = varname_len), allocatable :: list_scalar3D_fieldsNames(:)

            integer :: num_of_vector2D_fields_to_read !Number of fields to filter
            character (len = varname_len), allocatable :: list_vector2DX_fieldsNames(:)
            character (len = varname_len), allocatable :: list_vector2DY_fieldsNames(:)
            character (len = varname_len), allocatable :: vector2DX_xcoord_names(:), vector2DX_ycoord_names(:), vector2DX_zcoord_names(:)
            character (len = varname_len), allocatable :: vector2DY_xcoord_names(:), vector2DY_ycoord_names(:), vector2DY_zcoord_names(:)
            
            integer :: num_of_vector3D_fields_to_read !Number of fields to filter
            character (len = varname_len), allocatable :: list_vector3DX_fieldsNames(:)
            character (len = varname_len), allocatable :: list_vector3DY_fieldsNames(:)
            character (len = varname_len), allocatable :: list_vector3DZ_fieldsNames(:)
            character (len = varname_len), allocatable :: vector3DX_xcoord_names(:), vector3DX_ycoord_names(:), vector3DX_zcoord_names(:)
            character (len = varname_len), allocatable :: vector3DY_xcoord_names(:), vector3DY_ycoord_names(:), vector3DY_zcoord_names(:)
            character (len = varname_len), allocatable :: vector3DZ_xcoord_names(:), vector3DZ_ycoord_names(:), vector3DZ_zcoord_names(:)

            character (len = varname_len) :: timevar_name
            character (len = varname_len) :: vertdim_name
            character (len=16) :: vertical_axis_type
            logical :: do_land_fill, do_helmholtz, do_filtering
            logical :: verbose
            character(len=16), allocatable :: scalar2D_fill_method(:), scalar3D_fill_method(:)
            character(len=16), allocatable :: vector2DX_fill_method(:), vector2DY_fill_method(:)
            character(len=16), allocatable :: vector3DX_fill_method(:), vector3DY_fill_method(:), vector3DZ_fill_method(:)
            real(kind=real_kind), allocatable :: scalar2D_fill_value(:), scalar3D_fill_value(:)
            real(kind=real_kind), allocatable :: vector2DX_fill_value(:), vector2DY_fill_value(:)
            real(kind=real_kind), allocatable :: vector3DX_fill_value(:), vector3DY_fill_value(:), vector3DZ_fill_value(:)
            integer :: startTimeIndex   !Start Time index for each file
            integer :: endTimeIndex   !End Time index for each file
            integer :: nx, ny, nz, nt        ! size of the array in each file
            character(len=varname_len) :: x_dim_name, y_dim_name
            logical :: longitude_is_2d, latitude_is_2d
            character(len=units_len) :: longitude_units_attr, latitude_units_attr
            character(len=longname_len) :: longitude_long_name_attr, latitude_long_name_attr

            integer :: ncoarse_levels
            integer, allocatable :: list_coarse_factor_levels(:)

            integer :: max_iterations   ! for helmholtz decomp
            real(kind=real_kind) :: abs_tol, rel_tol, div_tol
            real(kind=real_kind) :: regularization ! lambda: CG diagonal shift or LSQR penalty rows
            character(len=16) :: discretization ! native_a, native_c, interpolated_c or finite_volume
            character(len=4) :: output_grid
            character(len=16) :: solver_type ! mg (default), cg_gamg or lsqr
            real(kind=real_kind) :: pole_constraint_weight ! LSQR/MG pole and gauge row multiplier
            integer :: coarse_interpolation_order, velocity_interpolation_order ! potentials and A-grid winds

            integer :: nfilter               ! number of filterlengths
            real(kind=real_kind), allocatable :: list_filterLength(:)   ! filter diameters in km

            integer:: num_iti_laplace_smooth  ! number of iteration for laplace smoothing for extending values at land values

            character (len=pathname_len):: OutputPath 
        contains
            procedure :: destruct => deallocate_vars
            procedure :: construct => new_configuration

        end type

        type(configuration):: config ! Runtime settings shared by the application modules.

        contains

        subroutine new_configuration(self)
            ! Read all namelists and copy their values into the configuration object.
            class(configuration), intent(inout) :: self

            ! Local variables give the namelists unqualified names such as InputPath.
            character (len=pathname_len) :: InputPath  
            character (len=16) :: grid_type, domain_type, coordinate_units
            character (len=varname_len) :: longitude_name, latitude_name
            character (len=varname_len) :: longitude_u_name, latitude_u_name
            character (len=varname_len) :: longitude_v_name, latitude_v_name

            integer :: num_of_files_to_read   !Number of input flies excluding gridfile
            character (len = filename_len), allocatable , dimension(:):: list_filenames

            integer :: num_of_scalar2D_fields_to_read !Number of fields to filter
            character (len = varname_len), allocatable , dimension(:):: list_scalar2D_fieldsNames

            integer :: num_of_scalar3D_fields_to_read !Number of fields to filter
            character (len = varname_len), allocatable , dimension(:):: list_scalar3D_fieldsNames

            integer :: num_of_vector2D_fields_to_read !Number of fields to filter
            character (len = varname_len), allocatable , dimension(:):: list_vector2DX_fieldsNames
            character (len = varname_len), allocatable , dimension(:):: list_vector2DY_fieldsNames
            character (len = varname_len), allocatable , dimension(:):: vector2DX_xcoord_names, vector2DX_ycoord_names, vector2DX_zcoord_names
            character (len = varname_len), allocatable , dimension(:):: vector2DY_xcoord_names, vector2DY_ycoord_names, vector2DY_zcoord_names

            integer :: num_of_vector3D_fields_to_read !Number of fields to filter
            character (len = varname_len), allocatable , dimension(:):: list_vector3DX_fieldsNames
            character (len = varname_len), allocatable , dimension(:):: list_vector3DY_fieldsNames
            character (len = varname_len), allocatable , dimension(:):: list_vector3DZ_fieldsNames
            character (len = varname_len), allocatable , dimension(:):: vector3DX_xcoord_names, vector3DX_ycoord_names, vector3DX_zcoord_names
            character (len = varname_len), allocatable , dimension(:):: vector3DY_xcoord_names, vector3DY_ycoord_names, vector3DY_zcoord_names
            character (len = varname_len), allocatable , dimension(:):: vector3DZ_xcoord_names, vector3DZ_ycoord_names, vector3DZ_zcoord_names


            character (len = varname_len) :: timevar_name
            character (len = varname_len) :: vertdim_name
            character (len=16) :: vertical_axis_type
            logical :: do_land_fill, do_helmholtz, do_filtering
            logical :: verbose
            character(len=16), allocatable :: scalar2D_fill_method(:), scalar3D_fill_method(:)
            character(len=16), allocatable :: vector2DX_fill_method(:), vector2DY_fill_method(:)
            character(len=16), allocatable :: vector3DX_fill_method(:), vector3DY_fill_method(:), vector3DZ_fill_method(:)
            real(kind=real_kind), allocatable :: scalar2D_fill_value(:), scalar3D_fill_value(:)
            real(kind=real_kind), allocatable :: vector2DX_fill_value(:), vector2DY_fill_value(:)
            real(kind=real_kind), allocatable :: vector3DX_fill_value(:), vector3DY_fill_value(:), vector3DZ_fill_value(:)

            integer :: startTimeIndex   !Start Time index for each file
            integer :: endTimeIndex   !End Time index for each file
            integer :: nx, ny, nz, nt        ! size of the array in each file
            character(len=varname_len) :: x_dim_name, y_dim_name


            integer :: ncoarse_levels ! includes the native grid (factor 1)
            integer, allocatable :: list_coarse_factor_levels(:)

            integer :: max_iterations ! maximum iterations for Helmholtz decomposition
            real(kind=real_kind) :: abs_tol, rel_tol, div_tol ! div_tol is retained for namelist compatibility
            real(kind=real_kind) :: regularization ! zero disables the potential penalty
            character(len=16) :: discretization ! native_a, native_c, interpolated_c or finite_volume
            character(len=4) :: output_grid
            character(len=16) :: solver_type ! mg (default), cg_gamg or lsqr
            real(kind=real_kind) :: pole_constraint_weight
            integer :: coarse_interpolation_order, velocity_interpolation_order

            integer :: nfilter               ! number of filterlengths
            real(kind=real_kind), allocatable , dimension(:):: list_filterLength   ! array of the filterlength

            integer:: num_iti_laplace_smooth  ! number of iteration for laplace smoothing for extending values at land values
            
            character (len=pathname_len):: OutputPath   


            

            integer :: counter
            
            namelist /paths/ &
                    & InputPath, OutputPath

            namelist /grid/ &
                    & grid_type, domain_type, coordinate_units, &
                    & longitude_name, latitude_name, longitude_u_name, latitude_u_name, &
                    & longitude_v_name, latitude_v_name

            namelist /fieldCounts/ &
                    & num_of_files_to_read, &
                    & num_of_scalar2D_fields_to_read, &
                    & num_of_scalar3D_fields_to_read, &
                    & num_of_vector2D_fields_to_read, &
                    & num_of_vector3D_fields_to_read

            namelist /coordinates/ &
                    & timevar_name, vertdim_name, vertical_axis_type

            namelist /operations/ &
                    & do_land_fill, do_helmholtz, do_filtering, verbose

            namelist /solver/ &
                    & ncoarse_levels, max_iterations, abs_tol, rel_tol, div_tol, regularization, solver_type, discretization, &
                    & pole_constraint_weight, coarse_interpolation_order, velocity_interpolation_order, output_grid

            namelist /runtime/ &
                    & nfilter, num_iti_laplace_smooth

            namelist /fileList/ &
                    & list_filenames

            namelist /scalar2DList/ &
                    & list_scalar2D_fieldsNames

            namelist /scalar3DList/ &
                    & list_scalar3D_fieldsNames

            namelist /vector2DList/ &
                    & list_vector2DX_fieldsNames, &
                    & list_vector2DY_fieldsNames, &
                    & vector2DX_xcoord_names, vector2DX_ycoord_names, vector2DX_zcoord_names, &
                    & vector2DY_xcoord_names, vector2DY_ycoord_names, vector2DY_zcoord_names

            namelist /vector3DList/ &
                    & list_vector3DX_fieldsNames, &
                    & list_vector3DY_fieldsNames, &
                    & list_vector3DZ_fieldsNames, &
                    & vector3DX_xcoord_names, vector3DX_ycoord_names, vector3DX_zcoord_names, &
                    & vector3DY_xcoord_names, vector3DY_ycoord_names, vector3DY_zcoord_names, &
                    & vector3DZ_xcoord_names, vector3DZ_ycoord_names, vector3DZ_zcoord_names

            namelist /coarseFactorList/ &
                    & list_coarse_factor_levels
            namelist /filterLenList/ &
                    & list_filterLength
            namelist /fillList/ &
                    & scalar2D_fill_method, scalar2D_fill_value, scalar3D_fill_method, scalar3D_fill_value, &
                    & vector2DX_fill_method, vector2DX_fill_value, vector2DY_fill_method, vector2DY_fill_value, &
                    & vector3DX_fill_method, vector3DX_fill_value, vector3DY_fill_method, vector3DY_fill_value, &
                    & vector3DZ_fill_method, vector3DZ_fill_value


            ! Defaults for omitted keys. Counts, paths and basic solver limits come from stdin.
            grid_type = 'auto'
            domain_type = 'regional'
            coordinate_units = 'degrees'
            vertical_axis_type = 'auto'
            do_land_fill = .true.
            do_helmholtz = .true.
            do_filtering = .true.
            verbose = .false.
            startTimeIndex = 1
            endTimeIndex = -1
            nx = 0
            ny = 0
            nz = 0
            nt = 0
            regularization = 0.0_real_kind
            ! MG uses the configured factors for corrections within one CG solve.
            ! Single-level cases must select lsqr or cg_gamg explicitly.
            discretization = 'auto'
            output_grid = 'auto'
            solver_type = 'mg'
            pole_constraint_weight = 1.0_real_kind
            coarse_interpolation_order = 2
            velocity_interpolation_order = 2
            longitude_name = 'longitude'
            latitude_name = 'latitude'
            longitude_u_name = 'longitude_u'
            latitude_u_name = 'latitude_u'
            longitude_v_name = 'longitude_v'
            latitude_v_name = 'latitude_v'

            print *, 'reading configuration...'
            ! Read groups sequentially. Counts in this header size the list
            ! groups below; skip lists of length zero but always read fillList.
            read(*,paths)
            read(*,grid)
            read(*,fieldCounts)
            read(*,coordinates)
            read(*,operations)
            read(*,solver)
            read(*,runtime)

            call validate_grid_configuration(grid_type, domain_type, coordinate_units)
            call validate_vertical_axis(vertical_axis_type)
            if (discretization == 'auto') then
                discretization = 'interpolated_c'
                if (grid_type == 'C') discretization = 'native_c'
            endif
            select case (discretization)
            case ('native_c')
                if (grid_type /= 'C') error stop 'native_c requires grid_type C'
            case ('interpolated_c','native_a')
                if (grid_type == 'C') error stop 'A-grid discretization requires collocated velocities'
            case ('finite_volume')
                if (domain_type /= 'regional' .or. grid_type == 'C') &
                    error stop 'finite_volume requires regional A-grid velocities'
            case default
                error stop 'discretization must be auto, native_a, native_c, interpolated_c or finite_volume'
            end select
            write(*,'(A50,A)') 'discretization :', trim(discretization)
            if (output_grid == 'auto') output_grid = merge('C','A',grid_type == 'C')
            if (discretization == 'finite_volume') then
                if (.not. any(output_grid == ['A   ','C   ','both'])) error stop 'output_grid must be auto, A, C or both'
                if (.not. do_helmholtz .and. output_grid == 'C') error stop 'Reload requires an A-grid potential file'
            else if (output_grid /= merge('C','A',grid_type == 'C')) then
                error stop 'Changing the output grid requires finite_volume'
            endif
            write(*,'(A50,A)') 'output_grid :', trim(output_grid)
            if (do_helmholtz .and. trim(adjustl(solver_type)) == 'mg') then
                if (ncoarse_levels < 2) error stop 'mg needs at least two levels'
                if (regularization < 0) error stop 'mg needs nonnegative regularization'
                if (domain_type == 'global' .and. pole_constraint_weight <= 0) &
                    error stop 'global mg needs a positive pole_constraint_weight'
            endif
            if (.not. any(coarse_interpolation_order == [2, 4])) &
                error stop "coarse_interpolation_order must be 2 or 4"
            if (.not. any(velocity_interpolation_order == [2, 4, 6, 8])) &
                error stop "velocity_interpolation_order must be 2, 4, 6 or 8"

            WRITE(*,'(A50, A)') 'InputPath :', trim(adjustl(InputPath))
            WRITE(*,'(A50, A)') 'grid_type :', trim(adjustl(grid_type))
            WRITE(*,'(A50, A)') 'domain_type :', trim(adjustl(domain_type))
            WRITE(*,'(A50, A)') 'coordinate_units :', trim(adjustl(coordinate_units))
            WRITE(*,'(A50, I4)') 'num_of_files_to_read :', num_of_files_to_read
            WRITE(*,'(A50, I4)') 'num_of_scalar2D_fields_to_read :', num_of_scalar2D_fields_to_read
            WRITE(*,'(A50, I4)') 'num_of_scalar3D_fields_to_read :', num_of_scalar3D_fields_to_read
            WRITE(*,'(A50, I4)') 'num_of_vector2D_fields_to_read :', num_of_vector2D_fields_to_read
            WRITE(*,'(A50, I4)') 'num_of_vector3D_fields_to_read :', num_of_vector3D_fields_to_read
            WRITE(*,'(A50, A30)') 'timevar_name :', timevar_name
            WRITE(*,'(A50, A30)') 'vertdim_name :', vertdim_name
            WRITE(*,'(A50, A30)') 'vertical_axis_type :', vertical_axis_type
            WRITE(*,'(A50, L1)') 'do_land_fill :', do_land_fill
            WRITE(*,'(A50, L1)') 'do_helmholtz :', do_helmholtz
            WRITE(*,'(A50, L1)') 'do_filtering :', do_filtering
            WRITE(*,'(A50, I4)') 'startTimeIndex :', startTimeIndex
            WRITE(*,'(A50, I4)') 'endTimeIndex :', endTimeIndex
            WRITE(*,'(A50, I4, I4, I4, I4)') 'nx, ny, nz, nt :', nx, ny, nz, nt
            WRITE(*,'(A50, I4)') 'ncoarse_levels :', ncoarse_levels
            WRITE(*,'(A50, I0)') 'max_iterations :', max_iterations
            WRITE(*,'(A50, E9.2, E9.2, E9.2)') 'abs_tol, rel_tol, div_tol :', abs_tol, rel_tol, div_tol
            WRITE(*,'(A50, E12.4)') 'regularization :', regularization
            WRITE(*,'(A50, A)') 'solver_type :', trim(adjustl(solver_type))
            WRITE(*,'(A50, E12.4)') 'pole_constraint_weight :', pole_constraint_weight
            WRITE(*,'(A50, I0)') 'coarse_interpolation_order :', coarse_interpolation_order
            WRITE(*,'(A50, I0)') 'velocity_interpolation_order :', velocity_interpolation_order
            WRITE(*,'(A50, I4)') 'ncoarse_levels :', ncoarse_levels
            WRITE(*,'(A50, I4)') 'nfilter :', nfilter
            WRITE(*,'(A50, I4)') 'iterations laplace smooth :', num_iti_laplace_smooth
            WRITE(*,'(A50, A)') 'OutputPath :', trim(adjustl(OutputPath))

            print *, ' '
            
            self%InputPath  = trim(adjustl(InputPath))
            self%OutputPath   = trim(adjustl(OutputPath))
            self%grid_type = trim(adjustl(grid_type))
            self%domain_type = trim(adjustl(domain_type))
            self%coordinate_units = trim(adjustl(coordinate_units))
            self%longitude_name = trim(adjustl(longitude_name))
            self%latitude_name = trim(adjustl(latitude_name))
            self%longitude_u_name = trim(adjustl(longitude_u_name))
            self%latitude_u_name = trim(adjustl(latitude_u_name))
            self%longitude_v_name = trim(adjustl(longitude_v_name))
            self%latitude_v_name = trim(adjustl(latitude_v_name))
            self%timevar_name = trim(adjustl(timevar_name))
            self%vertdim_name = trim(adjustl(vertdim_name))
            self%vertical_axis_type = trim(adjustl(vertical_axis_type))
            self%do_land_fill = do_land_fill
            self%do_helmholtz = do_helmholtz
            self%do_filtering = do_filtering
            self%verbose = verbose
            self%startTimeIndex   = startTimeIndex
            self%endTimeIndex   = endTimeIndex
            self%nx = nx
            self%ny = ny
            self%nz = nz
            self%nt = nt    
            self%longitude_is_2d = .false.
            self%latitude_is_2d = .false.
            self%longitude_units_attr = 'degrees_east'
            self%latitude_units_attr = 'degrees_north'
            self%longitude_long_name_attr = trim(adjustl(longitude_name))
            self%latitude_long_name_attr = trim(adjustl(latitude_name))

            self%num_of_files_to_read   = num_of_files_to_read
            self%num_of_scalar2D_fields_to_read = num_of_scalar2D_fields_to_read
            self%num_of_scalar3D_fields_to_read = num_of_scalar3D_fields_to_read
            self%num_of_vector2D_fields_to_read = num_of_vector2D_fields_to_read
            self%num_of_vector3D_fields_to_read = num_of_vector3D_fields_to_read
            self%ncoarse_levels = ncoarse_levels
            self%max_iterations = max_iterations
            self%abs_tol = abs_tol
            self%rel_tol = rel_tol
            self%div_tol = div_tol
            self%regularization = regularization
            self%discretization = discretization
            self%output_grid = output_grid
            self%solver_type = trim(adjustl(solver_type))
            self%pole_constraint_weight = pole_constraint_weight
            self%coarse_interpolation_order = coarse_interpolation_order
            self%velocity_interpolation_order = velocity_interpolation_order
            self%nfilter = nfilter
            self%num_iti_laplace_smooth = num_iti_laplace_smooth

            if ( num_of_files_to_read > 0) then 
                allocate(list_filenames(num_of_files_to_read))
                allocate(self%list_filenames(num_of_files_to_read))
                read(*,fileList)

                print *, ' Following are the filenames that will be read'
                do counter=1, num_of_files_to_read
                    WRITE(*,'(A50)') trim(adjustl(list_filenames(counter)))
                    self%list_filenames(counter) = trim(adjustl(list_filenames(counter)))
                end do
                print *, ' '
                print *, ' '

                deallocate(list_filenames)
            endif

            if ( num_of_scalar2D_fields_to_read > 0) then 
                
                allocate(list_scalar2D_fieldsNames(num_of_scalar2D_fields_to_read))
                allocate(self%list_scalar2D_fieldsNames(num_of_scalar2D_fields_to_read))

                read(*,scalar2DList)

                print *, ' Following are the 2D scalar fieldnames that will be read'
                do counter=1, num_of_scalar2D_fields_to_read
                    WRITE(*,'(A25)') trim(adjustl(list_scalar2D_fieldsNames(counter)))
                    self%list_scalar2D_fieldsNames(counter) = trim(adjustl(list_scalar2D_fieldsNames(counter)))
                end do
                print *, ' '
                print *, ' '
                deallocate(list_scalar2D_fieldsNames)

            endif

            if ( num_of_scalar3D_fields_to_read > 0) then 
               
                allocate(list_scalar3D_fieldsNames(num_of_scalar3D_fields_to_read))
                allocate(self%list_scalar3D_fieldsNames(num_of_scalar3D_fields_to_read))

                read(*,scalar3DList)

                print *, ' Following are the 3D scalar fieldnames that will be read'
                do counter=1, num_of_scalar3D_fields_to_read
                    WRITE(*,'(A25)') trim(adjustl(list_scalar3D_fieldsNames(counter)))
                    self%list_scalar3D_fieldsNames(counter) = trim(adjustl(list_scalar3D_fieldsNames(counter)))
                end do
                print *, ' '
                print *, ' '

                deallocate(list_scalar3D_fieldsNames)
            endif


            if ( num_of_vector2D_fields_to_read > 0) then
                
                allocate(list_vector2DX_fieldsNames(num_of_vector2D_fields_to_read))
                allocate(list_vector2DY_fieldsNames(num_of_vector2D_fields_to_read))
                allocate(vector2DX_xcoord_names(num_of_vector2D_fields_to_read), &
                         vector2DX_ycoord_names(num_of_vector2D_fields_to_read), &
                         vector2DX_zcoord_names(num_of_vector2D_fields_to_read), &
                         vector2DY_xcoord_names(num_of_vector2D_fields_to_read), &
                         vector2DY_ycoord_names(num_of_vector2D_fields_to_read), &
                         vector2DY_zcoord_names(num_of_vector2D_fields_to_read))

                allocate(self%list_vector2DX_fieldsNames(num_of_vector2D_fields_to_read))
                allocate(self%list_vector2DY_fieldsNames(num_of_vector2D_fields_to_read))
                allocate(self%vector2DX_xcoord_names(num_of_vector2D_fields_to_read), &
                         self%vector2DX_ycoord_names(num_of_vector2D_fields_to_read), &
                         self%vector2DX_zcoord_names(num_of_vector2D_fields_to_read), &
                         self%vector2DY_xcoord_names(num_of_vector2D_fields_to_read), &
                         self%vector2DY_ycoord_names(num_of_vector2D_fields_to_read), &
                         self%vector2DY_zcoord_names(num_of_vector2D_fields_to_read))

                vector2DX_xcoord_names = ''; vector2DX_ycoord_names = ''; vector2DX_zcoord_names = ''
                vector2DY_xcoord_names = ''; vector2DY_ycoord_names = ''; vector2DY_zcoord_names = ''

                read(*,vector2DList)

                print *, ' Following are the 2D vector fieldnames that will be read'
                do counter=1, num_of_vector2D_fields_to_read
                    WRITE(*,'(A25, A25)') trim(adjustl(list_vector2DX_fieldsNames(counter))), &
                                        trim(adjustl(list_vector2DY_fieldsNames(counter)))
                    self%list_vector2DX_fieldsNames(counter) = trim(adjustl(list_vector2DX_fieldsNames(counter)))
                    self%list_vector2DY_fieldsNames(counter) = trim(adjustl(list_vector2DY_fieldsNames(counter)))
                    self%vector2DX_xcoord_names(counter) = trim(adjustl(vector2DX_xcoord_names(counter)))
                    self%vector2DX_ycoord_names(counter) = trim(adjustl(vector2DX_ycoord_names(counter)))
                    self%vector2DX_zcoord_names(counter) = trim(adjustl(vector2DX_zcoord_names(counter)))
                    self%vector2DY_xcoord_names(counter) = trim(adjustl(vector2DY_xcoord_names(counter)))
                    self%vector2DY_ycoord_names(counter) = trim(adjustl(vector2DY_ycoord_names(counter)))
                    self%vector2DY_zcoord_names(counter) = trim(adjustl(vector2DY_zcoord_names(counter)))
                end do
                print *, ' '
                print *, ' '

                deallocate(list_vector2DX_fieldsNames) 
                deallocate(list_vector2DY_fieldsNames) 
                deallocate(vector2DX_xcoord_names, vector2DX_ycoord_names, vector2DX_zcoord_names, &
                           vector2DY_xcoord_names, vector2DY_ycoord_names, vector2DY_zcoord_names)

            endif

            if ( num_of_vector3D_fields_to_read > 0) then
                
                allocate(list_vector3DX_fieldsNames(num_of_vector3D_fields_to_read))
                allocate(list_vector3DY_fieldsNames(num_of_vector3D_fields_to_read))
                allocate(list_vector3DZ_fieldsNames(num_of_vector3D_fields_to_read))
                allocate(vector3DX_xcoord_names(num_of_vector3D_fields_to_read), &
                         vector3DX_ycoord_names(num_of_vector3D_fields_to_read), &
                         vector3DX_zcoord_names(num_of_vector3D_fields_to_read), &
                         vector3DY_xcoord_names(num_of_vector3D_fields_to_read), &
                         vector3DY_ycoord_names(num_of_vector3D_fields_to_read), &
                         vector3DY_zcoord_names(num_of_vector3D_fields_to_read), &
                         vector3DZ_xcoord_names(num_of_vector3D_fields_to_read), &
                         vector3DZ_ycoord_names(num_of_vector3D_fields_to_read), &
                         vector3DZ_zcoord_names(num_of_vector3D_fields_to_read))

                allocate(self%list_vector3DX_fieldsNames(num_of_vector3D_fields_to_read))
                allocate(self%list_vector3DY_fieldsNames(num_of_vector3D_fields_to_read))
                allocate(self%list_vector3DZ_fieldsNames(num_of_vector3D_fields_to_read))
                allocate(self%vector3DX_xcoord_names(num_of_vector3D_fields_to_read), &
                         self%vector3DX_ycoord_names(num_of_vector3D_fields_to_read), &
                         self%vector3DX_zcoord_names(num_of_vector3D_fields_to_read), &
                         self%vector3DY_xcoord_names(num_of_vector3D_fields_to_read), &
                         self%vector3DY_ycoord_names(num_of_vector3D_fields_to_read), &
                         self%vector3DY_zcoord_names(num_of_vector3D_fields_to_read), &
                         self%vector3DZ_xcoord_names(num_of_vector3D_fields_to_read), &
                         self%vector3DZ_ycoord_names(num_of_vector3D_fields_to_read), &
                         self%vector3DZ_zcoord_names(num_of_vector3D_fields_to_read))

                vector3DX_xcoord_names = ''; vector3DX_ycoord_names = ''; vector3DX_zcoord_names = ''
                vector3DY_xcoord_names = ''; vector3DY_ycoord_names = ''; vector3DY_zcoord_names = ''
                vector3DZ_xcoord_names = ''; vector3DZ_ycoord_names = ''; vector3DZ_zcoord_names = ''

                read(*,vector3DList)

                print *, ' Following are the 3D vector fieldnames that will be read'
                do counter=1, num_of_vector3D_fields_to_read
                    WRITE(*,'(A25,A25, A25)') trim(adjustl(list_vector3DX_fieldsNames(counter))), &
                                        &     trim(adjustl(list_vector3DY_fieldsNames(counter))), &
                                        &     trim(adjustl(list_vector3DZ_fieldsNames(counter)))
                    self%list_vector3DX_fieldsNames(counter) = trim(adjustl(list_vector3DX_fieldsNames(counter)))
                    self%list_vector3DY_fieldsNames(counter) = trim(adjustl(list_vector3DY_fieldsNames(counter)))
                    self%list_vector3DZ_fieldsNames(counter) = trim(adjustl(list_vector3DZ_fieldsNames(counter)))
                    self%vector3DX_xcoord_names(counter) = trim(adjustl(vector3DX_xcoord_names(counter)))
                    self%vector3DX_ycoord_names(counter) = trim(adjustl(vector3DX_ycoord_names(counter)))
                    self%vector3DX_zcoord_names(counter) = trim(adjustl(vector3DX_zcoord_names(counter)))
                    self%vector3DY_xcoord_names(counter) = trim(adjustl(vector3DY_xcoord_names(counter)))
                    self%vector3DY_ycoord_names(counter) = trim(adjustl(vector3DY_ycoord_names(counter)))
                    self%vector3DY_zcoord_names(counter) = trim(adjustl(vector3DY_zcoord_names(counter)))
                    self%vector3DZ_xcoord_names(counter) = trim(adjustl(vector3DZ_xcoord_names(counter)))
                    self%vector3DZ_ycoord_names(counter) = trim(adjustl(vector3DZ_ycoord_names(counter)))
                    self%vector3DZ_zcoord_names(counter) = trim(adjustl(vector3DZ_zcoord_names(counter)))
                end do
                print *, ' '
                print *, ' '

                deallocate(list_vector3DX_fieldsNames)
                deallocate(list_vector3DY_fieldsNames)
                deallocate(list_vector3DZ_fieldsNames)
                deallocate(vector3DX_xcoord_names, vector3DX_ycoord_names, vector3DX_zcoord_names, &
                           vector3DY_xcoord_names, vector3DY_ycoord_names, vector3DY_zcoord_names, &
                           vector3DZ_xcoord_names, vector3DZ_ycoord_names, vector3DZ_zcoord_names)

            endif

            ! Derive the computational grid coordinate names from the first
            ! configured vector field when per-field coordinates are supplied.
            ! For a C grid, u supplies the rho latitude and v supplies the rho
            ! longitude; for an A grid, the X component supplies both.
            if (num_of_vector2D_fields_to_read > 0) then
                if (trim(adjustl(grid_type)) == 'C') then
                    if (len_trim(self%vector2DY_xcoord_names(1)) > 0) &
                        self%longitude_name = trim(adjustl(self%vector2DY_xcoord_names(1)))
                    if (len_trim(self%vector2DX_ycoord_names(1)) > 0) &
                        self%latitude_name = trim(adjustl(self%vector2DX_ycoord_names(1)))
                else
                    if (len_trim(self%vector2DX_xcoord_names(1)) > 0) &
                        self%longitude_name = trim(adjustl(self%vector2DX_xcoord_names(1)))
                    if (len_trim(self%vector2DX_ycoord_names(1)) > 0) &
                        self%latitude_name = trim(adjustl(self%vector2DX_ycoord_names(1)))
                endif
            else if (num_of_vector3D_fields_to_read > 0) then
                if (trim(adjustl(grid_type)) == 'C') then
                    if (len_trim(self%vector3DY_xcoord_names(1)) > 0) &
                        self%longitude_name = trim(adjustl(self%vector3DY_xcoord_names(1)))
                    if (len_trim(self%vector3DX_ycoord_names(1)) > 0) &
                        self%latitude_name = trim(adjustl(self%vector3DX_ycoord_names(1)))
                else
                    if (len_trim(self%vector3DX_xcoord_names(1)) > 0) &
                        self%longitude_name = trim(adjustl(self%vector3DX_xcoord_names(1)))
                    if (len_trim(self%vector3DX_ycoord_names(1)) > 0) &
                        self%latitude_name = trim(adjustl(self%vector3DX_ycoord_names(1)))
                endif
            endif

            if ( ncoarse_levels > 0) then 
                allocate(list_coarse_factor_levels(ncoarse_levels))
                allocate(self%list_coarse_factor_levels(ncoarse_levels))
                read(*,coarseFactorList)
                print *, ' Following are the coarsening levels for Helmholtz decomposition ' 
                do counter=1, ncoarse_levels
                    WRITE(*,'(I50)') list_coarse_factor_levels(counter)
                    self%list_coarse_factor_levels(counter) = list_coarse_factor_levels(counter)
                end do
                print *, ' '
                print *, ' '
                deallocate(list_coarse_factor_levels)
            endif

            if ( nfilter > 0) then 
                allocate(list_filterLength(nfilter))
                allocate(self%list_filterLength(nfilter))
                read(*, filterLenList)
                print *, ' Following are the filterlengths ' 
                do counter=1, nfilter
                    WRITE(*,'(F50.3)') list_filterLength(counter)
                    self%list_filterLength(counter) = list_filterLength(counter)
                end do
                print *, ' '
                print *, ' '
                deallocate(list_filterLength)
            endif

            call allocate_fill_settings(num_of_scalar2D_fields_to_read, num_of_scalar3D_fields_to_read, &
                num_of_vector2D_fields_to_read, num_of_vector3D_fields_to_read, &
                scalar2D_fill_method, scalar2D_fill_value, scalar3D_fill_method, scalar3D_fill_value, &
                vector2DX_fill_method, vector2DX_fill_value, vector2DY_fill_method, vector2DY_fill_value, &
                vector3DX_fill_method, vector3DX_fill_value, vector3DY_fill_method, vector3DY_fill_value, &
                vector3DZ_fill_method, vector3DZ_fill_value)
            read(*,fillList)

            call copy_fill_settings(self, scalar2D_fill_method, scalar2D_fill_value, scalar3D_fill_method, scalar3D_fill_value, &
                vector2DX_fill_method, vector2DX_fill_value, vector2DY_fill_method, vector2DY_fill_value, &
                vector3DX_fill_method, vector3DX_fill_value, vector3DY_fill_method, vector3DY_fill_value, &
                vector3DZ_fill_method, vector3DZ_fill_value)

            print *, "Configuration read and set SUCCESS"

        end subroutine new_configuration

        subroutine allocate_fill_settings(ns2, ns3, nv2, nv3, sm2, sv2, sm3, sv3, x2m, x2v, y2m, y2v, x3m, x3v, y3m, y3v, z3m, z3v)
            ! Size the fill lists from fieldCounts; default every component to harmonic filling with value zero.
            integer, intent(in) :: ns2, ns3, nv2, nv3
            character(len=16), allocatable, intent(out) :: sm2(:), sm3(:), x2m(:), y2m(:), x3m(:), y3m(:), z3m(:)
            real(kind=real_kind), allocatable, intent(out) :: sv2(:), sv3(:), x2v(:), y2v(:), x3v(:), y3v(:), z3v(:)
            allocate(sm2(max(1,ns2)), sv2(max(1,ns2)), sm3(max(1,ns3)), sv3(max(1,ns3)))
            allocate(x2m(max(1,nv2)), x2v(max(1,nv2)), y2m(max(1,nv2)), y2v(max(1,nv2)))
            allocate(x3m(max(1,nv3)), x3v(max(1,nv3)), y3m(max(1,nv3)), y3v(max(1,nv3)), z3m(max(1,nv3)), z3v(max(1,nv3)))
            sm2='harmonic'; sm3='harmonic'; x2m='harmonic'; y2m='harmonic'; x3m='harmonic'; y3m='harmonic'; z3m='harmonic'
            sv2=0.0; sv3=0.0; x2v=0.0; y2v=0.0; x3v=0.0; y3v=0.0; z3v=0.0
        end subroutine allocate_fill_settings

        subroutine copy_fill_settings(self, sm2, sv2, sm3, sv3, x2m, x2v, y2m, y2v, x3m, x3v, y3m, y3v, z3m, z3v)
            ! Keep the parsed per-component arrays after the local namelist variables go out of scope.
            class(configuration), intent(inout) :: self
            character(len=16), intent(in) :: sm2(:), sm3(:), x2m(:), y2m(:), x3m(:), y3m(:), z3m(:)
            real(kind=real_kind), intent(in) :: sv2(:), sv3(:), x2v(:), y2v(:), x3v(:), y3v(:), z3v(:)
            allocate(self%scalar2D_fill_method(size(sm2)), self%scalar2D_fill_value(size(sv2)), &
                self%scalar3D_fill_method(size(sm3)), self%scalar3D_fill_value(size(sv3)), &
                self%vector2DX_fill_method(size(x2m)), self%vector2DX_fill_value(size(x2v)), &
                self%vector2DY_fill_method(size(y2m)), self%vector2DY_fill_value(size(y2v)), &
                self%vector3DX_fill_method(size(x3m)), self%vector3DX_fill_value(size(x3v)), &
                self%vector3DY_fill_method(size(y3m)), self%vector3DY_fill_value(size(y3v)), &
                self%vector3DZ_fill_method(size(z3m)), self%vector3DZ_fill_value(size(z3v)))
            self%scalar2D_fill_method=sm2; self%scalar2D_fill_value=sv2; self%scalar3D_fill_method=sm3; self%scalar3D_fill_value=sv3
            self%vector2DX_fill_method=x2m; self%vector2DX_fill_value=x2v; self%vector2DY_fill_method=y2m; self%vector2DY_fill_value=y2v
            self%vector3DX_fill_method=x3m; self%vector3DX_fill_value=x3v; self%vector3DY_fill_method=y3m; self%vector3DY_fill_value=y3v
            self%vector3DZ_fill_method=z3m; self%vector3DZ_fill_value=z3v
        end subroutine copy_fill_settings

        subroutine validate_grid_configuration(grid_type, domain_type, coordinate_units)
            ! Check accepted spellings before selecting the grid, boundary and angle conversions.
            character(len=*), intent(in) :: grid_type, domain_type, coordinate_units
            character(len=16) :: normalized_grid, normalized_domain, normalized_units

            normalized_grid = trim(adjustl(grid_type))
            normalized_domain = trim(adjustl(domain_type))
            normalized_units = trim(adjustl(coordinate_units))

            if (normalized_grid /= 'auto' .and. normalized_grid /= 'A' .and. normalized_grid /= 'C') then
                error stop "grid_type must be 'auto', 'A', or 'C'"
            endif
            if (normalized_domain /= 'regional' .and. normalized_domain /= 'global') then
                error stop "domain_type must be 'regional' or 'global'"
            endif
            if (normalized_units /= 'degrees' .and. normalized_units /= 'radians') then
                error stop "coordinate_units must be 'degrees' or 'radians'"
            endif
        end subroutine validate_grid_configuration

        subroutine validate_vertical_axis(vertical_axis_type)
            ! Validate the axis label; the NetCDF reader determines the common level count.
            character(len=*), intent(in) :: vertical_axis_type
            character(len=16) :: normalized_axis

            normalized_axis = trim(adjustl(vertical_axis_type))
            if (normalized_axis /= 'none' .and. normalized_axis /= 'auto' .and. normalized_axis /= 'pressure' .and. &
                normalized_axis /= 'depth' .and. normalized_axis /= 'sigma' .and. &
                normalized_axis /= 'density') then
                error stop "vertical_axis_type must be none, auto, pressure, depth, sigma, or density"
            endif
        end subroutine validate_vertical_axis

        subroutine deallocate_vars(self)
            ! Release allocatable configuration lists during program shutdown.
            class(configuration), intent(inout) :: self
            if (allocated(self%list_filenames)) deallocate(self%list_filenames)
            if (allocated(self%list_scalar2D_fieldsNames)) deallocate(self%list_scalar2D_fieldsNames) 
            if (allocated(self%list_scalar3D_fieldsNames)) deallocate(self%list_scalar3D_fieldsNames)
            if (allocated(self%list_vector2DX_fieldsNames)) deallocate(self%list_vector2DX_fieldsNames)
            if (allocated(self%list_vector2DY_fieldsNames)) deallocate(self%list_vector2DY_fieldsNames)
            if (allocated(self%vector2DX_xcoord_names)) deallocate(self%vector2DX_xcoord_names, self%vector2DX_ycoord_names, self%vector2DX_zcoord_names)
            if (allocated(self%vector2DY_xcoord_names)) deallocate(self%vector2DY_xcoord_names, self%vector2DY_ycoord_names, self%vector2DY_zcoord_names)
            if (allocated(self%list_vector3DX_fieldsNames)) deallocate(self%list_vector3DX_fieldsNames)
            if (allocated(self%list_vector3DY_fieldsNames)) deallocate(self%list_vector3DY_fieldsNames)
            if (allocated(self%list_vector3DZ_fieldsNames)) deallocate(self%list_vector3DZ_fieldsNames)
            if (allocated(self%vector3DX_xcoord_names)) deallocate(self%vector3DX_xcoord_names, self%vector3DX_ycoord_names, self%vector3DX_zcoord_names)
            if (allocated(self%vector3DY_xcoord_names)) deallocate(self%vector3DY_xcoord_names, self%vector3DY_ycoord_names, self%vector3DY_zcoord_names)
            if (allocated(self%vector3DZ_xcoord_names)) deallocate(self%vector3DZ_xcoord_names, self%vector3DZ_ycoord_names, self%vector3DZ_zcoord_names)
            if (allocated(self%list_filterLength)) deallocate(self%list_filterLength)
            if (allocated(self%scalar2D_fill_method)) deallocate(self%scalar2D_fill_method, self%scalar2D_fill_value)
            if (allocated(self%scalar3D_fill_method)) deallocate(self%scalar3D_fill_method, self%scalar3D_fill_value)
            if (allocated(self%vector2DX_fill_method)) deallocate(self%vector2DX_fill_method, self%vector2DX_fill_value)
            if (allocated(self%vector2DY_fill_method)) deallocate(self%vector2DY_fill_method, self%vector2DY_fill_value)
            if (allocated(self%vector3DX_fill_method)) deallocate(self%vector3DX_fill_method, self%vector3DX_fill_value)
            if (allocated(self%vector3DY_fill_method)) deallocate(self%vector3DY_fill_method, self%vector3DY_fill_value)
            if (allocated(self%vector3DZ_fill_method)) deallocate(self%vector3DZ_fill_method, self%vector3DZ_fill_value)

        end subroutine

        subroutine init_config()
            ! Construct the global configuration object on the master rank.
            ! Run the constructor for configuration object which also reads the configuration file
            if (taskid .EQ. MASTER) call config%construct()   
        end subroutine

        subroutine broadcast_config()
            ! Broadcast the namelist configuration read by the master rank.
            ! Every MPI rank must make the same control-flow decisions.
            integer :: n, ierr

            call MPI_BCAST(config%InputPath, pathname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%grid_type, 16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%domain_type, 16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%coordinate_units, 16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%longitude_name, varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%latitude_name, varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%longitude_u_name, varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%latitude_u_name, varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%longitude_v_name, varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%latitude_v_name, varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%timevar_name, varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vertdim_name, varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vertical_axis_type, 16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%OutputPath, pathname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)

            call MPI_BCAST(config%num_of_files_to_read, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%num_of_scalar2D_fields_to_read, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%num_of_scalar3D_fields_to_read, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%num_of_vector2D_fields_to_read, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%num_of_vector3D_fields_to_read, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%startTimeIndex, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%endTimeIndex, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%nx, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%ny, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%nz, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%nt, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%ncoarse_levels, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%max_iterations, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%nfilter, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%num_iti_laplace_smooth, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%abs_tol, 1, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%rel_tol, 1, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%div_tol, 1, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%regularization, 1, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%discretization, 16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%output_grid, 4, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%solver_type, 16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%pole_constraint_weight, 1, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%coarse_interpolation_order, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%velocity_interpolation_order, 1, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)

            call MPI_BCAST(config%do_land_fill, 1, MPI_LOGICAL, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%do_helmholtz, 1, MPI_LOGICAL, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%do_filtering, 1, MPI_LOGICAL, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%verbose, 1, MPI_LOGICAL, MASTER, MPI_COMM_WORLD, ierr)

            if (taskid /= MASTER) then
                if (config%num_of_files_to_read > 0) allocate(config%list_filenames(config%num_of_files_to_read))
                if (config%num_of_scalar2D_fields_to_read > 0) allocate(config%list_scalar2D_fieldsNames(config%num_of_scalar2D_fields_to_read))
                if (config%num_of_scalar3D_fields_to_read > 0) allocate(config%list_scalar3D_fieldsNames(config%num_of_scalar3D_fields_to_read))
                if (config%num_of_vector2D_fields_to_read > 0) then
                    allocate(config%list_vector2DX_fieldsNames(config%num_of_vector2D_fields_to_read))
                    allocate(config%list_vector2DY_fieldsNames(config%num_of_vector2D_fields_to_read))
                    allocate(config%vector2DX_xcoord_names(config%num_of_vector2D_fields_to_read), &
                             config%vector2DX_ycoord_names(config%num_of_vector2D_fields_to_read), &
                             config%vector2DX_zcoord_names(config%num_of_vector2D_fields_to_read), &
                             config%vector2DY_xcoord_names(config%num_of_vector2D_fields_to_read), &
                             config%vector2DY_ycoord_names(config%num_of_vector2D_fields_to_read), &
                             config%vector2DY_zcoord_names(config%num_of_vector2D_fields_to_read))
                endif
                if (config%num_of_vector3D_fields_to_read > 0) then
                    allocate(config%list_vector3DX_fieldsNames(config%num_of_vector3D_fields_to_read))
                    allocate(config%list_vector3DY_fieldsNames(config%num_of_vector3D_fields_to_read))
                    allocate(config%list_vector3DZ_fieldsNames(config%num_of_vector3D_fields_to_read))
                    allocate(config%vector3DX_xcoord_names(config%num_of_vector3D_fields_to_read), &
                             config%vector3DX_ycoord_names(config%num_of_vector3D_fields_to_read), &
                             config%vector3DX_zcoord_names(config%num_of_vector3D_fields_to_read), &
                             config%vector3DY_xcoord_names(config%num_of_vector3D_fields_to_read), &
                             config%vector3DY_ycoord_names(config%num_of_vector3D_fields_to_read), &
                             config%vector3DY_zcoord_names(config%num_of_vector3D_fields_to_read), &
                             config%vector3DZ_xcoord_names(config%num_of_vector3D_fields_to_read), &
                             config%vector3DZ_ycoord_names(config%num_of_vector3D_fields_to_read), &
                             config%vector3DZ_zcoord_names(config%num_of_vector3D_fields_to_read))
                endif
                if (config%ncoarse_levels > 0) allocate(config%list_coarse_factor_levels(config%ncoarse_levels))
                if (config%nfilter > 0) allocate(config%list_filterLength(config%nfilter))
                allocate(config%scalar2D_fill_method(max(1,config%num_of_scalar2D_fields_to_read)), &
                         config%scalar2D_fill_value(max(1,config%num_of_scalar2D_fields_to_read)))
                allocate(config%scalar3D_fill_method(max(1,config%num_of_scalar3D_fields_to_read)), &
                         config%scalar3D_fill_value(max(1,config%num_of_scalar3D_fields_to_read)))
                allocate(config%vector2DX_fill_method(max(1,config%num_of_vector2D_fields_to_read)), &
                         config%vector2DX_fill_value(max(1,config%num_of_vector2D_fields_to_read)))
                allocate(config%vector2DY_fill_method(max(1,config%num_of_vector2D_fields_to_read)), &
                         config%vector2DY_fill_value(max(1,config%num_of_vector2D_fields_to_read)))
                allocate(config%vector3DX_fill_method(max(1,config%num_of_vector3D_fields_to_read)), &
                         config%vector3DX_fill_value(max(1,config%num_of_vector3D_fields_to_read)))
                allocate(config%vector3DY_fill_method(max(1,config%num_of_vector3D_fields_to_read)), &
                         config%vector3DY_fill_value(max(1,config%num_of_vector3D_fields_to_read)))
                allocate(config%vector3DZ_fill_method(max(1,config%num_of_vector3D_fields_to_read)), &
                         config%vector3DZ_fill_value(max(1,config%num_of_vector3D_fields_to_read)))
            endif

            if (config%num_of_files_to_read > 0) call MPI_BCAST(config%list_filenames, config%num_of_files_to_read*filename_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            if (config%num_of_scalar2D_fields_to_read > 0) call MPI_BCAST(config%list_scalar2D_fieldsNames, config%num_of_scalar2D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            if (config%num_of_scalar3D_fields_to_read > 0) call MPI_BCAST(config%list_scalar3D_fieldsNames, config%num_of_scalar3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            if (config%num_of_vector2D_fields_to_read > 0) then
                call MPI_BCAST(config%list_vector2DX_fieldsNames, config%num_of_vector2D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%list_vector2DY_fieldsNames, config%num_of_vector2D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector2DX_xcoord_names, config%num_of_vector2D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector2DX_ycoord_names, config%num_of_vector2D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector2DX_zcoord_names, config%num_of_vector2D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector2DY_xcoord_names, config%num_of_vector2D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector2DY_ycoord_names, config%num_of_vector2D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector2DY_zcoord_names, config%num_of_vector2D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            endif
            if (config%num_of_vector3D_fields_to_read > 0) then
                call MPI_BCAST(config%list_vector3DX_fieldsNames, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%list_vector3DY_fieldsNames, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%list_vector3DZ_fieldsNames, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector3DX_xcoord_names, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector3DX_ycoord_names, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector3DX_zcoord_names, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector3DY_xcoord_names, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector3DY_ycoord_names, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector3DY_zcoord_names, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector3DZ_xcoord_names, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector3DZ_ycoord_names, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
                call MPI_BCAST(config%vector3DZ_zcoord_names, config%num_of_vector3D_fields_to_read*varname_len, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            endif
            if (config%ncoarse_levels > 0) call MPI_BCAST(config%list_coarse_factor_levels, config%ncoarse_levels, MPI_INTEGER, MASTER, MPI_COMM_WORLD, ierr)
            if (config%nfilter > 0) call MPI_BCAST(config%list_filterLength, config%nfilter, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)

            n = max(1, config%num_of_scalar2D_fields_to_read)
            call MPI_BCAST(config%scalar2D_fill_method, n*16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%scalar2D_fill_value, n, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            n = max(1, config%num_of_scalar3D_fields_to_read)
            call MPI_BCAST(config%scalar3D_fill_method, n*16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%scalar3D_fill_value, n, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            n = max(1, config%num_of_vector2D_fields_to_read)
            call MPI_BCAST(config%vector2DX_fill_method, n*16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vector2DX_fill_value, n, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vector2DY_fill_method, n*16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vector2DY_fill_value, n, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            n = max(1, config%num_of_vector3D_fields_to_read)
            call MPI_BCAST(config%vector3DX_fill_method, n*16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vector3DX_fill_value, n, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vector3DY_fill_method, n*16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vector3DY_fill_value, n, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vector3DZ_fill_method, n*16, MPI_CHARACTER, MASTER, MPI_COMM_WORLD, ierr)
            call MPI_BCAST(config%vector3DZ_fill_value, n, MPI_DOUBLE_PRECISION, MASTER, MPI_COMM_WORLD, ierr)
        end subroutine broadcast_config

end module
