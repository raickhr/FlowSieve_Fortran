! Grid dimensions, geometry, and MPI distribution of grid metadata.
module gridModule
    use kinds
    use constants
    use mpiwrapper
    use configurationMod

    implicit none

    ! 2D grid info

    real (kind=real_kind), allocatable, dimension(:,:) :: &
       &   grid_dx, grid_dy,             &  ! horizontal spacing in meters
       &   grid_lat, grid_lon,            &  ! cell-center latitude/longitude (radians)
       &   grid_cell_area,                &  ! cell area in square meters
       &   grid_coriolis,                 &  ! Coriolis parameter
       &   grid_mask,                     &  ! wet/dry mask
       &   grid_depth                         ! layer depth/thickness
       
    integer (kind = int_kind) :: nxu, nyu, nzu
    ! Keep the physical coastline for filling and output, independent of
    ! the computational domain used for interpolation and decomposition.
    logical, allocatable :: grid_active(:,:)
    logical :: latitude_reversed = .false.
       
       
    contains
        subroutine set_size(nx, ny, nz)
            ! Set global grid dimensions used by all array allocations.
            integer(kind=int_kind), intent(in) :: nx, ny, nz
            nxu = nx
            nyu = ny
            nzu = nz
        end subroutine

        subroutine allocate_gridVars()
            ! Allocate arrays that store grid geometry and metrics.
            integer(kind=int_kind) :: ierr

            if (taskid == MASTER) call set_size(config%nx, config%ny, config%nz)
            
            call MPI_BCAST(nxu, 1, MPI_INTEGER , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(nyu, 1, MPI_INTEGER , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(nzu, 1, MPI_INTEGER , MASTER, MPI_COMM_WORLD, i_err)
    
            allocate(grid_dx(nxu, nyu), grid_dy(nxu, nyu), &
                &   grid_lat(nxu, nyu), grid_lon(nxu, nyu), &
                &   grid_cell_area(nxu, nyu), grid_coriolis(nxu, nyu), &
                &   grid_mask(nxu, nyu), grid_active(nxu, nyu), grid_depth(nxu, nyu), stat=ierr)

            if ( ierr /= 0 ) then
                print *,'ERROR : could not allocate xy grid at rank', taskid
                stop 999
            endif
            
        end subroutine

        subroutine broadCastGridVars()
            ! Broadcast dimensions and grid geometry from the master rank.
            ! Each MPI_BCAST is already collective; explicit barriers before
            ! and after the sequence only add synchronization latency.
            call MPI_BCAST(grid_dx, nxu*nyu, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(grid_dy, nxu*nyu, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(grid_lat, nxu*nyu, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(grid_lon, nxu*nyu, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(grid_mask, nxu*nyu, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            grid_active = config%do_land_fill .or. grid_mask > 0
            call MPI_BCAST(grid_cell_area, nxu*nyu, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(grid_depth, nxu*nyu, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(grid_coriolis, nxu*nyu, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(latitude_reversed, 1, MPI_LOGICAL, MASTER, MPI_COMM_WORLD, i_err)
        end subroutine

        subroutine deallocate_gridVars()
            ! Release all grid arrays after processing is complete.
            deallocate(grid_dx, grid_dy, grid_lat, grid_lon, grid_cell_area, &
                    &   grid_coriolis, grid_mask, grid_active, grid_depth)
        end subroutine

end module


