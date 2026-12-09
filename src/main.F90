program main
#include "config.h"
    use configurationMod
    use gridModule
    use mpiwrapper
    use fields
    use filterparallel
    use input_data_info
    use read_write
    use multiGridHelmHoltz
    use preprocess


    implicit none
    
    integer :: file_index, time_index, z_index
    character (len=filename_len) :: writefilename

    call startMPI()

    ! Read namelists and distribute the runtime configuration.
    call init_config()

    ! Prepare vertical indices and time metadata used by NetCDF I/O.
    call init_inputDataInfo()

    ! Allocate and load the grid geometry, then broadcast it to all ranks.
    call allocate_gridVars()

    if (taskid == MASTER) call get_grid_nc(config%InputPath, config%gridFile)
    
    call broadCastGridVars()

    if (taskid == 0) print *, 'GridVars bcasted'

    ! Allocate storage for unfiltered fields and optional Helmholtz fields.
    call init_unfilt_fields()

    if (taskid == 0) print *, 'unfilt vars initialized'

#ifdef HELMHOLTZ
    call init_helmholtz()
    if (taskid == 0) print *, 'helmholtz initialized'
#endif

    ! Set up filter lengths and MPI column ownership.
    call init_filtering()

    if (taskid == 0) print *, 'filtering vars initialized'

    call dividework()

    if (taskid == 0) print *, 'work division initialized'

    ! Allocate output arrays for every configured filter length.
    call allocate_filtered_fields(nxu, nyu, nzu, num_filterlengths)

    if (taskid == 0) print *, 'filtered vars allocated'

    do file_index = 1, num_files

        if (taskid .EQ. MASTER) then
            print *,"AT FILE NUMBER ",file_index,' OF ', num_files
        endif

        do time_index = start_timeindex, end_timeindex
            ! Read one time slice, preprocess it, filter it, and write output.
            if (taskid .EQ. MASTER) then
                print *, "AT TIME INDEX ",time_index-start_timeindex+1,' OF ', end_timeindex - start_timeindex +1
                
                call read_fields(trim(adjustl(config%InputPath))//'/'//trim(adjustl(config%list_filenames(file_index))), &
                                    time_index)
                
                call setAtributesOfHelmHoltzFields()

            endif

            call MPI_Barrier(MPI_COMM_WORLD, i_err)

            call broadCastReadFields()

            if (taskid .EQ. MASTER) print *, ' Read fields bcasted'

#ifdef GAUSSLANDSMOOTH
            call laplaceSmoothLand()
#endif

#ifdef HELMHOLTZ
            call helmholtzDecompAllVecFields()
            call MPI_Barrier(MPI_COMM_WORLD, i_err)

            if (taskid == 0 ) print *, 'completed Helmholtz decomposition'

            if (taskid == 0 ) then
                WRITE(writefilename, "(A13,I0.3,A3)") "_phi_psi_time", time_index, ".nc"
                call makeFileName(config%list_filenames(file_index), writefilename)
                call writeUnfiltHelmHoltzDeompFields( trim(adjustl(config%OutputPath))//'/'//writefilename, &
                &   'xi_rho', 'eta_rho', trim(adjustl(config%vertdim_name)), trim(adjustl(config%timevar_name)))
            end if
#else
            if (taskid == 0 ) then
                WRITE(writefilename, "(A13,I0.3,A3)") "_phi_psi_time", time_index, ".nc"
                call makeFileName(config%list_filenames(file_index), writefilename)
                call readHelmHoltzDeompFields(trim(adjustl(config%OutputPath))//'/'//writefilename, time_index)
            end if
            
#endif

            call broadCastPsiPhiFields()

            if (taskid .EQ. MASTER) then 
                print *, 'phi psi broadcasted'
                print *, 'STARTING FILTERING'
            end if
            
            call filter_allvars()
            call MPI_Barrier(MPI_COMM_WORLD, i_err)
            
            
            if (taskid .EQ. MASTER) then 
                print *, ''
                print *, "TIME INDEX ",time_index-start_timeindex+1,' OF ', end_timeindex - start_timeindex +1, ' COMPLETED'
                print *, "AT FILE NUMBER ",file_index,' OF ', num_files
                print *, ''
            end if

            !call collectFilteredFields(arr_numcols_inallprocs, arr_startcolindex_inallprocs, num_filterlengths)
            call collectCoarseGrainedFields(arr_numcols_inallprocs, arr_startcolindex_inallprocs, num_filterlengths)

            if (taskid .EQ. MASTER) then 
                print *, ''
                print *, 'all filtered variables collected !'
                print *, ''
                print *, 'Now calculating the vectors from the Helmholtz Potentials !'
                call getVectorsFromFilteredHelmHoltzPotentials(num_filterlengths)

            end if
            
            if (taskid .EQ. MASTER) then
                WRITE(writefilename, "(A10,I0.3,A3)") "_filt_time", time_index, ".nc"
                call makeFileName(config%list_filenames(file_index), writefilename)

                ! call writeDirectFilteredFields( trim(adjustl(config%OutputPath))//'/'//writefilename, &
                ! &                 'xi_rho', 'eta_rho', trim(adjustl(config%vertdim_name)), &
                ! &                 'Lengthscale', trim(adjustl(config%timevar_name)))

                call writeCoarseGrainedFields( trim(adjustl(config%OutputPath))//'/'//writefilename, &
                &                 'xi_rho', 'eta_rho', trim(adjustl(config%vertdim_name)), trim(adjustl(config%wvertdim_name)), &
                &                 'Lengthscale', trim(adjustl(config%timevar_name)))
            end if

        end do !close time loop
    end do ! close

#ifdef HELMHOLTZ
    call delMultiGrid()
#endif
    
    call deallocate_gridVars()
    call deallocate_filtervars()
    call deallocate_inputData_info()
    call delloacate_fields()
    call config%destruct()

    call MPI_Barrier(MPI_COMM_WORLD, i_err)
    if (taskid .EQ. MASTER) print *, 'Ending program'
    call stopMPI()

end program
