! Rank zero reads the namelist and NetCDF files; all ranks participate in
! PETSc solves and, when enabled, filtering. One pass handles one time record.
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
    real(kind=dbl_kind) :: t_total, t_phase

    call startMPI()
    t_total = MPI_Wtime()

    ! Read namelists and distribute the runtime configuration.
    t_phase = MPI_Wtime()
    call init_config()
    call broadcast_config()
    if (config%verbose .and. taskid == MASTER) write(*,'(A,F10.3,A)') 'PROFILE config: ', MPI_Wtime()-t_phase, ' s'

    if (config%verbose .and. taskid == MASTER) print *, 'TRACE: configuration loaded'

    ! Infer all dimensions and time bounds from the first configured input file.
    t_phase = MPI_Wtime()
    call infer_input_dimensions()
    if (config%verbose .and. taskid == MASTER) write(*,'(A,F10.3,A)') 'PROFILE infer dimensions: ', MPI_Wtime()-t_phase, ' s'

    if (config%verbose .and. taskid == MASTER) print *, 'TRACE: input dimensions inferred'

    ! Prepare vertical indices and time metadata used by NetCDF I/O.
    t_phase = MPI_Wtime()
    call init_inputDataInfo()

    ! Allocate and load the grid geometry, then broadcast it to all ranks.
    call allocate_gridVars()

    if (taskid == MASTER) call get_grid_nc(config%InputPath, config%list_filenames(1))
    
    call broadCastGridVars()
    if (config%verbose .and. taskid == MASTER) write(*,'(A,F10.3,A)') 'PROFILE grid setup/broadcast: ', MPI_Wtime()-t_phase, ' s'

    if (config%verbose .and. taskid == MASTER) print *, 'TRACE: grid metrics broadcast'

    if (taskid == 0) print *, 'GridVars bcasted'

    ! Allocate storage for unfiltered fields and optional Helmholtz fields.
    t_phase = MPI_Wtime()
    call init_unfilt_fields()
    if (config%verbose .and. taskid == MASTER) write(*,'(A,F10.3,A)') 'PROFILE field allocation: ', MPI_Wtime()-t_phase, ' s'

    if (config%verbose .and. taskid == MASTER) print *, 'TRACE: field storage allocated'

    if (taskid == 0) print *, 'unfilt vars initialized'

    ! Reuse the grid hierarchy and PETSc operators across files, times and depths.
    if (config%do_helmholtz) then
        t_phase = MPI_Wtime()
        call init_helmholtz()
        if (config%verbose .and. taskid == MASTER) write(*,'(A,F10.3,A)') 'PROFILE Helmholtz initialization: ', MPI_Wtime()-t_phase, ' s'
        if (taskid == 0) print *, 'helmholtz initialized'
    endif

    ! Filter ownership is by latitude band, independent of PETSc row ownership.
    if (config%do_filtering) then
        call init_filtering()
        if (taskid == 0) print *, 'filtering vars initialized'
        call dividework()
        if (taskid == 0) print *, 'work division initialized'
        call allocate_filtered_fields(nxu, nyu, nzu, num_filterlengths)
        if (taskid == 0) print *, 'filtered vars allocated'
    endif

    do file_index = 1, num_files

        if (taskid .EQ. MASTER) then
            print *,"AT FILE NUMBER ",file_index,' OF ', num_files
        endif

        do time_index = start_timeindex, end_timeindex
            ! Broadcast each input slice before the optional component-wise fill.
            t_phase = MPI_Wtime()
            if (taskid .EQ. MASTER) then
                print *, "AT TIME INDEX ",time_index-start_timeindex+1,' OF ', end_timeindex - start_timeindex +1
                
                call read_fields(trim(adjustl(config%InputPath))//'/'//trim(adjustl(config%list_filenames(file_index))), &
                                    time_index)
                
                call setAtributesOfHelmHoltzFields()

            endif

            call MPI_Barrier(MPI_COMM_WORLD, i_err)

            call broadCastReadFields()

            if (config%verbose .and. taskid == MASTER) write(*,'(A,F10.3,A)') 'PROFILE input read/broadcast: ', MPI_Wtime()-t_phase, ' s'

            if (taskid .EQ. MASTER) print *, ' Read fields bcasted'

            ! Apply the configured fill before coarsening or face interpolation.
            ! The original wet mask is retained for regional output.
            if (config%do_land_fill) call laplaceSmoothLand()

            ! Either compute and save the potentials, or reload a previous
            ! decomposition from OutputPath for the matching file and time.
            if (config%do_helmholtz) then
                t_phase = MPI_Wtime()
                call helmholtzDecompAllVecFields()
                call MPI_Barrier(MPI_COMM_WORLD, i_err)

                if (config%verbose .and. taskid == MASTER) write(*,'(A,F10.3,A)') 'PROFILE Helmholtz decomposition: ', MPI_Wtime()-t_phase, ' s'

                if (taskid == 0 ) print *, 'completed Helmholtz decomposition'

                if (taskid == 0 ) then
                    t_phase = MPI_Wtime()
                    call helmholtz_filename()
                    if (config%output_grid == 'C') then
                        call write_fv_cgrid(trim(config%OutputPath)//'/'//trim(writefilename))
                    else if (config%grid_type == 'C') then
                        call convert_c_to_a_fields()
                        call writeUnfiltHelmHoltzDeompFields(trim(config%OutputPath)//'/'//writefilename, &
                            trim(config%x_dim_name), trim(config%y_dim_name), &
                            trim(config%vertdim_name), trim(config%timevar_name))
                    else
                        ! Write in input order, then restore ascending latitude for filtering.
                        if (latitude_reversed) call reverse_helmholtz_output_latitude()
                        call writeUnfiltHelmHoltzDeompFields(trim(config%OutputPath)//'/'//writefilename, &
                            trim(config%x_dim_name), trim(config%y_dim_name), &
                            trim(config%vertdim_name), trim(config%timevar_name))
                        if (latitude_reversed) call reverse_helmholtz_output_latitude()
                    endif
                    if (config%verbose) write(*,'(A,F10.3,A)') 'PROFILE Helmholtz output: ', MPI_Wtime()-t_phase, ' s'
                end if
            else
                if (taskid == 0 ) then
                    call helmholtz_filename()
                    call readHelmHoltzDeompFields(trim(adjustl(config%OutputPath))//'/'//writefilename, time_index)
                endif
            end if

            ! Filter scalars and potentials, then reconstruct velocities after
            ! the complete filtered fields have been gathered on rank zero.
            if (config%do_filtering) then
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
                &                 trim(adjustl(config%x_dim_name)), trim(adjustl(config%y_dim_name)), &
                &                 trim(adjustl(config%vertdim_name)), &
                &                 'Lengthscale', trim(adjustl(config%timevar_name)))
            end if
            endif

        end do !close time loop
    end do ! close

    if (config%verbose .and. taskid == MASTER) write(*,'(A,F10.3,A)') 'PROFILE total runtime: ', MPI_Wtime()-t_total, ' s'

    if (config%do_helmholtz) call delMultiGrid()
    
    call deallocate_gridVars()
    call deallocate_filtervars()
    call deallocate_inputData_info()
    call delloacate_fields()
    call config%destruct()

    call MPI_Barrier(MPI_COMM_WORLD, i_err)
    if (taskid .EQ. MASTER) print *, 'Ending program'
    call stopMPI()

contains
    subroutine helmholtz_filename()
        if (config%grid_type=='A'.and.config%output_grid=='C') then
            write(writefilename,'(A,I0.3,A)') "_phi_psi_c_time",time_index,".nc"
        else
            write(writefilename,'(A,I0.3,A)') "_phi_psi_time",time_index,".nc"
        endif
        call makeFileName(config%list_filenames(file_index),writefilename)
    end subroutine
end program
