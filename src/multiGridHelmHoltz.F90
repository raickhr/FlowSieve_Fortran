! Multilevel coarsening, Helmholtz solves, and filtered vector reconstruction.
module multiGridHelmHoltz
    use kinds   
    use configurationMod
    use coarsening
    use interpolation
    use mpiwrapper
    use operators
    use helmHoltzDecomp
    use fields
    use gridModule
    use read_write
    implicit none

    type :: grid
        real(kind=real_kind), allocatable, dimension(:,:) :: centerDx, centerDy, & ! dx and dy array
                                                             cellArea, &  ! cell area
                                                             lat, lon, & ! coordinates
                                                             uvel, vvel, &  ! vectors for Helmholtz decomp
                                                             psi, phi ! toroidal and poloidal scalars
        integer :: nx, ny, coarseLevel
        logical :: pole_aligned = .false.
        logical, allocatable :: active(:,:)
    contains
            procedure :: setGrid => set_grid     ! method to set grid value at grid level
            procedure :: delGrid => del_grid
            procedure :: setUvelVvelFromOrig => set_uvel_vvelFromOrig
            procedure :: setUvelVvelByVal => set_uvel_vvel_byVal
            procedure :: resetUvelVvel => reset_uvel_vvel
    end type

    integer :: ncoarse_factors, maximum_iterations
    real(kind=real_kind) :: absolute_tolerance, relative_tolerance, divergence_tolerance
    integer, allocatable :: factorList(:)

    class(grid), allocatable :: multiGrid(:)
    
    contains

        subroutine init_helmholtz()
            ! Allocate and initialize the configured multigrid hierarchy.
            if (config%verbose .and. taskid == MASTER) print *, 'TRACE: PETSc initialization start'
            call initPETSC()
            if (config%verbose .and. taskid == MASTER) print *, 'TRACE: PETSc initialization complete'

            if (taskid == MASTER) then
                call set_ncoarse_factors(config%ncoarse_levels)
                call set_tolerances(config%abs_tol, config%rel_tol, config%div_tol)
                call set_maximum_iterations(config%max_iterations)
            endif

            call MPI_Barrier(MPI_COMM_WORLD, i_err)

            call MPI_BCAST(ncoarse_factors, 1, MPI_INTEGER , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(absolute_tolerance, 1, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(relative_tolerance, 1, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(divergence_tolerance, 1, MPI_DOUBLE_PRECISION , MASTER, MPI_COMM_WORLD, i_err)
            call MPI_BCAST(maximum_iterations, 1, MPI_INTEGER , MASTER, MPI_COMM_WORLD, i_err)
    
            call MPI_Barrier(MPI_COMM_WORLD, i_err)

            call MPI_BCAST(ncoarse_factors, 1, MPI_INTEGER , MASTER, MPI_COMM_WORLD, i_err)

            allocate(factorList(ncoarse_factors))
            
            if (taskid == MASTER) call set_coarse_factorlist(config%list_coarse_factor_levels)

            call MPI_Barrier(MPI_COMM_WORLD, i_err)

            call MPI_BCAST(factorList, ncoarse_factors, MPI_INTEGER , MASTER, MPI_COMM_WORLD, i_err)

            call MPI_Barrier(MPI_COMM_WORLD, i_err)

            ! PCMG owns the correction grids. Only the native velocity
            ! system needs an RHS, matrix and solution in this driver.
            if (config%solver_type == 'mg') then
                ncoarse_factors = 1
                factorList = [1]
            endif
            allocate(multiGrid(ncoarse_factors))
            allocate(multiGridMats(ncoarse_factors))

            if (config%verbose .and. taskid == MASTER) print *, 'TRACE: multigrid storage allocated'

            call setMultiGrid()
            if (config%verbose .and. taskid == MASTER) print *, 'TRACE: multigrid hierarchy complete'

        end subroutine

        subroutine set_ncoarse_factors(n)
            ! Count configured grids, including the native grid, before selecting the solver path.
            integer(kind=int_kind), intent(in) :: n
            ncoarse_factors = n
        end subroutine

        subroutine set_coarse_factorlist(list_coarse_factor_levels)
            ! Store the factors in solve order; each factor is relative to the original grid.
            integer, intent(in) :: list_coarse_factor_levels(:)
            factorList = list_coarse_factor_levels
        end subroutine

        subroutine set_maximum_iterations(n)
            ! Set the PETSc iteration limit applied separately at each level.
            integer(kind=int_kind), intent(in) :: n
            maximum_iterations = n
        end subroutine

        subroutine set_tolerances(abs_tol, rel_tol, div_tol)
            ! Store the namelist tolerances for broadcast before creating the solvers.
            real(kind=real_kind), intent(in) :: abs_tol, rel_tol, div_tol
            absolute_tolerance = abs_tol
            relative_tolerance = rel_tol
            divergence_tolerance = div_tol
        end subroutine

        subroutine set_grid(self, coarseLevel, org_lat, org_lon, org_centerDx, org_centerDy, org_cellArea)
            ! Build one coarse grid level from the original grid metrics.
            class(grid), intent(inout) :: self
            integer, intent(in) :: coarseLevel
            real(kind=real_kind), intent(in) :: org_lat(:,:), org_lon(:,:), org_centerDx(:,:), org_centerDy(:,:), org_cellArea(:,:)
            
            integer :: nx, ny, shapeArr(2)
            real(real_kind), allocatable :: dry_fraction(:,:)
            integer :: j

            shapeArr = shape(org_lat)
            nx = shapeArr(1)
            ny = shapeArr(2)

            if (coarseLevel > 1) then 
                call coarsenLatLon(nx, ny, coarseLevel, org_lat, org_lon, self%lat, self%lon)
                ! Pole-inclusive A grids have ny-1 latitude intervals. With
                ! even block sizes padding alone shifts both poles north.
                self%pole_aligned = config%domain_type == 'global' .and. config%grid_type /= 'C' .and. &
                    mod(ny-1,coarseLevel) == 0 .and. &
                    maxval(abs(cos(org_lat(1,[1,ny])))) < 1.0e-10_real_kind
                if (self%pole_aligned) then
                    do j = 1, size(self%lat,2)
                        self%lat(:,j) = org_lat(1,1+(j-1)*coarseLevel)
                    end do
                endif
                call coarsenDXDY(nx, ny, coarseLevel, org_centerDx, org_centerDy, self%centerDx, self%centerDy, downCenterUp = 0)
                call coarsenAREA(nx, ny, coarseLevel, org_cellArea, self%cellArea)
            else if (coarseLevel == 1) then
                allocate(self%lat(nx, ny), self%lon(nx, ny), self%cellArea(nx, ny), &
                         self%centerDx(nx, ny), self%centerDy(nx, ny))
                self%lat = org_lat
                self%lon = org_lon
                self%centerDx = org_centerDx
                self%centerDy = org_centerDy
                self%cellArea = org_cellArea
            end if

            shapeArr = shape(self%lat)
            self%nx = shapeArr(1)
            self%ny = shapeArr(2)
            self%coarseLevel = coarseLevel
            allocate(self%active(self%nx,self%ny))
            self%active = .true.
            if (coarseLevel == 1) then
                self%active = grid_active
            else if (any(.not. grid_active)) then
                ! Without fill, keep mixed coastal blocks out of the solver.
                call coarsenField(nx, ny, coarseLevel, merge(0.0_real_kind,1.0_real_kind,grid_active), &
                                  org_cellArea, dry_fraction, pole_aligned=self%pole_aligned)
                self%active = dry_fraction == 0
            endif

        end subroutine

        subroutine del_grid(self)
            ! Release the geometry and field buffers for one grid level.
            class(grid), intent(inout) :: self
            deallocate(self%lat, self%lon, self%active)
            deallocate(self%centerDx, self%centerDy)
            deallocate(self%cellArea)
            deallocate(self%uvel, self%vvel, self%psi, self%phi) 
        end subroutine

        subroutine set_uvel_vvelFromOrig(self, factor, org_uvel, org_vvel, org_cellArea)
            ! Restrict each wind component directly from the original grid on the rank that supplies the RHS.
            class(grid), intent(inout) :: self
            real(kind=real_kind), intent(in) :: org_uvel(:,:), org_vvel(:,:), org_cellArea(:,:)
            
            integer :: factor, nx, ny, shapeArr(2)

            if (taskid == 0) then
                shapeArr = shape(org_uvel)
                nx = shapeArr(1)
                ny = shapeArr(2)

                if (factor > 1) then
                    call coarsenField(nx, ny, factor, org_uvel, org_cellArea, self%uvel, pole_aligned=self%pole_aligned)
                    call coarsenField(nx, ny, factor, org_vvel, org_cellArea, self%vvel, pole_aligned=self%pole_aligned)
                    
                else if (factor == 1 ) then 
                    if (.not. allocated(self%uvel)) allocate(self%uvel(nx,ny), self%vvel(nx, ny))
                    self%uvel = org_uvel
                    self%vvel = org_vvel
                end if

                shapeArr = shape(self%uvel)
                nx = shapeArr(1)
                ny = shapeArr(2)
                if (nx .NE. self%nx .or. ny .NE. self%ny) stop &
                'Error in coarsening UVEl for HelmHoltz Decomp. First Set Multi Grid'


                shapeArr = shape(self%vvel)
                nx = shapeArr(1)
                ny = shapeArr(2)
                if (nx .NE. self%nx .or. ny .NE. self%ny) stop &
                'Error in coarsening VVEl for HelmHoltz Decomp. First Set Multi Grid'
            else if (.not. allocated(self%uvel)) then
                ! Only rank zero inserts the RHS; pass valid empty arrays elsewhere.
                allocate(self%uvel(0,0), self%vvel(0,0))
            endif
        end subroutine

        subroutine set_uvel_vvel_byVal(self, uvel, vvel)
            ! Load an already restricted pair of velocity fields and check it against this level's dimensions.
            class(grid), intent(inout) :: self
            real(kind=real_kind), intent(in) :: uvel(:,:), vvel(:,:)

            integer :: factor, nx, ny, shapeArr(2)

            if (taskid == 0 ) then
                shapeArr = shape(uvel)
                nx = shapeArr(1)
                ny = shapeArr(2)

                self%uvel = uvel
                self%vvel = vvel

                shapeArr = shape(self%uvel)
                nx = shapeArr(1)
                ny = shapeArr(2)
                if (nx .NE. self%nx .or. ny .NE. self%ny) stop &
                'Error in coarsening UVEl for HelmHoltz Decomp. First Set Multi Grid Or Check Multigrid'


                shapeArr = shape(self%vvel)
                nx = shapeArr(1)
                ny = shapeArr(2)
                if (nx .NE. self%nx .or. ny .NE. self%ny) stop &
                'Error in coarsening VVEl for HelmHoltz Decomp. First Set Multi Grid Or Check Multigrid'
            endif

        end subroutine

        subroutine reset_uvel_vvel(self)
            ! Release the rank-zero velocity buffers before replacing a field.
            class(grid) :: self
            if (taskid == 0) deallocate(self%uvel, self%vvel)
        end subroutine

        subroutine setMultiGrid()
            ! Assemble one native system for PCMG, or one system per nested solve.
            integer :: i
            
            do i = 1, ncoarse_factors
                call multiGrid(i)%setGrid(factorList(i), grid_lat, grid_lon, grid_dx, grid_dy, grid_cell_area)
                call MPI_Barrier(MPI_COMM_WORLD, i_err)

                call multiGridMats(i)%setMat(multiGrid(i)%nx, multiGrid(i)%ny, &
                                            multiGrid(i)%centerDx, multiGrid(i)%centerDy, &
                                            multiGrid(i)%lat, multiGrid(i)%active)
                call MPI_Barrier(MPI_COMM_WORLD, i_err)
                ! setMat already creates zero vectors. Assemble them only
                ! when solveByMultiGrid supplies the field and its seed.
            end do
        end subroutine

        subroutine delMultiGrid()
            ! Destroy all multigrid levels. PETSc is finalized at program exit.
            integer :: i
            do i = 1, size(multiGridMats)
                call multiGridMats(i)%delMat()
            end do
            deallocate(multiGridMats)
            deallocate(multiGrid, factorList)
        end subroutine

        ! In mg mode this loop runs only at factor 1. PETSc restricts residuals
        ! and prolongs corrections internally. For lsqr and cg_gamg, restrict
        ! the winds at each factor and seed the next solve with the potentials.
        subroutine solveByMultiGrid(nx, ny, uvel, vvel, cellarea, phi, psi, &
                                    max_Iter, rel_Tol, abs_Tol, div_Tol)
            integer , intent(in) :: nx, ny
            real(kind=real_kind), intent(in) :: uvel(nx, ny), vvel(nx, ny), cellArea(nx, ny)
            real(kind=real_kind), intent(out) :: phi(nx, ny), psi(nx, ny)

            integer, intent(in) :: max_Iter
            real(kind=real_kind), intent(in) :: rel_Tol, abs_Tol, div_Tol
            integer :: i, factor, nfactors
            real(kind=dbl_kind) :: t_level

            real(kind=real_kind), allocatable, dimension(:,:) :: crs_phi, crs_psi, wrk_phi, wrk_psi

            nfactors = size(factorList)
            if (factorList(nfactors) /= 1) error stop 'Helmholtz hierarchy must finish on the original grid'
            if (taskid /= MASTER) allocate(wrk_phi(0,0), wrk_psi(0,0), crs_phi(0,0), crs_psi(0,0))

            do i = 1, nfactors
                factor = factorList(i)
                if (rank == 0) print *, 'Setting UVEL VVEL at coarse scale', factor
                call multiGrid(i)%setUvelVvelFromOrig(factor, uvel, vvel, cellArea)
            end do

            call MPI_Barrier(MPI_COMM_WORLD, i_err)
            if (taskid == 0) print *, 'Starting Multigrid'

            do i = 1, nfactors 
                factor = factorList(i)
                t_level = MPI_Wtime()
                if (taskid == 0 ) then
                    print *, ''
                    print *, ''
                    print *, 'helmholtz at coarse level', factor  
                    allocate(wrk_phi(multiGrid(i)%nx, multiGrid(i)%ny), wrk_psi(multiGrid(i)%nx, multiGrid(i)%ny))

                    if (i == 1) then
                        wrk_phi = 0
                        wrk_psi = 0
                    else
                        if (config%discretization == 'native_a') then
                            block
                                integer :: cy,fy
                                logical :: globe
                                globe=config%domain_type=='global'
                                cy=size(crs_psi,2)-merge(1,0,globe)
                                fy=size(wrk_psi,2)-merge(1,0,globe)
                                associate(c=>multiGrid(i-1),f=>multiGrid(i))
                                    call prolong_latlon(c%lon(:,1),c%lat(1,:),crs_phi,c%active,f%lon(:,1), &
                                        f%lat(1,:),wrk_phi,config%coarse_interpolation_order,globe)
                                    wrk_psi=0
                                    call prolong_latlon(c%lon(:,1),c%lat(1,:cy),crs_psi(:,:cy),c%active(:,:cy), &
                                        f%lon(:,1),f%lat(1,:fy),wrk_psi(:,:fy),config%coarse_interpolation_order,globe)
                                end associate
                            end block
                        else
                            call prolong_potentials(multiGrid(i-1)%lon(:,1), multiGrid(i-1)%lat(1,:), &
                                                    crs_phi, crs_psi, multiGrid(i-1)%active, &
                                                    multiGrid(i)%lon(:,1), multiGrid(i)%lat(1,:), wrk_phi, wrk_psi, &
                                                    config%coarse_interpolation_order, config%domain_type == 'global')
                            ! The regional matrix has no columns in use at dry
                            ! centers or coastal corners. LSQR cannot correct a
                            ! nonzero seed there, so enforce the zero extension.
                            if (config%domain_type == 'regional') then
                                associate(wet => multiGrid(i)%active, mx => multiGrid(i)%nx, my => multiGrid(i)%ny)
                                    where (.not. wet) wrk_phi = 0
                                    where (.not. (wet(:mx-1,:my-1) .and. wet(2:,:my-1) .and. &
                                                  wet(:mx-1,2:) .and. wet(2:,2:))) wrk_psi(:mx-1,:my-1) = 0
                                end associate
                            endif
                        endif
                        deallocate(crs_phi, crs_psi)
                    endif
                endif

                call MPI_Barrier(MPI_COMM_WORLD, i_err)
                
                call multiGridMats(i)%resetRHS(multiGrid(i)%nx, multiGrid(i)%ny, &
                                               multiGrid(i)%centerDx, multiGrid(i)%centerDy, &
                                               multiGrid(i)%lat, &
                                               multiGrid(i)%uvel, multiGrid(i)%vvel, multiGrid(i)%active)

                call multiGridMats(i)%resetLHS(multiGrid(i)%nx, multiGrid(i)%ny, wrk_phi, wrk_psi)

                call multiGridMats(i)%solve(maxIter = max_Iter, relTol = rel_Tol, absTol = abs_Tol, divTol = div_Tol)

                if (taskid == 0) allocate(crs_phi(multiGrid(i)%nx, multiGrid(i)%ny), &
                                          crs_psi(multiGrid(i)%nx, multiGrid(i)%ny))

                call multiGridMats(i)%getSol(multiGrid(i)%nx, multiGrid(i)%ny, crs_phi, crs_psi)

                ! Only the factor-one solution has the shape of the output arrays.
                if (taskid == 0 .and. i == nfactors) then
                    phi = crs_phi
                    psi = crs_psi
                    print *, 'collected solutions in original grid'
                endif

                call MPI_Barrier(MPI_COMM_WORLD, i_err)

                if (rank == 0 ) then 
                    deallocate(wrk_phi, wrk_psi)

                    if ( i == nfactors) deallocate(crs_phi, crs_psi)
                    if (config%verbose) write(*,'(A,I0,A,F10.3,A)') &
                        'PROFILE multigrid level factor ', factor, ': ', MPI_Wtime()-t_level, ' s'
                    print *, 'Loop completed'
                    print *, ''
                    print *, ''
                endif

                call MPI_Barrier(MPI_COMM_WORLD, i_err)


            end do
            

        end subroutine


        subroutine helmholtzDecompAllVecFields()
            ! Decompose every configured vector field into potentials.
            integer :: counter, z_counter, nx, ny, nz
            integer :: max_Iter
            real(kind=real_kind) :: rel_Tol, abs_Tol, div_Tol

            max_Iter = maximum_iterations
            rel_Tol = relative_tolerance
            abs_Tol = absolute_tolerance
            div_Tol = divergence_tolerance

            nx = nxu
            ny = nyu
            nz = nzu

            do counter=1, num_vector2D_fields
                if (taskid == 0 ) then
                    print *, 'Starting Helmholtz Decomposition for 2D vector field number', counter
                end if

                call solveByMultiGrid(nx, ny, &
                                    vector2DX_fields(:, :, counter), &
                                    vector2DY_fields(:, :, counter), &
                                    grid_cell_area, &
                                    phi2D_fields(:,:, counter), &
                                    psi2D_fields(:,:, counter), &
                                    max_Iter, rel_Tol, abs_Tol, div_Tol)

                if (taskid == 0 .and. .not. (config%discretization == 'finite_volume' .and. config%output_grid == 'C')) then
                    call getPolTorVelFD(psi2D_fields(:,:, counter), phi2D_fields(:,:, counter), grid_dx, grid_dy, grid_lat,  &
                                        vector2DX_fields(:, :, counter), vector2DY_fields(:, :, counter), &
                                        vector2DX_phi_fields(:, :, counter), vector2DX_psi_fields(:, :, counter), &
                                        vector2DY_phi_fields(:, :, counter), vector2DY_psi_fields(:, :, counter), grid_active)
                endif
            end do


            do counter=1, num_vector3D_fields
                do z_counter =1, nz
                    if (taskid == 0 ) then
                        print *, 'Starting Helmholtz Decomposition for 3D vector field number', counter, &
                                 ' at z count ', z_counter
                    end if

                    call solveByMultiGrid(nx, ny, &
                                        vector3DX_fields(:, :, z_counter, counter), &
                                        vector3DY_fields(:, :, z_counter, counter), &
                                        grid_cell_area, &
                                        phi3D_fields(:,:,z_counter, counter), &
                                        psi3D_fields(:,:,z_counter, counter), &
                                        max_Iter, rel_Tol, abs_Tol, div_Tol)

                    if (taskid == 0 .and. .not. (config%discretization == 'finite_volume' .and. config%output_grid == 'C')) then
                        call getPolTorVelFD(psi3D_fields(:,:,z_counter, counter), &
                                            phi3D_fields(:,:,z_counter, counter), grid_dx, grid_dy, grid_lat, &
                                            vector3DX_fields(:, :, z_counter, counter), vector3DY_fields(:, :, z_counter, counter), &
                                            vector3DX_phi_fields(:, :, z_counter, counter), &
                                            vector3DX_psi_fields(:, :, z_counter, counter), &
                                            vector3DY_phi_fields(:, :, z_counter, counter), &
                                            vector3DY_psi_fields(:, :, z_counter, counter), grid_active)
                    endif
                end do
            end do

        end subroutine

        subroutine getVectorsFromFilteredHelmHoltzPotentials(n_filterlengths)
            ! Reconstruct filtered vector components from filtered potentials.
            integer, intent(in) :: n_filterlengths
            integer :: ell_counter, counter, z_counter, nx, ny, nz
            integer :: max_Iter
            real(kind=real_kind) :: rel_Tol, abs_Tol, div_Tol

            max_Iter = maximum_iterations
            rel_Tol = relative_tolerance
            abs_Tol = absolute_tolerance
            div_Tol = divergence_tolerance

            nx = nxu
            ny = nyu
            nz = nzu

            do ell_counter =1, n_filterlengths
                do counter=1, num_vector2D_fields
                    if (taskid == 0) then
                        call getPolTorVelFD(OL_psi2D_fields(:,:, counter, ell_counter),&
                                            OL_phi2D_fields(:,:, counter, ell_counter),&
                                            grid_dx, grid_dy, grid_lat,  &
                                            OL_vector2DX_fields(:, :, counter, ell_counter), OL_vector2DY_fields(:, :, counter, ell_counter), &
                                            OL_vector2DX_phi_fields(:, :, counter, ell_counter), &
                                            OL_vector2DX_psi_fields(:, :, counter, ell_counter), &
                                            OL_vector2DY_phi_fields(:, :, counter, ell_counter), &
                                            OL_vector2DY_psi_fields(:, :, counter, ell_counter), grid_active)
                    endif
                end do


                do counter=1, num_vector3D_fields
                    do z_counter =1, nz
                        if (taskid == 0) then
                            call getPolTorVelFD(OL_psi3D_fields(:,:,z_counter, counter, ell_counter), &
                                                OL_phi3D_fields(:,:,z_counter, counter, ell_counter), &
                                                grid_dx, grid_dy, grid_lat, &
                                                OL_vector3DX_fields(:, :, z_counter, counter, ell_counter), &
                                                OL_vector3DY_fields(:, :, z_counter, counter, ell_counter), &
                                                OL_vector3DX_phi_fields(:, :, z_counter, counter, ell_counter), &
                                                OL_vector3DX_psi_fields(:, :, z_counter, counter, ell_counter), &
                                                OL_vector3DY_phi_fields(:, :, z_counter, counter, ell_counter), &
                                                OL_vector3DY_psi_fields(:, :, z_counter, counter, ell_counter), grid_active)
                        endif
                    end do
                end do
            end do
        end subroutine

        

    
    

end module
