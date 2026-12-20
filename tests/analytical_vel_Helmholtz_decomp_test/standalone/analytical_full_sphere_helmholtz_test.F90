program analytical_full_sphere_helmholtz_test
! PETSc-backed Analytical Full Sphere Helmholtz Decomposition test.
! The test intentionally solves only the interior face equations because the
! generated fixture has no explicit exterior boundary faces.

#include "petsc/finclude/petscksp.h"
#include "petsc/finclude/petscsys.h"

    use netcdf
    use petscsys
    use petscmpi
    use petscksp
    implicit none

    integer, parameter :: dp = selected_real_kind(13)
    real(dp), parameter :: earth_radius = 6370.0e3_dp
    character(len=512) :: input_file, output_file
    integer :: nx, ny, npsi, mpsi, nrows, ncols, ierr, mpi_rank
    real(dp), allocatable :: lon(:), lat(:), u(:,:), v(:,:), phi(:,:), psi(:,:)
    real(dp), allocatable :: up(:,:), ut(:,:), vp(:,:), vt(:,:)
    real(dp) :: time_value
    integer :: ncid, status

    call get_command_argument(1, input_file)
    call get_command_argument(2, output_file)
    if (len_trim(input_file) == 0) input_file = 'build/cgrid_test/input.nc'
    if (len_trim(output_file) == 0) output_file = 'build/cgrid_test/fortran_output.nc'

    call read_input(trim(input_file), lon, lat, u, v, time_value, nx, ny)
    npsi = nx - 1
    mpsi = ny - 1
    allocate(phi(nx, ny), psi(npsi, mpsi))
    allocate(up(nx - 1, ny), ut(nx - 1, ny), vp(nx, ny - 1), vt(nx, ny - 1))

    call solve_cgrid(lon, lat, u, v, phi, psi, nx, ny, mpi_rank)
    call reconstruct(lon, lat, phi, psi, up, ut, vp, vt, nx, ny)
    ! NetCDF clobber/write operations are serial; only rank zero writes the
    ! complete gathered solution after all MPI ranks finish solving.
    if (mpi_rank == 0) then
        call write_output(trim(output_file), lon, lat, u, v, time_value, phi, psi, up, ut, vp, vt, nx, ny)
        write(*,'(A)') 'Analytical Full Sphere Helmholtz output: '//trim(output_file)
    end if

contains

    subroutine check(status, message)
        integer, intent(in) :: status
        character(len=*), intent(in) :: message
        if (status /= nf90_noerr) then
            write(*,'(A)') trim(message)//': '//trim(nf90_strerror(status))
            error stop 1
        end if
    end subroutine check

    subroutine read_input(filename, lon, lat, u, v, time_value, nx, ny)
        character(len=*), intent(in) :: filename
        real(dp), allocatable, intent(out) :: lon(:), lat(:), u(:,:), v(:,:)
        real(dp), intent(out) :: time_value
        integer, intent(out) :: nx, ny
        integer :: varid, dimid, nxi, neta, time_dimid, time_length
        real(dp), allocatable :: u_time(:,:,:), v_time(:,:,:)

        status = nf90_open(filename, nf90_nowrite, ncid)
        call check(status, 'opening input')
        status = nf90_inq_dimid(ncid, 'xi_rho', dimid)
        call check(status, 'reading xi_rho dimension')
        status = nf90_inquire_dimension(ncid, dimid, len=nx)
        call check(status, 'reading xi_rho length')
        status = nf90_inq_dimid(ncid, 'eta_rho', dimid)
        call check(status, 'reading eta_rho dimension')
        status = nf90_inquire_dimension(ncid, dimid, len=ny)
        call check(status, 'reading eta_rho length')

        status = nf90_inq_dimid(ncid, 'time', time_dimid)
        call check(status, 'reading time dimension')
        status = nf90_inquire_dimension(ncid, time_dimid, len=time_length)
        call check(status, 'reading time length')
        if (time_length < 1) error stop 'input time dimension is empty'

        allocate(lon(nx), lat(ny), u(nx - 1, ny), v(nx, ny - 1))
        status = nf90_inq_varid(ncid, 'lon_rho', varid)
        call check(status, 'reading lon_rho id')
        status = nf90_get_var(ncid, varid, lon)
        call check(status, 'reading lon_rho')
        status = nf90_inq_varid(ncid, 'lat_rho', varid)
        call check(status, 'reading lat_rho id')
        status = nf90_get_var(ncid, varid, lat)
        call check(status, 'reading lat_rho')
        status = nf90_inq_varid(ncid, 'ocean_time', varid)
        call check(status, 'reading ocean_time id')
        status = nf90_get_var(ncid, varid, time_value)
        call check(status, 'reading ocean_time')

        ! NetCDF Fortran presents the file dimensions in reverse order, so
        ! these buffers are declared as (xi, eta, time).
        allocate(u_time(nx - 1, ny, 1), v_time(nx, ny - 1, 1))
        status = nf90_inq_varid(ncid, 'u_eastward', varid)
        call check(status, 'reading u id')
        status = nf90_get_var(ncid, varid, u_time, start=(/1, 1, 1/), count=(/nx - 1, ny, 1/))
        call check(status, 'reading u')
        status = nf90_inq_varid(ncid, 'v_northward', varid)
        call check(status, 'reading v id')
        status = nf90_get_var(ncid, varid, v_time, start=(/1, 1, 1/), count=(/nx, ny - 1, 1/))
        call check(status, 'reading v')
        do nxi = 1, nx - 1
            do neta = 1, ny
                u(nxi, neta) = u_time(nxi, neta, 1)
            end do
        end do
        do nxi = 1, nx
            do neta = 1, ny - 1
                v(nxi, neta) = v_time(nxi, neta, 1)
            end do
        end do
        deallocate(u_time, v_time)
        status = nf90_close(ncid)
        call check(status, 'closing input')
    end subroutine read_input

    subroutine add_value(A, row, col, value)
        Mat, intent(inout) :: A
        PetscInt, intent(in) :: row, col
        PetscScalar, intent(in) :: value
        call MatSetValue(A, row, col, value, ADD_VALUES, ierr)
        if (ierr /= 0) error stop 'MatSetValue failed'
    end subroutine add_value

    subroutine add_face_equations(A, b, lon, lat, u, v, nx, ny)
        Mat, intent(inout) :: A
        Vec, intent(inout) :: b
        real(dp), intent(in) :: lon(:), lat(:), u(:,:), v(:,:)
        integer, intent(in) :: nx, ny
        integer :: i, j
        PetscInt :: row, col
        real(dp) :: dlon, dlat, dx, dy, cosp, scale_length

        dlon = lon(2) - lon(1)
        dlat = lat(2) - lat(1)
        ! Rescale velocity equations to order-one coefficients.  The raw
        ! metric factors are O(1e-7 m^-1), which makes iterative least
        ! squares unnecessarily ill-conditioned at high resolution.
        scale_length = earth_radius * dlat
        row = 0

        do j = 2, ny - 1
            cosp = cos(lat(j))
            dx = earth_radius * cosp * dlon
            do i = 1, nx - 1
                ! u = -d(phi)/dx + d(psi)/dy
                call add_value(A, row, int((i + 1) + (j - 1) * nx - 1, kind=kind(row)), -scale_length / dx)
                call add_value(A, row, int(i + (j - 1) * nx - 1, kind=kind(row)), scale_length / dx)
                call add_value(A, row, int(nx * ny + i + (j - 2) * (nx - 1) - 1, kind=kind(row)), -scale_length / (earth_radius * dlat))
                call add_value(A, row, int(nx * ny + i + (j - 1) * (nx - 1) - 1, kind=kind(row)), scale_length / (earth_radius * dlat))
                call VecSetValue(b, row, scale_length * u(i, j), INSERT_VALUES, ierr)
                row = row + 1
            end do
        end do

        do j = 1, ny - 1
            dy = earth_radius * dlat
            do i = 2, nx - 1
                ! v = -d(phi)/dy - d(psi)/dx
                call add_value(A, row, int(i + j * nx - 1, kind=kind(row)), -scale_length / dy)
                call add_value(A, row, int(i + (j - 1) * nx - 1, kind=kind(row)), scale_length / dy)
                cosp = cos(0.5_dp * (lat(j) + lat(j + 1)))
                dx = earth_radius * cosp * dlon
                call add_value(A, row, int(nx * ny + i + (j - 1) * (nx - 1) - 1, kind=kind(row)), -scale_length / dx)
                call add_value(A, row, int(nx * ny + i - 1 + (j - 1) * (nx - 1) - 1, kind=kind(row)), scale_length / dx)
                call VecSetValue(b, row, scale_length * v(i, j), INSERT_VALUES, ierr)
                row = row + 1
            end do
        end do

        ! Fix the two additive gauges without changing the velocity equations.
        call add_value(A, row, int(0, kind=kind(row)), 1.0_dp)
        call VecSetValue(b, row, 0.0_dp, INSERT_VALUES, ierr)
        row = row + 1
        call add_value(A, row, int(nx * ny, kind=kind(row)), 1.0_dp)
        call VecSetValue(b, row, 0.0_dp, INSERT_VALUES, ierr)
    end subroutine add_face_equations

    subroutine solve_cgrid(lon, lat, u, v, phi, psi, nx, ny, mpi_rank)
        real(dp), intent(in) :: lon(:), lat(:), u(:,:), v(:,:)
        real(dp), intent(out) :: phi(:,:), psi(:,:)
        integer, intent(in) :: nx, ny
        integer, intent(out) :: mpi_rank
        Mat :: A, normalA
        Vec :: b, normal_b, x
        KSP :: ksp
        PC :: pc
        PetscScalar, allocatable :: values(:)
        PetscInt, allocatable :: indices(:)
        PetscInt :: row_count, col_count
        integer :: i, j

        row_count = int((nx - 1) * (ny - 2) + (nx - 2) * (ny - 1) + 2, kind=kind(row_count))
        col_count = int(nx * ny + (nx - 1) * (ny - 1), kind=kind(col_count))
        call PetscInitialize(PETSC_NULL_CHARACTER, ierr)
        if (ierr /= 0) error stop 'PetscInitialize failed'
        call MPI_Comm_rank(PETSC_COMM_WORLD, mpi_rank, ierr)
        if (ierr /= 0) error stop 'MPI_Comm_rank failed'
        ! Each MPI rank owns the complete small validation problem.  This
        ! keeps the standalone test deterministic and lets rank zero write a
        ! single NetCDF file, while still exercising the MPI launch path.
        call MatCreate(PETSC_COMM_SELF, A, ierr)
        call MatSetSizes(A, PETSC_DECIDE, PETSC_DECIDE, row_count, col_count, ierr)
        call MatSetType(A, MATAIJ, ierr)
        call MatSetUp(A, ierr)
        call VecCreate(PETSC_COMM_SELF, b, ierr)
        call VecSetSizes(b, PETSC_DECIDE, row_count, ierr)
        call VecSetFromOptions(b, ierr)
        call VecCreate(PETSC_COMM_SELF, x, ierr)
        call VecSetSizes(x, PETSC_DECIDE, col_count, ierr)
        call VecSetFromOptions(x, ierr)
        call VecSet(x, 0.0_dp, ierr)

        call add_face_equations(A, b, lon, lat, u, v, nx, ny)
        call MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY, ierr)
        call MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY, ierr)
        call VecAssemblyBegin(b, ierr)
        call VecAssemblyEnd(b, ierr)
        ! This serial reference uses normal equations and GAMG, not the
        ! geometric V-cycles of the production examples. Form the
        ! operator and right-hand side before setting up CG.
        call MatTransposeMatMult(A, A, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, normalA, ierr)
        if (ierr /= 0) error stop 'MatTransposeMatMult failed'
        call VecCreate(PETSC_COMM_SELF, normal_b, ierr)
        call VecSetSizes(normal_b, PETSC_DECIDE, col_count, ierr)
        call VecSetFromOptions(normal_b, ierr)
        call MatMultTranspose(A, b, normal_b, ierr)
        if (ierr /= 0) error stop 'MatMultTranspose failed'

        call KSPCreate(PETSC_COMM_SELF, ksp, ierr)
        call KSPSetOperators(ksp, normalA, normalA, ierr)
        call KSPSetType(ksp, KSPCG, ierr)
        call KSPGetPC(ksp, pc, ierr)
        call PCSetType(pc, PCGAMG, ierr)
        call KSPSetTolerances(ksp, 1.0e-13_dp, 1.0e-25_dp, 1.0e8_dp, 20000, ierr)
        call KSPSetFromOptions(ksp, ierr)
        call KSPSolve(ksp, normal_b, x, ierr)
        if (ierr /= 0) error stop 'KSPSolve failed'

        ! COMM_SELF owns the full vector. Use the indexed PETSc API as in
        ! production rather than assuming a compiler-specific pointer ABI.
        allocate(values(col_count), indices(col_count))
        do i = 1, col_count
            indices(i) = i-1
        end do
        call VecGetValues(x, col_count, indices, values, ierr)
        if (ierr /= 0) error stop 'VecGetValues failed'
        do j = 1, ny
            do i = 1, nx
                phi(i, j) = real(values(i + (j - 1) * nx), dp)
            end do
        end do
        do j = 1, ny - 1
            do i = 1, nx - 1
                psi(i, j) = real(values(nx * ny + i + (j - 1) * (nx - 1)), dp)
            end do
        end do
        call KSPDestroy(ksp, ierr)
        call VecDestroy(x, ierr)
        call VecDestroy(normal_b, ierr)
        call VecDestroy(b, ierr)
        call MatDestroy(A, ierr)
        call MatDestroy(normalA, ierr)
        call PetscFinalize(ierr)
    end subroutine solve_cgrid

    subroutine reconstruct(lon, lat, phi, psi, up, ut, vp, vt, nx, ny)
        real(dp), intent(in) :: lon(:), lat(:), phi(:,:), psi(:,:)
        real(dp), intent(out) :: up(:,:), ut(:,:), vp(:,:), vt(:,:)
        integer, intent(in) :: nx, ny
        integer :: i, j
        real(dp) :: dlon, dlat, dx, dy, cosp

        dlon = lon(2) - lon(1)
        dlat = lat(2) - lat(1)
        up = 0.0_dp; ut = 0.0_dp; vp = 0.0_dp; vt = 0.0_dp
        do j = 1, ny
            dx = earth_radius * cos(lat(j)) * dlon
            do i = 1, nx - 1
                up(i, j) = -(phi(i + 1, j) - phi(i, j)) / dx
                if (j > 1 .and. j < ny) ut(i, j) = (psi(i, j) - psi(i, j - 1)) / (earth_radius * dlat)
            end do
        end do
        do j = 1, ny - 1
            dy = earth_radius * dlat
            do i = 1, nx
                vp(i, j) = -(phi(i, j + 1) - phi(i, j)) / dy
                if (i > 1 .and. i < nx) then
                    cosp = cos(0.5_dp * (lat(j) + lat(j + 1)))
                    vt(i, j) = -(psi(i, j) - psi(i - 1, j)) / (earth_radius * cosp * dlon)
                end if
            end do
        end do
    end subroutine reconstruct

    subroutine write_output(filename, lon, lat, u, v, time_value, phi, psi, up, ut, vp, vt, nx, ny)
        character(len=*), intent(in) :: filename
        real(dp), intent(in) :: lon(:), lat(:), u(:,:), v(:,:), phi(:,:), psi(:,:), up(:,:), ut(:,:), vp(:,:), vt(:,:)
        real(dp), intent(in) :: time_value
        integer, intent(in) :: nx, ny
        integer :: time_dim, xi_rho, eta_rho, xi_u, eta_u, xi_v, eta_v, xi_psi, eta_psi
        integer :: id, varid

        status = nf90_create(filename, nf90_clobber, id)
        call check(status, 'creating output')
        call check(nf90_def_dim(id, 'time', 1, time_dim), 'defining time')
        call check(nf90_def_dim(id, 'xi_rho', nx, xi_rho), 'defining xi_rho')
        call check(nf90_def_dim(id, 'eta_rho', ny, eta_rho), 'defining eta_rho')
        call check(nf90_def_dim(id, 'xi_u', nx - 1, xi_u), 'defining xi_u')
        call check(nf90_def_dim(id, 'eta_u', ny, eta_u), 'defining eta_u')
        call check(nf90_def_dim(id, 'xi_v', nx, xi_v), 'defining xi_v')
        call check(nf90_def_dim(id, 'eta_v', ny - 1, eta_v), 'defining eta_v')
        call check(nf90_def_dim(id, 'xi_psi', nx - 1, xi_psi), 'defining xi_psi')
        call check(nf90_def_dim(id, 'eta_psi', ny - 1, eta_psi), 'defining eta_psi')
        ! Leave define mode before the helper routines add and write one
        ! variable at a time.
        call check(nf90_enddef(id), 'ending output definition')
        call put_var(id, 'ocean_time', (/time_value/), (/time_dim/))
        call put_var(id, 'lon_rho', lon, (/xi_rho/))
        call put_var(id, 'lat_rho', lat, (/eta_rho/))
        call put_var3(id, 'u_eastward', u, (/time_dim, eta_u, xi_u/))
        call put_var3(id, 'v_northward', v, (/time_dim, eta_v, xi_v/))
        call put_var3(id, 'phi', phi, (/time_dim, eta_rho, xi_rho/))
        call put_var3(id, 'psi', psi, (/time_dim, eta_psi, xi_psi/))
        call put_var3(id, 'u_divFree', ut, (/time_dim, eta_u, xi_u/))
        call put_var3(id, 'u_curlFree', up, (/time_dim, eta_u, xi_u/))
        call put_var3(id, 'v_divFree', vt, (/time_dim, eta_v, xi_v/))
        call put_var3(id, 'v_curlFree', vp, (/time_dim, eta_v, xi_v/))
        call check(nf90_close(id), 'closing output')
    end subroutine write_output

    subroutine put_var(id, name, values, dims)
        integer, intent(in) :: id, dims(:)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: values(:)
        integer :: varid
        call check(nf90_redef(id), 'redefining output variable')
        call check(nf90_def_var(id, name, nf90_double, dims, varid), 'defining '//name)
        call check(nf90_enddef(id), 'ending output variable definition')
        call check(nf90_put_var(id, varid, values), 'writing '//name)
    end subroutine put_var

    subroutine put_var2(id, name, values, dims)
        integer, intent(in) :: id, dims(:)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: values(:,:)
        integer :: varid
        call check(nf90_redef(id), 'redefining output variable')
        call check(nf90_def_var(id, name, nf90_double, dims, varid), 'defining '//name)
        call check(nf90_enddef(id), 'ending output variable definition')
        call check(nf90_put_var(id, varid, values), 'writing '//name)
    end subroutine put_var2

    subroutine put_var3(id, name, values, dims)
        integer, intent(in) :: id, dims(:)
        character(len=*), intent(in) :: name
        real(dp), intent(in) :: values(:,:)
        real(dp), allocatable :: values_time(:,:,:)
        integer :: varid, nx_local, ny_local
        nx_local = size(values, 1)
        ny_local = size(values, 2)
        allocate(values_time(1, ny_local, nx_local))
        values_time(1, :, :) = transpose(values)
        call check(nf90_redef(id), 'redefining output variable')
        call check(nf90_def_var(id, name, nf90_double, dims, varid), 'defining '//name)
        call check(nf90_enddef(id), 'ending output variable definition')
        call check(nf90_put_var(id, varid, values_time), 'writing '//name)
        deallocate(values_time)
    end subroutine put_var3

end program analytical_full_sphere_helmholtz_test
