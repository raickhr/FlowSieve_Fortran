! PETSc-backed linear algebra for Helmholtz potential decomposition.
module helmHoltzDecomp

#include "petsc/finclude/petscdmda.h"
#include "petsc/finclude/petscksp.h"
#include "petsc/finclude/petscsys.h"

    use kinds
    use constants
    use operators
    use interpolation, only: midpoints
    use configurationMod

    use petscsys
    use petscmpi
    use petscksp
    use petscdmda

    implicit none

    ! Each explicit velocity grid owns a distributed velocity operator and a
    ! reusable solver. PCMG manages its correction grids inside the native
    ! solver; nested iteration instead creates one solver per wind grid.
    type :: linearSystemMat
        Mat :: A
        Mat :: normalA

        Vec :: x_globalOnZero
        Vec :: x_local
        Vec :: y_globalOnZero
        Vec :: y_local
        Vec :: normal_rhs
        KSP :: ksp

        integer :: nx
        integer :: ny
        logical :: normalA_ready = .false.
        logical :: normalRhs_ready = .false.

    contains

        procedure :: setMat   => set_mat_cgrid
        procedure :: delMat   => del_mat_cgrid

        procedure :: setLHS   => set_lhs_cgrid
        procedure :: setRHS   => set_rhs_cgrid

        procedure :: resetLHS => reset_lhs_cgrid
        procedure :: resetRHS => reset_rhs_cgrid

        procedure :: getSol   => get_lhsOnZero_cgrid
        procedure :: solve    => solve_system

    end type linearSystemMat

    PetscMPIInt    :: rank
    PetscMPIInt    :: size_nprocs
    PetscErrorCode :: ierr

    class(linearSystemMat), allocatable :: multiGridMats(:)

contains

    !=======================================================================
    ! Discover the communicator initialized by startMPI.
    !=======================================================================
    subroutine initPETSC()
        ! PETSc is initialized once in startMPI before application MPI work.
        ! Only discover the PETSc communicator here.
        call MPI_Comm_rank(PETSC_COMM_WORLD, rank, ierr)
        if (ierr /= 0) error stop "MPI_Comm_rank failed"

        call MPI_Comm_size(PETSC_COMM_WORLD, size_nprocs, ierr)
        if (ierr /= 0) error stop "MPI_Comm_size failed"

    end subroutine initPETSC


    !=======================================================================
    ! Finalize PETSc.
    !=======================================================================
    subroutine finalizePETSC()

        call PetscFinalize(ierr)

    end subroutine finalizePETSC


    !=======================================================================
    ! Legacy cell-centered matrix. Production binds setMat to set_mat_cgrid.
    !
    ! The matrix has dimensions
    !
    !     (4 nx ny) x (2 nx ny).
    !
    ! The unknown vector is
    !
    !     x = [phi, psi]^T,
    !
    ! and the right-hand side is
    !
    !     y = [u, v, -div(V), -curl(V)]^T.
    !=======================================================================
    subroutine set_mat(self, nx, ny, dx, dy, lat)

        class(linearSystemMat), intent(inout) :: self

        integer, intent(in) :: nx
        integer, intent(in) :: ny

        real(kind=real_kind), intent(in) :: dx(nx, ny)
        real(kind=real_kind), intent(in) :: dy(nx, ny)
        real(kind=real_kind), intent(in) :: lat(nx, ny)

        integer, allocatable :: relPosX(:)
        integer, allocatable :: relPosY(:)

        real(kind=real_kind), allocatable :: fdXCoeffs(:)
        real(kind=real_kind), allocatable :: fdYCoeffs(:)
        real(kind=real_kind), allocatable :: fdYFirstCoeffs(:)

        integer :: schemeX
        integer :: schemeY
        integer :: ncoeffsX
        integer :: ncoeffsY
        integer :: ncoeffsYFirst
        integer :: count

        PetscInt :: Istart
        PetscInt :: Iend
        PetscInt :: Ii
        PetscInt :: i
        PetscInt :: j
        PetscInt :: mx
        PetscInt :: my
        PetscInt :: colIndex

        PetscScalar :: val

        mx = int(nx, kind=kind(mx))
        my = int(ny, kind=kind(my))

        self%nx = nx
        self%ny = ny

        if (rank == 0) then
            write(*,*) "Setting matrix for grid size:", mx, "x", my
            write(*,*) "Matrix size:", 2 * mx * my, "x", 2 * mx * my
        end if

        call MatCreate(PETSC_COMM_WORLD, self%A, ierr)
        if (ierr /= 0) error stop "MatCreate failed"

        call MatSetSizes( &
            self%A, &
            PETSC_DECIDE, PETSC_DECIDE, &
            2 * mx * my, 2 * mx * my, &
            ierr)
        if (ierr /= 0) error stop "MatSetSizes failed"

        call MatSetType(self%A, MATAIJ, ierr)
        if (ierr /= 0) error stop "MatSetType failed"

        call MatSetUp(self%A, ierr)
        if (ierr /= 0) error stop "MatSetUp failed"

        call MatGetOwnershipRange(self%A, Istart, Iend, ierr)
        if (ierr /= 0) error stop "MatGetOwnershipRange failed"

        !-------------------------------------------------------------------
        ! System of equations:
        !
        !  |    -dx          dy      |              |   u       |
        !  |    -dy         -dx      | | phi |      |   v       |
        !  | laplacian        0      | | psi |  =   | -div(V)   |
        !  |     0        laplacian  |              | -curl(V)  |
        !
        !-------------------------------------------------------------------

        do Ii = Istart, Iend - 1

            i = mod(Ii, mx)
            j = Ii / mx
            j = mod(j, my)

            if (i < 3) then
                schemeX = 1
            else if (i > mx - 4) then
                schemeX = -1
            else
                schemeX = 0
            end if

            if (j < 3) then
                schemeY = 1
            else if (j > my - 4) then
                schemeY = -1
            else
                schemeY = 0
            end if

            if (Ii < 2 * mx * my) then

                call getFDcoefficients( &
                    fdXCoeffs, relPosX, &
                    derOrder=1, &
                    accuracyOrder=6, &
                    scheme=schemeX)

                call getFDcoefficients( &
                    fdYCoeffs, relPosY, &
                    derOrder=1, &
                    accuracyOrder=6, &
                    scheme=schemeY)

                ncoeffsX = size(fdXCoeffs)
                ncoeffsY = size(fdYCoeffs)

                if (Ii < mx * my) then

                    !-------------------------------------------------------
                    ! First block row:
                    !
                    !     -d(phi)/dx + d(psi)/dy = u
                    !-------------------------------------------------------

                    do count = 1, ncoeffsX

                        val = -fdXCoeffs(count) / dx(i + 1, j + 1)
                        colIndex = Ii + relPosX(count)

                        call MatSetValue( &
                            self%A, Ii, colIndex, val, &
                            ADD_VALUES, ierr)

                        if (ierr /= 0) then
                            error stop "MatSetValue failed for -dx block"
                        end if

                    end do

                    do count = 1, ncoeffsY

                        val = fdYCoeffs(count) / dy(i + 1, j + 1)

                        colIndex = Ii + mx * my + &
                                   relPosY(count) * mx

                        call MatSetValue( &
                            self%A, Ii, colIndex, val, &
                            ADD_VALUES, ierr)

                        if (ierr /= 0) then
                            error stop "MatSetValue failed for dy block"
                        end if

                    end do

                else

                    !-------------------------------------------------------
                    ! Second block row:
                    !
                    !     -d(phi)/dy - d(psi)/dx = v
                    !-------------------------------------------------------

                    do count = 1, ncoeffsY

                        val = -fdYCoeffs(count) / dy(i + 1, j + 1)

                        colIndex = Ii - mx * my + &
                                   relPosY(count) * mx

                        call MatSetValue( &
                            self%A, Ii, colIndex, val, &
                            ADD_VALUES, ierr)

                        if (ierr /= 0) then
                            error stop "MatSetValue failed for -dy block"
                        end if

                    end do

                    do count = 1, ncoeffsX

                        val = -fdXCoeffs(count) / dx(i + 1, j + 1)
                        colIndex = Ii + relPosX(count)

                        call MatSetValue( &
                            self%A, Ii, colIndex, val, &
                            ADD_VALUES, ierr)

                        if (ierr /= 0) then
                            error stop "MatSetValue failed for -dx block"
                        end if

                    end do

                end if

            else

                call getFDcoefficients( &
                    fdXCoeffs, relPosX, &
                    derOrder=2, &
                    accuracyOrder=6, &
                    scheme=schemeX)

                call getFDcoefficients( &
                    fdYCoeffs, relPosY, &
                    derOrder=2, &
                    accuracyOrder=6, &
                    scheme=schemeY)

                call getFDcoefficients( &
                    fdYFirstCoeffs, relPosY, &
                    derOrder=1, &
                    accuracyOrder=6, &
                    scheme=schemeY)

                ncoeffsX = size(fdXCoeffs)
                ncoeffsY = size(fdYCoeffs)
                ncoeffsYFirst = size(fdYFirstCoeffs)

                !-----------------------------------------------------------
                ! Third and fourth block rows:
                !
                !     Laplacian(phi) = -div(V)
                !     Laplacian(psi) = -curl(V)
                !-----------------------------------------------------------

                do count = 1, ncoeffsX

                    val = fdXCoeffs(count) / dx(i + 1, j + 1)**2

                    colIndex = Ii - 2 * mx * my + &
                               relPosX(count)

                    call MatSetValue( &
                        self%A, Ii, colIndex, val, &
                        ADD_VALUES, ierr)

                    if (ierr /= 0) then
                        error stop "MatSetValue failed for d2/dx2 block"
                    end if

                end do

                do count = 1, ncoeffsY

                    val = fdYCoeffs(count) / dy(i + 1, j + 1)**2

                    colIndex = Ii - 2 * mx * my + &
                               relPosY(count) * mx

                    call MatSetValue( &
                        self%A, Ii, colIndex, val, &
                        ADD_VALUES, ierr)

                    if (ierr /= 0) then
                        error stop "MatSetValue failed for d2/dy2 block"
                    end if

                end do

                ! The spherical scalar Laplacian is
                ! d2/dx2 + d2/dy2 - tan(lat)/R * d/dy.
                ! Add the connection term to both potential blocks.
                do count = 1, ncoeffsYFirst

                    val = -tan(lat(i + 1, j + 1)) / radius * &
                          fdYFirstCoeffs(count) / dy(i + 1, j + 1)

                    ! The row offset selects phi for the third block row and
                    ! psi for the fourth block row, just as in the second-
                    ! derivative contributions above.
                    colIndex = Ii - 2 * mx * my + relPosY(count) * mx

                    call MatSetValue(self%A, Ii, colIndex, val, ADD_VALUES, ierr)
                    if (ierr /= 0) error stop "MatSetValue failed for spherical Laplacian term"

                end do

            end if

        end do

        call MatAssemblyBegin(self%A, MAT_FINAL_ASSEMBLY, ierr)
        if (ierr /= 0) error stop "MatAssemblyBegin failed"

        call MatAssemblyEnd(self%A, MAT_FINAL_ASSEMBLY, ierr)
        if (config%verbose .and. rank == 0) write(*,*) 'TRACE: C-grid matrix assembly complete'
        if (ierr /= 0) error stop "MatAssemblyEnd failed"

        if (rank == 0) then
            write(*,*) "Matrix assembly complete"
        end if

    end subroutine set_mat


    !=======================================================================
    ! Destroy the system matrix.
    !=======================================================================
    subroutine del_mat(self)

        class(linearSystemMat), intent(inout) :: self

        call MatDestroy(self%A, ierr)

    end subroutine del_mat


    !=======================================================================
    ! Create and populate the right-hand-side vectors.
    !=======================================================================
    subroutine set_rhs(self, nx, ny, centerDx, centerDy, lat, uvel, vvel)
        ! Assemble the distributed right-hand-side vector from velocity data.

        class(linearSystemMat), intent(inout) :: self

        integer, intent(in) :: nx
        integer, intent(in) :: ny

        real(kind=real_kind), intent(in) :: centerDx(nx, ny)
        real(kind=real_kind), intent(in) :: centerDy(nx, ny)
        real(kind=real_kind), intent(in) :: lat(nx, ny)

        real(kind=real_kind), intent(in) :: uvel(:, :)
        real(kind=real_kind), intent(in) :: vvel(:, :)


        PetscInt :: mx
        PetscInt :: my
        PetscInt :: Ii
        PetscInt :: low
        PetscInt :: high
        PetscInt :: i
        PetscInt :: j
        
        PetscScalar :: zero
        PetscScalar :: val

        IS         :: yis_localVec
        VecScatter :: scattery

        mx = int(nx, kind=kind(mx))
        my = int(ny, kind=kind(my))

        call VecCreate(PETSC_COMM_WORLD, self%y_globalOnZero, ierr)
        if (ierr /= 0) error stop "VecCreate failed for y_globalOnZero"

        call VecSetSizes( &
            self%y_globalOnZero, &
            PETSC_DECIDE, 2 * mx * my, ierr)
        if (ierr /= 0) error stop "VecSetSizes failed for y_globalOnZero"

        call VecSetFromOptions(self%y_globalOnZero, ierr)
        if (ierr /= 0) error stop "VecSetFromOptions failed"

        call VecSet(self%y_globalOnZero, zero, ierr)
        if (ierr /= 0) error stop "VecSet failed for y_globalOnZero"

        if (rank == 0) then

            write(*,*) "Creating RHS vectors for grid:", mx, "x", my

            do Ii = 0, mx * my - 1

                i = mod(Ii, mx)
                j = Ii / mx

                val = uvel(i + 1, j + 1)

                call VecSetValue( &
                    self%y_globalOnZero, Ii, val, &
                    INSERT_VALUES, ierr)

                val = vvel(i + 1, j + 1)

                call VecSetValue( &
                    self%y_globalOnZero, &
                    Ii + mx * my, val, &
                    INSERT_VALUES, ierr)

            end do

            write(*,*) "RHS vector values assigned"

        end if

        call VecAssemblyBegin(self%y_globalOnZero, ierr)
        if (ierr /= 0) error stop "RHS VecAssemblyBegin failed"

        call VecAssemblyEnd(self%y_globalOnZero, ierr)
        if (ierr /= 0) error stop "RHS VecAssemblyEnd failed"

        if (rank == 0) then
            write(*,*) "Creating distributed RHS vector"
        end if

        call VecCreate(PETSC_COMM_WORLD, self%y_local, ierr)
        if (ierr /= 0) error stop "VecCreate failed for y_local"

        call VecSetSizes( &
            self%y_local, PETSC_DECIDE, 2 * mx * my, ierr)
        if (ierr /= 0) error stop "VecSetSizes failed for y_local"

        call VecSetFromOptions(self%y_local, ierr)
        if (ierr /= 0) error stop "VecSetFromOptions failed for y_local"

        call VecGetOwnershipRange(self%y_local, low, high, ierr)
        if (ierr /= 0) error stop "VecGetOwnershipRange failed"

        call ISCreateStride( &
            PETSC_COMM_SELF, high - low, low, 1, &
            yis_localVec, ierr)
        if (ierr /= 0) error stop "ISCreateStride failed"

        call VecScatterCreate( &
            self%y_globalOnZero, yis_localVec, &
            self%y_local, yis_localVec, &
            scattery, ierr)
        if (ierr /= 0) error stop "VecScatterCreate failed"

        call VecScatterBegin( &
            scattery, &
            self%y_globalOnZero, self%y_local, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "VecScatterBegin failed"

        call VecScatterEnd( &
            scattery, &
            self%y_globalOnZero, self%y_local, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "VecScatterEnd failed"

        if (rank == 0) then
            write(*,*) "RHS vector distribution complete"
        end if

        call ISDestroy(yis_localVec, ierr)
        call VecScatterDestroy(scattery, ierr)

    end subroutine set_rhs


    !=======================================================================
    ! Reset the existing right-hand-side vectors.
    !=======================================================================
    subroutine reset_rhs(self, nx, ny, centerDx, centerDy, lat, uvel, vvel)
        ! Replace the right-hand side for a reused linear system.

        class(linearSystemMat), intent(inout) :: self

        integer, intent(in) :: nx
        integer, intent(in) :: ny

        real(kind=real_kind), intent(in) :: centerDx(nx, ny)
        real(kind=real_kind), intent(in) :: centerDy(nx, ny)
        real(kind=real_kind), intent(in) :: lat(nx, ny)

        real(kind=real_kind), intent(in) :: uvel(:, :)
        real(kind=real_kind), intent(in) :: vvel(:, :)


        PetscInt :: mx
        PetscInt :: my
        PetscInt :: Ii
        PetscInt :: low
        PetscInt :: high
        PetscInt :: i
        PetscInt :: j
        
        PetscScalar :: zero
        PetscScalar :: val

        IS         :: yis_localVec
        VecScatter :: scattery

        mx = int(nx, kind=kind(mx))
        my = int(ny, kind=kind(my))

        call VecSet(self%y_globalOnZero, zero, ierr)
        if (ierr /= 0) error stop "VecSet failed in reset_rhs"

        if (rank == 0) then

            do Ii = 0, mx * my - 1

                i = mod(Ii, mx)
                j = Ii / mx

                val = uvel(i + 1, j + 1)

                call VecSetValue( &
                    self%y_globalOnZero, Ii, val, &
                    INSERT_VALUES, ierr)

                val = vvel(i + 1, j + 1)

                call VecSetValue( &
                    self%y_globalOnZero, &
                    Ii + mx * my, val, &
                    INSERT_VALUES, ierr)

            end do

            write(*,*) "RHS vector values reassigned"

        end if

        call VecAssemblyBegin(self%y_globalOnZero, ierr)
        if (ierr /= 0) error stop "RHS VecAssemblyBegin failed"

        call VecAssemblyEnd(self%y_globalOnZero, ierr)
        if (ierr /= 0) error stop "RHS VecAssemblyEnd failed"

        call VecGetOwnershipRange(self%y_local, low, high, ierr)
        if (ierr /= 0) error stop "VecGetOwnershipRange failed"

        call ISCreateStride( &
            PETSC_COMM_SELF, high - low, low, 1, &
            yis_localVec, ierr)
        if (ierr /= 0) error stop "ISCreateStride failed"

        call VecScatterCreate( &
            self%y_globalOnZero, yis_localVec, &
            self%y_local, yis_localVec, &
            scattery, ierr)
        if (ierr /= 0) error stop "VecScatterCreate failed"

        call VecScatterBegin( &
            scattery, &
            self%y_globalOnZero, self%y_local, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "VecScatterBegin failed"

        call VecScatterEnd( &
            scattery, &
            self%y_globalOnZero, self%y_local, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "VecScatterEnd failed"

        if (rank == 0) then
            write(*,*) "RHS vector redistribution complete"
        end if

        call ISDestroy(yis_localVec, ierr)
        call VecScatterDestroy(scattery, ierr)

    end subroutine reset_rhs


    !=======================================================================
    ! Create and populate the initial solution vector.
    !=======================================================================
    subroutine set_lhs(self, nx, ny, phi, psi)
        ! Assemble the distributed left-hand-side vector from potentials.

        class(linearSystemMat), intent(inout) :: self

        integer, intent(in) :: nx
        integer, intent(in) :: ny

        real(kind=real_kind), intent(in) :: phi(:, :)
        real(kind=real_kind), intent(in) :: psi(:, :)

        PetscInt :: mx
        PetscInt :: my
        PetscInt :: Ii
        PetscInt :: low
        PetscInt :: high
        PetscInt :: i
        PetscInt :: j
        
        PetscScalar :: zero
        PetscScalar :: val

        IS         :: xis_localVec
        VecScatter :: scatterx

        mx = int(nx, kind=kind(mx))
        my = int(ny, kind=kind(my))

        call VecCreate(PETSC_COMM_WORLD, self%x_globalOnZero, ierr)
        if (ierr /= 0) error stop "VecCreate failed for x_globalOnZero"

        call VecSetSizes( &
            self%x_globalOnZero, &
            PETSC_DECIDE, 2 * mx * my, ierr)
        if (ierr /= 0) error stop "VecSetSizes failed for x_globalOnZero"

        call VecSetFromOptions(self%x_globalOnZero, ierr)
        if (ierr /= 0) error stop "VecSetFromOptions failed"

        call VecSet(self%x_globalOnZero, zero, ierr)
        if (ierr /= 0) error stop "VecSet failed for x_globalOnZero"

        if (rank == 0) then

            write(*,*) "Creating initial LHS vector for grid:", mx, "x", my

            do Ii = 0, mx * my - 1

                i = mod(Ii, mx)
                j = Ii / mx

                val = phi(i + 1, j + 1)

                call VecSetValue( &
                    self%x_globalOnZero, Ii, val, &
                    INSERT_VALUES, ierr)

                val = psi(i + 1, j + 1)

                call VecSetValue( &
                    self%x_globalOnZero, &
                    Ii + mx * my, val, &
                    INSERT_VALUES, ierr)

            end do

            write(*,*) "Initial LHS values assigned"

        end if

        call VecAssemblyBegin(self%x_globalOnZero, ierr)
        if (ierr /= 0) error stop "LHS VecAssemblyBegin failed"

        call VecAssemblyEnd(self%x_globalOnZero, ierr)
        if (ierr /= 0) error stop "LHS VecAssemblyEnd failed"

        call VecCreate(PETSC_COMM_WORLD, self%x_local, ierr)
        if (ierr /= 0) error stop "VecCreate failed for x_local"

        call VecSetSizes( &
            self%x_local, PETSC_DECIDE, 2 * mx * my, ierr)
        if (ierr /= 0) error stop "VecSetSizes failed for x_local"

        call VecSetFromOptions(self%x_local, ierr)
        if (ierr /= 0) error stop "VecSetFromOptions failed for x_local"

        call VecGetOwnershipRange(self%x_local, low, high, ierr)
        if (ierr /= 0) error stop "VecGetOwnershipRange failed"

        call ISCreateStride( &
            PETSC_COMM_SELF, high - low, low, 1, &
            xis_localVec, ierr)
        if (ierr /= 0) error stop "ISCreateStride failed"

        call VecScatterCreate( &
            self%x_globalOnZero, xis_localVec, &
            self%x_local, xis_localVec, &
            scatterx, ierr)
        if (ierr /= 0) error stop "VecScatterCreate failed"

        call VecScatterBegin( &
            scatterx, &
            self%x_globalOnZero, self%x_local, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "VecScatterBegin failed"

        call VecScatterEnd( &
            scatterx, &
            self%x_globalOnZero, self%x_local, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "VecScatterEnd failed"

        if (rank == 0) then
            write(*,*) "LHS vector distribution complete"
        end if

        call ISDestroy(xis_localVec, ierr)
        call VecScatterDestroy(scatterx, ierr)

    end subroutine set_lhs


    !=======================================================================
    ! Reset the initial solution vector.
    !=======================================================================
    subroutine reset_lhs(self, nx, ny, phi, psi)
        ! Replace the left-hand side for a reused linear system.

        class(linearSystemMat), intent(inout) :: self

        integer, intent(in) :: nx
        integer, intent(in) :: ny

        real(kind=real_kind), intent(in) :: phi(:, :)
        real(kind=real_kind), intent(in) :: psi(:, :)

        PetscInt :: mx
        PetscInt :: my
        PetscInt :: Ii
        PetscInt :: low
        PetscInt :: high
        PetscInt :: i
        PetscInt :: j
        
        PetscScalar :: zero
        PetscScalar :: val

        IS         :: xis_localVec
        VecScatter :: scatterx

        mx = int(nx, kind=kind(mx))
        my = int(ny, kind=kind(my))

        call VecSet(self%x_globalOnZero, zero, ierr)
        if (ierr /= 0) error stop "VecSet failed in reset_lhs"

        if (rank == 0) then

            do Ii = 0, mx * my - 1

                i = mod(Ii, mx)
                j = Ii / mx

                val = phi(i + 1, j + 1)

                call VecSetValue( &
                    self%x_globalOnZero, Ii, val, &
                    INSERT_VALUES, ierr)

                val = psi(i + 1, j + 1)

                call VecSetValue( &
                    self%x_globalOnZero, &
                    Ii + mx * my, val, &
                    INSERT_VALUES, ierr)

            end do

            write(*,*) "LHS vector values reassigned"

        end if

        call VecAssemblyBegin(self%x_globalOnZero, ierr)
        if (ierr /= 0) error stop "LHS VecAssemblyBegin failed"

        call VecAssemblyEnd(self%x_globalOnZero, ierr)
        if (ierr /= 0) error stop "LHS VecAssemblyEnd failed"

        call VecGetOwnershipRange(self%x_local, low, high, ierr)
        if (ierr /= 0) error stop "VecGetOwnershipRange failed"

        call ISCreateStride( &
            PETSC_COMM_SELF, high - low, low, 1, &
            xis_localVec, ierr)
        if (ierr /= 0) error stop "ISCreateStride failed"

        call VecScatterCreate( &
            self%x_globalOnZero, xis_localVec, &
            self%x_local, xis_localVec, &
            scatterx, ierr)
        if (ierr /= 0) error stop "VecScatterCreate failed"

        call VecScatterBegin( &
            scatterx, &
            self%x_globalOnZero, self%x_local, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "VecScatterBegin failed"

        call VecScatterEnd( &
            scatterx, &
            self%x_globalOnZero, self%x_local, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "VecScatterEnd failed"

        if (rank == 0) then
            write(*,*) "LHS vector redistribution complete"
        end if

        call ISDestroy(xis_localVec, ierr)
        call VecScatterDestroy(scatterx, ierr)

    end subroutine reset_lhs


    !=======================================================================
    ! Gather the distributed solution onto rank zero and copy the solution
    ! into the phi and psi arrays.
    !=======================================================================
    subroutine get_lhsOnZero(self, nx, ny, phi, psi)
        ! Gather the distributed solution and unpack phi and psi on rank zero.

        class(linearSystemMat), intent(in) :: self

        integer, intent(in) :: nx
        integer, intent(in) :: ny

        real(kind=real_kind), intent(out) :: phi(nx, ny)
        real(kind=real_kind), intent(out) :: psi(nx, ny)

        Vec        :: sol_globalOnZero
        VecScatter :: gather

        PetscInt :: globalSize

        PetscScalar, pointer :: collected_xPointer(:)

        nullify(collected_xPointer)

        ! Gather the distributed solution into a sequential vector on rank 0.
        call VecScatterCreateToZero( &
            self%x_local, gather, sol_globalOnZero, ierr)
        if (ierr /= 0) error stop "VecScatterCreateToZero failed"

        call VecScatterBegin( &
            gather, &
            self%x_local, sol_globalOnZero, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "Solution VecScatterBegin failed"

        call VecScatterEnd( &
            gather, &
            self%x_local, sol_globalOnZero, &
            INSERT_VALUES, SCATTER_FORWARD, ierr)
        if (ierr /= 0) error stop "Solution VecScatterEnd failed"

        if (rank == 0) then

            write(*,*) "Solution gather complete"

            call VecGetSize(sol_globalOnZero, globalSize, ierr)
            if (ierr /= 0) error stop "VecGetSize failed"

            write(*,*) "Global solution-vector size:", globalSize

            if (globalSize /= 2 * nx * ny) then

                write(*,*) "Unexpected solution-vector size"
                write(*,*) "Expected:", 2 * nx * ny
                write(*,*) "Received:", globalSize

                error stop "Incorrect solution-vector size"

            end if

            call VecGetArrayRead( &
                sol_globalOnZero, collected_xPointer, ierr)
            if (ierr /= 0) error stop "VecGetArrayRead failed"

            phi = reshape( &
                real( &
                    collected_xPointer(1:nx * ny), &
                    kind=real_kind), &
                [nx, ny])

            psi = reshape( &
                real( &
                    collected_xPointer(nx * ny + 1:2 * nx * ny), &
                    kind=real_kind), &
                [nx, ny])

            call VecRestoreArrayRead( &
                sol_globalOnZero, collected_xPointer, ierr)
            if (ierr /= 0) error stop "VecRestoreArrayRead failed"

        end if

        call VecScatterDestroy(gather, ierr)
        call VecDestroy(sol_globalOnZero, ierr)

    end subroutine get_lhsOnZero


    !=======================================================================
    ! Distributed C-grid operator and vector assembly.
    !=======================================================================
    subroutine regional_rows(self, nx, ny, dx, dy, lat, wet, first, last, n_u, base_rows, scale)
        ! Nonperiodic faces join active centers, including land when filled.
        ! Psi lives on fully active squares. Its zero extension to inactive cells
        ! and perimeter makes the rotational part tangent to those boundaries.
        ! LSQR from zero leaves unused columns and constant phi modes at zero.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(real_kind), intent(in) :: dx(nx,ny), dy(nx,ny), lat(nx,ny), scale
        type(fv_face) :: face
        logical, intent(in) :: wet(nx,ny)
        PetscInt, intent(in) :: first, last, n_u, base_rows
        PetscInt :: row, q, i, j, di, dj, a, b, corner
        logical, allocatable :: interior(:,:)
        real(real_kind) :: grad, rot
        allocate(interior(0:nx,0:ny))
        interior = .false.
        interior(1:nx-1,1:ny-1) = wet(:nx-1,:ny-1) .and. wet(2:,:ny-1) .and. wet(:nx-1,2:) .and. wet(2:,2:)
        do row = first, last-1
            if (row >= base_rows) then
                call MatSetValue(self%A, row, row-base_rows, sqrt(dble(config%regularization)), ADD_VALUES, ierr)
                if (ierr /= 0) error stop 'regional penalty insertion failed'
                cycle
            endif
            if (row < n_u) then
                i = mod(row,nx-1)+1
                j = row/(nx-1)+1
                di = 1
                dj = 0
                grad = scale/dx(i,j)
                rot = scale/dy(i,j)
            else
                q = row-n_u
                i = mod(q,nx)+1
                j = q/nx+1
                di = 0
                dj = 1
                grad = scale/dy(i,j)
                rot = -scale/(0.5_real_kind*(dx(i,j)+dx(i,j+1)))
            endif
            if (.not. (wet(i,j) .and. wet(i+di,j+dj))) cycle
            if (config%discretization == 'finite_volume') then
                face = regional_fv_face(lat(i,:),dx(i,j),j,row<n_u)
                grad = face%weight/face%distance
                rot = merge(1,-1,row<n_u)*face%weight/face%length
            endif
            a = (j-1)*nx+i-1
            b = a+di+nx*dj
            corner = nx*ny+a
            call MatSetValue(self%A, row, a, grad, ADD_VALUES, ierr)
            call MatSetValue(self%A, row, b, -grad, ADD_VALUES, ierr)
            if (interior(i,j)) call MatSetValue(self%A, row, corner, rot, ADD_VALUES, ierr)
            if (interior(i-dj,j-di)) &
                call MatSetValue(self%A, row, corner-dj-nx*di, -rot, ADD_VALUES, ierr)
            if (ierr /= 0) error stop 'regional face insertion failed'
        end do
    end subroutine regional_rows

    ! Apply identical global velocity weights to the operator and RHS for
    ! LSQR and geometric MG. Nested CG/GAMG uses unnormalized rows.
    logical function scaled_faces()
        scaled_faces = config%solver_type == 'lsqr' .or. config%solver_type == 'mg'
    end function

    subroutine anchor_regional(H, wet)
        ! A constant phi on each connected component and all unused slots
        ! are null modes of A. Give just these modes a reference equation
        ! (target zero), without penalizing any observable velocity.
        Mat, intent(inout) :: H
        logical, intent(in) :: wet(:,:)
        logical, allocatable :: seen(:,:)
        integer, allocatable :: queue(:)
        integer :: nx, ny, i, j, k, p, front, back, x, y
        integer, parameter :: di(4)=[-1,1,0,0], dj(4)=[0,0,-1,1]
        PetscInt :: lo, hi

        nx = size(wet,1)
        ny = size(wet,2)
        call MatGetOwnershipRange(H,lo,hi,ierr)
        if (ierr /= 0) error stop 'MG ownership range failed'
        call MatSetOption(H,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE,ierr)
        if (ierr /= 0) error stop 'MG diagonal allocation failed'
        if (all(wet)) then
            call pin(0)
            do j=1,ny-1
                call pin(nx*ny+j*nx-1) ! padded last column of psi
            end do
        else
            ! Flood each active patch once. The static mask is replicated;
            ! only owners insert diagonal entries.
            allocate(seen(nx,ny),queue(nx*ny))
            seen = .not. wet
            do p=0,nx*ny-1
                i=mod(p,nx)+1
                j=p/nx+1
                if (j<ny) then
                    if (i==nx) then
                        call pin(nx*ny+p)
                    else if (.not. all(wet(i:i+1,j:j+1))) then
                        call pin(nx*ny+p)
                    endif
                endif
                if (.not. wet(i,j)) call pin(p)
                if (seen(i,j)) cycle
                call pin(p)
                seen(i,j)=.true.
                front=1
                back=1
                queue(1)=p
                do while (front<=back)
                    do k=1,4
                        x=mod(queue(front),nx)+1+di(k)
                        y=queue(front)/nx+1+dj(k)
                        if (x<1.or.x>nx.or.y<1.or.y>ny) cycle
                        if (seen(x,y)) cycle
                        seen(x,y)=.true.
                        back=back+1
                        queue(back)=(y-1)*nx+x-1
                    end do
                    front=front+1
                end do
            end do
        endif
        call MatAssemblyBegin(H,MAT_FINAL_ASSEMBLY,ierr)
        if (ierr /= 0) error stop 'MG gauge assembly failed'
        call MatAssemblyEnd(H,MAT_FINAL_ASSEMBLY,ierr)
        if (ierr /= 0) error stop 'MG gauge assembly failed'
    contains
        subroutine pin(idx)
            integer, intent(in) :: idx
            if (idx<lo.or.idx>=hi) return
            call MatSetValue(H,idx,idx,1.0d0,ADD_VALUES,ierr)
            if (ierr /= 0) error stop 'MG gauge insertion failed'
        end subroutine
    end subroutine

    subroutine build_transfer(P,fx,fy,cx,cy,regional,padded)
        ! Bilinear prolongation in logical coordinates. C-grid psi uses
        ! corners with regional padding; native A uses collocated samples.
        Mat, intent(out) :: P
        integer, intent(in) :: fx,fy,cx,cy
        logical, intent(in) :: regional,padded
        PetscInt :: m,n,lo,hi,row,col
        integer :: fs,cs,i,j,a,b,ix,iy,q
        logical :: corner,native
        integer :: pad
        real(dbl_kind) :: x,y,w
        ! Rows and columns store phi first, then psi. The fine and coarse
        ! psi strides differ because regional correction grids omit padding.
        fs=fx-merge(1,0,regional.and..not.padded)
        cs=cx-merge(1,0,regional)
        native=config%discretization=='native_a'
        pad=merge(0,1,full_psi())
        if (native) then
            fs=fx
            cs=cx
        endif
        m=fx*fy+fs*(fy-pad)
        n=cx*cy+cs*(cy-pad)
        call MatCreateAIJ(PETSC_COMM_WORLD,PETSC_DECIDE,PETSC_DECIDE,m,n,4,PETSC_NULL_INTEGER_ARRAY, &
                          4,PETSC_NULL_INTEGER_ARRAY,P,ierr)
        if (ierr /= 0) error stop 'MG interpolation allocation failed'
        call MatGetOwnershipRange(P,lo,hi,ierr)
        if (ierr /= 0) error stop 'MG interpolation ownership failed'
        do row=lo,hi-1
            corner=row>=fx*fy
            if (corner) then
                q=row-fx*fy
                i=mod(q,fs)
                j=q/fs
                if (regional.and..not.native.and.i==fx-1) cycle
                x=(i+1.0d0)*cx/fx-1
                y=(j+1.0d0)*cy/fy-1
                if (.not.regional) y=(j+0.5d0)*(cy-1)/(fy-1)-0.5d0
            else
                i=mod(row,fx)
                j=row/fx
                x=(i+0.5d0)*cx/fx-0.5d0
                y=(j+0.5d0)*cy/fy-0.5d0
                if (.not.regional) y=dble(j)*(cy-1)/(fy-1)
            endif
            if (native) then
                ! Both native potentials are collocated, not half a cell apart.
                x=dble(i)*cx/fx
                y=dble(j)*(cy-1)/(fy-1)
                if (regional) x=dble(i)*(cx-1)/(fx-1)
            endif
            ! Regional psi is zero at perimeter corners; phi extends
            ! constantly. Global longitude wraps and phi includes both poles.
            do b=floor(y),floor(y)+1
                do a=floor(x),floor(x)+1
                    w=(1-abs(x-a))*(1-abs(y-b))
                    if (w==0) cycle
                    if (regional.and.corner.and..not.native) then
                        if (a<0.or.a>=cs.or.b<0.or.b>=cy-1) cycle
                    endif
                    ix=merge(max(0,min(cx-1,a)),modulo(a,cx),regional)
                    iy=max(0,min(cy-1-merge(pad,0,corner),b))
                    col=merge(cx*cy+iy*cs,iy*cx,corner)+ix
                    call MatSetValue(P,row,col,w,ADD_VALUES,ierr)
                    if (ierr /= 0) error stop 'MG interpolation insertion failed'
                end do
            end do
        end do
        call MatAssemblyBegin(P,MAT_FINAL_ASSEMBLY,ierr)
        if (ierr /= 0) error stop 'MG transfer assembly failed'
        call MatAssemblyEnd(P,MAT_FINAL_ASSEMBLY,ierr)
        if (ierr /= 0) error stop 'MG transfer assembly failed'
    end subroutine

    subroutine configure_mg(pc_mg,nx,ny,regional,factors)
        ! PETSc numbers the coarsest level zero. Each multiplicative V-cycle
        ! restricts the residual by P^T and solves with Hc=P^T Hf P.
        PC :: pc_mg,coarse_pc,smooth_pc
        KSP :: coarse,smoother
        Mat :: P
        integer, intent(in) :: nx,ny,factors(:)
        logical, intent(in) :: regional
        integer :: l,n,fx,fy,cx,cy,f
        n=size(factors)
        if (factors(n) /= 1 .or. any(factors(:n-1) <= factors(2:))) &
            error stop 'mg needs decreasing coarse factors ending in 1'
        call PCSetType(pc_mg,PCMG,ierr)
        if (ierr /= 0) error stop 'PCMG unavailable'
        ! Use the preconditioner's communicator on every level.
        call PCMGSetLevels(pc_mg,n,PETSC_NULL_MPI_COMM,ierr)
        if (ierr /= 0) error stop 'MG level creation failed'
        call PCMGSetGalerkin(pc_mg,PC_MG_GALERKIN_BOTH,ierr)
        if (ierr /= 0) error stop 'MG Galerkin setup failed'
        call PCMGSetCycleType(pc_mg,PC_MG_CYCLE_V,ierr)
        if (ierr /= 0) error stop 'MG V-cycle setup failed'
        fx=nx
        fy=ny
        ! Walk the namelist backwards. Each factor refers to the native
        ! grid; global latitude coarsens intervals to preserve both poles.
        do l=n-1,1,-1
            f=factors(l)
            cx=(nx-1)/f+1
            cy=(ny-1)/f+1
            if (.not.regional) cy=(ny-2)/f+2
            if (min(cx,cy)<2.or.cx>=fx.or.cy>=fy) error stop 'Invalid MG grid dimensions'
            if (rank==0.and.config%verbose) print *, 'MG transfer fine -> coarse:',fx,fy,' -> ',cx,cy
            call build_transfer(P,fx,fy,cx,cy,regional,l==n-1)
            call PCMGSetInterpolation(pc_mg,l,P,ierr)
            if (ierr /= 0) error stop 'MG transfer registration failed'
            call MatDestroy(P,ierr)
            if (ierr /= 0) error stop 'MG transfer release failed'
            ! The same polynomial smoother is used before and after correction.
            call PCMGGetSmoother(pc_mg,l,smoother,ierr)
            if (ierr /= 0) error stop 'MG smoother lookup failed'
            call KSPSetType(smoother,KSPCHEBYSHEV,ierr)
            if (ierr /= 0) error stop 'MG Chebyshev setup failed'
            call KSPGetPC(smoother,smooth_pc,ierr)
            if (ierr /= 0) error stop 'MG smoother PC lookup failed'
            call PCSetType(smooth_pc,PCJACOBI,ierr)
            if (ierr /= 0) error stop 'MG Jacobi setup failed'
            fx=cx
            fy=cy
        end do
        ! Even the last requested grid can have tens of thousands of
        ! unknowns: use a fixed algebraic cycle instead of a replicated LU.
        call PCMGGetCoarseSolve(pc_mg,coarse,ierr)
        if (ierr /= 0) error stop 'MG coarse solver failed'
        call KSPSetType(coarse,KSPPREONLY,ierr)
        if (ierr /= 0) error stop 'MG coarse KSP failed'
        call KSPGetPC(coarse,coarse_pc,ierr)
        if (ierr /= 0) error stop 'MG coarse PC failed'
        call configure_gamg(coarse_pc)
    end subroutine

    subroutine configure_gamg(prec)
        ! Match the aggregation graph for standalone and coarse-grid GAMG.
        PC :: prec
        PetscReal :: threshold(1)
        call PCSetType(prec,PCGAMG,ierr)
        if (ierr /= 0) error stop 'GAMG setup failed'
        ! Do not aggregate potentials across weak couplings. This only
        ! filters the GAMG connectivity graph, never the equations.
        threshold=0.02d0
        call PCGAMGSetThreshold(prec,threshold,1,ierr)
        if (ierr /= 0) error stop 'GAMG threshold failed'
    end subroutine

    logical function full_psi()
        ! Only regional native A has a velocity pair and two potentials at every point.
        full_psi = config%discretization == 'native_a' .and. config%domain_type == 'regional'
    end function

    subroutine native_equation(row,n_u,nx,ny,dx,dy,lat,i,j,cols,w,factor)
        ! Use the same row normalization for A and b, including the polar cap.
        integer, intent(in) :: row,n_u,nx,ny
        real(real_kind), intent(in) :: dx(:,:),dy(:,:),lat(:,:)
        integer, intent(out) :: i,j,cols(8)
        real(real_kind), intent(out) :: w(8),factor
        real(real_kind) :: width
        logical :: global,east
        global=config%domain_type=='global'
        east=row<n_u
        i=mod(row,nx)+1
        j=merge(row,row-n_u,east)/nx+1
        if (east.and.global) j=j+1
        width=native_dx(dx(i,j),lat(i,:),j,nx,global)
        call native_row(i,j,nx,ny,global,east,width,dy(i,j),cols,w)
        factor=dy(i,j)
        if (global.and.scaled_faces()) factor=1/sqrt(sum(w*w))
    end subroutine

    subroutine set_mat_cgrid(self, nx, ny, dx, dy, lat, wet)
        ! Assemble owned velocity, pole and gauge rows once per grid level, then configure the reusable PETSc solver.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: dx(nx,ny), dy(nx,ny), lat(nx,ny)
        PetscInt :: n_u, n_v, n_rows, base_rows, n_cols, first, last, row, q, i, j, ip, im
        PetscInt :: phi_ij, phi_ipj, phi_ijp, psi_ij, psi_ijp, psi_ipj
        PetscScalar :: value, dx_spherical, dy_spherical
        real(kind=real_kind) :: dlat, dlon, scale_length, cosp, row_scale, row_norm
        real(kind=dbl_kind) :: t_assembly

        logical :: regional,native
        integer :: cols(8),k
        real(real_kind) :: w(8),factor
        logical, intent(in) :: wet(nx,ny)

        native = config%discretization == 'native_a'
        if (native.and.any(.not.wet)) error stop 'native_a needs land filling on a masked grid'

        regional = config%domain_type == 'regional'
        ! Global longitude is periodic: retain one face per longitude cell
        ! and wrap the final face/corner back to longitude one.
        n_u = int(nx*(ny-2), kind=kind(n_u))
        n_v = int(nx*(ny-1), kind=kind(n_v))
        ! Add one periodic pole-consistency equation for every longitude at
        ! each pole, plus two scalar gauge constraints.
        base_rows = n_u + n_v + 2*nx + 2
        if (regional) then
            if (config%grid_type == 'C' .or. .not. (scaled_faces() .or. config%solver_type == 'cg_gamg')) &
                error stop 'regional Helmholtz supports A-grid lsqr, mg or cg_gamg'
            n_u = (nx-1)*ny
            if (native) then
                n_u=nx*ny
                n_v=nx*ny
            endif
            base_rows = n_u + n_v
        endif
        n_rows = base_rows
        n_cols = nx*ny + n_v
        if (trim(adjustl(config%solver_type)) == 'lsqr' .and. config%regularization > 0.0_real_kind) then
            n_rows = base_rows + n_cols
        endif
        t_assembly = MPI_Wtime()
        self%nx = nx
        self%ny = ny
        dlat = sum(lat(1,2:ny)-lat(1,1:ny-1)) / real(max(1,ny-1),real_kind)
        dlon = 2.0_real_kind*acos(-1.0_real_kind) / real(nx,real_kind)
        scale_length = real(radius,real_kind) * dlat

        if (config%verbose .and. rank == 0) &
            write(*,*) 'TRACE: ',trim(config%discretization),' matrix assembly start', nx, ny, n_rows, n_cols

        call MatCreate(PETSC_COMM_WORLD, self%A, ierr)
        call MatSetSizes(self%A, PETSC_DECIDE, PETSC_DECIDE, n_rows, n_cols, ierr)
        call MatSetType(self%A, MATAIJ, ierr)
        call MatSetUp(self%A, ierr)
        call MatGetOwnershipRange(self%A, first, last, ierr)

        if (regional.and..not.native) then
            call regional_rows(self, nx, ny, dx, dy, lat, wet, first, last, n_u, base_rows, scale_length)
        else
        do row = first, last-1
            if (native.and.row<n_u+n_v) then
                call native_equation(row,n_u,nx,ny,dx,dy,lat,i,j,cols,w,factor)
                do k=1,8
                    if (w(k)==0) cycle
                    call MatSetValue(self%A,row,cols(k),factor*w(k),ADD_VALUES,ierr)
                    if (ierr/=0) error stop 'native velocity row insertion failed'
                end do
            else if (row < n_u) then
                q = row
                i = mod(q, nx) + 1
                j = q/nx + 2
                cosp = cos(lat(i,j))
                dx_spherical = real(radius,real_kind) * cosp * dlon
                dy_spherical = real(radius,real_kind) * dlat
                row_scale = 1.0_real_kind
                if (scaled_faces()) then
                    row_norm = sqrt(2.0_real_kind * ((scale_length/dx_spherical)**2 + &
                                                     (scale_length/dy_spherical)**2))
                    row_scale = 1.0_real_kind / row_norm
                endif
                ip = mod(i,nx) + 1
                phi_ij = (i-1) + (j-1)*nx
                phi_ipj = (ip-1) + (j-1)*nx
                psi_ij = nx*ny + (i-1) + (j-2)*nx
                psi_ijp = nx*ny + (i-1) + (j-1)*nx
                value = row_scale * scale_length/dx_spherical
                call MatSetValue(self%A, row, phi_ij, value, ADD_VALUES, ierr)
                value = -row_scale * scale_length/dx_spherical
                call MatSetValue(self%A, row, phi_ipj, value, ADD_VALUES, ierr)
                value = -row_scale * scale_length/dy_spherical
                call MatSetValue(self%A, row, psi_ij, value, ADD_VALUES, ierr)
                value = row_scale * scale_length/dy_spherical
                call MatSetValue(self%A, row, psi_ijp, value, ADD_VALUES, ierr)
            else if (row < n_u+n_v) then
                q = row-n_u
                i = mod(q, nx) + 1
                j = q/nx + 1
                cosp = cos(0.5_real_kind*(lat(i,j) + lat(i,j+1)))
                dx_spherical = real(radius,real_kind) * cosp * dlon
                dy_spherical = real(radius,real_kind) * dlat
                row_scale = 1.0_real_kind
                if (scaled_faces()) then
                    row_norm = sqrt(2.0_real_kind * ((scale_length/dx_spherical)**2 + &
                                                     (scale_length/dy_spherical)**2))
                    row_scale = 1.0_real_kind / row_norm
                endif
                im = mod(i-2+nx,nx) + 1
                ip = mod(i,nx) + 1
                phi_ij = (i-1) + (j-1)*nx
                phi_ijp = (i-1) + j*nx
                psi_ij = nx*ny + (im-1) + (j-1)*nx
                psi_ipj = nx*ny + (i-1) + (j-1)*nx
                value = row_scale * scale_length/dy_spherical
                call MatSetValue(self%A, row, phi_ij, value, ADD_VALUES, ierr)
                value = -row_scale * scale_length/dy_spherical
                call MatSetValue(self%A, row, phi_ijp, value, ADD_VALUES, ierr)
                value = row_scale * scale_length/dx_spherical
                call MatSetValue(self%A, row, psi_ij, value, ADD_VALUES, ierr)
                value = -row_scale * scale_length/dx_spherical
                call MatSetValue(self%A, row, psi_ipj, value, ADD_VALUES, ierr)
            else if (.not.regional.and.row < n_u+n_v+2*nx) then
                q = row-n_u-n_v
                i = mod(q,nx) + 1
                if (q < nx) then
                    ! South-pole longitude differences must vanish.
                    phi_ij = (i-1)
                    phi_ipj = mod(i,nx)
                else
                    ! North-pole longitude differences must vanish.
                    phi_ij = (i-1) + (ny-1)*nx
                    phi_ipj = mod(i,nx) + (ny-1)*nx
                endif
                row_scale = 1.0_real_kind
                if (scaled_faces()) then
                    row_scale = config%pole_constraint_weight/sqrt(2.0_real_kind)
                endif
                call MatSetValue(self%A, row, phi_ij, dble(row_scale), ADD_VALUES, ierr)
                call MatSetValue(self%A, row, phi_ipj, -dble(row_scale), ADD_VALUES, ierr)
            else if (.not.regional.and.row == base_rows-2) then
                row_scale = 1.0_real_kind
                if (scaled_faces()) row_scale = config%pole_constraint_weight
                call MatSetValue(self%A, row, int(0,kind=kind(row)), dble(row_scale), ADD_VALUES, ierr)
            else if (.not.regional.and.row == base_rows-1) then
                row_scale = 1.0_real_kind
                if (scaled_faces()) row_scale = config%pole_constraint_weight
                call MatSetValue(self%A, row, int(nx*ny,kind=kind(row)), dble(row_scale), ADD_VALUES, ierr)
            else if (trim(adjustl(config%solver_type)) == 'lsqr' .and. config%regularization > 0.0_real_kind) then
                q = row - base_rows
                call MatSetValue(self%A, row, q, sqrt(dble(config%regularization)), ADD_VALUES, ierr)
            else
                error stop 'Unexpected Helmholtz matrix row'
            endif
            if (ierr /= 0) error stop 'Helmholtz matrix value insertion failed'
        end do
        endif
        call MatAssemblyBegin(self%A, MAT_FINAL_ASSEMBLY, ierr)
        call MatAssemblyEnd(self%A, MAT_FINAL_ASSEMBLY, ierr)
        if (config%verbose .and. rank == 0) write(*,'(A,F10.3,A)') &
            'PROFILE rectangular matrix assembly: ', MPI_Wtime()-t_assembly, ' s'

        self%normalA_ready = .false.
        self%normalRhs_ready = .false.
        if (trim(adjustl(config%solver_type)) /= 'lsqr') then
            ! CG-based solvers work on the square potential-space operator.
            t_assembly = MPI_Wtime()
            call MatTransposeMatMult(self%A, self%A, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, self%normalA, ierr)
            if (ierr /= 0) error stop 'MatTransposeMatMult failed'
            self%normalA_ready = .true.
            if (regional .and. .not.native .and. config%regularization == 0) &
                call anchor_regional(self%normalA,wet)
            if (config%regularization > 0.0_real_kind) then
                call MatShift(self%normalA, dble(config%regularization), ierr)
                if (ierr /= 0) error stop 'MatShift regularization failed'
            endif
            if (config%verbose .and. rank == 0) write(*,'(A,F10.3,A)') &
                'PROFILE normal operator construction: ', MPI_Wtime()-t_assembly, ' s'
        endif

        call VecCreate(PETSC_COMM_WORLD, self%x_local, ierr)
        call VecSetSizes(self%x_local, PETSC_DECIDE, n_cols, ierr)
        call VecSetFromOptions(self%x_local, ierr)
        call VecSet(self%x_local, 0.0d0, ierr)
        call VecCreate(PETSC_COMM_WORLD, self%y_local, ierr)
        call VecSetSizes(self%y_local, PETSC_DECIDE, n_rows, ierr)
        call VecSetFromOptions(self%y_local, ierr)
        call VecSet(self%y_local, 0.0d0, ierr)
        if (trim(adjustl(config%solver_type)) /= 'lsqr') then
            call VecDuplicate(self%x_local, self%normal_rhs, ierr)
            if (ierr /= 0) error stop 'VecDuplicate normal RHS failed'
            self%normalRhs_ready = .true.
        endif

        ! The matrix is unchanged between vector solves.  Create the KSP once
        ! and reuse the preconditioner for every RHS at this grid level.
        call KSPCreate(PETSC_COMM_WORLD, self%ksp, ierr)
        if (ierr /= 0) error stop 'KSPCreate failed'
        if (trim(adjustl(config%solver_type)) == 'lsqr') then
            call KSPSetOperators(self%ksp, self%A, self%A, ierr)
        else
            call KSPSetOperators(self%ksp, self%normalA, self%normalA, ierr)
        endif
        if (ierr /= 0) error stop 'KSPSetOperators failed'
        if (trim(adjustl(config%solver_type)) == 'lsqr') then
            call KSPSetType(self%ksp, KSPLSQR, ierr)
        else
            call KSPSetType(self%ksp, KSPCG, ierr)
        endif
        if (ierr /= 0) error stop 'KSPSetType failed'
        block
            PC :: pc
            call KSPGetPC(self%ksp, pc, ierr)
            if (ierr /= 0) error stop 'KSPGetPC failed'
            if (trim(adjustl(config%solver_type)) == 'lsqr') then
                ! Production LSQR uses the velocity matrix directly.
                ! Unlike both CG paths, it does not assemble A-transpose A.
                call PCSetType(pc, PCNONE, ierr)
            else
                if (config%solver_type == 'mg') then
                    call configure_mg(pc,nx,ny,regional,config%list_coarse_factor_levels)
                else
                    call configure_gamg(pc)
                endif
                call KSPSetNormType(self%ksp,KSP_NORM_UNPRECONDITIONED,ierr)
                if (ierr /= 0) error stop 'CG residual norm setup failed'
                call KSPSetErrorIfNotConverged(self%ksp,PETSC_TRUE,ierr)
                if (ierr /= 0) error stop 'CG convergence guard failed'
            endif
            if (ierr /= 0) error stop 'PCSetType failed'
        end block
        call KSPSetFromOptions(self%ksp, ierr)
        if (ierr /= 0) error stop 'KSPSetFromOptions failed'

    end subroutine set_mat_cgrid

    subroutine set_rhs_cgrid(self, nx, ny, centerDx, centerDy, lat, uvel, vvel, wet)
        ! Rank zero packs the requested grid layout. All ranks assemble b and, for CG, form transpose(A) b.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: centerDx(nx,ny), centerDy(nx,ny), lat(nx,ny)
        real(kind=real_kind), intent(in) :: uvel(:,:), vvel(:,:)
        real(kind=real_kind), allocatable :: u_c(:,:), v_c(:,:)
        logical, intent(in) :: wet(nx,ny)
        integer :: order
        logical :: periodic
        PetscInt :: n_u, n_v, row, i, j, q, u_stride
        real(kind=real_kind) :: dlat, scale_length, dlon, cosp, dx_spherical, dy_spherical
        real(kind=real_kind) :: row_scale, row_norm
        real(kind=dbl_kind) :: t_rhs

        integer :: first_u, last_u,cols(8)
        real(real_kind) :: w(8),factor,wind
        type(fv_face) :: face
        ! Start with the staggered counts. Regional native A instead fits both
        ! components at every center, including the filled land points.
        periodic = config%domain_type == 'global'
        first_u = merge(2,1,periodic)
        last_u = merge(ny-1,ny,periodic)
        u_stride = merge(nx,nx-1,periodic)
        n_u = u_stride*(last_u-first_u+1)
        n_v = nx*(ny-1)
        t_rhs = MPI_Wtime()
        dlat = sum(lat(1,2:ny)-lat(1,1:ny-1)) / real(max(1,ny-1),real_kind)
        scale_length = real(radius,real_kind) * dlat
        dlon = 2.0_real_kind*acos(-1.0_real_kind) / real(nx,real_kind)
        if (config%discretization=='native_a') then
            if (rank==0) then
                if (.not.periodic) then
                    n_u=nx*ny
                    n_v=nx*ny
                endif
                do row=0,n_u+n_v-1
                    call native_equation(row,n_u,nx,ny,centerDx,centerDy,lat,i,j,cols,w,factor)
                    wind=merge(uvel(i,j),vvel(i,j),row<n_u)
                    call VecSetValue(self%y_local,row,factor*wind,INSERT_VALUES,ierr)
                    if (ierr/=0) error stop 'native velocity RHS insertion failed'
                end do
            endif
        else if (rank==0) then
            allocate(u_c(nx,ny), v_c(nx,ny-1),source=0.0_real_kind)
            if (trim(adjustl(config%grid_type)) == 'C') then
                u_c = uvel(1:nx,1:ny)
                v_c = vvel(1:nx,1:ny-1)
            else
                order = config%velocity_interpolation_order
                do j = first_u, last_u
                    u_c(:u_stride,j) = midpoints(uvel(:,j),wet(:,j),order,periodic)
                end do
                do i = 1, nx
                    v_c(i,:) = midpoints(vvel(i,:),wet(i,:),order,.false.)
                end do
            endif
            do q=0,n_u-1
                i = mod(q,u_stride)+1
                j = q/u_stride+first_u
                if (.not. periodic) then
                    if (.not. (wet(i,j) .and. wet(i+1,j))) cycle
                endif
                row_scale = 1.0_real_kind
                if (periodic .and. scaled_faces()) then
                    cosp = cos(lat(i,j))
                    dx_spherical = real(radius,real_kind) * cosp * dlon
                    dy_spherical = real(radius,real_kind) * dlat
                    row_norm = sqrt(2.0_real_kind * ((scale_length/dx_spherical)**2 + &
                                                     (scale_length/dy_spherical)**2))
                    row_scale = 1.0_real_kind / row_norm
                endif
                factor = row_scale*scale_length
                if (config%discretization == 'finite_volume') then
                    face = regional_fv_face(lat(i,:),centerDx(i,j),j,.true.)
                    factor = face%weight
                endif
                call VecSetValue(self%y_local, q, dble(factor*u_c(i,j)), INSERT_VALUES, ierr)
            end do
            do q=0,n_v-1
                i = mod(q,nx)+1
                j = q/nx+1
                if (.not. periodic) then
                    if (.not. (wet(i,j) .and. wet(i,j+1))) cycle
                endif
                row = n_u+q
                row_scale = 1.0_real_kind
                if (periodic .and. scaled_faces()) then
                    cosp = cos(0.5_real_kind*(lat(i,j) + lat(i,j+1)))
                    dx_spherical = real(radius,real_kind) * cosp * dlon
                    dy_spherical = real(radius,real_kind) * dlat
                    row_norm = sqrt(2.0_real_kind * ((scale_length/dx_spherical)**2 + &
                                                     (scale_length/dy_spherical)**2))
                    row_scale = 1.0_real_kind / row_norm
                endif
                factor = row_scale*scale_length
                if (config%discretization == 'finite_volume') then
                    face = regional_fv_face(lat(i,:),centerDx(i,j),j,.false.)
                    factor = face%weight
                endif
                call VecSetValue(self%y_local, row, dble(factor*v_c(i,j)), INSERT_VALUES, ierr)
            end do

        endif
        call VecAssemblyBegin(self%y_local, ierr)
        call VecAssemblyEnd(self%y_local, ierr)
        if (trim(adjustl(config%solver_type)) /= 'lsqr') then
            ! Form the normal-equation right-hand side for the preconditioned
            ! scalar-potential solve: normal_rhs = A^T b.
            call MatMultTranspose(self%A, self%y_local, self%normal_rhs, ierr)
            if (ierr /= 0) error stop 'MatMultTranspose failed for RHS'
        endif
        if (config%verbose .and. rank == 0) write(*,'(A,F10.3,A)') 'PROFILE RHS assembly: ', MPI_Wtime()-t_rhs, ' s'
        if (allocated(u_c)) deallocate(u_c,v_c)
    end subroutine set_rhs_cgrid

    subroutine reset_rhs_cgrid(self, nx, ny, centerDx, centerDy, lat, uvel, vvel, wet)
        ! Clear all rows, including constraints without data, before loading the next field.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: centerDx(nx,ny), centerDy(nx,ny), lat(nx,ny)
        real(kind=real_kind), intent(in) :: uvel(:,:), vvel(:,:)
        logical, intent(in) :: wet(nx,ny)
        call VecSet(self%y_local, 0.0d0, ierr)
        call set_rhs_cgrid(self, nx, ny, centerDx, centerDy, lat, uvel, vvel, wet)
    end subroutine reset_rhs_cgrid

    subroutine set_lhs_cgrid(self, nx, ny, phi, psi)
        ! Pack phi then psi from rank zero into the distributed initial guess.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: phi(:,:), psi(:,:)
        integer :: i, j, q
        PetscInt :: nphi

        ! Use exactly the column layout of set_mat_cgrid/get_lhsOnZero_cgrid.
        ! Only the regional native A layout includes the last psi row.
        call VecSet(self%x_local, 0.0d0, ierr)
        nphi = int(nx*ny, kind=kind(nphi))
        if (rank == 0) then
            do j=1,ny
                do i=1,nx
                    q = (i-1) + (j-1)*nx
                    call VecSetValue(self%x_local, q, dble(phi(i,j)), INSERT_VALUES, ierr)
                    if (j < ny.or.full_psi()) call VecSetValue(self%x_local, nphi+q, dble(psi(i,j)), INSERT_VALUES, ierr)
                end do
            end do
        endif
        call VecAssemblyBegin(self%x_local, ierr)
        call VecAssemblyEnd(self%x_local, ierr)
    end subroutine set_lhs_cgrid

    subroutine reset_lhs_cgrid(self, nx, ny, phi, psi)
        ! Replace the previous solution with this level's zero or interpolated starting potentials.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: phi(:,:), psi(:,:)
        call set_lhs_cgrid(self, nx, ny, phi, psi)
    end subroutine reset_lhs_cgrid

    subroutine get_lhsOnZero_cgrid(self, nx, ny, phi, psi)
        ! Gather each rank's owned entries in global column order and unpack both potentials on rank zero.
        class(linearSystemMat), intent(in) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(out) :: phi(:,:), psi(:,:)
        PetscInt :: localSize, low, high
        integer :: localSizeInt, totalSize, i, j, offset
        integer, allocatable :: recvcounts(:), displacements(:)
        real(kind=real_kind), allocatable :: localValues(:), gathered(:)
        PetscInt, allocatable :: localIndices(:)
        PetscScalar, allocatable :: localPetscValues(:)

        ! Avoid VecScatterCreateToZero, which faults with the Intel PETSc
        ! stack on KUMO for this distributed vector. VecGetArray also returns
        ! an error for the installed PETSc build, so fetch the owned entries
        ! with the supported indexed interface and copy them before MPI.
        call VecGetLocalSize(self%x_local, localSize, ierr)
        if (ierr /= 0) error stop 'VecGetLocalSize failed'
        localSizeInt = int(localSize)
        allocate(localValues(localSizeInt))
        allocate(localIndices(localSizeInt), localPetscValues(localSizeInt))
        call VecGetOwnershipRange(self%x_local, low, high, ierr)
        if (ierr /= 0) error stop 'VecGetOwnershipRange solution failed'
        do i = 1, localSizeInt
            localIndices(i) = low + i - 1
        end do
        call VecGetValues(self%x_local, localSize, localIndices, localPetscValues, ierr)
        if (ierr /= 0) error stop 'VecGetValues local solution failed'
        localValues = real(localPetscValues, kind=real_kind)

        allocate(recvcounts(size_nprocs), displacements(size_nprocs))
        call MPI_Gather(localSizeInt, 1, MPI_INTEGER, recvcounts, 1, MPI_INTEGER, &
                        MASTER, MPI_COMM_WORLD, ierr)
        if (ierr /= 0) error stop 'MPI_Gather solution sizes failed'

        displacements = 0
        if (rank == 0) then
            do i = 2, size_nprocs
                displacements(i) = displacements(i-1) + recvcounts(i-1)
            end do
            totalSize = sum(recvcounts)
            allocate(gathered(totalSize))
        else
            allocate(gathered(1))
        end if

        call MPI_Gatherv(localValues, localSizeInt, MPI_DOUBLE_PRECISION, gathered, &
                         recvcounts, displacements, MPI_DOUBLE_PRECISION, &
                         MASTER, MPI_COMM_WORLD, ierr)
        if (ierr /= 0) error stop 'MPI_Gatherv solution failed'

        if (rank == 0) then
            if (totalSize /= nx*(2*ny-merge(0,1,full_psi()))) error stop 'unexpected solution size'
            phi = 0.0_real_kind
            psi = 0.0_real_kind
            do j=1,ny
                do i=1,nx
                    phi(i,j) = gathered((i-1)+(j-1)*nx+1)
                end do
            end do
            offset = nx*ny
            do j=1,ny-merge(0,1,full_psi())
                do i=1,nx
                    psi(i,j) = gathered(offset+(i-1)+(j-1)*nx+1)
                end do
            end do
            deallocate(gathered)
        endif

        deallocate(localValues, localIndices, localPetscValues, recvcounts, displacements)
    end subroutine get_lhsOnZero_cgrid

    subroutine del_mat_cgrid(self)
        ! Free one level's PETSc objects. Only CG-based solvers allocate the normal equations.
        class(linearSystemMat), intent(inout) :: self
        call MatDestroy(self%A, ierr)
        if (self%normalA_ready) call MatDestroy(self%normalA, ierr)
        call VecDestroy(self%x_local, ierr)
        call VecDestroy(self%y_local, ierr)
        if (self%normalRhs_ready) call VecDestroy(self%normal_rhs, ierr)
        call KSPDestroy(self%ksp, ierr)
    end subroutine del_mat_cgrid

    !=======================================================================
    ! Solve either the rectangular system (LSQR) or its normal equations (CG with MG or GAMG).
    !=======================================================================
    subroutine solve_system(self, maxIter, relTol, absTol, divTol)
        ! Report the initial mismatch when verbose, then the solution norm and iteration count.

        class(linearSystemMat), intent(inout) :: self

        integer, intent(in) :: maxIter

        real(kind=real_kind), intent(in) :: relTol
        real(kind=real_kind), intent(in) :: absTol
        real(kind=real_kind), intent(in) :: divTol

        PetscReal :: rel_tol
        PetscReal :: abs_tol
        PetscReal :: div_tol
        PetscReal :: solution_norm

        PetscInt :: max_iter
        PetscInt :: its
        real(kind=dbl_kind) :: t_solve

        rel_tol = real(relTol, kind=kind(rel_tol))
        abs_tol = real(absTol, kind=kind(abs_tol))
        ! PETSc's third tolerance detects residual growth, not physical divergence.
        ! Use the standalone threshold here rather than the namelist divTol.
        div_tol = 1.0e8

        max_iter = int(maxIter, kind=kind(max_iter))

        ! Only nested iteration starts from an interpolated coarse solution.
        call KSPSetInitialGuessNonzero(self%ksp, merge(PETSC_TRUE, PETSC_FALSE, config%solver_type /= 'mg'), ierr)
        if (ierr /= 0) error stop "KSPSetInitialGuessNonzero failed"

        call KSPSetTolerances( &
            self%ksp, &
            rel_tol, abs_tol, div_tol, max_iter, &
            ierr)
        if (ierr /= 0) error stop "KSPSetTolerances failed"

        if (config%verbose) then
            ! Measure the seed against the velocity equations. This diagnostic
            ! is independent of the stopping test chosen by PETSc.
            block
                Vec :: residual
                PetscReal :: rhs_norm, seed_norm
                call VecDuplicate(self%y_local, residual, ierr)
                if (ierr /= 0) error stop "VecDuplicate seed residual failed"
                call MatMult(self%A, self%x_local, residual, ierr)
                if (ierr /= 0) error stop "MatMult seed residual failed"
                call VecAXPY(residual, -1.0d0, self%y_local, ierr)
                if (ierr /= 0) error stop "VecAXPY seed residual failed"
                call VecNorm(residual, NORM_2, seed_norm, ierr)
                if (ierr /= 0) error stop "VecNorm seed residual failed"
                call VecNorm(self%y_local, NORM_2, rhs_norm, ierr)
                if (ierr /= 0) error stop "VecNorm RHS failed"
                call VecDestroy(residual, ierr)
                if (rank == 0 .and. rhs_norm > 0) write(*,'(A,ES14.6)') &
                    'PROFILE initial ||Ax-b||/||b||: ', seed_norm/rhs_norm
            end block
        endif

        if (rank == 0) then
            if (trim(adjustl(config%solver_type)) == 'lsqr') then
                write(*,*) "Now solving the rectangular system with LSQR"
            else if (config%solver_type == 'mg') then
                write(*,*) "Now solving with CG and geometric multigrid V-cycles"
            else
                write(*,*) "Now solving the GAMG-preconditioned normal equations"
            endif
        endif

        t_solve = MPI_Wtime()
        if (trim(adjustl(config%solver_type)) == 'lsqr') then
            call KSPSolve(self%ksp, self%y_local, self%x_local, ierr)
        else
            call KSPSolve(self%ksp, self%normal_rhs, self%x_local, ierr)
        endif
        if (ierr /= 0) error stop "KSPSolve failed"

        if (self%normalA_ready .and. config%verbose) then
            ! Verify Hx = g independently of the CG recurrence. This checks
            ! the normal equations, not the velocity mismatch Ax - b.
            block
                Vec :: residual
                PetscReal :: rn, bn
                call VecDuplicate(self%normal_rhs,residual,ierr)
                if (ierr /= 0) error stop 'CG residual allocation failed'
                call MatMult(self%normalA,self%x_local,residual,ierr)
                if (ierr /= 0) error stop 'CG residual product failed'
                call VecAXPY(residual,-1.0d0,self%normal_rhs,ierr)
                if (ierr /= 0) error stop 'CG residual subtraction failed'
                call VecNorm(residual,NORM_2,rn,ierr)
                if (ierr /= 0) error stop 'CG residual norm failed'
                call VecNorm(self%normal_rhs,NORM_2,bn,ierr)
                if (ierr /= 0) error stop 'CG RHS norm failed'
                call VecDestroy(residual,ierr)
                if (rank==0.and.bn>0) write(*,'(A,ES14.6)') &
                    'PROFILE '//trim(config%solver_type)//' relative normal residual: ',rn/bn
            end block
        endif
        call VecNorm( &
            self%x_local, NORM_2, solution_norm, ierr)
        if (ierr /= 0) error stop "VecNorm failed"

        if (rank == 0) then
            call KSPGetIterationNumber(self%ksp, its, ierr)
            write(*,*) "Solution vector 2-norm:", solution_norm, " iterations=", its
            if (config%verbose) write(*,'(A,F10.3,A)') &
                'PROFILE '//trim(config%solver_type)//' solve: ', MPI_Wtime()-t_solve, ' s'
        end if

    end subroutine solve_system

end module helmHoltzDecomp
