! PETSc-backed linear algebra for Helmholtz potential decomposition.
module helmHoltzDecomp

#include "petsc/finclude/petscdmda.h"
#include "petsc/finclude/petscksp.h"
#include "petsc/finclude/petscsys.h"

    use kinds
    use operators

    use petscsys
    use petscmpi
    use petscksp
    use petscdmda

    implicit none

    type :: linearSystemMat
        Mat :: A

        Vec :: x_globalOnZero
        Vec :: x_local
        Vec :: y_globalOnZero
        Vec :: y_local

        integer :: nx
        integer :: ny

    contains

        procedure :: setMat   => set_mat
        procedure :: delMat   => del_mat

        procedure :: setLHS   => set_lhs
        procedure :: setRHS   => set_rhs

        procedure :: resetLHS => reset_lhs
        procedure :: resetRHS => reset_rhs

        procedure :: getSol   => get_lhsOnZero
        procedure :: solve    => solve_system

    end type linearSystemMat

    PetscMPIInt    :: rank
    PetscMPIInt    :: size_nprocs
    PetscErrorCode :: ierr

    class(linearSystemMat), allocatable :: multiGridMats(:)

contains

    !=======================================================================
    ! Initialize PETSc and determine MPI rank and communicator size.
    !=======================================================================
    subroutine initPETSC()

        call PetscInitialize(PETSC_NULL_CHARACTER, ierr)
        if (ierr /= 0) error stop "PetscInitialize failed"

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
    ! Construct the rectangular Helmholtz-decomposition matrix.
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
    subroutine set_mat(self, nx, ny, dx, dy)

        class(linearSystemMat), intent(inout) :: self

        integer, intent(in) :: nx
        integer, intent(in) :: ny

        real(kind=real_kind), intent(in) :: dx(nx, ny)
        real(kind=real_kind), intent(in) :: dy(nx, ny)

        integer, allocatable :: relPosX(:)
        integer, allocatable :: relPosY(:)

        real(kind=real_kind), allocatable :: fdXCoeffs(:)
        real(kind=real_kind), allocatable :: fdYCoeffs(:)

        integer :: schemeX
        integer :: schemeY
        integer :: ncoeffsX
        integer :: ncoeffsY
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
            write(*,*) "Matrix size:", 4 * mx * my, "x", 2 * mx * my
        end if

        call MatCreate(PETSC_COMM_WORLD, self%A, ierr)
        if (ierr /= 0) error stop "MatCreate failed"

        call MatSetSizes( &
            self%A, &
            PETSC_DECIDE, PETSC_DECIDE, &
            4 * mx * my, 2 * mx * my, &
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

                ncoeffsX = size(fdXCoeffs)
                ncoeffsY = size(fdYCoeffs)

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

            end if

        end do

        call MatAssemblyBegin(self%A, MAT_FINAL_ASSEMBLY, ierr)
        if (ierr /= 0) error stop "MatAssemblyBegin failed"

        call MatAssemblyEnd(self%A, MAT_FINAL_ASSEMBLY, ierr)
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
    subroutine set_rhs(self, nx, ny, centerDx, centerDy, uvel, vvel)
        ! Assemble the distributed right-hand-side vector from velocity data.

        class(linearSystemMat), intent(inout) :: self

        integer, intent(in) :: nx
        integer, intent(in) :: ny

        real(kind=real_kind), intent(in) :: centerDx(nx, ny)
        real(kind=real_kind), intent(in) :: centerDy(nx, ny)

        real(kind=real_kind), intent(in) :: uvel(:, :)
        real(kind=real_kind), intent(in) :: vvel(:, :)

        real(kind=real_kind), allocatable :: divU(:, :)
        real(kind=real_kind), allocatable :: curlU(:, :)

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
            PETSC_DECIDE, 4 * mx * my, ierr)
        if (ierr /= 0) error stop "VecSetSizes failed for y_globalOnZero"

        call VecSetFromOptions(self%y_globalOnZero, ierr)
        if (ierr /= 0) error stop "VecSetFromOptions failed"

        call VecSet(self%y_globalOnZero, zero, ierr)
        if (ierr /= 0) error stop "VecSet failed for y_globalOnZero"

        if (rank == 0) then

            allocate(divU(nx, ny))
            allocate(curlU(nx, ny))

            call calcHozDivVertCurlFD( &
                uvel, vvel, centerDx, centerDy, divU, curlU)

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

                val = -divU(i + 1, j + 1)

                call VecSetValue( &
                    self%y_globalOnZero, &
                    Ii + 2 * mx * my, val, &
                    INSERT_VALUES, ierr)

                val = -curlU(i + 1, j + 1)

                call VecSetValue( &
                    self%y_globalOnZero, &
                    Ii + 3 * mx * my, val, &
                    INSERT_VALUES, ierr)

            end do

            deallocate(divU)
            deallocate(curlU)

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
            self%y_local, PETSC_DECIDE, 4 * mx * my, ierr)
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
    subroutine reset_rhs(self, nx, ny, centerDx, centerDy, uvel, vvel)
        ! Replace the right-hand side for a reused linear system.

        class(linearSystemMat), intent(inout) :: self

        integer, intent(in) :: nx
        integer, intent(in) :: ny

        real(kind=real_kind), intent(in) :: centerDx(nx, ny)
        real(kind=real_kind), intent(in) :: centerDy(nx, ny)

        real(kind=real_kind), intent(in) :: uvel(:, :)
        real(kind=real_kind), intent(in) :: vvel(:, :)

        real(kind=real_kind), allocatable :: divU(:, :)
        real(kind=real_kind), allocatable :: curlU(:, :)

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

            allocate(divU(nx, ny))
            allocate(curlU(nx, ny))

            call calcHozDivVertCurlFD( &
                uvel, vvel, centerDx, centerDy, divU, curlU)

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

                val = -divU(i + 1, j + 1)

                call VecSetValue( &
                    self%y_globalOnZero, &
                    Ii + 2 * mx * my, val, &
                    INSERT_VALUES, ierr)

                val = -curlU(i + 1, j + 1)

                call VecSetValue( &
                    self%y_globalOnZero, &
                    Ii + 3 * mx * my, val, &
                    INSERT_VALUES, ierr)

            end do

            deallocate(divU)
            deallocate(curlU)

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
    ! Form and solve the normal equations
    !
    !     A^H A x = A^H y
    !
    ! using the conjugate-gradient method.
    !=======================================================================
    subroutine solve_system(self, maxIter, relTol, absTol, divTol)
        ! Solve the normal equations with PETSc and check the residual norm.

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

        Mat :: N
        Vec :: Ay
        KSP :: ksp

        rel_tol = real(relTol, kind=kind(rel_tol))
        abs_tol = real(absTol, kind=kind(abs_tol))
        div_tol = real(divTol, kind=kind(div_tol))

        max_iter = int(maxIter, kind=kind(max_iter))

        ! Form the normal-equation operator:
        !
        !     N = A^H A.
        call MatCreateNormalHermitian(self%A, N, ierr)
        if (ierr /= 0) error stop "MatCreateNormalHermitian failed"

        ! Create the normal-equation right-hand-side vector.
        call VecDuplicate(self%x_local, Ay, ierr)
        if (ierr /= 0) error stop "VecDuplicate failed for Ay"

        ! Form:
        !
        !     Ay = A^H y.
        call MatMultHermitianTranspose( &
            self%A, self%y_local, Ay, ierr)
        if (ierr /= 0) then
            error stop "MatMultHermitianTranspose failed"
        end if

        ! Create a KSP solver for:
        !
        !     A^H A x = A^H y.
        call KSPCreate(PETSC_COMM_WORLD, ksp, ierr)
        if (ierr /= 0) error stop "KSPCreate failed"

        call KSPSetOperators(ksp, N, N, ierr)
        if (ierr /= 0) error stop "KSPSetOperators failed"

        ! Solve the normal equations using conjugate gradient.
        call KSPSetType(ksp, KSPCG, ierr)
        if (ierr /= 0) error stop "KSPSetType failed"

        ! Use the values already stored in self%x_local as the initial guess.
        call KSPSetInitialGuessNonzero(ksp, PETSC_TRUE, ierr)
        if (ierr /= 0) then
            error stop "KSPSetInitialGuessNonzero failed"
        end if

        call KSPSetTolerances( &
            ksp, &
            rel_tol, abs_tol, div_tol, max_iter, &
            ierr)
        if (ierr /= 0) error stop "KSPSetTolerances failed"

        ! Allow command-line PETSc options to override the settings above.
        call KSPSetFromOptions(ksp, ierr)
        if (ierr /= 0) error stop "KSPSetFromOptions failed"

        if (rank == 0) then
            write(*,*) "Now solving the normal equations"
        end if

        call KSPSolve(ksp, Ay, self%x_local, ierr)
        if (ierr /= 0) error stop "KSPSolve failed"

        call VecNorm( &
            self%x_local, NORM_2, solution_norm, ierr)
        if (ierr /= 0) error stop "VecNorm failed"

        if (rank == 0) then
            write(*,*) "Solution vector 2-norm:", solution_norm
        end if

        call VecDestroy(Ay, ierr)
        call MatDestroy(N, ierr)
        call KSPDestroy(ksp, ierr)

    end subroutine solve_system

end module helmHoltzDecomp
