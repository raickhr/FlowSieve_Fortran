! PETSc-backed linear algebra for Helmholtz potential decomposition.
module helmHoltzDecomp

#include "petsc/finclude/petscdmda.h"
#include "petsc/finclude/petscksp.h"
#include "petsc/finclude/petscsys.h"

    use kinds
    use constants
    use operators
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
    ! Distributed C-grid operator and vector assembly.
    !=======================================================================
    subroutine face_rows(self,nx,ny,dx,lat,wet,first,last,n_u)
        ! Both C-output paths use exactly the same face geometry. Exterior
        ! and dry corners have zero streamfunction; global longitude wraps.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx,ny
        real(real_kind), intent(in) :: dx(nx,ny),lat(nx,ny)
        logical, intent(in) :: wet(nx,ny)
        PetscInt, intent(in) :: first,last,n_u
        PetscInt :: row,q,i,j,ip,jp,im,jm,a,b,nu
        logical :: periodic,east
        logical, allocatable :: interior(:,:)
        real(real_kind) :: grad,rot
        type(fv_face) :: face
        periodic=config%domain_type=='global'
        nu=merge(nx,nx-1,periodic)
        allocate(interior(0:nx,0:ny))
        interior=.false.
        interior(1:nx-1,1:ny-1)=wet(:nx-1,:ny-1).and.wet(2:,:ny-1).and.wet(:nx-1,2:).and.wet(2:,2:)
        if (periodic) interior(nx,1:ny-1)=.true.
        do row=first,last-1
            east=row<n_u
            if (east) then
                i=mod(row,nu)+1; j=row/nu+merge(2,1,periodic)
                ip=mod(i,nx)+1; jp=j
                im=i; jm=j-1
            else
                q=row-n_u
                i=mod(q,nx)+1; j=q/nx+1
                ip=i; jp=j+1
                im=i-1; jm=j
                if (periodic.and.im==0) im=nx
            endif
            if (.not.(wet(i,j).and.wet(ip,jp))) cycle
            face=cgrid_face(lat(i,:),dx(i,j),j,east,nx)
            grad=face%weight/face%distance
            rot=merge(1,-1,east)*face%weight/face%length
            a=(j-1)*nx+i-1
            b=(jp-1)*nx+ip-1
            ! A pole is a single physical point. Share its phi column across
            ! meridians instead of penalizing differences between copies.
            if (periodic.and.j==1) a=0
            if (periodic.and.jp==ny) b=(ny-1)*nx
            call MatSetValue(self%A,row,a,grad,ADD_VALUES,ierr)
            call MatSetValue(self%A,row,b,-grad,ADD_VALUES,ierr)
            if (interior(i,j)) call MatSetValue(self%A,row,nx*(ny+j-1)+i-1,rot,ADD_VALUES,ierr)
            if (interior(im,jm)) call MatSetValue(self%A,row,nx*(ny+jm-1)+im-1,-rot,ADD_VALUES,ierr)
            if (ierr/=0) error stop 'C-grid face insertion failed'
        end do
    end subroutine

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
        logical :: corner,centered
        integer :: pad
        real(dbl_kind) :: x,y,w
        ! Rows and columns store phi first, then psi. The fine and coarse
        ! psi strides differ because regional correction grids omit padding.
        fs=fx-merge(1,0,regional.and..not.padded)
        cs=cx-merge(1,0,regional)
        centered=collocated_a()
        pad=merge(0,1,collocated_a())
        if (centered) then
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
                if (regional.and..not.centered.and.i==fx-1) cycle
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
            if (centered) then
                ! D0^T D0 connects points two indices apart. Coarsen each
                ! parity separately so MG can correct alternating errors.
                x=dble(i/2)*((cx-1-mod(i,2))/2)/max(1,(fx-1-mod(i,2))/2)
                y=dble(j/2)*((cy-1-mod(j,2))/2)/max(1,(fy-1-mod(j,2))/2)
            endif
            ! Regional psi is zero at perimeter corners; phi extends
            ! constantly. Global longitude wraps and phi includes both poles.
            do b=floor(y),floor(y)+1
                do a=floor(x),floor(x)+1
                    w=(1-abs(x-a))*(1-abs(y-b))
                    if (w==0) cycle
                    if (regional.and.corner.and..not.centered) then
                        if (a<0.or.a>=cs.or.b<0.or.b>=cy-1) cycle
                    endif
                    ix=merge(max(0,min(cx-1,a)),modulo(a,cx),regional)
                    iy=max(0,min(cy-1-merge(pad,0,corner),b))
                    if (centered) then
                        ix=2*a+mod(i,2)
                        iy=2*b+mod(j,2)
                    endif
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

    subroutine centered_equation(row,n_u,nx,ny,dx,dy,i,j,cols,w,factor)
        integer, intent(in) :: row,n_u,nx,ny
        real(real_kind), intent(in) :: dx(:,:),dy(:,:)
        integer, intent(out) :: i,j,cols(4)
        real(real_kind), intent(out) :: w(4),factor
        logical :: global
        global=config%domain_type=='global'
        i=mod(row,nx)+1
        j=mod(row,n_u)/nx+1
        if (global.and.(j==1.or.j==ny)) then
            ! Pin the unused polar potential slots, not the singular wind.
            cols=row
            w=[1,0,0,0]
            factor=0
            return
        endif
        call centered_row(i,j,nx,ny,global,row<n_u,dx(i,j),dy(i,j),cols,w)
        factor=sqrt(dx(i,j)*dy(i,j))
        w=w*factor
    end subroutine

    subroutine set_mat(self, nx, ny, dx, dy, lat, wet)
        ! Assemble owned velocity, pole and gauge rows once per grid level, then configure the reusable PETSc solver.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: dx(nx,ny), dy(nx,ny), lat(nx,ny)
        PetscInt :: n_u, n_v, n_rows, base_rows, n_cols, first, last, row, q, i, j
        PetscInt :: phi_ij
        real(real_kind) :: row_scale
        real(kind=dbl_kind) :: t_assembly

        logical :: regional,centered
        integer :: cols(4),k
        real(real_kind) :: w(4),factor
        logical, intent(in) :: wet(nx,ny)

        centered = collocated_a()
        if (centered.and.any(.not.wet)) error stop 'Collocated A-grid solves need land filling on a masked grid'

        regional = config%domain_type == 'regional'
        if (centered) then
            n_u=nx*ny
            n_v=nx*ny
            base_rows=n_u+n_v
        else
            n_u=merge((nx-1)*ny,nx*(ny-2),regional)
            n_v=nx*(ny-1)
            base_rows=n_u+n_v+merge(0,2*nx,regional)
        endif
        n_rows = base_rows
        n_cols = nx*ny + n_v
        if (trim(adjustl(config%solver_type)) == 'lsqr' .and. config%regularization > 0.0_real_kind) then
            n_rows = base_rows + n_cols
        endif
        t_assembly = MPI_Wtime()
        self%nx = nx
        self%ny = ny
        if (config%verbose .and. rank == 0) &
            write(*,*) 'TRACE: ',trim(config%discretization),' matrix assembly start', nx, ny, n_rows, n_cols

        call MatCreate(PETSC_COMM_WORLD, self%A, ierr)
        call MatSetSizes(self%A, PETSC_DECIDE, PETSC_DECIDE, n_rows, n_cols, ierr)
        call MatSetType(self%A, MATAIJ, ierr)
        call MatSetUp(self%A, ierr)
        call MatGetOwnershipRange(self%A, first, last, ierr)

        if (.not.centered) then
            call face_rows(self,nx,ny,dx,lat,wet,first,min(last,n_u+n_v),n_u)
            first=max(first,n_u+n_v)
        endif
        do row = first, last-1
            if (centered.and.row<n_u+n_v) then
                call centered_equation(row,n_u,nx,ny,dx,dy,i,j,cols,w,factor)
                do k=1,4
                    if (w(k)==0) cycle
                    call MatSetValue(self%A,row,cols(k),w(k),ADD_VALUES,ierr)
                    if (ierr/=0) error stop 'A-grid velocity row insertion failed'
                end do
            else if (row < base_rows-2) then
                q = row-n_u-n_v
                ! Pin unused polar copies; the last two rows fix the gauges.
                phi_ij=1+mod(q,nx-1)+(q/(nx-1))*(ny-1)*nx
                call MatSetValue(self%A,row,phi_ij,1.0d0,ADD_VALUES,ierr)
            else if (.not.regional.and.row == base_rows-2) then
                row_scale = config%pole_constraint_weight
                call MatSetValue(self%A, row, int(0,kind=kind(row)), dble(row_scale), ADD_VALUES, ierr)
            else if (.not.regional.and.row == base_rows-1) then
                row_scale = config%pole_constraint_weight
                call MatSetValue(self%A, row, int(nx*ny,kind=kind(row)), dble(row_scale), ADD_VALUES, ierr)
            else if (trim(adjustl(config%solver_type)) == 'lsqr' .and. config%regularization > 0.0_real_kind) then
                q = row - base_rows
                call MatSetValue(self%A, row, q, sqrt(dble(config%regularization)), ADD_VALUES, ierr)
            else
                error stop 'Unexpected Helmholtz matrix row'
            endif
            if (ierr /= 0) error stop 'Helmholtz matrix value insertion failed'
        end do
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
            if (regional .and. .not.centered .and. config%regularization == 0) &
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

    end subroutine set_mat

    subroutine set_rhs(self, nx, ny, centerDx, centerDy, lat, uvel, vvel, wet)
        ! Rank zero packs the requested grid layout. All ranks assemble b and, for CG, form transpose(A) b.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: centerDx(nx,ny), centerDy(nx,ny), lat(nx,ny)
        real(kind=real_kind), intent(in) :: uvel(:,:), vvel(:,:)
        real(kind=real_kind), allocatable :: u_c(:,:), v_c(:,:)
        logical, intent(in) :: wet(nx,ny)
        logical :: periodic
        PetscInt :: n_u, n_v, row, i, j, q, u_stride
        real(kind=dbl_kind) :: t_rhs
        integer :: first_u,cols(4)
        real(real_kind) :: w(4),factor,wind
        type(fv_face) :: face
        periodic = config%domain_type == 'global'
        t_rhs = MPI_Wtime()
        if (rank==0.and.collocated_a()) then
            n_u=nx*ny
            do row=0,2*n_u-1
                call centered_equation(row,n_u,nx,ny,centerDx,centerDy,i,j,cols,w,factor)
                wind=merge(uvel(i,j),vvel(i,j),row<n_u)
                call VecSetValue(self%y_local,row,factor*wind,INSERT_VALUES,ierr)
                if (ierr/=0) error stop 'A-grid velocity RHS insertion failed'
            end do
        else if (rank==0) then
            first_u=merge(2,1,periodic)
            u_stride=merge(nx,nx-1,periodic)
            n_u=u_stride*merge(ny-2,ny,periodic)
            n_v=nx*(ny-1)
            allocate(u_c(u_stride,ny),v_c(nx,ny-1))
            call input_faces(uvel,vvel,wet,u_c,v_c)
            do row=0,n_u+n_v-1
                if (row<n_u) then
                    i=mod(row,u_stride)+1; j=row/u_stride+first_u
                    if (.not.(wet(i,j).and.wet(mod(i,nx)+1,j))) cycle
                    wind=u_c(i,j)
                else
                    q=row-n_u
                    i=mod(q,nx)+1; j=q/nx+1
                    if (.not.(wet(i,j).and.wet(i,j+1))) cycle
                    wind=v_c(i,j)
                endif
                face=cgrid_face(lat(i,:),centerDx(i,j),j,row<n_u,nx)
                call VecSetValue(self%y_local,row,face%weight*wind,INSERT_VALUES,ierr)
                if (ierr/=0) error stop 'C-grid velocity RHS insertion failed'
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
    end subroutine set_rhs

    subroutine reset_rhs(self, nx, ny, centerDx, centerDy, lat, uvel, vvel, wet)
        ! Clear all rows, including constraints without data, before loading the next field.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: centerDx(nx,ny), centerDy(nx,ny), lat(nx,ny)
        real(kind=real_kind), intent(in) :: uvel(:,:), vvel(:,:)
        logical, intent(in) :: wet(nx,ny)
        call VecSet(self%y_local, 0.0d0, ierr)
        call set_rhs(self, nx, ny, centerDx, centerDy, lat, uvel, vvel, wet)
    end subroutine reset_rhs

    subroutine set_lhs(self, nx, ny, phi, psi)
        ! Pack phi then psi from rank zero into the distributed initial guess.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: phi(:,:), psi(:,:)
        integer :: i, j, q
        PetscInt :: nphi

        ! Use exactly the column layout of set_mat/get_lhsOnZero.
        ! Only the collocated A layout includes the last psi row.
        call VecSet(self%x_local, 0.0d0, ierr)
        nphi = int(nx*ny, kind=kind(nphi))
        if (rank == 0) then
            do j=1,ny
                do i=1,nx
                    q = (i-1) + (j-1)*nx
                    call VecSetValue(self%x_local, q, dble(phi(i,j)), INSERT_VALUES, ierr)
                    if (j < ny.or.collocated_a()) call VecSetValue(self%x_local, nphi+q, dble(psi(i,j)), INSERT_VALUES, ierr)
                end do
            end do
        endif
        call VecAssemblyBegin(self%x_local, ierr)
        call VecAssemblyEnd(self%x_local, ierr)
    end subroutine set_lhs

    subroutine reset_lhs(self, nx, ny, phi, psi)
        ! Replace the previous solution with this level's zero or interpolated starting potentials.
        class(linearSystemMat), intent(inout) :: self
        integer, intent(in) :: nx, ny
        real(kind=real_kind), intent(in) :: phi(:,:), psi(:,:)
        call set_lhs(self, nx, ny, phi, psi)
    end subroutine reset_lhs

    subroutine get_lhsOnZero(self, nx, ny, phi, psi)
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
            if (totalSize /= nx*(2*ny-merge(0,1,collocated_a()))) error stop 'unexpected solution size'
            phi = 0.0_real_kind
            psi = 0.0_real_kind
            do j=1,ny
                do i=1,nx
                    phi(i,j) = gathered((i-1)+(j-1)*nx+1)
                end do
            end do
            if (.not.collocated_a().and.config%domain_type=='global') then
                phi(:,1)=phi(1,1)
                phi(:,ny)=phi(1,ny)
            endif
            offset = nx*ny
            do j=1,ny-merge(0,1,collocated_a())
                do i=1,nx
                    psi(i,j) = gathered(offset+(i-1)+(j-1)*nx+1)
                end do
            end do
            deallocate(gathered)
        endif

        deallocate(localValues, localIndices, localPetscValues, recvcounts, displacements)
    end subroutine get_lhsOnZero

    subroutine del_mat(self)
        ! Free one level's PETSc objects. Only CG-based solvers allocate the normal equations.
        class(linearSystemMat), intent(inout) :: self
        call MatDestroy(self%A, ierr)
        if (self%normalA_ready) call MatDestroy(self%normalA, ierr)
        call VecDestroy(self%x_local, ierr)
        call VecDestroy(self%y_local, ierr)
        if (self%normalRhs_ready) call VecDestroy(self%normal_rhs, ierr)
        call KSPDestroy(self%ksp, ierr)
    end subroutine del_mat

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
