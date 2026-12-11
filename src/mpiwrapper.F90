! Small wrapper around MPI initialization, rank discovery, and finalization.
module mpiwrapper
    use mpi
    use petscsys
    implicit none
    !include 'mpif.h'
    integer :: i_err, taskid, numtasks, numworkers, mtype,  &
        & MASTER, source, dest, FROM_MASTER, FROM_WORKER, ERRORCODE

    integer status(MPI_STATUS_SIZE)

    contains

    subroutine startMPI()
        ! Initialize PETSc once; PETSc initializes the matching MPI runtime.
        ! This avoids initializing MPI here and PETSc again later.
        call PetscInitialize(PETSC_NULL_CHARACTER, i_err)
        if (i_err /= 0) error stop "PetscInitialize failed"

        ! Record the current rank and communicator size.
        call MPI_COMM_RANK( MPI_COMM_WORLD, taskid, i_err )
        call MPI_COMM_SIZE( MPI_COMM_WORLD, numtasks, i_err )
        !print *, 'FROM INITIALIZATIIN FUNCTION numtasks =', numtasks

        MASTER = 0
        mtype = 0
        numworkers = numtasks-1
        FROM_MASTER =1
        FROM_WORKER =2
    end subroutine

    subroutine stopMPI()
        ! PETSc finalizes the MPI runtime it initialized at startup.
        call PetscFinalize(i_err)
    end subroutine

end module
