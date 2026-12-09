! Small wrapper around MPI initialization, rank discovery, and finalization.
module mpiwrapper
    use mpi
    implicit none
    !include 'mpif.h'
    integer :: i_err, taskid, numtasks, numworkers, mtype,  &
        & MASTER, source, dest, FROM_MASTER, FROM_WORKER, ERRORCODE

    integer status(MPI_STATUS_SIZE)

    contains

    subroutine startMPI()
        ! Initialize MPI and record the current rank and communicator size.
        call MPI_INIT( i_err )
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
        ! Finalize the MPI runtime after all ranks finish processing.
        call MPI_FINALIZE(i_err)
    end subroutine

end module
