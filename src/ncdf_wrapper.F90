! Shared NetCDF error handling used by all I/O routines.
module ncdf_wrapper

    !include 'netcdf.inc'
    use netcdf
    contains

    subroutine handle_err (status, string)
        ! Print a NetCDF error and stop when an operation fails.

        implicit none

        integer status
        character(len=*) string

        write (*,*) nf90_strerror(status),': ',string
        print *, ''
        stop 'ERROR: STOPPING'

        return

    end subroutine handle_err

end module ncdf_wrapper
