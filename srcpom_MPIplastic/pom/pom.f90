! pom.f90

!! ===================================================================
!! MAIN PROGRAM: POM-IBM PLASTIC SIMULATOR
!! ===================================================================
!! This is the main program for the Princeton Ocean Model (POM) extended with
!! IBM (Individual-Based Model) capabilities for simulating marine plastic pollution
!! transport in the Mediterranean Sea.
!!
!! The program:
!! 1. Initializes the MPI parallel environment
!! 2. Reads model configuration, grid, and initial conditions
!! 3. Runs the main simulation loop with Lagrangian particle tracking
!! 4. Outputs results and terminates MPI
!!
!! Key features:
!! - Parallel execution using MPI
!! - Lagrangian particle tracking for plastic transport
!! - Hydrodynamic coupling with POM
!! - Support for both microplastic and macroplastic simulation
!! - Time-varying atmospheric forcing and river inputs
!!
!! @author George Triantafyllou, Kostas Tsiaras (HCMR)
!! @version 1.0
!! @date 2024

! main program

    program pom
!! Main program for POM-IBM plastic pollution simulator
!! 
!! This program orchestrates the entire simulation workflow:
!! 1. Initializes MPI parallel environment and model components
!! 2. Executes the main time-stepping loop with Lagrangian particle tracking
!! 3. Handles output and restart file generation
!! 4. Manages simulation timing and termination
!!
!! The simulation integrates hydrodynamic transport (POM) with Lagrangian
!! particle tracking (IBM) to model plastic pollution dispersion in the
!! Mediterranean Sea, including both microplastics and macroplastics.
!!
!! @note This is the entry point for the plastic pollution simulation
!! @see initialize, advance, finalize_mpi
    implicit none
    include 'pom.h'
    integer :: date_time(8)
    character(10) :: tmp(3)

    call date_and_time(tmp(1),tmp(2),tmp(3),date_time)

!! Initialize model components including MPI, grid, hydrodynamics, and IBM particles
    call initialize

    write(*,*)'OK initialize'
!! Main simulation loop: advance model for each time step
    do iint=1,iend
        call advance ! advance model
    end do

!! Final step: print computing time and simulation statistics
    if(my_task == master_task) then
        write (*,'(/a,i4.4,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a,i2.2)') &
        'Initial date and time: ', &
        date_time(1),'/',date_time(2),'/',date_time(3),'  ', &
        date_time(5),':',date_time(6),':',date_time(7)
        call date_and_time(tmp(1),tmp(2),tmp(3),date_time)
        write (*,'(a,i4.4,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a,i2.2)') &
        'Final date and time:   ', &
        date_time(1),'/',date_time(2),'/',date_time(3),'  ', &
        date_time(5),':',date_time(6),':',date_time(7)
        write (*,'(/a/)') 'POM terminated successfully '
    end if

!! Clean up MPI environment and terminate program
    call finalize_mpi

    stop
    END PROGRAM
