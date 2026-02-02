subroutine advance
!! ===================================================================
!! ADVANCE MODEL ONE TIME STEP
!! ===================================================================
!! This subroutine advances the POM-IBM plastic simulation by one time step.
!! It orchestrates the main simulation components including:
!! 1. Time management and synchronization
!! 2. Hydrodynamic field updates with interpolation
!! 3. Wind and wave forcing (if enabled)
!! 4. Lagrangian particle tracking and transport
!! 5. Output and restart file generation
!!
!! The advance routine is the core of the time-stepping loop and integrates
!! all physical processes affecting plastic transport in the Mediterranean Sea.
!!
!! @note Called at each time step in the main simulation loop
!! @see pom, update_hydro, windwave, lagr_move, write_ibmrestart_pnetcdf
!! @param None - uses global variables from pom.h
!! @return None - updates global state variables
    implicit none
    include 'pom.h'
    real :: delt,dti_fish
    integer :: n,i
!! Get current simulation time and update time-dependent parameters
    call get_time

!! Update hydrodynamic fields (currents, temperature, salinity) using time interpolation
    call update_hydro
    write(*,*)'update_hydro'
#ifdef drift
!! Apply wind and wave forcing for particle transport (if drift option enabled)
    call windwave
    write(*,*)'windwave'
#endif

!! Advance Lagrangian particles (plastic pollution) using hydrodynamic fields
   call lagr_move(dti) !lagrangian model 

   !write(*,*)'DEBUG, in advance.F90, nsi=',nsi
!! Generate output and restart files at specified intervals
    if(mod(iint,irestart) == 0)then
        call write_ibmrestart_pnetcdf !write ibm output (netcdf)
        call totfish(1)               !write diagnostics on output     
        write(*,*)'writeibm'
    endif

    return
end subroutine advance

