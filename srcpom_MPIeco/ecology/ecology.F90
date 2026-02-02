#ifdef ERSEM
    subroutine ecology
!! Main subroutine for ecology 
    include 'pom.h'

!..initialise integration paprameters

    real :: dt_fish
    integer :: fishsteps

!..timestep for ecology(should be identical to DTIE internal mode, in days)
!..ecosteps: How often to solve the ecology in relation with the physics
    delt = dti/86400.


! start loop


!..calculate advection and vertical diffusion fluxes (calls river inputs and boundary conditions)
    CALL transport

!..calculate PAR and light attenuation
    CALL calculate_forcing_functions(time)

!..call biological routines

    CALL ox_dynamics  !oxygen
    CALL subpel   !pelagic ERSEM variables 
    CALL calc_sedimentation(delt)  
    CALL subben  !benthic ERSEM variables

!.. call fish
!        IF ( iswFISH$ .EQ. 1 ) THEN
!           dt_fish=1200.    ! 1hour
!           fishsteps=dt_fish/dti
!           write(*,*)'TEST-IINT',fishsteps,mod(iint,fishsteps)
!          if(mod(iint-1,fishsteps).eq.0)then
!           CALL ersem_fish(iyr,dt_fish)
!           call lagr_move(dt_fish)
!          endif

!..calculate sources and
!..integrate fluxes from source equations using a variable time step (?)
          
    CALL integration(delt)
!..reset source terms, fluxes and derived variables to zero

    CALL set_fluxes_to_zero

    return

    end subroutine ecology

#else
    subroutine ecology
    return
    end subroutine ecology
#endif
