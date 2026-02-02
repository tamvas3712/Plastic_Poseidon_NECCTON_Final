#ifdef ERSEM
!***********************************************************************
!*  FILE:  pel.for                                                    **
!*  modified   J Blackford                                            **
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************



    SUBROUTINE SUBPEL
!!   This routine provides the model of the pelagic system and is        .
!!   concerned with the dynamics of the following state variables :      .
!!                                                                       .
!!       R1 = Dissolved Labile Organic Carbon                            .
!!       R6 = Pelagic Detritus                                           .
!!       P1 = Pelagic Diatoms                                            .
!!       P2 = Pelagic Flagellates                                        .
!!       P3 = Pelagic Picophytoplankton                                  .
!!       P4 = Pelagic Inedibles                                          .
!!       Z4 = Omnivorous Mesozooplankton                                 .
!!       Z5 = Pelagic Microzooplankton (20-200 micron)                   .
!!       Z6 = Heterotrophic flagellates                                  .
!!       B1 = Pelagic Bacteria                                           .
!!       N1 = Phosphate (inorganic, dissolved)                           .
!!       N3 = Nitrate                                                    .
!!       N4 = Ammonium                                                   .
!!       N5 = Reactive silicate (dissolved)                              .
!!       O2 = Oxygen                                                     .
!!       O3 = CO2                                                        .
!                                                                      .
!!   Structure :                                                         .
!                                                                      .
!!       DO { for each compartment }                                     .
!!         Calculate nutrient carbon ratios in state variables           .
!!         Calculate oxygen saturation*                                  .
!!         CALL biological modules*                                      .
!!         CALL oxygen / co2 balance module                              .
!!         Calculate sedimentation and budget variables                  .
!!       END DO                                                          .
!                                                                      .
!      * the code for these modules is held in separate files          .
!                                                                      .
!.......................................................................

    implicit none
    include 'pel.fcm'
    include 'sesame.fcm'
    integer :: I
    REAL :: pic(N_COMP)
!     REAL n3nprod(N_COMP), n4nprod(N_COMP), fratio(N_COMP)

!..Here the actual simulation for each compartment starts...............

    DO I = 1,N_COMP
    !        I = ICOM(J)

    !..calculate nutrient : carbon ratios for organic state variables.......

    !..for pelagic detritus
        IF (stvar(R6c,I) > Zero$ ) THEN
            qpR6c(I) = stvar(R6p,I)/stvar(R6c,I)
            qnR6c(I) = stvar(R6n,I)/stvar(R6c,I)
            qsR6c(I) = stvar(R6s,I)/stvar(R6c,I)
        ELSE
            qpR6c(I) = 0.0
            qnR6c(I) = 0.0
            qsR6c(I) = 0.0
        ENDIF

    !..for microzooplankton
        IF (stvar(Z5c,I) > Zero$ ) THEN
            qpZ5c(I) = stvar(Z5p,I)/stvar(Z5c,I)
            qnZ5c(I) = stvar(Z5n,I)/stvar(Z5c,I)
        ELSE
            qpZ5c(I) = 0.0
            qnZ5c(I) = 0.0
        ENDIF

    !..for heteroflagellates
        IF (stvar(Z6c,I) > Zero$ ) THEN
            qpZ6c(I) = stvar(Z6p,I)/stvar(Z6c,I)
            qnZ6c(I) = stvar(Z6n,I)/stvar(Z6c,I)
        ELSE
            qpZ6c(I) = 0.0
            qnZ6c(I) = 0.0
        ENDIF


    !..for diatoms
        IF (stvar(P1c,I) > Zero$ ) THEN
            qpP1c(I) = stvar(P1p,I)/stvar(P1c,I)
            qnP1c(I) = stvar(P1n,I)/stvar(P1c,I)
            qsP1c(I) = stvar(P1s,I)/stvar(P1c,I)
        ELSE
            qpP1c(I) = 0.0
            qnP1c(I) = 0.0
            qsP1c(I) = 0.0
        ENDIF

    !..for flagellate phytoplankton
        IF (stvar(P2c,I) > Zero$ ) THEN
            qpP2c(I) = stvar(P2p,I)/stvar(P2c,I)
            qnP2c(I) = stvar(P2n,I)/stvar(P2c,I)
        ELSE
            qpP2c(I) = 0.0
            qnP2c(I) = 0.0
        ENDIF

    !..for picophytoplankton
        IF (stvar(P3c,I) > Zero$ ) THEN
            qpP3c(I) = stvar(P3p,I)/stvar(P3c,I)
            qnP3c(I) = stvar(P3n,I)/stvar(P3c,I)
        ELSE
            qpP3c(I) = 0.0
            qnP3c(I) = 0.0
        ENDIF

    !..for dino flagellates
        IF (stvar(P4c,I) > Zero$ ) THEN
            qpP4c(I) = stvar(P4p,I)/stvar(P4c,I)
            qnP4c(I) = stvar(P4n,I)/stvar(P4c,I)
        ELSE
            qpP4c(I) = 0.0
            qnP4c(I) = 0.0
        ENDIF

    !..for pelagic bacteria
        IF (stvar(B1c,I) > Zero$ ) THEN
            qpB1c(I) = stvar(B1p,I)/stvar(B1c,I)
            qnB1c(I) = stvar(B1n,I)/stvar(B1c,I)
        ELSE
            qpB1c(I) = 0.0
            qnB1c(I) = 0.0
        ENDIF



    !..The relative oxygen saturation is calculated.........................
        eO2mO2 = MIN(1.,stvar(O2o,I)/OSAT(I))

    !..Derive aggregated variables for output...............................

    !..Total phytoplankton biomass in mgC/m3
        PIc(I) = stvar(P1c,I)+stvar(P2c,I)+stvar(P3c,I)+stvar(P4c,I)


    !..phytoplankton biomass expressed as chl-a (mg/m3)
        CHL(I) = stvar(P1c,I)/uhP1c$ + stvar(P2c,I)/uhP2c$ &
        + stvar(P3c,I)/uhP3c$ + stvar(P4c,I)/uhP4c$
             
    !..call biological and associated modules...............................
        CALL Irradiance(I)
        CALL Nutlim(I)
        IF (ISWP1$ == 1) CALL Phyt1(I)
        IF (ISWP2$ == 1) CALL Phyt2(I)
        IF (ISWP3$ == 1) CALL Phyt3(I)
        IF (ISWP4$ == 1) CALL Phyt4(I)
        IF (ISWZ6$ == 1) CALL Heteroflag(I)
        IF (ISWZ5$ == 1) CALL Microzoop(I)
        IF (ISWZ4$ == 1) CALL Mesozoop(I)
        IF (ISWB1$ == 1) CALL Pelbac(I)

        CALL Gasdyn(I)

    !..net production

        netpp(I) = netP1(I) + netP2(I) + netP3(I) + netP4(I)


    !..Sedimentation........................................................

        SDvar(R6c,I) = rR6m$
        SDvar(R6p,I) = rR6m$
        SDvar(R6n,I) = rR6m$
        SDvar(R6s,I) = rR6m$

        SDvar(P1c,I) = SDvar(P1c,I)+rP1m$
        SDvar(P1p,I) = SDvar(P1p,I)+rP1m$
        SDvar(P1n,I) = SDvar(P1n,I)+rP1m$
        SDvar(P1s,I) = SDvar(P1s,I)+rP1m$

        SDvar(P2c,I) = SDvar(P2c,I)+rP2m$
        SDvar(P2p,I) = SDvar(P2p,I)+rP2m$
        SDvar(P2n,I) = SDvar(P2n,I)+rP2m$

        SDvar(P3c,I) = SDvar(P3c,I)+rP3m$
        SDvar(P3p,I) = SDvar(P3p,I)+rP3m$
        SDvar(P3n,I) = SDvar(P3n,I)+rP3m$

        SDvar(P4c,I) = SDvar(P4c,I)+rP4m$
        SDvar(P4p,I) = SDvar(P4p,I)+rP4m$
        SDvar(P4n,I) = SDvar(P4n,I)+rP4m$

    !..calculate budget variables...........................................


    END DO

    RETURN
    END SUBROUTINE SUBPEL



#else
    subroutine pel
    return
    end subroutine pel
#endif

