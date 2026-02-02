#ifdef ERSEM
!***********************************************************************
!* FILE:  ben_bac.for        The benthic bacterial modules            **
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************

    SUBROUTINE Aerobic_Bacteria(I)
!!   This routine treats the processes mediated by Aerobic bacteria H1
!!   These can be categorised into:
!!        Uptake (and resulting excretion etc.)
!!        Respiration
!!        Mortality
!!   Three subroutines set the source terms for these three processes
!!   taking the process fluxes as input.
!!  
!!   Input and output is via the sesame common block.
!!   Local variable names:
!! 	limitation factor due to temperature (0.0-1.0)......eT
!!        limitation factor due to oxygen.....................eOx
!!        density dependant rate factor.......................Limit
!!        limitation factor due to nutrients..................eN
!!        flux from AA to BB with composition x...............fAABBx
!!        pseudo source terms for nutrient content (np).......SH1x

!  NOTES:

!  Detritus with high nutrient content preferred:
!  Composition of decomposed detritus is "richer" than Q6

!  Slow degradation - independent of composition of Q6:
!  Fast degradation - dependent on nutrient content of Q6:
!  Fast degradation of Q1

!.......................................................................

!..definitions..........................................................


    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    INCLUDE 'ben_records.fcm'
    integer :: I
!       INTEGER  I

    REAL ::     eT, eTq, eOx, eMM, eN, eramp, SH1n, SH1p, Limit, &
    qnAQ7c, qpAQ7c, AQ7c, fQ7H1c, &
    qnAQ6c, qpAQ6c, AQ6c, fQ6H1c, fQ1H1c, fQIH1c, &
    fQ7H1n, fQ7H1p, &
    fQ6H1n, fQ6H1p, fQ1H1n, fQ1H1p, &
    fK4H1n, fK1H1p, fH1G3c, fH1QIc, fH1Q6c, fH1Q1c

!..This routine is defined in bennut_nioz.F!............................
!  It calculates which part of the nutrients is in solution and is
!  "seen" by the bacteria

    REAL :: calculate_adsorption
    EXTERNAL calculate_adsorption


!..set up pseudo source terms for nutrient content......................

    SH1n = Srvar(H1c,I) * qnHIc$
    SH1p = Srvar(H1c,I) * qpHIc$

!..initialise net flux into Q6 calculation..............................

    CALL Init_cnps_flux ( fH1Q6, Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )
    CALL Init_cnps_flux ( fH1Q7, Srvar(Q7c,I), Srvar(Q7n,I), &
    Srvar(Q7p,I), 0.0 )

!..calculate available detritus.........................................

    CALL AvQ6( I, 0.0, stvar(D1m,I), AQ6c, qnAQ6c, qpAQ6c )
    CALL AvQ7( I, 0.0, stvar(D1m,I), AQ7c, qnAQ7c, qpAQ7c )

!..calculate limitation factors.........................................

    eT   = eTq(ETW(I), q10H1$)
    eOx  = eMM(stvar(D1m,I), ddH1$)
    eN   = eramp(qnAQ6c, qnHIc$) * eramp(qpAQ6c, qpHIc$)

!..calculate uptake fluxes..............................................

    Limit = eT * eOX * stvar(H1c,I)

    fQ7H1c = ( suQ7H1$ * AQ7c   * Limit )
    fQ6H1c = ( suQ6fH1$ * AQ6c   * Limit * eN ) &
    + ( suQ6sH1$ * AQ6c   * Limit )
    fQ1H1c = suQ1H1$  * stvar(Q1c,I) * Limit
    fQIH1c = fQ7h1c + fQ6H1c + fQ1H1c

    fQ7H1n = fQ7H1c * qnAQ7c
    fQ7H1p = fQ7H1c * qpAQ7c
    fQ6H1n = fQ6H1c * qnAQ6c * puincH1$
    fQ6H1p = fQ6H1c * qpAQ6c * puincH1$

    IF (stvar(Q1c,I) > 1.0E-6) THEN
        fQ1H1n = fQ1H1c * stvar(Q1n,I) / stvar(Q1c,I)
        fQ1H1p = fQ1H1c * stvar(Q1p,I) / stvar(Q1c,I)
    ELSE
        fQ1H1n = 0.0
        fQ1H1p = 0.0
    ENDIF

!..and nutrient uptake..................................................

    fK4H1n = fQIH1c * qnHIc$
    fK4H1n = fK4H1n * &
    eMM( stvar(K4n,i)/ &
    calculate_adsorption(4, I, 0.0, stvar(D1m,I)), &
    fK4H1n)
    fK1H1p = fQIH1c * qpHIc$
    fK1H1p = fK1H1p * &
    eMM( stvar(K1p,i)/ &
    calculate_adsorption(1, I, 0.0, stvar(D1m,I)), &
    fK1H1p)

!..calculate the source terms as a result of feeding activity...........

    CALL B_uptake(I, fQ7H1c, fQ7H1n, fQ7H1p, &
    fQ6H1c, fQ6H1n, fQ6H1p, fQ1H1c, fQ1H1n, fQ1H1p, &
    pue6H1Q1$, pue7H1Q1$,fK4H1n, fK1H1p, &
    Srvar(H1c,I), SH1n, SH1p, Srvar(K4n,I), &
    Srvar(K1p,I))
          
!..calculate respiration as rest respiration plus activity respiration..

    fH1G3c = fQIH1c * purH1$ + srH1$ * stvar(H1c,I) * eT

    CALL Respiration_fixed( I, fH1G3c, Srvar(H1c,I) )

!..calculate mortality..................................................

    fH1QIc = sdH1$ * ( 1.0 - eOx ) * stvar(H1c,I)
    fH1Q6c = fH1QIc * (1.0 - pdH1Q1$)
    fH1Q1c = fH1QIc * pdH1Q1$

    CALL Mortality(I, fH1Q6c, fH1Q1c, &
    Srvar(H1c,I), SH1n, SH1p, qnHIc$, qpHIc$)


!..adjust cnp excretion to maintain fixed ratio.........................


    CALL Adjust_fixed_nutrients ( Srvar(H1c,I), SH1n, SH1p, qnHIc$, &
    qpHIc$, Srvar(K4n,I), Srvar(K1p,I), Srvar(Q6c,I) )

!..calculate net flux into Q6...........................................

    CALL Calc_cnps_flux ( fH1Q6, Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )
    CALL Calc_cnps_flux ( fH1Q7, Srvar(Q7c,I), Srvar(Q7n,I), &
    Srvar(Q7p,I), 0.0 )

    RETURN
    end SUBROUTINE Aerobic_Bacteria

    SUBROUTINE Anaerobic_Bacteria(I)
!!   This routine treats the processes mediated by Anaerobic bacteria H2
!!   These can be categorised into:
!!        Uptake (and resulting excretion etc.)
!!        Respiration
!!        Mortality
!!   Three subroutines set the source terms for these three processes
!!   taking the process fluxes as input.
!!   Input and output is via the sesame common block.
!!   Local variable names:
!!	limitation factor due to temperature (0.0-1.0)......eT
!!        limitation factor due to oxygen.....................eOx
!!        limitation factor due to nutrients..................eN
!!        density dependant rate factor.......................Limit
!!        flux from AA to BB with composition x...............fAABBx
!!        pseudo source terms for nutrient content (np).......SH2x

!  NOTES:

!  Detritus with high nutrient content preferred:
!  Composition of decomposed detritus is "richer" than Q6

!  Slow degradation - independent of composition of Q6:
!  Fast degradation - dependent on nutrient content of Q6:

!  This model is a very close copy of the model produced by Oldenburg,
!  which is labelled as being in a developmental stage.

!.......................................................................

! NOTE CHECK EXCRETION TO K11/14

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    INCLUDE 'ben_records.fcm'
    integer :: I
!       INTEGER  I

    REAL ::     eT, eTq, eOx, eMM, eN, eramp, SH2n, SH2p, Limit, &
    qnAQ7c, qpAQ7c, AQ7c, fQ7H2c, &
    qnAQ6c, qpAQ6c, AQ6c, fQ6H2c, fQ1H2c, fQIH2c, &
    fQ7H2n, fQ7H2p, fQ6H2n, fQ6H2p, fQ1H2n, fQ1H2p, &
    fK14H2n, fK11H2p, fH2G3c, fH2QIc, fH2Q6c, fH2Q1c, &
    pueH2Q1$, pdH2Q1$, s

!..This routine is defined in bennut_nioz.F!............................
!  It calculates which part of the nutrients is in solution and is
!  "seen" by the bacteria
    REAL :: calculate_adsorption
    EXTERNAL calculate_adsorption

!..set up pseudo source terms for nutrient content......................

    SH2n = Srvar(H2c,I) * qnHIc$
    SH2p = Srvar(H2c,I) * qpHIc$

!..initialise net flux into Q6 calculation..............................

    CALL Init_cnps_flux ( gQ6H2, &
    0.0, 0.0, 0.0, 0.0 )
    CALL Init_cnps_flux ( gQ7H2, &
    0.0, 0.0, 0.0, 0.0 )
    CALL Init_cnps_flux ( fH2Q6, &
    Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )
    CALL Init_cnps_flux ( fH2Q7, &
    Srvar(Q7c,I), Srvar(Q7n,I), &
    Srvar(Q7p,I), 0.0 )

!..calculate available detritus.........................................

    CALL AvQ6( I, stvar(D1m,I), d_tot$, AQ6c, qnAQ6c, qpAQ6c )
    CALL AvQ7( I, stvar(D1m,I), d_tot$, AQ7c, qnAQ7c, qpAQ7c )

!..calculate limitation factors.........................................

    eT   = eTq( ETW(I), q10H2$ )
    eOx  = eMM( stvar(xD2m,I) - stvar(D1m,I), ddH2$ )
    eN   = eramp( qnAQ6c, qnHIc$ ) * eramp( qpAQ6c, qpHIc$ )

!..calculate uptake fluxes..............................................

    Limit = eT * eOx * stvar(H2c,I)

    fQ6H2c = ( suQ6fH2$ * AQ6c   * Limit * eN ) &
    + ( suQ6sH2$ * AQ6c   * Limit )
    fQ7H2c = ( suQ7H2$ * AQ7c   * Limit )

    fQ1H2c = 0.0
    fQIH2c =  fQ7H2c + fQ6H2c + fQ1H2c

    fQ7H2n = fQ7H2c * qnAQ7c
    fQ7H2p = fQ7H2c * qpAQ7c

    fQ6H2n = fQ6H2c * qnAQ6c * puincH2$
    fQ6H2p = fQ6H2c * qpAQ6c * puincH2$

    fQ1H2n = 0.0
    fQ1H2p = 0.0

!..and nutrient uptake..................................................

    fK14H2n = fQIH2c * qnHIc$
    fK11H2p  = fQIH2c * qpHIc$
     
    IF (iBEN$(I) == 2) THEN
        s = (stvar(K24n,I)+stvar(K14n,i)) / &
        calculate_adsorption(4, I, stvar(D1m,I), d_tot$)
        fK14H2n = fK14H2n* eMM(s,fK14H2n)
        s = (stvar(K21p,I)+stvar(K11p,i)) / &
        calculate_adsorption(1, I, stvar(D1m,I), d_tot$)
        fK11H2p  = fK11H2p * eMM(s,fK11H2p)
    ENDIF

!..calculate the source terms as a result of feeding activity...........

    pueH2Q1$ = 0.0

    CALL B_uptake( I, fQ7H2c, fQ7H2n, fQ7H2p, &
    fQ6H2c, fQ6H2n, fQ6H2p, fQ1H2c, fQ1H2n, fQ1H2p, &
    pueH2Q1$, pueH2Q1$, fK14H2n, fK11H2p, &
    Srvar(H2c,I), SH2n, SH2p, Srvar(K14n,I), &
    Srvar(K11p,I) )
          
!..calculate respiration as rest respiration plus activity respiration..

    fH2G3c = fQIH2c * purH2$ + srH2$ * stvar(H2c,I) * eT

    Srvar(H2c,I) = Srvar(H2c,I) - fH2G3c
    Srvar(K6e,I) = Srvar(K6e,I) - fH2G3c / 12.0
    Srvar(G3c,I) = Srvar(G3c,I) + fH2G3c / 12.0

!..calculate mortality..................................................

    pdH2Q1$ = 0.0
    fH2QIc = sdH2$ * ( 1.0 - eOx ) * stvar(H2c,I)
    fH2Q6c = fH2QIc * (1.0 - pdH2Q1$)
    fH2Q1c = fH2QIc * pdH2Q1$

    CALL Mortality(I, fH2Q6c, fH2Q1c, &
    Srvar(H2c,I), SH2n, SH2p,  qnHIc$, qpHIc$)


!..adjust cnp excretion to maintain fixed ratio.........................


    CALL Adjust_fixed_nutrients ( Srvar(H2c,I), SH2n, SH2p, qnHIc$, &
    qpHIc$, Srvar(K14n,I), Srvar(K11p,I), Srvar(Q6c,I) )

!..calculate net flux into Q6...........................................

    CALL Calc_cnps_flux ( gQ6H2, fQ6H2c, fQ6H2n, fQ6H2p, 0.0 )
    CALL Calc_cnps_flux ( gQ7H2, fQ7H2c, fQ7H2n, fQ7H2p, 0.0 )

    CALL Calc_cnps_flux ( fH2Q6, Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )
    CALL Calc_cnps_flux ( fH2Q7, Srvar(Q7c,I), Srvar(Q7n,I), &
    Srvar(Q7p,I), 0.0 )

    RETURN
    end SUBROUTINE Anaerobic_Bacteria

    SUBROUTINE B_uptake ( I, flux7c, flux7n, flux7p, &
    flux6c, flux6n, flux6p, &
    flux1c, flux1n, flux1p, p_ex6o$,p_ex7o$, &
    fluxKn, fluxKp, SHc, SHn, SHp, SKn, SKp)
!!   This subroutine handles uptake of a variable nutrient ratio benthic
!!   detritus and nutrients by fixed ratio bacteria with the resultant
!!   excretion.
!!   IN: Flux from Q7 to bacteria (cnp)....................flux7x
!!       Flux from Q6 to bacteria (cnp)....................flux6x
!!       Flux from Q1 to bacteria (cnp)....................flux1x
!!       Flux from nutrient pool to bacteria (np)..........fluxKx
!!       Fixed nutrient quota for bacteria.................qxHIc$ *
!!       Active compartment number.........................I
!!   INTERMEDIATES:
!!       Netflux into bacteria.............................netfluxx
!!       Excretion flux back to dissolved organics.........excfluxx
!!   OUT: Source terms for bacteria, nutrients and detritus updated.

! * denotes variable from sesame common block

!  NOTES:
!     Nitrate uptake maybe either from K4 or K14 depending whether
!     uptake is by aerobic or anaerobic bacteria. Hence the relevant
!     source term is supplied as an arguement to this routine.
!.......................................................................

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    integer :: I
    REAL ::     flux7c, flux7n, flux7p, &
    flux6c, flux6n, flux6p, excflux6c, excflux6n, excflux6p, &
    excflux7c, excflux7n, excflux7p, &
    netfluxc, netfluxn, netfluxp, flux1c, flux1n, flux1p, &
    fluxKn, fluxKp, p_ex6o$,  p_ex7o$, &
    SHc, SHn, SHp, SKn, SKp
!       INTEGER  I


!..determine net and exc fluxes into bacteria...........................

    excflux7c = p_ex7o$ * flux7c
    excflux7n = p_ex7o$ * flux7n
    excflux7p = p_ex7o$ * flux7p

    excflux6c = p_ex6o$ * flux6c
    excflux6n = p_ex6o$ * flux6n
    excflux6p = p_ex6o$ * flux6p

    netfluxc = flux7c +flux6c - excflux6c - excflux7c + flux1c
    netfluxn = flux7n +flux6n - excflux6n - excflux7n + flux1n &
    + fluxKn
    netfluxp = flux7p +flux6p - excflux6p - excflux7p + flux1p &
    + fluxKp

!..set source terms.....................................................

    Srvar(Q7c,I) = Srvar(Q7c,I) - flux7c
    Srvar(Q7n,I) = Srvar(Q7n,I) - flux7n
    Srvar(Q7p,I) = Srvar(Q7p,I) - flux7p

    Srvar(Q6c,I) = Srvar(Q6c,I) - flux6c
    Srvar(Q6n,I) = Srvar(Q6n,I) - flux6n
    Srvar(Q6p,I) = Srvar(Q6p,I) - flux6p

    Srvar(Q1c,I) = Srvar(Q1c,I) + excflux6c + excflux7c - flux1c
    Srvar(Q1n,I) = Srvar(Q1n,I) + excflux6n + excflux7n - flux1n
    Srvar(Q1p,I) = Srvar(Q1p,I) + excflux6p + excflux7p - flux1p

    SHc = SHc + netfluxc
    SHn = SHn + netfluxn
    SHp = SHp + netfluxp

    SKn = SKn - fluxKn
    SKp = SKp - fluxKp

    RETURN
    end SUBROUTINE B_uptake
#else
    subroutine ben_bac
    return
    end subroutine ben_bac
#endif

