!***********************************************************************
!*  FILE: microzoo.for                                                **
!*                    microzooplankton               Z5               **
!*                    heterotrophic flagellates      Z6               **
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************


SUBROUTINE microzoop(I)
!!   microzooplankton (Z5) dynamics

    implicit none
    include 'sesame.fcm'
    include 'microzoo.fcm'
    include 'fmatrix.fcm'
    integer :: I
    REAL :: etZ5,CORROX,eO2Z5, rumZ5, put_uZ5, &
    rrsZ5, rraZ5, rugZ5, retZ5, rdZ5, &
    ruP1Z5c(N_COMP), ruP2Z5c(N_COMP), ruP3Z5c(N_COMP), &
    ruP4Z5c(N_COMP), &
    ruZ6Z5c(N_COMP), ruB1Z5c(N_COMP), ruZ5Z5c(N_COMP)

    REAL :: fp1z5c, fp2z5c, fp3z5c, fp4z5c, fz6z5c, fb1z5c
    REAL :: fz5r6c, fz5r6n, fz5r6p, fz5r1c, fz5r1n, fz5r1p
    REAL :: fz5rin, fz5rip, fz5z5c


!..Temperature effect :
    IF (iswtlim$ == 1 ) THEN
        etZ5 = q10Z5$ * etw(I) / (etw(I) + 5.0)
    ELSE IF ( iswtlim$ == 0 ) THEN
        etZ5 = q10Z5$**((ETW(I) - 10.)*.1)
    END IF
          
!..Oxygen limitation :
    CORROX = 1. + chrZ5o$
    eO2Z5 = MIN(1.,CORROX*(eO2mO2/(chrZ5o$ + eO2mO2)))

!..Available food :
    ruB1Z5c(I) = suB1_Z5$*stvar(B1c,I)*stvar(B1c,I)/ &
    (stvar(B1c,I)+minfoodZ5$)
    ruP1Z5c(I) = suP1_Z5$*stvar(P1c,I)*stvar(P1c,I)/ &
    (stvar(P1c,I)+minfoodZ5$)
    ruP2Z5c(I) = suP2_Z5$*stvar(P2c,I)*stvar(P2c,I)/ &
    (stvar(P2c,I)+minfoodZ5$)
    ruP3Z5c(I) = suP3_Z5$*stvar(P3c,I)*stvar(P3c,I)/ &
    (stvar(P3c,I)+minfoodZ5$)
    ruP4Z5c(I) = suP4_Z5$*stvar(P4c,I)*stvar(P4c,I)/ &
    (stvar(P4c,I)+minfoodZ5$)
    ruZ5Z5c(I) = suZ5_Z5$*stvar(Z5c,I)*stvar(Z5c,I)/ &
    (stvar(Z5c,I)+minfoodZ5$)
    ruZ6Z5c(I) = suZ6_Z5$*stvar(Z6c,I)*stvar(Z6c,I)/ &
    (stvar(Z6c,I)+minfoodZ5$)

    rumZ5 = ruP1Z5c(I) + ruP2Z5c(I) + ruP3Z5c(I) + ruP4Z5c(I) &
    + ruB1Z5c(I) + ruZ5Z5c(I) + ruZ6Z5c(I)

!..Uptake :
!      rugZ5 = sumZ5$*rumZ5/(rumZ5 + chuZ5c$)*etZ5*stvar(Z5c,I)
    rugZ5 = sumZ5$*rumZ5/(rumZ5 + 15.+3.*stvar(Z5c,I))* &
!       rugZ5 = sumZ5$*rumZ5/(rumZ5 + 10.+2.*stvar(Z5c,I))*
    etZ5*stvar(Z5c,I)

    if(rumZ5 == 0.) then
        put_uZ5 = 0.
    else
        put_uZ5 = rugZ5/rumZ5
    endif

!..Fluxes into microplankton :
    fB1Z5c = put_uZ5*ruB1Z5c(I)
    fP1Z5c = put_uZ5*ruP1Z5c(I)
    fP2Z5c = put_uZ5*ruP2Z5c(I)
    fP3Z5c = put_uZ5*ruP3Z5c(I)
    fP4Z5c = put_uZ5*ruP4Z5c(I)
    fZ5Z5c = put_uZ5*ruZ5Z5c(I)
    fZ6Z5c = put_uZ5*ruZ6Z5c(I)

    fPBZc(1,2,I)=fP1Z5c
    fPBZc(2,2,I)=fP2Z5c
    fPBZc(3,2,I)=fP3Z5c
    fPBZc(4,2,I)=fP4Z5c
    fPBZc(5,2,I)=fB1Z5c
    fPBZc(7,2,I)=fZ5Z5c
    fPBZc(8,2,I)=fZ6Z5c

!..Fluxes from microplankton :

!..Rest respiration, corrected for prevailing temperature
    rrsZ5 = srsZ5$*etZ5*stvar(Z5c,I)

!..Activity respiration
    rraZ5 = rugZ5*(1. - puZ5$)*(1. -  pu_eaZ5$)

!..Total respiration
    fZ5O3c(I) = rrsZ5 + rraZ5

!..Mortality
    rdZ5 = ((1. - eO2Z5)*sdZ5o$ + sdZ5$)*stvar(Z5c,I)

!..Excretion
    retZ5 = rugZ5*(1. - puZ5$)* pu_eaZ5$
    fZ5R1c = (retZ5 + rdZ5)*pe_R1Z5$
    fZ5R6c = (retZ5 + rdZ5)*(1. - pe_R1Z5$)

!..Source equation
    Srvar(Z5c,I) = Srvar(Z5c,I) + rugZ5 - fZ5O3c(I) &
    - fZ5R6c - fZ5R1c - fZ5Z5c
         


!..Flows from and to detritus
    Srvar(R1c,I) = Srvar(R1c,I) + fZ5R1c
    Srvar(R6c,I) = Srvar(R6c,I) + fZ5R6c

!..Grazing source terms
    Srvar(P1c,I) = Srvar(P1c,I) - fP1Z5c
    Srvar(P2c,I) = Srvar(P2c,I) - fP2Z5c
    Srvar(P3c,I) = Srvar(P3c,I) - fP3Z5c
    Srvar(P4c,I) = Srvar(P4c,I) - fP4Z5c
    Srvar(Z6c,I) = Srvar(Z6c,I) - fZ6Z5c
    Srvar(B1c,I) = Srvar(B1c,I) - fB1Z5c

!..Nutrient dynamics in microzooplankton, derived from carbon flows

!..Phosphorus dynamics
    fZ5RIp = (fZ5R1c+ fZ5R6c)*qpZ5c(I)
    fZ5R1p = min(fZ5RIp,fZ5R1c*qpZ5c(I)*xR1p$)
    fZ5R6p = (fZ5RIp - fZ5R1p)
    fZ5N1p(I) = MAX( 0.0, qpZ5c(I) - qpZ5c$)*stvar(Z5c,I)*stempZ5p$
    Srvar(Z5p,I) = Srvar(Z5p,I) + fP3Z5c*qpP3c(I) &
    + fP2Z5c*qpP2c(I) &
    + fP1Z5c*qpP1c(I) &
    + fP4Z5c*qpP4c(I) &
    + fZ6Z5c*qpZ6c(I) &
    + fB1Z5c*qpB1c(I) &
    - fZ5R6p &
    - fZ5R1p - fZ5N1p(I)

!..P-flow to pool
    Srvar(N1p,I) = Srvar(N1p,I) + fZ5N1p(I)

!..Phosphorus flux from/to detritus
    Srvar(R1p,I) = Srvar(R1p,I) + fZ5R1p
    Srvar(R6p,I) = Srvar(R6p,I) + fZ5R6p

!..Phosphorus flux from prey
    Srvar(P1p,I) = Srvar(P1p,I) - fP1Z5c*qpP1c(I)
    Srvar(P2p,I) = Srvar(P2p,I) - fP2Z5c*qpP2c(I)
    Srvar(P3p,I) = Srvar(P3p,I) - fP3Z5c*qpP3c(I)
    Srvar(P4p,I) = Srvar(P4p,I) - fP4Z5c*qpP4c(I)
    Srvar(Z6p,I) = Srvar(Z6p,I) - fZ6Z5c*qpZ6c(I)
    Srvar(B1p,I) = Srvar(B1p,I) - fB1Z5c*qpB1c(I)

!..Nitrogen dynamics

    fZ5RIn = (fZ5R1c+ fZ5R6c)*qnZ5c(I)
    fZ5R1n = min(fZ5RIn,fZ5R1c*qnZ5c(I)*xR1n$)
    fZ5R6n = (fZ5RIn - fZ5R1n )

    fZ5NIn(I) = max(0.,qnZ5c(I) - qnZ5c$)*stvar(Z5c,I)*stempZ5n$
    Srvar(N4n,I) = Srvar(N4n,I) + fZ5NIn(I)
    Srvar(Z5n,I) = Srvar(Z5n,I) + fP3Z5c*qnP3c(I) &
    + fP2Z5c*qnP2c(I) &
    + fP1Z5c*qnP1c(I) &
    + fP4Z5c*qnP4c(I) &
    + fZ6Z5c*qnZ6c(I) &
    + fB1Z5c*qnB1c(I) &
    - fZ5R6n &
    - fZ5R1n - fZ5NIn(I)

!..Nitrogen flux from/to detritus
    Srvar(R1n,I) = Srvar(R1n,I) + fZ5R1n
    Srvar(R6n,I) = Srvar(R6n,I) + fZ5R6n

!..Nitrogen flux from prey
    Srvar(P1n,I) = Srvar(P1n,I) - fP1Z5c*qnP1c(I)
    Srvar(P2n,I) = Srvar(P2n,I) - fP2Z5c*qnP2c(I)
    Srvar(P3n,I) = Srvar(P3n,I) - fP3Z5c*qnP3c(I)
    Srvar(P4n,I) = Srvar(P4n,I) - fP4Z5c*qnP4c(I)
    Srvar(Z6n,I) = Srvar(Z6n,I) - fZ6Z5c*qnZ6c(I)
    Srvar(B1n,I) = Srvar(B1n,I) - fB1Z5c*qnB1c(I)

!..Silica-flux from diatoms due to microzooplankton grazing
    Srvar(P1s,I) = Srvar(P1s,I) - fP1Z5c * qsP1c(I)
    Srvar(R6s,I) = Srvar(R6s,I) + fP1Z5c * qsP1c(I)
          
!..Nitrification..

!      fN4N3n(I) = sN4N3$*N4n(I)*etB1*ESS(I)/cess$
!      Srvar(N3n,I) = Srvar(N3n,I) + fN4N3n(I)
!      Srvar(N4n,I) = Srvar(N4n,I) - fN4N3n(I)
          
          

    RETURN
    end SUBROUTINE microzoop


SUBROUTINE heteroflag(I)
!!   heteroflagellate (Z6) dynamics

    implicit none
    include 'sesame.fcm'
    include 'microzoo.fcm'
    include 'fmatrix.fcm'
    integer I
    REAL etZ6,corrox,eO2Z6,rumZ6, put_uZ6, &
    rrsZ6,rraZ6,rugZ6,retZ6,rdZ6, &
    ruP2Z6c(N_COMP),ruP3Z6c(N_COMP), &
    ruZ6Z6c(N_COMP),ruB1Z6c(N_COMP)

    REAL fp2z6c, fp3z6c, fb1z6c, fz6r6c, fz6r6n
    REAL fz6r6p, fz6r1c, fz6r1n, fz6r1p, fz6rin
    REAL fz6rip, fz6z6c

!..Temperature effect :
          
    IF (iswtlim$ .EQ. 1 ) THEN
        etZ6 = q10Z6$ * etw(I) / (etw(I) + 5.0)
    ELSE IF ( iswtlim$ .EQ. 0 ) THEN
        etZ6 = q10Z6$**((ETW(I) - 10.)*.1)
    END IF

!..Oxygen limitation :
    CORROX = 1. + chrZ6o$
    eO2Z6 = MIN(1.,CORROX*(eO2mO2/(chrZ6o$ + eO2mO2)))

!..Available food :

    ruB1Z6c(I) = suB1_Z6$*stvar(B1c,I)*stvar(B1c,I)/ &
    (stvar(B1c,I)+minfoodZ6$)
    ruP2Z6c(I) = suP2_Z6$*stvar(P2c,I)*stvar(P2c,I)/ &
    (stvar(P2c,I)+minfoodZ6$)
    ruP3Z6c(I) = suP3_Z6$*stvar(P3c,I)*stvar(P3c,I)/ &
    (stvar(P3c,I)+minfoodZ6$)
    ruZ6Z6c(I) = suZ6_Z6$*stvar(Z6c,I)*stvar(Z6c,I)/ &
    (stvar(Z6c,I)+minfoodZ6$)

    rumZ6 = ruB1Z6c(I) + ruP2Z6c(I) + ruP3Z6c(I) + ruZ6Z6c(I)

!..Uptake :
!      rugZ6 = sumZ6$*rumZ6/(rumZ6 + chuZ6c$)*etZ6*stvar(Z6c,I)
    rugZ6 = sumZ6$*rumZ6/(rumZ6 + 40.+3.*stvar(Z6c,I))* &
    etZ6*stvar(Z6c,I)

    put_uZ6 = rugZ6/rumZ6

!..Fluxes into heteroflagellates:
    fB1Z6c = put_uZ6*ruB1Z6c(I)
    fP2Z6c = put_uZ6*ruP2Z6c(I)
    fP3Z6c = put_uZ6*ruP3Z6c(I)
    fZ6Z6c = put_uZ6*ruZ6Z6c(I)

    fPBZc(1,3,I)=0.
    fPBZc(2,3,I)=fP2Z6c
    fPBZc(3,3,I)=fP3Z6c
    fPBZc(4,3,I)=0.
    fPBZc(5,3,I)=fB1Z6c
    fPBZc(8,3,I)=fZ6Z6c

!..Fluxes from heteroflagellates:

!..Rest respiration, corrected for prevailing temperature
    rrsZ6 = srsZ6$*etZ6*stvar(Z6c,I)

!..Activity respiration
    rraZ6 = rugZ6*(1. - puZ6$)*(1. -  pu_eaZ6$)

!..Total respiration
    fZ6O3c(I) = rrsZ6 + rraZ6

!..Mortality
    rdZ6 = ((1. - eO2Z6)*sdZ6o$ + sdZ6$)*stvar(Z6c,I)

!..Excretion
    retZ6 = rugZ6*(1. - puZ6$)* pu_eaZ6$
    fZ6R1c = (retZ6 + rdZ6)*pe_R1Z6$
    fZ6R6c = (retZ6 + rdZ6)*(1. - pe_R1Z6$)

!..Source equation
    Srvar(Z6c,I) = Srvar(Z6c,I) + rugZ6 &
    - fZ6O3c(I) - fZ6R6c - fZ6R1c - fZ6Z6c

!..Flows from and to detritus (R6)
    Srvar(R1c,I) = Srvar(R1c,I) + fZ6R1c
    Srvar(R6c,I) = Srvar(R6c,I) + fZ6R6c

!..Grazing on prey
    Srvar(P2c,I) = Srvar(P2c,I) - fP2Z6c
    Srvar(P3c,I) = Srvar(P3c,I) - fP3Z6c
    Srvar(B1c,I) = Srvar(B1c,I) - fB1Z6c

!..Nutrient dynamics in heteroflagellates, derived from carbon flows

!..Phosphorus dynamics
    fZ6RIp = (fZ6R1c+ fZ6R6c) * qpZ6c(I)
    fZ6R1p = min(fZ6RIp, fZ6R1c*qpZ6c(I)*xR1p$)
    fZ6R6p = fZ6RIp - fZ6R1p

    fZ6N1p(I) = max(0., qpZ6c(I) - qpZ6c$) * stvar(Z6c,I)*stempZ6p$
    Srvar(Z6p,I) = Srvar(Z6p,I) + fP2Z6c*qpP2c(I) &
    + fP3Z6c*qpP3c(I) &
    + fB1Z6c*qpB1c(I) &
    - fZ6R6p - fZ6R1p - fZ6N1p(I)

!..P-flow to pool
    Srvar(N1p,I) = Srvar(N1p,I) + fZ6N1p(I)

!..Phosphorus flux from/to detritus
    Srvar(R1p,I) = Srvar(R1p,I) + fZ6R1p
    Srvar(R6p,I) = Srvar(R6p,I) + fZ6R6p

!..Phosphorus flux from prey
    Srvar(P2p,I) = Srvar(P2p,I) - fP2Z6c*qpP2c(I)
    Srvar(P3p,I) = Srvar(P3p,I) - fP3Z6c*qpP3c(I)
    Srvar(B1p,I) = Srvar(B1p,I) - fB1Z6c*qpB1c(I)

!..Nitrogen dynamics
    fZ6RIn = (fZ6R1c + fZ6R6c) * qnZ6c(I)
    fZ6R1n = min(fZ6RIn, fZ6R1c*qnZ6c(I)*xR1n$)
    fZ6R6n = fZ6RIn - fZ6R1n

    fZ6NIn(I) = max(0., qnZ6c(I) - qnZ6c$) *stvar(Z6c,I)*stempZ6n$
    Srvar(N4n,I) = Srvar(N4n,I) + fZ6NIn(I)
    Srvar(Z6n,I) = Srvar(Z6n,I) + fP3Z6c*qnP3c(I) &
    + fP2Z6c*qnP2c(I) &
    + fB1Z6c*qnB1c(I) &
    - fZ6R6n - fZ6R1n - fZ6NIn(I)

!..Nitrogen flux from/to detritus
    Srvar(R1n,I) = Srvar(R1n,I) + fZ6R1n
    Srvar(R6n,I) = Srvar(R6n,I) + fZ6R6n

!..Nitrogen flux from prey
    Srvar(P2n,I) = Srvar(P2n,I) - fP2Z6c*qnP2c(I)
    Srvar(P3n,I) = Srvar(P3n,I) - fP3Z6c*qnP3c(I)
    Srvar(B1n,I) = Srvar(B1n,I) - fB1Z6c*qnB1c(I)

    RETURN
    END

