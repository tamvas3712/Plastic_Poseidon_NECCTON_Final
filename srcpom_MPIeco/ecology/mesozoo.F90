#ifdef ERSEM
!***********************************************************************
!*  FILE: mesozoo.for                                                 **
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************


    SUBROUTINE mesozoop(I)
!!   simple mesozooplankton routine

    implicit none
    include 'sesame.fcm'
    include 'mesozoo.fcm'
    include 'fmatrix.fcm'
    integer :: I
    REAL :: SZ4n, SZ4p, etZ4, rumZ4, put_uZ4, rrsZ4, rraZ4, rugZ4, rdZ4, &
    retZ4, corrox, eO2Z4, fZ4RIp, fZ4RIn, &
    ruP1Z4c, ruP2Z4c, ruP3Z4c, ruP4Z4c, &
    ruZ6Z4c, ruB1Z4c, ruZ5Z4c, ruR6Z4c, ruZ4Z4c

    REAL :: fp1z4c, fp2z4c, fp3z4c, fp4z4c, fz6z4c, fb1z4c
    REAL :: fz5z4c, fz4z4c, fr6z4c, fz4r6c, fz4r6n, fz4r6p
    REAL :: fz4r1c, fz4r1n, fz4r1p

!..set up dummy source terms for nutrient components....................
    SZ4n = Srvar(Z4c,I) * qnZIc$
    SZ4p = Srvar(Z4c,I) * qpZIc$

!..Temperature effect :
           
    IF (iswtlim$ == 1 ) THEN
        etZ4 = q10Z4$ * etw(I) / (etw(I) + 5.0)
    ELSE IF ( iswtlim$ == 0 ) THEN
        etZ4 = q10Z4$**((ETW(I) - 10.)*.1)
    END IF

!..Oxygen limitation :
    CORROX = 1. + chrZ4o$
    eO2Z4 = MIN(1.,CORROX*(eO2mO2/(chrZ4o$ + eO2mO2)))

!..Available food :
    ruB1Z4c = suB1_Z4$*stvar(B1c,I)*stvar(B1c,I)/ &
    (stvar(B1c,I)+minfoodZ4$)
    ruP1Z4c = suP1_Z4$*stvar(P1c,I)*stvar(P1c,I)/ &
    (stvar(P1c,I)+minfoodZ4$)
    ruP2Z4c = suP2_Z4$*stvar(P2c,I)*stvar(P2c,I)/ &
    (stvar(P2c,I)+minfoodZ4$)
    ruP3Z4c = suP3_Z4$*stvar(P3c,I)*stvar(P3c,I)/ &
    (stvar(P3c,I)+minfoodZ4$)
    ruP4Z4c = suP4_Z4$*stvar(P4c,I)*stvar(P4c,I)/ &
    (stvar(P4c,I)+minfoodZ4$)
    ruZ5Z4c = suZ5_Z4$*stvar(Z5c,I)*stvar(Z5c,I)/ &
    (stvar(Z5c,I)+minfoodZ4$)
    ruZ6Z4c = suZ6_Z4$*stvar(Z6c,I)*stvar(Z6c,I)/ &
    (stvar(Z6c,I)+minfoodZ4$)
    ruR6Z4c = suR6_Z4$*stvar(R6c,I)*stvar(R6c,I)/ &
    (stvar(R6c,I)+minfoodZ4$)
    ruZ4Z4c = suZ4_Z4$*stvar(Z4c,I)*stvar(Z4c,I)/ &
    (stvar(Z4c,I)+minfoodZ4$)

    rumZ4 = ruP1Z4c + ruP2Z4c + ruP3Z4c + ruP4Z4c + ruZ4Z4c &
    + ruB1Z4c + ruZ5Z4c + ruZ6Z4c + ruR6Z4c

!..Uptake :
!       rugZ4 = sumZ4$*rumZ4/(rumZ4 + chuZ4c$)*etZ4*stvar(Z4c,I)
    rugZ4 = sumZ4$*rumZ4/(rumZ4 + 10.+2.*stvar(Z4c,I)) &
!        rugZ4 = sumZ4$*rumZ4/(rumZ4 + 15.+3.*stvar(Z4c,I))

    *etZ4*stvar(Z4c,I)

    put_uZ4 = rugZ4/rumZ4

!..Fluxes into mesoplankton :
    fB1Z4c = put_uZ4*ruB1Z4c
    fP1Z4c = put_uZ4*ruP1Z4c
    fP2Z4c = put_uZ4*ruP2Z4c
    fP3Z4c = put_uZ4*ruP3Z4c
    fP4Z4c = put_uZ4*ruP4Z4c
    fZ5Z4c = put_uZ4*ruZ5Z4c
    fZ6Z4c = put_uZ4*ruZ6Z4c
    fR6Z4c = put_uZ4*ruR6Z4c
    fZ4Z4c = put_uZ4*ruZ4Z4c

    fPBZc(1,1,I)=fP1Z4c
    fPBZc(2,1,I)=fP2Z4c
    fPBZc(3,1,I)=fP3Z4c
    fPBZc(4,1,I)=fP4Z4c
    fPBZc(5,1,I)=fB1Z4c
    fPBZc(6,1,I)=fZ4Z4c
    fPBZc(7,1,I)=fZ5Z4c
    fPBZc(8,1,I)=fZ6Z4c

!..Rest respiration, corrected for prevailing temperature
    rrsZ4 = srsZ4$*etZ4*stvar(Z4c,I)

!..Activity respiration
    rraZ4 = rugZ4*(1. - puZ4$)*(1. -  pu_eaZ4$)

!..Total respiration
    fZ4O3c(I) = rrsZ4 + rraZ4

!..Mortality
    rdZ4 = ((1. - eO2Z4)*sdZ4o$ + sdZ4$)*stvar(Z4c,I) &
    +sdZ4$*20.*stvar(Z4c,I)**2./(stvar(Z4c,I)**2.+150.)*stvar(Z4c,I) &
    *etZ4

!..Excretion
    retZ4 = (rugZ4-fR6Z4c)*(1. - puZ4$)* pu_eaZ4$ &
    + fR6Z4c*(1.0 - puZ4$) * pu_eaRZ4$
    fZ4R1c = (retZ4 + rdZ4)*pe_R1Z4$
    fZ4R6c = (retZ4 + rdZ4)*(1. - pe_R1Z4$)

!..Source equations
    Srvar(Z4c,I) = Srvar(Z4c,I) + fP1Z4c &
    + fP2Z4c &
    + fP3Z4c &
    + fP4Z4c &
    + fZ6Z4c &
    + fZ5Z4c &
    + fB1Z4c &
    + fR6Z4c &
    - fZ4R1c - fZ4R6c - fZ4O3c(I)
!!     >                   + fZ4Z4c - fZ4Z4c

    Srvar(P1c,I) = Srvar(P1c,I) - fP1Z4c
    Srvar(P2c,I) = Srvar(P2c,I) - fP2Z4c
    Srvar(P3c,I) = Srvar(P3c,I) - fP3Z4c
    Srvar(P4c,I) = Srvar(P4c,I) - fP4Z4c
    Srvar(Z5c,I) = Srvar(Z5c,I) - fZ5Z4c
    Srvar(Z6c,I) = Srvar(Z6c,I) - fZ6Z4c
    Srvar(B1c,I) = Srvar(B1c,I) - fB1Z4c

    Srvar(R1c,I) = Srvar(R1c,I) + fZ4R1c
    Srvar(R6c,I) = Srvar(R6c,I) + fZ4R6c - fR6Z4c

!..Phosphorus dynamics in mesozooplankton, derived from carbon flows....

    fZ4RIp = (fZ4R1c + fZ4R6c) * qpZIc$
    fZ4R1p = min(fZ4RIp, fZ4R1c * qpZIc$ * xR1p$)
    fZ4R6p = fZ4RIp - fZ4R1p

!..Source equations
    SZ4p = SZ4p + fP1Z4c*qpP1c(I) &
    + fP2Z4c*qpP2c(I) &
    + fP3Z4c*qpP3c(I) &
    + fP4Z4c*qpP4c(I) &
    + fZ5Z4c*qpZ5c(I) &
    + fZ6Z4c*qpZ6c(I) &
    + fB1Z4c*qpB1c(I) &
    + fR6Z4c*qpR6c(I) &
    - fZ4R6p - fZ4R1p
!!     >           + fZ4Z4c*qpZIc$ - fZ4Z4c*qpZIc$

    Srvar(R1p,I) = Srvar(R1p,I) + fZ4R1p
    Srvar(R6p,I) = Srvar(R6p,I) - fR6Z4c*qpR6c(I) + fZ4R6p

    Srvar(P1p,I) = Srvar(P1p,I) - fP1Z4c*qpP1c(I)
    Srvar(P2p,I) = Srvar(P2p,I) - fP2Z4c*qpP2c(I)
    Srvar(P3p,I) = Srvar(P3p,I) - fP3Z4c*qpP3c(I)
    Srvar(P4p,I) = Srvar(P4p,I) - fP4Z4c*qpP4c(I)
    Srvar(Z5p,I) = Srvar(Z5p,I) - fZ5Z4c*qpZ5c(I)
    Srvar(Z6p,I) = Srvar(Z6p,I) - fZ6Z4c*qpZ6c(I)
    Srvar(B1p,I) = Srvar(B1p,I) - fB1Z4c*qpB1c(I)

!..Nitrogen dynamics in mesozooplankton, derived from carbon flows......

    fZ4RIn = (fZ4R1c + fZ4R6c) * qnZIc$
    fZ4R1n = min(fZ4RIn, fZ4R1c * qnZIc$ * xR1n$)
    fZ4R6n = fZ4RIn - fZ4R1n


!..Source equations
    SZ4n = SZ4n + fP1Z4c*qnP1c(I) &
    + fP2Z4c*qnP2c(I) &
    + fP3Z4c*qnP3c(I) &
    + fP4Z4c*qnP4c(I) &
    + fZ5Z4c*qnZ5c(I) &
    + fZ6Z4c*qnZ6c(I) &
    + fB1Z4c*qnB1c(I) &
    + fR6Z4c*qnR6c(I) &
    - fZ4R6n - fZ4R1n
!!     >           + fZ4Z4c*qnZIc$ - fZ4Z4c*qnZIc$

    Srvar(R1n,I) = Srvar(R1n,I) + fZ4R1n
    Srvar(R6n,I) = Srvar(R6n,I) - fR6Z4c*qnR6c(I) + fZ4R6n

    Srvar(P1n,I) = Srvar(P1n,I) - fP1Z4c*qnP1c(I)
    Srvar(P2n,I) = Srvar(P2n,I) - fP2Z4c*qnP2c(I)
    Srvar(P3n,I) = Srvar(P3n,I) - fP3Z4c*qnP3c(I)
    Srvar(P4n,I) = Srvar(P4n,I) - fP4Z4c*qnP4c(I)
    Srvar(Z5n,I) = Srvar(Z5n,I) - fZ5Z4c*qnZ5c(I)
    Srvar(Z6n,I) = Srvar(Z6n,I) - fZ6Z4c*qnZ6c(I)
    Srvar(B1n,I) = Srvar(B1n,I) - fB1Z4c*qnB1c(I)

!..Silica-flux from diatoms due to mesozooplankton grazing
     
    Srvar(P1s,I) = Srvar(P1s,I) - fP1Z4c * qsP1c(I)
    Srvar(R6s,I) = Srvar(R6s,I) + fP1Z4c * qsP1c(I)

!..re-establish the fixed nutrient ratio in zooplankton.................

    CALL Adjust_fixed_nutrients ( Srvar(Z4c,I), SZ4n, SZ4p, qnZIc$, &
    qpZIc$, Srvar(N4n,I), Srvar(N1p,I), &
    Srvar(R6c,I) )
    RETURN
    end SUBROUTINE mesozoop

#else
    subroutine mesozoo
    return
    end subroutine mesozoo
#endif
