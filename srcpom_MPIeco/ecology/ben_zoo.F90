#ifdef ERSEM
!***********************************************************************
!*  FILE:  ben_zoo.for                 zoobenthic submodels           **
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************

    SUBROUTINE Deposit_feeders(I)
!!   This routine treats the processes mediated by deposit feeders Y2
!!   These can be categorised into:
!!        Uptake (and resulting excretion etc.)
!!        Respiration
!!        Mortality
!!   Four subroutines set the source terms for these three processes
!!   taking the process fluxes as input.
!!   Input and output is via the sesame common block.
!!   Local variable names:
!! 	limitation factor due to temperature (0.0-1.0)......eT
!! 	rate of uptake of Y2................................rate
!!        flux from AA to BB with composition x...............fAABBx
!!        net flux from AA to BB in x.........................nfAABBx
!! 	total net flux into Y2..............................nfBTY2c
!!        pseudo source terms for nutrient content (np).......SY2x

!..definitions..........................................................


    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    INCLUDE 'ben_records.fcm'

    INTEGER ::  I

    REAL ::     eT, eTq, eO, eMM3, rate, SY2n, SY2p, &
    fH1Y2c, fH2Y2c, fY4Y2c, fQ6Y2c, fY2G3c, fY2Q6c, fY2Q1c, &
    fA1Y2c, nfA1Y2c, &
    nfH1Y2c, nfH2Y2c, nfY4Y2c, nfQ6Y2c, nfBTY2c, dummy, &
    AQ6c, AQ6c2, qnAQ6c, qpAQ6c, excp, excn, p_an, &
    mort_act, mort_ox, mort_cold, &
    eC, Y2, x, eMM



!..set up pseudo source terms for nutrient content......................

    SY2n = Srvar(Y2c,I) * qnYIc$
    SY2p = Srvar(Y2c,I) * qpYIc$

!..initialise net flux into Q6 calculation..............................

    CALL Init_cnps_flux ( fY2Q6, Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )

!..calculate limitation factors.........................................

    eT = eTq(ETW(I), q10Y2$)

    eO = eMM3( stvar(O2o,I) - rlO2Y2$, hO2Y2$ - rlO2Y2$ )

    Y2 = stvar(Y2c,I) - xclY2$
    IF ( Y2 > 0.0 ) THEN
        x = Y2 * eMM( Y2, xcsY2$ )
        eC = 1.0 - eMM( x, xchY2$ )
    ELSE
        eC = 1.0
    END IF

!..calculate uptake rate................................................

    rate = suY2$ * stvar(Y2c,I) * eT * eO * eC

!..calculate available detritus.........................................

    CALL AvQ6( I, dQ6Y3$, dQ6Y2$, AQ6c, qnAQ6c, qpAQ6c )
    CALL AvQ6( I, stvar(D1m,I), dQ6Y2$, AQ6c2, dummy, dummy )

!..determine partitioning between available food sources................

    CALL Food_Partition ( rate, luY2$, huY2$, &
    puH1Y2$*stvar(H1c,I), fH1Y2c, &
    puH2Y2$*stvar(H2c,I), fH2Y2c, &
    puY4Y2$*stvar(Y4c,I), fY4Y2c, &
    puQ6Y2$*AQ6c,   fQ6Y2c, &
    puA1Y2$*stvar(A1c,I), fA1Y2c, &
    0.0,  dummy, &
    0.0,  dummy, &
    0.0,  dummy, &
    0.0,  dummy  )

!..calculate the source terms as a result of feeding activity...........

    CALL Y_uptake_fixed ( I, fH1Y2c, nfH1Y2c, pueY2$, pudilY2$, &
    Srvar(Y2c,I), SY2n, SY2p, Srvar(H1c,I), &
    qnHIc$, qpHIc$ )

    CALL Y_uptake_fixed ( I, fH2Y2c, nfH2Y2c, pueY2$, pudilY2$, &
    Srvar(Y2c,I), SY2n, SY2p, Srvar(H2c,I), &
    qnHIc$, qpHIc$ )

    CALL Y_uptake_fixed ( I, fY4Y2c, nfY4Y2c, pueY2$, pudilY2$, &
    Srvar(Y2c,I), SY2n, SY2p, Srvar(Y4c,I), &
    qnYIc$, qpYIc$ )

    CALL Y_uptake_Q6 ( I, fQ6Y2c, nfQ6Y2c, pueQ6Y2$, pudilY2$, &
    qnAQ6c, qpAQ6c, Srvar(Y2c,I), SY2n, SY2p )

    CALL Y_uptake_var ( I, fA1Y2c, nfA1Y2c, pueY2$, pudilY2$, &
    qnA1c, qpA1c, qsA1c, Srvar(Y2c,I), SY2n, &
    SY2p, Srvar(A1c,I), Srvar(A1n,I), &
    Srvar(A1p,I), Srvar(A1s,I) )

! ST
! ifdef 0
!       xfA1Y2c(I) = fA1Y2c
! endif
           
!..calculate gross uptake flux (used in calculation of bioturbation)....

    fBTY2c = fH1Y2c + fH2Y2c + fY4Y2c + fQ6Y2c + fA1Y2c

!..calculate respiration as rest respiration plus activity respiration..

    nfBTY2c = nfH1Y2c +nfH2Y2c +nfY4Y2c +nfQ6Y2c +nfA1Y2c

    fY2G3c = (srY2$ * stvar(Y2c,I) * eT) + (purY2$ * nfBTY2c)

    CALL Respiration_fixed( I, fY2G3c, Srvar(Y2c,I) )

!..calculate mortalities................................................

    mort_act  = sdY2$ * eT
    mort_ox   = sdmO2Y2$ * (1.0 - eO) * eT
    mort_cold = sdcY2$ * EXP( ETW(I) * xdcY2$ )

    fY2Q6c = ( mort_act + mort_ox + mort_cold ) * stvar(Y2c,I)

    fY2Q1c = 0.0
    CALL Mortality( I, fY2Q6c, fY2Q1c, &
    Srvar(Y2c,I), SY2n, SY2p, qnYIc$, qpYIc$ )

!..adjust cnp excretion to maintain fixed ratio.........................

    excn=0.0
    excp=0.0
    CALL Adjust_fixed_nutrients ( Srvar(Y2c,I), SY2n, SY2p, qnYIc$, &
    qpYIc$, excn, excp, Srvar(Q6c,I))

    p_an = (fH2Y2c+min(1.,AQ6c2/AQ6c)* fQ6Y2c)/ fBTY2c
    Srvar(K4n,i)  = Srvar(K4n,I)  + (1-p_an) * excn
    Srvar(K14n,i) = Srvar(K14n,I) + (  p_an) * excn
    Srvar(K1p,i)  = Srvar(K1p,I)  + (1-p_an) * excp
    Srvar(K11p,i) = Srvar(K11p,I) + (  p_an) * excp

!..calculate net flux into Q6...........................................

    CALL Calc_cnps_flux ( fY2Q6, Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )

    RETURN
    end SUBROUTINE Deposit_feeders






    SUBROUTINE Suspension_feeders(I)
!!   This routine treats the processes mediated by suspension feeders Y3
!!   These can be categorised into:
!!        Uptake (and resulting excretion etc.)
!!        Respiration
!!        Mortality
!!   Four subroutines set the source terms for these three processes
!!   taking the process fluxes as input.
!!   Input and output is via the sesame common block.
!!   Local variable names:
!! 	limitation factor due to temperature (0.0-1.0)......eT
!! 	rate of uptake of Y3................................rate
!!        flux from AA to BB with composition x...............fAABBx
!!        net flux from AA to BB in x.........................nfAABBx
!! 	total net flux into Y3..............................nfBTY3c
!!        pseudo source terms for nutrient content (np).......SY3x

!.......................................................................

!..definitions..........................................................


    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    INCLUDE 'ben_records.fcm'

    INTEGER  I

    REAL     eT, eTq, eO, eC, eMM, x, eMM3, rate, SY3n, SY3p, &
    fP1Y3c, fP2Y3c, fP3Y3c, fR6Y3c, fH1Y3c, &
    fQ6Y3c, fY3G3c, fY3Q6c, fY3Q1c, &
    fA1Y3c, nfA1Y3c, &
    nfP1Y3c, nfP2Y3c, nfP3Y3c, nfR6Y3c, nfQ6Y3c, &
    nfH1Y3c, nfBTY3c, &
    AQ6c, qnAQ6c, qpAQ6c, dummy, Y3, &
    mort_act, mort_ox, mort_cold



!..set up pseudo source terms for nutrient content......................

    SY3n = Srvar(Y3c,I) * qnYIc$
    SY3p = Srvar(Y3c,I) * qpYIc$

!..initialise net flux into Q6 calculation..............................

    CALL Init_cnps_flux ( fY3Q6, Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )

!..calculate limitation factors.........................................

    eT = eTq(ETW(I), q10Y3$)

    eO = eMM3( stvar(O2o,I) - rlO2Y3$, hO2Y3$ - rlO2Y3$ )


    Y3 = stvar(Y3c,I) - xclY3$
    IF ( Y3 .GT. 0.0 ) THEN
        x = Y3 * eMM( Y3, xcsY3$ )
        eC = 1.0 - eMM( x, xchY3$ )
    ELSE
        eC = 1.0
    END IF

!..calculate uptake rate................................................

    rate = suY3$ * stvar(Y3c,I) * eT * eO * eC

!..calculate available detritus.........................................

    CALL AvQ6( I, 0.0, dQ6Y3$, AQ6c, qnAQ6c, qpAQ6c )

!..determine partitioning between available food sources................

    CALL Food_Partition ( rate, luY3$, huY3$, &
    dwatY3$*puP1Y3$*stvar(P1c,I), fP1Y3c, &
    dwatY3$*puP2Y3$*stvar(P2c,I), fP2Y3c, &
    dwatY3$*puP3Y3$*stvar(P3c,I), fP3Y3c, &
    dwatY3$*puR6Y3$*stvar(R6c,I), fR6Y3c, &
    puQ6Y3$*AQ6c,   fQ6Y3c, &
    puA1Y3$*stvar(A1c,I), fA1Y3c, &
    min(1.,dQ6Y3$/stvar(D1m,I))* puH1Y3$*stvar(H1c,I),  fH1Y3c, &
    0.0,  dummy, &
    0.0,  dummy )

!..calculate the source terms as a result of feeding activity...........

    CALL Y_uptake_pel ( I, fP1Y3c, nfP1Y3c, pueY3$, pudilY3$, &
    qnP1c(I), qpP1c(I), qsP1c(I), Srvar(Y3c,I), &
    SY3n, SY3p, Srvar(P1c,I), Srvar(P1n,I), &
    Srvar(P1p,I), Srvar(P1s,I) )

    CALL Y_uptake_pel ( I, fP2Y3c, nfP2Y3c, pueY3$, pudilY3$, &
    qnP2c(I), qpP2c(I),  0.0, Srvar(Y3c,I), SY3n, &
    SY3p, Srvar(P2c,I), Srvar(P2n,I), &
    Srvar(P2p,I), dummy )

    CALL Y_uptake_pel ( I, fP3Y3c, nfP3Y3c, pueY3$, pudilY3$, &
    qnP3c(I), qpP3c(I),  0.0, Srvar(Y3c,I), SY3n, &
    SY3p, Srvar(P3c,I), Srvar(P3n,I), &
    Srvar(P3p,I), dummy )

    CALL Y_uptake_pel ( I, fR6Y3c, nfR6Y3c, pueQ6Y3$, pudilY3$, &
    qnR6c(I), qpR6c(I), qsR6c(I), Srvar(Y3c,I), &
    SY3n, SY3p, Srvar(R6c,I), Srvar(R6n,I), &
    Srvar(R6p,I), Srvar(R6s,I) )

    CALL Y_uptake_Q6 ( I, fQ6Y3c, nfQ6Y3c, pueQ6Y3$, pudilY3$, &
    qnAQ6c, qpAQ6c, Srvar(Y3c,I), SY3n, SY3p )

    CALL Y_uptake_fixed ( I, fH1Y3c, nfH1Y3c, pueY3$, pudilY3$, &
    Srvar(Y3c,I), SY3n, SY3p, Srvar(H1c,I), &
    qnHIc$, qpHIc$ )

    CALL Y_uptake_var ( I, fA1Y3c, nfA1Y3c, pueY3$, pudilY3$, &
    qnA1c, qpA1c, qsA1c, Srvar(Y3c,I), SY3n, &
    SY3p, Srvar(A1c,I), Srvar(A1n,I), &
    Srvar(A1p,I), Srvar(A1s,I) )

! ST
! ifdef 0
!       xfA1Y3c(I) = fA1Y3c
! endif
           
!..calculate gross uptake flux .........................................

    fBTY3c = fP1Y3c + fP2Y3c + fP3Y3c + fA1Y3c &
    + fR6Y3c  + fQ6Y3c + fH1Y3c

!..calculate respiration as rest respiration plus activity respiration..

    nfBTY3c = nfP1Y3c + nfP2Y3c + nfP3Y3c + nfR6Y3c  + &
    nfQ6Y3c + nfH1Y3c + nfA1Y3c

    fY3G3c = (srY3$ * stvar(Y3c,I) * eT) + (purY3$ * nfBTY3c)

    CALL Respiration_fixed( I, fY3G3c, Srvar(Y3c,I) )

!..calculate mortalities................................................

    mort_act  = sdY3$ * eT
    mort_ox   = sdmO2Y3$ * (1.0 - eO) * eT
    mort_cold = sdcY3$ * EXP( ETW(I) * xdcY3$ )

    fY3Q6c = ( mort_act + mort_ox + mort_cold ) * stvar(Y3c,I)

    fY3Q1c = 0.0
    CALL Mortality( I, fY3Q6c, fY3Q1c, &
    Srvar(Y3c,I), SY3n, SY3p, qnYIc$, qpYIc$ )

!..adjust cnp excretion to maintain fixed ratio.........................


    CALL Adjust_fixed_nutrients ( Srvar(Y3c,I), SY3n, SY3p, qnYIc$, &
    qpYIc$, Srvar(K4n,I), Srvar(K1p,I), &
    Srvar(Q6c,I) )

!..calculate net flux into Q6...........................................

    CALL Calc_cnps_flux ( fY3Q6, Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )

    RETURN
    END

   



 
    SUBROUTINE Meiobenthos(I)
!!   This routine treats the processes mediated by meiobenthos Y4
!!   These can be categorised into:
!!        Uptake (and resulting excretion etc.)
!!        Respiration
!!        Mortality
!!   Four subroutines set the source terms for these three processes
!!   taking the process fluxes as input.
!!   Input and output is via the sesame common block.
!!   Local variable names:
!! 	limitation factor due to temperature (0.0-1.0)......eT
!! 	rate of uptake of Y4................................rate
!!        flux from AA to BB with composition x...............fAABBx
!!        net flux from AA to BB in x.........................nfAABBx
!! 	total net flux into Y4..............................nfBTY4c
!!        pseudo source terms for nutrient content (np).......SY4x

!..definitions..........................................................


    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    INCLUDE 'ben_records.fcm'

    INTEGER  I

    REAL     eT, eTq, eO, eMM3, rate, SY4n, SY4p, &
    fH1Y4c, fH2Y4c, fY4Y4c, fQ6Y4c, fY4G3c, fY4Q6c, fY4Q1c, &
    fA1Y4c, nfA1Y4c, &
    nfH1Y4c, nfH2Y4c, nfY4Y4c, nfQ6Y4c, nfBTY4c, &
    AQ6c, qnAQ6c, qpAQ6c, dummy, &
    mort_act, mort_ox, mort_cold



!..set up pseudo source terms for nutrient content......................

    SY4n = Srvar(Y4c,I) * qnYIc$
    SY4p = Srvar(Y4c,I) * qpYIc$

!..initialise net flux into Q6 calculation..............................

    CALL Init_cnps_flux ( fY4Q6, Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )

!..calculate limitation factors.........................................

    eT = eTq(ETW(I), q10Y4$)

    eO = eMM3( stvar(O2o,I) - rlO2Y4$, hO2Y4$ - rlO2Y4$ )

!..calculate uptake rate................................................

    rate = suY4$ * stvar(Y4c,I) * eT * eO

!..calculate available detritus.........................................

    CALL AvQ6( I, 0.0, dQ6Y4$, AQ6c, qnAQ6c, qpAQ6c )

!..determine partitioning between available food sources................

    CALL Food_Partition ( rate, luY4$, huY4$, &
    puH1Y4$*stvar(H1c,I), fH1Y4c, &
    puH2Y4$*stvar(H2c,I), fH2Y4c, &
    puY4Y4$*stvar(Y4c,I), fY4Y4c, &
    puQ6Y4$*AQ6c,   fQ6Y4c, &
    puA1Y4$*stvar(A1c,I), fA1Y4c, &
    0.0,  dummy, &
    0.0,  dummy, &
    0.0,  dummy, &
    0.0,  dummy )

!..calculate the source terms as a result of feeding activity...........

    CALL Y_uptake_fixed ( I, fH1Y4c, nfH1Y4c, pueY4$, pudilY4$, &
    Srvar(Y4c,I), SY4n, SY4p, Srvar(H1c,I), &
    qnHIc$, qpHIc$ )

    CALL Y_uptake_fixed ( I, fH2Y4c, nfH2Y4c, pueY4$, pudilY4$, &
    Srvar(Y4c,I), SY4n, SY4p, Srvar(H2c,I), &
    qnHIc$, qpHIc$ )

    CALL Y_uptake_self  ( I, fY4Y4c, nfY4Y4c, pueY4$, pudilY4$, &
    Srvar(Y4c,I), SY4n, SY4p )

    CALL Y_uptake_Q6 ( I, fQ6Y4c, nfQ6Y4c, pueY4$, pudilY4$, &
    qnAQ6c, qpAQ6c, Srvar(Y4c,I), SY4n, SY4p )

    CALL Y_uptake_var ( I, fA1Y4c, nfA1Y4c, pueY4$, pudilY4$, &
    qnA1c, qpA1c, qsA1c, Srvar(Y4c,I), SY4n, &
    SY4p, Srvar(A1c,I), Srvar(A1n,I), &
    Srvar(A1p,I), Srvar(A1s,I) )

! ST
#if 0
    xfA1Y4c(I) = fA1Y4c
#endif
           
!..calculate gross uptake flux (used in calculation of bioturbation)....

    fBTY4c = fH1Y4c + fH2Y4c + fY4Y4c + fQ6Y4c + fA1Y4c

!..calculate respiration as rest respiration plus activity respiration..

    nfBTY4c = nfH1Y4c + nfH2Y4c + nfY4Y4c + nfQ6Y4c &
    + nfA1Y4c

    fY4G3c = (srY4$ * stvar(Y4c,I) * eT) + (purY4$ * nfBTY4c)

    CALL Respiration_fixed( I, fY4G3c, Srvar(Y4c,I) )

!..calculate mortalities................................................

    mort_act  = sdY4$ * eT
    mort_ox   = sdmO2Y4$ * (1.0 - eO) * eT
    mort_cold = sdcY4$ * EXP( ETW(I) * xdcY4$ )

    fY4Q6c = ( mort_act + mort_ox + mort_cold ) * stvar(Y4c,I)

    fY4Q1c = 0.0
    CALL Mortality( I, fY4Q6c, fY4Q1c, &
    Srvar(Y4c,I), SY4n, SY4p, qnYIc$, qpYIc$ )

!..adjust cnp excretion to maintain fixed ratio.........................


    CALL Adjust_fixed_nutrients ( Srvar(Y4c,I), SY4n, SY4p, qnYIc$, &
    qpYIc$, Srvar(K4n,I), Srvar(K1p,I), &
    Srvar(Q6c,I) )

!..calculate net flux into Q6...........................................

    CALL Calc_cnps_flux ( fY4Q6, Srvar(Q6c,I), Srvar(Q6n,I), &
    Srvar(Q6p,I), Srvar(Q6s,I) )

    RETURN
    END

    !***********************************************************************
!*  The subroutines responsible for setting the source terms          **
!***********************************************************************






    SUBROUTINE Y_uptake_fixed ( I, fluxc, netfluxc, p_exc$, p_dil$, &
    SYc, SYn, SYp, Sprey, qn, qp )
!!   This subroutine handles uptake of one fixed nutrient ratio state
!!   by another fixed ratio state and the resultant excretion to detritus
!!   and nutrients.
!!   IN: Gross uptake flux (c) from prey to predator........fluxc
!!       Excreted fraction of uptake........................p_exc$
!!       Dilution factor for excretion......................p_dil$
!!       Nutrient quotas of food............................qx
!!       Active compartment.................................I
!!   INTERMEDIATES: Excretion flux (cnp)....................excfluxx
!!   OUT: Net uptake flux (c)...............................netfluxc
!!        Source terms updated for Predator (cnp)...........SYx
!!                                 Prey (c).................Sprey
!!                                 Detritus (cnp)...........SQ6*
!!  * denotes variable from sesame common block
!.......................................................................

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'

    INTEGER    I
    REAL       fluxc, p_exc$, p_dil$, SYc, SYn, SYp, Sprey, &
    netfluxc, excfluxc, excfluxn, excfluxp, qn, qp


!..set net and excretion fluxes.........................................

    excfluxc = fluxc * p_exc$
    netfluxc = fluxc - excfluxc

    excfluxn = excfluxc * qn * p_dil$
    excfluxp = excfluxc * qp * p_dil$

!..set source terms.....................................................

    SYc = SYc + netfluxc
    SYn = SYn + fluxc * qn - excfluxn
    SYp = SYp + fluxc * qp - excfluxp
    SPrey = SPrey - fluxc

    Srvar(Q6c,I) = Srvar(Q6c,I) + excfluxc
    Srvar(Q6n,I) = Srvar(Q6n,I) + excfluxn
    Srvar(Q6p,I) = Srvar(Q6p,I) + excfluxp

!..excess nutrient retention is dealt with in adjust_fixed_nutrients....

    RETURN
    END







    SUBROUTINE Y_uptake_self ( I, fluxc, netfluxc, p_exc$, p_dil$, &
    SYc, SYn, SYp )
!!   This subroutine handles uptake of one fixed nutrient ratio state
!!   by another fixed ratio state and the resultant excretion to detritus
!!   and nutrients.
!!   IN: Gross uptake flux (c) from prey to predator........fluxc
!!       Excreted fraction of uptake........................p_exc$
!!       Dilution factor for excretion......................p_dil$
!!       Nutrient quota nitrogen............................qnYIc$ *
!!       Nutrient quota phosphate...........................qpYIc$ *
!!       Active compartment.................................I
!!   INTERMEDIATES: Excretion flux (cnp)....................excfluxx
!!   OUT: Net uptake flux (c)...............................netfluxc
!!        Source terms updated for Predator (cnp)...........SYx
!!                                 Detritus (cnp)...........SQ6*

! * denotes variable from sesame common block
!.......................................................................

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'

    INTEGER    I
    REAL       fluxc, p_exc$, p_dil$, SYc, SYn, SYp, &
    netfluxc, excfluxc, excfluxn, excfluxp


!..set net and excretion fluxes.........................................

    excfluxc = fluxc * p_exc$
    netfluxc = fluxc - excfluxc

    excfluxn = excfluxc * qnYIc$ * p_dil$
    excfluxp = excfluxc * qpYIc$ * p_dil$

!..set source terms.....................................................

    SYc = SYc - excfluxc
    SYn = SYn - excfluxn
    SYp = SYp - excfluxp

    Srvar(Q6c,I) = Srvar(Q6c,I) + excfluxc
    Srvar(Q6n,I) = Srvar(Q6n,I) + excfluxn
    Srvar(Q6p,I) = Srvar(Q6p,I) + excfluxp

!..note excess retention of nutrients will be adjusted in adjust_fixed_n..

    RETURN
    END







    SUBROUTINE Y_uptake_Q6 ( I, fluxc, netfluxc, p_exc$, p_dil$, &
    qnAQ6c, qpAQ6c, SYc, SYn, SYp )
!!   This subroutine handles uptake of variable nutrient ratio detritus
!!   by a fixed ratio state with the resultant excretion to detritus
!!   and nutrients.
!!   All silicate uptake is excreted, hence Q6s remains unchanged
!!   IN:  Gross uptake flux (c) from prey to predator.......fluxc
!!        Excreted fraction of uptake.......................p_exc$
!!        Dilution factor for excretion.....................p_dil$
!!        Quota of detrital nitrogen content available......qnAQ6c
!!        Quota of detrital phosphate content available.....qpAQ6c
!!        Fixed n:c quota for zoobenthos....................qnYIc$ *
!!        Fixed p:c quota for zoobenthos....................qpYIc$ *
!!        Active compartment................................I
!!   INTERMEDIATES:
!!        Net flux (cnp)....................................netfluxx
!!   OUT: Net uptake flux (c)...............................netfluxc
!!        Source terms updated for Predator (cnp)...........SYx
!!                                 Detritus (cnp)...........SQ6 *

! * denotes variable from sesame common block
!.......................................................................

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'

    INTEGER    I
    REAL       fluxc, p_exc$, p_dil$, SYc, SYn, SYp, &
    netfluxc, netfluxn, netfluxp, &
    qnAQ6c, qpAQ6c


!..set net and excretion fluxes.........................................

    netfluxc = fluxc * ( 1.0 - p_exc$ )
           
    netfluxn = fluxc * qnAQ6c * ( 1.0 - p_exc$*p_dil$ )
    netfluxp = fluxc * qpAQ6c * ( 1.0 - p_exc$*p_dil$ )

!..set source terms.....................................................

    SYc = SYc + netfluxc
    SYn = SYn + netfluxn
    SYp = SYp + netfluxp

    Srvar(Q6c,I) = Srvar(Q6c,I) - netfluxc
    Srvar(Q6n,I) = Srvar(Q6n,I) - netfluxn
    Srvar(Q6p,I) = Srvar(Q6p,I) - netfluxp

!..excess nutrient retention is dealt with in adjust_fixed_nutrients....

    RETURN
    END







    SUBROUTINE Y_uptake_pel ( I, fluxc, netfluxc, p_exc$, p_dil$, &
    qn, qp, qs, SYc, SYn, SYp, &
    SFoodc, SFoodn, SFoodp, SFoods )
!!   This subroutine handles uptake of a variable nutrient ratio pelagic
!!   food source by a fixed ratio benthic state with the resultant
!!   excretion to detritus and nutrients.
!!   IN:  Gross uptake flux (c) from prey to predator.......fluxc
!!        Excreted fraction of uptake.......................p_exc$
!!        Dilution factor for excretion.....................p_dil$
!!        Nutrient quota of food source (nps)...............qx
!!        Area of box.......................................Area$ *
!!        Volume of overlying box...........................Vol$ *
!!        Fixed n:c quota for zoobenthos....................qnYIc$ *
!!        Fixed p:c quota for zoobenthos....................qpYIc$ *
!!        Active compartment................................I
!!   INTERMEDIATES: Excretion flux (cnp)....................excfluxx
!!        Net flux (c)......................................netfluxc
!!        Gross flux (cnp)..................................fluxx
!!        Effective depth of overlying water column.........depth
!!   OUT: Net uptake flux (c)...............................netfluxc
!!        Source terms updated for Predator (cnp)...........SY
!!                                 Food source (cnps).......SFoodx
!!                                 Detritus (cnp)...........SQ6 *

! * denotes variable from sesame common block
!.......................................................................

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'

    INTEGER    I
    REAL       fluxc, fluxn, fluxp, fluxs, p_exc$, p_dil$, &
    SYc, SYn, SYp, SFoodc, SFoodn, SFoodp, SFoods, &
    netfluxc, excfluxc, excfluxn, excfluxp, &
    qn, qp, qs, depth


!..set net and excretion fluxes for carbon..............................

    netfluxc = fluxc * ( 1.0 - p_exc$ )
    excfluxc = fluxc - netfluxc
           
!..for nitrogen..

    fluxn = fluxc * qn
    excfluxn = fluxn * p_exc$ * p_dil$

!..phosphate..

    fluxp = fluxc * qp
    excfluxp = fluxp * p_exc$ * p_dil$

!..and silicate all of which is excreted..

    fluxs = fluxc * qs

!..set source terms.....................................................

    depth = pvol(I) / parea(I)

    SYc = SYc + netfluxc
    SYn = SYn + fluxn - excfluxn
    SYp = SYp + fluxp - excfluxp
    SFoodc = SFoodc - fluxc / depth
    SFoodn = SFoodn - fluxn / depth
    SFoodp = SFoodp - fluxp / depth
    SFoods = SFoods - fluxs / depth
    Srvar(Q6c,I) = Srvar(Q6c,I) + excfluxc
    Srvar(Q6n,I) = Srvar(Q6n,I) + excfluxn
    Srvar(Q6p,I) = Srvar(Q6p,I) + excfluxp
    Srvar(Q6s,I) = Srvar(Q6s,I) + fluxs


    RETURN
    END


    



    SUBROUTINE Y_uptake_var ( I, fluxc, netfluxc, p_exc$, p_dil$, &
    qn, qp, qs, SYc, SYn, SYp, &
    SFoodc, SFoodn, SFoodp, SFoods )
!!   This subroutine handles uptake of a variable nutrient ratio benthic
!!   food source by a fixed ratio benthic state with the resultant
!!   excretion to detritus and nutrients.
!!   IN:  Gross uptake flux (c) from prey to predator.......fluxc
!!        Excreted fraction of uptake.......................p_exc$
!!        Dilution factor for excretion.....................p_dil$
!!        Nutrient quota of food source (nps)...............qx
!!        Fixed n:c quota for zoobenthos....................qnYIc$ *
!!        Fixed p:c quota for zoobenthos....................qpYIc$ *
!!        Active compartment................................I
!!   INTERMEDIATES: Excretion flux (cnp)....................excfluxx
!!        Net flux (c)......................................netfluxc
!!        Gross flux (cnp)..................................fluxx
!!   OUT: Net uptake flux (c)...............................netfluxc
!!        Source terms updated for Predator (cnp)...........SY
!!                                 Food source (cnps).......SFoodx
!!                                 Detritus (cnp)...........SQ6 *

! * denotes variable from sesame common block
!.......................................................................

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'

    INTEGER    I
    REAL       fluxc, fluxn, fluxp, fluxs, p_exc$, p_dil$, &
    SYc, SYn, SYp, SFoodc, SFoodn, SFoodp, SFoods, &
    netfluxc, excfluxc, excfluxn, excfluxp, &
    qn, qp, qs


!..set net and excretion fluxes for carbon..............................

    netfluxc = fluxc * ( 1.0 - p_exc$ )
    excfluxc = fluxc - netfluxc
           
!..for nitrogen..

    fluxn = fluxc * qn
    excfluxn = fluxn * p_exc$ * p_dil$

!..phosphate..

    fluxp = fluxc * qp
    excfluxp = fluxp * p_exc$ * p_dil$

!..and silicate all of which is excreted..

    fluxs = fluxc * qs

!..set source terms.....................................................

    SYc = SYc + netfluxc
    SYn = SYn + fluxn - excfluxn
    SYp = SYp + fluxp - excfluxp
    SFoodc = SFoodc - fluxc
    SFoodn = SFoodn - fluxn
    SFoodp = SFoodp - fluxp
    SFoods = SFoods - fluxs
    Srvar(Q6c,I) = Srvar(Q6c,I) + excfluxc
    Srvar(Q6n,I) = Srvar(Q6n,I) + excfluxn
    Srvar(Q6p,I) = Srvar(Q6p,I) + excfluxp
    Srvar(Q6s,I) = Srvar(Q6s,I) + fluxs


    RETURN
    END
#else
    subroutine ben_zoo
    return
    end
#endif

