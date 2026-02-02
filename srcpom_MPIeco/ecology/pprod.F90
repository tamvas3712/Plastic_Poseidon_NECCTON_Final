#ifdef ERSEM
!***********************************************************************
!*  FILE: pprod.for        primary production submodels               **
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************




    SUBROUTINE  IRRADIANCE(I)
!!   This subroutine calculates the depth-integrated PAR and expresses
!!   this in eiPI(I).
!!   The change in IRROPT (optimal irradiance) due to daily variations is
!!   also calculated.
!!   The daily irradiance in W/m2 in each compartment is calculated in the
!!   physical submodel ndz-morf and passed in EIR(I).
!!   The extinction-coefficient EPS, (/m), also is calculated in ndz-morf
!!   and passed in xEPS(I).

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'pprod.fcm'

    integer :: I
    REAL :: afternoon_light, noon_light
    REAL :: pIRRZ, pIRR0
    REAL :: adfactor, addepth
    REAL :: xd, exfac, ez1, e01, e02, ez2, derivative
    REAL :: pirr0_noon, pirr0_afternoon
    REAL :: pirrz_noon, pirrz_afternoon,corr_irra,corr_irrb
    COMMON /light/ afternoon_light(n_compg), noon_light(n_compg)

    xd = xEPS(I)*pdepth(i)
    exfac = exp(-xd)

!..pEIR_EOW$ photosynthetically active fraction of the irradiance
!..ratio of light to optimum light at the surface and at 'depth' meters

    pIRR0 = EIR(I)*pEIR_EOW$/stvar(PIi,I)
    pIRRZ = pIRR0*exfac
    pirr0_noon = noon_light(i)*pEIR_EOW$/stvar(pii,i)
    pirr0_afternoon = afternoon_light(i)*pEIR_EOW$/stvar(pii,i)
    pirrz_noon = pirr0_noon*exfac
    pirrz_afternoon = pirr0_afternoon*exfac

     
    IF (iswLtyp$ == 0) THEN   ! Steele - Di Toro

        e01 = EXP(1.-pIRR0)
        ez1 = EXP(1.-pIRRZ)
        corr_irra = 6.*(ez1-e01)/xd
        corr_irrb = 0.

    ELSE IF (iswLtyp$ == 1) THEN   ! Steele

        e01 = EXP(1.-pirr0_noon)
        ez1 = EXP(1.-pirrz_noon)
        e02 = EXP(1.-pirr0_afternoon)
        ez2 = EXP(1.-pirrz_afternoon)
        CORR_IRRA = -(e01-ez1)/xd
        CORR_IRRB = -(e02-ez2)/xd

    ELSE IF (iswLtyp$ == 2) THEN   ! Ebenhoeh

        e01 = ATAN(pirr0_noon)
        ez1 = ATAN(pirrz_noon)
        e02 = ATAN(pirr0_afternoon)
        ez2 = ATAN(pirrz_afternoon)
        CORR_IRRA = 2.*(e01-ez1)/xd
        CORR_IRRB = 2.*(e02-ez2)/xd

    ELSE IF (iswLtyp$ == 3) THEN   ! ramp function

        IF (pirrz_noon >= 1.) THEN
            CORR_IRRA = 1.
        ELSE IF (pirr0_noon >= 1.) THEN
            CORR_IRRA = (LOG(pirr0_noon) + 1.0 - pirrz_noon)/xd
        ELSE
            CORR_IRRA = (pirr0_noon - pirrz_noon)/xd
        ENDIF
                  
        IF (pirrz_afternoon >= 1.) THEN
            CORR_IRRB = 1.
        ELSE IF (pirr0_afternoon >= 1.) THEN
            CORR_IRRB = (LOG(pirr0_afternoon) + 1.0 - pirrz_afternoon)/xd
        ELSE
            CORR_IRRB = (pirr0_afternoon - pirrz_afternoon)/xd
        ENDIF

    ENDIF

    eiPI(I)=sunq(i)*(corr_irra + 4.*corr_irrb)/6.
!       if(I.eq.1)write(*,*)'TESTLIGHT',EIR(I),pdepth(i),pirr0_noon,
!     & stvar(PIi,I),pIRR0,pirr0_afternoon,afternoon_light(i)

!..computation of the change in IRR_OPT
!..adaptation to the light in the depth adpdepth below surface

    addepth    = MIN(pdepth(I)/2.,addepth$)
    adfactor   = EXP(-xEPS(I)*addepth)
    derivative = MAX(EIR(I)*pEIR_EOW$*adfactor,clPIi$)-stvar(PIi,I)

!..Speed of adaptation is controlled by ruPIi$ ( 1: max, 0: zero )

    Srvar(PIi,I) = Srvar(PIi,I) + ruPIi$ * derivative

    RETURN
    END SUBROUTINE 

    
    SUBROUTINE Nutlim(I)
!!  Calculation of nutrient limitation for phytoplankton variables

    implicit none
    include 'sesame.fcm'
    include 'pprod.fcm'
    integer I,J
    REAL iNP1p,iNP2p,iNP3p,iNP4p, iNP1n,iNP2n,iNP3n,iNP4n

    DATA j /0/


!..Phosphorus internal limitation

    iNP1p = MIN(1.0, &
    MAX(0., (qpP1c(I)-qplP1c$) / (xqcP1p$*qpRPIc$-qplP1c$) ))
    iNP2p = MIN(1.0, &
    MAX(0., (qpP2c(I)-qplP2c$) / (xqcP2p$*qpRPIc$-qplP2c$) ))
    iNP3p = MIN(1.0, &
    MAX(0., (qpP3c(I)-qplP3c$) / (xqcP3p$*qpRPIc$-qplP3c$) ))
    iNP4p = MIN(1.0, &
    MAX(0., (qpP4c(I)-qplP4c$) / (xqcP4p$*qpRPIc$-qplP4c$) ))

!..Nitrogen internal limitation

    iNP1n = MIN(1.0, &
    MAX(0., (qnP1c(I)-qnlP1c$) / (xqcP1n$*qnRPIc$-qnlP1c$) ))
    iNP2n = MIN(1.0, &
    MAX(0., (qnP2c(I)-qnlP2c$) / (xqcP2n$*qnRPIc$-qnlP2c$) ))
    iNP3n = MIN(1.0, &
    MAX(0., (qnP3c(I)-qnlP3c$) / (xqcP3n$*qnRPIc$-qnlP3c$) ))
    iNP4n = MIN(1.0, &
    MAX(0., (qnP4c(I)-qnlP4c$) / (xqcP4n$*qnRPIc$-qnlP4c$) ))

!..Silicate external limitation

!       iNP1s(I) = MIN(1.0, stvar(N5s,I)/(stvar(N5s,I)+3.*chP1s$))
    iNP1s(I) = MIN(1.0, stvar(N5s,I)/(2.*chP1s$))


!..Combination of nutrient limitations:
!        Limnut$ = 0  multiplicative limitation is used
!        Limnut$ = 1  liebig ( most limiting ) is used
!        Limnut$ = 2

    IF ( Limnut$ .EQ. 0 ) THEN
        iNIP4(I) = (iNP4p * iNP4n)**.5
        iNIP3(I) = (iNP3p * iNP3n)**.5
        iNIP2(I) = (iNP2p * iNP2n)**.5
        iNIP1(I) = (iNP1p * iNP1n)**.5
    ELSE IF ( Limnut$ .EQ. 1 ) THEN
        iNIP4(I) = MIN(iNP4p, iNP4n)
        iNIP3(I) = MIN(iNP3p, iNP3n)
        iNIP2(I) = MIN(iNP2p, iNP2n)
        iNIP1(I) = MIN(iNP1p, iNP1n)
    ELSE IF ( Limnut$ .EQ. 2 ) THEN
        iNIP4(I) = 2.0 / (1.0/iNP4p + 1.0/iNP4n)
        iNIP3(I) = 2.0 / (1.0/iNP3p + 1.0/iNP3n)
        iNIP2(I) = 2.0 / (1.0/iNP2p + 1.0/iNP2n)
        iNIP1(I) = 2.0 / (1.0/iNP1p + 1.0/iNP1n)
    END IF

!..for diatoms

    iNIP1(I) = MIN( iNP1s(I), iNIP1(I) )

    RETURN
    END




    
    SUBROUTINE phyt1(I)
!!  Diatom dynamics

    implicit none
    include 'sesame.fcm'
    include 'pprod.fcm'

    integer I
    REAL sdoP1, sumP1, sugP1, seoP1, seaP1, sraP1, sunP1, runP1, rugP1
    REAL runP1p, misP1p, rumP1p
    REAL runP1n, misP1n, rumP1n, rumP1n3, rumP1n4
    REAL etP1(N_COMP), SDP1, pe_R6P1

    REAL fp1r1c, fp1r6p, fp1r1p, fp1r6n, fp1r1n, fp1r6s, fp1n5s
    REAL fn5p1s, fNIP1n

!..Regulation factors...................................................

!..Temperature response of diatoms
    IF (iswtlim$ .EQ. 1 ) THEN
        etP1(I) = q10P1$ * etw(I) / (etw(I) + 5.0)
    ELSE IF ( iswtlim$ .EQ. 0 ) THEN
        etP1(I) = q10P1$**(0.1*ETW(I)-1.0)
    END IF

!..Production...........................................................

!..Gross photosynthetic activity :
!      sumP1 = sumP1$*etP1(I)*eiPI(I)*iNP1s(I)
    sumP1 = sumP1$*etP1(I)*eiPI(I)*iNIP1(I)
     
!..Lysis and excretion (exudation)......................................

!..Nutrient-stress lysis rate :
    sdoP1 = (1./(iNIP1(I)+0.1))*sdoP1$
     
!..Excretion rate, as regulated by nutrient-stress
!      seoP1 = sumP1*(1.-iNIP1(I))*(0.4-pu_eaP1$)
    seoP1 = sumP1*(1.-iNIP1(I))*(0.8-pu_eaP1$)
!..activity-dependent excretion :
    seaP1 = sumP1*pu_eaP1$
    sugP1 = sumP1-seoP1-seaP1
     
!..Apportioning of LOC- and DET- fraction of excretion/lysis fluxes:
    pe_R6P1 = MIN(qplP1c$/(qpP1c(I)+Zero$),qnlP1c$/(qnP1c(I)+Zero$))
    fP1R6c(I) = pe_R6P1 *sdoP1*stvar(P1c,I)
    fP1R1c = ((1.-pe_R6P1) *sdoP1 + seoP1 + seaP1)*stvar(P1c,I)
     
!..Respiration..........................................................
     
!..Rest respiration rate :
    srsP1 = etP1(I)*srsP1$
     
!..Activity respiration rate :
    sraP1 = sugP1*pu_raP1$
     
!..Total respiration flux :
    fP1O3c(I) = (srsP1+sraP1)*stvar(P1c,I)
     
!..Gross production as flux from inorganic CO2 to P1 :
    fO3P1c(I) = sumP1*stvar(P1c,I)
    rugP1 = fO3P1c(I)
     
!..Production and productivity
    sunP1 = sumP1-(seoP1+seaP1+srsP1+sraP1)        ! net productivity
    runP1 = sunP1*stvar(P1c,I)                     ! net production

!..To save net production
    netP1(I) = runP1

!..Carbon Source equations
    Srvar(P1c,I) = Srvar(P1c,I)+fO3P1c(I)-fP1O3c(I)- &
    fP1R6c(I)-fP1R1c

    Srvar(R1c,I) = Srvar(R1c,I)+fP1R1c
    Srvar(R6c,I) = Srvar(R6c,I)+fP1R6c(I)

!..Phosphorus flux through P1...........................................

!..Excretion loss of phosphorus
    fP1R6p = fP1R6c(I) * qplP1c$
    fP1R1p = sdoP1 * stvar(P1p,I) - fP1R6p

!..Net phosphorus uptake
    rumP1p = qurP1p$ * stvar(N1p,I) * stvar(P1c,I)
    misP1p = xqpP1$ * qpRPIc$*stvar(P1c,I) - stvar(P1p,I)
    runP1p = runP1 * qpRPIc$*xqpP1$
    fN1P1p(I) = MIN(rumP1p, runP1p+misP1p)

!..Source equations
    Srvar(P1p,I) = Srvar(P1p,I)+fN1P1p(I)-fP1R1p-fP1R6p
    Srvar(N1p,I) = Srvar(N1p,I)-fN1P1p(I)
    Srvar(R1p,I) = Srvar(R1p,I)+fP1R1p
    Srvar(R6p,I) = Srvar(R6p,I)+fP1R6p

!..Nitrogen flux through P1.............................................

!..Nitrogen loss by excretion
    fP1R6n = fP1R6c(I) * qnlP1c$
    fP1R1n = sdoP1 * stvar(P1n,I) - fP1R6n

!..Net nitrogen uptake
    rumP1n3 = quP1n3$ * stvar(N3n,I) * stvar(P1c,I)
    rumP1n4 = quP1n4$ * stvar(N4n,I) * stvar(P1c,I)
    rumP1n = rumP1n3 + rumP1n4

    misP1n = xqnP1$ * qnRPIc$*stvar(P1c,I) - stvar(P1n,I)
    runP1n = runP1 * qnRPIc$*xqnP1$
    fNIP1n = MIN(rumP1n, runP1n + misP1n)

!..Partitioning over NH4 and NO3 uptake
    IF (fNIP1n .gt. 0.0) THEN
        fN3P1n(I) = fNIP1n * rumP1n3 / rumP1n
        fN4P1n(I) = fNIP1n * rumP1n4 / rumP1n
    ELSE
        fN3P1n(I) = 0.0
        fN4P1n(I) = fNIP1n
    ENDIF

!..Source equations
    Srvar(P1n,I) = Srvar(P1n,I)+fN4P1n(I)+fN3P1n(I)- &
    fP1R1n-fP1R6n
    Srvar(N3n,I) = Srvar(N3n,I)-fN3P1n(I)
    Srvar(N4n,I) = Srvar(N4n,I)-fN4P1n(I)
    Srvar(R1n,I) = Srvar(R1n,I)+fP1R1n
    Srvar(R6n,I) = Srvar(R6n,I)+fP1R6n

!..Silicate flux through P1.............................................

!..Excretion loss of silicate
    fP1R6s = sdoP1 * stvar(P1s,I)

!..Loss of excess silicate (qsP1c > qsP1c$)
    fP1N5s = MAX ( 0.0, qsP1c(I)-qsP1c$ ) * stvar(P1c,I)

!..Net silicate uptake
    fN5P1s = MAX ( 0.0, qsP1c$*sunP1*stvar(P1c,I)) - fP1N5s

!..Source equations
    Srvar(P1s,I) = Srvar(P1s,I) + fN5P1s - fP1R6s
    Srvar(N5s,I) = Srvar(N5s,I) - fN5P1s
    Srvar(R6s,I) = Srvar(R6s,I) + fP1R6s

!..sedimentation and resting stages.....................................

    SDP1 = resP1m$ * MAX(0., (esNIP1$ - iNIP1(I)) )
    SDvar(P1c,I) = SDvar(P1c,I) + SDP1
    SDvar(P1p,I) = SDvar(P1p,I) + SDP1
    SDvar(P1n,I) = SDvar(P1n,I) + SDP1
    SDvar(P1s,I) = SDvar(P1s,I) + SDP1

!      if(I.eq.1)write(*,*)'TESTPHYT',eiPI(I),iNIP1(I),
!     & stvar(n1p,I),stvar(p1c,I),sdvar(p1c,I),srvar(p1c,I)
    RETURN
    END

        SUBROUTINE phyt2(I)
!!   Flagellate dynamics

    implicit none
    include 'sesame.fcm'
    include 'pprod.fcm'
    integer I
    REAL sdoP2, sumP2, sugP2, seoP2, seaP2, sraP2, sunP2, runP2, rugP2
    REAL runP2p, misP2p, rumP2p
    REAL runP2n, misP2n, rumP2n, rumP2n3, rumP2n4
    REAL etP2(N_COMP), SDP2, pe_R6P2
     
    REAL fp2r1c, fp2r6p, fp2r1p, fp2r6n, fp2r1n, fnip2n

!..Regulation factors...................................................

!..Temperature response of diatoms
    IF (iswtlim$ .EQ. 1 ) THEN
        etP2(I) = q10P2$ * etw(I) / (etw(I) + 5.0)
    ELSE IF ( iswtlim$ .EQ. 0 ) THEN
        etP2(I) = q10P2$**(0.1*ETW(I)-1.0)
    END IF

!..Production...........................................................

!..Gross photosynthetic activity :
!      sumP2 = sumP2$*etP2(I)*eiPI(I)
    sumP2 = sumP2$*etP2(I)*eiPI(I)*iNIP2(I)

!..Lysis and excretion (exudation)......................................

!..Nutrient-stress lysis rate :
    sdoP2 = (1./(iNIP2(I)+0.1))*sdoP2$

!..Excretion rate, as regulated by nutrient-stress
!      seoP2 = sumP2*(1.-iNIP2(I))*(0.4-pu_eaP2$)
    seoP2 = sumP2*(1.-iNIP2(I))*(0.8-pu_eaP2$)
!..activity-dependent excretion :
    seaP2 = sumP2*pu_eaP2$
    sugP2 = sumP2-seoP2-seaP2
     
!..Apportioning of LOC- and DET- fraction of excretion/lysis fluxes:
    pe_R6P2 = MIN(qplP2c$/(qpP2c(I)+Zero$),qnlP2c$/(qnP2c(I)+Zero$))
    fP2R6c(I) = pe_R6P2*sdoP2*stvar(P2c,I)
    fP2R1c = ((1.-pe_R6P2) *sdoP2 + seoP2 + seaP2)*stvar(P2c,I)
     
!..Respiration..........................................................
     
!..Rest respiration rate :
    srsP2 = etP2(I)*srsP2$
     
!..Activity respiration rate :
    sraP2 = sugP2*pu_raP2$
     
!..Total respiration flux :
    fP2O3c(I) = (srsP2+sraP2)*stvar(P2c,I)

!..Gross production as flux from inorganic CO2 to P2 :
    fO3P2c(I) = sumP2*stvar(P2c,I)
    rugP2 = fO3P2c(I)

!..Production and productivity
    sunP2 = sumP2-(seoP2+seaP2+srsP2+sraP2)        ! net productivity
    runP2 = sunP2*stvar(P2c,I)                           ! net production
     
!..To save net production
    netP2(I) = runP2

!..Carbon Source equations
    Srvar(P2c,I) = Srvar(P2c,I)+fO3P2c(I)-fP2O3c(I)- &
    fP2R6c(I)-fP2R1c
    Srvar(R1c,I) = Srvar(R1c,I)+fP2R1c
    Srvar(R6c,I) = Srvar(R6c,I)+fP2R6c(I)

!..Phosphorus flux through P2...........................................

!..Excretion loss of phosphorus
    fP2R6p = fP2R6c(I) * qplP2c$
    fP2R1p = sdoP2 * stvar(P2p,I) - fP2R6p

!..Net phosphorus uptake
    rumP2p = qurP2p$ * stvar(N1p,I) * stvar(P2c,I)
    misP2p = xqpP2$ * qpRPIc$*stvar(P2c,I) - stvar(P2p,I)
    runP2p = runP2 * qpRPIc$*xqpP2$
    fN1P2p(I) = MIN(rumP2p, runP2p+misP2p)

!..Source equations
    Srvar(P2p,I) = Srvar(P2p,I)+fN1P2p(I)-fP2R1p-fP2R6p
    Srvar(N1p,I) = Srvar(N1p,I)-fN1P2p(I)
    Srvar(R1p,I) = Srvar(R1p,I)+fP2R1p
    Srvar(R6p,I) = Srvar(R6p,I)+fP2R6p

!..Nitrogen flux through P2.............................................

!..Nitrogen loss by excretion
    fP2R6n = fP2R6c(I) * qnlP2c$
    fP2R1n = sdoP2 * stvar(P2n,I) - fP2R6n

!..Net nitrogen uptake
    rumP2n3 = quP2n3$ * stvar(N3n,I) * stvar(P2c,I)
    rumP2n4 = quP2n4$ * stvar(N4n,I) * stvar(P2c,I)

    rumP2n = rumP2n3 + rumP2n4
    misP2n = xqnP2$ * qnRPIc$*stvar(P2c,I) - stvar(P2n,I)
    runP2n = runP2 * qnRPIc$*xqnP2$
    fNIP2n = MIN(rumP2n, runP2n + misP2n)

!..Partitioning over NH4 and NO3 uptake
    IF (fNIP2n .gt. 0.0) THEN
        fN3P2n(I) = fNIP2n * rumP2n3 / rumP2n
        fN4P2n(I) = fNIP2n * rumP2n4 / rumP2n
    ELSE
        fN3P2n(I) = 0.0
        fN4P2n(I) = fNIP2n
    ENDIF

!..Source equations
    Srvar(P2n,I) = Srvar(P2n,I)+fN4P2n(I)+fN3P2n(I)- &
    fP2R1n-fP2R6n
    Srvar(N3n,I) = Srvar(N3n,I)-fN3P2n(I)
    Srvar(N4n,I) = Srvar(N4n,I)-fN4P2n(I)
    Srvar(R1n,I) = Srvar(R1n,I)+fP2R1n
    Srvar(R6n,I) = Srvar(R6n,I)+fP2R6n

!..sedimentation and resting stages.....................................

    SDP2 = resP2m$ * MAX(0., (esNIP2$ - iNIP2(I)) )
    SDvar(P2c,I) = SDvar(P2c,I) + SDP2
    SDvar(P2p,I) = SDvar(P2p,I) + SDP2
    SDvar(P2n,I) = SDvar(P2n,I) + SDP2

    RETURN
    END

SUBROUTINE phyt3(I)
!!   Picoplankton dynamics

    implicit none
    include 'sesame.fcm'
    include 'pprod.fcm'
    integer I
    REAL sdoP3, sumP3, sugP3, seoP3, seaP3, sraP3, sunP3, runP3, rugP3
    REAL runP3p, misP3p, rumP3p
    REAL runP3n, misP3n, rumP3n, rumP3n3, rumP3n4
    REAL etP3(N_COMP), SDP3, pe_R6P3
     
    REAL fp3r1c, fp3r6p, fp3r1p, fp3r6n, fp3r1n, fnip3n

!..Regulation factors...................................................

!..Temperature response of diatoms
    IF (iswtlim$ .EQ. 1 ) THEN
        etP3(I) = q10P3$ * etw(I) / (etw(I) + 5.0)
    ELSE IF ( iswtlim$ .EQ. 0 ) THEN
        etP3(I) = q10P3$**(0.1*ETW(I)-1.0)
    END IF

!..Production...........................................................

!..Gross photosynthetic activity :
!      sumP3 = sumP3$*etP3(I)*eiPI(I)
    sumP3 = sumP3$*etP3(I)*eiPI(I)*iNIP3(I)

!..Lysis and excretion (exudation)......................................

!..Nutrient-stress lysis rate :
    sdoP3 = (1./(iNIP3(I)+0.1))*sdoP3$

!..Excretion rate, as regulated by nutrient-stress
!      seoP3 = sumP3*(1.-iNIP3(I))*(0.4-pu_eaP3$)
    seoP3 = sumP3*(1.-iNIP3(I))*(0.8-pu_eaP3$)

!..activity-dependent excretion :
    seaP3 = sumP3*pu_eaP3$
    sugP3 = sumP3-seoP3-seaP3
     
!..Apportioning of LOC- and DET- fraction of excretion/lysis fluxes:
    pe_R6P3 = MIN(qplP3c$/(qpP3c(I)+Zero$),qnlP3c$/(qnP3c(I)+Zero$))
    fP3R6c(I) = pe_R6P3*sdoP3*stvar(P3c,I)
    fP3R1c = ((1.-pe_R6P3) *sdoP3 + seoP3 + seaP3)*stvar(P3c,I)
     
!..Respiration..........................................................
     
!..Rest respiration rate :
    srsP3 = etP3(I)*srsP3$
     
!..Activity respiration rate :
    sraP3 = sugP3*pu_raP3$
     
!..Total respiration flux :
    fP3O3c(I) = (srsP3+sraP3)*stvar(P3c,I)

!..Gross production as flux from inorganic CO2 to P3 :
    fO3P3c(I) = sumP3*stvar(P3c,I)
    rugP3 = fO3P3c(I)

!..Production and productivity
    sunP3 = sumP3-(seoP3+seaP3+srsP3+sraP3)        ! net productivity
    runP3 = sunP3*stvar(P3c,I)                           ! net production

!..To save net production
    netP3(I) = runP3

!..Carbon Source equations
    Srvar(P3c,I) = Srvar(P3c,I)+fO3P3c(I)-fP3O3c(I)- &
    fP3R6c(I)-fP3R1c
    Srvar(R1c,I) = Srvar(R1c,I)+fP3R1c
    Srvar(R6c,I) = Srvar(R6c,I)+fP3R6c(I)
     
!..Phosphorus flux through P3...........................................

!..Excretion loss of phosphorus
    fP3R6p = fP3R6c(I) * qplP3c$
    fP3R1p = sdoP3 * stvar(P3p,I) - fP3R6p

!..Net phosphorus uptake
    rumP3p = qurP3p$ * stvar(N1p,I) * stvar(P3c,I)
    misP3p = xqpP3$ * qpRPIc$*stvar(P3c,I) - stvar(P3p,I)
    runP3p = runP3 * qpRPIc$*xqpP3$
    fN1P3p(I) = MIN(rumP3p, runP3p+misP3p)

!..Source equations
    Srvar(P3p,I) = Srvar(P3p,I)+fN1P3p(I)- &
    fP3R1p-fP3R6p
    Srvar(N1p,I) = Srvar(N1p,I)-fN1P3p(I)
    Srvar(R1p,I) = Srvar(R1p,I)+fP3R1p
    Srvar(R6p,I) = Srvar(R6p,I)+fP3R6p

!..Nitrogen flux through P3.............................................

!..Nitrogen loss by excretion
    fP3R6n = fP3R6c(I) * qnlP3c$
    fP3R1n = sdoP3 * stvar(P3n,I) - fP3R6n

!..Net nitrogen uptake
    rumP3n3 = quP3n3$ * stvar(N3n,I) * stvar(P3c,I)
    rumP3n4 = quP3n4$ * stvar(N4n,I) * stvar(P3c,I)
    rumP3n = rumP3n3 + rumP3n4

    misP3n = xqnP3$ * qnRPIc$*stvar(P3c,I) - stvar(P3n,I)
    runP3n = runP3 * qnRPIc$*xqnP3$
    fNIP3n = MIN(rumP3n, runP3n + misP3n)

!..Partitioning over NH4 and NO3 uptake
    IF (fNIP3n .gt. 0.0) THEN
        fN3P3n(I) = fNIP3n * rumP3n3 / rumP3n
        fN4P3n(I) = fNIP3n * rumP3n4 / rumP3n
    ELSE
        fN3P3n(I) = 0.0
        fN4P3n(I) = fNIP3n
    ENDIF

!..Source equations
    Srvar(P3n,I) = Srvar(P3n,I)+fN4P3n(I)+fN3P3n(I)- &
    fP3R1n-fP3R6n
    Srvar(N3n,I) = Srvar(N3n,I)-fN3P3n(I)
    Srvar(N4n,I) = Srvar(N4n,I)-fN4P3n(I)
    Srvar(R1n,I) = Srvar(R1n,I)+fP3R1n
    Srvar(R6n,I) = Srvar(R6n,I)+fP3R6n

!..sedimentation and resting stages.....................................

    SDP3 = resP3m$ * MAX(0., (esNIP3$ - iNIP3(I)) )
    SDvar(P3c,I) = SDvar(P3c,I) + SDP3
    SDvar(P3p,I) = SDvar(P3p,I) + SDP3
    SDvar(P3n,I) = SDvar(P3n,I) + SDP3

    RETURN
    END

SUBROUTINE phyt4(I)
!!   Dinoflagellates dynamics

    implicit none
    include 'sesame.fcm'
    include 'pprod.fcm'
    integer I
    REAL sdoP4, sumP4, sugP4, seoP4, seaP4, sraP4, sunP4, runP4, rugP4
    REAL runP4p, misP4p, rumP4p
    REAL runP4n, misP4n, rumP4n, rumP4n3, rumP4n4
    REAL etP4(N_COMP),SDP4, pe_R6P4
     
    REAL fp4r1c, fp4r6p, fp4r1p, fp4r6n, fp4r1n, fnip4n

!..Regulation factors...................................................

!..Temperature response of diatoms
    IF (iswtlim$ .EQ. 1 ) THEN
        etP4(I) = q10P4$ * etw(I) / (etw(I) + 5.0)
    ELSE IF ( iswtlim$ .EQ. 0 ) THEN
        etP4(I) = q10P4$**(0.1*ETW(I)-1.0)
    END IF

!..Production...........................................................

!..Gross photosynthetic activity :
!      sumP4 = sumP4$*etP4(I)*eiPI(I)
    sumP4 = sumP4$*etP4(I)*eiPI(I)*iNIP4(I)

!..Lysis and excretion (exudation)......................................

!..Nutrient-stress lysis rate :
    sdoP4 = (1./(iNIP4(I)+0.1))*sdoP4$

!..extra lysis rate, quadratic mortality (active only in P4):
    sdoP4 = sdoP4 + seoP4$ * stvar(P4c,I) * (stvar(P4c,I)/100.0)

!..Excretion rate, as regulated by nutrient-stress
!      seoP4 = sumP4*(1.-iNIP4(I))*(0.4-pu_eaP4$)
    seoP4 = sumP4*(1.-iNIP4(I))*(0.8-pu_eaP4$)
!..activity-dependent excretion :
    seaP4 = sumP4*pu_eaP4$
    sugP4 = sumP4-seoP4-seaP4
     
!..Apportioning of LOC- and DET- fraction of excretion/lysis fluxes:
    pe_R6P4 = MIN(qplP4c$/(qpP4c(I)+Zero$),qnlP4c$/(qnP4c(I)+Zero$))
    fP4R6c(I) = pe_R6P4*sdoP4*stvar(P4c,I)
    fP4R1c = ((1.-pe_R6P4) *sdoP4 + seoP4 + seaP4)*stvar(P4c,I)
     
!..Respiration..........................................................
     
!..Rest respiration rate :
    srsP4 = etP4(I)*srsP4$
     
!..Activity respiration rate :
    sraP4 = sugP4*pu_raP4$
     
!..Total respiration flux :
    fP4O3c(I) = (srsP4+sraP4)*stvar(P4c,I)

!..Gross production as flux from inorganic CO2 to P4 :
    fO3P4c(I) = sumP4*stvar(P4c,I)
    rugP4 = fO3P4c(I)

!..Production and productivity
    sunP4 = sumP4-(seoP4+seaP4+srsP4+sraP4)        ! net productivity
    runP4 = sunP4*stvar(P4c,I)                           ! net production
     
!..To save net production
    netP4(I) = runP4

!..Carbon Source equations
    Srvar(P4c,I) = Srvar(P4c,I)+fO3P4c(I)-fP4O3c(I)- &
    fP4R6c(I)-fP4R1c
    Srvar(R1c,I) = Srvar(R1c,I)+fP4R1c
    Srvar(R6c,I) = Srvar(R6c,I)+fP4R6c(I)

!..Phosphorus flux through P4...........................................

!..Excretion loss of phosphorus
    fP4R6p = fP4R6c(I) * qplP4c$
    fP4R1p = sdoP4 * stvar(P4p,I) - fP4R6p

!..Net phosphorus uptake
    rumP4p = qurP4p$ * stvar(N1p,I) * stvar(P4c,I)
    misP4p = xqpP4$ * qpRPIc$*stvar(P4c,I) - stvar(P4p,I)
    runP4p = runP4 * qpRPIc$*xqpP4$
    fN1P4p(I) = MIN(rumP4p, runP4p+misP4p)

!..Source equations
    Srvar(P4p,I) = Srvar(P4p,I)+fN1P4p(I)- &
    fP4R1p-fP4R6p
    Srvar(N1p,I) = Srvar(N1p,I)-fN1P4p(I)
    Srvar(R1p,I) = Srvar(R1p,I)+fP4R1p
    Srvar(R6p,I) = Srvar(R6p,I)+fP4R6p

!..Nitrogen flux through P4.............................................

!..Nitrogen loss by excretion
    fP4R6n = fP4R6c(I) * qnlP4c$
    fP4R1n = sdoP4 * stvar(P4n,I) - fP4R6n

!..Net nitrogen uptake
    rumP4n3 = quP4n3$ * stvar(N3n,I) * stvar(P4c,I)
    rumP4n4 = quP4n4$ * stvar(N4n,I) * stvar(P4c,I)
    rumP4n = rumP4n3 + rumP4n4

    misP4n = xqnP4$ * qnRPIc$*stvar(P4c,I) - stvar(P4n,I)
    runP4n = runP4 * qnRPIc$*xqnP4$
    fNIP4n = MIN(rumP4n, runP4n + misP4n)

!..Partitioning over NH4 and NO3 uptake
    IF (fNIP4n .gt. 0.0) THEN
        fN3P4n(I) = fNIP4n * rumP4n3 / rumP4n
        fN4P4n(I) = fNIP4n * rumP4n4 / rumP4n
    ELSE
        fN3P4n(I) = 0.0
        fN4P4n(I) = fNIP4n
    ENDIF

!..Source equations
    Srvar(P4n,I) = Srvar(P4n,I)+fN4P4n(I)+fN3P4n(I)- &
    fP4R1n-fP4R6n
    Srvar(N3n,I) = Srvar(N3n,I)-fN3P4n(I)
    Srvar(N4n,I) = Srvar(N4n,I)-fN4P4n(I)
    Srvar(R1n,I) = Srvar(R1n,I)+fP4R1n
    Srvar(R6n,I) = Srvar(R6n,I)+fP4R6n

!..sedimentation and resting stages.....................................

    SDP4 = resP4m$ * MAX(0., (esNIP4$ - iNIP4(I)) )
    SDvar(P4c,I) = SDvar(P4c,I) + SDP4
    SDvar(P4p,I) = SDvar(P4p,I) + SDP4
    SDvar(P4n,I) = SDvar(P4n,I) + SDP4

    RETURN
    END

#endif
