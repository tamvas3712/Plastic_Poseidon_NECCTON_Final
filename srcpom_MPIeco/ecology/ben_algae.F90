#ifdef ERSEM
!***********************************************************************
!*  FILE:  ben_algae.for               phyto-benthic submodels        **
!***********************************************************************
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  July 1998                                                         **
!***********************************************************************

    SUBROUTINE Ben_irradiance(I)
!!   This routine calculates the photosynthetically active ratio of
!!   incident to optimum light for the bottom of the given box


    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'

    integer :: I
    REAL :: xd, exfac, pIo, pIz, acfac, adfactor, derv, &
    velocity_factor, A1
!            pIo_noon, pIz_noon, pIo_pm, pIz_pm
         
    REAL :: beneps(N_COMP)
         
!..extra light extinction via self shading and resuspended detritus....

    velocity_factor = 1.0
    A1 = MAX(0.0,(stvar(A1c,I) - 200))
    A1 = A1*A1*A1
    benEPS(I) = epsA1$*A1*1E-5 + epsQI$*stvar(Q6c,I)*velocity_factor
           
    xd = xEPS(I) * pdepth(I) + benEPS(I)
    exfac = exp(-xd)
    acfac = pEIR_ACT$ / stvar(AIi,I)
           
    pIo = EIR(I) * acfac
    pIz = pIo * exfac
           
!       pIo_noon = noon_light(I) * acfac
!       pIz_noon = pIo_noon * exfac
           
!       pIo_pm = afternoon_light(I) * acfac
!       pIz_pm = pIo_pm * exfac
           
           
    eiAI(I) = sunq(I) * pIz
           
    adfactor = EXP( -xd )
    derv = MAX ( EIR(I)*pEIR_ACT$*adfactor, clAIi$ ) - stvar(AIi,I)
           
    Srvar(AIi,I) = Srvar(AIi,I) + ruAIi$ * derv
           
           
    RETURN
    end SUBROUTINE Ben_irradiance
           
           
           
    SUBROUTINE Ben_nutrient_limitation(I)
!!   Calculation of nutrient limitation for phytobenthic variables
!!   A1  Benthic diatoms
!!   Inputs: Calculated in Calc_nutrient_quotas
!!          qpAxc  current p:c ratio for Ax
!!          qnAxc  current n:c ratio for Ax
!!   Locals
!!          iN1Axp phosphate limitation on Ax
!!          iNIAxn nitrogen limitation on Ax
!!   Outputs
!!          iNIAx nutrient (N/P) limitation on Ax
!!          eN5A1 silicate limitation on A1

    implicit none
    include 'sesame.fcm'
    include 'benthos.fcm'
    REAL :: iN1A1p,iNIA1n
    integer :: I,J

    DATA j /0/

!..Phosphorus...........................................................

    iN1A1p = MIN(1., &
    MAX(0.,(qpA1c(I)-qplA1c$)/(xqcA1p$*qpRAIc$-qplA1c$)))

!..Nitrate and ammonium.................................................

    iNIA1n = MIN(1., &
    MAX(0.,(qnA1c(I)-qnlA1c$)/(xqcA1n$*qnRAIc$-qnlA1c$)))

!..Silicate.............................................................

    iN5A1(I) = MIN( 1.0, stvar(N5s,I) / (2.0 * chA1s$) )

!..N and P limitation may combine in a number of different ways.........
!..S limitation is treated in the benthic diatom routine................

    IF ( Blimnut$ == 0 ) THEN

        iNIA1(I) = ( iN1A1p * iNIA1n )**0.5

    ELSE IF ( Blimnut$ == 1 ) THEN

        iNIA1(I) = MIN( iN1A1p, iNIA1n )

    ELSE IF ( Blimnut$ == 2 ) THEN

        iNIA1(I) = 2.0/ ( 1.0/iN1A1p + 1.0/iNIA1n )

    END IF

    RETURN
    end SUBROUTINE Ben_nutrient_limitation



    SUBROUTINE Benthic_diatoms(I)
!!   This routine treats the processes mediated by siliceous? algae A1


    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    integer :: I

    REAL ::     eT, eTq, sumA1, sdoA1, seoA1, seaA1, sugA1, pe_Q6A1, &
    srsA1, sraA1, rugA1, sunA1, runA1, rumA1p, misA1p, &
    runA1p, rumA1n3, rumA1n4, rumA1n, misA1n, runA1n, &
    unit_conv

    REAL :: fa1q6c, fa1q1c, fa1g3c, fg3a1c, fa1q6p, fa1q1p, fn1a1p
    REAL :: fa1q6n, fa1q1n, fnia1n, fn3a1n, fn4a1n, fa1q6s, fa1n5s
    REAL :: fn5a1s


!..unit conversion (pelagic m3 to benthic m2) factor....................

    unit_conv = pvol(I) / parea(I)
           
!..calculate limitation factors.........................................

    eT = eTq(ETW(I), q10A1$)

!..Gross photosynthetic activity

    sumA1 = sumA1$*et*eiAI(I)*iN5A1(I)

!..Nutrient-stress lysis rate

    sdoA1 = (1./(iNIA1(I)+0.1))*sdoA1$

!..Excretion rate, as regulated by nutrient-stress

    seoA1 = sumA1*(1.-iNIA1(I))*(1.-pu_eaA1$)

!..activity dependent excretion

    seaA1 = sumA1*pu_eaA1$
    sugA1 = sumA1-seoA1-seaA1

!..partition beetween dissolved and particulate excretion/lysis

    pe_Q6A1 = MIN(qplA1c$/(qpA1c(I)+Zero$),qnlA1c$/(qnA1c(I)+Zero$))
    fA1Q6c = pe_Q6A1 *sdoA1*stvar(A1c,I)
    fA1Q1c = ((1.-pe_Q6A1) *sdoA1 + seoA1 + seaA1)*stvar(A1c,I)
     
!..Rest respiration rate

    srsA1 = et*srsA1$

!..Activity respiration rate

    sraA1 = sugA1*pu_raA1$

!..Total respiration flux

    fA1G3c = (srsA1+sraA1)*stvar(A1c,I)
     
!..Gross production as flux from CO2 to A1

    fG3A1c = sumA1*stvar(A1c,I)
    rugA1 = fG3A1c
     
!..Production and productivity

    sunA1 = sumA1-(seoA1+seaA1+srsA1+sraA1)        ! net productivity
    runA1 = sunA1*stvar(A1c,I)                           ! net production


!..Carbon Source equations

    Srvar(A1c,I) = Srvar(A1c,I)+fG3A1c-fA1G3c- &
    fA1Q6c-fA1Q1c
    Srvar(Q1c,I) = Srvar(Q1c,I)+fA1Q1c
    Srvar(Q6c,I) = Srvar(Q6c,I)+fA1Q6c
    IF ( iswBUDG$ == 1 ) THEN
        Srvar(G3c,I) = Srvar(G3c,I) - fG3A1c/12.0 &
        + fA1G3c/12.0
    END IF
          
!..Phosphorus flux through A1...........................................

!..Excretion loss of phosphorus

    fA1Q6p = fA1Q6c * qplA1c$
    fA1Q1p = sdoA1 * stvar(A1p,I) - fA1Q6p

!..Net phosphorus uptake

    rumA1p = qurA1p$ * stvar(N1p,I)*unit_conv * stvar(A1c,I)
    misA1p = xqpA1$ * qpRAIc$*stvar(A1c,I) - stvar(A1p,I)
    runA1p = runA1 * qpRAIc$*xqpA1$
    fN1A1p = MIN(rumA1p, runA1p+misA1p)

!..Source equations

    Srvar(A1p,I) = Srvar(A1p,I)+fN1A1p-fA1Q1p-fA1Q6p
    Srvar(N1p,I) = Srvar(N1p,I)-fN1A1p/unit_conv
    Srvar(Q1p,I) = Srvar(Q1p,I)+fA1Q1p
    Srvar(Q6p,I) = Srvar(Q6p,I)+fA1Q6p

!..Nitrogen flux through A1.............................................

!..Nitrogen loss by excretion

    fA1Q6n = fA1Q6c * qnlA1c$
    fA1Q1n = sdoA1 * stvar(A1n,I) - fA1Q6n

!..Net nitrogen uptake

    rumA1n3 = quA1n3$ * stvar(N3n,I)*unit_conv * stvar(A1c,I)
    rumA1n4 = quA1n4$ * stvar(N4n,I)*unit_conv * stvar(A1c,I)
    rumA1n = rumA1n3 + rumA1n4

    misA1n = xqnA1$ * qnRAIc$*stvar(A1c,I) - stvar(A1n,I)
    runA1n = runA1 * qnRAIc$*xqnA1$
    fNIA1n = MIN(rumA1n, runA1n + misA1n)

!..Partitioning over NH4 and NO3 uptake

    IF (fNIA1n > 0.0) THEN
        fN3A1n = fNIA1n * rumA1n3 / rumA1n
        fN4A1n = fNIA1n * rumA1n4 / rumA1n
    ELSE
        fN3A1n = 0.0
        fN4A1n = fNIA1n
    ENDIF

!..Source equations

    Srvar(A1n,I) = Srvar(A1n,I)+fN4A1n+fN3A1n- &
    fA1Q1n-fA1Q6n
    Srvar(N3n,I) = Srvar(N3n,I)-fN3A1n/unit_conv
    Srvar(N4n,I) = Srvar(N4n,I)-fN4A1n/unit_conv
    Srvar(Q1n,I) = Srvar(Q1n,I)+fA1Q1n
    Srvar(Q6n,I) = Srvar(Q6n,I)+fA1Q6n

!..Silicate flux through A1.............................................

!..Excretion loss of silicate

    fA1Q6s = sdoA1 * stvar(A1s,I)

!..Loss of excess silicate (qsA1c > qsA1c$)

    fA1N5s = MAX ( 0.0, qsA1c(I)-qsA1c$ ) * stvar(A1c,I)

!..Net silicate uptake

    fN5A1s = MAX ( 0.0, qsA1c$*sunA1*stvar(A1c,I)) - fA1N5s

!..Source equations

    Srvar(A1s,I) = Srvar(A1s,I) + fN5A1s - fA1Q6s
    Srvar(N5s,I) = Srvar(N5s,I) - fN5A1s/unit_conv
    Srvar(Q6s,I) = Srvar(Q6s,I) + fA1Q6s


    RETURN
    end SUBROUTINE Benthic_diatoms
#else
    subroutine ben_algae
    return
    end subroutine ben_algae
#endif

