#ifdef ERSEM
!***********************************************************************
!*  FILE:  ben_phys.for              Physical benthic routines        **
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************

    SUBROUTINE Ben_In(I,f_Q7,f_Q6,f_Q1)
!!   This subroutine handles the sinking of P1,P2,P3,P4,R4,R8 from the lowest
!!   water compartments onto the sdiment and the transformation
!!   into the benthic state variables Q1, Q6
!!   The sinking from an upper to a lower water compartment is treated
!!   in "sdimentation" in Transport.
!.......................................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'struc.def'

!      RECORD /cnps/ f_Q7,f_Q6,f_Q1
    REAL :: f_Q7(4),f_Q6(4),f_Q1(4)
    REAL :: dum1, dum2
    REAL :: fsdP1,fsdP2,fsdP3, fsdP4,fsdR6,fsdPI,qQ1c,qQ7c &
    ,pe_R7P3$,pe_R7P4$
    integer :: I
    dum1 = 0.
    dum2 = 0.

    pe_R7P3$ =  0.05
    pe_R7P4$ =  0.05

!..Initialisation of f_Q6,f_Q1..........................................

    CALL Init_cnps_flux (f_Q7,wSI(Q7c,I),wSI(Q7n,I),wSI(Q7p,I),0.0)
    CALL Init_cnps_flux (f_Q6,wSI(Q6c,I),wSI(Q6n,I),wSI(Q6p,I), &
    wSI(Q6s,I))
    CALL Init_cnps_flux (f_Q1,wSI(Q1c,I),wSI(Q1n,I),wSI(Q1p,I),0.0)

!..P1 sinking into Q6 and Q1............................................

    fsdP1  = sdvar(P1c,I) / pdepth(I)
    qQ1c =  pe_R1P1$
    qQ7c =  pe_R7P1$

    CALL Deposit(I,fsdP1, qQ1c, qQ7c, stvar(P1c,I), stvar(P1n,I), &
    stvar(P1p,I), stvar(P1s,I), &
    wSO(P1c,I), wSO(P1n,I), wSO(P1p,I), wSO(P1s,I))

!..P2 sinking into Q6 and Q1............................................

    fsdP2 = sdvar(P2c,I) / pdepth(I)
    qQ1c =  pe_R1P2$
    qQ7c =  pe_R7P2$


    CALL Deposit(I,fsdP2, qQ1c, qQ7c, stvar(P2c,I), stvar(P2n,I), &
    stvar(P2p,I), dum1, &
    wSO(P2c,I), wSO(P2n,I), wSO(P2p,I), dum2)

!..P3 sinking into Q6 and Q1............................................

    fsdP3  = sdvar(P3c,I) / pdepth(I)
    qQ1c =  pe_R1P3$
    qQ7c =  pe_R7P3$

    CALL Deposit(I,fsdP3, qQ1c, qQ7c, stvar(P3c,I), stvar(P3n,I), &
    stvar(P3p,I), dum1, &
    wSO(P3c,I), wSO(P3n,I), wSO(P3p,I), dum2)

!..P4 sinking into Q6 and Q1............................................

    fsdP4 = sdvar(P4c,I) / pdepth(I)
    qQ1c =  pe_R1P4$
    qQ7c =  pe_R7P4$


    CALL Deposit(I,fsdP4, qQ1c, qQ7c, stvar(P4c,I), stvar(P4n,I), &
    stvar(P4p,I), dum1, &
    wSO(P4c,I), wSO(P4n,I), wSO(P4p,I), dum2)

!..R6 sinking into Q6...................................................

    fsdR6 = sdvar(R6c,I) / pdepth(I)
    qQ7c =  pe_R7R6$

    CALL Deposit(I, fsdR6, 0.0, qQ7c, stvar(R6c,I), stvar(R6n,I), &
    stvar(R6p,I), stvar(R6s,I), &
    wSO(R6c,I), wSO(R6n,I), wSO(R6p,I), wSO(R6s,I))

!..calculation of f_Q6 and f_Q1.........................................

    CALL Calc_cnps_flux (f_Q7,wSI(Q7c,I),wSI(Q7n,I),wSI(Q7p,I),0.0)
    CALL Calc_cnps_flux (f_Q6,wSI(Q6c,I),wSI(Q6n,I),wSI(Q6p,I), &
    wSI(Q6s,I))
    CALL Calc_cnps_flux (f_Q1,wSI(Q1c,I),wSI(Q1n,I),wSI(Q1p,I),0.0)

!..PIi sinking into sink............................................

    fsdPI = sdvar(PIi,I) / pdepth(I)
    wso(PIi,i) = wso(PIi,I) + fsdPI * stvar(PIi,I)
    RETURN
    end SUBROUTINE Ben_In

    



    


    SUBROUTINE Deposit( I, fsd, qQ1c, qQ7c, Pc, Pn, Pp, Ps, &
    wSOPc, wSOPn, wSOPp, wSOPs )
!!   This routine handles the division of the sdimentated material
!!   to Q1 and Q6 and updates the wsi/wso source terms.
!!   The fraction qQ1 goes to Q1
!.......................................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    REAL fsd, qQ1c, Pc, Pn, Pp, Ps, wSOPc, wSOPn, wSOPp, wSOPs
    REAL fsdc, fsdn, fsdp, fsds, uPB, qQ7c
    integer I
!..conversion factor for m3 to m2 units.................................

    uPB = pvol(I)/parea(I)

!..calc sdimentation fluxes............................................

    fsdc = fsd*Pc
    fsdn = fsd*Pn
    fsdp = fsd*Pp
    fsds = fsd*Ps

!..set 'source' terms...................................................

    wSI(Q6c,I) = wSI(Q6c,I) + fsdc*(1.0 - qQ1c- qQ7c) * uPB
    wSI(Q6n,I) = wSI(Q6n,I) + fsdn*(1.0 &
    - MIN(1.0, qQ1c* xR1n$) &
    - MIN(1.0, qQ7c* xR7n$)) * uPB
    wSI(Q6p,I) = wSI(Q6p,I) + fsdp*(1.0 &
    - MIN(1.0, qQ1c * xR1p$) &
    - MIN(1.0, qQ7c * xR7p$)) * uPB
    wSI(Q6s,I) = wSI(Q6s,I) + fsds * uPB

    wSI(Q1c,I) = wSI(Q1c,I) + fsdc * qQ1c * uPB
    wSI(Q1n,I) = wSI(Q1n,I) + fsdn * MIN(1.0, qQ1c * xR1n$) * uPB
    wSI(Q1p,I) = wSI(Q1p,I) + fsdp * MIN(1.0, qQ1c * xR1p$) * uPB

    wSI(Q7c,I) = wSI(Q7c,I) + fsdc * qQ7c * uPB
    wSI(Q7n,I) = wSI(Q7n,I) + fsdn * MIN(1.0, qQ7c * xR7n$) * uPB
    wSI(Q7p,I) = wSI(Q7p,I) + fsdp * MIN(1.0, qQ7c * xR7p$) * uPB

!..Here the flux must be added, too, because wSO-variables
!..will be subtracted

    wSOPc = wSOPc + fsdc
    wSOPn = wSOPn + fsdn
    wSOPp = wSOPp + fsdp
    wSOPs = wSOPs + fsds

    RETURN
    END






    SUBROUTINE Bioturbation(I)
!!   The bioturbation determines the thickness of the layer interspersd
!!   with detritus and depends on the activity of the deposit feeders and
!!   the benthic carnivores.
!!   The bioirrigation depends on the activity of the deposit feeders
!!   and the meiobenthos and increases the diffusion rates.
!!   The diffusion-enhancement-factor varies between 1. and 1. + mirr$
!.......................................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    REAL Ytur,Yirr,eMM
    integer I

!..Bio-turbation........................................................

    Ytur   = pturY2$ * fBTY2c
    Tur_enh(I) = 1.0 + mtur$ * eMM(Ytur, htur$)

!..Increase of detritus penetration depth due to bioturbation...........

    Srvar(D6m,I) = Srvar(D6m,I) +  Etur$ * Tur_enh(I) / stvar(D6m,I) &
    * (1.0 - EXP(-dtur$ / stvar(D6m,I) ))
    Srvar(D7m,I) = Srvar(D7m,I) +  Etur$ * Tur_enh(I) / stvar(D7m,I) &
    * (1.0 - EXP(-dtur$ / stvar(D7m,I) ))
    Srvar(D8m,I) = Srvar(D8m,I) +  Etur$ * Tur_enh(I) / stvar(D8m,I) &
    * (1.0 - EXP(-dtur$ / stvar(D8m,I) ))
    Srvar(D9m,I) = Srvar(D9m,I) +  Etur$ * Tur_enh(I) / stvar(D9m,I) &
    * (1.0 - EXP(-dtur$ / stvar(D9m,I) ))

    Srvar(D3m,I) = Srvar(D3m,I) +  Etur$ * Tur_enh(I) / stvar(D3m,I) &
    * (1.0 - EXP(-dtur$ / stvar(D3m,I) ))
    Srvar(D4m,I) = Srvar(D4m,I) +  Etur$ * Tur_enh(I) / stvar(D4m,I) &
    * (1.0 - EXP(-dtur$ / stvar(D4m,I) ))
    Srvar(D5m,I) = Srvar(D5m,I) +  Etur$ * Tur_enh(I) / stvar(D5m,I) &
    * (1.0 - EXP(-dtur$ / stvar(D5m,I) ))


!..Bio-irrigation.......................................................

    Yirr   = pirrY2$ * fBTY2c + pirrY4$ * fBTY4c
    Irr_enh(I) = irr_min$ + mirr$ * eMM(Yirr, hirr$)

    RETURN
    END
    




       
    SUBROUTINE Burying(I)
!! Burying of the benthos ??
!.......................................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    INCLUDE 'ben_records.fcm'

    REAL     AQ7c, qnAQ7c, qpAQ7c
    integer I

    CALL Init_cnps_flux ( fQ17Q7, Srvar(Q7c,I), Srvar(Q7n,I), &
    Srvar(Q7p,I), 0.0 )
    CALL AvQ7( I, d_tot$-Srvar(D3m,i), d_tot$, AQ7c, qnAQ7c, qpAQ7c )

    Srvar(Q7c,i)= Srvar(Q7c,i) - AQ7c
    Srvar(Q7n,i)= Srvar(Q7n,i) - AQ7c * qnAQ7c
    Srvar(Q7p,i)= Srvar(Q7p,i) - AQ7c * qpAQ7c

! only for mass balance check:

    Srvar(Q17c,i)= Srvar(Q17c,i) + AQ7c
    Srvar(Q17n,i)= Srvar(Q17n,i) + AQ7c * qnAQ7c
    Srvar(Q17p,i)= Srvar(Q17p,i) + AQ7c * qpAQ7c

    CALL Calc_cnps_flux ( fQ17Q7, Srvar(Q7c,I), Srvar(Q7n,I), &
    Srvar(Q7p,I), 0.0 )

    RETURN
    END





    SUBROUTINE Refractory_Distribution(I, fQ17Q7, fH1Q7, fH2Q7, f_Q7)
!!   Modification of the vertical detritus distribution
!.......................................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    INCLUDE 'struc.def'


!       RECORD /cnps/ fQ17Q7,fH1Q7,fH2Q7
!       RECORD /cnps/ f_Q7
    REAL fQ17Q7(4),fH1Q7(4),fH2Q7(4),f_Q7(4)
    REAL dy
    integer I,J
    J=0

!.......................................................................

! ue to bioturbation an amount is transported beyond the 30 cm depth!

    dy=d_tot$-Srvar(D3m,I)/2.0
    CALL Q7Distribution(I, fQ17Q7,   dy)
    CALL Q7Distribution(I, f_Q7,    0.0)

    CALL Q7Distribution(I, fH1Q7, stvar(D1m,I)*0.5)
    CALL Q7Distribution(I, fH2Q7, stvar(D3m,I)+stvar(D1m,I))

    RETURN
    END






    SUBROUTINE Detritus_distribution (I, fY1Q6, fY2Q6, fY3Q6, fY4Q6, &
    fY5Q6, fH1Q6, fH2Q6, f_Q6 )
!!   Modification of the vertical detritus distribution
!!   Y1 predators are considered to add half the detritus at the surface
!!   and half within the layer D1m (aerobic layer). Now removed due to
!!   re-instatement of Y5
!.......................................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    INCLUDE 'struc.def'


!       RECORD /cnps/ fY1Q6,fY2Q6,fY3Q6,fY4Q6,fY5Q6,fH1Q6,fH2Q6
!       RECORD /cnps/ f_Q6
    REAL fY1Q6(4),fY2Q6(4),fY3Q6(4),fY4Q6(4),fY5Q6(4) &
    ,fH1Q6(4),fH2Q6(4)
    REAL f_Q6(4)
    integer I,J
    J=0
!.......................................................................

    CALL Q6Distribution(I, f_Q6,    0.0)

    CALL Q6Distribution(I, fH1Q6, stvar(D1m,I)*0.5)
    CALL Q6Distribution(I, fH2Q6, stvar(D6m,I)+stvar(D1m,I))

    CALL Q6Distribution(I, fY2Q6, stvar(D6m,I)*0.5)
    CALL Q6Distribution(I, fY3Q6, dQ6Y3$/2.)
    CALL Q6Distribution(I, fY4Q6, dQ6Y4$/2.)

    RETURN
    END






    
    SUBROUTINE Q7Distribution(I,f_Q7,dY)
!!   Detritus added at depths dY changes the vertical distribution.
!!   Detritus flux: fQ7 (a record of 4 components)
!.......................................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'struc.def'
!      RECORD /cnps/ f_Q7
    REAL f_Q7(4)
    REAL dY, dY2
    integer I
! Sometimes Dim becomes larger than d_tot$
! If this happens a positive feed back is the consequence which results
! in unrealistic values of Dim
          
    dY2 = dY

    IF ((stvar(D3m,I) .GT. d_tot$) .AND. (f_Q7(1) .LT. 0.0)) &
    dY2 = d_tot$

    Srvar(D3m,I) = Srvar(D3m,I) + (dY2-stvar(D3m,I)) * &
    f_Q7(1) / stvar(Q7c,I)

    IF ((stvar(D4m,I) .GT. d_tot$) .AND. (f_Q7(2) .LT. 0.0)) &
    dY2 = d_tot$

    Srvar(D4m,I) = Srvar(D4m,I) + (dY2-stvar(D4m,I)) * &
    f_Q7(2) / stvar(Q7n,I)

    IF ((stvar(D5m,I) .GT. d_tot$) .AND. (f_Q7(3) .LT. 0.0)) &
    dY2 = d_tot$

    Srvar(D5m,I) = Srvar(D5m,I) + (dY2-stvar(D5m,I)) * &
    f_Q7(3) / stvar(Q7p,I)

          
!      dY2 = dY

!     IF ((D3m(I) .GT. d_tot$) .AND. (f_Q7.c .LT. 0.0)) dY2 = d_tot$

!      SD3m(I) = SD3m(I) + (dY2-D3m(I)) * f_Q7.c / Q7c(I)

!      IF ((D4m(I) .GT. d_tot$) .AND. (f_Q7.n .LT. 0.0)) dY2 = d_tot$

!      SD4m(I) = SD4m(I) + (dY2-D4m(I)) * f_Q7.n / Q7n(I)

!      IF ((D5m(I) .GT. d_tot$) .AND. (f_Q7.p .LT. 0.0)) dY2 = d_tot$

!      SD5m(I) = SD5m(I) + (dY2-D5m(I)) * f_Q7.p / Q7p(I)

    RETURN
    END








    SUBROUTINE Q6Distribution(I,f_Q6,dY)
!!   Detritus added at depths dY changes the vertical distribution.
!!   Detritus flux: fQ6 (a record of 4 components)
!.......................................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'struc.def'
!      RECORD /cnps/ f_Q6
    REAL f_Q6(4)
    REAL dY
    integer I
    Srvar(D6m,I) = Srvar(D6m,I) + (dY-stvar(D6m,I)) * &
    f_Q6(1) / stvar(Q6c,I)
    Srvar(D7m,I) = Srvar(D7m,I) + (dY-stvar(D7m,I)) * &
    f_Q6(2) / stvar(Q6n,I)
    Srvar(D8m,I) = Srvar(D8m,I) + (dY-stvar(D8m,I)) * &
    f_Q6(3) / stvar(Q6p,I)
    Srvar(D9m,I) = Srvar(D9m,I) + (dY-stvar(D9m,I)) * &
    f_Q6(4) / stvar(Q6s,I)

          
!      SD6m(I) = SD6m(I) + (dY-D6m(I)) * f_Q6.c / Q6c(I)
!      SD7m(I) = SD7m(I) + (dY-D7m(I)) * f_Q6.n / Q6n(I)
!      SD8m(I) = SD8m(I) + (dY-D8m(I)) * f_Q6.p / Q6p(I)
!      SD9m(I) = SD9m(I) + (dY-D9m(I)) * f_Q6.s / Q6s(I)

    RETURN
    END



          
    REAL FUNCTION benthic_morfology(mode,boxnr)

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'nut_morf.fcm'
    INTEGER mode, boxnr, iporo, ipM1
    PARAMETER (iporo=1,ipM1=2)


    IF (mode.eq.iporo) then
        benthic_morfology=poro$(boxnr)
    ELSE IF (mode.eq.ipM1) then
        benthic_morfology=pM1$(boxnr)
    END IF
          
    RETURN
    END
    real function calculate_adsorption(mode,i,from,to)
! alculate average adsorption from depth 'from' to depth 'to' for box i
! his routine is used to calculate the adsorption according the distribution
! f detritus. The distribution of the detritus determines the distribution
! f the bacteria.
    implicit none
    integer mode
    real from,to

    include 'sesame.fcm'
    include 'ndznut_nioz.fcm'

    real benthic_morfology,integral_exp
    external benthic_morfology,integral_exp

    real r,s,a,b,alfa6c,alfa7c,pM_1,pM_2
    integer I

    if (mode.eq.1) then
        pM_1=pM1$      +1
        if (N_COMP-N_UPPER$.gt.1) pM_1=benthic_morfology(2,i)+1
        pM_2=pm11$+1
    else
        pM_1=pM4$+1
        pM_2=pM4$+1
    endif

    alfa6c=1./stvar(D6m,I)
    alfa7c=1./stvar(D3m,I)
    a=0.0
    b=0.0


    if (from.lt.stvar(D2m,I)) then
        s=min(to,max(stvar(D2m,I),from))
        r=integral_exp(-alfa6c,s-from)+integral_exp(-alfa7c,s-from)
        a=a+r
        b=b+r*pM_1
    endif
    if (to.gt.stvar(D2m,I)) then
        s=max(from,stvar(D2m,I))
        r=exp(-alfa6c*(s-from))* integral_exp(-alfa6c,to-s) &
        +exp(-alfa7c*(s-from))* integral_exp(-alfa7c,to-s)
        a=a+r
        b=b+r*pM_2
    endif

    calculate_adsorption=b/a
    return
    end

    real function integral_exp(alfa,d)
    implicit none

    real alfa,d


    integral_exp= (exp(alfa*d)-1.)/alfa

    return
    end


#else
    subroutine ben_phys
    return
    end
#endif
