        subroutine ox_dynamics
!!  Oxygen dynamics 
    IMPLICIT NONE
    include 'sesame.fcm'
    include 'ox.fcm'
    include 'pel.fcm'
        !LOCAL VARIABLES:
    real*8  ABT
    real*8  A1,A2,A3,A4,B1,B2,B3
    real*8  R,P,T,VIDEAL,ko2o
    integer I
    DATA A1/-173.4292/,A2/249.6339/,A3/143.3483/,A4/-21.8492/
    DATA B1/-0.033096/,B2/0.014259/,B3/-0.0017/
    DATA R/8.3145/,P/101325/,T/273.15/
!   calc volume of an ideal gas at standard temp (25C) and
!   pressure (1 atm)
    VIDEAL = (R * 298.15 / P) *1000.
        DO I = 1, N_COMP
        !  calc absolute temperature
            ABT = ETW(I) + T
            IF (ISWO2X.EQ.1) THEN
        !  old ERSEM saturation Formulation
                OSAT(I) = 31.25 * (475.-2.65*X1X(I)) / (33.5+ETW(I))
            ELSE IF (iswO2X .EQ. 2 ) THEN
        !  calc theoretical oxygen saturation for temp + salinity
        !  From WEISS 1970 DEEP SEA RES 17, 721-735.
        !  units of ln(ml(STP)/l)
                OSAT(I) = A1 + A2 * (100.d0/ABT) + A3 * dlog(ABT/100.d0) &
                + A4 * (ABT/100.d0)  &
                + X1X(I) * ( B1 + B2 * (ABT/100.d0) + B3 * ((ABT/100.d0)**2))
                !  convert units to ml(STP)/l then to mMol/m3
                OSAT(I) = exp( OSAT(I) )
                OSAT(I) = OSAT(I) * 1000. / VIDEAL
            ENDIF
            !  Surface Oxygen Flux
            IF (I.le.n_upper$) THEN
                if (wnd(i).gt.11.0) then
                    ko2o = sqrt((1953.4d0-128.0d0*etw(i)+3.9918d0*etw(i)**2-  &
                    0.050091d0*etw(i)**3)/660.d0) * (0.02383d0 * wnd(i)**3d0)
                else
                    ko2o = sqrt((1953.4d0-128.0d0*etw(i)+3.9918d0*etw(i)**2- &
                    0.050091d0*etw(i)**3)/660.d0) * (0.31d0 * wnd(i)**2d0)
                endif
                ! units of ko2 converted from cm/hr to m/day
                ko2o = ko2o*(24./100.)
                wsi(o2o,i) = wsi(o2o,i) + ko2o*(OSAT(I)-stvar(O2O,I))/pdepth(I)
            ENDIF
            !  Calculate Percentage Oxygen Saturation
            ESAT(I) = 100. * ( stvar(O2O,I) / OSAT(I) ) 
            !  Calculate Apparent Oxygen Utilisation mMol/m3
            !   +ve  = utilisation -ve = production
            AOU(I) = OSAT(I) - stvar(O2O,I)
            !       if(I.eq.4744)write(*,*)'DO',wsi(o2o,i),stvar(O2O,I),OSAT(I),& 
            !       wnd(I),ETW(I),X1X(I)
            ENDDO
        RETURN
    END SUBROUTINE ox_dynamics
        







subroutine Gasdyn(I)
!!  Oxygen and CO2 dynamics
    IMPLICIT NONE
    include 'sesame.fcm'
    include 'ox.fcm'
    include 'pel.fcm'
!INPUT PARAMETERS:
!    integer, intent(in) :: i
!    integer  ::k
!LOCAL VARIABLES:
    real*8    uptake, TCO2, Fwind, T, S, factor,k
    real*8    pco2water,fairco2, pist, pco2x, henry
    real*8    sc, ca, bc, cb
    real*8    zdep
!    real*8    b1,b2,b3,b4,year
    real*8    b1,b2,b3,b4
    integer I
!piston velocity
    pist = 4.8d0
    ! CO2 production per 24 hours (light and dark)
    fPTO3c(I) = fP1O3c(I) + fP2O3c(I) + fP3O3c(I) + fP4O3c(I) &
    + fB1O3c(I)  &
    + fZ4O3c(I)  &
    + fZ5O3c(I) + fZ6O3c(I)
    ! Total oxygen consumption
    fO2PTo(I) = fPTO3c(I)*urB1_O2$
    ! CO2 consumption
    fO3PTc(I) = fO3P1c(I)+fO3P2c(I)+fO3P3c(I)+fO3P4c(I)
    !  Oxygen production
    fPTO2o(I) = fO3PTc(I)*uB1c_O2$
    !  Biological oxygen consumption in the dark
    BOC1(I) = ( srsP1 * stvar(p1c,I) + srsP2 * stvar(p2c,I)  &
    + srsP3 * stvar(p3c,I) + srsP4 * stvar(p4c,I)  &
    + fB1O3c(I) + fZ4O3c(I)  &
    + fZ5O3c(I) + fZ6O3c(I) ) * urB1_O2$
    srvar(o2o,I) = srvar(o2o,I) + fPTO2o(I) - fO2PTo(I)
    srvar(o3c,I) = srvar(o3c,I)  &
    +(fPTO3c(I)/12.0d0 - fO3PTc(I)/12.0d0)*1000./pdens(I)
    !--change of alkalinity from biological processes
    srvar(talk,I) = srvar(talk,I)  &
    +(srvar(n4n,I)-srvar(n3n,I)-srvar(n1p,I))*1000./pdens(I)
    !..call carbonate cycle routines and air>water CO2 exchange...............
    IF ( iswCO2X .EQ. 1 ) THEN
        T = ETW(I)
    !    T = 15.
    !select a min value of sal to let the haltafal iteration converge easily
        S = MAX(X1X(I),30.0d0)
    !   S = 38.     
    !jth switch off infavour of new version
    ! Central North Sea Water
    !   IF(iswtalk.eq.1)   TA(I) = (2200.d0 + (S - 25.d0) * 10.d0) / 1.d6
    ! Southern Bight
    !   IF(iswtalk.eq.2)   write(6,*) 'Incorrect value of iswtalk, CHANGE!'
    !   IF(iswtalk.eq.2)   STOP           
    ! English Channel
    !   IF(iswtalk.eq.3)   write(6,*) 'Incorrect value of iswtalk, CHANGE!'
    !   IF(iswtalk.eq.3)   STOP           
    ! German Bight
    !   IF(iswtalk.eq.4)   write(6,*) 'Incorrect value of iswtalk, CHANGE!'
    !   IF(iswtalk.eq.4)   STOP           
    ! Skagerrak and Norwegian Coas
    !   IF(iswtalk.eq.5)   write(6,*) 'Incorrect value of iswtalk, CHANGE!'
    !   IF(iswtalk.eq.5)   STOP           
    ! North Atlantic Water
    !   IF(iswtalk.eq.6)   write(6,*) 'Incorrect value of iswtalk, CHANGE!'
    !   IF(iswtalk.eq.6)   STOP           
    !jth
    ! Calculate total alkalinity
    !    print *, 'iswtalk ', iswtalk
        IF(iswtalk.eq.1) THEN
            IF (S .GE. 34.65) THEN
                TA(I) =  (66.96*S - 36.803) / 1.0D6 ! From Bellerby & Canoba
            ELSE
                TA(I) = (3887.0-46.25*S) / 1.0D6 ! From Borges & Frankignoulle & Canoba
            END IF
        ELSE
            TA(I) = 94.85*S-1072./1.0D6  !Copin-Montegut for Mediterranean
            PRINT *, 'iswtalk out of bounds'
            STOP
        END IF
    !--Total Alkalinity as a state variable
        TA(I) = stvar(talk,I) / 1.0D6     
    !   TA(I) = stvar(talk,I) / (1.0D3 * pdens(I)) 
    !   TA(I) = 2600. / 1.0D6       
    !--convert mmol/m3 to mol/kg (divide by density)
    !   TCO2  = stvar(o3c,I) / (1.0D3 * pdens(I))
        TCO2  = stvar(o3c,I) / 1.0D6 
    !   TCO2  = 2400. / (1.0D3 * 1030.)
    !   print *, 'tco2 = ', tco2, o3c(i), i
        TOTA(I) = TA(I)*1.0D6
    !   if(I.eq.20460)write(*,*)'TEST-TA1',TA(I),S,TOTA(I),T
    !   if(I.eq.21161)write(*,*)'TEST-TA2',TA(I),S,TOTA(I),T
    !..This is the atmospheric value of PPM CO2.
    !   PCO2A(I) = 300.D0
    !   PCO2A(I) = 300.D0+float(nyears)*2.5
    !   b1=1.6450e-12
    !   b2=0.0168
    !   b3=278.8646
    !   b4=1.9055     
    !   year=1900+nyears-1+time/365.
    !   PCO2A(I) = b1 * exp(b2*year-b4)+b3 +3.
        PCO2A(I) = 375.0
    !   PCO2A(I) = 385.0
    !   PCO2A(I) = 800.D0
    !   PCO2A(I) = pco2a3 ! taken from interpolation of time series in pmlersem.F
        CALL CO2DYN ( TCO2,TA(I),T,S,UPTAKE,PCO2WATER,PHx(I), HENRY,  &
        PCO2X,I ,ca,bc,cb)
        PCO2W(I) = PCO2WATER*1.0D6
    !Get back to mmols C m-3 (use 10**6)
        Cco2(I) = PCO2X * 1.0D6
        CarbA(I)= ca*1.0d6
        Bicarb(I)=bc*1.0d6
        Carb(I) = cb*1.0d6
    !   if(I.eq.6000)write(*,*)'TEST-TCO2',stvar(talk,I),stvar(o3c,I),t,
    !      &s,real(PCO2W(I)),real(PHx(I))
    !   if(I.eq.6000)write(*,*)'TEST-TCO2',real(PCO2W(I)),real(PHx(I)),
    !      &real(pdens(I)),real(t),real(s),real(tco2),real(ta(I))
    !Call carbonate saturation state subroutine....... (added 8.5.08 Nancy)
        zdep=zdepth(I)
        CALL CaCO3_Saturation ( T,S,zdep, cb, Om_cal(I), Om_arg(I))
    !  for surface box only calculate air-sea flux
    !..Only call after 2 days, because the derivation of instability in the
    !..
        IF(I.le.n_upper$)THEN
            IF(iswASFLUX.EQ.1)THEN
                 !Liss and Merlivat air-sea flux
                 sc=2073.1-125.62*T+3.6276*T**2.0-0.0432190*T**3.0
                 IF ( WND(I) .LT. 3.6 ) THEN
                     FWIND = 0.17d0*WND(I) *(sc/600.d0)**(-2.d0/3.d0)
                 ELSE IF (( WND(I) .GE. 3.6 ) .AND.  &
                    ( WND(I) .LT. 13.0 )) THEN
                     FWIND = ( 2.85D0 *  WND(I) - 9.65D0 ) *(sc/600.d0)**(-0.5)
                 ELSE IF ( WND(I) .GE. 13.0 ) THEN
                     FWIND = ( 5.9D0 *  WND(I) - 49.3D0 ) *(sc/600.d0)**(-0.5)
                 END IF
                 FWIND = FWIND *24.d0/100.d0
                 UPTAKE =  FWIND * HENRY * ( PCO2A(I)/1.0D6 - PCO2WATER )
            ELSEIF(iswASFLUX.EQ.2)THEN
                sc=2073.1-125.62*T+3.6276*T**2.0-0.0432190*T**3.0
            !   Nightingale and Liss air-sea flux
                fwind =  (0.222d0 * wnd(I)**2d0 + 0.333d0 *  &
                wnd(I))*(sc/600.d0)**(-0.5)
                fwind=fwind*24.d0/100.d0   ! convert to m/day
                UPTAKE = fwind * HENRY * ( PCO2A(I)/1.0D6 - PCO2WATER )
            !   ELSEIF(iswASFLUX.EQ.3)THEN
            !   Woolf (2005) air-sea flux
            !   temporary estimates of viscosity and schmidt number
            !   visc(i)=(-0.7675d0*t/20.d0+1.8251d0)*1.0d-6
            !   if(i.eq.5)print*,'visc',visc(i),(-0.7675d0*t/20.d0+1.8251d0)*1.0d-6
            !   sc=visc(i)/((0.9037d0*t/20.d0+1.0532d0)*0.7961d-9)
            !   Wanninkhof 1992 , Jahne et al 1987b
            !   sc=2073.1d0-125.62d0*t+3.6276d0*t**2.d0-0.043219d0*t**3.d0
            !   mulitiply Schmidt number by diffusion from Jahne et at 1987 to give kinematic
            !   viscosity of the correct magnitude
            !   visc(i)=sc*5019.0d-9*exp(-19.51d3/(8.314d0*(t+273.15d0)))
            !   fwind=ustar(i)*(1.57d-4+5.55560d-11*hswave(i)/visc(i))*sqrt(600.d0/sc) ! in m/s
            !   fwind=fwind*86400.d0 ! in m/day
            !   UPTAKE = fwind * HENRY * ( PCO2A(I)/1.0D6 - PCO2WATER )
            !   if(i.eq.5)write(*,'(a9,4e12.4)')'tran v',fwind
            !   tranv(i) = fwind
            !   if(I.eq.5) write(6,'(a7,6e12.4)') 'wamco',hswave(i),ustar(i),sc,visc(i),t,wnd(i)
            ENDIF
                FAIRCO2 = UPTAKE * 1.0D6
                FAIRMG(I) = FAIRCO2 * 12.0D0
                srvar(O3C,I) = srvar(O3C,I) + FAIRCO2/pdepth(I)
            !   if(I.eq.1000)write(*,*)'TEST-FAIR',wnd(i),real(UPTAKE),
            !   & real(PCO2A(I)),real(PCO2WATER),fwind
            !   off if(I.eq.5) write(6,*) PCO2A(I)/1.0D6, PCO2WATER
            ENDIF
        ENDIF
    !   if(I.eq.13348.or.I.eq.598307)then
    !       write(*,*)'TEST-POI1',stvar(o3c,I),FAIRCO2,wnd(i),pdepth(I),&
    !           PCO2W(I),PCO2X,  &
    !           fPTO3c(I)/12.0d0 - fO3PTc(I)/12.0d0  &    
    !           fP1O3c(I) + fP2O3c(I) + fP3O3c(I) + fP4O3c(I),  &
    !           fB1O3c(I),fZ4O3c(I)+fZ5O3c(I)+fZ6O3c(I),fO3PTc(I)
    !   endif
    !   if(I.eq.13611.or.I.eq.598570)then
    !       write(*,*)'TEST-POI2',stvar(o3c,I),FAIRCO2,wnd(i),pdepth(I), &
    !           PCO2W(I),PCO2X, &
    !           fPTO3c(I)/12.0d0 - fO3PTc(I)/12.0d0 &
    !           fP1O3c(I) + fP2O3c(I) + fP3O3c(I) + fP4O3c(I), &
    !           fB1O3c(I),fZ4O3c(I)+fZ5O3c(I)+fZ6O3c(I),fO3PTc(I) 
    !   endif
        RETURN
    END SUBROUTINE Gasdyn
            








SUBROUTINE CO2dyn ( TCO2, TA, T, S, uptake, pco2, ph, henry, pco2x,III,ca,bc,cb)
!!      This subroutine calculates the partial pressure of CO2 (pCO2) at
!!      the ambient salinity, temperature, alkalinity and total CO2 and
!!      hence the CO2 exchange across the air sea interface.
    real*8 PRSS, PH, AKVAL, CONCS,      &
    TCO2, TA, T, S, PCO2, UPTAKE,PCO2X,   &
    SOLBTY,                               &
    A1, A2, A3, B1, B2, B3, TK, TK1, SOL1, SOL2,   &
    HENRY, ca, bc, cb
    INTEGER MCONC, MKVAL, ICONST, ICALC
    INTEGER III
    ! INPUT PARAMETERS:
    PARAMETER ( MCONC = 9,MKVAL = 4 )
    DIMENSION AKVAL(MKVAL), CONCS(MCONC)
    ICONST = 6
    PRSS = 1.0D0
    CONCS(1) = TCO2
    CONCS(2) = TA
    ICALC = 1
    CALL POLYCO(PRSS,T,S,CONCS,MCONC,AKVAL,MKVAL,ICALC,ICONST,III)
    PCO2   = CONCS(3)
    PH = CONCS(4)
    ca = CONCS(5)
    bc = CONCS(6)
    cb = CONCS(7)
    !..calculate solubility of CO2........................................
    TK = T + 273.15D0
    A1 = 0.0D0 - 60.2409D0
    A2 = 93.4517D0
    A3 = 23.3585D0
    B1 = 0.023517D0
    B2 = 0.0D0 - 0.023656D0
    B3 = 0.0047036D0
    TK1    = TK / 100.0D0
    SOL1   = A1 + (A2/TK1) + (A3*LOG(TK1))
    SOL2   = 36.4D0 * (B1 + (B2*TK1) + (B3*TK1*TK1))
    SOLBTY = EXP((SOL1 + SOL2))
    !     concentration of co2 = partial pressure of co2 * solubility
    PCO2X   = TCO2 / SOLBTY
    HENRY = AKVAL(1)
    RETURN
    END SUBROUTINE CO2dyn







SUBROUTINE POLYCO(PD,TD,SD,CONCS,NCONC,AKVAL,NKVAL,ICALC,ICONST,III)
!! MASTER SUBROUTINE FOR CALCULATION OF THE CO2 SYSTEM THERMODYNAMICS
!!
!! EXPLANATION OF POLYCO PARAMETERS
!!       P - PRESSURE IN ATMOSPHERES (P<>1 NOT YET CODED)
!!       T - TEMPERATURE IN DEG.C
!!       S - SALINITY IN PPT
!!      CONCS(1) - TOTAL C (MOL/KG)
!!      CONCS(2) - TOTAL ALKALINITY (MOL/KG)
!!      CONCS(3) - PCO2 (ATM)
!!      CONCS(4) - PH
!!      CONCS(5) - {H2CO3} (MOL/KG)
!!      CONCS(6) - {HCO3} (MOL/KG)
!!      CONCS(7) - {CO3} (MOL/KG)
!!        CONCS(8) - CARBONATE ALKALINITY  ) FOR ICONST = 4,5,6
!!        CONCS(9) - BORATE ALKALINITY     )       ONLY
!!         NCONC - SIZE OF CONCS ARRAY (7 FOR ICONST=1,2,3; 9 FOR ICONST
!!     AKVAL(1) - KP (HENRY'S LAW CONSTANT) (MOL/KG/ATM)
!!     AKVAL(2) - K1C (H2CO3 DISSOCIATION) (MOL/KG)
!!       AKVAL(3) - K2C (HCO3 DISSOCIATION) (MOL/KG)
!!       AKVAL(4) - KB (B(OH)3 DISSOCIATION) (MOL/KG)  FOR ICONST=4,5,6
!!        NKVAL - SIZE OF AKVAL ARRAY (3 FOR ICONST=1,2,3; 4 FOR ICONST=
!!        ICALC - SELECTION OF THE TWO INPUT PARAMETERS:
!!       ICALC = 1  TOTAL C AND ALKALINITY
!!       ICALC = 2  TOTAL C AND PCO2
!!       ICALC = 3  TOTAL C AND PH
!!       ICALC = 4  ALKALINITY AND PCO2
!!       ICALC = 5  ALKALINITY AND PH
!!       ICALC = 6  PCO2 AND PH
!!       ICALC = 7  CALCULATE CONSTANTS AKVAL ONLY
!!       ICONST - SELECTION OF PH SCALE AND COMPONENTS:
!!       ICONST = 1  NBS PH SCALE
!!       ICONST = 2  HANSSON'S SCALE (SWS WITHOUT FLUORIDE)
!!       ICONST = 3  SWS PH SCALE
!!       ICONST = 4  AS 1 BUT INCLUDING BORATE IN THE CALCULATION
!!       ICONST = 5  AS 2 BUT INCLUDING BORATE IN THE CALCULATION
!!       ICONST = 5  AS 3 BUT INCLUDING BORATE IN THE CALCULATION
!!  NOTE: FOR ICONST=1,2,3 CONCS(2) REPRESENTS CARBONATE ALKALINITY SINC
!!        BORATE IS NOT INCLUDED IN THE CALCULATION. FOR ICONST=4,5,6 CO
!!        REPRESENTS TOTAL ALKALINITY (CARBONATE + BORATE), THE COMPONEN
!!        WHICH ARE GIVEN IN CONCS(8) AND CONCS(9)
!      include 'sesame.fcm'
    real*8 PMIN, PMAX, SMIN, SMAX, TMIN, TMAX, CONCS,   &
    AKVAL, PD, TD, SD, P, T, S, BTOT
    INTEGER MINJC, MAXJC, MINJK, MAXJK, MINCAL, MAXCAL, MINCON,   &
    MAXCON, NCONC, NKVAL, ICALC, ICONST, IC
    LOGICAL BORON
    PARAMETER(MINJC=7,MAXJC=9,MINJK=3,MAXJK=4)
    PARAMETER(MINCAL=1,MAXCAL=7,MINCON=1,MAXCON=6)
    PARAMETER(PMIN=0.99999D0,PMAX=1.00001D0,SMIN=0.0D0,   &
    SMAX=40.0D0,TMIN=0.0D0,TMAX=40.0D0)
    DIMENSION CONCS(NCONC),AKVAL(NKVAL)
    integer III
    P = PD
    S = SD
    T = max(TD,Tmin)
!   IF(T.LT.TMIN.OR.T.GT.TMAX)WRITE (*,*) P, S, T, TMIN, TMAX
!jth      IF(P.LT.PMIN.OR.P.GT.PMAX) STOP'POLYCO - PRESSURE OUT OF RANGE'
!jth      IF(S.LT.SMIN.OR.S.GT.SMAX) STOP'POLYCO - SALINITY OUT OF RANGE'
!jth      IF(T.LT.TMIN.OR.T.GT.TMAX) STOP'POLYCO - TEMP. OUT OF RANGE'
!jth      IF(ICALC.LT.MINCAL.OR.ICALC.GT.MAXCAL)  &
!jth     &  STOP'POLYCO - ICALC OUT OR RANGE'
!jth      IF(ICONST.LT.MINCON.OR.ICONST.GT.MAXCON)  &
!jth     &  STOP'POLYCO - ICONST OUT OF RANGE'
    BORON=(ICONST.GT.3)
    IF(BORON) THEN
        IC=ICONST-3
        BTOT=0.0004128D0*S/35.0D0
!jth    IF(NCONC.NE.MAXJC) STOP'POLYCO - WRONG NCONC VALUE'
!jth    IF(NKVAL.NE.MAXJK) STOP'POLYCO - WRONG NKVAL VALUE'
    ELSE
        IC=ICONST
!jth    IF(NCONC.NE.MINJC) STOP'POLYCO - WRONG NCONC VALUE'
!jth    IF(NKVAL.NE.MINJK) STOP'POLYCO - WRONG NKVAL VALUE'
    ENDIF
    CALL CO2SET(P,T,S,AKVAL,NKVAL,IC)
    IF(ICALC.LT.MAXCAL)CALL CO2CLC(CONCS,NCONC,AKVAL,NKVAL,ICALC,BORON,BTOT,III)
    RETURN
    END SUBROUTINE POLYCO







SUBROUTINE CO2SET(P,T,S,AKVAL,NKVAL,IC)
!!  Routine to calculate CO2 system constants under the conditions set by
!!  P,S,T     (NOTE: PRESSURE <> 1ATM IS NOT YET CODED)
!!  I. Calculate constants at P=1 and S=0 using
!!     ln K0  =  A + B/TK + C ln TK
!!              (where TK is in Kelvin)
!!  II. Calculate constants at P=1 and salinity S using
!!     ln K  =  ln K0 + (a0 + a1/TK + a2 ln TK) S**1/2
!!        + (b0 + b1TK + b2TK**2) S
!!  The sources of the coefficients are as follows:
!!   IC=                  1                    2                  3
!!             (NBS pH scale)        (SWS pH scale       (SWS pH scale
!!                                    with no F)
!!   KP          WEISS (1974)           WEISS(1974)          WEISS(1974)
!!   K1C       MEHRBACH ACC. TO       HANSSON ACC. TO    HANSSON AND MEH
!!   K2C        MILLERO (1979)         MILLERO (1979)      ACC. TO DICKS
!!   KB                                                  AND MILLERO (1
!!                                                          (K1C AND K2C
!!                                                            HANSSON ACC
!!                                                             MILLERO (1
!!                                                               (KB ONLY
!   include 'sesame.fcm'
    IMPLICIT real*8 (A-H,O-Z)
    INTEGER MAXK, MAXCON, NKVAL, ICON, IC, IK
    PARAMETER(MAXK=4,MAXCON=3)
!   real*8,DIMENSION(:) :: A(MAXK),B(MAXK),C(MAXK)
!   real*8,DIMENSION(:) :: A0(MAXK,MAXCON),A1(MAXK,MAXCON),A2(MAXK,MAXCON)
!   real*8,DIMENSION(:) :: B0(MAXK,MAXCON),B1(MAXK,MAXCON),B2(MAXK,MAXCON)
!   real*8,DIMENSION(:) :: AKVAL(NKVAL)
    real*8 A(MAXK),B(MAXK),C(MAXK)
    real*8 A0(MAXK,MAXCON),A1(MAXK,MAXCON), &
    A2(MAXK,MAXCON)
    real*8 B0(MAXK,MAXCON),B1(MAXK,MAXCON), &
    B2(MAXK,MAXCON)
    real*8 AKVAL(NKVAL)
    real*8  P,T,S,VAL,TK
    DATA A/-167.8108D0, 290.9097D0, 207.6548D0, 148.0248D0/
    DATA B/9345.17D0, -14554.21D0, -11843.79D0, -8966.9D0/
    DATA C/23.3585D0, -45.0575D0, -33.6485D0, -24.4344D0/
    DATA (A0(1,ICON),ICON=1,MAXCON) /3*0.0D0/
    DATA (A0(2,ICON),ICON=1,MAXCON) /0.0221D0, 0.5709D0, -45.8076D0/
    DATA (A0(3,ICON),ICON=1,MAXCON) /0.9805D0, 1.4853D0, -39.5492D0/
    DATA (A0(4,ICON),ICON=1,MAXCON) /0.0473D0, 0.5998D0, 0.5998D0/
    DATA (A1(1,ICON),ICON=1,MAXCON) /3*0.0D0/
    DATA (A1(2,ICON),ICON=1,MAXCON) /34.02D0, -84.25D0, 1935.07D0/
    DATA (A1(3,ICON),ICON=1,MAXCON) /-92.65D0, -192.69D0, 1590.14D0/
    DATA (A1(4,ICON),ICON=1,MAXCON) /49.10D0, -75.25D0, -75.25D0/
    DATA (A2(1,ICON),ICON=1,MAXCON) /3*0.0D0/
    DATA (A2(2,ICON),ICON=1,MAXCON) /2*0.0D0,6.9513D0/
    DATA (A2(3,ICON),ICON=1,MAXCON) /2*0.0D0,6.1523D0/
    DATA (A2(4,ICON),ICON=1,MAXCON) /3*0.0D0/
    DATA (B0(1,ICON),ICON=1,MAXCON) /3*0.023517D0/
    DATA (B0(2,ICON),ICON=1,MAXCON) /0.0D0,-0.01632D0,-0.01566D0/
    DATA (B0(3,ICON),ICON=1,MAXCON) /-0.03294D0,-0.05058D0,-0.04997D0/
    DATA (B0(4,ICON),ICON=1,MAXCON) /0.0D0, -0.01767D0, -0.01767D0/
    DATA (B1(1,ICON),ICON=1,MAXCON) /3*-2.3656D-4/
    DATA (B1(2,ICON),ICON=1,MAXCON) /3*0.0D0/
    DATA (B1(3,ICON),ICON=1,MAXCON) /3*0.0D0/
    DATA (B1(4,ICON),ICON=1,MAXCON) /3*0.0D0/
    DATA (B2(1,ICON),ICON=1,MAXCON) /3*4.7036D-7/
    DATA (B2(2,ICON),ICON=1,MAXCON) /3*0.0D0/
    DATA (B2(3,ICON),ICON=1,MAXCON) /3*0.0D0/
    DATA (B2(4,ICON),ICON=1,MAXCON) /3*0.0D0/
    TK=T+273.15D0
!   DO IK=1,NKVAL
!       VAL=A(IK) + B(IK)/TK + C(IK)*LOG(TK)
!       VAL=VAL + (A0(IK,IC) + A1(IK,IC)/TK + A2(IK,IC)*LOG(TK))*DSQRT(S)
!       VAL=VAL + (A0(IK,IC) + A1(IK,IC)/TK + A2(IK,IC)*LOG(TK))*SQRT(S)
!       VAL=VAL + (B0(IK,IC) + B1(IK,IC)*TK + B2(IK,IC)*TK*TK)*S
!       AKVAL(IK)=EXP(VAL)
!   END DO
    AKVAL(1)=EXP(93.4517/(TK/100.)-60.2409+23.3585*LOG(TK/100.)+ &
    S*(0.023517-0.023656*(TK/100.)+0.0047036*(TK/100.)**2.) )
    AKVAL(2)=10.**(-1*(3670.7/TK -62.008+9.7944*LOG(TK)-0.0118*S+ &
    0.000116*S**2.))
    AKVAL(3)=10.**(-1*(1394.7/TK+4.777-0.0184*S+0.000118*S**2.))
    AKVAL(4)=EXP( (-8966.9 - 2890.53*SQRT(S)-77.942*S+1.728*S**1.5- &
    0.0996*S**2.)/TK + (148.0248+137.1942*SQRT(S)+1.62142*S) &
    +(-24.4344-25.085*SQRT(S)-0.2474*S)*LOG(TK) &
    +0.053105*SQRT(S)*TK)
100 continue
    RETURN
    END SUBROUTINE CO2SET





SUBROUTINE CO2CLC(CONCS,NCONC,AKVAL,NKVAL,ICALC,BORON,BTOT,III)
!!  ROUTINE TO CARRY OUT CO2 CALCULATIONS WITH 2 FIXED PARAMETERS ACCORDI
!!  THE EQUATIONS GIVEN BY PARKS(1969) AND SKIRROW (1975)
!!  WITH ADDITIONS FOR INCLUDING BORON IF BORON=.TRUE.
    include 'sesame.fcm'
    include 'ox.fcm'
    include 'pel.fcm'
!   IMPLICIT real*8 (A-H,O-Z)
    INTEGER NCONC, NKVAL, ICALC, II, KARL, LQ
!put counter in to check duration in convergence loop
    INTEGER             COUNTER,C_CHECK,C_SW,III
    real*8              CTOT,ALK,PCO2,PH,H2CO3,HCO3,CO3,ALKC
    real*8              ALKB,AKP,AK1C,AK2C,AKB,BTOT
    real*8              AKR,AHPLUS
    real*8              PROD,tol1,tol2,tol3,tol4,steg,fak
    real*8              STEGBY,Y,X,W,X1,Y1,X2,Y2,FACTOR,TERM,Z
!   real*8,DIMENSION(:) :: CONCS(NCONC),AKVAL(NKVAL),CONCS2(9),
    real*8 CONCS(NCONC),AKVAL(NKVAL),CONCS2(9), &
    AKVAL2(4)
!setup array to store old values of concs
!   real*8,DIMENSION(:) :: old_CONCS(NCONC)
    real*8 old_CONCS(NCONC)
    EQUIVALENCE (CTOT  , CONCS2(1)), (ALK   , CONCS2(2)),   &
    (PCO2  , CONCS2(3)), (PH    , CONCS2(4)),   &
    (H2CO3 , CONCS2(5)), (HCO3  , CONCS2(6)),   &
    (CO3   , CONCS2(7)), (ALKC  , CONCS2(8)),   &
    (ALKB  , CONCS2(9)),                        &
    (AKP   , AKVAL2(1)), (AK1C  , AKVAL2(2)),   &
    (AK2C  , AKVAL2(3)), (AKB   , AKVAL2(4))
    LOGICAL BORON,DONE
    ! include 'ox90.dat'
!  DERIVING PH REQUIRES FOLLOWING LOOP TO CONVERGE.
!  THIS SUBROUTINE RELIES ON CONVERGENCE.  IF THE ENVIRONMENTAL
!  CONDITIONS DO NOT ALLOW FOR CONVERGENCE (IN 3D MODEL THIS IS
!  LIKELY TO OCCUR NEAR LOW SALINITY REGIONS) THE MODEL WILL 
!  BE STUCK IN THE LOOP.  TO AVOID THIS A CONVERGENCE CONDITION
!  IS PUT IN PLACE TO SET A FLAGG OF -99 IN THE PH VAR FOR NON CONVEGENCE. 
!  THE MODEL IS THEN ALLOWED TO CONTINUE. 'COUNTER, C_SW,C_CHECK' ARE 
!  THE LOCAL VARS USED.
! C_SW = condition of convergence 0=yes, 1= no
! COUNTER = number of iterations
! C_CHECK = maximum number of iterations
!    
! SET COUNTER AND SWITCH TO ZERO AND OFF
    COUNTER=0
    C_SW=0
!  FROM EXPERIENCE IF THE ITERATIONS IN THE FOLLOWING DO LOOP
!  EXCEEDS 15 CONVERGENCE WILL NOT OCCUR.  THE OVERHEAD OF 25 ITERATIONS 
!  IS OK FOR SMALL DOMAINS WITH 1/10 AND 1/15 DEG RESOLUTION.
!  I RECOMMEND A LOWER VALUE OF 15 FOR HIGHER RESOLUTION OR LARGER DOMAINS.
    C_CHECK=50
    DO II=1,NCONC
        CONCS2(II)=CONCS(II)
!       IF CONVERGENCE IS NOT ACHIEVED THE LOCAL ARRAY CONCS MUST BE STORED TO 
!       ALLOW THE MODEL TO CONTINUE. THEREFORE ....
!       UPDATE OLD_CONCS
        old_CONCS(II)=CONCS(II)
    END DO
100 continue
        DO II=1,NKVAL
        AKVAL2(II)=AKVAL(II)
    END DO
110 continue
    AKR = AK1C/AK2C
    AHPLUS=10.0D0**(-PH)
    PROD=AKR*AKP*PCO2
    IF(BORON) THEN
        IF(ICALC.EQ.1.OR.ICALC.EQ.4) THEN
!       *** ALK, BTOT AND CTOT OR PCO2 FIXED ***
!       *** ITERATIVE CALCULATION NECESSARY HERE
!           SET INITIAL GUESSES AND TOLERANCE
            H2CO3=PCO2*AKP
            CO3=ALK/10.0D0
            AHPLUS=1.0D-8
            ALKB=BTOT
            TOL1=ALK/1.0D5
            TOL2=H2CO3/1.0D5
            TOL3=CTOT/1.0D5
            TOL4=BTOT/1.0D5
!           HALTAFALL iteration to determine CO3, ALKB, AHPLUS
            KARL=1
            STEG=2.0D0
            FAK=1.0D0
            STEGBY=0.4D0
            10 DONE=.TRUE.
        ! SET COUNTER UPDATE. FLAG 10 IS THE POINT OF RETURN FOR 
        ! THE CONVERGENCE CONDITION
            COUNTER=COUNTER+1
        ! CHECK IF CONVERGENCE HAS OCCURED IN THE NUMBER OF 
        ! ACCEPTABLE ITTERATIONS.  SET C_SW TO LET MODEL KNOW
        ! WHAT TO DO AT THE END OF THE SUBROUTINE
            if(counter.ge.c_check)then
                c_sw=1
                GOTO 123
            endif
                IF(ICALC.EQ.4) THEN
            !   *** PCO2 IS FIXED ***
                Y=AHPLUS*AHPLUS*CO3/(AK1C*AK2C)
                IF(ABS(Y-H2CO3).GT.TOL2) THEN
                    CO3=CO3*H2CO3/Y
                    DONE=.FALSE.
                ENDIF
            ELSEIF(ICALC.EQ.1) THEN
            !   *** CTOT IS FIXED ***
                Y=CO3*(1.0D0+AHPLUS/AK2C+AHPLUS*AHPLUS/(AK1C*AK2C))
                IF(ABS(Y-CTOT).GT.TOL3) THEN
                    CO3=CO3*CTOT/Y
                    DONE=.FALSE.
                ENDIF
            ENDIF
            Y=ALKB*(1.0D0+AHPLUS/AKB)
            IF(ABS(Y-BTOT).GT.TOL4) THEN
                ALKB=ALKB*BTOT/Y
                DONE=.FALSE.
            ENDIF
        ! Alkalinity is equivalent to -(total H+), so the sign of W is opposite
        ! to that normally used
            Y=CO3*(2.0D0+AHPLUS/AK2C)+ALKB
            IF(ABS(Y-ALK).GT.TOL1) THEN
                DONE=.FALSE.
                X=LOG(AHPLUS)
                W=SIGN(1.0D0,Y-ALK)
                IF(W.GE.0.0D0) THEN
                    X1=X
                    Y1=Y
                ELSE
                    X2=X
                    Y2=Y
                ENDIF
                LQ=KARL
                IF(LQ.EQ.1) THEN
                    KARL=2*NINT(W)
                ELSEIF(IABS(LQ).EQ.2.AND.(LQ*W).LT.0.) THEN
                    FAK=0.5D0
                    KARL=3
                ENDIF
                IF(KARL.EQ.3.AND.STEG.LT.STEGBY) THEN
                    W=(X2-X1)/(Y2-Y1)
                    X=X1+W*(ALK-Y1)
                ELSE
                    STEG=STEG*FAK
                    X=X+STEG*W
                ENDIF
                AHPLUS=EXP(X)
            ENDIF
        ! LOOP BACK TO FLAG=10 UNTIL CONVERGENCE HAS BEEN ACHIEVED 
        ! OR MAX NUMBER OF ITERATIONS (C_CHECK) HAS BEEN REACHED.
            IF(.NOT.DONE) GOTO 10
                HCO3=CO3*AHPLUS/AK2C
            IF(ICALC.EQ.4) THEN
                CTOT=H2CO3+HCO3+CO3
            ELSEIF(ICALC.EQ.1) THEN
                H2CO3=HCO3*AHPLUS/AK1C
                PCO2=H2CO3/AKP
            ENDIF
            PH=-LOG10(AHPLUS)
            ALKC=ALK-ALKB
        ELSEIF(ICALC.EQ.2) THEN
        !   *** CTOT, PCO2, AND BTOT FIXED ***
            Y=SQRT(PROD*(PROD-4.0D0*AKP*PCO2+4.0D0*CTOT))
            H2CO3=PCO2*AKP
            HCO3=(Y-PROD)/2.0D0
            CO3=CTOT-H2CO3-HCO3
            ALKC=HCO3+2.0D0*CO3
            AHPLUS=AK1C*H2CO3/HCO3
            PH=-LOG10(AHPLUS)
            ALKB=BTOT/(1.0D0+AHPLUS/AKB)
            ALK=ALKC+ALKB
        ELSEIF(ICALC.EQ.3) THEN
        !   *** CTOT, PH AND BTOT FIXED ***
            FACTOR=CTOT/(AHPLUS*AHPLUS+AK1C*AHPLUS+AK1C*AK2C)
            CO3=FACTOR*AK1C*AK2C
            HCO3=FACTOR*AK1C*AHPLUS
            H2CO3=FACTOR*AHPLUS*AHPLUS
            PCO2=H2CO3/AKP
            ALKC=HCO3+2.0D0*CO3
            ALKB=BTOT/(1.0D0+AHPLUS/AKB)
            ALK=ALKC+ALKB
        ELSEIF(ICALC.EQ.5) THEN
        !   *** ALK, PH AND BTOT FIXED ***
            ALKB=BTOT/(1.0D0+AHPLUS/AKB)
            ALKC=ALK-ALKB
            HCO3=ALKC/(1.0D0+2.0D0*AK2C/AHPLUS)
            CO3=HCO3*AK2C/AHPLUS
            H2CO3=HCO3*AHPLUS/AK1C
            PCO2=H2CO3/AKP
            CTOT=H2CO3+HCO3+CO3
        ELSEIF(ICALC.EQ.6) THEN
        !   *** PCO2, PH AND BTOT FIXED ***
            ALKB=BTOT/(1.0D0+AHPLUS/AKB)
            H2CO3=PCO2*AKP
            HCO3=H2CO3*AK1C/AHPLUS
            CO3=HCO3*AK2C/AHPLUS
            CTOT=H2CO3+HCO3+CO3
            ALKC=HCO3+2.0D0*CO3
            ALK=ALKC+ALKB
        ENDIF
    ELSE
        IF(ICALC.EQ.1) THEN
        !   *** CTOT AND ALK FIXED ***
            TERM=4.0D0*ALK+CTOT*AKR-ALK*AKR
            Z=SQRT(TERM*TERM+4.0D0*(AKR-4.0D0)*ALK*ALK)
            CO3=(ALK*AKR-CTOT*AKR-4.0D0*ALK+Z)/(2.0D0*(AKR-4.0D0))
            HCO3=(CTOT*AKR-Z)/(AKR-4.0D0)
            H2CO3=CTOT-ALK+CO3
            PCO2=H2CO3/AKP
            PH=-LOG10(AK1C*H2CO3/HCO3)
        ELSEIF(ICALC.EQ.2) THEN
        !   *** CTOT AND PCO2 FIXED ***
            Y=SQRT(PROD*(PROD-4.0D0*AKP*PCO2+4.0D0*CTOT))
            H2CO3=PCO2*AKP
            HCO3=(Y-PROD)/2.0D0
            CO3=CTOT-H2CO3-HCO3
            ALK=HCO3+2.0D0*CO3
            PH=-LOG10(AK1C*H2CO3/HCO3)
        ELSEIF(ICALC.EQ.3) THEN
        !   *** CTOT AND PH FIXED ***
            FACTOR=CTOT/(AHPLUS*AHPLUS+AK1C*AHPLUS+AK1C*AK2C)
            CO3=FACTOR*AK1C*AK2C
            HCO3=FACTOR*AK1C*AHPLUS
            H2CO3=FACTOR*AHPLUS*AHPLUS
            PCO2=H2CO3/AKP
            ALK=HCO3+2.0D0*CO3
        ELSEIF(ICALC.EQ.4) THEN
        !   *** ALK AND PCO2 FIXED ***
            TERM=SQRT((8.0D0*ALK+PROD)*PROD)
            CO3=ALK/2.0D0+PROD/8.0D0-TERM/8.0D0
            HCO3=-PROD/4.0D0+TERM/4.0D0
            H2CO3=PCO2*AKP
            CTOT=CO3+HCO3+H2CO3
            PH=-LOG10(AK1C*H2CO3/HCO3)
        ELSEIF(ICALC.EQ.5) THEN
        !   *** ALK AND PH FIXED ***
            HCO3=ALK/(1.0D0+2.0D0*AK2C/AHPLUS)
            CO3=HCO3*AK2C/AHPLUS
            H2CO3=HCO3*AHPLUS/AK1C
            PCO2=H2CO3/AKP
            CTOT=H2CO3+HCO3+CO3
        ELSEIF(ICALC.EQ.6) THEN
        !   *** PCO2 AND PH FIXED ***
            H2CO3=PCO2*AKP
            HCO3=H2CO3*AK1C/AHPLUS
            CO3=HCO3*AK2C/AHPLUS
            CTOT=H2CO3+HCO3+CO3
            ALK=HCO3+2.0D0*CO3
        ENDIF
    ENDIF
        DO II=1,NCONC
        CONCS(II)=CONCS2(II)
    END DO
120 continue
! C_SW IS SET AT 0 TO START
! THEN IF NON CONVERGENCE C_SW SET TO 1
    123 IF(C_SW.EQ.1)THEN
    !    IF(MASTER)THEN
    ! LOG FILE TO SHOW WHEN AND WHERE NON CONVERGENCE OCCURS.
    !        WRITE(6,*) 'ERRORLOG ',III,' ',(CONCS2(II),II=1,NCONC)
    !    ENDIF
            DO II=1,NCONC
        ! IF NON CONVERGENCE, THE MODEL REQUIRES CONCS TO CONTAIN USABLE VALUES.
        ! BEST OFFER BEING THE OLD CONCS VALUES WHEN CONVERGENCE HAS BEEN 
        ! ACHIEVED
            CONCS(II)=OLD_CONCS(II)
            END DO
121 continue
    ! SPECIFIC CARBONATE VALUES TO PUSH CODE ON THROUGH THE
    ! NON CONVERGENCE CONDITIONS
    ! PCO2W = 0 SO CO2 UPTAKE WILL BE ENCOURAGED
        CONCS(3)=stvar(O3C,III)*0.005D0/1.0D6
    ! -99 IS A FLAG TO SHOW WHEN AND WHERE NON CONVERGENCE OCCURED
    ! CONCS(4)=PH, OUTPUT OF -99 MEANS NON-CONVERGENCE
        CONCS(4)=-99.0d0
    !RESET SWITCH FOR NEXT CALL TO THIS SUBROUTINE
        C_SW=0
    ENDIF
    RETURN
    END SUBROUTINE CO2CLC






SUBROUTINE CaCO3_Saturation (Tc, S, D, CO3, Om_cal, Om_arg)
!! Subroutine to calculate the saturation state of calcite and aragonite    
!! Inputs:                                                               
!!  Tc      Temperature (C)                                 
!!  S       Salinity                                        
!!  D       Depth (m)                                       
!!  CO3     Carbonate ion concentration (mol.-l ie /1D6)    
!! Outputs                                                               
!!  Om_cal  Calite saturation                               
!!  Om_arg  Aragonite saturation                            
!! Intermediates                                                         
!!  K_cal   Stoichiometric solubility product for calcite   
!!  K_arg   Stoichiometric solubility product for aragonite 
!!  Ca      Calcium 2+ concentration (mol.kg-1) 
!!  P       Pressure (bars)
!! Source                                                                
!!   Zeebe & Wolf-Gladrow 2001 following Mucci (1983)                
!!   with pressure corrections from Millero (1995)                   
!!   Code tested against reference values given in Z & W-G           
    IMPLICIT None
    REAL*8 Tc, Tk, Kelvin, S, D, Ca, CO3
    REAL*8 logKspc, Kspc, Om_cal
    REAL*8 logKspa, Kspa, Om_arg
    REAL*8 tmp1, tmp2, tmp3
    REAL*8 dV, dK, P, R
    ! setup
    Kelvin = 273.15
    Tk = Tc + Kelvin 
    Ca = 0.01028    ! Currently oceanic mean value at S=25, needs refining)
    R = 83.131      !(cm3.bar.mol-1.K-1)
    P = D / 10.0    !pressure in bars
    ! calculate K for calcite
    tmp1 = -171.9065 - (0.077993*Tk) +  &
    (2839.319/Tk) + 71.595*log10(Tk) 
    tmp2 = + (-0.77712 + (0.0028426*Tk) + (178.34/Tk))*SQRT(S) 
    tmp3 = - (0.07711*S) + (0.0041249*(S**1.5))
    logKspc = tmp1 + tmp2 + tmp3
    Kspc = 10.0**logKspc
    ! correction for pressure for calcite
    IF ( D .GT. 0) THEN
        dV = -48.76 + 0.5304*Tc
        dK = -11.76/1.0D3 + (0.3692/1.0D3) * Tc
        tmp1 = -(dV/(R*Tk))*P + (0.5*dK/(R*Tk))*P*P
        Kspc = Kspc*exp(tmp1)
        logKspc = log10(Kspc)
    END IF
    ! calculate K for aragonite
    tmp1 = -171.945 - 0.077993*Tk + 2903.293 / Tk + 71.595* log10(Tk)
    tmp2 = + (-0.068393 + 0.0017276*Tk + 88.135/Tk)*SQRT(S)    
    tmp3 = - 0.10018*S + 0.0059415*S**1.5
    logKspa = tmp1 + tmp2 + tmp3
    Kspa = 10.0**logKspa
    ! correction for pressure for aragonite
    IF ( D .GT. 0) THEN
        dV = -46.00 + 0.5304*Tc
        dK = -11.76/1.0D3 + (0.3692/1.0D3) * Tc
        tmp1 = -(dV/(R*Tk))*P + (0.5*dK/(R*Tk))*P*P
        Kspa = Kspa*exp(tmp1)
        logKspa = log10(Kspa)
    END IF
    ! calculate saturation states
    Om_cal = (CO3 * Ca) / Kspc
    Om_arg = (CO3 * Ca) / Kspa
    RETURN
    END SUBROUTINE CaCO3_Saturation
                
