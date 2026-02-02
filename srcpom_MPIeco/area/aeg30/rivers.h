
!--For Interannual river inputs---------------------------------------------

!---RIVERS and DARDANELLES discharge and nutrients data
    integer :: nyr,iyr0,nsc,nriver,nriverpoi,ndard
    parameter (nyr=21,iyr0=1980,nsc=1)


!--SPECIFY #rivers, their location and inputs

! #rivers and river points
    parameter (nriver=6,nriverpoi=9,ndard=1)
! location of rivers
    dimension ir(nriverpoi),jr(nriverpoi),npoi(nriver) !river
    dimension id(ndard),jd(ndard) !dard

! water and nutrient conc at time
    dimension rivval(nriver),qval(nriver)
! clim average of runoff
    dimension roff(nriver)
! clim average nutrient loads (SESAME)
    dimension sesloadno3(nriver),sesloadpo4(nriver)
! monthly anomaly
    dimension rivqmo(nriver,12),rivpo4mo(nriver,12), &
    rivno3mo(nriver,12),rivnh4mo(nriver,12), &
    rivpo4moav(12),rivno3moav(12)

! annual data
    dimension rivqyr(nriver),rivpo4yr(nriver), &
    rivno3yr(nriver),rivnh4yr(nriver),rivsio2yr(nriver), &
    rivdocyr(nriver),rivpocyr(nriver),rivdonyr(nriver), &
    rivponyr(nriver),rivdopyr(nriver),rivpopyr(nriver), &
    rivposiyr(nriver), &
    rivdicyr(nriver),rivtalkyr(nriver),rivcuyr(nriver)

    real :: DARD_SST(12),DARD_CHLA(12)
    real :: DARD_CHLAAV(12) !MODIS LONG-TERM AVERAGE
    real :: DARD_CHLA_00_07(12*8)

!--rivers

    DATA IR/96,97,98, & ! Axios
    197,197,  & ! Evros
    133,      & ! Strymon
    161,      & ! Nestos
    98,       & ! Pinios
    95/       !Aliakmon
    DATA JR/304,304,304, &
    310,311, &
    312, &
    315, &
    286, &
    303/
!               Axios, Evros, Strimon, Nestos , Pinios, Aliakmon

! dardan
    DATA ID/202/
    DATA JD/290/

    DATA NPOI/3,2,1,1,1,1/
! ________________________________________________________________

    data roff/181.,  215.,  82.,  32., 21.3, 57./ ! m**3/sec
!               Axios, Evros, Strimon, Nestos , Pinios,Aliakmon

    data sesloadpo4/2940.,6500.,1830.,770.,990.,200./ !tn/yr~mmolP/s average(1960-2000)
    data sesloadno3/6410.,57420.,11370.,3610.,3300.,1880./!tn/yr x 2.26=mmolN/s

!             Axios,Evros,Strimon,Nestos,Pinios,Aliakmon

! MONTHLY MEAN RUNOFF DATA (anomaly: Qmon=roff*rivqmo)

    DATA RIVQMO(1,1:12)/   & ! AXIOS average from 1997-2000 period ,annual=97.4
    1.5,1.07,1.73,2.16,1.7,0.67,0.3,0.195,0.37,0.47,0.67,1.15/

! MONTHLY MEAN RIVER NUTRIENT DATA (not used)

!--AXIOS average from 1997-1999
!      DATA RIVPO4MO(1,1:12)/14.3,14.6,18.2,12.2,11.2,10.,
!     &              9.6,20.1,15.7,12.3,23.2,20.9/
!      DATA RIVNH4MO(1,1:12)/13.3,11.8,8.6,25.4,2.2,13.95,
!     &              27.96,7.86,23.0,24.75,14.6,8.5/
!      DATA RIVNO3MO(1,1:12)/128.2,148.0,140.5,49.1,84.1,61.1,
!     &                      22.3,48.4,131.8,56.8,121.4,106.4/

!- MONTHLY MEAN AVERAGE NUTRIENT CONC SEASONAL Anomaly

    DATA RIVNO3MOAV(1:12)/1.36,1.18,1.18,1.00,0.90,0.80,0.68, &
    0.71,0.87,0.98,1.13,1.3/

    DATA RIVPO4MOAV(1:12)/0.98,1.03,1.00,0.78,0.80,0.89,0.83, &
    1.04,1.25,1.23,1.07,1.10/


!       data rper,rshift,pi/365.,-60.,3.14167/

    data redCP,redCN/106.,6.625/ ! x 12
    data redPC,redNC/0.00943,0.150943/
    data unitP,unitN,unitSi,unitPO4,unitNO3,unitNH4,unitSiO2,unitC/ &
    32.26,71.43, 35.71, 10.52, 16.13,  55.55,  16.7,    83.3/

              
! ANNUAL MEAN VALUES
              
! NAEG rivers (from Skoulikidis 1993,1998,2002)
! convert from mgr/lt to mmol/m3
!-(multiply with 32.26 for P, 71.43 for N, 35.7 for Si)
!-(or with 10.52 for PO4, 16.13 for NO3, 16.7 for SiO2)

!--AXIOS RIVER
    DATA RIVPO4YR(1)/16.5/  ! 1.57*unitPO4
    DATA RIVNO3YR(1)/78.7/  ! 4.88*unitNO3
    DATA RIVNH4YR(1)/7.87/
    DATA RIVSiO2YR(1)/167.8/ ! 10.05*unitSiO2
    DATA RIVDOCYR(1)/790./  ! 1.39*unitC-600.
    DATA RIVPOCYR(1)/489./   ! 0.49*unitC/
    DATA RIVDONYR(1)/12.5/  ! 0.12 x TN= 0.16 x NO3(78)
    DATA RIVPONYR(1)/12.5/   ! 0.12 x TN= 0.16 x NO3(78)/
    DATA RIVDOPYR(1)/3.9/   ! 0.15 x TP= 0.3 x PO4(13)
    DATA RIVPOPYR(1)/3.9/   ! 0.15 x TP= 0.3 x PO4(13)
    DATA RIVPOSiYR(1)/30.24/ ! 0.18 x SiO2(168)
    DATA RIVDICYR(1)/3180./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(1)/3218./! calc. from (DIC,pCO2,pH etc from Skoul.)

!--EVROS RIVER
    DATA RIVPO4YR(2)/1.3/  ! SESAME(270 tn/yr | Q= 215m3/s)
    DATA RIVNO3YR(2)/100./ ! SESAME(9460 tn/yr *2.26 | Q= 215m3/s)
    DATA RIVNH4YR(2)/6.63/
    DATA RIVSiO2YR(2)/192.72/ ! 11.54*unitSiO2/
    DATA RIVDOCYR(2)/2167./   ! 2.77*unitC-600/
    DATA RIVPOCYR(2)/1678./   ! 1.68*unitC/
    DATA RIVDONYR(2)/65./   ! 0.12 x TN= 0.16 x NO3(400)
    DATA RIVPONYR(2)/65./   ! 0.12 x TN= 0.16 x NO3(400)
    DATA RIVDOPYR(2)/6.3/    ! 0.15 x TP= 0.3 x PO4(20)
    DATA RIVPOPYR(2)/6.3/    ! 0.15 x TP= 0.3 x PO4(20)
    DATA RIVPOSiYR(2)/35./ ! 0.18 x SiO2(192)
    DATA RIVDICYR(2)/2930./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(2)/2968./! calc. from (DIC,pCO2,pH etc from Skoul.)

!--STRIMON RIVER
    DATA RIVPO4YR(3)/1.1/  ! SESAME/
    DATA RIVNO3YR(3)/88./ ! SESAME
    DATA RIVNH4YR(3)/6.32/
    DATA RIVSiO2YR(3)/187.2/ ! 11.21*unitSiO2/
    DATA RIVDOCYR(3)/1468./  ! 2.07*unitC-600/
    DATA RIVPOCYR(3)/1098./   ! 1.10*unitC/
    DATA RIVDONYR(3)/39./  ! 0.12 x TN= 0.16 x NO3(247)
    DATA RIVPONYR(3)/39./  ! 0.12 x TN= 0.16 x NO3(247)
    DATA RIVDOPYR(3)/2.2/   ! 0.15 x TP= 0.3 x PO4(7.4)
    DATA RIVPOPYR(3)/2.2/   ! 0.15 x TP= 0.3 x PO4(7.4)
    DATA RIVPOSiYR(3)/34./ ! 0.15 x TP= 0.3 x PO4(7.4)
    DATA RIVDICYR(3)/3150./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(3)/3194./! calc. from (DIC,pCO2,pH etc from Skoul.)


!--NESTOS RIVER
    DATA RIVPO4YR(4)/3.89/   ! 0.37*unitPO4/
    DATA RIVNO3YR(4)/60.64/  ! 3.76*unitNO3/
    DATA RIVNH4YR(4)/6.06/
    DATA RIVSiO2YR(4)/185.2/ ! 11.09*unitSiO2/
    DATA RIVDOCYR(4)/1788./  ! 2.39*unitC-600/
    DATA RIVPOCYR(4)/2727./  ! 2.73*unitC/
    DATA RIVDONYR(4)/26.1/   ! 0.12 x TN= 0.16 x NO3(163)
    DATA RIVPONYR(4)/26.1/   ! 0.12 x TN= 0.16 x NO3(163)
    DATA RIVDOPYR(4)/4.6/   ! 0.15 x TP= 0.3 x PO4(15.4)
    DATA RIVPOPYR(4)/4.6/   ! 0.15 x TP= 0.3 x PO4(15.4)
    DATA RIVPOSiYR(4)/33./ ! 0.18 x SiO2(185)
    DATA RIVDICYR(4)/2250./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(4)/2275./! calc. from (DIC,pCO2,pH etc from Skoul.)

!--PINIOS RIVER
    DATA RIVPO4YR(5)/3.3/    ! SESAME/
    DATA RIVNO3YR(5)/272./   ! 4.33*unitNO3/
    DATA RIVNH4YR(5)/6.98/
    DATA RIVSiO2YR(5)/217.9/  ! 13.05*unitSiO2/
    DATA RIVDOCYR(5)/938.5/   ! 1.54*unitC-600/
    DATA RIVPOCYR(5)/1078./    ! 1.08*unitC/
    DATA RIVDONYR(5)/21./    ! 0.12 x TN= 0.16 x NO3(130)
    DATA RIVPONYR(5)/21./    ! 0.12 x TN= 0.16 x NO3(130)
    DATA RIVDOPYR(5)/5.2/     ! 0.15 x TP= 0.3 x PO4(17.3)
    DATA RIVPOPYR(5)/5.2/    ! 0.15 x TP= 0.3 x PO4(17.3)
    DATA RIVPOSiYR(5)/39./ ! 0.15 x SiO2(217)
    DATA RIVDICYR(5)/4330./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(5)/4331./! calc. from (DIC,pCO2,pH etc from Skoul.)

!--ALIAKMON RIVER
    DATA RIVPO4YR(6)/1.57/    ! SESAME/
    DATA RIVNO3YR(6)/49.2/   ! 3.05*unitNO3/
    DATA RIVNH4YR(6)/4.92/
    DATA RIVSiO2YR(6)/171.2/  ! 10.25*unitSiO2/
    DATA RIVDOCYR(6)/969./   ! 1.59*unitC-600/
    DATA RIVPOCYR(6)/459./    ! 0.46*unitC/
    DATA RIVDONYR(6)/11.9/    ! 0.12 x TN= 0.16 x NO3(74)
    DATA RIVPONYR(6)/11.9/    ! 0.12 x TN= 0.16 x NO3(74)
    DATA RIVDOPYR(6)/1.05/     ! 0.15 x TP= 0.3 x PO4(3.5)
    DATA RIVPOPYR(6)/1.05/    ! 0.15 x TP= 0.3 x PO4(3.5)
    DATA RIVPOSiYR(6)/25.6/ ! 0.15 x SiO2(171)
    DATA RIVDICYR(6)/3710./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(6)/3820./! calc. from (DIC,pCO2,pH etc from Skoul.)

             
! DARDANELLES DATA----------------------------------------------
                      
!--SEASONAL DATA FOR NUTRIENTS (Tugrul et al. 2002)

    DIMENSION DARD_PO4_DATA(4),DARD_NO3_DATA(4) !mmol/m3
!                        Wint  Spri  Summ Autu
    DATA DARD_PO4_DATA/0.09, 0.06, 0.03, 0.05/
    DATA DARD_NO3_DATA/0.36, 0.2, 0.12, 0.3/

!--ANNUAL DATA FOR DOC,POC,NH4
    DATA DARD_Sio2_DATA/1.5/! redSiP*mean(PO4)
    DATA DARD_DOC_DATA/1392./ ! r1c (=13) 166*12-600
    DATA DARD_DON_DATA/13./ ! r1n (=14)
    DATA DARD_DOP_DATA/0.14/ ! r1p (=15)
    DATA DARD_POC_DATA/240./ ! r6c (=9) 20*12
    DATA DARD_PON_DATA/1.94/ ! r6n (=10)
    DATA DARD_POP_DATA/0.21/ ! r6p (=11)
    DATA DARD_NH4_DATA/0.15/
    DATA DARD_POSi_DATA/3.36/! redSiP*POP
!--BSW ALK->   TA=3300(BS, S=18),TA=2570(MED,S=38.5)=> TA=2935(Dard,S=28.5) !Copin-Montegut 1993
!--BSW DIC->   DIC=3040(BS, S=18),DIC=2290(MED,S=38.5)=> DIC=2665(Dard,S=28.5)
    DATA DARD_DIC_DATA/2665./
    DATA DARD_TALK_DATA/2935./

    dimension anoloadno3(nriver+1,nyr),anoloadno3_00(nriver), &
    anoloadno3_Sc(nriver,nsc), &
    anoloadpo4(nriver+1,nyr),anoloadpo4_00(nriver), &
    anoloadpo4_Sc(nriver,nsc), &
    anoq(nriver+1,nyr),anoq_Sc(nriver,nsc), &
    ano_q_riv00(nriver)

    common/riverload/anoloadpo4T(nriver),anoloadno3T(nriver),ano_q_rivT(nriver)
    !common/riverdis/ano_q_rivT(nriver) !commented out due to compile errors (multiple declaration, Tamvakis)

    data anoloadpo4(1,1:nyr)/1.56,2.44,1.32,2.18,1.25, &
    1.03,1.59,2.04,1.05,1.21,0.63,1.04,1.07,   & ! axios
    0.38,0.75,0.90,0.88,0.52,0.43,0.68,0.68/

    data anoloadpo4(2,1:nyr)/1.59,2.49,1.49,1.57,1.68, &
    0.82,1.10,1.76,1.40,0.92,0.67,0.95,0.6, &
    0.59,0.43,0.83,0.44,0.50,0.52,0.36,0.36/   ! Evros

    data anoloadpo4(3,1:nyr)/1.53,2.14,1.56,2.22,1.6, &
    0.86,1.22,2.28,1.63,1.21,0.60,1.21,1.13, &
    0.55,0.74,1.03,0.80,0.66,0.67,0.74,0.74/ ! Strymon

    data anoloadpo4(4,1:nyr)/1.75,1.86,1.75,2.22,1.82, &
    0.74,1.15,2.19,1.96,0.93,0.70,1.06,1.02, &
    0.65,0.73,1.13,0.76,0.65,0.77,0.66,0.66/  ! Nestos

    data anoloadpo4(5,1:nyr)/2.08,1.45,3.18,1.52,1.01, &
    0.98,1.30,2.71,1.19,0.49,0.66,1.09,0.74, &
    0.40,1.00,0.64,0.86,0.35,0.55,0.52,0.52/  ! Pinios

    data anoloadpo4(6,1:nyr)/2.14,1.76,2.50,2.04,0.98,0.99,1.24,2.80, &
    1.18,0.86,0.67,1.02,1.08,0.37,0.99,0.91,1.01, &
    0.44,0.51,0.74,0.74/ !Aliakmon


    data anoloadno3(1,1:nyr)/1.04,1.65,0.91,1.57,0.94, &
    0.82,1.35,1.87,1.04,1.3,0.74,1.34,1.49,     & ! axios+aliakmon
    0.59,1.25,1.66,1.77,1.14,1.02,1.79,1.79/
    data anoloadno3(2,1:nyr)/1.07,1.66,0.99,1.07,1.17, &
    0.60,0.84,1.42,1.20,0.84,0.66,1.00,0.69, &
    0.72,0.56,1.18,0.68,0.83,0.92,0.68,0.68/ !Evros
    data anoloadno3(3,1:nyr)/1.01,1.46,1.12,1.68,1.3, &
    0.75,1.16,2.36,1.85,1.51,0.82,1.83,1.89, &
    1.01,1.52,2.33,1.98,1.81,2.01,2.42,2.42/ !Strymon
    data anoloadno3(4,1:nyr)/1.16,1.27,1.25,1.67,1.46, &
    0.64,1.08,2.23,2.18,1.13,0.94,1.57,1.66, &
    1.17,1.45,2.47,1.82,1.74,2.24,2.10,2.1/ !Nestos
    data anoloadno3(5,1:nyr)/1.41,0.97,2.14,1.03,0.7, &
    0.70,0.97,2.12,0.99,0.43,0.62,1.08,0.79, &
    0.45,1.22,0.83,1.19,0.52,0.87,0.88,0.88/ !Pinios
    data anoloadno3(6,1:nyr)/1.42,1.20,1.77,1.53,0.78, &
    0.84,1.14,2.79,1.29,1.04,0.88,1.47,1.71, &
    0.65,1.91,1.95,2.37,1.13,1.45,2.31,2.31/ !Aliakmon

    data anoq(1,1:nyr)/1.18,1.51,0.82,1.38,0.82, &
    0.70,0.86,1.18,0.65,0.80,0.46,0.89,0.99, &
    0.40,0.85,1.13,1.20,0.79,0.72,1.29,1.29/
    data anoq(2,1:nyr)/1.06,1.14,0.69,0.76,0.85, &
    0.44,0.60,1.03,0.89,0.64,0.52,1.00,0.71, &
    0.78,0.63,1.40,1.03,1.33,1.57,1.23,0.41/
    data anoq(3,1:nyr)/1.17,1.13,0.83,1.18,0.87, &
    0.48,0.61,1.19,0.91,0.72,0.38,1.04,1.05, &
    0.56,0.83,1.26,1.00,0.91,1.02,1.25,0.24/
    data anoq(4,1:nyr)/1.29,0.83,0.78,1.0,0.84, &
    0.35,0.50,0.99,0.94,0.48,0.39,0.91,0.95, &
    0.66,0.81,1.37,1.11,1.06,1.38,1.31,0.30/
    data anoq(5,1:nyr)/1.44,0.88,1.94,0.95,0.65, &
    0.66,0.79,1.76,0.84,0.38,0.55,1.00,0.75, &
    0.45,1.26,0.89,1.32,0.61,1.07,1.14,0.19/
    data anoq(6,1:nyr)/1.50,0.94,1.33,1.10,0.54, &
    0.56,0.71,1.70,0.77,0.61,0.50,0.82,0.95, &
    0.36,1.04,1.06,1.17,0.56,0.73,1.18,1.18/


         

!---------------------------------------------------------------

!---------------------------------------------------------------
    DATA DARD_SST/14.025,13.65,13.275,12.9,16.8,20.6,23.4,23.8, &
    23.0,18.0,16.4,13.9/      !2000

    DATA DARD_CHLA/0.57,0.56,0.72,0.80,0.59,0.42,0.41,0.36,0.34, &
    0.38,0.43,0.48/     !2000

!---------------------------------------------------------------
    DATA DARD_CHLA_00_07/0.57,0.56,0.72,0.80,0.59,0.42,0.41,0.36,0.34, &
    0.38,0.43,0.48,     & ! 2000
    0.49,0.42,0.38,0.44,0.51,0.37,0.32,0.39,0.24, &
    0.33,0.45,0.47,     & ! 2001
    0.77,0.57,0.48,0.58,0.38,0.27,0.32,0.30,0.33, &
    0.30,0.31,0.46,     & ! 2002
    0.50,0.57,1.05,0.97,0.81,0.64,0.48,0.31,0.29, &
    0.30,0.38,0.39,     & ! 2003
    0.58,0.95,1.78,4.72,0.94,0.50,0.42,0.30,0.33, &
    0.31,0.36,0.39,     & ! 2004
    0.51,0.56,0.71,0.54,0.37,0.47,0.37,0.38,0.36, &
    0.42,0.59,0.75,     & ! 2005
    1.31,1.58,1.31,1.21,0.75,0.54,0.36,0.31,0.30, &
    0.35,0.49,0.41,     & ! 2006
    0.49,0.52,0.80,0.65,0.49,0.40,0.28,0.28,0.33, &
    0.47,0.56,0.90/     !2007

