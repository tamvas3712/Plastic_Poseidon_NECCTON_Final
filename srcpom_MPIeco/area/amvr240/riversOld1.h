
    include 'dardchlo.h'

!--For Interannual river inputs---------------------------------------------

!---RIVERS and DARDANELLES discharge and nutrients data
    parameter (nyr=21,iyr0=1980,nsc=1)


!--SPECIFY #rivers, their location and inputs

! #rivers and river points
    parameter (nriver=11,nriverpoi=18,ndard=1)
    parameter(nnile=20)
! location of rivers
    dimension ir(nriverpoi),jr(nriverpoi),npoi(nriverpoi) !river
    dimension id(ndard),jd(ndard) !dard
    dimension in(nnile),jn(nnile) !nile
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

! rivers
    DATA ir/194,194,194,195, 119,120,121, 297,331,310,318,297, &
    79,79,78, 408, 428, 427/
    DATA jr/144,146,145,146, 131,132,132, 103,106,106,107,99, &
    106,105,105, 60, 65, 64/
!              Po,Rhone,Axios,Evros,Strimon,Nestos,Pinios,
!              Ebro, Gokso,Ceyhan,Seyhan
    DATA NPOI/4,3,1,1,1,1,1,3,1,1,1/

! dardan
    DATA id/334/
    DATA jd/99/

! nile

    DATA in/374,375,376,377,378,379,380,381,382,383,384,385,386,387, &
    388,389,390,391,392,393/
    DATA jn/12,14,14,14,14,14,15,15,15,15,15,14,14,14,14,14,14,13, &
    12,12/

    data roff/1554.,1724.,238.,  215.,  82.,  32., 21.3, &
    414., 158., 96., 106./ ! m**3/sec (average 1960-2000)
!               Po,Rhone,Axios+half Aliakmon, Evros, Strimon, Nestos , Pinios
!               Ebro, Gokso, Ceyhan, Seyhan

!      data sesloadpo4/3557.,4523.,3140.,6500.,1830.,770.,990.,
    data sesloadpo4/7000.,4523.,3140.,6500.,1830.,770.,990., &
    1131.,462.,231.,299./ !tn/yr~mmolP/s !average(1960-2000)
    data sesloadno3/82913.,60415.,8290.,57420.,11370.,3610.,3300., &
    15257.,8366.,4185.,5414./!tn/yr x 2.26=mmolN/s
!               Po,Rhone,Axios+half Aliakmon, Evros, Strimon, Nestos , Pinios
!               Ebro, Gokso, Ceyhan, Seyhan

    data tno3nile/50000./ !load(mmol/sec) (average 1995-1999 sesame=7796.) (OLD(50000. from Abdul...?)
    data tpo4nile/8000./ !load(mmol/sec) (average 1995-1999 sesame=1169) (OLD(8000. from Abdul...?)
    data tnh4nile/425000./ !load(mmol/sec) (no average 1995-1999 sesame) (OLD(425000. )
    data tsio2nile/500000./ !load(mmol/sec) (no average 1995-1999 sesame) (OLD(500000. )


! MONTHLY MEAN RUNOFF DATA (anomaly: Qmon=roff*rivqmo)
    DATA RIVQMO(1,1:12)/   & ! from PO data (annual average=1585)
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(2,1:12)/   & ! RHONE data(1961-1994, Moutin 1998, average=1706)
    1.29,1.31,1.27,1.23,1.13,1.026,0.66,0.49,0.55,0.86,1.05,1.13/

    DATA RIVQMO(3,1:12)/   & ! AXIOS average from 1997-2000 period ,annual=97.4
    1.5,1.07,1.73,2.16,1.7,0.67,0.3,0.195,0.37,0.47,0.67,1.15/

! RIVER 4 (EBRO)  anomaly  from SESAME
    DATA RIVQMO(8,1:12)/ &
    2.4,1.7,1.6,1.4,1.3,0.7,0.4,0.2,0.2,0.3,0.5,1.4/

! RIVER 5 (GOKSO)
    DATA RIVQMO(9,1:12)/ &
    3.5,2.4,1.7,0.8,0.5,0.3,0.2,0.1,0.1,0.04,0.6,1.8/

! RIVER 6 (CEYHAN)
    DATA RIVQMO(10,1:12)/ &
    2.2,2.4,2.0,1.8,1.1,0.5,0.3,0.2,0.1,0.1,0.4,0.9/

! RIVER 7 (SEYHAN)
    DATA RIVQMO(11,1:12)/ &
    1.6,1.4,1.2,1.7,2.0,1.3,0.6,0.4,0.2,0.2,0.5,0.9/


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


    data rper,rshift,pi/365.,-60.,3.14167/

    data redCP,redCN/106.,6.625/ ! x 12
    data redPC,redNC/0.00943,0.150943/
    data unitP,unitN,unitSi,unitPO4,unitNO3,unitNH4,unitSiO2,unitC/ &
    32.26,71.43, 35.71, 10.52, 16.13,  55.55,  16.7,    83.3/

              
! ANNUAL MEAN VALUES
              
! NAEG rivers (from Skoulikidis 1993,1998,2002)
! convert from mgr/lt to mmol/m3
!-(multiply with 32.26 for P, 71.43 for N, 35.7 for Si)
!-(or with 10.52 for PO4, 16.13 for NO3, 16.7 for SiO2)

!--PO River
!--From Zavatarelli 2000 / Degobbis 1990, SESAME
!--convert mol/yr to mmol/m3 with Q=1600m3/s: 1mol/yr=1.98 x 10^-8 mmol/m3
!--assuming Q(1956-1965)
!--PO4=230, NO3=7347, NH4=1056, SiO2=5990, (10^6 mol/yr)
    DATA RIVPO4YR(1)/1.75/ ! SESAME/95-99
    DATA RIVNO3YR(1)/180./ ! SESAME/95-99
    DATA RIVNH4YR(1)/21./
    DATA RIVSiO2YR(1)/120./
    DATA RIVDOPYR(1)/0.35/
    DATA RIVPOPYR(1)/0.35/ !assume roughly =DOP as in Rhone
    DATA RIVDONYR(1)/29./   !assume roughly =13% of TN (229)
    DATA RIVPONYR(1)/29./   !assume roughly =13% of TN (TIN =74% TN)
    DATA RIVDOCYR(1)/1705./  !redCN*RIVER_PO_PON_DATA -600 (6.625*12=79.5 x 29=2305)
    DATA RIVPOCYR(1)/1705./ !redCN*RIVER_PO_PON_DATA -600
    DATA RIVPOSiYR(1)/29./ !redSiN=RIVER_PO_PON_DATA (~0.18xSio2)
    DATA RIVDICYR(1)/2916./! from HCO3 / GEMS
    DATA RIVTALKYR(1)/2918./! Schneider et al 2007 / GEMS

!--River Rhone from Moutin et al. 1998 (from 1994-1995 period)
    DATA RIVPO4YR(2)/1.58/ ! SESAME/95-99
    DATA RIVNO3YR(2)/107./ ! SESAME/95-99
    DATA RIVNH4YR(2)/5.7/  ! assumed 0.05*NO3
    DATA RIVSIO2YR(2)/67.5/ ! 1.89 * 35.7
    DATA RIVDONYR(2)/10./
    DATA RIVPONYR(2)/11./
    DATA RIVDOPYR(2)/0.61/
    DATA RIVPOPYR(2)/0.65/ !about 30% of PP
    DATA RIVDOCYR(2)/274./ ! redCN*RIVER_RHONE_PON_DATA -600 (6.625*12=79.5 x 11=874.5)
    DATA RIVPOCYR(2)/274./ ! redCN*RIVER_RHONE_PON_DATA
    DATA RIVPOSiYR(2)/11./ !redSiN*RIVER_RHONE_PON_DATA (~0.18xSio2)
    DATA RIVDICYR(2)/2916./! from HCO3 / GEMS
    DATA RIVTALKYR(2)/2885./! Schneider et al 2007 / GEMS

!--AXIOS RIVER
    DATA RIVPO4YR(3)/16.5/  ! 1.57*unitPO4
    DATA RIVNO3YR(3)/78.7/  ! 4.88*unitNO3
    DATA RIVNH4YR(3)/7.87/
    DATA RIVSiO2YR(3)/167.8/ ! 10.05*unitSiO2
    DATA RIVDOCYR(3)/790./  ! 1.39*unitC-600.
    DATA RIVPOCYR(3)/489./   ! 0.49*unitC/
    DATA RIVDONYR(3)/12.5/  ! 0.12 x TN= 0.16 x NO3(78)
    DATA RIVPONYR(3)/12.5/   ! 0.12 x TN= 0.16 x NO3(78)/
    DATA RIVDOPYR(3)/3.9/   ! 0.15 x TP= 0.3 x PO4(13)
    DATA RIVPOPYR(3)/3.9/   ! 0.15 x TP= 0.3 x PO4(13)
    DATA RIVPOSiYR(3)/30.24/ ! 0.18 x SiO2(168)
    DATA RIVDICYR(3)/3180./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(3)/3218./! calc. from (DIC,pCO2,pH etc from Skoul.)

!--EVROS RIVER
    DATA RIVPO4YR(4)/1.3/  ! SESAME(270 tn/yr | Q= 215m3/s)
    DATA RIVNO3YR(4)/100./ ! SESAME(9460 tn/yr *2.26 | Q= 215m3/s)
    DATA RIVNH4YR(4)/6.63/
    DATA RIVSiO2YR(4)/192.72/ ! 11.54*unitSiO2/
    DATA RIVDOCYR(4)/2167./   ! 2.77*unitC-600/
    DATA RIVPOCYR(4)/1678./   ! 1.68*unitC/
    DATA RIVDONYR(4)/65./   ! 0.12 x TN= 0.16 x NO3(400)
    DATA RIVPONYR(4)/65./   ! 0.12 x TN= 0.16 x NO3(400)
    DATA RIVDOPYR(4)/6.3/    ! 0.15 x TP= 0.3 x PO4(20)
    DATA RIVPOPYR(4)/6.3/    ! 0.15 x TP= 0.3 x PO4(20)
    DATA RIVPOSiYR(4)/35./ ! 0.18 x SiO2(192)
    DATA RIVDICYR(4)/2930./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(4)/2968./! calc. from (DIC,pCO2,pH etc from Skoul.)

!--STRIMON RIVER
    DATA RIVPO4YR(5)/1.1/  ! SESAME/
    DATA RIVNO3YR(5)/88./ ! SESAME
    DATA RIVNH4YR(5)/6.32/
    DATA RIVSiO2YR(5)/187.2/ ! 11.21*unitSiO2/
    DATA RIVDOCYR(5)/1468./  ! 2.07*unitC-600/
    DATA RIVPOCYR(5)/1098./   ! 1.10*unitC/
    DATA RIVDONYR(5)/39./  ! 0.12 x TN= 0.16 x NO3(247)
    DATA RIVPONYR(5)/39./  ! 0.12 x TN= 0.16 x NO3(247)
    DATA RIVDOPYR(5)/2.2/   ! 0.15 x TP= 0.3 x PO4(7.4)
    DATA RIVPOPYR(5)/2.2/   ! 0.15 x TP= 0.3 x PO4(7.4)
    DATA RIVPOSiYR(5)/34./ ! 0.15 x TP= 0.3 x PO4(7.4)
    DATA RIVDICYR(5)/3150./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(5)/3194./! calc. from (DIC,pCO2,pH etc from Skoul.)


!--NESTOS RIVER
    DATA RIVPO4YR(6)/3.89/   ! 0.37*unitPO4/
    DATA RIVNO3YR(6)/60.64/  ! 3.76*unitNO3/
    DATA RIVNH4YR(6)/6.06/
    DATA RIVSiO2YR(6)/185.2/ ! 11.09*unitSiO2/
    DATA RIVDOCYR(6)/1788./  ! 2.39*unitC-600/
    DATA RIVPOCYR(6)/2727./  ! 2.73*unitC/
    DATA RIVDONYR(6)/26.1/   ! 0.12 x TN= 0.16 x NO3(163)
    DATA RIVPONYR(6)/26.1/   ! 0.12 x TN= 0.16 x NO3(163)
    DATA RIVDOPYR(6)/4.6/   ! 0.15 x TP= 0.3 x PO4(15.4)
    DATA RIVPOPYR(6)/4.6/   ! 0.15 x TP= 0.3 x PO4(15.4)
    DATA RIVPOSiYR(6)/33./ ! 0.18 x SiO2(185)
    DATA RIVDICYR(6)/2250./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(6)/2275./! calc. from (DIC,pCO2,pH etc from Skoul.)

!--PINIOS RIVER
    DATA RIVPO4YR(7)/3.3/    ! SESAME/
    DATA RIVNO3YR(7)/272./   ! 4.33*unitNO3/
    DATA RIVNH4YR(7)/6.98/
    DATA RIVSiO2YR(7)/217.9/  ! 13.05*unitSiO2/
    DATA RIVDOCYR(7)/938.5/   ! 1.54*unitC-600/
    DATA RIVPOCYR(7)/1078./    ! 1.08*unitC/
    DATA RIVDONYR(7)/21./    ! 0.12 x TN= 0.16 x NO3(130)
    DATA RIVPONYR(7)/21./    ! 0.12 x TN= 0.16 x NO3(130)
    DATA RIVDOPYR(7)/5.2/     ! 0.15 x TP= 0.3 x PO4(17.3)
    DATA RIVPOPYR(7)/5.2/    ! 0.15 x TP= 0.3 x PO4(17.3)
    DATA RIVPOSiYR(7)/39./ ! 0.15 x SiO2(217)
    DATA RIVDICYR(7)/4330./! from HCO3 / Skoulikidis et al 1993
    DATA RIVTALKYR(7)/4331./! calc. from (DIC,pCO2,pH etc from Skoul.)

!--EBRO River
    DATA RIVPO4YR(8)/3.04/    !SESAME/95-99
    DATA RIVNO3YR(8)/178./    !SESAME/95-99
    DATA RIVNH4YR(8)/8.9/     !assumed 0.05*NO3
    DATA RIVSIO2YR(8)/170./ !THE REST FROM RHONE
    DATA RIVDONYR(8)/10./
    DATA RIVPONYR(8)/11./
    DATA RIVDOPYR(8)/0.61/
    DATA RIVPOPYR(8)/0.65/ !about 30% of PP
    DATA RIVDOCYR(8)/274./ ! redCN*RIVER_RHONE_PON_DATA -600 (6.625*12=79.5 x 11=874.5)
    DATA RIVPOCYR(8)/274./ ! redCN*RIVER_RHONE_PON_DATA
    DATA RIVPOSiYR(8)/11./ !redSiN*RIVER_RHONE_PON_DATA
    DATA RIVDICYR(8)/2166./! from HCO3 / GEMS
    DATA RIVTALKYR(8)/2148./! Schneider et al 2007 / GEMS


!--GOKSO River
    DATA RIVPO4YR(9)/2.3/     !SESAME/95-99
    DATA RIVNO3YR(9)/168./    !SESAME/95-99
    DATA RIVNH4YR(9)/8.4/     !assumed 0.05*NO3
    DATA RIVSIO2YR(9)/170./ !THE REST FROM RHONE
    DATA RIVDONYR(9)/10./
    DATA RIVPONYR(9)/11./
    DATA RIVDOPYR(9)/0.61/
    DATA RIVPOPYR(9)/0.65/ !about 30% of PP
    DATA RIVDOCYR(9)/274./ ! redCN*RIVER_RHONE_PON_DATA -600 (6.625*12=79.5 x 11=874.5)
    DATA RIVPOCYR(9)/274./ ! redCN*RIVER_RHONE_PON_DATA
    DATA RIVPOSiYR(9)/11./ !redSiN*RIVER_RHONE_PON_DATA (~0.18xSio2)
    DATA RIVDICYR(9)/2166./! from HCO3 / GEMS
    DATA RIVTALKYR(9)/2148./! Schneider et al 2007 / GEMS

!- CEYHAN River
    DATA RIVPO4YR(10)/2.5/     !SESAME/95-99
    DATA RIVNO3YR(10)/180./    !SESAME/95-99
    DATA RIVNH4YR(10)/9./     !assumed 0.05*NO3
    DATA RIVSIO2YR(10)/170./ !THE REST FROM RHONE
    DATA RIVDONYR(10)/10./
    DATA RIVPONYR(10)/11./
    DATA RIVDOPYR(10)/0.61/
    DATA RIVPOPYR(10)/0.65/ !about 30% of PP
    DATA RIVDOCYR(10)/274./ ! redCN*RIVER_RHONE_DON_DATA -600 (6.625*12=79.5 x 11=874.5)
    DATA RIVPOCYR(10)/274./ ! redCN*RIVER_RHONE_PON_DATA
    DATA RIVPOSiYR(10)/11./ !redSiN*RIVER_RHONE_PON_DATA
    DATA RIVDICYR(10)/2166./! from HCO3 / GEMS
    DATA RIVTALKYR(10)/2148./! Schneider et al 2007 / GEMS

!--SEYHAN River
    DATA RIVPO4YR(11)/1.93/     !SESAME/95-99
    DATA RIVNO3YR(11)/138./    !SESAME/95-99
    DATA RIVNH4YR(11)/6.9/     !assumed 0.05*NO3
    DATA RIVSIO2YR(11)/170./ !THE REST FROM RHONE
    DATA RIVDONYR(11)/10./
    DATA RIVPONYR(11)/11./
    DATA RIVDOPYR(11)/0.61/
    DATA RIVPOPYR(11)/0.65/ !about 30% of PP
    DATA RIVDOCYR(11)/274./ ! redCN*RIVER_RHONE_DON_DATA -600 (6.625*12=79.5 x 11=874.5)
    DATA RIVPOCYR(11)/274./ ! redCN*RIVER_RHONE_PON_DATA
    DATA RIVPOSiYR(11)/11./ !redSiN*RIVER_RHONE_PON_DATA
    DATA RIVDICYR(11)/2166./! from HCO3 / GEMS
    DATA RIVTALKYR(11)/2148./! Schneider et al 2007 / GEMS


             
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

    data anoloadpo4(1,1:nyr)/1.51,2.26,1.81,1.86,1.89,1.142, &
    1.54,1.45,1.28,0.91, &
    0.72,0.98,1.00,1.18,1.12,0.75,1.00,0.43,0.55,0.85,0.46/ !Po

    data anoloadpo4(2,1:nyr)/1.45,1.64,2.22,2.45,2.29,1.93,3.08, &
    1.77,1.76,1.28, &
    0.98,0.99,0.81,0.62,0.77,0.74,0.63,0.54,0.55,0.69,0.61/ !Rhone

    data anoloadpo4(3,1:nyr)/1.74,2.24,1.68,2.14,1.17, &
    1.02,1.49,2.28,1.11,1.11,0.65,1.04,1.07,   & ! axios+aliakmon
    0.38,0.82,0.91,0.92,0.49,0.45,0.70,0.70/

    data anoloadpo4(4,1:nyr)/1.59,2.49,1.49,1.57,1.68, &
    0.82,1.10,1.76,1.40,0.92,0.67,0.95,0.6, &
    0.59,0.43,0.83,0.44,0.50,0.52,0.36,0.36/   ! Evros

    data anoloadpo4(5,1:nyr)/1.53,2.14,1.56,2.22,1.6, &
    0.86,1.22,2.28,1.63,1.21,0.60,1.21,1.13, &
    0.55,0.74,1.03,0.80,0.66,0.67,0.74,0.74/ ! Strymon

    data anoloadpo4(6,1:nyr)/1.75,1.86,1.75,2.22,1.82, &
    0.74,1.15,2.19,1.96,0.93,0.70,1.06,1.02, &
    0.65,0.73,1.13,0.76,0.65,0.77,0.66,0.66/  ! Nestos

    data anoloadpo4(7,1:nyr)/2.08,1.45,3.18,1.52,1.01, &
    0.98,1.30,2.71,1.19,0.49,0.66,1.09,0.74, &
    0.40,1.00,0.64,0.86,0.35,0.55,0.52,0.52/  ! Pinios

    data anoloadpo4(8,1:nyr)/0.99,1.32,1.23,1.79,1.44,2.84,1.71,1.49, &
    2.63,1.49,0.87,1.55,0.93,2.23,1.93,1.70,1.07,0.68,0.44,0.44,0.64/ !Ebro

    data anoloadpo4(9,1:nyr)/1.25,2.46,1.06,1.68,1.45,2.02,1.15,2.32, &
    2.45,0.85,0.64,1.98,1.51,0.50,1.03,1.01,0.89,1.13,1.06,0.28,0.56/ !Gokso

    data anoloadpo4(10,1:nyr)/1.80,2.17,1.32,1.88,1.08,1.28,1.70,2.66, &
    2.63,0.71,0.66,1.51,1.14,0.95,0.95,1.08,1.64,0.86,0.95,0.23,0.46/ !Ceyhan

    data anoloadpo4(11,1:nyr)/1.71,2.84,0.97,2.17,1.02,1.37,1.36,2.75, &
    2.54,0.53,0.89,1.78,1.33,0.76,0.82,1.07,1.25,0.98,0.99,0.37,0.48/ !Seyhan

    data anoloadno3(1,1:nyr)/1.15,1.14,1.08,1.13,1.51,1.26,1.41,1.24, &
    1.36,1.12,1.04,1.33,1.42,1.70,1.81,1.47,2.20,1.06,0.98,1.28,1.26/ ! Po

    data anoloadno3(2,1:nyr)/1.24,1.32,1.26,1.36,1.19,1.15,1.72,1.35, &
    1.57,0.96,1.01,1.22,1.44,1.42,1.74,1.53,1.53,1.30,1.15,1.60,1.42/ !Rhone

    data anoloadno3(3,1:nyr)/1.04,1.65,0.91,1.57,0.94, &
    0.83,1.22,2.46,1.2,1.13,0.83,1.42,1.64,     & ! axios+aliakmon
    0.63,1.68,1.85,2.16,1.14,1.30,2.13,2.13/
    data anoloadno3(4,1:nyr)/1.07,1.66,0.99,1.07,1.17, &
    0.60,0.84,1.42,1.20,0.84,0.66,1.00,0.69, &
    0.72,0.56,1.18,0.68,0.83,0.92,0.68,0.68/ !Evros
    data anoloadno3(5,1:nyr)/1.01,1.46,1.12,1.68,1.3, &
    0.75,1.16,2.36,1.85,1.51,0.82,1.83,1.89, &
    1.01,1.52,2.33,1.98,1.81,2.01,2.42,2.42/ !Strymon
    data anoloadno3(6,1:nyr)/1.16,1.27,1.25,1.67,1.46, &
    0.64,1.08,2.23,2.18,1.13,0.94,1.57,1.66, &
    1.17,1.45,2.47,1.82,1.74,2.24,2.10,2.1/ !Nestos
    data anoloadno3(7,1:nyr)/1.41,0.97,2.14,1.03,0.7, &
    0.70,0.97,2.12,0.99,0.43,0.62,1.08,0.79, &
    0.45,1.22,0.83,1.19,0.52,0.87,0.88,0.88/ !Pinios
         
    data anoloadno3(8,1:nyr)/0.79,0.45,0.52,1.84,1.96,2.12,0.92,0.86, &
    2.34,1.21,0.63,1.92,1.12,1.81,1.54,1.46,2.02,2.30,1.35,1.19,1.64/ !Ebro

    data anoloadno3(9,1:nyr)/0.86,1.69,0.74,1.19,1.07,1.55,0.93,1.99, &
    2.24,0.83,0.68,2.25,1.85,0.66,1.48,1.57,1.48,2.04,2.05,0.60,1.26/ !Gokso
         
    data anoloadno3(10,1:nyr)/1.22,1.47,0.91,1.32,0.79,0.97,1.36,2.26, &
    2.39,0.69,0.69,1.70,1.38,1.24,1.35,1.65,2.72,1.54,1.83,0.47,1.03/ ! Ceyhan

    data anoloadno3(11,1:nyr)/1.17,1.93,0.67,1.53,0.74,1.04,1.09,2.34, &
    2.31,0.52,0.93,2.01,1.62,1.00,1.16,1.65,2.08,1.75,1.91,0.76,1.06/ ! Seyhan


    data anoq(1,1:nyr)/1.02,1.01,0.99,0.96,1.06,0.91,1.00,0.88,1.00, &
    0.74,0.58,0.93,1.02,1.18,1.22,0.92,1.20,0.73,0.81,1.02,1.06/ !Po
         
    data anoq(2,1:nyr)/1.04,1.13,1.15,1.19,0.97,0.86,0.99,1.15,1.16, &
    0.62,0.75,0.80,0.98,0.98,1.26,1.22,1.04,0.90,0.85,1.21,1.06/ !Rhone

    data anoq(3,1:nyr)/1.26,1.38,0.94,1.31,0.75, &
    0.67,0.83,1.30,0.68,0.76,0.47,0.87,0.98, &
    0.39,0.89,1.11,1.19,0.73,0.72,1.26,0.19/
    data anoq(4,1:nyr)/1.06,1.14,0.69,0.76,0.85, &
    0.44,0.60,1.03,0.89,0.64,0.52,1.00,0.71, &
    0.78,0.63,1.40,1.03,1.33,1.57,1.23,0.41/
    data anoq(5,1:nyr)/1.17,1.13,0.83,1.18,0.87, &
    0.48,0.61,1.19,0.91,0.72,0.38,1.04,1.05, &
    0.56,0.83,1.26,1.00,0.91,1.02,1.25,0.24/
    data anoq(6,1:nyr)/1.29,0.83,0.78,1.0,0.84, &
    0.35,0.50,0.99,0.94,0.48,0.39,0.91,0.95, &
    0.66,0.81,1.37,1.11,1.06,1.38,1.31,0.30/
    data anoq(7,1:nyr)/1.44,0.88,1.94,0.95,0.65, &
    0.66,0.79,1.76,0.84,0.38,0.55,1.00,0.75, &
    0.45,1.26,0.89,1.32,0.61,1.07,1.14,0.19/
    data anoq(8,1:nyr)/0.77,0.72,0.57,1.07,0.99,1.10,0.53,0.54, &
    1.38,0.54,0.33,0.72,0.46,0.80,0.67,0.72,1.01,0.97,0.63, &
    0.54,0.82/ ! Ebro

    data anoq(9,1:nyr)/0.89,1.64,0.67,1.02,0.84,1.12,0.62,1.22, &
    1.27,0.49,0.41,1.42,1.21,0.45,1.00,1.07,1.02,1.42,1.45, &
    0.43,0.93/ ! Gokso

    data anoq(10,1:nyr)/1.21,1.27,0.67,0.84,0.52,0.66,0.96,1.65, &
    1.80,0.50,0.47,1.12,0.88,0.76,0.84,1.05,1.79,1.04,1.28, &
    0.34,0.78/ ! Ceyhan

    data anoq(11,1:nyr)/1.12,1.72,0.55,1.17,0.56,0.77,0.80,1.69, &
    1.66,0.36,0.63,1.34,1.06,0.64,0.76,1.11,1.43,1.24,1.40, &
    0.58,0.84/ ! Seyhan

         

!---------------------------------------------------------------

!---------------------------------------------------------------
