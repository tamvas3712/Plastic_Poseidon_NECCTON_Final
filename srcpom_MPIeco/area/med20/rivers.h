
!--For Interannual river inputs---------------------------------------------

    integer :: nyr,iyr0,nsc,nriver,nriverpoi,ndard,nnile
         
!---RIVERS and DARDANELLES discharge and nutrients data
    parameter (nyr=21,iyr0=1980,nsc=1)


!--SPECIFY #rivers, their location and inputs

! #rivers and river points
    parameter (nriver=26,nriverpoi=47,ndard=1)
    parameter(nnile=41)
! location of rivers
    integer :: ir(nriverpoi),jr(nriverpoi),npoi(nriver) !river
    integer :: id(ndard),jd(ndard) !dard
    integer :: in(nnile),jn(nnile) !nile
! water and nutrient conc at time
    real :: rivval(nriver),qval(nriver)
! clim average of runoff
    real :: roff(nriver)
! clim average nutrient loads (SESAME)
    real :: sesloadno3(nriver),sesloadpo4(nriver)
! monthly anomaly
    real :: rivqmo(nriver,12),rivpo4mo(nriver,12), &
    rivno3mo(nriver,12),rivnh4mo(nriver,12), &
    rivpo4moav(12),rivno3moav(12)

! annual data
    real :: rivqyr(nriver),rivpo4yr(nriver), &
    rivno3yr(nriver),rivnh4yr(nriver),rivsio2yr(nriver), &
    rivdocyr(nriver),rivpocyr(nriver),rivdonyr(nriver), &
    rivponyr(nriver),rivdopyr(nriver),rivpopyr(nriver), &
    rivposiyr(nriver), &
    rivdicyr(nriver),rivtalkyr(nriver),rivcuyr(nriver)

    real :: DARD_SST(12),DARD_CHLA(12)
    real :: DARD_CHLAAV(12) !MODIS LONG-TERM AVERAGE
    real :: DARD_CHLA_00_07(12*8)

! rivers
    DATA ir/387,387,387,387,387,387,387,387,387,388,389,   & ! Po
    237,238,239,240,241,                           & ! Rhone
    594,                                           & ! Axios
    661,                                           & ! Evros
    619,                                           & ! Strymon
    635,                                           & ! Nestos
    594,                                           & ! Pinios
    593,                                           & ! Aliakmonas

    158,                                           & ! Ebro
    159,                                           & ! Ebro
    158,                                           & ! Ebro

    816,                                           & ! Gokso
    817,                                           & ! Gokso

    855,                                           & ! Seyhan

    854,                                           & ! Ceyhan

    527,                                           & ! Adriatic

    530, &
    530, &

    532, &
    532, &
    532, &
    532, &

    431, &
    419, &
    473, &
    489, &
    459, &
    449, &
    388, &
    411, &
    399, &
    409, &
    411/
             

    DATA jr/283,284,285,286,287,288,289,290,291,291,291,   & ! Po
    262,262,263,263,262,                           & ! Rhone
    205,                                           & ! Axios
    210,                                           & ! Evros
    210,                                           & ! Strymon
    212,                                           & ! Nestos
    196,                                           & ! Pinios
    205,                                           & ! Aliakmonas

    209,                                           & ! Ebro
    210,                                           & ! Ebro
    211,                                           & ! Ebro

    119,                                           & ! Gokso
    119,                                           & ! Gokso

    128,                                           & ! Seyhan

    127,                                           & ! Ceyhan

    211,                                           & ! Adriatic

    221, &
    220, &

    228, &
    229, &
    230, &
    231, &

    242, &
    255, &
    255, &
    250, &
    266, &
    269, &
    303, &
    307, &
    307, &
    309, &
    302/

    DATA NPOI/11,5,1,1,1,1,1,1,3,2,1,1, &
    1,2,4,1,1,1,1,1,1,1,1,1,1,1/                       !Adriatic

! dardan
    DATA id/665/
    DATA jd/196/

! nile

    DATA in/748,749,750,751,752,753,754,755,756,757,758,759,760,761, &
    762,763,764,765,766,767,768,769,770,771,772,773,774,775, &
    776,777,778,779,780,781,782,783,784,785,786,787,788/
    DATA jn/27,26,25,25,26,26,27,27,27,28,28,28,28,29,29,29,29, &
    28,28,27,27,27,26,26,26,26,26,26,27,27,27,27,27,25,24,24, &
    23,22,22,22,22/


    data roff/1554.,1724.,200.,  215.,  82.,  32., 21.3,38., &
    414., 158., 96., 106., &
    103.34,129.65,464.41,46.92,51.67,31.7,226.34,53.26, & ! Adriatic
    74.50,198.44,30.12,144.87,200.66,45.01/ ! m**3/sec (average 1960-2000)
!               Po,Rhone,Axios+half Aliakmon, Evros, Strimon, Nestos , Pinios
!               Ebro, Gokso, Ceyhan, Seyhan

    data sesloadpo4/7000.,4523.,2140.,6500.,1830.,770.,990.,1000., & ! tn/yr~mmolP/s !average(1960-2000)
    1131.,462.,231.,299., &
    1010.,900.,950.,960.,720.,590.,790.,600.,590.,2680.,460.,  & ! Adriatic
    1600.,850.,610./ !Adriatic

    data sesloadno3/82913.,60415.,5290.,57420.,11370.,3610.,3300., & ! tn/yr x 2.26=mmolN/s
    3000.,15257.,8366.,4185.,5414., &
    8360.,1785.,3250.,26050.,7070.,11340.,1240.,6960.,6890.,   & ! Adriatic
    13620.,20790.,34710.,4130.,37490./                         !Adriatic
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

    DATA RIVQMO(12,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(13,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(14,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(15,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(16,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(17,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(18,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(19,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(20,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(21,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(22,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(23,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(24,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(25,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

    DATA RIVQMO(26,1:12)/ &
    0.8,0.77,0.99,1.25,1.03,1.19,0.7,0.57,0.83,1.07,1.4,1.37/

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

!--Semani&Vijose River
    DATA RIVPO4YR(12)/9.66/
    DATA RIVNO3YR(12)/81./
    DATA RIVNH4YR(12)/21./
    DATA RIVSiO2YR(12)/104.3/
    DATA RIVDOPYR(12)/2.9/
    DATA RIVPOPYR(12)/2.9/ !assume roughly =DOP as in Rhone
    DATA RIVDONYR(12)/13./   !assume roughly =13% of TN (229)
    DATA RIVPONYR(12)/13./   !assume roughly =13% of TN (TIN =74% TN)
    DATA RIVDOCYR(12)/433.5/  !redCN*RIVER_PO_PON_DATA -600 (6.625*12=79.5 x 29=2305)
    DATA RIVPOCYR(12)/433.5/ !redCN*RIVER_PO_PON_DATA -600
    DATA RIVPOSiYR(12)/18.72/ !redSiN=RIVER_PO_PON_DATA (~0.18xSio2)
    DATA RIVDICYR(12)/2916./! from HCO3 / GEMS
    DATA RIVTALKYR(12)/2918./! Schneider et al 2007 / GEMS

!--SHKUMBINI & ERZENI River

    DATA RIVPO4YR(13)/6.86/
    DATA RIVNO3YR(13)/13.71/
    DATA RIVNH4YR(13)/21./
    DATA RIVSiO2YR(13)/93.87/
    DATA RIVDOPYR(13)/2.06/
    DATA RIVPOPYR(13)/2.06/ !assume roughly =DOP as in Rhone
    DATA RIVDONYR(13)/2.19/   !assume roughly =13% of TN (229)
    DATA RIVPONYR(13)/2.19/   !assume roughly =13% of TN (TIN =74% TN)
    DATA RIVDOCYR(13)/926.4/  !redCN*RIVER_PO_PON_DATA -600 (6.625*12=79.5 x 29=2305)
    DATA RIVPOCYR(13)/926.4/ !redCN*RIVER_PO_PON_DATA -600
    DATA RIVPOSiYR(13)/16.9/ !redSiN=RIVER_PO_PON_DATA (~0.18xSio2)
    DATA RIVDICYR(13)/2916./! from HCO3 / GEMS
    DATA RIVTALKYR(13)/2918./! Schneider et al 2007 /

!--DRIN & MATI River

    DATA RIVPO4YR(14)/2.03/
    DATA RIVNO3YR(14)/7.03/
    DATA RIVNH4YR(14)/21./
    DATA RIVSiO2YR(14)/92.84/
    DATA RIVDOPYR(14)/0.61/
    DATA RIVPOPYR(14)/0.61/ !assume roughly =DOP as in Rhone
    DATA RIVDONYR(14)/1.12/   !assume roughly =13% of TN (229)
    DATA RIVPONYR(14)/1.12/   !assume roughly =13% of TN (TIN =74% TN)
    DATA RIVDOCYR(14)/926.4/  !redCN*RIVER_PO_PON_DATA -600 (6.625*12=79.5 x 29=2305)
    DATA RIVPOCYR(14)/926.4/ !redCN*RIVER_PO_PON_DATA -600
    DATA RIVPOSiYR(14)/16.7/ !redSiN=RIVER_PO_PON_DATA (~0.18xSio2)
    DATA RIVDICYR(14)/2916./! from HCO3 / GEMS
    DATA RIVTALKYR(14)/2918./! Schneider et al 2007 /

!--Pescara

    DATA RIVPO4YR(15)/20.21/
    DATA RIVNO3YR(15)/556.44/
    DATA RIVNH4YR(15)/21./
    DATA RIVSiO2YR(15)/93.45/
    DATA RIVDOPYR(15)/6.06/
    DATA RIVPOPYR(15)/6.06/ !assume roughly =DOP as in Rhone
    DATA RIVDONYR(15)/89.0/   !assume roughly =13% of TN (229)
    DATA RIVPONYR(15)/89.0/   !assume roughly =13% of TN (TIN =74% TN)
    DATA RIVDOCYR(15)/6475.5/  !redCN*RIVER_PO_PON_DATA -600 (6.625*12=79.5 x 29=2305)
    DATA RIVPOCYR(15)/6475.5/ !redCN*RIVER_PO_PON_DATA -600
    DATA RIVPOSiYR(15)/16.82/ !redSiN=RIVER_PO_PON_DATA (~0.18xSio2)
    DATA RIVDICYR(15)/2916./! from HCO3 / GEMS
    DATA RIVTALKYR(15)/2918./! Schneider et al 2007 /

!--NN1

    DATA RIVPO4YR(16)/13.81/
    DATA RIVNO3YR(16)/137.2/
    DATA RIVNH4YR(16)/21./
    DATA RIVSiO2YR(16)/92.85/
    DATA RIVDOPYR(16)/4.14/
    DATA RIVPOPYR(16)/4.14/ !assume roughly =DOP
    DATA RIVDONYR(16)/21.95/   !assume roughly =13% of TN (229)
    DATA RIVPONYR(16)/21.95/   !assume roughly =13% of TN (TIN =74% TN)
    DATA RIVDOCYR(16)/1145.5/  !redCN*RIVER_PO_PON_DATA -600 (6.625*12=79.5 x 29=2305)
    DATA RIVPOCYR(16)/1145.5/ !redCN*RIVER_PO_PON_DATA -600
    DATA RIVPOSiYR(16)/16.73/ !(~0.18xSio2)
    DATA RIVDICYR(16)/2916./!
    DATA RIVTALKYR(16)/2918./!

!--CETINA

    DATA RIVPO4YR(17)/18.34/
    DATA RIVNO3YR(17)/358.5/
    DATA RIVNH4YR(17)/21./
    DATA RIVSiO2YR(17)/95.2/
    DATA RIVDOPYR(17)/5.5/
    DATA RIVPOPYR(17)/5.5/ !assume roughly =DOP
    DATA RIVDONYR(17)/57.36/   !assume roughly =13% of TN (229)
    DATA RIVPONYR(17)/57.36/   !assume roughly =13% of TN (TIN =74% TN)
    DATA RIVDOCYR(17)/3600.0/  !redCN*RIVER_PO_PON_DATA -600 (6.625*12=79.5 x 29=2305)
    DATA RIVPOCYR(17)/3600.0/ !redCN*RIVER_PO_PON_DATA -600
    DATA RIVPOSiYR(17)/17.136/ !(~0.18xSio2)
    DATA RIVDICYR(17)/2916./!
    DATA RIVTALKYR(17)/2918./!


!--NERETVA

    DATA RIVPO4YR(18)/3.5/ !mean value (mmol/m3)
    DATA RIVNO3YR(18)/5.5/ !mean value (mmol/m3)
    DATA RIVNH4YR(18)/21./ !21
    DATA RIVSiO2YR(18)/92.85/ !mean value (mmol/m3)
    DATA RIVDOPYR(18)/1.05/ !0.3*PO4 (mmol/m3)
    DATA RIVPOPYR(18)/1.05/ !0.3*PO4 (mmol/m3)
    DATA RIVDONYR(18)/0.88/   !RIVNO3YR*0.16
    DATA RIVPONYR(18)/0.88/   !RIVNO3YR*0.16
    DATA RIVDOCYR(18)/926.4/  !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOCYR(18)/926.4/ !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOSiYR(18)/16.73/ !(~0.18xSio2)
    DATA RIVDICYR(18)/2916./!
    DATA RIVTALKYR(18)/2918./!

!-ΚΡΚΑ

    DATA RIVPO4YR(19)/11.1/ !mean value (mmol/m3)
    DATA RIVNO3YR(19)/131./ !mean value (mmol/m3)
    DATA RIVNH4YR(19)/21./ !21
    DATA RIVSiO2YR(19)/134.6/ !mean value (mmol/m3)
    DATA RIVDOPYR(19)/3.33/ !0.3*PO4 (mmol/m3)
    DATA RIVPOPYR(19)/3.33/ !0.3*PO4 (mmol/m3)
    DATA RIVDONYR(19)/0.88/   !RIVNO3YR*0.16
    DATA RIVPONYR(19)/0.88/   !RIVNO3YR*0.16
    DATA RIVDOCYR(19)/926.4/  !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOCYR(19)/926.4/ !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOSiYR(19)/24.2/ !(~0.18xSio2)
    DATA RIVDICYR(19)/2916./!
    DATA RIVTALKYR(19)/2918./!


!-ΝΝ2

    DATA RIVPO4YR(20)/7.85/ !mean value (mmol/m3)
    DATA RIVNO3YR(20)/92.7/ !mean value (mmol/m3)
    DATA RIVNH4YR(20)/21./ !21
    DATA RIVSiO2YR(20)/92.9/ !mean value (mmol/m3)
    DATA RIVDOPYR(20)/2.355/ !0.3*PO4 (mmol/m3)
    DATA RIVPOPYR(20)/2.355/ !0.3*PO4 (mmol/m3)
    DATA RIVDONYR(20)/14.9/   !RIVNO3YR*0.16
    DATA RIVPONYR(20)/14.9/   !RIVNO3YR*0.16
    DATA RIVDOCYR(20)/584.5/  !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOCYR(20)/584.5/ !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOSiYR(20)/16.7/ !(~0.18xSio2)
    DATA RIVDICYR(20)/2916./!
    DATA RIVTALKYR(20)/2918./!

! Adige

    DATA RIVPO4YR(21)/13.4/ !mean value (mmol/m3)
    DATA RIVNO3YR(21)/68.7/ !mean value (mmol/m3)
    DATA RIVNH4YR(21)/21./ !21
    DATA RIVSiO2YR(21)/92.9/ !mean value (mmol/m3)
    DATA RIVDOPYR(21)/4.02/ !0.3*PO4 (mmol/m3)
    DATA RIVPOPYR(21)/4.02/ !0.3*PO4 (mmol/m3)
    DATA RIVDONYR(21)/11./   !RIVNO3YR*0.16
    DATA RIVPONYR(21)/11./   !RIVNO3YR*0.16
    DATA RIVDOCYR(21)/274.5/  !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOCYR(21)/274.5/ !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOSiYR(21)/16.7/ !(~0.18xSio2)
    DATA RIVDICYR(21)/2916./!
    DATA RIVTALKYR(21)/2918./!


!-ΝΝ3

    DATA RIVPO4YR(22)/15./ !mean value (mmol/m3)
    DATA RIVNO3YR(22)/691.1/ !mean value (mmol/m3)
    DATA RIVNH4YR(22)/21./ !21
    DATA RIVSiO2YR(22)/137.9/ !mean value (mmol/m3)
    DATA RIVDOPYR(22)/4.5/ !0.3*PO4 (mmol/m3)
    DATA RIVPOPYR(22)/4.5/ !0.3*PO4 (mmol/m3)
    DATA RIVDONYR(22)/110.6/   !RIVNO3YR*0.16
    DATA RIVPONYR(22)/110.6/   !RIVNO3YR*0.16
    DATA RIVDOCYR(22)/8192.7/  !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOCYR(22)/8192.7/ !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOSiYR(22)/24.8/ !(~0.18xSio2)
    DATA RIVDICYR(22)/2916./!
    DATA RIVTALKYR(22)/2918./!

! Brenta

    DATA RIVPO4YR(23)/10.95/ !mean value (mmol/m3)
    DATA RIVNO3YR(23)/240.1/ !mean value (mmol/m3)
    DATA RIVNH4YR(23)/21./ !21
    DATA RIVSiO2YR(23)/92.9/ !mean value (mmol/m3)
    DATA RIVDOPYR(23)/3.3/ !0.3*PO4 (mmol/m3)
    DATA RIVPOPYR(23)/3.3/ !0.3*PO4 (mmol/m3)
    DATA RIVDONYR(23)/38.4/   !RIVNO3YR*0.16
    DATA RIVPONYR(23)/38.4/   !RIVNO3YR*0.16
    DATA RIVDOCYR(23)/2452.8/  !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOCYR(23)/2452.8/ !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOSiYR(23)/16.7/ !(~0.18xSio2)
    DATA RIVDICYR(23)/2916./!
    DATA RIVTALKYR(23)/2918./!


! NN4

    DATA RIVPO4YR(24)/4.19/ !mean value (mmol/m3)
    DATA RIVNO3YR(24)/20.64/ !mean value (mmol/m3)
    DATA RIVNH4YR(24)/21./ !21
    DATA RIVSiO2YR(24)/92.9/ !mean value (mmol/m3)
    DATA RIVDOPYR(24)/1.26/ !0.3*PO4 (mmol/m3)
    DATA RIVPOPYR(24)/1.26/ !0.3*PO4 (mmol/m3)
    DATA RIVDONYR(24)/3.3/   !RIVNO3YR*0.16
    DATA RIVPONYR(24)/3.3/   !RIVNO3YR*0.16
    DATA RIVDOCYR(24)/926.4/  !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOCYR(24)/926.4/ !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOSiYR(24)/16.7/ !(~0.18xSio2)
    DATA RIVDICYR(24)/2916./!
    DATA RIVTALKYR(24)/2918./!
! NN5

    DATA RIVPO4YR(25)/13.5/ !mean value (mmol/m3)
    DATA RIVNO3YR(25)/834.3/ !mean value (mmol/m3)
    DATA RIVNH4YR(25)/21./ !21
    DATA RIVSiO2YR(25)/108.2/ !mean value (mmol/m3)
    DATA RIVDOPYR(25)/4.05/ !0.3*PO4 (mmol/m3)
    DATA RIVPOPYR(25)/4.05/ !0.3*PO4 (mmol/m3)
    DATA RIVDONYR(25)/133.5/   !RIVNO3YR*0.16
    DATA RIVPONYR(25)/133.5/   !RIVNO3YR*0.16
    DATA RIVDOCYR(25)/10013.3/  !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOCYR(25)/10013.3/ !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOSiYR(25)/19.5/ !(~0.18xSio2)
    DATA RIVDICYR(25)/2916./!
    DATA RIVTALKYR(25)/2918./!


! NN5

    DATA RIVPO4YR(26)/13.5/ !mean value (mmol/m3)
    DATA RIVNO3YR(26)/834.3/ !mean value (mmol/m3)
    DATA RIVNH4YR(26)/21./ !21
    DATA RIVSiO2YR(26)/108.2/ !mean value (mmol/m3)
    DATA RIVDOPYR(26)/4.05/ !0.3*PO4 (mmol/m3)
    DATA RIVPOPYR(26)/4.05/ !0.3*PO4 (mmol/m3)
    DATA RIVDONYR(26)/133.5/   !RIVNO3YR*0.16
    DATA RIVPONYR(26)/133.5/   !RIVNO3YR*0.16
    DATA RIVDOCYR(26)/10013.3/  !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOCYR(26)/10013.3/ !redCN*RIVDONYR -600 (6.625*12*RIVDONYR-600)
    DATA RIVPOSiYR(26)/19.5/ !(~0.18xSio2)
    DATA RIVDICYR(26)/2916./!
    DATA RIVTALKYR(26)/2918./!

             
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

    data anoloadpo4(12,1:nyr)/2.29, &
    2.15,2.07,1.03,1.21,1.29,1.43,1.81,0.83,0.58,0.61,0.84,0.47,0.32, &
    0.49,0.50,0.52,0.18,0.26,0.21,0.08 / !Semani & Vijose

    data anoloadpo4(13,1:nyr)/2.09, &
    2.29,1.89,1.15,1.36,1.29,1.64,1.89,0.92,0.77,0.7,1.01,0.6,0.39, &
    0.67,0.71,0.73,0.31,0.37,0.34,0.15 / !Shkumbini

    data anoloadpo4(14,1:nyr)/1.80, &
    2.41,1.36,1.33,1.72,1.39,1.78,1.81,1.08,1.11,0.74,1.13,0.77,0.54, &
    0.79,0.87,0.85,0.52,0.44,0.52,0.21/ ! Drin

    data anoloadpo4(15,1:nyr)/2.15, &
    1.19,1.19,1.35,2.54,1.76,1.66,1.78,1.10,1.02,0.86,0.98,1.03,1.21, &
    0.42,0.56,0.57,0.48,0.56,0.58,0.26/   ! Pescara

    data anoloadpo4(16,1:nyr)/1.92, &
    1.74,1.46,1.24,2.35,1.40,2.08,1.53,0.81,1.36,0.83,1.21,1.06,0.96, &
    0.38,0.75,1.14,0.53,0.42,0.43,0.22/ ! NN1

    data anoloadpo4(17,1:nyr)/1.37, &
    2.02,1.88,1.08,1.93,0.86,1.36,1.20,0.93,0.78,0.85,0.93,0.53,0.66, &
    0.42,0.25,0.36,0.22,0.12,0.36,0.12/  ! Cetina

    data anoloadpo4(18,1:nyr)/1.86, &
    2.19,1.16,1.13,1.71,1.34,1.38,1.05,1.00,0.89,0.48,0.77,0.35,0.38, &
    0.32,0.38,0.33,0.19,0.14,0.14,0.04/  ! Neretva

    data anoloadpo4(19,1:nyr)/1.88, &
    1.75,1.72,1.32,1.93,1.08,1.77,1.43,1.23,0.62,0.73,0.88,0.67,0.65, &
    0.53,0.58,0.65,0.33,0.33,0.38,0.13/ ! Krka

    data anoloadpo4(20,1:nyr)/2.00, &
    1.83,1.49,1.32,2.07,1.15,1.63,1.37,1.14,0.76,0.75,0.90,0.61,0.66, &
    0.44,0.56,0.61,0.29,0.32,0.31,0.15/ !NN2

    data anoloadpo4(21,1:nyr)/1.74, &
    2.15,1.55,1.52,1.52,1.44,1.21,1.67,1.32,1.16,0.97,0.93,0.91,0.85, &
    0.65,0.73,0.59,0.44,0.45,0.51,0.39/ !Adige

    data anoloadpo4(22,1:nyr)/2.04, &
    1.78,1.65,1.00,2.04,1.43,1.28,1.96,0.89,1.00,0.91,0.78,0.83,0.65, &
    0.50,0.89,0.76,0.33,0.37,0.35,0.33/   ! NN3

    data anoloadpo4(23,1:nyr)/1.43, &
    2.24,1.57,1.21,1.78,1.35,1.08,1.79,1.18,1.29,1.03,0.98,0.93,0.80, &
    0.64,0.81,0.73,0.38,0.47,0.49,0.43/ ! Brenta

    data anoloadpo4(24,1:nyr)/1.67, &
    1.86,1.62,1.20,1.68,1.72,1.25,1.78,1.14,1.07,1.14,1.11,0.91,0.81, &
    0.74,0.65,0.69,0.41,0.49,0.46,0.45/  ! NN4

    data anoloadpo4(25,1:nyr)/1.87, &
    1.38,1.92,1.20,1.72,1.80,1.51,1.80,1.00,0.95,0.97,0.93,0.89,0.67, &
    0.62,0.77,0.80,0.33,0.39,0.36,0.39/  ! NN5

    data anoloadpo4(26,1:nyr)/1.87, &
    1.38,1.92,1.20,1.72,1.80,1.51,1.80,1.00,0.95,0.97,0.93,0.89,0.67, &
    0.62,0.77,0.80,0.33,0.39,0.36,0.39/  ! NN5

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

    data anoloadno3(12,1:nyr)/1.55, &
    1.41,1.33,0.65,0.76,0.82,0.92,1.17,0.54,0.38,0.40,0.55,0.30,0.20, &
    0.28,0.26,0.22,0.05,0.03,0.03,0.03/ !Semani & Vijose

    data anoloadno3(13,1:nyr)/1.43, &
    1.51,1.20,0.72,0.84,0.78,1.00,1.16,0.57,0.48,0.43,0.63,0.37,0.23, &
    0.38,0.38,0.35,0.14,0.13,0.09,0.01/ !Shkumbini

    data anoloadno3(14,1:nyr)/1.20, &
    1.62,0.93,0.94,1.27,1.09,1.48,1.63,1.04,1.15,0.83,1.40,1.05,0.80, &
    1.28,1.55,1.65,1.10,1.03,1.30,0.56/ ! Drin

    data anoloadno3(15,1:nyr)/1.43, &
    0.81,0.83,0.98,1.94,1.43,1.44,1.66,1.12,1.13,1.05,1.29,1.50,1.92, &
    0.73,1.07,1.22,1.10,1.41,1.61,0.79/   ! Pescara

    data anoloadno3(16,1:nyr)/1.27, &
    1.18,1.03,0.90,1.82,1.15,1.84,1.47,0.84,1.55,1.04,1.66,1.59,1.60, &
    0.70,1.50,2.50,1.27,1.09,1.26,0.70/ ! NN1

    data anoloadno3(17,1:nyr)/0.92, &
    1.32,1.22,0.70,1.26,0.58,0.93,0.84,0.68,0.59,0.65,0.74,0.43,0.55, &
    0.36,0.21,0.30,0.17,0.09,0.24,0.06/  ! Cetina

    data anoloadno3(18,1:nyr)/1.24, &
    1.42,0.75,0.71,1.09,0.87,0.89,0.69,0.67,0.62,0.33,0.55,0.25,0.25, &
    0.20,0.22,0.15,0.05,0.05,0.05,0.05/  ! Neretva

    data anoloadno3(19,1:nyr)/1.28, &
    1.17,1.13,0.87,1.29,0.73,1.23,1.02,0.92,0.48,0.59,0.74,0.58,0.59, &
    0.52,0.58,0.68,0.35,0.35,0.42,0.15/ !Krka

    data anoloadno3(20,1:nyr)/1.35, &
    1.21,0.98,0.88,1.39,0.80,1.16,1.03,0.89,0.62,0.64,0.82,0.58,0.68, &
    0.48,0.63,0.72,0.35,0.41,0.42,0.22/ !NN2

    data anoloadno3(21,1:nyr)/1.15, &
    1.45,1.08,1.10,1.17,1.18,1.07,1.59,1.37,1.32,1.22,1.28,1.37,1.42, &
    1.20,1.48,1.33,1.09,1.21,1.52,1.27/ !Adige

    data anoloadno3(22,1:nyr)/1.36, &
    1.21,1.15,0.73,1.59,1.19,1.15,1.89,0.94,1.16,1.16,1.11,1.28,1.13, &
    0.97,1.88,1.81,0.82,1.09,1.12,1.15/   ! NN3

    data anoloadno3(23,1:nyr)/0.95, &
    1.51,1.09,0.88,1.35,1.10,0.94,1.68,1.21,1.43,1.25,1.31,1.36,1.29, &
    1.13,1.59,1.55,0.89,1.20,1.38,1.32/ ! Brenta

    data anoloadno3(24,1:nyr)/1.11, &
    1.26,1.13,0.87,1.28,1.39,1.08,1.67,1.17,1.20,1.39,1.48,1.33,1.31, &
    1.32,1.26,1.48,0.98,1.26,1.27,1.37/  ! NN4

    data anoloadno3(25,1:nyr)/1.23, &
    0.93,1.33,0.86,1.31,1.47,1.31,1.70,1.03,1.06,1.19,1.27,1.33,1.10, &
    1.12,1.55,1.78,0.79,1.05,1.07,1.28/  ! NN5

    data anoloadno3(26,1:nyr)/1.23, &
    0.93,1.33,0.86,1.31,1.47,1.31,1.70,1.03,1.06,1.19,1.27,1.33,1.10, &
    1.12,1.55,1.78,0.79,1.05,1.07,1.28/  ! NN5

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

    data anoq(12,1:nyr)/1.15,1.15, &
    1.14,0.60,0.75,0.86,0.88,1.22,0.62,0.49,0.58,1.15,0.74,0.58,1.04, &
    1.24,1.55,0.62,1.13,1.06,0.47/ !Semani & Vijose

    data anoq(13,1:nyr)/1.35,1.35, &
    1.14,0.71,0.88,0.89,0.96,1.19,0.63,0.58,0.59,1.03,0.69,0.50,0.95, &
    1.15,1.43,0.69,0.96,1.00,0.51/ !Shkumbini

    data anoq(14,1:nyr)/1.41,1.41, &
    0.80,0.79,1.05,0.89,1.01,1.10,0.70,0.77,0.56,0.94,0.71,0.54,0.88, &
    1.08,1.33,0.90,0.86,1.12,0.50/ ! Drin

    data anoq(15,1:nyr)/0.66,0.66, &
    0.66,0.77,1.49,1.07,1.07,1.22,0.81,0.81,0.74,0.83,0.97,1.24,0.47, &
    0.70,0.74,0.68,0.90,1.05,0.53/   ! Pescara

    data anoq(16,1:nyr)/0.96,0.96, &
    0.80,0.69,1.35,0.83,1.19,0.93,0.52,0.95,0.63,1.06,1.01,1.01,0.44, &
    0.95,1.55,0.80,0.69,0.82,0.47/ ! NN1

    data anoq(17,1:nyr)/0.48,0.48, &
    0.46,0.28,0.52,0.25,0.34,0.33,0.29,0.27,0.33,0.84,0.54,0.79,0.60, &
    0.40,0.64,0.46,0.32,1.10,0.44/  ! Cetina

    data anoq(18,1:nyr)/1.07,1.07, &
    0.59,0.61,0.99,0.85,0.95,0.81,0.88,0.88,0.55,1.21,0.66,0.83,0.82, &
    1.23,1.27,0.90,0.86,1.17,0.42/  ! Neretva

    data anoq(19,1:nyr)/0.97,0.97, &
    0.97,0.77,1.18,0.70,0.94,0.82,0.77,0.42,0.56,0.95,0.80,0.88,0.83, &
    1.02,1.29,0.75,0.84,1.13,0.45/ ! Krka

    data anoq(20,1:nyr)/1.03,1.03, &
    0.86,0.79,1.29,0.77,0.98,0.90,0.82,0.60,0.66,1.04,0.79,0.98,0.74, &
    1.06,1.35,0.73,0.94,1.06,0.62/ !NN2

    data anoq(21,1:nyr)/1.21,1.21, &
    0.88,0.87,0.90,0.89,0.80,1.18,1.00,0.95,0.87,0.92,0.99,1.02,0.86, &
    1.07,1.07,0.90,1.01,1.29,1.11/ !Adige

    data anoq(22,1:nyr)/0.95,0.95, &
    0.88,0.55,1.17,0.86,0.74,1.20,0.59,0.72,0.72,0.82,0.96,0.84,0.73, &
    1.43,1.41,0.65,0.87,0.93,0.97/   ! NN3

    data anoq(23,1:nyr)/1.17,1.17, &
    0.82,0.64,0.97,0.77,0.73,1.27,0.90,1.06,0.92,0.92,0.96,0.91,0.80, &
    1.13,1.21,0.70,0.96,1.13,1.11/ ! Brenta

    data anoq(24,1:nyr)/1.04,1.04, &
    0.91,0.69,0.98,1.04,0.78,1.18,0.82,0.83,0.95,0.98,0.88,0.87,0.88, &
    0.84,1.18,0.79,1.03,1.07,1.18/  ! NN4

    data anoq(25,1:nyr)/0.73,0.73, &
    1.02,0.65,0.96,1.06,0.89,1.14,0.68,0.70,0.78,0.89,0.93,0.77,0.79, &
    1.10,1.34,0.61,0.82,0.86,1.05/  ! NN5

    data anoq(26,1:nyr)/0.73,0.73, &
    1.02,0.65,0.96,1.06,0.89,1.14,0.68,0.70,0.78,0.89,0.93,0.77,0.79, &
    1.10,1.34,0.61,0.82,0.86,1.05/  ! NN5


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

