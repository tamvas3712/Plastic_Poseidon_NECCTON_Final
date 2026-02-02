#ifdef ERSEM
!***********************************************************************
!*                                                                    **
!* Version 11   May 1996                                              **
!*                                                                    **
!***********************************************************************
!*  File: Bennut.for                  Benthic Nutrient Dynamics (OL)  **
!***********************************************************************
!* Uni - Oldenburg  1.11.93                                           **
!* W.Ebenhoeh   C.Kohlmeier                                           **
!* E-MAIL: cora@teafix.math.uni-oldenburg.de                          **
!***********************************************************************
!* This submodel calculates the nutrient dynamics of the benthic      **
!* system. There exists an alternative subroutine written by Piet     **
!* Ruardij (NIOZ), It is located in bennut_nioz.for.                  **
!***********************************************************************

    SUBROUTINE Nutrient_DynamicsOL(I,jMU,jMI,jMN,irrenh,turenh)
!! Nutrient dynamics
    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'ndznut_oldb.fcm'

    INCLUDE 'struc.def'

!      RECORD /npso/ jMU,jMI,jMN
    REAL :: jMU(7),JMI(7),jMN(7)
    REAL :: irrenh,turenh
    REAL :: eTq,eMM,eT,eN,partQ
    REAL :: jM4M3n,jM3M4n,jMIo2,jMIno3,MU_m
    REAL :: benthic_morfology,poro,M1ads
    REAL :: vG2,vM3,vM1,vM11,vM4,vM5,vG3
    REAL :: diff1,diff2,diff3,cmix,d1,d2,d3,dum
    REAL :: rsil,jmun
    COMMON /Profile/ diff1,diff2,diff3,cmix,d1,d2,d3
!      RECORD /Profile/ profO2,profNO3,profN,profP,profS,profCO2,profD
! Vertical profiles of benthic nutrients:
!      STRUCTURE /Profile/
!          REAL s1,s2,s3,a0,a1,a2,a3,v1,v2,v3,m1,m2,m3,mdel,d_
!      END STRUCTURE
    REAL :: profO2(15),profNO3(15),profN(15),profP(15) &
    ,profS(15),profCO2(15),profD(15)
    integer :: I,J

    J=0

!--------------------------------------------
! Nitrification & Denitrification in mmol/day
!--------------------------------------------

!* Nitrification:
! Reaction: (NH4+,OH-) + 2*O2 -> (NO3-,H+) + 2*H2O
! treated as first order reaction for NH4 in the oxygenated layer
! Average nitrate density (mmol/m3): MU_m
    MU_m = stvar(K3n,I)/(stvar(D1m,I)+(stvar(D2m,I)-stvar(D1m,I))/3.)

    eT = eTq(ETW(I),q10nit$)
    eN = eMM(hM4M3$,MU_m)

    jM4M3n = sM4M3$*stvar(K4n,I)*(stvar(D1m,I)/d_tot$)*eT*eN
          
    Srvar(K4n,I) = Srvar(K4n,I) -     jM4M3n
    Srvar(K3n,I) = Srvar(K3n,I) +     jM4M3n
    Srvar(G2o,I) = Srvar(G2o,I) - xno3$*jM4M3n

    jMU(1)   = jMU(1)   -     jM4M3n
    jMU(6) = jMU(6) +     jM4M3n
    jMU(4)  = jMU(4)  - xno3$*jM4M3n

!* Denitrification:
! The part pammon$ (maximal) of anaerobic respiration reduces  NO3.
! From this NO3 reduction the part pdenit$ goes to N2-gas.

    eN = eMM(MU_m/3.,hM3G4$)
! "borrowed" oxygen consumption in anaerobic layer:
! CCCCCCC
!      jMIo2  = SK6e(I) - jMI.o2
!      jMIo2  = SK6e(I)

! to avoid numerical problems, use the recalculated value from the record
!       jMIo2=jMI.o2
    jMIo2=jMI(4)

! "expression in nitrate reduction (100%):
    jMIno3 = -jMIo2/(xno3$ - xn2$*pdenit$)
    jM3M4n = jMIno3*eN*pammon$*(1.0-pdenit$)
    jM3G4n = jMIno3*eN*pammon$*     pdenit$

    Srvar(K14n,I) = Srvar(K14n,I) +       jM3M4n
    Srvar(K3n,I)  = Srvar(K3n,I)  -       jM3M4n -      jM3G4n
    Srvar(G4n,I)  = Srvar(G4n,I)  +       jM3G4n
    Srvar(K6e,I)  = Srvar(K6e,I)  + xno3$*jM3M4n + (xno3$-xn2$)*jM3G4n

!      jMI.n   = jMI.n   +       jM3M4n
!      jMI.no3 = jMI.no3 -       jM3M4n -      jM3G4n
!      jMI.n2  = jMI.n2  +       jM3G4n
!      jMI.o2  = jMI.o2  + xno3$*jM3M4n + (xno3$-xn2$)*jM3G4n

    jMI(1)   = jMI(1)   +       jM3M4n
    jMI(6) = jMI(6) -       jM3M4n -      jM3G4n
    jMI(7)  = jMI(7)  +       jM3G4n
    jMI(4)  = jMI(4)  + xno3$*jM3M4n + (xno3$-xn2$)*jM3G4n


!--------------------------------------------
! Silicateregeneration - preliminary
!--------------------------------------------


! erobic layer: 0 .. D1m(I)
    rsil = sQ6M5$*partq(stvar(D9m,I), 0., stvar(D1m,I), d_tot$)

    Srvar(Q6s,I) = Srvar(Q6s,I) - rsil*stvar(Q6s,I)
    Srvar(K5s,I) = Srvar(K5s,I) + rsil*stvar(Q6s,I)

    jMU(3) = jMU(3) + rsil*stvar(Q6s,I)

    Srvar(D9m,I) = Srvar(D9m,I) + (stvar(D1m,I)*0.5-stvar(D9m,I))*rsil

! ower layer: D1m(I) .. d_tot$
    rsil = sQ6M5$*partq(stvar(D9m,I),stvar(D1m,I),d_tot$,d_tot$)

    Srvar(Q6s,I) = Srvar(Q6s,I) - rsil*stvar(Q6s,I)
    Srvar(K5s,I) = Srvar(K5s,I) + rsil*stvar(Q6s,I)

!      jMI.s = jMI.s + rsil*Q6s(I)

    jMI(3) = jMI(3) + rsil*stvar(Q6s,I)

    Srvar(D9m,I) = Srvar(D9m,I) + stvar(D1m,I)*rsil
             
!------------------------------------------
! Nutrient profiles and surface gradients
!------------------------------------------

! Preparing the COMMON /Profile/ :
    diff1  = EDZ_1$ *irrenh
    diff2  = EDZ_2$ *irrenh
    diff3  = EDZ_3$ *irrenh
    cmix   = EDZ_mix$
    d1  = stvar(D1m,I)
    d2  = stvar(D2m,I)
    d3  = d_tot$

! Volume factors:
    poro=qPW$
    M1ads=M1ads$
     
    IF (N_COMP-N_UPPER$ > 1) THEN
        poro=benthic_morfology(1,I)
        M1ads=benthic_morfology(2,I)
    ENDIF

    vG2  = poro
    vM3  = poro
    vM4  = poro*M4ads$
    vM1  = poro*M1ads
    vM11 = poro*M11ads$
    vM5  = poro
    vG3  = poro

! profile parameters:

!      jmun = jmu.n
!      IF (jmun .LT. 0.) THEN
!         jmu.n = jmun*N4n(I)/(N4n(I)+.5)
!         jmi.n = jmi.n + (jmun - jmu.n)
!      ENDIF
!      jmu.co2 = SO3c(i)
!      jmi.co2 = 0.
!      CALL Prof_Parameter(profO2,  jMU.o2, jMI.o2, 0., vG2,vG2,vG2)
!      CALL Prof_Parameter(profNO3, jMU.no3,jMI.no3,0., vM3,vM3,vM3)
!      CALL Prof_Parameter(profN,   jMU.n,  jMI.n,  0., vM4,vM4,vM4)
!      CALL Prof_Parameter(profP,   jMU.p,  jMI.p,  0., vM1,vM1,vM11)
!      CALL Prof_Parameter(profS,   jMU.s,  jMI.s,  0., vM5,vM5,vM5)
!      CALL Prof_Parameter(profCO2, jMU.co2,jMI.co2,0., vG3,vG3,vG3)
!      CALL Prof_Parameter(profD,   d1,d2-d1,d3-d2, 1.,1.,1.)

! profile parameters:

    jmun = jmu(1)
    IF (jmun < 0.) THEN
        jmu(1) = jmun*stvar(N4n,I)/(stvar(N4n,I)+.5)
        jmi(1) = jmi(1) + (jmun - jmu(1))
    ENDIF
    jmu(5) = Srvar(O3c,i)
    jmi(5) = 0.
    CALL Prof_Parameter(profO2,  jMU(4), jMI(4), 0., vG2,vG2,vG2)
    CALL Prof_Parameter(profNO3, jMU(6),jMI(6),0., vM3,vM3,vM3)
    CALL Prof_Parameter(profN,   jMU(1),  jMI(1),  0., vM4,vM4,vM4)
    CALL Prof_Parameter(profP,   jMU(2),  jMI(2),  0., vM1,vM1,vM11)
    CALL Prof_Parameter(profS,   jMU(3),  jMI(3),  0., vM5,vM5,vM5)
    CALL Prof_Parameter(profCO2, jMU(5),jMI(5),0., vG3,vG3,vG3)
    CALL Prof_Parameter(profD,   d1,d2-d1,d3-d2, 1.,1.,1.)


! Preparing the COMMON /Profile/ :
    diff1  = EDZ_1$ *irrenh
    diff2  = EDZ_2$ *irrenh
    diff3  = EDZ_3$ *irrenh
    d1  = stvar(D1m,I)
    d2  = stvar(D2m,I)
    d3  = d_tot$

    cmix   = 0.
    CALL EquProfile(0.,1.,profD,dum)
    cmix   = EDZ_mix$
        
! oxygen
!      CALL EndProfile(O2o(I),G2o(I),profO2,jMN.o2)
!      jMN.o2 = jMN.o2 - profO2.mdel/relax_o$

! Change of oxigen horizon:
!      SD1m(I) = SD1m(I) + (profO2.d_-D1m(I))/relax_o$
! oxygen
    CALL EndProfile(stvar(O2o,I), stvar(G2o,I), profO2, jMN(4))
    jMN(4) = jMN(4) - profO2(14)/relax_o$

! Change of oxigen horizon:
    Srvar(D1m,I) = Srvar(D1m,I) + (profO2(15)-stvar(D1m,I))/relax_o$

! nitrate
!      CALL EndProfile(N3n(I),K3n(I),profNO3,jMN.no3)
!      jMN.no3 = jMN.no3 - profNO3.mdel/relax_m$

! Change of nitrate horizon:
!      SD2m(I) = SD2m(I) + (profNO3.d_-D2m(I))/relax_m$

! nitrate
    CALL EndProfile(stvar(N3n,I), stvar(K3n,I), profNO3, jMN(6))
    jMN(6) = jMN(6) - profNO3(14)/relax_m$

! Change of nitrate horizon:
    Srvar(D2m,I) = Srvar(D2m,I) + (profNO3(15)-stvar(D2m,I))/relax_m$
! addition for consistancy with nioz version
    Srvar(xD2m,I) = Srvar(D2m,I)
! ammonium
!      CALL EquProfile(N4n(I),K4n(I),profN,jMN.n)
!      CALL NonEquFlux(profN,profD,jMN.n)

! ammonium
    CALL EquProfile(stvar(N4n,I), stvar(K4n,I),profN,jMN(1))
    CALL NonEquFlux(profN,profD,jMN(1))
!-* Needed only for inspection:
!-*      CALL EquProfile(N4n(I),K4n(I),profN,jMN.n)
!-*      m4n_0 = profN.a0
!-*      m4n_1 = profN.a1
!-*      m4n_2 = profN.a2
!-*      m4n_3 = profN.a3
! phospate
!      CALL EquProfile(N1p(I),K1p(I),profP,jMN.p)
!      CALL NonEquFlux(profP,profD,jMN.p)


! phospate
    CALL EquProfile(stvar(N1p,I), stvar(K1p,I),profP,jMN(2))
    CALL NonEquFlux(profP,profD,jMN(2))
!-*      CALL EquProfile(N1p(I),K1p(I),profP,jMN.p)
!-*      m1p_0 = profP.a0
!-*      m1p_1 = profP.a1
!-*      m1p_2 = profP.a2
!-*      m1p_3 = profP.a3


! silicate
!      CALL EquProfile(N5s(I),K5s(I),profS,jMN.s)
!      CALL NonEquFlux(profS,profD,jMN.s)
! silicate
    CALL EquProfile(stvar(N5s,I), stvar(K5s,I), profS, jMN(3))
    CALL NonEquFlux(profS,profD,jMN(3))

! carbon dioxide
!      CALL EquProfile(O3c(I),G3c(I),profCO2,jMN.co2)
!      CALL NonEquFlux(profCO2,profD,jMN.co2)



! carbon dioxide
    CALL EquProfile(stvar(O3c,I), stvar(G3c,I), profCO2, jMN(5))
    CALL NonEquFlux(profCO2,profD,jMN(5))


! nitrate gas:
!      jMN.n2 = 0.
    jmn(7) = 0.
!-----------
! Diffusion
!-----------
    CALL NDiffusion(I,jMN)

! Average concentrations for nutrients in mmol/m3PW
    M3n(I) = stvar(K3n,I) / (stvar(D2m,I)*vM3)
    M4n(I) = stvar(K4n,I) / (d_tot$*vM4)
    M1p(I) = stvar(K1p,I) / &
    (stvar(D2m,I)*vM1 + (d_tot$-stvar(D2m,I))*vM11 )
             
    M5s(I) = stvar(K5s,I) / (d_tot$*vM5)

    RETURN
    end SUBROUTINE Nutrient_DynamicsOL

!***********************************************************************

    SUBROUTINE EndProfile(a_water,mass,p,f0)
!! Vertical profiles of benthic nutrients ??
    IMPLICIT NONE
    INCLUDE 'struc.def'
! Vertical profiles of benthic nutrients:
!      STRUCTURE /Profile/
!          REAL s1,s2,s3,a0,a1,a2,a3,v1,v2,v3,m1,m2,m3,mdel,d_
!      END STRUCTURE

    REAL :: diff1,diff2,diff3,cmix,d1,d2,d3
    COMMON /Profile/ diff1,diff2,diff3,cmix,d1,d2,d3
!      RECORD /Profile/ p
    REAL :: p(15)
    REAL :: a_water,mass,f0,f1,f2,modconc
    LOGICAL :: case1,case2,case3,case4

! fluxes from Sources:
!      f0 = p.s1+ p.s2+ p.s3
!      f1 =       p.s2+ p.s3
!      f2 =             p.s3
!     f3 = 0.
! fluxes from Sources:
    f0 = p(1)+ p(2)+ p(3)
    f1 =       p(2)+ p(3)
    f2 =             p(3)
     
! Surface concentration a0:
!      p.a0 = modconc(a_water,f0,cmix)
    p(4) = modconc(a_water,f0,cmix)
! Case differentiation:
! case1: oxigen
! case2: nitrate
! case4: ammonium,phosphate,silicate,co2

!      case1 = ((p.s1.LT.0.) .AND. (p.s2.LE.0.) .AND. (p.s3.EQ.0.))
!      case2 = ((p.s1.GE.0.) .AND. (p.s2.LT.0.) .AND. (p.s3.LE.0.))
!      case3 = ((p.s1.GE.0.) .AND. (p.s2.GE.0.) .AND. (p.s3.LT.0.))
!      case4 = .NOT. (case1 .OR. case2 .OR. case3)
    case1 = ((p(1).LT.0.) .AND. (p(2).LE.0.) .AND. (p(3).EQ.0.))
    case2 = ((p(1).GE.0.) .AND. (p(2).LT.0.) .AND. (p(3).LE.0.))
    case3 = ((p(1).GE.0.) .AND. (p(2).GE.0.) .AND. (p(3).LT.0.))
    case4 = .NOT. (case1 .OR. case2 .OR. case3)


! Profile in form of up to three parabular pieces:

!      IF (case1) THEN
!         CALL endarc(p.a0,p.a1, f0,f1, diff1, 0.,p.d_,d3, p.m1)
!         p.m2 = 0.
!         p.m3 = 0.
!      ENDIF

!      IF (case2) THEN
!         CALL arc   (p.a0,p.a1, f0,f1, diff1, 0.,d1,      p.m1)
!         CALL endarc(p.a1,p.a2, f1,f2, diff2, d1,p.d_,d3, p.m2)
!         p.m3 = 0.
!      ENDIF

!      IF (case3) THEN
!         CALL arc   (p.a0,p.a1, f0,f1, diff1, 0.,d1,      p.m1)
!         CALL arc   (p.a1,p.a2, f1,f2, diff2, d1,d2,      p.m2)
!         CALL endarc(p.a2,p.a3, f2,0., diff3, d2,p.d_,d3, p.m3)
!      ENDIF

!      IF (case4) THEN
!         CALL arc   (p.a0,p.a1, f0,f1, diff1, 0.,d1,      p.m1)
!         CALL arc   (p.a1,p.a2, f1,f2, diff2, d1,d2,      p.m2)
!         CALL arc   (p.a2,p.a3, f2,0., diff3, d2,d3,      p.m3)
!         p.d_ = d3
!      ENDIF

!      p.mdel = p.m1*p.v1 + p.m2*p.v2 + p.m3*p.v3 - mass
! Profile in form of up to three parabular pieces:

    IF (case1) THEN
        CALL endarc(p(4),p(5), f0,f1, diff1, 0.,p(15),d3,p(11))
        p(12) = 0.
        p(13) = 0.
    ENDIF

    IF (case2) THEN
        CALL arc   (p(4),p(5), f0,f1, diff1, 0.,d1,      p(11))
        CALL endarc(p(5),p(6), f1,f2, diff2, d1,p(15),d3, p(12))
        p(13) = 0.
    ENDIF

    IF (case3) THEN
        CALL arc   (p(4),p(5), f0,f1, diff1, 0.,d1,      p(11))
        CALL arc   (p(5),p(6), f1,f2, diff2, d1,d2,      p(12))
        CALL endarc(p(6),p(7), f2,0., diff3, d2,p(15),d3, p(13))
    ENDIF

    IF (case4) THEN
        CALL arc   (p(4),p(5), f0,f1, diff1, 0.,d1,      p(11))
        CALL arc   (p(5),p(6), f1,f2, diff2, d1,d2,      p(12))
        CALL arc   (p(6),p(7), f2,0., diff3, d2,d3,      p(13))
        p(15) = d3
    ENDIF

    p(14) = p(11)*p(8) + p(12)*p(9) + p(13)*p(10) - mass

    RETURN
    end SUBROUTINE EndProfile







    SUBROUTINE EquProfile(a_water,mass,p,f0)
!! ?? Calculate profile of ??
    IMPLICIT NONE
    INCLUDE 'struc.def'

    REAL :: diff1,diff2,diff3,cmix,d1,d2,d3
    COMMON /Profile/ diff1,diff2,diff3,cmix,d1,d2,d3
!      RECORD /Profile/ p
    REAL :: p(15)
    REAL :: a_water,mass,f0,f1,f2,modconc

! fluxes from Sources:
!      f0 = p.s1+ p.s2+ p.s3
!      f1 =       p.s2+ p.s3
!      f2 =             p.s3
!     f3 = 0.
     
! Surface concentration a0:
!      p.a0 = modconc(a_water,f0,cmix)

! Profile in form of three parabular pieces:

!      CALL arc   (p.a0,p.a1, f0,f1, diff1, 0.,d1,      p.m1)
!      CALL arc   (p.a1,p.a2, f1,f2, diff2, d1,d2,      p.m2)
!      CALL arc   (p.a2,p.a3, f2,0., diff3, d2,d3,      p.m3)
!      p.d_ = d3

!      p.mdel = p.m1*p.v1 + p.m2*p.v2 + p.m3*p.v3 - mass
! fluxes from Sources:
    f0 = p(1)+ p(2)+ p(3)
    f1 =       p(2)+ p(3)
    f2 =             p(3)
!     f3 = 0.

! Surface concentration a0:
    p(4) = modconc(a_water,f0,cmix)

! Profile in form of three parabular pieces:

    CALL arc   (p(4),p(5), f0,f1, diff1, 0.,d1,      p(11))
    CALL arc   (p(5),p(6), f1,f2, diff2, d1,d2,      p(12))
    CALL arc   (p(6),p(7), f2,0., diff3, d2,d3,      p(13))
    p(15) = d3

    p(14) = p(11)*p(8) + p(12)*p(9) + p(13)*p(10) - mass

    RETURN
    end SUBROUTINE EquProfile





    REAL FUNCTION modconc(conc,flux,cmix)
!!  Modification of surface concentration by the diffusion flux
     
    IMPLICIT NONE
    REAL :: conc,flux,cmix
! conc mg/m3, flux mg/m2day, cmix day/m

    IF (flux >= 0.) THEN
        modconc = conc + cmix*flux
    ELSE
        modconc = conc*conc/(conc - cmix*flux)
    ENDIF
    RETURN
    end FUNCTION modconc


!***********************************************************************

    SUBROUTINE NonEquFlux(prof,profD,j_diff)
!! ??
    IMPLICIT NONE
    INCLUDE 'struc.def'
!      RECORD /Profile/ prof,profD
    REAL :: prof(15),profD(15)
    REAL :: j_diff,md,factor

!      md = prof.v1*profD.m1 + prof.v2*profD.m2 +prof.v3*profD.m3
!      factor = prof.mdel/md

!      prof.s1 = prof.s1 - profD.s1*factor
!      prof.s2 = prof.s2 - profD.s2*factor
!      prof.s3 = prof.s3 - profD.s3*factor

!      j_diff = prof.s1 + prof.s2 + prof.s3

    md = prof(8)*profD(11) + prof(9)*profD(12) +prof(10)*profD(13)
    factor = prof(14)/md

    prof(1) = prof(1) - profD(1)*factor
    prof(2) = prof(2) - profD(2)*factor
    prof(3) = prof(3) - profD(3)*factor

    j_diff = prof(1) + prof(2) + prof(3)


    RETURN
    end SUBROUTINE NonEquFlux

!***********************************************************************

    



    SUBROUTINE Prof_Parameter(prof,s1,s2,s3,v1,v2,v3)
!! ??
    IMPLICIT NONE
    INCLUDE 'struc.def'
!      RECORD /Profile/ prof
    REAL :: prof(15)
    REAL :: s1,s2,s3,v1,v2,v3

!      prof.s1 = s1
!      prof.s2 = s2
!      prof.s3 = s3
!      prof.v1 = v1
!      prof.v2 = v2
!      prof.v3 = v3

    prof(1) = s1
    prof(2) = s2
    prof(3) = s3
    prof(8) = v1
    prof(9) = v2
    prof(10) = v3


    RETURN
    end SUBROUTINE Prof_Parameter

!***********************************************************************

    SUBROUTINE arc(a0,a1,f0,f1,diff,d0,d1,m1)
!! ??
    IMPLICIT NONE
    REAL :: a0,a1,g0,g1,d0,d1,m1,f0,f1,diff

    g0 = f0/diff
    g1 = f1/diff

    a1 = a0 + (g0+g1)*(d1-d0)/2.
    m1 = (a0 + (g0+g1/2.)*(d1-d0)/3.)*(d1-d0)

    RETURN
    end SUBROUTINE arc

!***********************************************************************

    SUBROUTINE endarc(a0,a1,f0,f1,diff,d0,d1,dt,m1)
!! ??
    IMPLICIT NONE
    REAL :: a0,a1,g0,g1,d0,d1,dt,m1,f0,f1,diff,dg,pg,vlow
    DATA vlow / 1.E-10 /


    g0 = f0/diff
    g1 = f1/diff
    pg = g0 + g1


    if ( abs(pg) > vlow) then
        dg = (g0 + 2.*g1)/pg
    else
        pg = vlow * SIGN(1.,pg)
        if ((abs(g0) < vlow) .AND. (abs(g1) < vlow)) then
            dg = 1.5
        else
            if ( abs(g0) < vlow ) dg = 2
            if ( abs(g1) < vlow ) dg = 1
        endif
    endif

    d1 = d0 - 2.*a0/pg
    m1 = a0*(d1-d0)*dg/3.

!        m1 = a0*(d1-d0)*(g0+2.*g1)/(g0+g1)/3. ! alte Version
    a1 = 0.

    IF (d1 > dt) THEN
        CALL arc(a0,a1,f0,f1,diff,d0,dt,m1)
        d1=dt
    ENDIF

    RETURN
    end SUBROUTINE endarc


!***********************************************************************
!*               END OLDENBURG DYNAMIC                                **
!***********************************************************************


#else
    subroutine bennut
    return
    end subroutine bennut
#endif


