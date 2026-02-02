#ifdef ERSEM
!***********************************************************************
!*                                                                    **
!* Version 11   May 1996                                              **
!*                                                                    **
!***********************************************************************
!*  File: general.for            small general purpose routines       **
!***********************************************************************

!***********************************************************************
!       * * * * *         Auxiliary routines         * * * * *         *
!***********************************************************************


SUBROUTINE Timestop
    IMPLICIT NONE
    RETURN
    end SUBROUTINE Timestop




REAL FUNCTION eMM(x,m)
!!  Michaelis-Menten-Kinetics
    IMPLICIT NONE
    REAL :: x,m

    IF (x >= 0.) THEN
        IF (m > 0.) THEN
            eMM=x/(m+x)
        ELSE
            eMM = 1.0
        ENDIF
    ELSE
        eMM = 0.
    ENDIF
     
    RETURN
    end FUNCTION eMM




REAL FUNCTION eMM2(x,m)
!!  Quadratic-Michaelis-Menten-Kinetics
    IMPLICIT NONE
    REAL :: x,m,eMM

    IF (x > 0.) THEN
        eMM2 = eMM(x*x,m*m)
    ELSE
        eMM2 = 0.
    ENDIF
     
    RETURN
    end FUNCTION eMM2




REAL FUNCTION eMM3(x,m)
!!   cubic-Michaelis-Menten-Kinetics
    IMPLICIT NONE
    REAL :: x,m,eMM

    IF (x > 0.) THEN
        eMM3 = eMM(x*x*x,m*m*m)
    ELSE
        eMM3 = 0.
    ENDIF
     
    RETURN
    end FUNCTION eMM3



!---------------------------  ____                    _____ eramp
!  eramp(x,m) = min(1.,x/m)       \____ eramp_   ____/
!---------------------------       \
!                                   eramp__

REAL FUNCTION eramp(x,m)
!!  eramp(x,m) = min(1.,x/m) 
    IMPLICIT NONE
    REAL :: x,m

    IF (x < 0.) THEN
        eramp = 0.
    ELSE
        IF (x < m) THEN
            eramp = x/m
        ELSE
            eramp = 1.
        ENDIF
    ENDIF

    RETURN
    end FUNCTION eramp





REAL FUNCTION eramp_(x,m)
    IMPLICIT NONE
    REAL :: x,m,eramp

    eramp_ = 1. - eramp(x,m)

    RETURN
    end FUNCTION eramp_






REAL FUNCTION eramp__(x,m)
    IMPLICIT NONE
    REAL :: x,m

    IF (x <= 0.) THEN
        eramp__ = 1.
    ELSE
        eramp__ = 1 - x/m
    ENDIF

    RETURN
    end FUNCTION eramp__







REAL FUNCTION eTq(T,q10)
!!  Temperature with q10 value
    IMPLICIT NONE
    REAL :: T,q10

    eTq = EXP( LOG(q10)*(T-10.)/10. )
     
    RETURN
    end FUNCTION eTq






SUBROUTINE FoodPartition4(rate,mfood,hfood,eF,food1,flux1, &
!!  This Subroutine distributes the uptake among four food components
    food2,flux2, &
    food3,flux3, &
    food4,flux4)


    IMPLICIT NONE
    REAL :: rate,mfood,hfood,eF
    REAL :: food1,flux1,food2,flux2,food3,flux3,food4,flux4
    REAL :: f1,f2,f3,f4,foodsum
    REAL :: eMM

    f1 = food1*eMM(food1,mfood)
    f2 = food2*eMM(food2,mfood)
    f3 = food3*eMM(food3,mfood)
    f4 = food4*eMM(food4,mfood)

    foodsum = f1 + f2 + f3 + f4

    eF = eMM(foodsum,hfood)

    IF (foodsum > 0.) THEN
        flux1 = rate * eF * f1/foodsum
        flux2 = rate * eF * f2/foodsum
        flux3 = rate * eF * f3/foodsum
        flux4 = rate * eF * f4/foodsum
    ELSE
        flux1 = 0.
        flux2 = 0.
        flux3 = 0.
        flux4 = 0.
    ENDIF

    RETURN
    end SUBROUTINE FoodPartition4







!***********************************************************************
!       * * * * *        Handling of Fluxes          * * * * *         *
!***********************************************************************
     
SUBROUTINE Combine(f,fc,fn,fp,fs)
!! Combine fluxes.
!! Combination of four components to a /cnps/ record f
    implicit none
    INCLUDE 'struc.def'
!      RECORD /cnps/ f
    REAL :: fc,fn,fp,fs
    REAL :: f(4)

    f(1) = fc
    f(2) = fn
    f(3) = fp
    f(4) = fs

    RETURN
    end SUBROUTINE Combine





SUBROUTINE Decomp(f,fc,fn,fp,fs)
!!  Decomposition of a /cnps/ record f into its four components
    implicit none
    INCLUDE 'struc.def'
!      RECORD /cnps/ f
    REAL :: fc,fn,fp,fs
    REAL :: f(4)

    fc = f(1)
    fn = f(2)
    fp = f(3)
    fs = f(4)
      
    RETURN
    end SUBROUTINE Decomp






SUBROUTINE  CombineN(f,fn,fp,fs,fo2,fco2,fno3,fn2)
!!  Combination of seven components to a /npso/ record f
    implicit none
    INCLUDE 'struc.def'
!      RECORD /npso/ f
    REAL :: fn,fp,fs,fo2,fco2,fno3,fn2
    REAL :: f(7)

    f(1) = fn
    f(2) = fp
    f(3) = fs
    f(4) = fo2
    f(5) = fco2
    f(6) = fno3
    f(7) = fn2
      
    RETURN
    END SUBROUTINE 
    




SUBROUTINE DecompN(f,fn,fp,fs,fo2,fco2,fno3,fn2)
!!  Decomposition of a /npso/ record f into its seven components
    implicit none
    INCLUDE 'struc.def'
!      RECORD /npso/ f
    REAL :: fn,fp,fs,fo2,fco2,fno3,fn2
    REAL :: f(7)

    fn   = f(1)
    fp   = f(2)
    fs   = f(3)
    fo2  = f(4)
    fco2 = f(5)
    fno3 = f(6)
    fn2  = f(7)
      
    RETURN
    end SUBROUTINE DecompN





SUBROUTINE ExN(f,SXn,SXp,SXs,SXo2,SXco2,SXno3,SXn2,mode)
!!  The flux f is extracted from the source terms of X
!!  mode = initEx : initialization
!!  mode = doEx   : difference
!!  initEx and doEx are parameters in struc.def
    implicit none
    INCLUDE 'struc.def'
!      RECORD /npso/ f
    LOGICAL :: mode
    REAL :: SXn,SXp,SXs,SXo2,SXco2,SXno3,SXn2
    REAL :: f(7)

    IF (mode .EQV. initEx) THEN
        f(1) = SXn
        f(2) = SXp
        f(3) = SXs
        f(4) = SXo2
        f(5) = SXco2
        f(6) = SXno3
        f(7) = SXn2
    ELSE
        f(1) = SXn   - f(1)
        f(2) = SXp   - f(2)
        f(3) = SXs   - f(3)
        f(4) = SXo2  - f(4)
        f(5) = SXco2 - f(5)
        f(6) = SXno3 - f(6)
        f(7) = SXn2  - f(7)
    ENDIF


    RETURN
    end SUBROUTINE ExN







SUBROUTINE Ex(f,SXc,SXn,SXp,SXs,mode)
!!  The flux f is extracted from the source terms of X
!!  mode = initEx : initialization
!!  mode = doEx   : difference
!!  initEx and doEx are parameters in struc.def
    implicit none
    INCLUDE 'struc.def'
!      RECORD /cnps/ f
    LOGICAL :: mode
    REAL :: SXc,SXn,SXp,SXs
    REAL :: f(4)
     
    IF (mode .EQV. initEx) THEN
        f(1) = SXc
        f(2) = SXn
        f(3) = SXp
        f(4) = SXs
    ELSE
        f(1) = SXc - f(1)
        f(2) = SXn - f(2)
        f(3) = SXp - f(3)
        f(4) = SXs - f(4)
    ENDIF

    RETURN
    end SUBROUTINE Ex






SUBROUTINE NDiffusion(I,jMN)
!!Diffusion of ERSEM Variables
    implicit none
    INCLUDE 'sesame.fcm'
    INCLUDE 'struc.def'
    integer :: I
!      RECORD /npso/ jMN
    REAL :: uBP
    REAL :: jMN(7)

    uBP = parea(I)/pvol(I)

    Srvar(K4n,I) = Srvar(K4n,I) - jMN(1)
    wSI(N4n,I)   = wSI(N4n,I)   + jMN(1)*uBP
    Srvar(K1p,I) = Srvar(K1p,I) - jMN(2)
    wSI(N1p,I)   = wSI(N1p,I)   + jMN(2)*uBP
    Srvar(K5s,I) = Srvar(K5s,I) - jMN(3)
    wSI(N5s,I)   = wSI(N5s,I)   + jMN(3)*uBP
    Srvar(G2o,I) = Srvar(G2o,I) - jMN(4)
    wSI(O2o,I)   = wSI(O2o,I)   + jMN(4)*uBP
    Srvar(G3c,I) = Srvar(G3c,I) - jMN(5)
    wSI(O3c,I)   = wSI(O3c,I)   + jMN(5)*uBP
    Srvar(K3n,I) = Srvar(K3n,I) - jMN(6)
    wSI(N3n,I)   = wSI(N3n,I)   + jMN(6)*uBP
    Srvar(G4n,I) = Srvar(G4n,I) - jMN(7)
    wSI(O4n,I)   = wSI(O4n,I)   + jMN(7)*uBP

    RETURN
    end SUBROUTINE NDiffusion






INTEGER FUNCTION new_offset(AD,shift,nnAD,time,year)
!! offset time ??
    implicit none
    INCLUDE 'sesame.fcm'
    real :: time,year
          
    integer :: nnAD,J,I
    real :: AD(nnAD),last_time,shift

    real :: check,factor,offs
    data factor / 10000. /
    data last_time / -1. /
    data j /0/

    if (AINT(time) /= last_time) then
        last_time=AINT(time)

        if (year > 0.0) then
            check=factor*(year+INT((time+shift)/cycle))
        else
            check=-factor*year
        endif

        do i=0,nnAD-1,2
            if (check == AD(i+1)) offs=AD(i+2)
        enddo

        if (check < AD(1)) offs=AD(2)
        if (check > AD(nnAD-1)) offs=AD(nnAD)
    endif
    new_offset=offs
    return

    end FUNCTION new_offset







SUBROUTINE Adjust_fixed_nutrients ( SXc, SXn, SXp, &
    qn, qp, SKn, SKp, SQc )
!!   This routine determines the amount of excess c,n or p in the
!!   source terms and excretes the appropriate amount(s) to Q6 and
!!   nutrients, so that the fixed nutrient ratio is re-established
!!   IN:  Source terms of fixed quota bio-state.(cnp)......SXx
!!        Fixed quota values (np)..........................qx
!!   INT: Excess nutrient in bio-state (np)................ExcessX
!!   OUT: Source terms for Predator (SX), Q6 and nutrients
    IMPLICIT NONE
    INCLUDE  'sesame.fcm'
    REAL ::     SXc, SXn, SXp, qn, qp, SKn, SKp, SQc, &
    ExcessN, ExcessP, ExcessC


!..determine excess amount of n and p...................................

    CALL Determine_excess ( SXc, SXn, SXp, qn, qp, &
    ExcessC, ExcessN, ExcessP )

!..if excess c excrete carbon...........................................

    IF ( ExcessC > Zero$ ) THEN

        SXc = SXc - ExcessC
        SQc = SQc + ExcessC

    !..re-determine excess amount of n and p ( one will be zero )...........

        CALL Determine_excess ( SXc, SXn, SXp, qn, qp, &
        ExcessC, ExcessN, ExcessP )

    END IF

!..if excess n or p remains excrete to nutrients........................

    IF ( ExcessN > Zero$ ) THEN
        SXn = SXn - ExcessN
        SKn = SKn + ExcessN
    END If


    IF ( ExcessP > Zero$ ) THEN
        SXp = SXp - EXcessP
        SKp = SKp + ExcessP
    END If


    RETURN
    end SUBROUTINE Adjust_fixed_nutrients






SUBROUTINE Determine_excess ( SXc, SXn, SXp, qn, qp, &
    ExcessC, ExcessN, ExcessP )
!!   Determines excess amount of n and p in source terms
!!   IN:  Source terms of fixed quota bio-state.(cnp)......SXx
!!        Fixed quota values (np)..........................qx
!!   INT: Amount of c in terms of x........................Ceqx
!!        Excess amount of c due to x......................Excx
!!   OUT: Excess amount of nutrient (np)...................ExcessX

    IMPLICIT NONE
    INCLUDE  'sesame.fcm'
    REAL     SXc, SXn, SXp, qn, qp, ExcessN, ExcessP, ExcessC, &
    Excn, Excp, Ceqn, Ceqp


!..determine excess n...................................................

    Ceqn = SXc * qn
    IF ( Ceqn .GT. SXn ) THEN
        Excn = SXc - SXn/qn
        ExcessP  = 0.0
    ELSE
        Excn = 0.0
        ExcessN  = SXn - SXc*qn
    END IF

!..determine excess p...................................................

    Ceqp = SXc * qp
    IF ( Ceqp .GT. SXp ) THEN
        Excp = SXc - SXp/qp
        ExcessP  = 0.0
    ELSE
        Excp = 0.0
        ExcessP  = SXp - SXc*qp
    END IF

!..determine excess c...................................................

    ExcessC = MAX( Excn, Excp )

    RETURN
    END


#else
    subroutine general
    return
    end
#endif
