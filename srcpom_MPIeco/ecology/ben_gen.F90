#ifdef ERSEM
!***********************************************************************
!*  FILE:  ben_gen.for           General benthic routines             **
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************

    SUBROUTINE Respiration_fixed ( I, nfluxc, SYc )
!!   Routine sets the source terms for the biology and gases due
!!   to respiration.
!!   Division by 12.0 performs unit change from mgC to mmol.
!!   IN: net flux into state..............................nfluxc
!!       state variable source term.......................SYc
!!       active compartment...............................I
!!   OUT: source terms for bio state and gasses updated
!.......................................................................
!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    REAL ::     nfluxc, SYc
    integer :: I

!..set source terms.....................................................

    SYc = SYc - nfluxc
    Srvar(G2o,I) = Srvar(G2o,I) - nfluxc/12.0
    Srvar(G3c,I) = Srvar(G3c,I) + nfluxc/12.0


    RETURN
    end SUBROUTINE Respiration_fixed





    SUBROUTINE Mortality ( I, fluxQ6c, fluxQ1c, &
    SYc, SYn, SYp, qn, qp )
!!   Routine sets the source terms due to the process of mortality acting
!!   on a fixed nutrient ratio bio-state. Dead material is converted to
!!   detritus and/or dissolved organics each component of which (cnp) is
!!   treated.
!!   IN: flux from bio-state to detritus.............fluxQ6c
!!       flux from bio-state to dissolved............fluxQ1c
!!       source term of bio state (cnp)..............SYx
!!       fixed nutrient ratios of bio-state..........qn, qp
!!       active compartment..........................I
!!   OUT: source terms for bio state and dead organics updated
!.......................................................................

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    REAL ::     fluxQ6c, fluxQ1c, SYc, SYn, SYp, qn, qp
    Integer :: I

!..set source terms.....................................................

    Srvar(Q6c,I) = Srvar(Q6c,I) + fluxQ6c
    Srvar(Q6n,I) = Srvar(Q6n,I) + fluxQ6c * qn
    Srvar(Q6p,I) = Srvar(Q6p,I) + fluxQ6c * qp

    Srvar(Q1c,I) = Srvar(Q1c,I) + fluxQ1c
    Srvar(Q1n,I) = Srvar(Q1n,I) + fluxQ1c * qn
    Srvar(Q1p,I) = Srvar(Q1p,I) + fluxQ1c * qp

    SYc = SYc - ( fluxQ6c + fluxQ1c )
    SYn = SYn - ( fluxQ6c + fluxQ1c ) * qn
    SYp = SYp - ( fluxQ6c + fluxQ1c ) * qp


    RETURN
    end SUBROUTINE Mortality


!***********************************************************************
!*  Other subroutines                                                 **
!***********************************************************************



    SUBROUTINE Food_Partition ( rate, lfood, hfood, &
    food1, flux1, &
    food2, flux2, &
    food3, flux3, &
    food4, flux4, &
    food5, flux5, &
    food6, flux6, &
    food7, flux7, &
    food8, flux8, &
    food9, flux9  )
!!   This Subroutine distributes the uptake among a number of food
!!   components.
!!   IN: Prey rate of uptake..............................rate
!!       Lower food threshold.............................lfood
!!       Half saturation MM constant uptake...............hfood
!!       Concentration/density of available food source...foodi
!!   OUT: Flux from food i to predator....................fluxi
!.......................................................................

!..definitions..........................................................

    IMPLICIT NONE

    REAL ::     rate, lfood, hfood, foodsum, eMM, mm, &
    food1,food2,food3,food4,food5,food6,food7,food8,food9, &
    flux1,flux2,flux3,flux4,flux5,flux6,flux7,flux8,flux9, &
    f1, f2, f3, f4, f5, f6, f7, f8, f9


!..food from each source and total food calculated......................

    f1 = food1 * eMM ( food1, lfood )
    f2 = food2 * eMM ( food2, lfood )
    f3 = food3 * eMM ( food3, lfood )
    f4 = food4 * eMM ( food4, lfood )
    f5 = food5 * eMM ( food5, lfood )
    f6 = food6 * eMM ( food6, lfood )
    f7 = food7 * eMM ( food7, lfood )
    f8 = food8 * eMM ( food8, lfood )
    f9 = food9 * eMM ( food9, lfood )

    foodsum = f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9

    mm = foodsum + hfood

    IF (foodsum > 0.) THEN
        flux1 = rate * f1 / mm
        flux2 = rate * f2 / mm
        flux3 = rate * f3 / mm
        flux4 = rate * f4 / mm
        flux5 = rate * f5 / mm
        flux6 = rate * f6 / mm
        flux7 = rate * f7 / mm
        flux8 = rate * f8 / mm
        flux9 = rate * f9 / mm
    ELSE
        flux1 = 0.0
        flux2 = 0.0
        flux3 = 0.0
        flux4 = 0.0
        flux5 = 0.0
        flux6 = 0.0
        flux7 = 0.0
        flux8 = 0.0
        flux9 = 0.0
    ENDIF

    RETURN
    end SUBROUTINE Food_Partition



    SUBROUTINE AvQ7( I, d_top, d_bot, AQ7c, qnAQ7c, qpAQ7c )
!!  Calculates the detritus available in the layer between the depths
!!  d_top and d_bot.
!!  IN:  Active compartment..................................I
!!       Top limit of detritus utilisation...................d_top
!!       Bottom limit of detritus utilisation................d_bot
!!       Maximum depth of detritus...........................d_tot$
!!       Penetration depth of detrital carbon................D3m
!!       Penetration depth of detrital nitrogen..............D4m
!!       Penetration depth of detrital phosphate.............D5m
!!  OUT: Available detrital carbon...........................AQ7c
!!       Ratio of available detrital nitrogen to AQ6c........qnAq7c
!!       Ratio of available detrital phosphate to AQ6c.......qpAq7c

!.......................................................................

    IMPLICIT NONE
    INCLUDE  'sesame.fcm'
    REAL     d_top, d_bot, partQ, &
    AQ7c, AQ7n, AQ7p, &
    qnAQ7c, qpAQ7c
    integer I
!.......................................................................


    AQ7c = stvar(Q7c,I) * partQ( stvar(D3m,I), d_top, d_bot, d_tot$ )
    AQ7n = stvar(Q7n,I) * partQ( stvar(D4m,I), d_top, d_bot, d_tot$ )
    AQ7p = stvar(Q7p,I) * partQ( stvar(D5m,I), d_top, d_bot, d_tot$ )

    IF ( AQ7c .GT. 0.0 ) THEN
        qnAQ7c = AQ7n/AQ7c
        qpAQ7c = AQ7p/AQ7c
    ELSE
        qnAQ7c = 0.0
        qpAQ7c = 0.0
    ENDIF

    RETURN
    END


    SUBROUTINE AvQ6( I, d_top, d_bot, AQ6c, qnAQ6c, qpAQ6c )
!!  Calculates the detritus available in the layer between the depths
!!  d_top and d_bot.
!!  IN:  Active compartment..................................I
!!       Top limit of detritus utilisation...................d_top
!!       Bottom limit of detritus utilisation................d_bot
!!       Maximum depth of detritus...........................d_tot$
!!       Penetration depth of detrital carbon................D6m
!!       Penetration depth of detrital nitrogen..............D6m
!!       Penetration depth of detrital phosphate.............D6m
!!  OUT: Available detrital carbon...........................AQ6c
!!       Ratio of available detrital nitrogen to AQ6c........qnAq6c
!!       Ratio of available detrital phosphate to AQ6c.......qpAq6c

!.......................................................................

    IMPLICIT NONE
    INCLUDE  'sesame.fcm'
    REAL     d_top, d_bot, partQ, &
    AQ6c, AQ6n, AQ6p, &
    qnAQ6c, qpAQ6c
    integer I
!.......................................................................


    AQ6c = stvar(Q6c,I) * partQ( stvar(D6m,I), d_top, d_bot, d_tot$ )
    AQ6n = stvar(Q6n,I) * partQ( stvar(D7m,I), d_top, d_bot, d_tot$ )
    AQ6p = stvar(Q6p,I) * partQ( stvar(D8m,I), d_top, d_bot, d_tot$ )

    IF ( AQ6c .GT. 0.0 ) THEN
        qnAQ6c = AQ6n/AQ6c
        qpAQ6c = AQ6p/AQ6c
    ELSE
        qnAQ6c = 0.0
        qpAQ6c = 0.0
    ENDIF

    RETURN
    END

        REAL FUNCTION partQ( d_pen, d_top, d_bot, d_max )

!.......................................................................
!  Calculates the fraction of detritus between d_top and t_bot

!  IN:  Penetration depth of detrital component...........d_pen
!       Top of detrital layer.............................d_top
!       Bottom of detrital layer..........................d_bot
!       Maximum depth of detrital layer...................d_max

!  OUT: Fraction of detritus between d_top and t_bot......partQ

!  NOTE: Does not treat silicate

!  NOTE: Factor 13.8
!        This mystic factor takes care that exp(-..) won't become too
!        small so that the simulation crashes.  -13.8 is the smallest
!        number so that exp(-13.8) is evaluated correctly. It depends
!        on the accuracy of the implemented FORTRAN. (Cora)

!        We had with our FORTRAN some problems,
!        it was unable to calculate exp(-x) with x>13.8.
!        This should be 0 (<10^(-30) or something). But on runtime
!        we got an algebraic underflow. So we checked x before
!        going to the exponential function. If you leave out
!        this comparison, check first, how your FORTRAN treats
!        exp(-15),exp(-50). (Wolfgang)

!.......................................................................

    IMPLICIT NONE
    REAL     d_pen, d_top, d_bot, d_max, &
    norm, d_top1, d_bot1, d_max1

!.......................................................................

    d_max1 = MIN( d_pen*13.8, d_max )
    d_bot1 = MIN( d_bot, d_max1 )
    d_top1 = MIN( d_top, d_bot1 )

    IF ( d_max1 .GT. 0.0 ) THEN
        norm = 1.0 -EXP( -d_max1/d_pen )
        partQ = ( EXP( -d_top1/d_pen ) -EXP( -d_bot1/d_pen )) / norm
    ELSE
        IF ( d_top .EQ. 0.0 ) THEN
            partQ = 1.0
        ELSE
            partQ = 0.0
        ENDIF
    ENDIF


    RETURN
    END

    



    SUBROUTINE Init_cnps_flux ( flux, SXc, SXn, SXp, SXs )
!!   This routine is used to record the starting values of the SX
!!   source terms. Used in conjuction with Calc_cnps_flux the net flux
!!   into SX between the two calls is saved in the RECORD flux.
!!   Call this routine before any source terms are calculated.
!!   OUT: Record initialised with the starting values of SX....flux
!.......................................................................

!..definitions..........................................................

    INCLUDE 'struc.def'
!       RECORD /cnps/ flux
    real flux(4)

!..code.................................................................

    flux(1) = SXc
    flux(2) = SXn
    flux(3) = SXp
    flux(4) = SXs

!       flux.c = SXc
!       flux.n = SXn
!       flux.p = SXp
!       flux.s = SXs

    RETURN
    END



    SUBROUTINE Calc_cnps_flux ( flux, SXc, SXn, SXp, SXs )
!!   This routine is used to determine the net flux into SX. Used in
!!   conjunction with the routine init_cnps_flux the net flux
!!   into SX between the two calls is saved in the RECORD flux.
!!   Call this routine after the relevant source terms are calculated.
!!   OUT: Record holding the net flux into SX...................flux

!..definitions..........................................................

    INCLUDE 'struc.def'
!        RECORD /cnps/ flux
    real flux(4)

!..code.................................................................

    flux(1) = SXc - flux(1)
    flux(2) = SXn - flux(2)
    flux(3) = SXp - flux(3)
    flux(4) = SXs - flux(4)

!       flux.c = SXc - flux.c
!       flux.n = SXn - flux.n
!       flux.p = SXp - flux.p
!       flux.s = SXs - flux.s


    RETURN
    END

    
    SUBROUTINE Init_nutrient_fluxes ( flux, SXn, SXp, SXs, &
    SXo2, SXco2, SXno3, SXn2)
!!   This routine is used to record the starting values of the nutrient
!!   source terms. Used in conjuction with Calc_nutrient_fluxes the net
!!   flux into the various nutrients between the two calls is saved in the
!!   RECORD flux. Call this routine before any source terms are
!!   calculated.
!!   OUT: Record initialised with the starting values of SQ6..flux
!.......................................................................
                
    IMPLICIT NONE
    INCLUDE 'struc.def'
!      RECORD /npso/ flux
    REAL SXn,SXp,SXs,SXo2,SXco2,SXno3,SXn2

    REAL flux(7)

    flux(1) = SXn
    flux(2) = SXp
    flux(3) = SXs
    flux(4)  = SXo2
    flux(5) = SXco2
    flux(6) = SXno3
    flux(7)  = SXn2

!      flux.n = SXn
!      flux.p = SXp
!      flux.s = SXs
!      flux.o2  = SXo2
!      flux.co2 = SXco2
!      flux.no3 = SXno3
!     flux.n2  = SXn2

    RETURN
    END


    SUBROUTINE Calc_nutrient_fluxes ( flux, SXn, SXp, SXs, &
    SXo2, SXco2, SXno3, SXn2)
!!   This routine is used to determine the net flux into nutrients. Used
!!   in conjunction with the routine init_nutrient_fluxes the net flux
!!   into the various nutrients between the two calls is saved in the
!!   RECORD flux.
!!   Call this routine after the relevant source terms are calculated.
!!   OUT: Record holding the net flux into Q6.................flux
!.......................................................................
                
    IMPLICIT NONE
    INCLUDE 'struc.def'
!      RECORD /npso/ flux
    REAL SXn,SXp,SXs,SXo2,SXco2,SXno3,SXn2
    REAL flux(7)

    flux(1) = SXn - flux(1)
    flux(2) = SXp - flux(2)
    flux(3) = SXs - flux(3)
    flux(4)  = SXo2  - flux(4)
    flux(5) = SXco2 - flux(5)
    flux(6) = SXno3 - flux(6)
    flux(7)  = SXn2  - flux(7)

!      flux.n = SXn - flux.n
!      flux.p = SXp - flux.p
!      flux.s = SXs - flux.s
!     flux.o2  = SXo2  - flux.o2
!     flux.co2 = SXco2 - flux.co2
!      flux.no3 = SXno3 - flux.no3
!      flux.n2  = SXn2  - flux.n2

    RETURN
    END




    SUBROUTINE Calc_nutrient_fluxes_2 ( flux, f1,f2, SXn, SXp, SXs, &
    SXo2, SXco2, SXno3, SXn2)
!!   This routine is used to determine the net flux into nutrients. Used
!!   in conjunction with the routine init_nutrient_fluxes the net flux
!!   into the various nutrients between the two calls is saved in the
!!   RECORD flux.
!!   Call this routine after the relevant source terms are calculated.
!!   OUT: Record holding the net flux into Q6.................flux

!.......................................................................
                
    IMPLICIT NONE
    INCLUDE 'struc.def'
!      RECORD /npso/ flux
!      RECORD /cnps/f1,f2
    REAL SXn,SXp,SXs,SXo2,SXco2,SXno3,SXn2
    REAL flux(7),f1(4),f2(4)
          
    REAL c,n,p,s,sum

    c=0.0
    n=0.0
    p=0.0
    s=0.0

    sum=f1(1)+f2(1)
    if (sum.ne.0.0) c=f1(1)/sum

    sum=f1(2)+f2(2)
    if (sum.ne.0.0) n=f1(2)/sum

    sum=f1(3)+f2(3)
    if (sum.ne.0.0) p=f1(3)/sum

    sum=f1(4)+f2(4)
    if (sum.ne.0.0) s=f1(4)/sum


    flux(1)   = (SXn - flux(1) )   * n
    flux(2)   = (SXp - flux(2))    * p
    flux(3)   = (SXs - flux(3))    * s
    flux(4)  = (SXo2  - flux(4)) * c
    flux(5) = (SXco2 - flux(5))* c
    flux(6) = (SXno3 - flux(6))* n
    flux(7)  = (SXn2  - flux(7)) * n
!      sum=f1.c+f2.c
!      if (sum.ne.0.0) c=f1.c/sum

!      sum=f1.n+f2.n
!      if (sum.ne.0.0) n=f1.n/sum

!      sum=f1.p+f2.p
!      if (sum.ne.0.0) p=f1.p/sum

!      sum=f1.s+f2.s
!      if (sum.ne.0.0) s=f1.s/sum


!      flux.n   = (SXn - flux.n )   * n
!      flux.p   = (SXp - flux.p)    * p
!      flux.s   = (SXs - flux.s)    * s
!      flux.o2  = (SXo2  - flux.o2) * c
!      flux.co2 = (SXco2 - flux.co2)* c
!      flux.no3 = (SXno3 - flux.no3)* n
!      flux.n2  = (SXn2  - flux.n2) * n

    RETURN
    END

#else
    subroutine ben_gen
    return
    end
#endif


