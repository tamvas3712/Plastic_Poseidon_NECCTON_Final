#ifdef ERSEM

SUBROUTINE Pelbac(I)
!!  PELAGIC microbial loop  B1

    implicit none
    include 'sesame.fcm'
    include 'bacteria.fcm'

          
    REAL :: etB1,eO2B1,ruR1B1,rutB1,rumB1,rugB1,sunB1,ruR6B1

    REAL :: runb1
    REAL :: fR1B1c, fR6B1c, fB1R1c
    REAL :: fR1B1n, fR1B1p, fB1R1p, fB1R1n, fR1N4n, fR1N1p
    REAL :: Clim,Nlim,Plim,qp,qn,fr6r1c,hulp,qptot,huln
! ST This are already defined in sesame.fcm

!     >     fN4N3n(N_COMP),
    REAL :: oneday$,fb1r6c,fb1b1c,pR6cR6n$
    PARAMETER (oneday$ = 1.)
    integer :: I,J
    DATA j /0/,  pR6cR6n$/6.625/

!  Temperature effect on pelagic bacteria:
    etB1 = q10B1$**(( ETW(I)-10.0 )*0.1 )
!     etB1 = q10B1$**(( ETW(I)-20.0 )*0.1 )
!  Prevailing Oxygen limitation for bacteria:
    eO2B1 = eO2mO2/( eO2mO2 + chdB1o$ )


!      Plim = MIN(1.0,MAX(0., (qpB1c(I)/qpB1c$)**2. ) )
!      Nlim = MIN(1.0,MAX(0., (qnB1c(I)/qnB1c$)**2. ) )
    Plim = MIN(1.0,MAX(0., (qpB1c(I)-0.5*qpB1c$)/ &
    (qpB1c$-0.5*qpB1c$) ) )
    Nlim = MIN(1.0,MAX(0., (qnB1c(I)-0.5*qnB1c$)/ &
    (qnB1c$-0.5*qnB1c$) ) )
     
                      
!      Nlim = (stvar(n4n,I)+stvar(r1n,I))/& 
!           (stvar(n4n,I)+stvar(r1n,I)+0.5)
!      Plim = (stvar(n1p,I)+stvar(r1p,I))/& 
!           (stvar(n1p,I)+stvar(r1p,I)+0.1)
!       Nlim =amin1(stvar(n4n,I)/(stvar(n4n,I)+0.5),& 
!                 stvar(r1n,I)/(stvar(r1n,I)+0.5))
!       Plim =amin1(stvar(n1p,I)/(stvar(n1p,I)+0.1),& 
!                 stvar(r1p,I)/(stvar(r1p,I)+0.1))

!  Substrate available

!  A fraction of the bacteria die, are transformed to LOC, becoming
!  available as food for bacteria.
    fB1R1c = sdB1$*etB1*stvar(B1c,I)

!  All Labile Organic Carbon produced is available in the same timestep
!      ruR1B1 = fB1R1c + Srvar(R1c,I)
!        ruR1B1 = Srvar(R1c,I)
!       ruR1B1 = fB1R1c + stvar(R1c,I)*0.5
    ruR1B1 = stvar(R1c,I)

!  Pelagic detritus :
!      ruR6B1 = (stvar(R6n,I)/(stvar(R6c,I)/12)) *
!     $         pR6cR6n$*puR6_B1$*stvar(R6c,I)
!      ruR6B1 = stvar(R6n,I)*12*pR6cR6n$*puR6_B1$
    ruR6B1 = stvar(R6c,I)*0.00
!  Total amount of substrate available
    rutB1 = ruR6B1 + ruR1B1

!      rutB1 = sumB1$*etB1*eO2B1*stvar(B1c,I) *
!     &        (ruR6B1 + ruR1B1)/(ruR6B1 + ruR1B1 + 5.)
!       Clim=  rutB1/(rutB1+stvar(B1c,I)*2.+4060.)
    Clim=  rutB1/(rutB1+stvar(B1c,I)*2.+4560.)
!       Clim=  rutB1/(rutB1+stvar(B1c,I)*2.+30.)
!      Clim= 1.
!       rutB1 = ruR1B1
!  Potential uptake :
    rumB1 =sumB1$*etB1*eO2B1*stvar(B1c,I)*amin1(amin1(Nlim,Plim),Clim)
!       rumB1 =sumB1$*etB1*eO2B1*stvar(B1c,I)*Clim
!       rumB1 = sumB1$*etB1*eO2B1*stvar(B1c,I)
!       rumB1 = sumB1$*etB1*eO2B1*stvar(B1c,I)*
!     &                           amin1(amin1(Nlim,Plim),Clim)
!  If the substrate available for uptake exceeds the maximum uptake,
!  a warning is given
          
    IF( rutB1 > rumB1) THEN
              
    !      Srvar(R6c,i) = Srvar(R6c,i) + (rutB1 - rumB1)

    !      WRITE(*,*)' Bacterial substrate supply is too large'
    ENDIF

!  Actual uptake
    rugB1 = MIN(rumB1,rutB1)
!      rugB1 = rumB1
!     rugB1 = rumB1
!  Carbon fluxes into bacteria :
    fR6B1c = rugB1*ruR6B1/rutB1
    fR1B1c = rugB1*ruR1B1/rutB1

!  Fluxes from bacteria
!      qp = srvar(r1p,I) / amax1 (srvar(r1c,I), zero$)
!      qn = srvar(r1n,I) / amax1 (srvar(r1c,I), zero$)

!  Respiration :
    qptot=(fR1B1p+fR6B1c*qpR6c(i))/rugB1
    fB1O3c(I) = ( 1.0 - puB1$*eO2mO2  - puB1o$*( 1.0 - eO2mO2 ) ) &
!       fB1O3c(I) = (0.7 - 0.4*Plim)
    * rugB1  + srsB1$ * stvar(B1c,I) * etB1

! self grazing
    fb1b1c = sumb1$ * 0.0* etB1 * stvar(B1c,I)**2
          
! mulitply self grazing uptake by an assimilation efficiency to
! determine the proportion released as POM

    fb1r6c = fb1b1c * 0.5
          
!  Source equation
    Srvar(B1c,I) = Srvar(B1c,I) + rugB1 - fB1O3c(I) - &
    fB1R1c - fb1r6c


! ts
    fr6r1c=0.05*stvar(R6c,I)
          
!  Uptake of detritus
    Srvar(R6c,I) = Srvar(R6c,I) - fR6B1c + fb1r6c - fr6r1c


!      qp = srvar(r1p,I) / amax1 (srvar(r1c,I), zero$)
!      qn = srvar(r1n,I) / amax1 (srvar(r1c,I), zero$)

!******************************************************
!..PET CHANGE 19/8/2003
!  Source equation for DOC
    Srvar(R1c,I) = Srvar(R1c,I) - fR1B1c + fb1r1c &
    + fr6r1c
!     >          -  Srvar(R1c,I)*0.07 + ruR6B1

!******************************************************



!..Nutrient dynamics in bacteria........................................

!  P dynamics
!      fR1B1p = Srvar(R1p,I)
    qp = stvar(r1p,I) / amax1 (stvar(r1c,I), zero$)
    hulp =rugB1*qp - qpB1c$ *(rugB1 - fB1O3c(I) -fB1R1c)
    if(hulp > 0.)then
        fB1N1p(I) = hulp
    else
        fB1N1p(I) = 0.
    endif
!        fB1N1p(I) = stvar(B1c,I) * stvar(N1p,I) * 0.1
!         fB1N1p(I) = -stvar(N1p,I)/(stvar(N1p,I)+chB1p$)*stvar(B1c,I)
!        fB1N1p(I) = -stvar(B1c,I) * stvar(N1p,I) * 0.005
!       fB1N1p(I) = stvar(B1p,I) * qpB1c(i) * 0.05

    if ((qpB1c(I) - qpB1c$) > 0.) then
        fB1N1p(I) = fB1N1p(I)+ &
        (qpB1c(i) - qpB1c$ ) * stvar(B1c,I) /oneday$
    !       fB1N1p(I) =hulp
    else
        fB1N1p(I) = (qpB1c(I) - qpB1c$ ) * stvar(B1c,I) * &
        stvar(N1p,I)/(stvar(N1p,I)+0.1) /oneday$
    !      if(I.eq.5077)write(*,*)'BAC-P1',fB1N1p(I)
        fB1N1p(I)= - stvar(B1c,I) * stvar(N1p,I) * 0.002
    !      if(I.eq.5077)write(*,*)'BAC-P2',fB1N1p(I)
    endif
!        fB1N1p(I) = 10.*(qpB1c(i) - qpB1c$ ) * stvar(B1c,I) *
!         fB1N1p(I) = hulp
!     >                *  stvar(N1p,I)/(stvar(N1p,I)+chB1p$) /oneday$
!     $    2.
!      endif

!..take up P according to C:P ratio of R1

    qp = stvar(r1p,I) / amax1 (stvar(r1c,I), zero$)

!..uptake of DOP

    fR1B1p = fR1B1c*qp

!..flux of DOP from B1

    fB1R1p = fB1R1c*qpB1c(I)
    fR1N1p = 0.02 * stvar(R1p,I)
                            

!  Source equation
    Srvar(B1p,I) = Srvar(B1p,I) + fR6B1c*qpR6c(i) + fR1B1p - &
    fB1N1p(I) - fb1r6c*qpB1c(i) - fB1R1p
!      Srvar(N1p,I) = Srvar(N1p,I) + fB1N1p(I) + fR1N1p
!      Srvar(R1p,I) = Srvar(R1p,I) + fB1R1p   - fR1B1p
    Srvar(N1p,I) = Srvar(N1p,I) + fB1N1p(I) + fR1N1p + fB1R1p
    Srvar(R1p,I) = Srvar(R1p,I)    - fR1B1p &
    +fr6r1c*qpR6c(i) - fR1N1p


!  Phosphorus uptake from detritus
    Srvar(R6p,I) = Srvar(R6p,I) - fR6B1c*qpR6c(i) + fb1r6c*qpB1c(i) &
    -fr6r1c*qpR6c(i)


!      if(I.eq.1)write(*,*)'TEST',qp,qpB1c(i),fB1N1p(I),rutB1,rumB1
!       if(I.eq.1)write(*,1187)'TEST',(fR1B1p+fR6B1c*qpR6c(i))/rugB1,
!     &     qpB1c(i),(fR6B1c*qpR6c(i) + fR1B1p-fB1R1p)/
!     &    (rugB1 - fB1O3c(I) - fB1R1c )/rugB1,
!     &      Plim,rugB1,Clim,stvar(b1c,I),stvar(r1c,I)
    1187 format(a4,1X,8(f9.5,2X))
!     &      ( 1.0 - puB1$*eO2mO2  - puB1o$*( 1.0 - eO2mO2 ) )
!       if(I.eq.1)write(*,*)'TEST',qp,qpB1c(i),fB1R1c,fr1b1c
!  N dynamics
!      fR1B1n = Srvar(R1n,I)
    qn = stvar(r1n,I) / amax1 (stvar(r1c,I), zero$)
    huln =rugB1*qn - qnB1c$ *(rugB1 - fB1O3c(I) -fB1R1c)
    if(huln > 0.)then
        fB1NIn(I) = huln
    else
        fB1NIn(I) =0.
    endif

!       fB1NIn(I) = -stvar(B1c,I) * stvar(N4n,I) * 0.005
!       fB1NIn(I) = stvar(B1c,I) * qnB1c(i) * 0.05

    if ((qnB1c(i) - qnB1c$) > 0.) then
        fB1NIn(I) = fB1NIn(I)+ &
        (qnB1c(i) - qnB1c$ ) * stvar(B1c,I)/oneday$
    else
        fB1NIn(I) = (qnB1c(I) - qnB1c$ ) * stvar(B1c,I) * &
        stvar(N4n,I)/(stvar(N4n,I)+0.5) /oneday$
    !        if(I.eq.5077)write(*,*)'BAC-N1',fB1NIn(I)
        fB1NIn(I) = - stvar(B1c,I) * stvar(N4n,I) * 0.02
    !        if(I.eq.5077)write(*,*)'BAC-N2',fB1NIn(I)
    !        fB1NIn(I) = (qnB1c(i)- qnB1c$ ) * stvar(B1c,I) *
    !     >                  stvar(N4n,I)/(stvar(N4n,I)+chB1n$)/oneday$
    endif

!      if ((qnB1c(i) - qnB1c$).gt.0.) then
!        fB1NIn(I) = (qnB1c(i) - qnB1c$ ) * stvar(B1c,I)/oneday$
!      else
!        fB1NIn(I) = (qnB1c(i)- qnB1c$ ) * stvar(B1c,I) *
!     >                  stvar(N4n,I)/(stvar(N4n,I)+chB1n$)/oneday$
!      endif
     

!  Production and productivity
    runB1 = rugB1 - fB1O3c(I)
    prodB1(I) = rugB1 - fB1O3c(I) -fB1R1c
          
    sunB1 = runB1/stvar(B1c,I)

!..take up P according to C:N ratio of R1

    qn = stvar(r1n,I) / amax1 (stvar(r1c,I), zero$)
!       qn = srvar(r1n,I) / amax1 (srvar(r1c,I), zero$)
!..uptake of DON

    fR1B1n = fR1B1c * qn

!..flux of DON from B1

    fB1R1n = fB1R1c*qnB1c(I)
    fR1N4n = 0.02 * stvar(R1n,I)

!  Source equation
!      Srvar(N4n,I) = Srvar(N4n,I) + fB1NIn(I) + fR1N4n
    Srvar(N4n,I) = Srvar(N4n,I) + fB1NIn(I) + fR1N4n +fB1R1n
    Srvar(B1n,I) = Srvar(B1n,I) + fR6B1c*qnR6c(i) + fR1B1n - &
    fB1NIn(I) - fb1r6c*qnB1c(i) - fB1R1n

    Srvar(R6n,I) = Srvar(R6n,I) - fR6B1c*qnR6c(i) + fb1r6c*qnB1c(i) &
    -fr6r1c*qnR6c(i)
!      Srvar(R1n,I) = Srvar(R1n,I) + fB1R1n   - fR1B1n
    Srvar(R1n,I) = Srvar(R1n,I)    - fR1B1n &
    +fr6r1c*qnR6c(i) - fR1N4n
          
!  Nitrification..
!      fN4N3n(I) = sN4N3$*stvar(N4n,I)*etB1*ESS(i)/cess$
    fN4N3n(I) = sN4N3$*stvar(N4n,I)*etB1
    Srvar(N3n,I) = Srvar(N3n,I) + fN4N3n(I)
    Srvar(N4n,I) = Srvar(N4n,I) - fN4N3n(I)
!      if(I.eq.5077)then
!       write(*,*)'TESTBAC fB1NIn huln qnB1c fB1N1p hulp qpB1c fR1B1'
!       write(*,*)fB1NIn(I),huln,qnB1c(I)
!       write(*,*)fB1N1p(I),hulp,qpB1c(I)
!       write(*,*)huln/hulp,fB1NIn(I)/fB1N1p(I)
!       write(*,*)rugB1*qp, qpB1c$ *(rugB1 - fB1O3c(I) -fB1R1c),qp,
!     & rugB1,fB1O3c(I)
!      endif
    RETURN
    end SUBROUTINE Pelbac

#else
    subroutine microbial
    return
    end subroutine microbial
#endif


