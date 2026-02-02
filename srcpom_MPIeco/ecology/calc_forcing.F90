#ifdef ERSEM
!*  FILE: d3morf.for                the forcing functions in the 3D  **
!                                    model

!*  UPDATE: 10/07/96                                                  **
!   Forcing functions - modifeid to include v_10 light formulations
!   and to run without sesame by icarus allen @ cineca
!   The associated data file is d3morf.dat
!***********************************************************************

    SUBROUTINE calculate_forcing_functions(time)
!!   Calculation of physical forcing functions
    
    implicit none
    include 'sesame.fcm'
    include 'd3morf.fcm'

    real :: time
    common/init/ ifint,ibint
    Integer :: ifint,ibint
! ST move this

!      real sol_rad(im,jm)
    real :: eirsum


!  Calculation of the silt concentration (forcing function)
    call calculate_ESS

!  Calculation of vertical extinction coefficient
!  (input is ESS: silt)
    call calculate_eps

!  Calculation of the irradiation (forcing function)
!  (input is xEPS: vertical extinction)
    call calculate_EIR(time)
          
#ifdef DEBUG
    eirsum = 0.0
    do i = 1, N_UPPER$
        eirsum = eirsum + eir(i)
    enddo
    write(*,*) 'EIR:', eirsum/N_UPPER$
#endif

    return
    end SUBROUTINE calculate_forcing_functions


!***********************************************************************
!*  FILE: light.for               the physical submodel            **
!*  UPDATE: 11/08/94                 bastardized version of franks
!* none generic light formulations     Icarus Allen PML.                        **
!***********************************************************************
     
!***********************************************************************
!            Calculation of vertical extinction                        *
!***********************************************************************

    SUBROUTINE calculate_eps
!!    Calculation of vertical extinction coefficient of light   
    implicit none
    INCLUDE 'sesame.fcm'
    INCLUDE 'd3morf.fcm'
          
    DO I=1,N_COMP
        xEPS(I) = EPS0$(I) + EPSP1$  * stvar(P1c,I) &
        + EPSP2$  * stvar(P2c,I) &
        + EPSP3$  * stvar(P3c,I) &
        + EPSP4$  * stvar(P4c,I) &
        + EPSR6$  * stvar(R6c,I) &
        + EPSESS$ * ESS(I)
    ENDDO

    RETURN
    end SUBROUTINE calculate_eps
            
!***********************************************************************
!            Calculation of irradiation
! Coding: Frank Hamberg, Johannes Paetsch  Data: Johannes Paetsch
!***********************************************************************

    SUBROUTINE calculate_EIR(time)
!!  Calculation of irradiation
    implicit none
    INCLUDE 'sesame.fcm'
    INCLUDE 'd3morf.fcm'
    integer :: J
    INTEGER :: ICONTR,time_of_last_call,iocontr
    INTEGER :: interpol
    INTEGER :: isimpson_t,eps
    REAL :: rad(n_upper$),noon,pi,two_pi
    REAL :: t0,a1,a2,b1,b2,fl,rad_integ1,rad_integ2,g1,g2,rad_f
    REAL :: irr_off,shift
    REAL :: corrcycle,t1
    REAL :: time
    REAL :: afternoon_light,noon_light

    COMMON /light/ afternoon_light(N_COMPg),noon_light(N_COMPg)

    DATA shift / .5 /
    DATA interpol / 1 /
    DATA ICONTR / -1 /
    DATA irr_off / -10.0 /  ! shortest day at 21/12/ (-10)
    DATA time_of_last_call / -1 /
    DATA iocontr /-1/
    DATA noon / 12. /
    DATA isimpson_t /4/       !the day is subdivided into 4 parts
    DATA eps /1.0e-4/
! Some preparations at first call


!     if (ICONTR.eq.-1) then
    pi = 4.0 * ATAN(1.0)
    two_pi = 2.0 * pi
       
    corrcycle = cycle + mindelt


!           no_of_years=1
!           nnad=2

!          time_fac=two_pi/(no_of_years*cycle)

    interpol=0
    shift=0.0
                              
    ICONTR = 1
!     endif

! calculate daylength (h) following Dobson and Smith

!      do i=1,n_upper$
!        call ds(88,xlatit$(i),time,0,sunq(i),dum)
!      enddo
! octas are read into eir

!    correction due to seasonal change in cloud cover



    do i=1,N_UPPER$

    !    correction due to seasonal change in cloud cover
    !      xcloud$(i) = timsin(cld(1),clf(1),13)

    ! Recalculation from J/cm2 to W/m2
        call radiance(time,cycle,xlatit$(i),xcloud$(I), &
        sunq(i),rad(I))
    ! ST XXX
    !        rad(I) = eir(i)
    enddo


    do i=1,n_upper$
        t0=noon-sunq(i)/2.
        t1=(noon+t0)/2.
        fl=rad(i)*sunq(i)
        a1=fl/(2.*(rad_integ1(pi,noon,t0)-rad_integ1(pi,t0,t0)))
        b1=-a1*sin(rad_f(pi,t0))
        b2=-sin(rad_f(pi,t0))
        a2=fl/(2.*(rad_integ2(pi,noon,b2)-rad_integ2(pi,t0,b2)))

    ! ST move this outside of the loop ??
        g1=.5
        g2=g1
        afternoon_light(i)=g1*(a1*sin(rad_f(pi,t1))+b1)+ &
        g2*(a2*((b2+sin(rad_f(pi,t1)))**2.))
        noon_light(i)=g1*(a1*sin(rad_f(pi,noon))+b1)+ &
        g2*(a2*((b2+sin(rad_f(pi,noon)))**2.))
    enddo




    do i=1, n_upper$
        eir(i)=rad(i)
        sunq(i)=sunq(i)/24.
    enddo


! bottom boxes......
    do i=N_UPPER$+1,N_COMP
        j=i-N_UPPER$
    ! light at upper side of box
        sunq(i)=sunq(j)
        EIR(i)=EIR(j)*exp(-xEPS(j)*pdepth(j))
        afternoon_light(i)=afternoon_light(j)*exp(-xEPS(j)*pdepth(j))
        noon_light(i)=noon_light(j)*exp(-xEPS(j)*pdepth(j))
    enddo
!      write(*,*)'TESTEIR',N_UPPER$,EIR(1),rad(1),sunq(1)
    RETURN
    end SUBROUTINE calculate_EIR


!**************************************************************************

    

    subroutine radiance(time,cycle,latitude,corr,daylength,i)
!! Calculate radiance ??
    implicit none
!        implicit automatic (a-z)

    real	time,cycle,daylength,i,latirad,corr
    real :: 	latitude,rfactor,pi
    real	declination,rconstant


    parameter (pi= 3.14159265,rfactor=pi/180.,rconstant=1368)

    latirad  = latitude*rfactor

    declination= -0.406*cos(2.*pi*int(time)/cycle)
    daylength= acos(-tan(declination)*tan(latirad))
    i= (sin(declination)*sin(latirad)*daylength/2. &
    + cos(declination)*cos(latirad)*sin(daylength/2.)) &
    *rconstant/pi*(1.-corr)
    daylength=daylength/pi*24.
    return
    end subroutine radiance



!--------------------------
    REAL FUNCTION rad_f(pi,t)
    rad_f=pi*t/12.-pi/2.
    return
    end FUNCTION rad_f
!---------------------------
    REAL FUNCTION rad_integ1(pi,t,t0)
    rad_integ1=-12./pi*cos(rad_f(pi,t))-t*sin(rad_f(pi,t0))
    return
    end FUNCTION rad_integ1
!---------------------------
    REAL FUNCTION rad_integ2(pi,t,b)
    rad_integ2=.5*t-3./pi*sin(t*pi/6.-pi)+t*b*b- &
    24.*b/pi*cos(rad_f(pi,t))
    return
    end FUNCTION rad_integ2
!----------------------------




    subroutine ds(iyr,xlatit,dstime,icloud,dayl,rad)
!! ??
! input:  icloud octa     (0,9)
!         xlatit  latitude (-pi,pi)
!         iyr     year     (eg 88)
!         dstime  time     (eg 170.01)
!         dayl    dummy

! output: rad    subsurface irradiance (w/m**2)
!         dayl   daylength
    implicit none
    INCLUDE 'sesame.fcm'
    REAL :: a(0:9),b(0:9),decli_fac,corrcycle
    REAL :: one_day,rad,dayl,dstime,pi,dq,aa,eps,t0,t,sk,sk2
    REAL :: dayy,corr,timeh,d,solark,xday,dekli,stdwin,xlatit
    REAL :: sunrise,sunset,day_hour,stwin,sinsow,albkof,ak1,ak2
    INTEGER :: icloud,iyr,iym,jday,icontr

    DATA a / .4,.517,.474,.421,.38,.35,.304,.23,.106,.134 /
    DATA b / .386,.317,.381,.413,.468,.457,.438,.384,.285,.295 /
    DATA dq / 149.6 /
    DATA aa / 149.499 /
    DATA eps / .01675 /
    DATA t0 / 3.0 /
    DATA t / 365. /
    DATA sk / 1368. /
    DATA one_day / 24.0 /
    DATA icontr/-1/
! ST XXXX static variables here......
! where do we get cycle,mindelt ?? corrcycle depends on them...
!      SAVE icontr,sk2,pi,decli_fac

    if (icontr == -1) then
        icontr=1
        sk2=sk*dq*dq
        pi=4.0 * ATAN(1.0)
        decli_fac=asin(sin(23.5*pi/180.))
        corrcycle=cycle+mindelt
    endif

          
    iym=iyr-1
    if (mod(iym,4) == 0 .AND. mod(iym,100) /= 0) then
        dayy = 366.
        corr = -81.
    else
        dayy = 365.
        corr = -80.
    endif
    timeh = MOD(dstime,corrcycle)*one_day
    jday = int(timeh/one_day)+1

    d = aa*(1.0-eps*cos(2.0*pi/t*(float(jday)-t0)))
    solark = sk2/d/d
    xday = dayy + corr + jday
    if (xday > dayy) xday = xday - dayy

    dekli = decli_fac*sin(xday*2.*pi/dayy)

    stdwin = 180./pi * acos( - tan(xlatit) * tan(dekli))

        
    sunrise = 12. - (stdwin / 15.)
    sunset  = 12. + (stdwin / 15.)
    dayl = sunset - sunrise

    day_hour = (timeh/one_day-jday+1) * one_day
    stwin = ((2.*day_hour/one_day)-1.)*pi

    if (day_hour <= sunrise .OR. day_hour >= sunset) then
        sinsow = 0.
    else
        sinsow=sin(xlatit)*sin(dekli) &
        +cos(xlatit)*cos(dekli)*cos(stwin)
    endif

    albkof = 0.04 / (0.04 + sinsow)

    ak1 = solark*sinsow*(1.-albkof)
    ak2 = a(icloud) + sinsow*b(icloud)
        
    rad = ak1*ak2

    return
    end subroutine ds

!*******************************************************
    subroutine calculate_ess
!! calculate ess ??
    implicit none
    include 'sesame.fcm'
    include 'd3morf.fcm'
    do i=1,n_comp
        ess(i) = ess$(i)
    enddo

    return
    end subroutine calculate_ess
#else
    subroutine calc_forcing
    return
    end subroutine calc_forcing
#endif
