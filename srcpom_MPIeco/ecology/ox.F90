#ifdef ERSEM
!***********************************************************************
!*  FILE:  ox.for                                                     **
!								       *
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************
!*  calculate oxygen saturations corrected for temperature and
!*  salinity
!*    Units:
!*     oxygen in mMol/m3 (O2o)
!*     salinity in promille S (x1x)
!*     temp in C (ETW) converted to absolute temp
!***********************************************************************


    subroutine ox_dynamics
!!  calculate oxygen saturations corrected for temperature and salinity
!!  Units:
!!     oxygen in mMol/m3 (O2o)
!!     salinity in promille S (x1x)
!!     temp in C (ETW) converted to absolute temp
!    implicit none
    include 'sesame.fcm'
    include 'ox.fcm'

    REAL :: ABT
    REAL :: A1,A2,A3,A4,B1,B2,B3
    REAL :: R,P,T,VIDEAL

    DATA A1/-173.4292/,A2/249.6339/,A3/143.3483/,A4/-21.8492/
    DATA B1/-0.033096/,B2/0.014259/,B3/-0.0017/
    DATA R/8.3145/,P/101325/,T/273.15/

!  calc volume of an ideal gas at standard temp (25C) and
!  pressure (1 atm)
           
    VIDEAL = (R * 298.15 / P) *1000.

! ST XXX XXX XXX check this....
!      DO J = 1, L_COMP
!        I = ICOM(J)
    DO I = 1, N_COMP

    !  calc absolute temperature

        ABT = ETW(I) + T

        IF (ISWO2$ == 1) THEN

        !  old ERSEM saturation Formulation

            OSAT(I) = 31.25 * (475.-2.65*X1X(I)) / (33.5+ETW(I))

        ELSE IF (iswO2$ == 2 ) THEN

        !  calc theoretical oxygen saturation for temp + salinity
        !  From WEISS 1970 DEEP SEA RES 17, 721-735.
        !  units of ln(ml(STP)/l)
                   
            OSAT(I) = A1 + A2 * (100./ABT) + A3 * alog(ABT/100.) &
            + A4 * (ABT/100.) &
            + X1X(I) * ( B1 + B2 * (ABT/100.) + B3 * ((ABT/100.)**2))

        !  convert units to ml(STP)/l then to mMol/m3
                  
            OSAT(I) = exp( OSAT(I) )
            OSAT(I) = OSAT(I) * 1000. / VIDEAL

        ENDIF

    !  Surface Oxygen Flux

        IF (I <= n_upper$) THEN

            wSI(O2o,I) = wSI(O2o,I) + REACON$ * &
            EXP(ct0$*ETW(I))*(OSAT(I)-stvar(O2o,I)) / pdepth(I)

        ENDIF

    !  Calculate Percentage Oxygen Saturation


    ! ST
    ! ifdef 0
    !        ESAT(I) = 100. * ( stvar(O2O,I) / OSAT(I) )
    
    !c  Calculate Apparent Oxygen Utilisation mMol/m3
    !c   +ve  = utilisation -ve = production
    
    !        AOU(I) = OSAT(I) - stvar(O2O,I)
    ! endif

    ENDDO

    RETURN
    end subroutine ox_dynamics

#else
    subroutine ox
    return
    end subroutine ox
#endif
