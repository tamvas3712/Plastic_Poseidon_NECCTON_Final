#ifdef ERSEM
!***********************************************************************
!*  FILE:  benthos.for             The main benthic routine           **
!***********************************************************************
!*  Generic model derived from ERSEM v11                              **
!*  Built by Jerry Blackford, Plymouth Marine Laboratory              **
!*  Email jcb@pml.ac.uk                                               **
!*  October 1997                                                      **
!***********************************************************************

    SUBROUTINE SUBBEN
!! The main subroutine governing the benthic parts of the model       **
!! Calls the routines dealing with: 	benthic biology               **
!!					sedimentation                 **
!!					bioturbation and irrigation   **
!!					benthic nutrients             **
!***********************************************************************

!..definitions..........................................................
    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    INCLUDE 'ben_records.fcm'
    INCLUDE 'mappings.h'
    REAL ::     fluxn, fluxp
    integer :: I,J
!..initialization.......................................................

    IF ( Condition == Initial ) THEN
        DO I = 1,N_COMP
        !             I = ICOM(J)

            IF (iBEN$(I) == 3) THEN
                stvar(K1p,I) = stvar(K1p,I)+stvar(K11p,I)+stvar(K21p,I)
                stvar(K4n,I) = stvar(K4n,I)+stvar(K14n,I)+stvar(K24n,I)
                stvar(K3n,I) = stvar(K3n,I)+stvar(K13n,I)+stvar(K23n,I)
                stvar(k5s,I) = stvar(K5s,I)+stvar(K15s,I)+stvar(K25s,I)
                stvar(K11p,I) = 0.0
                stvar(K21p,I) = 0.0
                stvar(K14n,I) = 0.0
                stvar(K24n,I) = 0.0
                stvar(K13n,I) = 0.0
                stvar(K23n,I) = 0.0
                stvar(K15s,I) = 0.0
                stvar(K25s,I) = 0.0
                stvar(xD2m,I) = stvar(D2m,I)
            ENDIF

            stvar(Q17c,I) = 0.0
            stvar(Q17n,I) = 0.0
            stvar(Q17p,I) = 0.0

        END DO

    END IF


!..loop over each compartment...........................................

    DO I = 1,N_COMP
    !         I = ICOM(J)
        IF ( iben$(I) == 1 ) THEN

        !           CALL Sed_out(I)

        ELSE IF ( iben$(I) >= 2 ) THEN

        !....calculate nutrient quota for variable n.q. states..................

            CALL Calc_nutrient_quotas(I)

        !....calculate overview variables.......................................

            CALL Calc_overview( I )

        !....sedimentation and lysis input to Q6................................

            CALL Ben_In( I, f_Q7, f_Q6, f_Q1 )

        !..call either benthic returns module or main benthic modules...........

            IF ( iben$(I) == 4 ) THEN

            !           if(j3d(I).eq.1)then
                CALL Benthic_returns(I)
            !           endif

            ELSE IF (( iben$(I) == 2 ) .OR. ( iben$(I) == 3 )) THEN

            !....oxic layer biology.................................................

                CALL Init_nutrient_fluxes ( fBTKG, Srvar(K4n,I), &
                Srvar(K1p,I), Srvar(K5s,I), Srvar(G2o,I), &
                Srvar(G3c,I), Srvar(K3n,I), Srvar(G4n,I) )

                fluxn = Srvar(K14n,I)
                fluxp = Srvar(K11p,I)

            !             IF (iswA1$ .EQ. 1 ) THEN
            !               CALL Ben_irradiance(I)
            !               CALL Ben_nutrient_limitation(I)
            !               CALL Benthic_diatoms(I)
            !             END IF
                IF (iswY2$ == 1 ) CALL Deposit_Feeders(I)
                IF (iswY3$ == 1 ) CALL Suspension_Feeders(I)
                IF (iswY4$ == 1 ) CALL Meiobenthos(I)
                IF (iswH1$ == 1 ) CALL Aerobic_Bacteria(I)

                CALL Calc_nutrient_fluxes ( fBTKG, Srvar(K4n,I), &
                Srvar(K1p,I), Srvar(K5s,I), Srvar(G2o,I), &
                Srvar(G3c,I), Srvar(K3n,I), Srvar(G4n,I) )

                fluxn = Srvar(K14n,I) - fluxn
                fluxp = Srvar(K11p,I) - fluxp

            !....anoxic layer biology...............................................

                CALL Init_nutrient_fluxes ( fATKG, Srvar(K14n,I), &
                Srvar(K11p,I), Srvar(K5s,I), Srvar(K6e,I), &
                Srvar(G3c,I), Srvar(K3n,I), Srvar(G4n,I) )
                CALL Init_nutrient_fluxes ( fATKH, Srvar(K14n,I), &
                Srvar(K11p,I), Srvar(K5s,I), Srvar(K6e,I), &
                Srvar(G3c,I), Srvar(K3n,I), Srvar(G4n,I) )

                IF (iswH2$ == 1 ) CALL Anaerobic_Bacteria(I)
                 
                CALL Calc_nutrient_fluxes_2 ( fATKG, gQ6H2, gQ7H2, &
                Srvar(K14n,I), Srvar(K11p,I), Srvar(K5s,I), &
                Srvar(K6e,I), Srvar(G3c,I), Srvar(K3n,I), &
                Srvar(G4n,I) )
                CALL Calc_nutrient_fluxes_2 ( fATKH, gQ7H2, gQ6H2, &
                Srvar(K14n,I), Srvar(K11p,I),  Srvar(K5s,I), &
                Srvar(K6e,I), Srvar(G3c,I), Srvar(K3n,I), &
                Srvar(G4n,I) )

            !             fATKG.n = fATKG.n + fluxn
            !             fATKG.p = fATKG.p + fluxp

            
            !  fATKG(7),fATHK(7) use the structure
            ! STRUCTURE /npso/
            !          REAL n,p,s,o2,co2,no3,n2
            !     array index         1,2,3,4,5,6,7


                fATKG(1) = fATKG(1) + fluxn
                fATKG(2) = fATKG(2) + fluxp


            !....bioirrigation, turbation and layers................................

                CALL Bioturbation (I)

                CALL Burying (I)

                CALL Refractory_Distribution &
                ( I, fQ17Q7, fH1Q7, fH2Q7, f_Q7 )
                CALL Detritus_distribution ( I, fY1Q6, fY2Q6, fY3Q6, fY4Q6, &
                fY5Q6, fH1Q6, fH2Q6, f_Q6 )

            !....benthic nutrients..................................................

                IF ( iBEN$(I) == 2 ) THEN

                    Srvar(K6e,I) = 0.0
                !               CALL Nutrient_Dynamics(I, fBTKG, fATKG, fATKH,
                !     >                                           Irr_enh(I), Tur_enh(I))

                ELSE IF ( iBEN$(I) == 3 ) THEN

                !               fATKG.n = fATKG.n+fATKH.n
                !               fATKG.p = fATKG.p+fATKH.p
                !               fATKG.s = fATKG.s+fATKH.s
                !               fATKG.o2 = fATKG.o2+fATKH.o2
                !               fATKG.co2 = fATKG.co2+fATKH.co2
                !               fATKG.no3 = fATKG.no3+fATKH.no3
                !               fATKG.n2 = fATKG.n2+fATKH.n2
                !  fATKG(7),fATHK(7) use the structure
                ! STRUCTURE /npso/
                !          REAL n,p,s,o2,co2,no3,n2
                !     array index         1,2,3,4,5,6,7


                    fATKG(1) = fATKG(1)+fATKH(1)
                    fATKG(2) = fATKG(2)+fATKH(2)
                    fATKG(3) = fATKG(3)+fATKH(3)
                    fATKG(4) = fATKG(4)+fATKH(4)
                    fATKG(5) = fATKG(5)+fATKH(5)
                    fATKG(6) = fATKG(6)+fATKH(6)
                    fATKG(7) = fATKG(7)+fATKH(7)
                    CALL Nutrient_DynamicsOL(I, fBTKG, fATKG, jMN, &
                    Irr_enh(I), Tur_enh(I))
                    Srvar(G2o,I)  = Srvar(G2o,I) + Srvar(K6e,I)
                    Srvar(K6e,I)  = 0.0
                    Srvar(K4n,I)  = Srvar(K4n,I) + Srvar(K14n,I)
                    Srvar(K14n,I) = 0.0
                    Srvar(K1p,I)  = Srvar(K1p,I) + Srvar(K11p,I)
                    Srvar(K11p,I) = 0.0
                END IF

            END IF

        !..end of dynamic loop..................................................

        END IF
    END DO

!..end of main benthic program..........................................

    RETURN
    END SUBROUTINE SUBBEN

    



    SUBROUTINE Calc_nutrient_quotas(I)
!!   Calculates variable nutrient quotas

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    integer I
!..code.................................................................

! ST
! ifdef 0
!       IF ( stvar(Q6c,I) .GT. Zero$ ) THEN
!         qnQ6c(I) = stvar(Q6n,I)/stvar(Q6c,I)
!         qpQ6c(I) = stvar(Q6p,I)/stvar(Q6c,I)
!         qsQ6c(I) = stvar(Q6s,I)/stvar(Q6c,I)
!       ELSE
!         qnQ6c(I) = 0.0
!         qpQ6c(I) = 0.0
!         qsQ6c(I) = 0.0
!       END IF

!       IF ( stvar(Q1c,I) .GT. Zero$ ) THEN
!         qnQ1c(I) = stvar(Q1n,I)/stvar(Q1c,I)
!         qpQ1c(I) = stvar(Q1p,I)/stvar(Q1c,I)
!       ELSE
!        qnQ1c(I) = 0.0
!         qpQ1c(I) = 0.0
!       END IF
! endif

    IF ( stvar(P1c,I) .GT. Zero$ ) THEN
        qnP1c(I) = stvar(P1n,I)/stvar(P1c,I)
        qpP1c(I) = stvar(P1p,I)/stvar(P1c,I)
        qsP1c(I) = stvar(P1s,I)/stvar(P1c,I)
    ELSE
        qnP1c(I) = 0.0
        qpP1c(I) = 0.0
        qsP1c(I) = 0.0
    END IF

    IF ( stvar(R6c,I) .GT. Zero$ ) THEN
        qnR6c(I) = stvar(R6n,I)/stvar(R6c,I)
        qpR6c(I) = stvar(R6p,I)/stvar(R6c,I)
        qsR6c(I) = stvar(R6s,I)/stvar(R6c,I)
    ELSE
        qnR6c(I) = 0.0
        qpR6c(I) = 0.0
        qsR6c(I) = 0.0
    END IF

    IF ( stvar(P2c,I) .GT. Zero$ ) THEN
        qnP2c(I) = stvar(P2n,I)/stvar(P2c,I)
        qpP2c(I) = stvar(P2p,I)/stvar(P2c,I)
    ELSE
        qnP2c(I) = 0.0
        qpP2c(I) = 0.0
    END IF

    IF ( stvar(P3c,I) .GT. Zero$ ) THEN
        qnP3c(I) = stvar(P3n,I)/stvar(P3c,I)
        qpP3c(I) = stvar(P3p,I)/stvar(P3c,I)
    ELSE
        qnP3c(I) = 0.0
        qpP3c(I) = 0.0
    END IF

    IF ( stvar(P4c,I) .GT. Zero$ ) THEN
        qnP4c(I) = stvar(P4n,I)/stvar(P4c,I)
        qpP4c(I) = stvar(P4p,I)/stvar(P4c,I)
    ELSE
        qnP4c(I) = 0.0
        qpP4c(I) = 0.0
    END IF

           


    RETURN
    END


    



    SUBROUTINE Calc_overview( I )
!!   Calculates overview variables

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'
    integer I
!..code.................................................................

    YIc(I) = stvar(Y2c,I) + stvar(Y3c,I) + stvar(Y4c,I)
! ST
! ifdef 0
!       YMc(I) = stvar(Y2c,I) + stvar(Y3c,I)
!       An(I) = 0.0 - stvar(D2m,I)
! endif
    HIc(I) = stvar(H1c,I) + stvar(H2c,I)

    Aero(I) = 0.0 - stvar(D1m,I)

    RETURN
    END







    SUBROUTINE Benthic_returns(I)
!!   This subroutine models the returns into pelagic nutrients from
!!   benthic detritus. It replaces calls to the benthic biological and
!!   benthic nutrient routines.
!!   November 1993.      J.Mardaljevic and A.D.Bryant
!!   Adapted to V7.1, Aug 94, J. Blackford
!.......................................................................

!..definitions..........................................................

    IMPLICIT NONE
    INCLUDE 'sesame.fcm'
    INCLUDE 'benthos.fcm'

    REAL      b2p,p2b,flux
    real burQ$,denit
    integer I
    b2p = parea(I)/pvol(I)
    p2b = 1./b2p

    flux = reminQ6$ * stvar(Q6c,I)
    wSO(Q6c,I) = wSO(Q6c,I) + flux
! ST XXX
! is Srvar(o3c) right here ??????????????????????
    wSI(O3c,I) = Srvar(O3c,I) + flux/12.*b2p
       
    flux = reminQ1$ * stvar(Q1c,I)
    wSO(Q1c,I) = wSO(Q1c,I) + flux
    wSI(O3c,I) = wSI(O3c,I) + flux/12.*b2p

    flux = reminQ6$ * stvar(Q6p,I)
    wSO(Q6p,I) = wSO(Q6p,I) + flux
    wSI(N1p,I) = wSI(N1p,I) + flux*b2p

    flux = reminQ1$ * stvar(Q1p,I)
    wSO(Q1p,I) = wSO(Q1p,I) + flux
    wSI(N1p,I) = wSI(N1p,I) + flux*b2p

    flux = 0.3*reminQ6$ * stvar(Q6n,I)
    wSO(Q6n,I) = wSO(Q6n,I) + flux
    wSI(N3n,I) = wSI(N3n,I) + flux*pQIN3$*b2p
    wSI(N4n,I) = wSI(N4n,I) + flux*(1-pQIN3$)*b2p

    flux = 0.3*reminQ1$ * stvar(Q1n,I)
    wSO(Q1n,I) = wSO(Q1n,I) + flux
    wSI(N3n,I) = wSI(N3n,I) + flux*pQIN3$*b2p
    wSI(N4n,I) = wSI(N4n,I) + flux*(1-pQIN3$)*b2p

    flux = 2.*reminQ6$ * stvar(Q6s,I)
    wSO(Q6s,I) = wSO(Q6s,I) + flux
    wSI(N5s,I) = wSI(N5s,I) + flux*b2p
         
!--burial of Q6
!       burQ$=0.017*(stvar(Q6p,I)/(stvar(Q6p,I)+1.))
    burQ$=0.003*(stvar(Q6p,I)/(stvar(Q6p,I)+1.))
!       burQ$=0.0017*(stvar(Q6p,I)/(stvar(Q6p,I)+1.))

    flux = burQ$ * stvar(Q6c,I)
    wSO(Q6c,I) = wSO(Q6c,I) + flux

    flux = burQ$ * stvar(Q6n,I)
    wSO(Q6n,I) = wSO(Q6n,I) + flux

    flux = burQ$ * stvar(Q6p,I)
    wSO(Q6p,I) = wSO(Q6p,I) + flux

    flux = burQ$ * stvar(Q6s,I)
    wSO(Q6s,I) = wSO(Q6s,I) + flux

!--denitrification
    denit=0.025*(stvar(Q6n,I)/(stvar(Q6n,I)+20.))
    flux = denit * stvar(Q6n,I)
    wSO(Q6n,I) = wSO(Q6n,I) + flux

    RETURN
    END
#else
subroutine benthos
    return
end
#endif
