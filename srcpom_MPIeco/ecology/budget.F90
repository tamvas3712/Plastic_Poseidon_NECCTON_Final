#ifdef ERSEM
    subroutine budget(time,delt)
!! Calculate nitrate, phosphate, silicate, carbon budgets 
    include 'sesame.fcm'

!..definitions..........................................................

    REAL*8 :: Tpelc, Tbenc, Totc
    REAL*8 :: Tpeln, Tbenn, Totn
    REAL*8 :: Tpelp, Tbenp, Totp
    REAL*8 :: Tpels, Tbens, Tots
    REAL*8 :: Total, vol, area, YYc, HHc, ZMc, KKp, KKn
    real*8 :: tracer
    integer :: icount
    save icount
    data icount/-1/

! XXX KST
! changed icount to static
            
    if (icount == -1) then
        open(unit=12,file='N.budget',status='unknown')
        open(unit=13,file='P.budget',status='unknown')
        open(unit=14,file='S.budget',status='unknown')
        icount= 123
    endif

!       IF (MOD(Time,1.0).ne.0.0)THEN
    IF (MOD(Time,1.0) > delt)THEN
        return
    endif

    Tpelc = 0.0
    Tbenc = 0.0
    Tpeln = 0.0
    Tbenn = 0.0
    Tpelp = 0.0
    Tbenp = 0.0
    Tpels = 0.0
    Tbens = 0.0
    Tracer = 0.0

    DO I = 1,N_COMP
                
             
         

    !..modified factors..

        vol  = pvol(I) / 1.0e10
        area = parea(I) / 1.0e10
                 

    !..preliminary totals

        YYc = stvar(Y2c,I) + stvar(Y3c,I) + stvar(Y4c,I)
        HHc = stvar(H1c,I) + stvar(H2c,I)
        ZMc = stvar(Z4c,I)

        IF ( iben$(i) == 2 ) THEN
            KKp = stvar(K1p,I) + stvar(K11p,I) + stvar(k21p,i)
            KKn = stvar(K3n,I) + stvar(K4n,I) + stvar(K14n,I) + &
            stvar(K13n,i) + stvar(k23n,i) + stvar(k24n,i)
        ELSE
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

            KKp = stvar(K1p,I)
            KKn = stvar(K3n,I) + stvar(K4n,I)
                    
        END IF

    !..carbon..

        Total = HHc + YYc + &
        stvar(Q1c,I) + stvar(Q6c,I) + stvar(G3c,I)*12.0
        Tbenc = Tbenc + Total * area

        Total = stvar(O3c,I)*12.0 + stvar(R6c,I) + stvar(R1c,I) + &
        stvar(P1c,I) + stvar(P2c,I) + ZMc + &
        stvar(P3c,I) + stvar(P4c,I) + &
        stvar(Z5c,I) + stvar(Z6c,I) + stvar(B1c,I)
        Tpelc = Tpelc + Total * vol

    !..nitrate..

        Total = HHc*qnHIc$ + YYc*qnYIc$ + stvar(Q1n,I) + &
        stvar(Q6n,I) + KKn + stvar(q7n,i) + stvar(q17n,i)
        Tbenn = Tbenn + Total * area

        Total = stvar(N3n,I) + stvar(N4n,I) + stvar(R6n,I) + &
        stvar(P2n,I) + stvar(P3n,i) + stvar(p4n,i) + &
        stvar(p1n,i) + stvar(Z5n,I) + stvar(Z6n,I) + &
        ZMc*qnZIc$ + stvar(B1n,I)
        Tpeln = Tpeln + Total * vol

    !..phosphate..

        Total = HHc*qpHIc$ + YYc*qpYIc$ + stvar(Q1p,I) + &
        stvar(Q6p,I) + KKp + stvar(q7p,i) + stvar(q17p,i)
        Tbenp = Tbenp + Total * area

        Total = stvar(N1p,I) + stvar(R6p,I) + stvar(P2p,I) + &
        stvar(P1p,i) + stvar(P3p,i) + stvar(P4p,i) + &
        stvar(Z5p,I) + stvar(Z6p,i) + ZMc*qpZIc$ + &
        stvar(B1p,I)
        Tpelp = Tpelp + Total * vol
                
    !..silicate..

        Total = stvar(Q6s,I) + stvar(K5s,I)
        Tbens = Tbens + Total * area

        Total = stvar(R6s,I) + stvar(P1s,I) + stvar(N5s,I)
        Tpels = Tpels + Total * vol


    !..o4n..
        total = stvar(o4n,i)
        tracer = tracer + total*vol

    END DO

    Totc = Tbenc + Tpelc
    Totn = Tbenn + Tpeln
    Totp = Tbenp + Tpelp
    Tots = Tbens + Tpels
           
           
              
       
    write(*, 901) time, totn, totp, tots
    WRITE(12,901) time, tbenn, tpeln, totn
    WRITE(13,901) time, tbenp, tpelp, totp
    WRITE(14,901) time, tbens, tpels, tots
               
    901 FORMAT ( F7.2, 4x, 3F15.5 )


    RETURN
           
    end subroutine budget
#else
    subroutine budget
    return
    end subroutine budget
#endif
