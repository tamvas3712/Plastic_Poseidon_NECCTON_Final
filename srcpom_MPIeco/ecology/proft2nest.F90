#ifdef ERSEM
    SUBROUTINE PROFT2(F,WFSURF,DT2)
!!         THE FOLLOWING SECTION SOLVES THE EQUATION   
!!          DTI2*(KH*F')'-F=-FB                         
    INCLUDE 'pom.h'
    include 'mappings.h'

    DIMENSION F(IM,JM,KB),WFSURF(IM,JM),DH(IM,JM)
    REAL :: A1(KB),C1(KB),EE1(KB),GG1(KB)

    UMOLPR=2.E-5

    do 5 n=1,n_upper$
        i=i3d(n)
        j=j3d(n)

        DH(I,J)=H(I,J)+ETF(I,J)

        DO 10 K=2,KBM1
            A1(K-1)=-DT2*(KH(I,J,K)+UMOLPR)/(DZ(K-1)*DZZ(K-1)*DH(I,J) &
            *DH(I,J))
            C1(K)=-DT2*(KH(I,J,K)+UMOLPR)/(DZ(K)*DZZ(K-1)*DH(I,J) &
            *DH(I,J))
        10 END DO
    !-----------------------------------------------------------------------
        EE1(1)=A1(1)/(A1(1)-1.0)
        GG1(1)=-DT2*WFSURF(I,J)/(-DZ(1)*DH(I,J))-F(I,J,1)
        GG1(1)=GG1(1)/(A1(1)-1.0)
    
    !----------------------------------------------------------------------
        DO 20 K=2,KBM2
            GG1(K)=1./(A1(K)+C1(K)*(1.-EE1(K-1))-1.)
            EE1(K)=A1(K)*GG1(K)
            GG1(K)=(C1(K)*GG1(K-1)-F(I,J,K))*GG1(K)
        20 END DO
    !-----  BOTTOM ADIABATIC B.C. ------------------------------------------
        102 F(I,J,KBM1)=((C1(KBM1)*GG1(KBM2)-F(I,J,KBM1)) &
        /(C1(KBM1)*(1.-EE1(KBM2))-1.))
    !----------------------------------------------------------------------
        DO 30 K=2,KBM1
            KI=KB-K
            F(I,J,KI)=(EE1(KI)*F(I,J,KI+1)+GG1(KI))
        30 END DO

    5 END DO

    RETURN
    END SUBROUTINE PROFT2
#else
    subroutine proft2nest
    return
    end subroutine proft2nest
#endif
