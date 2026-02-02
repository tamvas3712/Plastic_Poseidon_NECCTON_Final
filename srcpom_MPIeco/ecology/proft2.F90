#ifdef ERSEM
SUBROUTINE PROFT2(F,WFSURF,DT2)
!!         THE FOLLOWING SECTION SOLVES THE EQUATION                 
!!          DTI2*(KH*F')'-F=-FB                                     
 
    INCLUDE 'pom.h'
    real :: F(im_local,jm_local,KB),WFSURF(im_local,jm_local)
    real :: DH(IM,JM)
    real :: a(im,jm,kb),c(im,jm,kb)
    real :: ee(im,jm,kb),gg(im,jm,kb)


    UMOLPR=2.E-5
   DO 10 J=1,JM
        DO 10 I=1,IM
            DH(I,J)=H(I,J)+ETF(I,J)
    10 END DO
    DO 20 K=2,KBM1
        DO 20 J=1,JM
            DO 20 I=1,IM
                A(I,J,K-1)=-DT2*(KH(I,J,K)+UMOLPR)/(DZ(K-1)*DZZ(K-1)*DH(I,J) &
                *DH(I,J))
                C(I,J,K)=-DT2*(KH(I,J,K)+UMOLPR)/(DZ(K)*DZZ(K-1)*DH(I,J) &
                *DH(I,J))
    20 END DO
!-----------------------------------------------------------------------
    DO 500 J=1,JM
        DO 500 I=1,IM
            EE(I,J,1)=A(I,J,1)/(A(I,J,1)-1.0)
            GG(I,J,1)=-DT2*WFSURF(I,J)/(-DZ(1)*DH(I,J))-F(I,J,1)
            GG(I,J,1)=GG(I,J,1)/(A(I,J,1)-1.0)
    500 END DO

!----------------------------------------------------------------------
    DO 101 K=2,KBM2
        DO 101 J=1,JM
            DO 101 I=1,IM
                GG(I,J,K)=1./(A(I,J,K)+C(I,J,K)*(1.-EE(I,J,K-1))-1.)
                EE(I,J,K)=A(I,J,K)*GG(I,J,K)
                GG(I,J,K)=(C(I,J,K)*GG(I,J,K-1)-F(I,J,K))*GG(I,J,K)
    101 END DO
!-----  BOTTOM ADIABATIC B.C. ------------------------------------------
    DO 102 J=1,JM
        DO 102 I=1,IM
            F(I,J,KBM1)=((C(I,J,KBM1)*GG(I,J,KBM2)-F(I,J,KBM1)) &
            /(C(I,J,KBM1)*(1.-EE(I,J,KBM2))-1.))
    102 END DO
!----------------------------------------------------------------------
    DO 105 K=2,KBM1
        KI=KB-K
        DO 105 J=1,JM
            DO 105 I=1,IM
                F(I,J,KI)=(EE(I,J,KI)*F(I,J,KI+1)+GG(I,J,KI))
    105 END DO
    DO 106 K = 1, KB
        DO 106 J = 1, JM
            DO 106 I = 1, IM
                F(I,J,K)=F(I,J,K)*FSM(I,J)
    106 END DO
    RETURN
    END SUBROUTINE PROFT2
#else
    subroutine proft2
    return
    end subroutine proft2
#endif
