#ifdef ERSEM

    subroutine rebuild3d
 !! ??
    include 'pom.h'
    include 'mappings.h'
     
    do is=1,p_state
        do n=1,n_comp
            i=i3d(n)
            j=j3d(n)
            k=k3d(n)
            varp(i,j,k,is)=stvar(is,n)
        enddo
    enddo

    do is=1,b_state
        do n=n_comp-n_upper$+1, n_comp
            i=i3d(n)
            j=j3d(n)
            varb(i,j,is)=stvar(is+p_state,n)
        enddo
    enddo

    do n=1,n_comp
        i=i3d(n)
        j=j3d(n)
        k=k3d(n)
        chl3d(i,j,k)=chl(n)
        netpp3d(i,j,k)=netpp(n)
        prodb13d(i,j,k)=prodb1(n)
        xeps3d(i,j,k)=xeps(n)
        eir3d(i,j,k)=eir(n)
        phx3d(i,j,k)=real(phx(n))
        pco2w3d(i,j,k)=real(pco2w(n))
        fPTO3c3d(i,j,k)=fPTO3c(n)
        fO3PTc3d(i,j,k)=fO3PTc(n)
    enddo

    do n=1,n_upper$
        i=i3d(n)
        j=j3d(n)
        fairmg2d(i,j)=fairmg(n)
    enddo

    return
    end subroutine rebuild3d

    subroutine erestwrite(iday,imo,iyr,ihour)
!! Write ??
    character filename*16
    include 'sesame.fcm'

    write(filename,'(4x,3i2.2,1x,i2.2)') iday,imo,iyr,ihour
    filename(1:4) = 'ECOR'
    filename(11:11) = '.'
    filename(14:16) = 'UTC'
    open(unit=99, file=filename(1:16), &
    form='unformatted')

    do is=1,38
        write(99) (stvar(is,n),n=1,n_comp)
    enddo
!--39=talk writen in EDIC
    do is=40,89
        write(99) (stvar(is,n),n= n_comp-n_upper$+1, n_comp)
    enddo
    close(99)

    write(filename,'(4x,3i2.2,1x,i2.2)') iday,imo,iyr,ihour
    filename(1:4) = 'EDIC'
    filename(11:11) = '.'
    filename(14:16) = 'UTC'
    open(unit=99, file=filename(1:16), &
    form='unformatted')

    write(*,*)'TEST-TOTA',TOTA(20460),TOTA(21161)
    WRITE(99)totA ,phx, fPTO3c,fO3PTc,Carb,pco2w,cco2,fairmg
    WRITE(99)(stvar(o3c,i),i=1,n_comp)
    WRITE(99)(stvar(talk,i),i=1,n_comp)
    close(99)


    return
    end subroutine erestwrite

    subroutine eoutwrite(iday,imo,iyr,ihour)
!! Write ??
    character filename*16
    include 'sesame.fcm'

    write(filename,'(4x,3i2.2,1x,i2.2)') iday,imo,iyr,ihour
    filename(1:4) = 'EOUT'
    filename(11:11) = '.'
    filename(14:16) = 'UTC'
    open(unit=99, file=filename(1:16), &
    form='unformatted')

    WRITE(99) chl,netpp,prodB1,xeps,eir
    close(99)

    return
    end subroutine eoutwrite



    SUBROUTINE BOUND_ECO(fbio,ffbio,N)
!! ??           
    include 'pom.h'
    include 'fine.h'
    integer :: n

    real :: fbio(im_local,jm_local,kb),ffbio(im_local,jm_local,kb)



! NORTH AND SOUTH



    DO 230 K=1,KBM1
        DO 230 I=1,IM

        !      IF(NORTHBOUND)THEN
            if(n_north == -1) then
                VFAC=2.*V(I,JM,K)*DTI/(DY(I,JM)+DY(I,JMM1))
                IF(VFAC >= 0.) THEN
                    FFBIO(I,JM,K)=FBIO(I,JM,K)- &
                    VFAC*(FBIO(I,JM,K)-FBIO(I,JMM1,K))
                ELSE
                    FFBIO(I,JM,K)=FBN(I,K,N)
                ENDIF
            ENDIF
        
        
        !       IF(SOUTHBOUND)THEN
            if(n_south == -1) then
                VFAC=2.*V(I,2,K)*DTI/(DY(I,1)+DY(I,2))
                IF(VFAC <= 0.) THEN
                    FFBIO(I,1,K)=FBIO(I,1,K)- &
                    VFAC*(FBIO(I,2,K)-FBIO(I,1,K))
                ELSE
                    FFBIO(I,1,K)=FBS(I,K,N)
                ENDIF
            ENDIF

    230 END DO

! WEST AND EAST

    DO 2300 K = 1, KBM1
        DO 2300 J = 1, JM

        !      IF(EASTBOUND)THEN
            if(n_east == -1) then
                UFAC=2.*U(IM,J,K)*DTI/(DX(IM,J)+DX(IMM1,J))
                IF(UFAC >= 0.) THEN
                    FFBIO(IM,J,K)=FBIO(IM,J,K)- &
                    UFAC*(FBIO(IM,J,K)-FBIO(IMM1,J,K))
                ELSE
                    FFBIO(IM,J,K)=FBE(J,K,N)
                ENDIF
            ENDIF
        
        !       IF(WESTBOUND)THEN
            if(n_west == -1) then
                UFAC=2.*U(2,J,K)*DTI/(DX(1,J)+DX(2,J))
                IF(UFAC <= 0.) THEN
                    FFBIO(1,J,K)=FBIO(1,J,K)- &
                    UFAC*(FBIO(2,J,K)-FBIO(1,J,K))
                ELSE
                    FFBIO(1,J,K)=FBW(J,K,N)
                ENDIF
            !         if(k.eq.1.and.fsm(1,j).eq.1.)write(*,*)'WEST',my_task,j,n,
            !     &          FFBIO(1,J,K)
            ENDIF

    2300 END DO

    DO 240 K=1,KBM1
        DO 240 J=1,JM
            DO 240 I=1,IM
                FFBIO(I,J,K)=FFBIO(I,J,K)*FSM(I,J)
    240 END DO

    RETURN
    END SUBROUTINE BOUND_ECO



#else
    subroutine test
    return
    end subroutine test
#endif
