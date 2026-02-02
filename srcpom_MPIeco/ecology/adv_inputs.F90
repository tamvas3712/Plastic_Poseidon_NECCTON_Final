
    subroutine adv_inputs(ff, f,nid)
!!  Input of rivers and Dardanelles for ecology
    include 'pom.h'
    include 'rivers.h'

    real :: ff(im_local,jm_local,kb),f(im_local,jm_local,kb)

    real :: dardval

    CALL RIVERVALS(dardval,rivval,qval,nid,time,year)


!--factor of TA,DIC for comp.efficiency
!--(this should be the same with advcor in sesame-integers.dat)
!      if(nid.eq.3.or.nid.eq.39)then
!        dardval=dardval/1000.
!       do nr=1,nriver
!        rivval(nr)=rivval(nr)/1000.
!       enddo
!      endif
    if(advcor(nid) /= 1.)then
        dardval=dardval/advcor(nid)
        do nr=1,nriver
            rivval(nr)=rivval(nr)/advcor(nid)
        enddo
    endif


!--DARDANELLES INPUT (Velocity BC already set in DARD)
!--calculate average for variables not specified at DARD
    do j=1,jm
        do i=1,im
            iriv=int(riv(i,j))
            if(iriv == 99.)then
            !        write(*,*)'TEST-DARD',my_task,i,j

                div=1./float(ndard)

                dxave=60. !Km
                dyave=60. !Km
                iiave=nint(dxave*1000./dx(1,1))
                jjave=nint(dyave*1000./dy(1,1))
            !        if(iint.eq.1)write(*,*)'DARDAV',iiave,jjave

                if(dardval == 0.)then
                    icount=0
                    do jj=j-iiave/2,j+iiave/2
                        do ii=i-jjave,i
                            if(fsm(ii,jj) == 1.)then
                                dardval=dardval+ff(ii,jj,1)
                                icount=icount+1
                            endif
                        enddo
                    enddo
                    dardval=dardval/float(icount)
                endif
                      
                DEP1=25.

                do k=1,kbm1

                    DEP=-zz(k)*dt(i,j)
                    IF(DEP <= DEP1) THEN
                        if(dardval == 0.)then
                            ff(i,j,k)=ff(i-2,j,k)
                        else
                            ff(i,j,k)=dardval
                        endif
                    ELSE
                        ff(i,j,k)=ff(i-1,j,k)
                    ENDIF
                enddo

                if(iint == 1 .AND. nid == 5)then
                    write(*,*)'TEST-DARDVAL',dardval,nid,ff(i,j,1)
                endif

            endif
        enddo
    enddo
          
!--RIVER INPUT
!--calculate freshwater input
!-- roff,rivqmo,ano_q_rivT specified in rivers.h
    do j=1,jm
        do i=1,im
            iriv=int(riv(i,j))
            if(iriv /= 0 .AND. iriv < 99)then
                nr=iriv
            !        write(*,*)'TEST-RIV',my_task,i,j,nr,npoi(nr)
                div=1./float(npoi(nr))
                factor=1.
                if((nid >= 16 .AND. nid <= 38) .OR. nid == 3)then
                !--set river phyto,zoo,bac<1 / large increase when =1 for some rivers
                    factor=0.5
                else
                    factor=1.
                endif

                if(rivval(nr) == 0.)then
                    rivvalt=f(i,j,1)*factor
                else
                    rivvalt=rivval(nr)
                endif

                if(iint == 1)then
                    if(rivval(nr) /= 0.)then
                    !       write(*,*)'TEST-RIVLOAD',nr,qval(nr),rivval(nr),f(i,j,1),nid
                    else
                    !       write(*,*)'TEST-RIVVALS',nr,rivvalt,f(i,j,1),
                    !     &                               nid
                    endif
                endif

                ff(i,j,1)=ff(i,j,1) &
                + dti*rivvalt*(div*qval(nr))/(ART(I,J)*DZ(1))/ &
                (H(I,J)+ETF(I,J))
            endif
        enddo
    enddo


#ifdef Nile


    do j=1,jm
        do i=1,im
            iriv=int(riv(i,j))
            if(iriv == 199)then
                nr=iriv
            !        write(*,*)'TEST-NILE',my_task,i,j,nr

                div=1./float(nnile)

                if(nid == 5 .OR. nid == 6 .OR. nid == 7 .OR. nid == 8)then

                    if(nid == 5)then
                        xnile=tpo4nile
                    elseif(nid == 6)then
                        xnile=tno3nile
                    elseif(nid == 7)then
                        xnile=tnh4nile
                    elseif(nid == 8)then
                        xnile=tsio2nile
                    endif

                    if(iint == 1)then
                        write(*,*)'TEST-NILE',nid,i,j,xnile
                    endif

                    ff(i,j,1)=ff(i,j,1) &
                    + dti* xnile*div/(ART(I,J)*DZ(1))/(H(I,J)+ETF(I,J))

                endif

            endif

        enddo
    enddo
#endif

    return
    end subroutine adv_inputs


    SUBROUTINE RIVERVALS(dardval,rivval,qval,nid,time,year)
!! Calculate Input of nutrients from different rivers and Dardanelles  
    include 'rivers.h'
    include 'sesame_params.h'
    real :: dardval,qyr(nriver)
    real :: rper,rshift,pi
    data rper,rshift,pi/365.,-60.,3.14167/

! RIVERS DATA---- ---------------------------------------------------

    CALL CLOCK12(time,2000.,mp12,mm12,xp12,xm12)
    CALL CLOCK4(time,2000.,mp4,mm4,xp4,xm4)

!--calculate freshwater input
    do nr=1,nriver
        qyr(nr)=roff(nr)*ano_q_rivT(nr) !annual runoff

        if(rivqmo(nr,mm12) > 0.)then
            qval(nr)=(rivqmo(nr,mm12)*xm12 + &
            rivqmo(nr,mp12)*xp12)*qyr(nr)
        else
            qval(nr)=qyr(nr)+.6*qyr(nr)*cos(2*pi*(rshift+time)/rper) !month runoff
        endif
    enddo

!--calculate nutrients concentrations
          
    SELECT CASE (nid)
    CASE (n1p)
    dardval=dard_po4_data(mm4)*xm4 + &
    dard_po4_data(mp4)*xp4


    do nr=1,nriver
        qyr(nr)=roff(nr)*ano_q_rivT(nr) !annual runoff
        rivval(nr)=sesloadpo4(nr)*anoloadpo4T(nr)/qyr(nr) & ! annual conc
        *(rivpo4moav(mm12)*xm12+rivpo4moav(mp12)*xp12)!seasonal conc
    !       write(*,*)'TESTRIV',sesloadpo4(nr),anoloadpo4T(nr),qyr(nr),
    !     & rivval(nr)
    enddo

    CASE (n3n)
    dardval=dard_no3_data(mm4)*xm4 + &
    dard_no3_data(mp4)*xp4

    do nr=1,nriver
        qyr(nr)=roff(nr)*ano_q_rivT(nr) !annual runoff
        rivval(nr)=2.26*sesloadno3(nr)*anoloadno3T(nr)/qyr(nr) & ! annual conc
        *(rivno3moav(mm12)*xm12+rivno3moav(mp12)*xp12)!seasonal conc
    enddo

    CASE (n4n)
    dardval=dard_nh4_data

    do nr=1,nriver
        if(rivnh4mo(nr,mm12) > 0.)then
            rivval(nr)=rivnh4mo(nr,mm12)*xm12 + &
            rivnh4mo(nr,mp12)*xp12
        else
            rivval(nr)=rivnh4yr(nr)
        endif
    enddo

    CASE (n5s)
    dardval=dard_Sio2_data
    do nr=1,nriver
        rivval(nr)=rivsio2yr(nr)
    enddo

           
    CASE (r1c)
    dardval=dard_doc_data*0.75
    do nr=1,nriver
        rivval(nr)=rivdocyr(nr)*0.75
    enddo
     
           
    CASE (r1n)
    dardval=dard_don_data
    do nr=1,nriver
        rivval(nr)=rivdonyr(nr)
    enddo

           
    CASE (r1p)
    dardval=dard_dop_data
    do nr=1,nriver
        rivval(nr)=rivdopyr(nr)
    enddo
     
    CASE (r6c)
    dardval=dard_poc_data
    do nr=1,nriver
        rivval(nr)=rivpocyr(nr)
    enddo

           
    CASE (r6n)
    dardval=dard_pon_data
    do nr=1,nriver
        rivval(nr)=rivponyr(nr)
    enddo
           
    CASE (r6p)
    dardval=dard_pop_data
    do nr=1,nriver
        rivval(nr)=rivpopyr(nr)
    enddo

    CASE (r6s)
    dardval=dard_posi_data
    do nr=1,nriver
        rivval(nr)=rivposiyr(nr)
    enddo


    facp1=0.08
    facp2=0.23
    facp3=0.62
    facp4=0.07

    CASE (p1c)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 75. *facp1
    CASE (p1n)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 75. *facp1 * 0.0126
    CASE (p1p)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 75. *facp1 * 0.7862E-3

    CASE (p2c)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 100. *facp2
    CASE (p2n)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 100. *facp2 * 0.0126
    CASE (p2p)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 100. *facp2 * 0.7862E-3

    CASE (p3c)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 100. *facp3
    CASE (p3n)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 100. *facp3 * 0.0126
    CASE (p3p)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 100. *facp3 * 0.7862E-3

    CASE (p4c)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 75. *facp4
    CASE (p4n)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 75. *facp4 * 0.0126
    CASE (p4p)
    dardval=(dard_chla(mm12)*xm12 + &
    dard_chla(mp12)*xp12 ) * 75. *facp4 * 0.7862E-3

    CASE (o3c)
    dardval=dard_dic_data
    do nr=1,nriver
        rivval(nr)=rivdicyr(nr)
    enddo

    CASE (talk)
    dardval=dard_talk_data
    do nr=1,nriver
        rivval(nr)=rivtalkyr(nr)
    enddo

    CASE (o4n) !Copper
    dardval=dard_cu_data
    do nr=1,nriver
        rivval(nr)=rivcuyr(nr)
    enddo




    CASE DEFAULT
    dardval=0.
    do np=1,nriver
        rivval(np)=0.
    enddo
            
    END SELECT
         
          
                       
    return
    END SUBROUTINE RIVERVALS
