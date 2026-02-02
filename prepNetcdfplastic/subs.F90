subroutine WRITE_SECTION(IBOUND,NS)
!! ??
    include 'grid.h'
    include 'coarse.h'
    COMMON/NEST_INDICES1/IISTART(NESTS),IIEND(NESTS), &
    IISTARTU(NESTS),IIENDU(NESTS)
    COMMON/NEST_INDICES2/JJSTART(NESTS),JJEND(NESTS), &
    JJSTARTV(NESTS),JJENDV(NESTS)
    COMMON/NEST_INDICES3/IIWEST(NESTS),IIWESTU(NESTS), &
    IIEAST(NESTS),IIEASTU(NESTS)
    COMMON/NEST_INDICES4/JJSOUTH(NESTS),JJSOUTHV(NESTS), &
    JJNORTH(NESTS),JJNORTHV(NESTS)
    goto (30,40,50,60), IBOUND

30 continue
    write(OUT_UNIT_NEST(NS)) &
    ((U(I,JJNORTH(NS),K),I=IISTARTU(NS),IIENDU(NS)+1),K=1,KB), &
    ((V(I,JJNORTHV(NS),K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((T(I,JJNORTH(NS),K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((S(I,JJNORTH(NS),K),I=IISTART(NS),IIEND(NS)+1),K=1,KB)
    write(OUT_UNIT_NEST(NS)) &
    ((U(I,JJNORTH(NS)+1,K),I=IISTARTU(NS),IIENDU(NS)+1),K=1,KB), &
    ((V(I,JJNORTHV(NS)+1,K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((T(I,JJNORTH(NS)+1,K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((S(I,JJNORTH(NS)+1,K),I=IISTART(NS),IIEND(NS)+1),K=1,KB)
    write(OUT_UNIT_NEST(NS)) &
    (ET(I,JJNORTHV(NS)-1),I=IISTART(NS),IIEND(NS)+1), &
    (ET(I,JJNORTHV(NS)),I=IISTART(NS),IIEND(NS)+1), &
    (ET(I,JJNORTHV(NS)+1),I=IISTART(NS),IIEND(NS)+1), &
    (ET(I,JJNORTH(NS)),I=IISTARTU(NS)-1,IIENDU(NS)+1), &
    (ET(I,JJNORTH(NS)+1),I=IISTARTU(NS)-1,IIENDU(NS)+1), &
    (ET(I,JJNORTH(NS)),I=IISTART(NS),IIEND(NS)+1), &
    (ET(I,JJNORTH(NS)+1),I=IISTART(NS),IIEND(NS)+1)
    return

40 continue
    write(OUT_UNIT_NEST(NS)) &
    ((U(I,JJSOUTH(NS),K),I=IISTARTU(NS),IIENDU(NS)+1),K=1,KB), &
    ((V(I,JJSOUTHV(NS),K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((T(I,JJSOUTH(NS),K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((S(I,JJSOUTH(NS),K),I=IISTART(NS),IIEND(NS)+1),K=1,KB)
    write(OUT_UNIT_NEST(NS)) &
    ((U(I,JJSOUTH(NS)+1,K),I=IISTARTU(NS),IIENDU(NS)+1),K=1,KB), &
    ((V(I,JJSOUTHV(NS)+1,K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((T(I,JJSOUTH(NS)+1,K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((S(I,JJSOUTH(NS)+1,K),I=IISTART(NS),IIEND(NS)+1),K=1,KB)
    write(OUT_UNIT_NEST(NS)) &
    (ET(I,JJSOUTHV(NS)-1),I=IISTART(NS),IIEND(NS)+1), &
    (ET(I,JJSOUTHV(NS)),I=IISTART(NS),IIEND(NS)+1), &
    (ET(I,JJSOUTHV(NS)+1),I=IISTART(NS),IIEND(NS)+1), &
    (ET(I,JJSOUTH(NS)),I=IISTARTU(NS)-1,IIENDU(NS)+1), &
    (ET(I,JJSOUTH(NS)+1),I=IISTARTU(NS)-1,IIENDU(NS)+1), &
    (ET(I,JJSOUTH(NS)),I=IISTART(NS),IIEND(NS)+1), &
    (ET(I,JJSOUTH(NS)+1),I=IISTART(NS),IIEND(NS)+1)
    return

50 continue

! ---- MAK ----
!   utot = 0.0
!   do k = 1,kb-1
!       do j=8,jend+1
!           utot = utot + dy(iwestu,j)*0.5*(h(iwestu,j)+h(iwestu-1,j)+ &
!           et8(iwestu,j)+et8(iwestu-1,j))*dz(k)*u8(iwestu,j,k)* &
!           dum(iwestu,j)
!       end do
!   end do
!   print *,'INDICES:',IWESTU,JSTART,JEND+1
!   utot1 = 0.0
!   do k = 1,kb-1
!       do j=8,jend+1
!           utot1 = utot1 + dy(iwestu+1,j)*0.5*(h(iwestu,j)+h(iwestu+1,j)+ &
!           et8(iwestu,j)+et8(iwestu+1,j))*dz(k)*u8(iwestu+1,j,k)*dum(iwestu+1,j)
!       end do
!   end do
!   print *,time,'TRANSP=',utot,utot1
! ---- MAK ----

    write(OUT_UNIT_NEST(NS)) &
    ((U(IIWESTU(NS),J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((V(IIWEST(NS),J,K),J=JJSTARTV(NS),JJENDV(NS)+1),K=1,KB), &
    ((T(IIWEST(NS),J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((S(IIWEST(NS),J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB)
    write(OUT_UNIT_NEST(NS)) &
    ((U(IIWESTU(NS)+1,J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((V(IIWEST(NS)+1,J,K),J=JJSTARTV(NS),JJENDV(NS)+1),K=1,KB), &
    ((T(IIWEST(NS)+1,J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((S(IIWEST(NS)+1,J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB)
    write(OUT_UNIT_NEST(NS)) &
    (ET(IIWESTU(NS)-1,J),J=JJSTART(NS),JJEND(NS)+1), &
    (ET(IIWESTU(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
    (ET(IIWESTU(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1), &
    (ET(IIWEST(NS),J),J=JJSTARTV(NS)-1,JJENDV(NS)+1), &
    (ET(IIWEST(NS)+1,J),J=JJSTARTV(NS)-1,JJENDV(NS)+1), &
    (ET(IIWEST(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
    (ET(IIWEST(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1)
            
    return

60 continue
    write(OUT_UNIT_NEST(NS)) &
    ((U(IIEASTU(NS),J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((V(IIEAST(NS),J,K),J=JJSTARTV(NS),JJENDV(NS)+1),K=1,KB), &
    ((T(IIEAST(NS),J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((S(IIEAST(NS),J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB)
    write(OUT_UNIT_NEST(NS)) &
    ((U(IIEASTU(NS)+1,J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((V(IIEAST(NS)+1,J,K),J=JJSTARTV(NS),JJENDV(NS)+1),K=1,KB), &
    ((T(IIEAST(NS)+1,J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((S(IIEAST(NS)+1,J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB)
    write(OUT_UNIT_NEST(NS)) &
    (ET(IIEASTU(NS)-1,J),J=JJSTART(NS),JJEND(NS)+1), &
    (ET(IIEASTU(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
    (ET(IIEASTU(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1), &
    (ET(IIEAST(NS),J),J=JJSTARTV(NS)-1,JJENDV(NS)+1), &
    (ET(IIEAST(NS)+1,J),J=JJSTARTV(NS)-1,JJENDV(NS)+1), &
    (ET(IIEAST(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
    (ET(IIEAST(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1)
    return
end subroutine WRITE_SECTION







subroutine FIND_INDICES_COARSE(NS)
!! ??
    include 'coarse.h'
    include 'grid.h'
    COMMON/NEST_INDICES1/IISTART(NESTS),IIEND(NESTS), &
    IISTARTU(NESTS),IIENDU(NESTS)
    COMMON/NEST_INDICES2/JJSTART(NESTS),JJEND(NESTS), &
    JJSTARTV(NESTS),JJENDV(NESTS)
    COMMON/NEST_INDICES3/IIWEST(NESTS),IIWESTU(NESTS), &
    IIEAST(NESTS),IIEASTU(NESTS)
    COMMON/NEST_INDICES4/JJSOUTH(NESTS),JJSOUTHV(NESTS), &
    JJNORTH(NESTS),JJNORTHV(NESTS)

    RESX = ALON(2,1) - ALON(1,1)
    RESY = ALAT(1,2) - ALAT(1,1)

!---south - north boundaries indexes
!---south
!---V - VELOCITY AT SOUTH: JSOUTHV   ISTART-->IEND
!---U - VELOCITY AT SOUTH: JSOUTH    ISTARTU --> IENDU
!---T,S AT SOUTH: JSOUTH    ISTART --> IEND
    JJSOUTHV(NS) = &
    (LAT_SOUTH_F(NS) +2./RESY_F(NS)- ALAT(1,1)+RESY/2.)/RESY + 1
    JJSOUTH(NS) = (LAT_SOUTH_F(NS) - ALAT(1,1))/RESY + 1
    IISTARTU(NS) = &
    (LON_WEST_F(NS) -2./RESX_F(NS)-ALON(1,1)+RESX/2.)/RESX + 1
    IIENDU(NS) = &
    (LON_EAST_F(NS) -2./RESX_F(NS)-ALON(1,1)+RESX/2.)/RESX + 1

!---north
!---V - VELOCITY AT NORTH: JNORTHV ISTART-->IEND
!---U - VELOCITY AT NORTH: JNORTH ISTARTU-->IENDU
!---T,S AT NORTH: JNORTH    ISTART --> IEND
    JJNORTHV(NS) = &
    (LAT_NORTH_F(NS) -2./RESY_F(NS)- ALAT(1,1)+RESY/2.)/RESY + 1
    JJNORTH(NS) = (LAT_NORTH_F(NS) - ALAT(1,1))/RESY + 1

    IISTART(NS) = (LON_WEST_F(NS) - ALON(1,1))/RESX + 1
    IIEND(NS) = (LON_EAST_F(NS) - ALON(1,1))/RESX + 1

!---west - east boundaries indexes
!---west
!---U - VELOCITY AT WEST: IWESTU  JSTART-->JEND
!---V - VELOCITY AT WEST: IWEST JSTARTV --->JENDV
!---T,S AT WEST: IWEST JSTART--->JEND
    IIWESTU(NS) = &
    (LON_WEST_F(NS)+2./RESX_F(NS) - ALON(1,1)+RESX/2.)/RESX + 1
    IIWEST(NS) = (LON_WEST_F(NS) - ALON(1,1))/RESX + 1

!---east
!---U - VELOCITY AT EAST: IEASTU  JSTART-->JEND
!---V - VELOCITY AT EAST: IEAST JSTARTV --->JENDV
!---T,S AT EAST: IEAST JSTART--->JEND
    IIEASTU(NS) = &
    (LON_EAST_F(NS)-2./RESX_F(NS) - ALON(1,1)+RESX/2.)/RESX + 1
    IIEAST(NS) = (LON_EAST_F(NS) - ALON(1,1))/RESX + 1

    JJSTARTV(NS) = &
    (LAT_SOUTH_F(NS)-2./RESY_F(NS)-ALAT(1,1)+RESY/2.)/RESY + 1
    JJENDV(NS) = &
    (LAT_NORTH_F(NS)-2./RESY_F(NS)-ALAT(1,1)+RESY/2.)/RESY + 1

    JJSTART(NS) = (LAT_SOUTH_F(NS)-ALAT(1,1))/RESY + 1
    JJEND(NS) = (LAT_NORTH_F(NS)-ALAT(1,1))/RESY + 1
    return
end subroutine FIND_INDICES_COARSE






subroutine WRITE_SECTION_MASK(NS)
!! ??
    include 'coarse.h'
    include 'grid.h'
    COMMON/NEST_INDICES1/IISTART(NESTS),IIEND(NESTS), &
    IISTARTU(NESTS),IIENDU(NESTS)
    COMMON/NEST_INDICES2/JJSTART(NESTS),JJEND(NESTS), &
    JJSTARTV(NESTS),JJENDV(NESTS)
    COMMON/NEST_INDICES3/IIWEST(NESTS),IIWESTU(NESTS), &
    IIEAST(NESTS),IIEASTU(NESTS)
    COMMON/NEST_INDICES4/JJSOUTH(NESTS),JJSOUTHV(NESTS), &
    JJNORTH(NESTS),JJNORTHV(NESTS)

    RESX = ALON(2,1) - ALON(1,1)
    RESY = ALAT(1,2) - ALAT(1,1)
    write(OUT_UNIT_NEST(NS)) KB,ALAT(1,1),ALON(1,1),RESX,RESY,TIMENEST
    write(OUT_UNIT_NEST(NS)) (ZZ(K),K=1,KB)
    write(OUT_UNIT_NEST(NS)) (DZ(K),K=1,KB)
    print *,'WRITE_SECTION_MASK',NS
    print *,KB,ALAT(1,1),ALON(1,1),RESX,RESY,TIMENEST
    print *,(ZZ(K),K=1,KB)

    if (NORTHBOUND_F(NS)) then
        write(OUT_UNIT_NEST(NS)) JJNORTH(NS),JJNORTHV(NS), &
        IISTART(NS),IIEND(NS),IISTARTU(NS),IIENDU(NS)
        write(OUT_UNIT_NEST(NS)) &
        (DUM(I,JJNORTH(NS)),I=IISTARTU(NS),IIENDU(NS)+1), &
        (DVM(I,JJNORTHV(NS)),I=IISTART(NS),IIEND(NS)+1), &
        (FSM(I,JJNORTH(NS)),I=IISTART(NS),IIEND(NS)+1), &
        (DUM(I,JJNORTH(NS)+1),I=IISTARTU(NS),IIENDU(NS)+1), &
        (DVM(I,JJNORTHV(NS)+1),I=IISTART(NS),IIEND(NS)+1), &
        (FSM(I,JJNORTH(NS)+1),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJNORTHV(NS)-1),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJNORTHV(NS)),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJNORTHV(NS)+1),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJNORTH(NS)),I=IISTARTU(NS)-1,IIENDU(NS)+1), &
        (H(I,JJNORTH(NS)+1),I=IISTARTU(NS)-1,IIENDU(NS)+1), &
        (H(I,JJNORTH(NS)),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJNORTH(NS)+1),I=IISTART(NS),IIEND(NS)+1)
    endif

    if (SOUTHBOUND_F(NS)) then
        write(OUT_UNIT_NEST(NS)) JJSOUTH(NS),JJSOUTHV(NS), &
        IISTART(NS),IIEND(NS),IISTARTU(NS),IIENDU(NS)
        write(OUT_UNIT_NEST(NS)) &
        (DUM(I,JJSOUTH(NS)),I=IISTARTU(NS),IIENDU(NS)+1), &
        (DVM(I,JJSOUTHV(NS)),I=IISTART(NS),IIEND(NS)+1), &
        (FSM(I,JJSOUTH(NS)),I=IISTART(NS),IIEND(NS)+1), &
        (DUM(I,JJSOUTH(NS)+1),I=IISTARTU(NS),IIENDU(NS)+1), &
        (DVM(I,JJSOUTHV(NS)+1),I=IISTART(NS),IIEND(NS)+1), &
        (FSM(I,JJSOUTH(NS)+1),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJSOUTHV(NS)-1),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJSOUTHV(NS)),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJSOUTHV(NS)+1),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJSOUTH(NS)),I=IISTARTU(NS)-1,IIENDU(NS)+1), &
        (H(I,JJSOUTH(NS)+1),I=IISTARTU(NS)-1,IIENDU(NS)+1), &
        (H(I,JJSOUTH(NS)),I=IISTART(NS),IIEND(NS)+1), &
        (H(I,JJSOUTH(NS)+1),I=IISTART(NS),IIEND(NS)+1)
    endif

    if (WESTBOUND_F(NS)) then
        write(OUT_UNIT_NEST(NS)) IIWEST(NS),IIWESTU(NS), &
        JJSTART(NS),JJEND(NS),JJSTARTV(NS),JJENDV(NS)
        write(OUT_UNIT_NEST(NS)) &
        (DUM(IIWESTU(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
        (DVM(IIWEST(NS),J),J=JJSTARTV(NS),JJENDV(NS)+1), &
        (FSM(IIWEST(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
        (DUM(IIWESTU(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1), &
        (DVM(IIWEST(NS)+1,J),J=JJSTARTV(NS),JJENDV(NS)+1), &
        (FSM(IIWEST(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIWESTU(NS)-1,J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIWESTU(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIWESTU(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIWEST(NS),J),J=JJSTARTV(NS)-1,JJENDV(NS)+1), &
        (H(IIWEST(NS)+1,J),J=JJSTARTV(NS)-1,JJENDV(NS)+1), &
        (H(IIWEST(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIWEST(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1)
    endif

    if (EASTBOUND_F(NS)) then
        write(OUT_UNIT_NEST(NS)) IIEAST(NS),IIEASTU(NS), &
        JJSTART(NS),JJEND(NS),JJSTARTV(NS),JJENDV(NS)
        write(OUT_UNIT_NEST(NS)) &
        (DUM(IIEASTU(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
        (DVM(IIEAST(NS),J),J=JJSTARTV(NS),JJENDV(NS)+1), &
        (FSM(IIEAST(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
        (DUM(IIEASTU(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1), &
        (DVM(IIEAST(NS)+1,J),J=JJSTARTV(NS),JJENDV(NS)+1), &
        (FSM(IIEAST(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIEASTU(NS)-1,J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIEASTU(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIEASTU(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIEAST(NS),J),J=JJSTARTV(NS)-1,JJENDV(NS)+1), &
        (H(IIEAST(NS)+1,J),J=JJSTARTV(NS)-1,JJENDV(NS)+1), &
        (H(IIEAST(NS),J),J=JJSTART(NS),JJEND(NS)+1), &
        (H(IIEAST(NS)+1,J),J=JJSTART(NS),JJEND(NS)+1)
    endif
    return
end subroutine WRITE_SECTION_MASK







subroutine VOLUME_CONSTRAINT
!! ??
    include 'grid.h'
    include 'fine.h'
    real :: NTRANSP
    COMMON /TRANSP_BOU/WTRANSP(nt),ETRANSP(nt),STRANSP(nt), &
    NTRANSP(nt)
    real :: eastb_check,southb_check,northb_check,westb_check
    northb_check = 0.0
    westb_check = 0.0
    eastb_check = 0.0
    southb_check = 0.0

    do i = 1,im
        if (fsm(i,1) == 1.) southb_check=1.
        if (fsm(i,jm) == 1.) northb_check=1.
    end do
    do j = 1,jm
        if (fsm(1,j) == 1.) westb_check=1.
        if (fsm(im,j) == 1.) eastb_check=1.
    end do
!---find weights for temporal interpolation

!   write(*,*) (ubs(i,k),i=1,im)
!   enddo

!---NORTH AND SOUTH
    do 200 IT=1,NT
        do 700 I = 1, IM
            UABN_F(i,it)=0.
            UABS_F(i,it)=0.
            VABN_F(i,it)=0.
            VABS_F(i,it)=0.
        700 enddo
    !---apply volume constraint
    !---south/north boundaries
    !    goto 750
        vtot_s = 0.0
        surf_s = 0.0
        vtot_n = 0.0
        surf_n = 0.0
        do i = 1,im
            do k = 1,kb-1
                factor_s=0.5*(h(i,2)+els_f(i,it)+h(i,1)+els_f(i,it)) &
                *dz(k)*dx(i,2)*dvm(i,2)
                factor_n=0.5*(h(i,jm)+eln_f(i,it)+h(i,jm-1)+eln_f(i,it)) &
                *dz(k)*dx(i,jm)*dvm(i,jm)
                vtot_s = vtot_s + vbs_f(i,k,it)*factor_s
                vtot_n = vtot_n + vbn_f(i,k,it)*factor_n
                surf_s = surf_s + factor_s
                surf_n = surf_n + factor_n
            end do
        end do

        if (southbound) then
            do i = 1,im
                do k = 1,kb-1
                    vbs_f(i,k,it) = vbs_f(i,k,it) + &
                    (stransp(it)-vtot_s)/surf_s*dvm(i,2)
                    vbs_f(i,k,it) = vbs_f(i,k,it) * southb_check
                end do
            end do
            if (southb_check == 0.) vbs_f = 0.0
        end if

        if (northbound) then
            do i = 1,im
                do k = 1,kb-1
                    vbn_f(i,k,it) = vbn_f(i,k,it) + &
                    (ntransp(it)-vtot_n)/surf_n*dvm(i,jm)
                    vbn_f(i,k,it) = vbn_f(i,k,it) * northb_check
                end do
            end do
            if (northb_check == 0.) vbn_f = 0.0
        end if
750 continue
        do 800 I = 1, IM
            do 800 K = 1, KBM1
                UABS_F(I,IT)=UABS_F(I,IT)+(UBS_F(I,K,IT)*DZ(K))
                UABN_F(I,IT)=UABN_F(I,IT)+(UBN_F(I,K,IT)*DZ(K))
                VABS_F(I,IT)=VABS_F(I,IT)+(VBS_F(I,K,IT)*DZ(K))
                VABN_F(I,IT)=VABN_F(I,IT)+(VBN_F(I,K,IT)*DZ(K))
        800 enddo

        write(*,*)'SOUTH',it,stransp(it),vtot_s

    !---EAST AND WEST
        do 900 J = 1, JM
            UABE_F(J,IT)=0.
            UABW_F(J,IT)=0.
            VABE_F(J,IT)=0.
            VABW_F(J,IT)=0.
        900 enddo
    
    !---apply volume constraint
    !---west/east boundaries
    !    goto 760
        utot_w = 0.0
        surf_w = 0.0
        utot_e = 0.0
        surf_e = 0.0
        do j = 1,jm
            do k = 1,kb-1
                factor_w=0.5*(h(2,j)+elw_f(j,it)+h(1,j)+elw_f(j,it)) &
                *dz(k)*dy(2,j)*dum(2,j)
                factor_e=0.5*(h(im,j)+ele_f(j,it)+h(im-1,j)+ele_f(j,it)) &
                *dz(k)*dy(im,j)*dum(im,j)
                utot_w = utot_w + ubw_f(j,k,it)*factor_w
                utot_e = utot_e + ube_f(j,k,it)*factor_e
                surf_w = surf_w + factor_w
                surf_e = surf_e + factor_e
            end do
        end do

        if (westbound) then
            do j = 1,jm
                do k = 1,kb-1
                    ubw_f(j,k,it) = ubw_f(j,k,it) + &
                    (wtransp(it)-utot_w)/surf_w*dum(2,j)
                    ubw_f(j,k,it) = ubw_f(j,k,it) * westb_check
                end do
            end do
            if (westb_check == 0.) ubw_f = 0.0
        end if

        if (eastbound) then
            do j = 1,jm
                do k = 1,kb-1
                    ube_f(j,k,it) = ube_f(j,k,it) + &
                    (etransp(it)-utot_e)/surf_e*dum(im,j)
                end do
            end do
            if (eastb_check == 0.) ube_f = 0.0
        end if
760 continue
        do J = 1, JM
            do K = 1, KBM1
                UABE_F(J,IT)=UABE_F(J,IT)+(UBE_F(J,K,IT)*DZ(K))
                UABW_F(J,IT)=UABW_F(J,IT)+(UBW_F(J,K,IT)*DZ(K))
                VABE_F(J,IT)=VABE_F(J,IT)+(VBE_F(J,K,IT)*DZ(K))
                VABW_F(J,IT)=VABW_F(J,IT)+(VBW_F(J,K,IT)*DZ(K))
            enddo
        enddo

        write(*,*)'WEST',it,wtransp(it),utot_w
        write(*,*)'EAST',it,etransp(it),utot_e
        write(*,*)'TOTAL',stransp(it)+wtransp(it)+etransp(it)
    200 enddo
    return
end subroutine VOLUME_CONSTRAINT









subroutine READ_SECTION(IBOUND,ITLEV)
!! ??
    include 'grid.h'
    include 'fine.h'
    COMMON/VOLUME_CONS/JWVOL_START,JWVOL_END,JEVOL_START, &
    JEVOL_END,INVOL_START,INVOL_END,ISVOL_START,ISVOL_END
    real :: NTRANSP
    COMMON /TRANSP_BOU/WTRANSP(nt),ETRANSP(nt),STRANSP(nt), &
    NTRANSP(nt)

    goto (30,40,50,60), IBOUND

30 continue
    read(IN_UNIT_NEST) &
    ((U_N(I,1,K),I=ISTARTU,IENDU+1),K=1,KBC), &
    ((V_N(I,1,K),I=ISTART,IEND+1),K=1,KBC), &
    ((T_N(I,1,K),I=ISTART,IEND+1),K=1,KBC), &
    ((S_N(I,1,K),I=ISTART,IEND+1),K=1,KBC)
    read(IN_UNIT_NEST) &
    ((U_N(I,2,K),I=ISTARTU,IENDU+1),K=1,KBC), &
    ((V_N(I,2,K),I=ISTART,IEND+1),K=1,KBC), &
    ((T_N(I,2,K),I=ISTART,IEND+1),K=1,KBC), &
    ((S_N(I,2,K),I=ISTART,IEND+1),K=1,KBC)
    read(IN_UNIT_NEST) (ET_N(I,1),I=ISTART,IEND+1), &
    (ET_N(I,2),I=ISTART,IEND+1), &
    (ET_N(I,3),I=ISTART,IEND+1), &
    (ET_N(I,4),I=ISTARTU-1,IENDU+1), &
    (ET_N(I,5),I=ISTARTU-1,IENDU+1), &
    (ET_N(I,6),I=ISTART,IEND+1), &
    (ET_N(I,7),I=ISTART,IEND+1)

    VTOT = 0.0
    DXC = RESXC * 6365.E3 * 3.141592/180.
    do K = 1,KBC-1
        do I = INVOL_START,INVOL_END
            VTOT = VTOT + DXC*0.5*(H_N(I,1)+H_N(I,2)+ &
            ET_N(I,1)+ET_N(I,2))*DZC(K)*V_N(I,1,K)* &
            DVM_N(I,1)
        enddo
    enddo
    NTRANSP(ITLEV) = VTOT
    call SPATIAL_INTERP_BOUND(IBOUND,ITLEV)
    return
40 continue

    read(IN_UNIT_NEST) &
    ((U_S(I,1,K),I=ISTARTU,IENDU+1),K=1,KBC), &
    ((V_S(I,1,K),I=ISTART,IEND+1),K=1,KBC), &
    ((T_S(I,1,K),I=ISTART,IEND+1),K=1,KBC), &
    ((S_S(I,1,K),I=ISTART,IEND+1),K=1,KBC)
    read(IN_UNIT_NEST) &
    ((U_S(I,2,K),I=ISTARTU,IENDU+1),K=1,KBC), &
    ((V_S(I,2,K),I=ISTART,IEND+1),K=1,KBC), &
    ((T_S(I,2,K),I=ISTART,IEND+1),K=1,KBC), &
    ((S_S(I,2,K),I=ISTART,IEND+1),K=1,KBC)
    read(IN_UNIT_NEST) (ET_S(I,1),I=ISTART,IEND+1), &
    (ET_S(I,2),I=ISTART,IEND+1), &
    (ET_S(I,3),I=ISTART,IEND+1), &
    (ET_S(I,4),I=ISTARTU-1,IENDU+1), &
    (ET_S(I,5),I=ISTARTU-1,IENDU+1), &
    (ET_S(I,6),I=ISTART,IEND+1), &
    (ET_S(I,7),I=ISTART,IEND+1)
    VTOT = 0.0
    DXC = RESXC * 6365.E3 * 3.141592/180.
    do K = 1,KBC-1
        do I = ISVOL_START,ISVOL_END
            VTOT = VTOT + DXC*0.5*(H_S(I,1)+H_S(I,2)+ &
            ET_S(I,1)+ET_S(I,2))*DZC(K)*V_S(I,1,K)* &
            DVM_S(I,1)
        enddo
    enddo
    STRANSP(ITLEV) = VTOT

!    print *,ISTART,IEND,ISTARTU,IENDU
!    write(*,*) (U_S(I,1,1),I=ISTARTU,IENDU+1)
!    write(*,*) 'v-component coarse'
!    write(*,*) (V_S(I,1,1),I=ISTART,IEND+1)
!    write(*,*) (V_S(I,2,1),I=ISTART,IEND+1)
!    write(*,*) (T_S(I,1,1),I=ISTART,IEND+1)

    call SPATIAL_INTERP_BOUND(IBOUND,ITLEV)
    return
50 continue

    read(IN_UNIT_NEST) &
    ((U_W(1,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((V_W(1,J,K),J=JSTARTV,JENDV+1),K=1,KBC), &
    ((T_W(1,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((S_W(1,J,K),J=JSTART,JEND+1),K=1,KBC)
    write(*,*)'OK'
    read(IN_UNIT_NEST) &
    ((U_W(2,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((V_W(2,J,K),J=JSTARTV,JENDV+1),K=1,KBC), &
    ((T_W(2,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((S_W(2,J,K),J=JSTART,JEND+1),K=1,KBC)
    read(IN_UNIT_NEST) (ET_W(1,J),J=JSTART,JEND+1), &
    (ET_W(2,J),J=JSTART,JEND+1), &
    (ET_W(3,J),J=JSTART,JEND+1), &
    (ET_W(4,J),J=JSTARTV-1,JENDV+1), &
    (ET_W(5,J),J=JSTARTV-1,JENDV+1), &
    (ET_W(6,J),J=JSTART,JEND+1), &
    (ET_W(7,J),J=JSTART,JEND+1)

    UTOT = 0.0
    DYC = RESYC * 6365.E3 * 3.141592/180.
    do K = 1,KBC-1
        do J = JWVOL_START,JWVOL_END
            UTOT = UTOT + DYC*0.5*(H_W(1,J)+H_W(2,J)+ &
            ET_W(1,J)+ET_W(2,J))*DZC(K)*U_W(1,J,K)* &
            DUM_W(1,J)
        enddo
    enddo
    WTRANSP(ITLEV) = UTOT

    call SPATIAL_INTERP_BOUND(IBOUND,ITLEV)

    return

60 continue
    read(IN_UNIT_NEST) &
    ((U_E(1,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((V_E(1,J,K),J=JSTARTV,JENDV+1),K=1,KBC), &
    ((T_E(1,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((S_E(1,J,K),J=JSTART,JEND+1),K=1,KBC)
    read(IN_UNIT_NEST) &
    ((U_E(2,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((V_E(2,J,K),J=JSTARTV,JENDV+1),K=1,KBC), &
    ((T_E(2,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((S_E(2,J,K),J=JSTART,JEND+1),K=1,KBC)
    read(IN_UNIT_NEST) (ET_E(1,J),J=JSTART,JEND+1), &
    (ET_E(2,J),J=JSTART,JEND+1), &
    (ET_E(3,J),J=JSTART,JEND+1), &
    (ET_E(4,J),J=JSTARTV-1,JENDV+1), &
    (ET_E(5,J),J=JSTARTV-1,JENDV+1), &
    (ET_E(6,J),J=JSTART,JEND+1), &
    (ET_E(7,J),J=JSTART,JEND+1)

    UTOT = 0.0
    DYC = RESYC * 6365.E3 * 3.141592/180.
    do K = 1,KBC-1
        do J = JEVOL_START,JEVOL_END
            UTOT = UTOT + DYC*0.5*(H_E(1,J)+H_E(2,J)+ &
            ET_E(1,J)+ET_E(2,J))*DZC(K)*U_E(1,J,K)* &
            DUM_E(1,J)
            write(*,*)'testeast',utot,0.5*(H_E(1,J)+H_E(2,J)+ &
            ET_E(1,J)+ET_E(2,J)),DZC(K),U_E(1,J,K)* &
            DUM_E(1,J)
        enddo
    enddo
    ETRANSP(ITLEV) = UTOT
    write(*,*)'testeast',ETRANSP(ITLEV)

    call SPATIAL_INTERP_BOUND(IBOUND,ITLEV)
    return
end subroutine READ_SECTION








subroutine READ_SECTION_MASK
!! ??
    include 'grid.h'
    include 'fine.h'
    COMMON/VOLUME_CONS/JWVOL_START,JWVOL_END,JEVOL_START, &
    JEVOL_END,INVOL_START,INVOL_END,ISVOL_START,ISVOL_END

    read(IN_UNIT_NEST) KBC,ALATC,ALONC,RESXC,RESYC,TIME_FREQ
    read(IN_UNIT_NEST) (ZZC(K),K=1,KBC)
    read(IN_UNIT_NEST) (DZC(K),K=1,KBC)
    print *,'READ_SECTION_MASK'
    print *, KBC,ALATC,ALONC,RESXC,RESYC,TIME_FREQ
    print *,(ZZC(K),K=1,KBC)

    if (NORTHBOUND) then
        read(IN_UNIT_NEST) JNORTH,JNORTHV,ISTART,IEND,ISTARTU,IENDU
        write(*,*) 'NORTH BOUNDARY'
        write(*,*) JNORTH,JNORTHV,ISTART,IEND,ISTARTU,IENDU
        read(IN_UNIT_NEST) (DUM_N(I,1),I=ISTARTU,IENDU+1), &
        (DVM_N(I,1),I=ISTART,IEND+1), &
        (FSM_N(I,1),I=ISTART,IEND+1), &
        (DUM_N(I,2),I=ISTARTU,IENDU+1), &
        (DVM_N(I,2),I=ISTART,IEND+1), &
        (FSM_N(I,2),I=ISTART,IEND+1), &
        (H_N(I,1),I=ISTART,IEND+1), &
        (H_N(I,2),I=ISTART,IEND+1), &
        (H_N(I,3),I=ISTART,IEND+1), &
        (H_N(I,4),I=ISTARTU-1,IENDU+1), &
        (H_N(I,5),I=ISTARTU-1,IENDU+1), &
        (H_N(I,6),I=ISTART,IEND+1), &
        (H_N(I,7),I=ISTART,IEND+1)
    !---find indices for volume conservation constraint
        do I = 1,IM
            if (DVM(I,JM) == 1.) then
                IFINE_START = I
                goto 466
            endif
        enddo
466 continue
        do I = IM,1,-1
            if (DVM(I,JM) == 1.) then
                IFINE_END = I
                goto 467
            endif
        enddo
467 continue
        INVOL_START = (ALON(IFINE_START,JM)-ALONC)/RESXC + 1
        INVOL_END = (ALON(IFINE_END,JM)-ALONC)/RESXC + 1
        write(*,*) 'INDICES FOR VOLUME CONSERVATION CONSTRAINT'
        write(*,*) 'NORTHERN BOUNDARY INVOL_START->INVOL_END', &
        INVOL_START,INVOL_END
    endif

    if (SOUTHBOUND) then
        read(IN_UNIT_NEST) JSOUTH,JSOUTHV,ISTART,IEND,ISTARTU,IENDU
        write(*,*) 'SOUTH BOUNDARY'
        write(*,*) JSOUTH,JSOUTHV,ISTART,IEND,ISTARTU,IENDU
        read(IN_UNIT_NEST) (DUM_S(I,1),I=ISTARTU,IENDU+1), &
        (DVM_S(I,1),I=ISTART,IEND+1), &
        (FSM_S(I,1),I=ISTART,IEND+1), &
        (DUM_S(I,2),I=ISTARTU,IENDU+1), &
        (DVM_S(I,2),I=ISTART,IEND+1), &
        (FSM_S(I,2),I=ISTART,IEND+1), &
        (H_S(I,1),I=ISTART,IEND+1), &
        (H_S(I,2),I=ISTART,IEND+1), &
        (H_S(I,3),I=ISTART,IEND+1), &
        (H_S(I,4),I=ISTARTU-1,IENDU+1), &
        (H_S(I,5),I=ISTARTU-1,IENDU+1), &
        (H_S(I,6),I=ISTART,IEND+1), &
        (H_S(I,7),I=ISTART,IEND+1)
    !---find indices for volume conservation constraint
        do I = 1,IM
            if (DVM(I,2) == 1.) then
                IFINE_START = I
                goto 566
            endif
        enddo
566 continue
        do I = IM,1,-1
            if (DVM(I,2) == 1.) then
                IFINE_END = I
                goto 567
            endif
        enddo
567 continue
        ISVOL_START = (ALON(IFINE_START,2)-ALONC)/RESXC + 1
        ISVOL_END = (ALON(IFINE_END,2)-ALONC)/RESXC + 1
        write(*,*) 'INDICES FOR VOLUME CONSERVATION CONSTRAINT'
        write(*,*) 'SOUTHERN BOUNDARY ISVOL_START->ISVOL_END', &
        ISVOL_START,ISVOL_END
    endif

    if (WESTBOUND) then
        read(IN_UNIT_NEST) IWEST,IWESTU,JSTART,JEND,JSTARTV,JENDV
        write(*,*) 'WEST BOUNDARY'
        write(*,*) IWEST,IWESTU,JSTART,JEND,JSTARTV,JENDV
        read(IN_UNIT_NEST) (DUM_W(1,J),J=JSTART,JEND+1), &
        (DVM_W(1,J),J=JSTARTV,JENDV+1), &
        (FSM_W(1,J),J=JSTART,JEND+1), &
        (DUM_W(2,J),J=JSTART,JEND+1), &
        (DVM_W(2,J),J=JSTARTV,JENDV+1), &
        (FSM_W(2,J),J=JSTART,JEND+1), &
        (H_W(1,J),J=JSTART,JEND+1), &
        (H_W(2,J),J=JSTART,JEND+1), &
        (H_W(3,J),J=JSTART,JEND+1), &
        (H_W(4,J),J=JSTARTV-1,JENDV+1), &
        (H_W(5,J),J=JSTARTV-1,JENDV+1), &
        (H_W(6,J),J=JSTART,JEND+1), &
        (H_W(7,J),J=JSTART,JEND+1)
    !---find indices for volume conservation constraint
        do J = 1,JM
            if (DUM(2,J) == 1.) then
                JFINE_START = J
                goto 666
            endif
        enddo
666 continue
        do J = JM,1,-1
            if (DUM(2,J) == 1.) then
                JFINE_END = J
                goto 667
            endif
        enddo
667 continue
        JWVOL_START = (ALAT(2,JFINE_START)-ALATC)/RESYC + 1
        JWVOL_END = (ALAT(2,JFINE_END)-ALATC)/RESYC + 1
        write(*,*) 'INDICES FOR VOLUME CONSERVATION CONSTRAINT'
        write(*,*) 'WESTERN BOUNDARY JEVOL_START->JEVOL_END', &
        JWVOL_START,JWVOL_END
    endif

    if (EASTBOUND) then
        read(IN_UNIT_NEST) IEAST,IEASTU,JSTART,JEND,JSTARTV,JENDV
        write(*,*) 'EAST BOUNDARY'
        write(*,*) IEAST,IEASTU,JSTART,JEND,JSTARTV,JENDV
        read(IN_UNIT_NEST) (DUM_E(1,J),J=JSTART,JEND+1), &
        (DVM_E(1,J),J=JSTARTV,JENDV+1), &
        (FSM_E(1,J),J=JSTART,JEND+1), &
        (DUM_E(2,J),J=JSTART,JEND+1), &
        (DVM_E(2,J),J=JSTARTV,JENDV+1), &
        (FSM_E(2,J),J=JSTART,JEND+1), &
        (H_E(1,J),J=JSTART,JEND+1), &
        (H_E(2,J),J=JSTART,JEND+1), &
        (H_E(3,J),J=JSTART,JEND+1), &
        (H_E(4,J),J=JSTARTV-1,JENDV+1), &
        (H_E(5,J),J=JSTARTV-1,JENDV+1), &
        (H_E(6,J),J=JSTART,JEND+1), &
        (H_E(7,J),J=JSTART,JEND+1)
    !---find indices for volume conservation constraint
        do J = 1,JM
            if (DUM(IM,J) == 1.) then
                JFINE_START = J
                goto 766
            endif
        enddo
766 continue
        do J = JM,1,-1
            if (DUM(IM,J) == 1.) then
                JFINE_END = J
                goto 767
            endif
        enddo
767 continue
        JEVOL_START = (ALAT(IM,JFINE_START)-ALATC)/RESYC + 1
        JEVOL_END = (ALAT(IM,JFINE_END)-ALATC)/RESYC + 1
        write(*,*) 'INDICES FOR VOLUME CONSERVATION CONSTRAINT'
        write(*,*) 'EASTERN BOUNDARY JEVOL_START->JEVOL_END', &
        JEVOL_START,JEVOL_END
    endif
    return
end subroutine READ_SECTION_MASK








subroutine SPATIAL_INTERP_BOUND(IBOUND,ITLEV)
!! ??
    include 'grid.h'
    include 'fine.h'
    dimension OUTNS(IM,KB),OUTELNS(IM),OUTEW(JM,KB),OUTELEW(JM)

    goto (30,40,50,60), IBOUND

30 continue
!---north boundary
    call VERT_N_V(V_N,OUTNS,DVM_N,H_N,ET_N,ZZC,ZZ,ALON, &
    ALAT,H,ET,DVM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,JM,IMC,KBC)
    do K = 1,KB
        do I = 1,IM
            VBN_F(I,K,ITLEV) = OUTNS(I,K)
        enddo
    enddo
    call VERT_N_U(U_N,OUTNS,DUM_N,H_N,ET_N,ZZC,ZZ,ALON, &
    ALAT,H,ET,DUM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,JM,IMC,KBC)
    do K = 1,KB
        do I = 1,IM
            UBN_F(I,K,ITLEV) = OUTNS(I,K)
        enddo
    enddo
    call VERT_N_TS(T_N,OUTNS,OUTELNS,FSM_N,H_N,ET_N,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,JM,IMC,KBC)
    do K = 1,KB
        do I = 1,IM
            TBN_F(I,K,ITLEV) = OUTNS(I,K)
        enddo
    enddo
    do I = 1,IM
        ELN_F(I,ITLEV) = OUTELNS(I)
    enddo
    call VERT_N_TS(S_N,OUTNS,OUTELNS,FSM_N,H_N,ET_N,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,JM,IMC,KBC)
    do K = 1,KB
        do I = 1,IM
            SBN_F(I,K,ITLEV) = OUTNS(I,K)
        enddo
    enddo

    write(*,*)'TESTBC-NORTH'
    write(*,*)'VBN,UBN,TBN,VABN,ELN'
    do i=1,im
        write(*,*)i,VBN_F(I,1,ITLEV),UBN_F(I,1,ITLEV),TBN_F(I,1,ITLEV), &
        VABN_F(I,ITLEV),ELN_F(I,ITLEV)
    enddo
    return
40 continue

!---south boundary
    call VERT_N_V(V_S,OUTNS,DVM_S,H_S,ET_S,ZZC,ZZ,ALON, &
    ALAT,H,ET,DVM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,2,IMC,KBC)
    do K = 1,KB
        do I = 1,IM
            VBS_F(I,K,ITLEV) = OUTNS(I,K)
        enddo
    enddo
    call VERT_N_U(U_S,OUTNS,DUM_S,H_S,ET_S,ZZC,ZZ,ALON, &
    ALAT,H,ET,DUM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,1,IMC,KBC)
    do K = 1,KB
        do I = 1,IM
            UBS_F(I,K,ITLEV) = OUTNS(I,K)
        enddo
    enddo
    call VERT_N_TS(T_S,OUTNS,OUTELNS,FSM_S,H_S,ET_S,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,1,IMC,KBC)
    do K = 1,KB
        do I = 1,IM
            TBS_F(I,K,ITLEV) = OUTNS(I,K)
        enddo
    enddo
    do I = 1,IM
        ELS_F(I,ITLEV) = OUTELNS(I)
    enddo
    call VERT_N_TS(S_S,OUTNS,OUTELNS,FSM_S,H_S,ET_S,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,1,IMC,KBC)
    do K = 1,KB
        do I = 1,IM
            SBS_F(I,K,ITLEV) = OUTNS(I,K)
        enddo
    enddo
    write(*,*)'TESTBC-SOUTH'
    write(*,*)'VBS,UBS,TBS,VABS,ELS'
    do i=1,im
        write(*,*)i,VBS_F(I,1,ITLEV),UBS_F(I,1,ITLEV),TBS_F(I,1,ITLEV), &
        VABS_F(I,ITLEV),ELS_F(I,ITLEV)
    enddo
    return
60 continue

!---east boundary
    call VERT_E_V(V_E,OUTEW,DVM_E,H_E,ET_E,ZZC,ZZ,ALON, &
    ALAT,H,ET,DVM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,IM,JMC,KBC)
    do K = 1,KB
        do J = 1,JM
            VBE_F(J,K,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    call VERT_E_U(U_E,OUTEW,DUM_E,H_E,ET_E,ZZC,ZZ,ALON, &
    ALAT,H,ET,DUM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,IM,JMC,KBC)
    do K = 1,KB
        do J = 1,JM
            UBE_F(J,K,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    call VERT_E_TS(T_E,OUTEW,OUTELEW,FSM_E,H_E,ET_E,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,IM,JMC,KBC)
    do K = 1,KB
        do J = 1,JM
            TBE_F(J,K,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    do J = 1,JM
        ELE_F(J,ITLEV) = OUTELEW(J)
    enddo
    call VERT_E_TS(S_E,OUTEW,OUTELEW,FSM_E,H_E,ET_E,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,IM,JMC,KBC)
    do K = 1,KB
        do J = 1,JM
            SBE_F(J,K,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    write(*,*)'TESTBC-EAST'
    write(*,*)'VBE,UBE,TBE,UABE,ELE'
    do J=1,Jm
        write(*,*)J,VBE_F(J,1,ITLEV),UBE_F(J,1,ITLEV),TBE_F(J,1,ITLEV), &
        VABE_F(J,ITLEV),ELE_F(J,ITLEV)
    enddo
    return
50 continue

! ---- west boundary
    call VERT_E_U(U_W,OUTEW,DUM_W,H_W,ET_W,ZZC,ZZ,ALON, &
    ALAT,H,ET,DUM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,2,JMC,KBC)
    do K = 1,KB
        do J = 1,JM
            UBW_F(J,K,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    call VERT_E_V(V_W,OUTEW,DVM_W,H_W,ET_W,ZZC,ZZ,ALON, &
    ALAT,H,ET,DVM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,1,JMC,KBC)
    do K = 1,KB
        do J = 1,JM
            VBW_F(J,K,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    call VERT_E_TS(T_W,OUTEW,OUTELEW,FSM_W,H_W,ET_W,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,1,JMC,KBC)
    do K = 1,KB
        do J = 1,JM
            TBW_F(J,K,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    do J = 1,JM
        ELW_F(J,ITLEV) = OUTELEW(J)
    enddo
    call VERT_E_TS(S_W,OUTEW,OUTELEW,FSM_W,H_W,ET_W,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,1,JMC,KBC)
    do K = 1,KB
        do J = 1,JM
            SBW_F(J,K,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    write(*,*)'TESTBC-WEST'
    write(*,*)'VBW,UBW,TBW,UABW,ELW'
    do J=1,Jm
        write(*,*)J,VBW_F(J,1,ITLEV),UBW_F(J,1,ITLEV),TBW_F(J,1,ITLEV), &
        VABW_F(J,ITLEV),ELW_F(J,ITLEV)
    enddo
    return
end subroutine SPATIAL_INTERP_BOUND










subroutine VERT_N_V(AUX,AUX_OUT,DMC,HC,ETC,ZZC,ZZ,ALON, &
    ALAT,H,ET,DMF,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,JR,IMC,KBC)
!! ??
    parameter (MB = 40)
    dimension AUX(IMC,2,MB),DMC(IMC,2),HC(IMC,7),ETC(IMC,7)
    dimension ZZC(MB),ZZ(KB)
    dimension DEPTHC1(MB),DEPTHC2(MB),DEPTHC3(MB),DEPTHC4(MB)
    dimension AUX1(MB),AUX2(MB),AUX3(MB),AUX4(MB)
    dimension DMF(IM,JM),H(IM,JM),ET(IM,JM),ALON(IM,JM),ALAT(IM,JM)
    dimension AUX_OUT(IM,KB)
    logical :: STOP_MODEL
    COMMON/INICHECK/STOP_MODEL

!    open(77,file='sbound_topo')
    RESY_F = ALAT(1,2) - ALAT(1,1)
    do 200 I = 1,IM
        if (DMF(I,JR) /= 0.) then
            X = ALON(I,JR)
            Y = ALAT(I,JR) - RESY_F/2.
            II = (X-ALONC)/RESXC + 1
        !---correct JJ KTS
            JJ = (Y-ALATC+RESYC/2.)/RESYC + 1 +1
            X1 = ALONC + (II-1)*RESXC
            Y1 = ALATC -RESYC/2. + (JJ-1)*RESYC
            X2 = X1
            Y2 = Y1 + RESYC
            X3 = X1 + RESXC
            Y3 = Y1 + RESYC
            X4 = X3
            Y4 = Y1

            CON_ZERO = DMC(II,1)+DMC(II,2)+DMC(II+1,1)+DMC(II+1,2)
            if (CON_ZERO == 0.0) then
                STOP_MODEL = .TRUE.
                write(*,*) 'N/S BOUND.: ERROR IN V-POINT',I,'ROW:',JR
            endif
        !    if (i.eq.107) then
        !        print *,ii,x1,y1,x2,y2,x3,y3,x4,y4
        !        print *,AUX(II,1,1),AUX(II,2,1),AUX(II+1,2,1),AUX(II+1,1,1)
        !    end if
        !---bathymetry check
        !    print *,'MAKII:',II,HC(II,1),HC(II,2)
        !    VAL1 = 0.5*(HC(II,1)+HC(II,2))*DMC(II,1)
        !    VAL2 = 0.5*(HC(II,2)+HC(II,3))*DMC(II,2)
        !    VAL3 = 0.5*(HC(II+1,2)+HC(II+1,3))*DMC(II+1,2)
        !    VAL4 = 0.5*(HC(II+1,1)+HC(II+1,2))*DMC(II+1,1)
        !    call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
        !    write(77,*) i,val,h(i,jr)

            do 100 K = 1,KBC-1
                AUX1(K) = AUX(II,1,K)
                AUX2(K) = AUX(II,2,K)
                AUX3(K) = AUX(II+1,2,K)
                AUX4(K) = AUX(II+1,1,K)
                DEPTHC1(K) = &
                -0.5*(HC(II,2)+ETC(II,2)+HC(II,1)+ETC(II,1))*ZZC(K)
                DEPTHC2(K) = &
                -0.5*(HC(II,2)+ETC(II,2)+HC(II,3)+ETC(II,3))*ZZC(K)
                DEPTHC3(K) = &
                -0.5*(HC(II+1,2)+ETC(II+1,2)+HC(II+1,3)+ETC(II+1,3))*ZZC(K)
                DEPTHC4(K) = &
                -0.5*(HC(II+1,1)+ETC(II+1,1)+HC(II+1,2)+ETC(II+1,2))*ZZC(K)
            100 enddo

            do 150 K = 1,KB-1
                DEPTHF = -0.5*(H(I,JR)+ET(I,JR)+H(I,JR-1)+ET(I,JR-1))*ZZ(K)
                call INTERP_VERT(DEPTHC1,AUX1,KBC-1,DEPTHF,VAL1)
                call INTERP_VERT(DEPTHC2,AUX2,KBC-1,DEPTHF,VAL2)
                call INTERP_VERT(DEPTHC3,AUX3,KBC-1,DEPTHF,VAL3)
                call INTERP_VERT(DEPTHC4,AUX4,KBC-1,DEPTHF,VAL4)
                FF = (VAL1*DMC(II,1)+VAL2*DMC(II,2)+VAL3*DMC(II+1,2) + &
                VAL4*DMC(II+1,1))/(DMC(II,1)+DMC(II,2)+DMC(II+1,1)+DMC(II+1,2))
                VAL1 = -(DMC(II,1)-1.)*FF + DMC(II,1)*VAL1
                VAL2 = -(DMC(II,2)-1.)*FF + DMC(II,2)*VAL2
                VAL3 = -(DMC(II+1,2)-1.)*FF + DMC(II+1,2)*VAL3
                VAL4 = -(DMC(II+1,1)-1.)*FF + DMC(II+1,1)*VAL4
                call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
                AUX_OUT(I,K) = VAL
            150 enddo

            AUX_OUT(I,KB) = AUX_OUT(I,KB-1)
        endif
    200 enddo
!    close(77)
    return
end subroutine VERT_N_V
           





subroutine VERT_N_U(AUX,AUX_OUT,DMC,HC,ETC,ZZC,ZZ,ALON, &
    ALAT,H,ET,DMF,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,JR,IMC,KBC)
!! ??
    parameter (MB = 40)
    dimension AUX(IMC,2,MB),DMC(IMC,2),HC(IMC,7),ETC(IMC,7)
    dimension ZZC(MB),ZZ(KB)
    dimension DEPTHC1(MB),DEPTHC2(MB),DEPTHC3(MB),DEPTHC4(MB)
    dimension AUX1(MB),AUX2(MB),AUX3(MB),AUX4(MB)
    dimension DMF(IM,JM),H(IM,JM),ET(IM,JM),ALON(IM,JM),ALAT(IM,JM)
    dimension AUX_OUT(IM,KB)
    logical :: STOP_MODEL
    COMMON/INICHECK/STOP_MODEL

    RESX_F = ALON(2,1) - ALON(1,1)
    do 200 I = 1,IM
        if (DMF(I,JR) /= 0.) then
            X = ALON(I,JR) - RESX_F/2.
            Y = ALAT(I,JR)
            II = (X-ALONC+RESXC/2.)/RESXC + 1
            JJ = (Y-ALATC)/RESYC + 1
            X1 = ALONC -RESXC/2. + (II-1)*RESXC
            Y1 = ALATC + (JJ-1)*RESYC
            X2 = X1
            Y2 = Y1 + RESYC
            X3 = X1 + RESXC
            Y3 = Y1 + RESYC
            X4 = X3
            Y4 = Y1

#ifdef initial_check
            CON_ZERO = DMC(II,1)+DMC(II,2)+DMC(II+1,1)+DMC(II+1,2)
            if (CON_ZERO == 0.0) then
                STOP_MODEL = .TRUE.
                write(*,*) 'N/S BOUND.: ERROR IN U-POINT',I,'ROW:',JR
            endif
#endif

            do 100 K = 1,KBC-1
                AUX1(K) = AUX(II,1,K)
                AUX2(K) = AUX(II,2,K)
                AUX3(K) = AUX(II+1,2,K)
                AUX4(K) = AUX(II+1,1,K)
                DEPTHC1(K) = &
                -0.5*(HC(II,4)+ETC(II,4)+HC(II-1,4)+ETC(II-1,4))*ZZC(K)
                DEPTHC2(K) = &
                -0.5*(HC(II,5)+ETC(II,5)+HC(II-1,5)+ETC(II-1,5))*ZZC(K)
                DEPTHC3(K) = &
                -0.5*(HC(II,5)+ETC(II,5)+HC(II+1,5)+ETC(II+1,5))*ZZC(K)
                DEPTHC4(K) = &
                -0.5*(HC(II,4)+ETC(II,4)+HC(II+1,4)+ETC(II+1,4))*ZZC(K)
            100 enddo

            do 150 K = 1,KB-1
                DEPTHF = -0.5*(H(I,JR)+ET(I,JR)+H(I-1,JR)+ET(I-1,JR))*ZZ(K)
                call INTERP_VERT(DEPTHC1,AUX1,KBC-1,DEPTHF,VAL1)
                call INTERP_VERT(DEPTHC2,AUX2,KBC-1,DEPTHF,VAL2)
                call INTERP_VERT(DEPTHC3,AUX3,KBC-1,DEPTHF,VAL3)
                call INTERP_VERT(DEPTHC4,AUX4,KBC-1,DEPTHF,VAL4)
                FF = (VAL1*DMC(II,1)+VAL2*DMC(II,2)+VAL3*DMC(II+1,2) + &
                VAL4*DMC(II+1,1))/(DMC(II,1)+DMC(II,2)+DMC(II+1,1)+DMC(II+1,2))
                VAL1 = -(DMC(II,1)-1.)*FF + DMC(II,1)*VAL1
                VAL2 = -(DMC(II,2)-1.)*FF + DMC(II,2)*VAL2
                VAL3 = -(DMC(II+1,2)-1.)*FF + DMC(II+1,2)*VAL3
                VAL4 = -(DMC(II+1,1)-1.)*FF + DMC(II+1,1)*VAL4
                call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
                AUX_OUT(I,K) = VAL

            150 enddo
            AUX_OUT(I,KB) = AUX_OUT(I,KB-1)
        endif
    200 enddo
    return
end subroutine VERT_N_U







subroutine INTERP_VERT1(XX,AUX,N,X,VAL,FC)
!! Vertical interpolation ??
    dimension XX(N),AUX(N)

    FC = 1.
    JL=0
    JU=N+1
    10 if(JU-JL > 1)THEN
        JM=(JU+JL)/2
        if((XX(N) > XX(1)).EQV.(X > XX(JM)))THEN
            JL=JM
        ELSE
            JU=JM
        ENDIF
        goto 10
    ENDIF
    J=JL
!---extrapolate
    if (J == N) then
        FC = 0.0
        VAL = AUX(N)
        goto 100
    endif
    if (J == 0) then
        VAL = AUX(1)
        goto 100
    endif
!-----------------
    d1 = x - xx(j)
    dtot = xx(j+1)-xx(j)
    we1 = (dtot-d1)/dtot
    we2 = d1/dtot
    val = we1*aux(j) + we2*aux(j+1)
100 continue
    return
end subroutine INTERP_VERT1








subroutine INTERP_VERT(XX,AUX,N,X,VAL)
!! Vertical interpolation ?? 
    dimension XX(N),AUX(N)

    JL=0
    JU=N+1
    10 if(JU-JL > 1)THEN
        JM=(JU+JL)/2
        if((XX(N) > XX(1)).EQV.(X > XX(JM)))then
            JL=JM
        else
            JU=JM
        endif
        goto 10
    endif
    J=JL
!---extrapolate
    if (J == N) then
        VAL = AUX(N)
        goto 100
    endif
    if (J == 0) then
        VAL = AUX(1)
        goto 100
    endif
!--------------------
    d1 = x - xx(j)
    dtot = xx(j+1)-xx(j)
    we1 = (dtot-d1)/dtot
    we2 = d1/dtot
    val = we1*aux(j) + we2*aux(j+1)
100 continue
    return
end subroutine INTERP_VERT




!------------------------------------------



subroutine VERT_E_U(AUX,AUX_OUT,DMC,HC,ETC,ZZC,ZZ,ALON, &
    ALAT,H,ET,DMF,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,IR,JMC,KBC)
!! ??
    parameter (MB = 40)
    dimension AUX(2,JMC,MB),DMC(2,JMC),HC(7,JMC),ETC(7,JMC)
    dimension ZZC(MB),ZZ(KB)
    dimension DEPTHC1(MB),DEPTHC2(MB),DEPTHC3(MB),DEPTHC4(MB)
    dimension AUX1(MB),AUX2(MB),AUX3(MB),AUX4(MB)
    dimension DMF(IM,JM),H(IM,JM),ET(IM,JM),ALON(IM,JM),ALAT(IM,JM)
    dimension AUX_OUT(JM,KB)
    logical :: STOP_MODEL
    COMMON/INICHECK/STOP_MODEL

!    open(77,file='ebound_topo')
    do K = 1,KB
        do J = 1,JM
            AUX_OUT(J,K) = 0.0
        enddo
    enddo

    RESX_F = ALON(2,1) - ALON(1,1)
    do 200 J = 1,JM
        if (DMF(IR,J) /= 0.) then
            X = ALON(IR,J) - RESX_F/2.
            Y = ALAT(IR,J)
            II = (X-ALONC+RESXC/2.)/RESXC + 1
            JJ = (Y-ALATC)/RESYC + 1
            X1 = ALONC -RESXC/2. + (II-1)*RESXC
            Y1 = ALATC  + (JJ-1)*RESYC
            X2 = X1
            Y2 = Y1 + RESYC
            X3 = X1 + RESXC
            Y3 = Y1 + RESYC
            X4 = X3
            Y4 = Y1

#ifdef initial_check
            CON_ZERO = DMC(1,JJ)+DMC(1,JJ+1)+DMC(2,JJ+1)+DMC(2,JJ)
            if (CON_ZERO == 0.0) then
                STOP_MODEL = .TRUE.
                write(*,*) 'E/W BOUND.: ERROR IN U-POINT',J,'COL:',IR
            endif
#endif

        !---bathymetry check
        !    VAL1 = 0.5*(HC(1,JJ)+HC(2,JJ))*DMC(1,JJ)
        !    VAL2 = 0.5*(HC(1,JJ+1)+HC(2,JJ+1))*DMC(1,JJ+1)
        !    VAL3 = 0.5*(HC(2,JJ+1)+HC(3,JJ+1))*DMC(2,JJ+1)
        !    VAL4 = 0.5*(HC(2,JJ)+HC(3,JJ))*DMC(2,JJ)
        !    call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
        !    write(77,*) j,val,h(ir,j)
        !    H(IR,J) = VAL
        !    if (H(IR,J).LE.1.) then
        !        H(IR,J) = 1.
        !        DMF(IR,J) = 0.0
        !    endif
        !    print *,'BATH:',H(IR,J)
        !    goto 200
        !    H(IR-1,J) = H(IR,J)
        !    if (H(IR,J).EQ.1.) goto 200

            do 100 K = 1,KBC-1
                AUX1(K) = AUX(1,JJ,K)
                AUX2(K) = AUX(1,JJ+1,K)
                AUX3(K) = AUX(2,JJ+1,K)
                AUX4(K) = AUX(2,JJ,K)
                DEPTHC1(K) = &
                -0.5*(HC(2,JJ)+ETC(2,JJ)+HC(1,JJ)+ETC(1,JJ))*ZZC(K)
                DEPTHC2(K) = &
                -0.5*(HC(2,JJ+1)+ETC(2,JJ+1)+HC(1,JJ+1)+ETC(1,JJ+1))*ZZC(K)
                DEPTHC3(K) = &
                -0.5*(HC(2,JJ+1)+ETC(2,JJ+1)+HC(3,JJ+1)+ETC(3,JJ+1))*ZZC(K)
                DEPTHC4(K) = &
                -0.5*(HC(2,JJ)+ETC(2,JJ)+HC(3,JJ)+ETC(3,JJ))*ZZC(K)
            100 enddo

            do 150 K = 1,KB-1
                DEPTHF = -0.5*(H(IR,J)+ET(IR,J)+H(IR-1,J)+ET(IR-1,J))*ZZ(K)
                call INTERP_VERT(DEPTHC1,AUX1,KBC-1,DEPTHF,VAL1)
                call INTERP_VERT(DEPTHC2,AUX2,KBC-1,DEPTHF,VAL2)
                call INTERP_VERT(DEPTHC3,AUX3,KBC-1,DEPTHF,VAL3)
                call INTERP_VERT(DEPTHC4,AUX4,KBC-1,DEPTHF,VAL4)
                FF = (VAL1*DMC(1,JJ)+VAL2*DMC(1,JJ+1)+VAL3*DMC(2,JJ+1) + &
                VAL4*DMC(2,JJ))/(DMC(1,JJ)+DMC(1,JJ+1)+DMC(2,JJ+1)+DMC(2,JJ))
                VAL1 = -(DMC(1,JJ)-1.)*FF + DMC(1,JJ)*VAL1
                VAL2 = -(DMC(1,JJ+1)-1.)*FF + DMC(1,JJ+1)*VAL2
                VAL3 = -(DMC(2,JJ+1)-1.)*FF + DMC(2,JJ+1)*VAL3
                VAL4 = -(DMC(2,JJ)-1.)*FF + DMC(2,JJ)*VAL4
                call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
                AUX_OUT(J,K) = VAL * DMF(IR,J)
            150 enddo

            AUX_OUT(J,KB) = AUX_OUT(J,KB-1)
        endif
    200 enddo
    return
end subroutine VERT_E_U








subroutine VERT_E_V(AUX,AUX_OUT,DMC,HC,ETC,ZZC,ZZ,ALON, &
    ALAT,H,ET,DMF,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,IR,JMC,KBC)
!! ??
    parameter (MB = 40)
    dimension AUX(2,JMC,MB),DMC(2,JMC),HC(7,JMC),ETC(7,JMC)
    dimension ZZC(MB),ZZ(KB)
    dimension DEPTHC1(MB),DEPTHC2(MB),DEPTHC3(MB),DEPTHC4(MB)
    dimension AUX1(MB),AUX2(MB),AUX3(MB),AUX4(MB)
    dimension DMF(IM,JM),H(IM,JM),ET(IM,JM),ALON(IM,JM),ALAT(IM,JM)
    dimension AUX_OUT(JM,KB)
    logical :: STOP_MODEL
    COMMON/INICHECK/STOP_MODEL

    RESY_F = ALAT(1,2) - ALAT(1,1)
    do 200 J = 1,JM
        if (DMF(IR,J) /= 0.) then
            X = ALON(IR,J)
            Y = ALAT(IR,J) - RESY_F/2.
            II = (X-ALONC)/RESXC + 1
            JJ = (Y-ALATC+RESYC/2.)/RESYC + 1
            X1 = ALONC + (II-1)*RESXC
            Y1 = ALATC -RESYC/2. + (JJ-1)*RESYC
            X2 = X1
            Y2 = Y1 + RESYC
            X3 = X1 + RESXC
            Y3 = Y1 + RESYC
            X4 = X3
            Y4 = Y1

            write(*,*)x,y,ii,jj,DMC(1,jj)
            CON_ZERO = DMC(1,JJ)+DMC(1,JJ+1)+DMC(2,JJ+1)+DMC(2,JJ)
            if (CON_ZERO == 0.0) then
                STOP_MODEL = .TRUE.
                write(*,*) 'E/W BOUND.: ERROR IN V-POINT',J,'COL:',IR
            endif
            do 100 K = 1,KBC-1
                AUX1(K) = AUX(1,JJ,K)
                AUX2(K) = AUX(1,JJ+1,K)
                AUX3(K) = AUX(2,JJ+1,K)
                AUX4(K) = AUX(2,JJ,K)

            !---special treatment for ALERMO model nested with MED model
            !    AUX3(K) = AUX2(K)
            !    AUX4(K) = AUX1(K)

                DEPTHC1(K) = &
                -0.5*(HC(4,JJ)+ETC(4,JJ)+HC(4,JJ-1)+ETC(4,JJ-1))*ZZC(K)
                DEPTHC2(K) = &
                -0.5*(HC(4,JJ)+ETC(4,JJ)+HC(4,JJ+1)+ETC(4,JJ+1))*ZZC(K)
                DEPTHC3(K) = &
                -0.5*(HC(5,JJ)+ETC(5,JJ)+HC(5,JJ+1)+ETC(5,JJ+1))*ZZC(K)
                DEPTHC4(K) = &
                -0.5*(HC(5,JJ)+ETC(5,JJ)+HC(5,JJ-1)+ETC(5,JJ-1))*ZZC(K)

            !---special treatment for ALERMO model nested with MED model
            !    DEPTHC3(K) = DEPTHC2(K)
            !    DEPTHC4(K) = DEPTHC1(K)
            100 enddo

            do 150 K = 1,KB-1
                DEPTHF = -0.5*(H(IR,J)+ET(IR,J)+H(IR,J-1)+ET(IR,J-1))*ZZ(K)
                call INTERP_VERT(DEPTHC1,AUX1,KBC-1,DEPTHF,VAL1)
                call INTERP_VERT(DEPTHC2,AUX2,KBC-1,DEPTHF,VAL2)
                call INTERP_VERT(DEPTHC3,AUX3,KBC-1,DEPTHF,VAL3)
                call INTERP_VERT(DEPTHC4,AUX4,KBC-1,DEPTHF,VAL4)
                FF = (VAL1*DMC(1,JJ)+VAL2*DMC(1,JJ+1)+VAL3*DMC(2,JJ+1) + &
                VAL4*DMC(2,JJ))/(DMC(1,JJ)+DMC(1,JJ+1)+DMC(2,JJ+1)+DMC(2,JJ))
                VAL1 = -(DMC(1,JJ)-1.)*FF + DMC(1,JJ)*VAL1
                VAL2 = -(DMC(1,JJ+1)-1.)*FF + DMC(1,JJ+1)*VAL2
                VAL3 = -(DMC(2,JJ+1)-1.)*FF + DMC(2,JJ+1)*VAL3
                VAL4 = -(DMC(2,JJ)-1.)*FF + DMC(2,JJ)*VAL4
                call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
                AUX_OUT(J,K) = VAL
            150 enddo
            AUX_OUT(J,KB) = AUX_OUT(J,KB-1)
        endif
    200 enddo
    return
end subroutine VERT_E_V








subroutine VERT_E_TS(AUX,AUX_OUT,ELEV_OUT,DMC,HC,ETC,ZZC,ZZ, &
    ALON,ALAT,H,ET,DMF,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,IR,JMC,KBC)
!! ??
    parameter (MB = 40)
    dimension AUX(2,JMC,MB),DMC(2,JMC),HC(7,JMC),ETC(7,JMC)
    dimension ZZC(MB),ZZ(KB)
    dimension DEPTHC1(MB),DEPTHC2(MB),DEPTHC3(MB),DEPTHC4(MB)
    dimension AUX1(MB),AUX2(MB),AUX3(MB),AUX4(MB)
    dimension DMF(IM,JM),H(IM,JM),ET(IM,JM),ALON(IM,JM),ALAT(IM,JM)
    dimension AUX_OUT(JM,KB),ELEV_OUT(JM)
    logical :: STOP_MODEL
    COMMON/INICHECK/STOP_MODEL

    RESX_F = ALON(2,1) - ALON(1,1)
    do 200 J = 1,JM
        if (DMF(IR,J) /= 0.) then
            X = ALON(IR,J)
            Y = ALAT(IR,J)
            II = (X-ALONC)/RESXC + 1
            JJ = (Y-ALATC)/RESYC + 1
            X1 = ALONC + (II-1)*RESXC
            Y1 = ALATC  + (JJ-1)*RESYC
            X2 = X1
            Y2 = Y1 + RESYC
            X3 = X1 + RESXC
            Y3 = Y1 + RESYC
            X4 = X3
            Y4 = Y1

#ifdef initial_check
            CON_ZERO = DMC(1,JJ)+DMC(1,JJ+1)+DMC(2,JJ+1)+DMC(2,JJ)
            if (CON_ZERO == 0.0) then
                STOP_MODEL = .TRUE.
                write(*,*) 'E/W BOUND.: ERROR IN TS-POINT',J,'COL:',IR
            endif
#endif
            do 100 K = 1,KBC-1
                AUX1(K) = AUX(1,JJ,K)
                AUX2(K) = AUX(1,JJ+1,K)
                AUX3(K) = AUX(2,JJ+1,K)
                AUX4(K) = AUX(2,JJ,K)
                DEPTHC1(K) = &
                -1.0*(HC(6,JJ)+ETC(6,JJ))*ZZC(K)
                DEPTHC2(K) = &
                -1.0*(HC(6,JJ+1)+ETC(6,JJ+1))*ZZC(K)
                DEPTHC3(K) = &
                -1.0*(HC(7,JJ+1)+ETC(7,JJ+1))*ZZC(K)
                DEPTHC4(K) = &
                -1.0*(HC(7,JJ)+ETC(7,JJ))*ZZC(K)
            100 enddo

            do 150 K = 1,KB-1
                DEPTHF = -1.0*(H(IR,J)+ET(IR,J))*ZZ(K)
                call INTERP_VERT(DEPTHC1,AUX1,KBC-1,DEPTHF,VAL1)
                call INTERP_VERT(DEPTHC2,AUX2,KBC-1,DEPTHF,VAL2)
                call INTERP_VERT(DEPTHC3,AUX3,KBC-1,DEPTHF,VAL3)
                call INTERP_VERT(DEPTHC4,AUX4,KBC-1,DEPTHF,VAL4)
                FF = (VAL1*DMC(1,JJ)+VAL2*DMC(1,JJ+1)+VAL3*DMC(2,JJ+1) + &
                VAL4*DMC(2,JJ))/(DMC(1,JJ)+DMC(1,JJ+1)+DMC(2,JJ+1)+DMC(2,JJ))
                VAL1 = -(DMC(1,JJ)-1.)*FF + DMC(1,JJ)*VAL1
                VAL2 = -(DMC(1,JJ+1)-1.)*FF + DMC(1,JJ+1)*VAL2
                VAL3 = -(DMC(2,JJ+1)-1.)*FF + DMC(2,JJ+1)*VAL3
                VAL4 = -(DMC(2,JJ)-1.)*FF + DMC(2,JJ)*VAL4
                call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
                AUX_OUT(J,K) = VAL
            150 enddo

        !    write(*,*)'TEST',x,y,ii,jj,val1,val2,val3,val4,val, &
        !       DMC(1,JJ)+DMC(1,JJ+1)+DMC(2,JJ+1)+DMC(2,JJ)

            AUX_OUT(J,KB) = AUX_OUT(J,KB-1)
            VAL1 = ETC(6,JJ)
            VAL2 = ETC(6,JJ+1)
            VAL3 = ETC(7,JJ+1)
            VAL4 = ETC(7,JJ)
            FF = (VAL1*DMC(1,JJ)+VAL2*DMC(1,JJ+1)+VAL3*DMC(2,JJ+1) + &
            VAL4*DMC(2,JJ))/(DMC(1,JJ)+DMC(1,JJ+1)+DMC(2,JJ+1)+DMC(2,JJ))
            VAL1 = -(DMC(1,JJ)-1.)*FF + DMC(1,JJ)*VAL1
            VAL2 = -(DMC(1,JJ+1)-1.)*FF + DMC(1,JJ+1)*VAL2
            VAL3 = -(DMC(2,JJ+1)-1.)*FF + DMC(2,JJ+1)*VAL3
            VAL4 = -(DMC(2,JJ)-1.)*FF + DMC(2,JJ)*VAL4
            call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
            ELEV_OUT(J) = VAL
        endif
    200 enddo
    return
end subroutine VERT_E_TS






subroutine VERT_N_TS(AUX,AUX_OUT,ELEV_OUT,DMC,HC,ETC,ZZC,ZZ, &
    ALON,ALAT,H,ET,DMF,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,JR,IMC,KBC)
!! ??
    parameter (MB = 40)
    dimension AUX(IMC,2,MB),DMC(IMC,2),HC(IMC,7),ETC(IMC,7)
    dimension ZZC(MB),ZZ(KB)
    dimension DEPTHC1(MB),DEPTHC2(MB),DEPTHC3(MB),DEPTHC4(MB)
    dimension AUX1(MB),AUX2(MB),AUX3(MB),AUX4(MB)
    dimension DMF(IM,JM),H(IM,JM),ET(IM,JM),ALON(IM,JM),ALAT(IM,JM)
    dimension AUX_OUT(IM,KB),ELEV_OUT(IM)
    logical :: STOP_MODEL
    COMMON/INICHECK/STOP_MODEL

    RESX_F = ALON(2,1) - ALON(1,1)
    do 200 I = 1,IM
        if (DMF(I,JR) /= 0.) then
            X = ALON(I,JR)
            Y = ALAT(I,JR)
            II = (X-ALONC)/RESXC + 1
            JJ = (Y-ALATC)/RESYC + 1
            X1 = ALONC  + (II-1)*RESXC
            Y1 = ALATC + (JJ-1)*RESYC
            X2 = X1
            Y2 = Y1 + RESYC
            X3 = X1 + RESXC
            Y3 = Y1 + RESYC
            X4 = X3
            Y4 = Y1

#ifdef initial_check
            CON_ZERO = DMC(II,1)+DMC(II,2)+DMC(II+1,1)+DMC(II+1,2)
            if (CON_ZERO == 0.0) then
                STOP_MODEL = .TRUE.
                write(*,*) 'N/S BOUND.: ERROR IN TS-POINT',I,'ROW:',JR
            endif
#endif
            do 100 K = 1,KBC-1
                AUX1(K) = AUX(II,1,K)
                AUX2(K) = AUX(II,2,K)
                AUX3(K) = AUX(II+1,2,K)
                AUX4(K) = AUX(II+1,1,K)
                DEPTHC1(K) = &
                -1.0*(HC(II,6)+ETC(II,6))*ZZC(K)
                DEPTHC2(K) = &
                -1.0*(HC(II,7)+ETC(II,7))*ZZC(K)
                DEPTHC3(K) = &
                -1.0*(HC(II+1,7)+ETC(II+1,7))*ZZC(K)
                DEPTHC4(K) = &
                -1.0*(HC(II+1,6)+ETC(II+1,6))*ZZC(K)
            100 enddo

            do 150 K = 1,KB-1
                DEPTHF = -1.0*(H(I,JR)+ET(I,JR))*ZZ(K)
                call INTERP_VERT(DEPTHC1,AUX1,KBC-1,DEPTHF,VAL1)
                call INTERP_VERT(DEPTHC2,AUX2,KBC-1,DEPTHF,VAL2)
                call INTERP_VERT(DEPTHC3,AUX3,KBC-1,DEPTHF,VAL3)
                call INTERP_VERT(DEPTHC4,AUX4,KBC-1,DEPTHF,VAL4)
                FF = (VAL1*DMC(II,1)+VAL2*DMC(II,2)+VAL3*DMC(II+1,2) + &
                VAL4*DMC(II+1,1))/(DMC(II,1)+DMC(II,2)+DMC(II+1,1)+DMC(II+1,2))
                VAL1 = -(DMC(II,1)-1.)*FF + DMC(II,1)*VAL1
                VAL2 = -(DMC(II,2)-1.)*FF + DMC(II,2)*VAL2
                VAL3 = -(DMC(II+1,2)-1.)*FF + DMC(II+1,2)*VAL3
                VAL4 = -(DMC(II+1,1)-1.)*FF + DMC(II+1,1)*VAL4
                call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
                AUX_OUT(I,K) = VAL
            150 enddo
            AUX_OUT(I,KB) = AUX_OUT(I,KB-1)

        !---free surface elevation
            VAL1 = ETC(II,6)
            VAL2 = ETC(II,7)
            VAL3 = ETC(II+1,7)
            VAL4 = ETC(II+1,6)
            FF = (VAL1*DMC(II,1)+VAL2*DMC(II,2)+VAL3*DMC(II+1,2) + &
            VAL4*DMC(II+1,1))/(DMC(II,1)+DMC(II,2)+DMC(II+1,1)+DMC(II+1,2))
            VAL1 = -(DMC(II,1)-1.)*FF + DMC(II,1)*VAL1
            VAL2 = -(DMC(II,2)-1.)*FF + DMC(II,2)*VAL2
            VAL3 = -(DMC(II+1,2)-1.)*FF + DMC(II+1,2)*VAL3
            VAL4 = -(DMC(II+1,1)-1.)*FF + DMC(II+1,1)*VAL4
            call BLINT(X1,X2,X3,X4,Y1,Y2,Y3,Y4,VAL1,VAL2,VAL3,VAL4,X,Y,VAL)
            ELEV_OUT(I) = VAL
        endif
    200 enddo
    return
end subroutine VERT_N_TS






subroutine READ_SECTION_ECO(IBOUND,ITLEV,N)
!! ??
    include 'grid.h'
    include 'fine.h'

    goto (30,40,50,60), IBOUND

30 continue
    read(IN_UNIT_NEST_ECOMED) &
    ((FBIO_N(I,1,K),I=ISTART,IEND+1),K=1,KBC), &
    ((FBIO_N(I,2,K),I=ISTART,IEND+1),K=1,KBC)
    call SPATIAL_INTERP_BOUND_ECO(IBOUND,ITLEV,N)
    return
40 continue
    read(IN_UNIT_NEST_ECOMED) &
    ((FBIO_S(I,1,K),I=ISTART,IEND+1),K=1,KBC), &
    ((FBIO_S(I,2,K),I=ISTART,IEND+1),K=1,KBC)
    write(*,*)'READ-COARSE'
    do i=ISTART,IEND+1
        write(*,*)FBIO_S(I,1,1)
    enddo
    call SPATIAL_INTERP_BOUND_ECO(IBOUND,ITLEV,N)
    return
50 continue
    read(IN_UNIT_NEST_ECOMED) &
    ((FBIO_W(1,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((FBIO_W(2,J,K),J=JSTART,JEND+1),K=1,KBC)
!    write(*,*)'READBC',n,JSTART,JEND+1
!    do j=JSTART,JEND+1
!        write(*,*)j,FBIO_W(1,j,1)
!    enddo
    call SPATIAL_INTERP_BOUND_ECO(IBOUND,ITLEV,N)
    return

60 continue
    read(IN_UNIT_NEST_ECOMED) &
    ((FBIO_E(1,J,K),J=JSTART,JEND+1),K=1,KBC), &
    ((FBIO_E(2,J,K),J=JSTART,JEND+1),K=1,KBC)
    call SPATIAL_INTERP_BOUND_ECO(IBOUND,ITLEV,N)
    return
end subroutine READ_SECTION_ECO






subroutine SPATIAL_INTERP_BOUND_ECO(IBOUND,ITLEV,N)
!! ??
    include 'grid.h'
    include 'fine.h'
    dimension OUTNS(IM,KB),OUTEW(JM,KB), &
    OUTELNS(IM),OUTELEW(JM)

    goto (30,40,50,60), IBOUND
30 continue
    call VERT_N_TS(FBIO_N,OUTNS,OUTELNS,FSM_N,H_N,ET_N,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,JM,IMC,KBC)
    do K = 1,KB-1
        do I = 1,IM
            FBIO_N_F(I,K,N,ITLEV) = OUTNS(I,K)
        enddo
    enddo
    return
40 continue
    call VERT_N_TS(FBIO_S,OUTNS,OUTELNS,FSM_S,H_S,ET_S,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,1,IMC,KBC)
    do K = 1,KB-1
        do I = 1,IM
            FBIO_S_F(I,K,N,ITLEV) = OUTNS(I,K)
        enddo
    enddo
    do i=1,im
        write(*,*)'READBC-FINE',N,FBIO_S_F(i,1,N,ITLEV)
    enddo
    return
50 continue
    call VERT_E_TS(FBIO_W,OUTEW,OUTELEW,FSM_W,H_W,ET_W,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,1,JMC,KBC)
    do K = 1,KB-1
        do J = 1,JM
            FBIO_W_F(J,K,N,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    write(*,*)'READBC-FINE',N,FBIO_W_F(10,1,N,ITLEV)
!    do j=1,JM
!        write(*,*)j,FBIO_W_F(j,1,N,ITLEV)
!    enddo
    return

60 continue
    call VERT_E_TS(FBIO_E,OUTEW,OUTELEW,FSM_E,H_E,ET_E,ZZC,ZZ, &
    ALON,ALAT,H,ET,FSM,ALONC,ALATC,RESXC,RESYC,IM,JM,KB,IM,JMC,KBC)
    do K = 1,KB-1
        do J = 1,JM
            FBIO_E_F(J,K,N,ITLEV) = OUTEW(J,K)
        enddo
    enddo
    return
end subroutine SPATIAL_INTERP_BOUND_ECO





subroutine BLINT(x1,x2,x3,x4,y1,y2,y3,y4,f1,f2,f3,f4, x,y,f)
!!  Bilinear interpolation subroutine.
!!  (Xi,Yi,fi) = data grid & values surounding model point (x,y)
!!  f = interpolated value at the model grid point.
    a1=x1-x2+x3-x4
    a2=-x1+x4
    a3=-x1+x2
    a4=x1-x
    b1=y1-y2+y3-y4
    b2=-y1+y4
    b3=-y1+y2
    b4=y1-y
    A=a3*b1-a1*b3
    B=b2*a3+b1*a4-a1*b4-a2*b3
    C=-a2*b4+a4*b2
    if(abs(C) < 0.001)then
        t=0.
        go to 10
    endif
    if(ABS(A) > 0.002*ABS(B**2/C)) then
        t=(-B-sqrt(B*B-4.*A*C))/(2.*A)
    else
        t=C/ABS(B)
    endif
10 continue
    A=a2*b1-a1*b2
    B=b3*a2+b1*a4-a1*b4-a3*b2
    C=-a3*b4+a4*b3
    if(abs(C) < 0.001)then
        s=0.
        go to 20
    endif
    if(ABS(A) > 0.002*ABS(B**2/C)) then
        s=(-B+sqrt(B*B-4.*A*C))/(2.*A)
    else
        s=-C/ABS(B)
    endif
20 continue
    f=f1*(1.-t)*(1.-s)+f2*t*(1.-s)+f3*s*t+f4*(1.-t)*s
    return
end subroutine BLINT







subroutine minmax(aux,fsm,im,jm,xmin,xmax)
!! ??
    dimension aux(im,jm),fsm(im,jm)
    xmin = 1.e9
    xmax = -1.e9
    do i = 1,im
        do j = 1,jm
            if (fsm(i,j) /= 0.) then
                if (aux(i,j) < xmin) xmin = aux(i,j)
                if (aux(i,j) > xmax) xmax = aux(i,j)
            end if
        end do
    end do
    return
end subroutine minmax
