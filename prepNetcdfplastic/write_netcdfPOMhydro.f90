program write_netcdf_hydro
!! This program reads INIT.DAT and writes netcdf hydrology data ??
    use poseidon_common_subroutines,only:PRXY,PRXYZ,findtime0
    include "netcdf.inc"
    include 'grid.h'
    include 'coarse.h'
    include 'sesame_params.h'
    parameter (nout=24./TIMENEST+1)
    integer :: ncid,status
    integer :: time_varid,wubot_varid,wvbot_varid,aam2d_varid,ua_varid, &
    uab_varid,va_varid,vab_varid,el_varid,elb_varid,et_varid, &
    etb_varid,egb_varid,utb_varid,vtb_varid,u_varid,ub_varid, &
    w_varid,v_varid,vb_varid,t_varid,tb_varid,s_varid, &
    sb_varid,rho_varid,adx2d_varid,ady2d_varid,advua_varid, &
    advva_varid,km_varid,kh_varid,kq_varid,l_varid,q2_varid, &
    q2b_varid,aam_varid,q2l_varid,q2lb_varid
    integer :: vdims(3)
    integer :: start(3),edge(3)
    integer :: i,j,k
    character date_start*12
    real :: VAB(IM,JM),EL(IM,JM),ELB(IM,JM), &
    ETB(IM,JM),EGB(IM,JM),UTB(IM,JM),VTB(IM,JM), &
    UB(IM,JM,KB),W(IM,JM,KB),VB(IM,JM,KB), &
    TB(IM,JM,KB),SB(IM,JM,KB), &
    ADVUU(IM,JM),ADVVV(IM,JM),ADVUA(IM,JM), &
    ADVVA(IM,JM),KM(IM,JM,KB),KH(IM,JM,KB),KQ(IM,JM,KB),L(IM,JM,KB), &
    Q2(IM,JM,KB),Q2B(IM,JM,KB),AAM(IM,JM,KB),Q2L(IM,JM,KB), &
    Q2LB(IM,JM,KB),WUBOT(IM,JM),WVBOT(IM,JM),AAM2D(IM,JM), &
    UAB(IM,JM), &
    UAI(IM,JM,1),VAI(IM,JM,1),ETI(IM,JM,1), &
    UI(IM,JM,KB,1),VI(IM,JM,KB,1),TI(IM,JM,KB,1),SI(IM,JM,KB,1)
    real :: u_f(im,jm,kb,nout), &
    v_f(im,jm,kb,nout), &
    w_f(im,jm,kb,nout), &
    t_f(im,jm,kb,nout), &
    s_f(im,jm,kb,nout),rho_f(im,jm,kb,nout), &
    aam_f(im,jm,kb,nout), &
    kh_f(im,jm,kb,nout), &
    el_f(im,jm,nout)
    parameter (MINCHK=-900)
    integer :: NCID1,NCID2,NCID3
    character CFILE*128,indf1*2,indf2*2,indf3*2,indf4*1,filename*20
    integer :: ldf1
    real ::  var(im,jm,kb)

!---test ecology
    open(14,file='../data/hydro.bin',form='unformatted')
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H,COR,ANG, &
    ART,ARU,ARV,FSM,DUM,DVM,T,S,TCLIM,SCLIM, &
    RRMEAN,TBWO,SBWO,TBEO,SBEO,TBSO,SBSO,TBNO,SBNO
    close(50)
!    call PRXY('TOPO',TIME,h,im,1,jm,1,1.E0)
    read(*,110) iday2,imo2,iyr2
    write(*,*)iday2,imo2,iyr2
    110 format(1X,i2,1X,i2,1X,i2)

    iyr=iyr2
    if(iyr2 <= 50)then
        iyr=iyr+2000
    else
        iyr=iyr+1900
    endif

    year=float(iyr)
    IHOUR = 18
    call findtime0(time0,year,ihour,iday2,imo2,iyr)

    write(indf1,'(i2.2)')iday2
    write(indf2,'(i2.2)')imo2
    write(indf3,'(i2.2)')iyr2

    filename='../out/pom.hydroibm.nc'
    status = NF_OPEN(filename,0, ncid)

    write(*,*)'OK',filename
!---get variables
    status=nf_inq_varid(ncid,'time',time_varid)
    status=nf_inq_varid(ncid,'elb',elb_varid)
    status=nf_inq_varid(ncid,'u',u_varid)
    status=nf_inq_varid(ncid,'v',v_varid)
    status=nf_inq_varid(ncid,'t',t_varid)
    status=nf_inq_varid(ncid,'s',s_varid)
    status=nf_inq_varid(ncid,'rho',rho_varid)
    status=nf_inq_varid(ncid,'kh',kh_varid)
    status=nf_get_var_real(ncid,elb_varid,el_f)
    status=nf_get_var_real(ncid,u_varid,u_f)
    status=nf_get_var_real(ncid,v_varid,v_f)
    status=nf_get_var_real(ncid,t_varid,t_f)
    status=nf_get_var_real(ncid,s_varid,s_f)
    status=nf_get_var_real(ncid,rho_varid,rho_f)
    status=nf_get_var_real(ncid,kh_varid,kh_f)
!    write(*,*)'TEST',u(50,100,1),t(50,100,1)
    status=nf_close(ncid)

!    do 10 iout=1,nout
    do 10 iout=1,1
        time=time0+(iout-1)*(TIMENEST/24)

        do j=1,jm
            do i=1,im
                et(i,j)=el_f(i,j,iout)*fsm(i,j)
                if(et(i,j) < -1)write(*,*)'ELEV',i,j,et(i,j)
                do k=1,kb-1
                    u(i,j,k)=u_f(i,j,k,iout)
                    v(i,j,k)=v_f(i,j,k,iout)
                    t(i,j,k)=t_f(i,j,k,iout)*fsm(i,j)
                    s(i,j,k)=s_f(i,j,k,iout)*fsm(i,j)
                    rho(i,j,k)=rho_f(i,j,k,iout)*fsm(i,j)
                    kh(i,j,k)=kh_f(i,j,k,iout)*fsm(i,j)
                    if(s(i,j,k) > 50.)write(*,*)'SAL',i,j,k,s(i,j,k)
                    if(t(i,j,k) < 0.)write(*,*)'TEM',i,j,k,t(i,j,k)
                enddo
            enddo
        enddo
!        write(*,*)'TEST',u(50,100,1),t(50,100,1),et(50,100),kh(50,100,2)
!        call PRXYZ('TOPO',TIME,t,im,1,jm,1,kb,1.E0)

    !---write hydro OUTPUT
        if(iout == 1)then
    !---write BCs
            IHOUR=18
            IMIN = 0
            ISEC = 0
            write(DATE_START,8002) IYR,IMO2,IDAY2,IHOUR,IMIN
            write(*,*)DATE_START
            write(*,*)IYR,IMO2,IDAY2,IHOUR,IMIN

            do NS = 1,NESTS
                call WRITE_NAME(1,FILE_NEST_OUT,DATE_START,NS)
                OPEN(OUT_UNIT_NEST(NS),FILE=FILE_NEST_OUT,FORM='UNFORMATTED') !the file here is an OUTB* file. It contains only Boundary Condition data.
                call FIND_INDICES_COARSE(NS)
                call WRITE_SECTION_MASK(NS)
            enddo

        endif

        8002 format(I4.2,4I2.2)

        !write data for BCs for later use in a nested model simulation.
        do NS = 1,NESTS
            write(OUT_UNIT_NEST(NS)) TIME
            if (NORTHBOUND_F(NS))  call WRITE_SECTION(1,NS)
            if (SOUTHBOUND_F(NS))  call WRITE_SECTION(2,NS)
            if (WESTBOUND_F(NS) )  call WRITE_SECTION(3,NS)
            if (EASTBOUND_F(NS) )  call WRITE_SECTION(4,NS)
        enddo

    !      if(iout.eq.nout)then
    !---Here we output the daily data.
        if(iout == 1)then
            open(30,file='OUTP'//indf1//indf2//indf3//'.18UTC', &  ! OUTP* file. All data of the field are outputed here.
            form='unformatted')

            do KREPEA=1,15
                write(30)
            enddo
            write(30) IM,JM,KB
            write(30) H,ALAT,ALON,DX,DY
            write(30) Z,ZZ
            write(30) TIME,ET,UA,VA,U,V,T,S,RHO
            close(30)

            do k=1,kb
                do j=1,jm
                    do i=1,im
                        if(fsm(i,j) == 1.)then
                        !        t(i,j,k)=t(i,j,k)+10.
                        !        s(i,j,k)=s(i,j,k)+35.
                        else
                            t(i,j,k)=-1.E+10
                            s(i,j,k)=-1.E+10
                            u(i,j,k)=-1.E+10
                            v(i,j,k)=-1.E+10
                            et(i,j)=-1.E+10
                        endif
                    enddo
                enddo
            enddo

            write(14)(et(i,1),i=1,im*jm)
            write(14)(u(i,1,1),i=1,im*jm)
            write(14)(v(i,1,1),i=1,im*jm)
            write(14)(t(i,1,1),i=1,im*jm)
            write(14)(s(i,1,1),i=1,im*jm)
        endif
    10 enddo
end PROGRAM





subroutine WRITE_SECTION(IBOUND,NS)
!! This subroutine writes the boundary conditions for a nested model. coarse.h provides the longitude and latitude, then the subroutine outputs these data lines along the BCs.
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
          
    do i=IISTART(NS),IIEND(NS)+1
        write(*,*)'WRITEBC-SOUTH',NS,i,T(I,JJSOUTH(NS),1)
    enddo
    return

50 continue
!---MAK----
!    utot = 0.0
!    do k = 1,kb-1
!        do j=8,jend+1
!            utot = utot + dy(iwestu,j)*0.5*(h(iwestu,j)+h(iwestu-1,j)+ &
!                  et8(iwestu,j)+et8(iwestu-1,j))*dz(k)*u8(iwestu,j,k)*dum(iwestu,j)
!        end do
!    end do
!    print *,'INDICES:',IWESTU,JSTART,JEND+1
!    utot1 = 0.0
!    do k = 1,kb-1
!        do j=8,jend+1
!            utot1 = utot1 + dy(iwestu+1,j)*0.5*(h(iwestu,j)+h(iwestu+1,j)+ &
!             et8(iwestu,j)+et8(iwestu+1,j))*dz(k)*u8(iwestu+1,j,k)*dum(iwestu+1,j)
!        end do
!    end do
!    print *,time,'TRANSP=',utot,utot1
!---MAK----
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
            
    do j=JJSTART(NS),JJEND(NS)+1
        write(*,*)'WRITEBC_ECO-WEST',NS,j,T(IIWEST(NS),J,1)
    enddo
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
!! Find the i j coordinates to output for BCs based on lon-lat.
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
!---SOUTH - NORTH BOUNDARIES INDEXES
!---SOUTH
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

!---NORTH
!---V - VELOCITY AT NORTH: JNORTHV ISTART-->IEND
!---U - VELOCITY AT NORTH: JNORTH ISTARTU-->IENDU
!---T,S AT NORTH: JNORTH    ISTART --> IEND
    JJNORTHV(NS) = &
    (LAT_NORTH_F(NS) -2./RESY_F(NS)- ALAT(1,1)+RESY/2.)/RESY + 1
    JJNORTH(NS) = (LAT_NORTH_F(NS) - ALAT(1,1))/RESY + 1
    IISTART(NS) = (LON_WEST_F(NS) - ALON(1,1))/RESX + 1
    IIEND(NS) = (LON_EAST_F(NS) - ALON(1,1))/RESX + 1

!---WEST - EAST BOUNDARIES INDEXES
!---WEST
!---U - VELOCITY AT WEST: IWESTU  JSTART-->JEND
!---V - VELOCITY AT WEST: IWEST JSTARTV --->JENDV
!---T,S AT WEST: IWEST JSTART--->JEND
    IIWESTU(NS) = &
    (LON_WEST_F(NS)+2./RESX_F(NS) - ALON(1,1)+RESX/2.)/RESX + 1
    IIWEST(NS) = (LON_WEST_F(NS) - ALON(1,1))/RESX + 1

!---EAST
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

    if (NORTHBOUND_F(NS)) THEN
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

    if (SOUTHBOUND_F(NS)) THEN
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

    if (WESTBOUND_F(NS)) THEN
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

    if (EASTBOUND_F(NS)) THEN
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






subroutine WRITE_NAME(IND,FILE_NEST,CDATE,NS)
!! ??
    character FILE_NEST*19
    character(12) :: CDATE
    if (IND == 1) THEN
        write(FILE_NEST,'(4x,I2.2)') NS
        FILE_NEST(1:4)='OUTB'
        FILE_NEST(7:19)='_'//CDATE(1:12)
    endif
    if (IND == 2) FILE_NEST='INPUT_OP_BOUNDARIES'
    return
end subroutine WRITE_NAME







subroutine WRITE_SECTION_ECO(IBOUND,NS)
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
    write(OUT_UNIT_NEST_ECO(NS)) &
    ((FBIO(I,JJNORTH(NS),K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((FBIO(I,JJNORTH(NS)+1,K),I=IISTART(NS),IIEND(NS)+1),K=1,KB)
    return

40 continue
    write(OUT_UNIT_NEST_ECO(NS)) &
    ((FBIO(I,JJSOUTH(NS),K),I=IISTART(NS),IIEND(NS)+1),K=1,KB), &
    ((FBIO(I,JJSOUTH(NS)+1,K),I=IISTART(NS),IIEND(NS)+1),K=1,KB)
!    write(*,*)'JJSOUTH',JJSOUTH(NS),IISTART(NS),IIEND(NS)+1

    do i=IISTART(NS),IIEND(NS)+1
        write(*,*)'WRITEBC_ECO-SOUTH',NS,i,FBIO(I,JJSOUTH(NS),1)
    enddo
    return

50 continue
    write(OUT_UNIT_NEST_ECO(NS)) &
    ((FBIO(IIWEST(NS),J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((FBIO(IIWEST(NS)+1,J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB)
    do j=JJSTART(NS),JJEND(NS)+1
        write(*,*)'WRITEBC_ECO-WEST',NS,j,FBIO(IIWEST(NS),J,1)
    enddo
    return

60 continue
    write(OUT_UNIT_NEST_ECO(NS)) &
    ((FBIO(IIEAST(NS),J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB), &
    ((FBIO(IIEAST(NS)+1,J,K),J=JJSTART(NS),JJEND(NS)+1),K=1,KB)
    return
end subroutine WRITE_SECTION_ECO






subroutine WRITE_NAME_ECO(IND,FILE_NEST,CDATE,NS)
!! ??
    character FILE_NEST*19
    character(12) :: CDATE
    if (IND == 1) THEN
        write(FILE_NEST,'(4x,I2.2)') NS
        FILE_NEST(1:4)='ECOB'
        FILE_NEST(7:19)='_'//CDATE(1:12)
    endif
    if (IND == 2) FILE_NEST='INPUT_OP_BOUNDA_ECO'
    if (IND == 3) FILE_NEST='INPUT_OP_BOUNDA_MED'
    return
end subroutine WRITE_NAME_ECO




