program prepare_netcdf_atmosWind
!!  This program reads INIT.DAT and writes netcdf atmospheric and wind data
    use poseidon_common_subroutines,only:PRXY
    include "netcdf.inc"
    include 'grid.h'
    include 'meteo.h'

    parameter (NFIELDS=7, nhours=24, ifreq=3, nsteps=nhours/ifreq+1)
    integer ::  varids(NFIELDS)
    integer :: mask(nxp,nyp)
    integer :: NCID,JMID,IMID,NTIMESID
    character CFILE*128
    real ::  var(im,jm)
    real :: uairav(im,jm),vairav(im,jm)
    logical :: init_read

!---POSII forcing
! 1:Tair 2m above grd(Kelvin)
! 2:U10-wind(m/s)
! 3:V10-wind(m/s)
! 4:RH2M (relative humidity %)
! 5:Total precipitation (mm/h)
! 6:Net SW radiation at surface (W/m2) - 3hour
! 7:DownLW radiation at surface (W/m2) - 3hour
    real ::  OTAIR(NXP,NYP),OUAIR(NXP,NYP),OVAIR(NXP,NYP), &
    ORH(NXP,NYP),OSOL(NXP,NYP),OLOND(NXP,NYP), &
    ORAIN(NXP,NYP),ORH2M(NXP,NYP)
    real ::  TAIR(IM,JM),UAIR(IM,JM),VAIR(IM,JM), &
    RHUM(IM,JM),RAIN(IM,JM),SOL(IM,JM),RLOND(IM,JM)
    real :: aux(nxp,nyp,nfields)
    XLAND = 9999.

!    open(50,FILE='INIT.DAT',FORM='UNFORMATTED')
!    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H,COR,ANG, &
!     ART,ARU,ARV,FSM,DUM,DVM,T,S,TCLIM,SCLIM, &
!     RRMEAN,TBWO,SBWO,TBEO,SBEO,TBSO,SBSO,TBNO,SBNO
!    close(50)

!---open NetCDF files
    CFILE='pom.atmos.nc'
    istatus=NF_CREATE(CFILE(1:(INDEX(CFILE,' '))-1),NF_SHARE,NCID)!create dataset
    write(*,*)'OK',NCID
    istatus = NF_DEF_DIM(NCID, 'time',nsteps, NTIMESID)
    istatus = NF_DEF_DIM(NCID, 'y', JM, JMID)
    istatus = NF_DEF_DIM(NCID, 'x', IM, IMID)
    istatus = NF_DEF_VAR(NCID, 'time', NF_INT, 1, NTIMESID, NTIMESID)
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,4,'uair',varids(1))
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,4,'vair',varids(2))
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,4,'tair',varids(3))
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,4,'rhum',varids(4))
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,3,'sol',varids(5))
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,5,'rlond',varids(6))
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,4,'rain',varids(7))

!---read atmos forcing and interpolate to fine grid
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H,COR,ANG, &
    ART,ARU,ARV,FSM,DUM,DVM
    close(50)
    open(30,FILE='../data/ATMOS_MASK20',status='old')
    do j=nyp,1,-1
        read(30,'(1041i4)') (mask(i,j), i = 1, nxp)
    enddo
    close(30)

    do j=1,jm
        do i=1,im
            alon(i,j)=XLEFT+(i-1)*XRES
            alat(i,j)=YBOT+(j-1)*YRES
        enddo
    enddo

    open(40,file='../data/FIELDS.INPUT',form='unformatted',status='old')
    do 10 n=1,nsteps-1
        call read2d_40(nxp,nyp,nfields,aux)
        do i = 1,nxp
            do j = 1,nyp
                otair(i,j) = aux(i,j,1)
                ouair(i,j) = aux(i,j,2)
                ovair(i,j) = aux(i,j,3)
            !---calculate relative humidity from specific humidity and pressure
                orh(i,j)  = aux(i,j,4)
                if(orh(i,j) > 100.)orh(i,j)=100.
                orain(i,j) = aux(i,j,5)
                osol(i,j) = aux(i,j,6)
                olond(i,j) = aux(i,j,7)
            !---convert rain in m/sec from mm/h
                orain(i,j) = orain(i,j)/3600./1000.
            enddo
        enddo
        do i = 1,nxp
            do j = 1,nyp
                if (mask(i,j) == 0) then
                    ouair(i,j) = xland
                    ovair(i,j) = xland
                    otair(i,j) = xland
                    orh(i,j) = xland
                    osol(i,j) = xland
                    olond(i,j) = xland
                    orain(i,j) = xland
                end if
            enddo
        enddo

    !--interpolate to model grid
        call bath(ouair,uair,xland,rwest,rsout,deltal,deltaf,nxp,nyp)
        call bath(ovair,vair,xland,rwest,rsout,deltal,deltaf,nxp,nyp)
        call bath(otair,tair,xland,rwest,rsout,deltal,deltaf,nxp,nyp)
        call bath(orh,rhum,xland,rwest,rsout,deltal,deltaf,nxp,nyp)
        call bath(osol,sol,xland,rwest,rsout,deltal,deltaf,nxp,nyp)
        call bath(olond,rlond,xland,rwest,rsout,deltal,deltaf,nxp,nyp)
        call bath(orain,rain,xland,rwest,rsout,deltal,deltaf,nxp,nyp)
        CALL PRXY('RHUM',TIME,rhum,im,1,jm,1,1.E0)
        write(*,*)'SOL',sol(308,213),tair(308,213),rhum(308,213)
    !---make daily wind average
        do j=1,jm
            do i=1,im
                uairav(i,j)=uairav(i,j)+uair(i,j)*fsm(i,j)/float(nsteps-1)
                vairav(i,j)=vairav(i,j)+vair(i,j)*fsm(i,j)/float(nsteps-1)
            enddo
        enddo
    !---write netcdf
    !      call write2dnetcdf(im,jm,ncid,uair,NTIMESID,varids(1),n)
    !      call write2dnetcdf(im,jm,ncid,vair,NTIMESID,varids(2),n)
    !      call write2dnetcdf(im,jm,ncid,tair,NTIMESID,varids(3),n)
    !      call write2dnetcdf(im,jm,ncid,rhum,NTIMESID,varids(4),n)
    !      call write2dnetcdf(im,jm,ncid,sol,NTIMESID,varids(5),n)
    !      call write2dnetcdf(im,jm,ncid,rlond,NTIMESID,varids(6),n)
    !      call write2dnetcdf(im,jm,ncid,rain,NTIMESID,varids(7),n)
    10 enddo
    istatus = NF_CLOSE (NCID1)

    open(14,file='wind.bin',form='unformatted')
    write(14)(uairav(i,1),i=1,im*jm)
    write(14)(vairav(i,1),i=1,im*jm)
    close(14)
    stop
end program


subroutine defvarnetcdf(ncid,IMID,JMID,NTIMESID,ldf1,varname1,varid)
!! ??
    use poseidon_common_subroutines,only:define_variable_shape2Dt,check_err
    include "netcdf.inc"
    integer :: JMID,IMID,VARID,NTIMESID
    integer :: VAR3DDIMS(3)
    character varname1*50

    istatus = NF_REDEF(NCID)
    call define_variable_shape2Dt(VAR3DDIMS,IMID,JMID,NTIMESID)
    istatus = NF_DEF_VAR(NCID,varname1(1:ldf1),NF_FLOAT,3,VAR3DDIMS,VARID)
    istatus = NF_ENDDEF(ncid, iret)
    call check_err(istatus)
    return
end subroutine defvarnetcdf





subroutine write2dnetcdf(im,jm,ncid,var,NTIMESID,VARID,isnap)
!! Write data to netcdf file.
    include "netcdf.inc"
    dimension var(im,jm,1)
    integer :: ncid,ntimesid,varid
    integer :: time_start(1),time_count(1)
    integer :: var_start(3),var_count(3)

    time_count(1) = 1
    time_start(1) = isnap
    istatus = nf_put_vara_int(ncid,NTIMESID,time_start,time_count,isnap)
    write(*,*)'WRITE TIME',time_start(1)
    var_start(1)=1
    var_start(2)=1
!    var_start(1)=340
!    var_start(2)=40
    var_start(3)=isnap
    var_count(3)=1
    var_count(2)=jm
    var_count(1)=im
!    var_count(2)=40
!    var_count(1)=340
    istatus = nf_put_vara_real(ncid,VARID,var_start,var_count,var)
    write(*,*)'VARID',VARID,NCID,NTIMESID
    return
end subroutine write2dnetcdf





subroutine BATH(HB,DATI,XLAND,WLON,SLAT,DXX,DYY,IN,JN)
!!  Interpolate into the model grid.
    use poseidon_common_subroutines,only:PRXY
    include 'grid.h'
    dimension HB(IN,JN),DATI(IM,JM)

    do i = 1,im
        do j = 1,jm
            dati(i,j) = xland
        end do
    end do
!---find data points for interpolation
    do 30 i=1,im
        do 30 j=1,jm
            x=alon(i,j)
            y=alat(i,j)
            ii=(x-wlon)/dxx+1
            jj=(y-slat)/dyy+1
            if (jj < 1) jj = 1
            if (ii < 1) ii = 1
            if (jj > jn-1) jj = jn-1
            if (ii > in-1) ii = in-1
            x1=wlon+(ii-1)*dxx
            y1=slat+(jj-1)*dyy
            f1=hb(ii,jj)
            x2=x1
            y2=y1+dyy
            f2=hb(ii,jj+1)
            x3=x1+dxx
            y3=y1+dyy
            f3=hb(ii+1,jj+1)
            x4=x1+dxx
            y4=y1
            f4=hb(ii+1,jj)
        !    write(*,*)'TEST',x,y,ii,jj,f1,f2,f3,f4
            FF=AMIN1(F1,F2,F3,F4)
            if(FF == XLAND) goto 30
            if(F1 == XLAND)F1=FF
            if(F2 == XLAND)F2=FF
            if(F3 == XLAND)F3=FF
            if(F4 == XLAND)F4=FF
            call BLINT(x1,x2,x3,x4,y1,y2,y3,y4,f1,f2,f3,f4, x,y,f)
            DATI(I,J)=f
        !    if(dati(i,j).eq.-99.)write(*,*)'DATI',f1,f2,f3,f4,ii,jj
    30 enddo
!    if(iint.eq.1)then
!        call PRXY('DATI1',TIME,dati,im,1,jm,1,1.E0)
!        call PRXY('HB1',TIME,hb,in,1,jn,1,1.E0)
!    endif
!---check for correct interpolation
    do i = 1,im
        do j = 1,jm
            if (fsm(i,j) == 1.) then
                if (dati(i,j) == xland) then
                !    print *,'ERROR IN FORCING SPATIAL INTERP'
                !    print *, 'I,J FOR ERROR ',i,j
                    call correct(dati,i,j,im,jm,xland)
                    if (dati(i,j) == xland)print *,'ERROR IN ',i,j
                end if
            end if
        end do
    end do
!    if(iint.eq.1)then
!        call PRXY('DATI2',TIME,dati,im,1,jm,1,1.E0)
!    endif
    return
end subroutine BATH





subroutine correct(aux,ie,je,im,jm,xland)
!! ??
    dimension aux(im,jm)

    lr = 1
50 continue
    ist = ie -lr
    iend = ie + lr
    jst = je - lr
    jend = je + lr
    if (ist < 1) ist = 1
    if (iend > im) iend = im
    if (jst < 1) jst = 1
    if (jend > jm) jend = jm
    cc = 0.0
    xmea = 0.0
    do 100 i = ist,iend
        do 100 j = jst,jend
            if (aux(i,j) /= xland) then
                cc = cc + 1.
                xmea = xmea + aux(i,j)
            end if
    100 enddo
    if (cc == 0.) then
        lr = lr + 1
        goto 50
    end if
    aux(ie,je) = xmea/cc
!    print *,'ERROR CORRECTION FOR ',IE,JE,'WITH LR=',lr
    return
end subroutine correct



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







subroutine read2d_40(nx,ny,nf,arr)
!! ??
    dimension ARR(NX,NY,NF)

    do k = 1,nf
        read(40) ((arr(i,j,k), i = 1, nx),j = 1, ny)
    end do
    return
end subroutine read2d_40








real function ESK(t)
!! Compute the saturation water vapor pressure from
!! temperature in kelvin  (Lowe,1977; JAM,16,100,1977)
    dimension a(7)
    data  a /6984.505294,-188.9039310,2.133357675,-1.288580973e-2, &
    4.393587233e-5,-8.023923082e-8,6.136820929e-11  /

    esk = a(1) +t*(a(2)+t*(a(3)+t*(a(4)+t*(a(5)+t*(a(6)+t*a(7))))))
    return
end function ESK


subroutine PRXY(LABEL,TIME,A,IM,ISKP,JM,JSKP,SCALA)
!! This subroutine writes a 2-D field 
!! TIME=time in days
!! A = array(IM,JM) to be printed
!! ISKP=print skip for I
!! JSKP=print skip for J
!! SCALE=divisor for values of A

!---Implicit half precision (A-H,O-Z)
    dimension A(IM,JM),NUM(430),aLINE(430)
    character LABEL*(*)
    data ZERO /1.E-12/

    SCALE=SCALA
    if (SCALE > ZERO) goto 160
    AMX=ZERO
    do 150 J=1,JM,JSKP
        do 150 I=1,IM,ISKP
            AMX=MAX(ABS(A(I,J)),AMX)
    150 enddo
    if(AMX == 0.) THEN
        SCALEI=0.
        goto 165
    endif
    SCALE=10.E0**(INT(LOG10(AMX)+1.E2)-103)
160 continue
    SCALEI=1.E0/SCALE
165 continue
    write(6,170) LABEL
    170 format(1X,A40)
    write(6,180) TIME,SCALE
    180 format(' TIME =',F9.4,' DAYS     MULTIPLY ALL VALUES BY',1PE10.3)
    do 190 I=1,IM
        NUM(I)=I
    190 enddo
    IB=1

200 continue
    IE=IB+23*ISKP
    if(IE > IM) IE=IM
    write(6,210) (NUM(I),I=IB,IE,ISKP)
    210 format(/,2X,24I5,/)
    do 260 J=1,JM,JSKP
        JWR=JM+1-J
        do 220 I=IB,IE,ISKP
            aLINE(I)=INT(SCALEI*A(I,JWR))
        220 enddo
        write(6,240) JWR,(aLINE(I),I=IB,IE,ISKP)

        240 format(1X,I3,24f5.1)
    260 enddo
    write(6,280)
    280 format(//)
    if(IE >= IM) return
    IB=IB+24*ISKP
    goto 200
end subroutine PRXY
