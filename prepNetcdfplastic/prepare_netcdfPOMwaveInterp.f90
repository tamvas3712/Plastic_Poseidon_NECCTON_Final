program prepare_netcdf_waveInterp
!! Write NetCDF files for Wave data
    use poseidon_common_subroutines,only:PRXY
    include "netcdf.inc"
    include 'grid.h'
    parameter (IM2=872,JM2=317) !waves grid
    parameter(XLEFT2=-7,YBOT2=30.25,XS2=0.05,YS2=0.05)
    parameter (nhours=24, ifreq=3,nsteps=nhours/ifreq+1,istart=18/ifreq+1)
    parameter (NFIELDS=4)
    integer ::  varids(NFIELDS)
    integer :: NCID,JMID,IMID,NTIMESID
    character CFILE*128,indf1*2,indf2*2,indf3*4,date*6
    logical :: init_read

!--Wave stokes-drift (m/s) (MED WAMHI-HCMR / http://marine.copernicus.eu)
!--STX,STY=surface stokes drift(m/s)
!--TSK=Wave mean period (used to calculate exponential decay = exp(2kz)
!--k=(2*pi/TSK)^2 / g
    real ::  STX2(IM2,JM2),STY2(IM2,JM2),TSK2(IM2,JM2),HSK2(IM2,JM2)
    real ::  XMASK2(IM2,JM2)
    real ::  STX(IM,JM),STY(IM,JM),TSK(IM,JM),HSK(IM,JM)

    XLAND = 9999.
    read(*,110) iday1,imo1,iyr1
    write(*,*)iday1,imo1,iyr1
    iday2=iday1
    imo2=imo1
!    iyr1=10
    iyr2=iyr1
    iyear=iyr1+2000
    call fnextday(iyear,iyr2,imo2,iday2)
    write(*,*)iday2,imo2,iyr2
    110 format(1X,i2,1X,i2,1X,i2)
!---open NetCDF files
    CFILE='pom.wave.nc'
    istatus=NF_CREATE(CFILE(1:(INDEX(CFILE,' '))-1),NF_SHARE,NCID)!create dataset
    write(*,*)'OK',NCID
    istatus = NF_DEF_DIM(NCID, 'time',nsteps, NTIMESID)
    istatus = NF_DEF_DIM(NCID, 'y', JM, JMID)
    istatus = NF_DEF_DIM(NCID, 'x', IM, IMID)
    istatus = NF_DEF_VAR(NCID, 'time', NF_INT, 1, NTIMESID, NTIMESID)
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,7,'stokesx',varids(1))
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,7,'stokesy',varids(2))
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,7,'waveper',varids(3))
    call defvarnetcdf(ncid,IMID,JMID,NTIMESID,7,'wavehei',varids(4))
!---read wave forcing(currently stokes-drift) and interpolate to fine grid
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H,COR,ANG,ART,ARU,ARV,FSM,DUM,DVM
    close(50)
    open(12,file='testwave.bin',form='unformatted')
!---open wave file
    write(indf1,'(i2.2)')iday1
    write(indf2,'(i2.2)')imo1
    write(indf3,'(i4.4)')iyr1+2000
!    write(indf3,'(i4.4)')2018
    open(40,file='Wave/stokesxy'//indf1//indf2//indf3//'3hour.bin', &
    form='unformatted',status='old')

    do ihour=1,istart-1
        read(40)(stx2(i,1),i=1,im2*jm2)
        read(40)(sty2(i,1),i=1,im2*jm2)
        read(40)(tsk2(i,1),i=1,im2*jm2)
        read(40)(hsk2(i,1),i=1,im2*jm2)
    enddo

!---open next day wave file to get 24+1hours
    write(indf1,'(i2.2)')iday2
    write(indf2,'(i2.2)')imo2
    write(indf3,'(i4.4)')iyr2+2000
!    write(indf3,'(i4.4)')2018
    open(41,file='Wave/stokesxy'//indf1//indf2//indf3//'3hour.bin', &
    form='unformatted',status='old')
    ihour=18
    do 10 n=1,nsteps
        if(ihour >= 24)then
            read(41)(stx2(i,1),i=1,im2*jm2)
            read(41)(sty2(i,1),i=1,im2*jm2)
            read(41)(tsk2(i,1),i=1,im2*jm2)
            read(41)(hsk2(i,1),i=1,im2*jm2)
            write(*,*)'READ41',n,ihour
        else
            read(40)(stx2(i,1),i=1,im2*jm2)
            read(40)(sty2(i,1),i=1,im2*jm2)
            read(40)(tsk2(i,1),i=1,im2*jm2)
            read(40)(hsk2(i,1),i=1,im2*jm2)
            write(*,*)'READ40',n,ihour
        endif
!        call PRXY('stx',TIME,stx,im,10,jm,10,1.E-2)
!        call PRXY('sty',TIME,sty,im,10,jm,10,1.E-2)
        do j=1,jm2
            do i=1,im2
                xmask2(i,j)=1.
                if(stx2(i,j) < -1000.)then
                    xmask2(i,j)=0.
                    stx2(i,j)=0.
                    sty2(i,j)=0.
                    tsk2(i,j)=0.
                    hsk2(i,j)=0.
                endif
            enddo
        enddo

        call MAPDATAR(stx,stx2,im2,jm2,xleft2,ybot2, &
        xs2,ys2,1,xmask2)
        call MAPDATAR(sty,sty2,im2,jm2,xleft2,ybot2, &
        xs2,ys2,1,xmask2)
        call MAPDATAR(tsk,tsk2,im2,jm2,xleft2,ybot2, &
        xs2,ys2,1,xmask2)
        call MAPDATAR(hsk,hsk2,im2,jm2,xleft2,ybot2, &
        xs2,ys2,1,xmask2)

        write(12)(stx(i,1),i=1,im*jm)
        write(12)(sty(i,1),i=1,im*jm)
        write(12)(tsk(i,1),i=1,im*jm)
        write(12)(hsk(i,1),i=1,im*jm)

        call write2dnetcdf(im,jm,ncid,stx,NTIMESID,varids(1),n)
        call write2dnetcdf(im,jm,ncid,sty,NTIMESID,varids(2),n)
        call write2dnetcdf(im,jm,ncid,tsk,NTIMESID,varids(3),n)
        call write2dnetcdf(im,jm,ncid,hsk,NTIMESID,varids(4),n)
         
        ihour=ihour+3
    10 enddo
    close(12)
    istatus = NF_CLOSE (NCID1)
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
    istatus = NF_DEF_VAR(NCID,varname1(1:ldf1),NF_FLOAT, 3, &
    VAR3DDIMS, VARID)
    istatus = NF_ENDDEF(ncid, iret)
    call check_err(istatus)
    return
end subroutine defvarnetcdf



subroutine write2dnetcdf(im,jm,ncid,var,NTIMESID,VARID,isnap)
!! Write 2D data to netCDF file.
    INCLUDE "netcdf.inc"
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
!    write(*,*)'VARID',VARID,NCID,NTIMESID
    return
end subroutine write2dnetcdf




subroutine BATH(HB,DATI,XLAND,WLON,SLAT,DXX,DYY,IN,JN)
!! Interpolate into the model grid.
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
            if(FF == XLAND) GOTO 30
            if(F1 == XLAND)F1=FF
            if(F2 == XLAND)F2=FF
            if(F3 == XLAND)F3=FF
            if(F4 == XLAND)F4=FF
            call BLINT(x1,x2,x3,x4,y1,y2,y3,y4,f1,f2,f3,f4, x,y,f)
            DATI(I,J)=f
    !        if(dati(i,j).eq.-99.)write(*,*)'DATI',f1,f2,f3,f4,ii,jj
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
            !        print *,'ERROR IN FORCING SPATIAL INTERP'
            !        print *, 'I,J FOR ERROR ',i,j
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
!! Do error correction.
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






subroutine fnextday(iyr,iyr_d,imo_d,iday_d)
!! ??
    dimension m_days_o(12),m_days_lp(12)
    data m_days_o/31,28,31,30,31,30,31,31,30,31,30,31/
    data m_days_lp/31,29,31,30,31,30,31,31,30,31,30,31/
!    write(*,*)'TEST',iyr1,imo1,iday1,ihour1
    year=float(iyr)
    iday_d=iday_d+1
    if(mod(year,4.) == 0.)then
        mdays=m_days_lp(imo_d)
    else
        mdays=m_days_o(imo_d)
    endif
    if(iday_d > mdays)then
        imo_d=imo_d+1
        if(imo_d == 13)then
            imo_d=1
            iyr_d=iyr_d+1
            iyr=iyr+1
            if(iyr_d == 100)iyr_d=0
        endif
        iday_d=1
    endif
    return
end subroutine fnextday






subroutine MAPDATAR(f,ff,im2,jm2,xleftsat,ybotsat,xs,ys,iflag,xmask)
    include 'grid.h'
    dimension F(IM,JM),FF(IM2,JM2),xmask(im2,jm2)
    xland=999.
    do 10 j=1,jm
        do 10 i=1,im
            f(i,j)=0.
    !        if(fsm(i,j).eq.0.)then
    !           f(i,j)=-1.E+10
    !           goto 10
    !        endif
    !        ff(i,j)=999.
            x=alon(i,j)
            y=alat(i,j)
        !---locate grid point
            ii=(x-xleftsat)/xs+1.
            jj=(y-ybotsat)/ys+1.
            if(ii <= 0)goto 10
            if(ii > im2)goto 10
            if(jj <= 0)goto 10
            if(jj > jm2)goto 10
        !---find surrounding points
            x1=xleftsat+(ii-1)*xs
            y1=ybotsat+(jj-1)*ys
            f1=ff(ii,jj)
            x2=x1
            y2=y1+ys
            f2=ff(ii,jj+1)
            x3=x1+xs
            y3=y2
            f3=ff(ii+1,jj+1)
            x4=x3
            y4=y1
            f4=ff(ii+1,jj)
            if(iflag == 0 .OR. iflag == 2)goto 123
            fmean = (f1+f2+f3+f4)/(xmask(ii,jj)+xmask(ii,jj+1)+ &
            xmask(ii+1,jj+1)+xmask(ii+1,jj)+1.e-6)
            f1 = f1 - (xmask(ii,jj)-1.)*fmean
            f2 = f2 - (xmask(ii,jj+1)-1.)*fmean
            f3 = f3 - (xmask(ii+1,jj+1)-1.)*fmean
            f4 = f4 - (xmask(ii+1,jj)-1.)*fmean
123 continue
            if(iflag == 2)then
                fmax=amax1(f1,f2,f3,f4)
                if(f1 == 0. .AND. fmax == 1.)f1=fmax
                if(f2 == 0. .AND. fmax == 1.)f2=fmax
                if(f3 == 0. .AND. fmax == 1.)f3=fmax
                if(f4 == 0. .AND. fmax == 1.)f4=fmax
            endif
            call BLINT(x1,x2,x3,x4,y1,y2,y3,y4,f1,f2,f3,f4,x,y,fval)
            f(i,j)=fval
        !    write(*,*)ii,jj
        !    write(*,*)ff(ii,jj),ff(ii+1,jj),ff(ii+1,jj+1),ff(ii,jj+1),f(i,j)
    10 enddo
    return
end subroutine MAPDATAR
