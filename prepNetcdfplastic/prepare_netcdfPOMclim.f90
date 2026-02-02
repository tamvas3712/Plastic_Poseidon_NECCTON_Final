program prepare_netcdf_clim
!!  This program reads INIT.DAT and writes climatology netcdf files

    use poseidon_common_subroutines

    include "netcdf.inc"
    include 'grid.h'

    parameter (MINCHK=-900,nvars2=3)
    integer :: NCID1,NCID2,NCID3
    character CFILE1*128,CFILE2*128,CFILE3*128
    character(50) :: varname2(nvars2),varname2long(nvars2), &
    varunits2(nvars2)   !TS/RHO CLIMATOLOGY
    character(50) :: varname_short,varname_long,varname_units
    character glob1*100,glob2*100
    integer :: ldf1,ldf2,ldf3
    real ::  realval(1)
    real ::  var(im,jm,kb)
    data varname2/  'TCLIM',  'SCLIM',  'RMEAN'/
    data varname2long/ 'Temperature_climatology', 'Salinity_climatology','Mean_density'/
    data varunits2/'degrees_Celcius','psu','sigma-theta'/
!---read INIT.DAT (grid+TSclim,Rmean,TS at boundaries)
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H,COR,ANG, &
    ART,ARU,ARV,FSM,DUM,DVM,T,S,TCLIM,SCLIM, &
    RRMEAN,TBWO,SBWO,TBEO,SBEO,TBSO,SBSO,TBNO,SBNO
    close(50)
    do isea=1,4
        do k=1,kb
            do j=1,jm
                do i=1,im
                    rrmean(i,j,k,isea)=((rrmean(i,j,k,isea)*1000.)+1025.-1000.)/1025.
                enddo
            enddo
        enddo
    enddo
    write(*,*)tclim(220,150,1,1),sclim(220,150,1,1), &
    rrmean(220,150,1,1)
!---open NetCDF files
    CFILE1='pom.ts_clim.nc'
    istatus=NF_CREATE(CFILE1(1:(INDEX(CFILE1,' '))-1),NF_SHARE,NCID1)!create dataset
    istatus = NF_DEF_DIM(NCID1, 'time',4, NTIMESID)
    istatus = NF_DEF_DIM(NCID1, 'z',kb, KLEVID)
    istatus = NF_DEF_DIM(NCID1, 'y', JM, JMID)
    istatus = NF_DEF_DIM(NCID1, 'x', IM, IMID)

    varname_short=varname2(1)
    ldf1=INDEX(varname_short,' ')
    varname_long=varname2long(1)
    ldf2=INDEX(varname_long,' ')
    varname_units=varunits2(1)
    ldf3=INDEX(varname_units,' ')
    call write4dnetcdf(im,jm,kb,ncid1,IMID,JMID,KLEVID,NTIMESID,tclim, &
    ldf1,ldf2,ldf3, &
    varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))

    varname_short=varname2(2)
    ldf1=INDEX(varname_short,' ')
    varname_long=varname2long(2)
    ldf2=INDEX(varname_long,' ')
    varname_units=varunits2(2)
    ldf3=INDEX(varname_units,' ')
    call write4dnetcdf(im,jm,kb,ncid1,IMID,JMID,KLEVID,NTIMESID,sclim, &
    ldf1,ldf2,ldf3, &
    varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))

    varname_short=varname2(3)
    ldf1=INDEX(varname_short,' ')
    varname_long=varname2long(3)
    ldf2=INDEX(varname_long,' ')
    varname_units=varunits2(3)
    ldf3=INDEX(varname_units,' ')
    call write4dnetcdf(im,jm,kb,ncid1,IMID,JMID,KLEVID,NTIMESID, &
    rrmean,ldf1,ldf2,ldf3, &
    varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))

    istatus = NF_CLOSE (NCID1)
    stop
end program








subroutine write3dnetcdf(im,jm,kb,ncid,imid,jmid,klevid,var,ldf1,ldf2,ldf3,varname1,varname2,varunits)
!! Write 3D data in netCDF file.
    use poseidon_common_subroutines
    include "netcdf.inc"
    integer :: JMID,IMID,KLEVID,VARID
    integer :: VAR3DDIMS(3)
    real :: var(im,jm,kb)
    character varname1*50,varname2*50,varunits*50

    istatus = NF_REDEF(NCID)
    call define_variable_shape3D(VAR3DDIMS,IMID,JMID,KLEVID)
    istatus = NF_DEF_VAR(NCID,varname1(1:ldf1-1),NF_FLOAT, 2, VAR3DDIMS, VARID)
    istatus = NF_PUT_ATT_TEXT(NCID, VARID, 'units', ldf3-1,varunits(1:ldf2-1))
    write(*,*)VARID,IMID,JMID
    write(*,*)varname1(1:ldf1-1)
    write(*,*)varname2(1:ldf2)
    istatus = NF_ENDDEF(ncid, iret)
    istatus = nf_put_var_real(ncid,VARID,var)
    call check_err(istatus)
    istatus = NF_CLOSE (NCID)
    write(*,*)'3-d Netcdf'
    return
end subroutine write3dnetcdf




subroutine write4dnetcdf(im,jm,kb,ncid,imid,jmid,klevid,NTIMESID,var,ldf1,ldf2,kld3,varname1,varname2,varunits)
!! Write 4D data in netCDF file.
    use poseidon_common_subroutines
    include "netcdf.inc"
    
    integer :: JMID,IMID,KLEVID,NTIMESID,VARID
    integer :: VAR4DDIMS(4)
    real :: var(im,jm,kb,4)
    character varname1*50,varname2*50,varunits*50

    istatus = NF_REDEF(NCID)
    call define_variable_shape4D(VAR4DDIMS,IMID,JMID,KLEVID,NTIMESID)
    istatus = NF_DEF_VAR(NCID,varname1(1:ldf1-1),NF_FLOAT, 4, VAR4DDIMS, VARID)
    istatus = NF_PUT_ATT_TEXT(NCID, VARID, 'long_name',ldf2-1, varname2(1:ldf2-1))
    istatus = NF_PUT_ATT_TEXT(NCID, VARID, 'units', ldf3-1,varunits(1:ldf2-1))
    istatus = NF_ENDDEF(ncid, iret)
    istatus = nf_put_var_real(ncid,VARID,var)
    call check_err(istatus)
    return
end subroutine write4dnetcdf

        



subroutine write2dnetcdf(im,jm,ncid,IMID,JMID,var,ldf1,ldf2,ldf3,varname1,varname2,varunits)
!! Write 2D data in netCDF file.
    use poseidon_common_subroutines
    include "netcdf.inc"
    integer :: JMID,IMID,VARID
    integer :: VAR2DDIMS(2),LAT(1),LON(1)
    real :: var(im,jm)
    character varname1*50,varname2*50,varunits*50

    istatus = NF_REDEF(NCID)
    write(*,*)IMID,JMID
    call define_variable_shape2D(VAR2DDIMS,IMID,JMID)
    istatus = NF_DEF_VAR(NCID,varname1(1:ldf1-1),NF_FLOAT,2,VAR2DDIMS,VARID)
    istatus = NF_PUT_ATT_TEXT(NCID,VARID, 'long_name',ldf2-1,varname2(1:ldf2-1))
    istatus = NF_PUT_ATT_TEXT(NCID,VARID,'units',ldf3-1,varunits(1:ldf3-1))
    write(*,*)VARID,IMID,JMID
    write(*,*)varname1(1:ldf1-1)
    write(*,*)varname2(1:ldf2)
    istatus = NF_ENDDEF(ncid, iret)
    istatus = nf_put_var_real(ncid,VARID,var)
    call check_err(istatus)
!    istatus = NF_CLOSE (NCID)
    write(*,*)'2-d Netcdf'
    return
end subroutine write2dnetcdf






subroutine write1dnetcdf(kb,ncid,KLEVID,var,ldf1,ldf2,ldf3,varname1,varname2,varunits)
!! Write 1D data in netCDF file.
    use poseidon_common_subroutines
    include "netcdf.inc"
    integer :: KLEVID,VARID
    integer :: VAR1DDIMS(1)
    real :: var(kb)
    character varname1*50,varname2*50,varunits*50
    istatus = NF_REDEF(NCID)
    call define_variable_shape1D(VAR1DDIMS,KLEVID)
!    write(*,*)varname1(1:ldf1-1),var(1),var(kb),kb
    istatus = NF_DEF_VAR(NCID,varname1(1:ldf1-1),NF_FLOAT,1,VAR1DDIMS,VARID)
    write(*,*)VARID,KLEVID,VAR1DDIMS(1)
    istatus = NF_PUT_ATT_TEXT(NCID,VARID,'long_name',ldf2-1,varname2(1:ldf2-1))
    istatus = NF_PUT_ATT_TEXT(NCID,VARID,'units',ldf3-1,varunits(1:ldf3-1))
    istatus = NF_ENDDEF(ncid, iret)
    istatus = nf_put_var_real(ncid,VARID,var)
    call check_err(istatus)
!    istatus = NF_CLOSE (NCID)
    return
end subroutine write1dnetcdf


!----------------------------------------------------------------------

subroutine define_variable_shape4D(IVALDIMS,IMID,JMID,KLEVID,NTIMESID)
!! ??
    integer :: IVALDIMS(4)
    IVALDIMS(1) = IMID
    IVALDIMS(2) = JMID
    IVALDIMS(3) = KLEVID
    IVALDIMS(4) = NTIMESID
    return
end subroutine define_variable_shape4D



subroutine define_variable_shape3D(IVALDIMS,IMID,JMID,KLEVID)
!! ??
    integer :: IVALDIMS(3)
    IVALDIMS(1) = IMID
    IVALDIMS(2) = JMID
    IVALDIMS(3) = KLEVID
    return
end subroutine define_variable_shape3D



subroutine define_variable_shape2D(IVALDIMS,IMID,JMID)
!! ??
    integer :: IVALDIMS(2)
    IVALDIMS(1) = IMID
    IVALDIMS(2) = JMID
    return
end subroutine define_variable_shape2D



subroutine define_variable_shape1D(IVALDIMS,KLEVID)
!! ??
    integer :: IVALDIMS(1)
    IVALDIMS(1) = KLEVID
    return
end subroutine define_variable_shape1D


