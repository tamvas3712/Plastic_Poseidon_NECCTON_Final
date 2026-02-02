program prepare_netcdf_grid
!!  This program reads INIT.DAT and writes netcdf grid properties ??
    use poseidon_common_subroutines
    include "netcdf.inc"
    include 'grid.h'
    parameter (MINCHK=-900,nvars1=16)
    integer :: NCID1,NCID2,NCID3
    character CFILE1*128,CFILE2*128,CFILE3*128
    character(50) :: varname1(nvars1),varname1long(nvars1),varunits1(nvars1)   !GRID
    character(50) :: varname_short,varname_long,varname_units
    character glob1*100,glob2*100
    integer :: ldf1,ldf2,ldf3
    real ::  realval(1)
    real ::  var(im,jm,kb)
    real :: iriver(im,jm),ffsm(im,jm)
    data varname1/ &
    'z', &
    'zz', &
    'dx', &
    'dy', &
    'east_u', &
    'east_v', &
    'east_e', &
    'east_c', &
    'north_u', &
    'north_v', &
    'north_e', &
    'north_c', &
    'h', &
    'fsm', &
    'dum', &
    'dvm'/

    data varname1long/ &
    'sigma_of_cell_top', &
    'sigma_of_cell_centre', &
    'grid_increment_in_x', &
    'grid_increment_in_y', &
    'longitude_of_u-points', &
    'longitude_of_v-points', &
    'longitude_of_elevation_points', &
    'longitude_of_cell_lower_left_corner', &
    'lattitude_of_u-points', &
    'lattitude_of_v-points', &
    'lattitude_of_elevation_points', &
    'lattitude_of_cell_lower_left_corner', &
    'bottom_topography', &
    'sea_mask', &
    'u-velocity_mask', &
    'v-velocity_mask'/

    data varunits1/ &
    'sigma_level', &
    'sigma_level', &
    'm', &
    'm', &
    'degrees_east', &
    'degrees_east', &
    'degrees_east', &
    'degrees_east', &
    'degrees_north', &
    'degrees_north', &
    'degrees_north', &
    'degrees_north', &
    'm', &
    'dimensionless', &
    'dimensionless', &
    'dimensionless'/

!--read INIT.DAT (grid+TSclim,Rmean,TS at boundaries)
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    close(50)
    write(*,*)'TESTALON1',alon1(1,1),alat1(1,1),alon1(2,1),alat1(1,2)

    do 30 J=1,JM1
    do 30 I=1,IM1
            FSM(I,J)=1.E0
            DUM(I,J)=1.E0
            DVM(I,J)=1.E0
            IF(H(I,J) > 1.E0) GO TO 30
            FSM(I,J)=0.E0
            DUM(I,J)=0.E0
            DVM(I,J)=0.E0
    30 enddo
    do 35 J=1,JMM1
        do 35 I=1,IM
            IF(FSM(I,J) == 0.E0 .AND. FSM(I,J+1) /= 0.E0) DVM(I,J+1)=0.E0
    35 enddo
    do 40 J=1,JM
        do 40 I=1,IMM1
            IF(FSM(I,J) == 0.E0 .AND. FSM(I+1,J) /= 0.E0) DUM(I+1,J)=0.E0
    40 enddo
         
    call PRXY('DUM',TIME,dum,im,1,jm,1,1.E0)
    call PRXY('DVM',TIME,dvm,im,1,jm,1,1.E0)
    call PRXY('TOPO',TIME,h,im,1,jm,1,1.E0)
     
!--------
    resx=alon(2,1)-alon(1,1)
    resy=alat(1,2)-alat(1,1)
    write(*,*)
    do j=1,jm
        do i=1,im
            east_u(i,j)=alon(i,j)-0.5*resx
            east_v(i,j)=alon(i,j)
            east_e(i,j)=alon(i,j)
            east_c(i,j)=alon(i,j)-0.5*resx
            north_u(i,j)=alat(i,j)
            north_v(i,j)=alat(i,j)-0.5*resy
            north_e(i,j)=alat(i,j)
            north_c(i,j)=alat(i,j)-0.5*resy
        enddo
    enddo

!---open NetCDF files
    CFILE1='../data/pom.grid.nc'
    istatus=NF_CREATE(CFILE1(1:(INDEX(CFILE1,' '))-1),NF_SHARE,NCID1)!create dataset
    istatus = NF_REDEF(NCID)
    istatus = NF_DEF_DIM(NCID1, 'z',kb, KLEVID)
    istatus = NF_DEF_DIM(NCID1, 'y', JM, JMID)
    istatus = NF_DEF_DIM(NCID1, 'x', IM, IMID)
    do ivar=1,nvars1
        write(*,*)ivar
        varname_short=varname1(ivar)
        ldf1=INDEX(varname_short,' ')
        varname_long=varname1long(ivar)
        ldf2=INDEX(varname_long,' ')
        varname_units=varunits1(ivar)
        ldf3=INDEX(varname_units,' ')
        write(*,*)varname_short(1:ldf1),varname_long(1:ldf2), &
        varname_units(1:ldf3)
        if(ivar == 1)then
            call write1dnetcdf(kb,ncid1,KLEVID,z,ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 2)then
            call write1dnetcdf(kb,ncid1,KLEVID,zz,ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 3)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,dx,ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf1),varname_units(1:ldf1))
        elseif(ivar == 4)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,dy,ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 5)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,east_u, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 6)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,east_v, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 7)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,east_e, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 8)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,east_c, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 9)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,north_u, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 10)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,north_v, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 11)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,north_e, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 12)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,north_c, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 13)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,h, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 15)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,fsm, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 16)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,dum, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        elseif(ivar == 17)then
            call write2dnetcdf(im,jm,ncid1,IMID,JMID,dvm, &
            ldf1,ldf2,ldf3, &
            varname_short(1:ldf1),varname_long(1:ldf2),varname_units(1:ldf3))
        endif
    enddo
    istatus = NF_CLOSE (NCID1)
    write(*,*) 'TEST-SOFIA'
    stop
end program


