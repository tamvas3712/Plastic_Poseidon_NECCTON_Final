program prepare_netcdf_restart
!! Prepare netCDFs 
    use poseidon_common_subroutines
    include "netcdf.inc"
    include 'grid.h'
    real :: VAB(IM,JM),EL(IM,JM),ELB(IM,JM), &
    ETB(IM,JM),EGB(IM,JM),UTB(IM,JM),VTB(IM,JM), &
    UB(IM,JM,KB),W(IM,JM,KB),VB(IM,JM,KB), &
    TB(IM,JM,KB),SB(IM,JM,KB), &
    ADVUU(IM,JM),ADVVV(IM,JM),ADVUA(IM,JM), &
    ADVVA(IM,JM),KM(IM,JM,KB),KH(IM,JM,KB),KQ(IM,JM,KB),L(IM,JM,KB), &
    Q2(IM,JM,KB),Q2B(IM,JM,KB),AAM(IM,JM,KB),Q2L(IM,JM,KB), &
    Q2LB(IM,JM,KB),WUBOT(IM,JM),WVBOT(IM,JM),AAM2D(IM,JM), &
    UAB(IM,JM)
    real :: VAB1(IM1,JM1),EL1(IM1,JM1),ELB1(IM1,JM1), &
    ETB1(IM1,JM1),EGB1(IM1,JM1),UTB1(IM1,JM1),VTB1(IM1,JM1), &
    UB1(IM1,JM1,KB),W1(IM1,JM1,KB),VB1(IM1,JM1,KB), &
    TB1(IM1,JM1,KB),SB1(IM1,JM1,KB), &
    ADVUU1(IM1,JM1),ADVVV1(IM1,JM1),ADVUA1(IM1,JM1), &
    ADVVA1(IM1,JM1),KM1(IM1,JM1,KB),KH1(IM1,JM1,KB),KQ1(IM1,JM1,KB), &
    L1(IM1,JM1,KB), &
    Q21(IM1,JM1,KB),Q2B1(IM1,JM1,KB),AAM1(IM1,JM1,KB), &
    Q2L1(IM1,JM1,KB), &
    Q2LB1(IM1,JM1,KB),WUBOT1(IM1,JM1),WVBOT1(IM1,JM1),AAM2D1(IM1,JM1), &
    UAB1(IM1,JM1)
    parameter (MINCHK=-900)
    integer :: NCID1,NCID2,NCID3
    character CFILE*128
    integer :: ldf1
    real ::  var(im,jm,kb)

!---read RESTART
    open(70,FILE='RESTART',FORM='UNFORMATTED')
    read(70) TIME,COR1,WUBOT1,WVBOT1,AAM2D1,UA1,UAB1, &
    VA1,VAB1,EL1,ELB1,ET1,ETB1,EGB1,UTB1,VTB1,U1,UB1,W1,V1
    read(70) VB1,T1,TB1,S1,SB1
    read(70) RHO1,ADVUU1,ADVVV1,ADVUA1,ADVVA1,KM1,KH1,KQ1,L1
    read(70) Q21,Q2B1,AAM1,Q2L1,Q2LB1
    close(70)
    time=0.75
    do j=1,jm1
        do i=1,im1
            cor(i,j)=cor1(i,j)
            wubot(i,j)=wubot1(i,j)
            wvbot(i,j)=wvbot1(i,j)
            aam2d(i,j)=aam2d1(i,j)
            ua(i,j)=ua1(i,j)
            uab(i,j)=uab1(i,j)
            va(i,j)=va1(i,j)
            vab(i,j)=vab1(i,j)
            el(i,j)=el1(i,j)
            elb(i,j)=elb1(i,j)
            et(i,j)=et1(i,j)
            etb(i,j)=etb1(i,j)
            egb(i,j)=egb1(i,j)
            utb(i,j)=utb1(i,j)
            vtb(i,j)=vtb1(i,j)
            advuu(i,j)=advuu1(i,j)
            advvv(i,j)=advvv1(i,j)
            advua(i,j)=advua1(i,j)
            advva(i,j)=advva1(i,j)
            do k=1,kb
                u(i,j,k)=u1(i,j,k)
                ub(i,j,k)=ub1(i,j,k)
                v(i,j,k)=v1(i,j,k)
                vb(i,j,k)=vb1(i,j,k)
                w(i,j,k)=w1(i,j,k)
                t(i,j,k)=t1(i,j,k)
                tb(i,j,k)=tb1(i,j,k)
                s(i,j,k)=s1(i,j,k)
                sb(i,j,k)=sb1(i,j,k)
                rho(i,j,k)=rho1(i,j,k)
                km(i,j,k)=km1(i,j,k)
                kh(i,j,k)=kh1(i,j,k)
                kq(i,j,k)=kq1(i,j,k)
                l(i,j,k)=l1(i,j,k)
                q2(i,j,k)=q21(i,j,k)
                q2b(i,j,k)=q2b1(i,j,k)
                q2l(i,j,k)=q2l1(i,j,k)
                q2lb(i,j,k)=q2lb1(i,j,k)
                aam(i,j,k)=aam1(i,j,k)
            enddo
        enddo
    enddo

!    do i=1,im
!        cor(i,jm)=cor(i,jm-1)
!    enddo

!    do j=1,jm
!        cor(im,j)=cor(im-1,j)
!    enddo
!        cor(im,jm)=cor(im-1,jm-1)

    do k=1,kb
        do j=1,jm
            do i=1,im
                rho(i,j,k)=((rho(i,j,k)*1000.)+1025.-1000.)/1025.
            enddo
        enddo
    enddo
    write(*,*)rho(340,40,1)
!    stop

!---open NetCDF files
    CFILE='restart.nc'
    istatus=NF_CREATE(CFILE(1:(INDEX(CFILE,' '))-1),NF_SHARE,NCID1)!create dataset
    write(*,*)'OK',NCID1
    istatus = NF_DEF_DIM(NCID1, 'time',1, ISID)
    istatus = NF_DEF_DIM(NCID1, 'z',kb, KLEVID)
    istatus = NF_DEF_DIM(NCID1, 'y', JM, JMID)
    istatus = NF_DEF_DIM(NCID1, 'x', IM, IMID)
    write(*,*)'OK',KLEVID,JMID,IMID
    call write0dnetcdfSimple(ncid1,ISID,time,4,'time')
    write(*,*)'OK-time'
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,wubot,5,'wubot')
    write(*,*)'OK-2d'
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,wvbot,5,'wvbot')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,aam2d,5,'aam2d')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,ua,2,'ua')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,uab,3,'uab')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,va,2,'va')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,vab,3,'vab')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,el,2,'el')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,elb,3,'elb')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,et,2,'et')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,etb,3,'etb')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,egb,3,'egb')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,utb,3,'utb')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,vtb,3,'vtb')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,u,1,'u')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,ub,2,'ub')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,v,1,'v')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,vb,2,'vb')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,w,1,'w')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,t,1,'t')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,tb,2,'tb')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,s,1,'s')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,sb,2,'sb')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,rho,3,'rho')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,advuu,5,'adx2d')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,advvv,5,'ady2d')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,advua,5,'advua')
    call write2dnetcdfSimple(im,jm,ncid1,IMID,JMID,advva,5,'advva')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,km,2,'km')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,kh,2,'kh')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,kq,2,'kq')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,l,1,'l')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,q2,2,'q2')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,q2b,3,'q2b')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,aam,3,'aam')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,q2l,3,'q2l')
    call write3dnetcdfSimple(im,jm,kb,ncid1,IMID,JMID,KLEVID,q2lb,4,'q2lb')
    istatus = NF_CLOSE (NCID1)
    stop
end program





subroutine write3dnetcdfSimple(im,jm,kb,ncid,imid,jmid,klevid,var,ldf1,varname1)
!! write 3D data to netCDF file
    use poseidon_common_subroutines
    include "netcdf.inc"
    integer :: JMID,IMID,KLEVID,VARID
    integer :: VAR3DDIMS(3)
    real :: var(im,jm,kb)
    character varname1*50

    istatus = NF_REDEF(NCID)
    call define_variable_shape3D(VAR3DDIMS,IMID,JMID,KLEVID)
    write(*,*)ncid,imid,jmid,klevid
    istatus = NF_DEF_VAR(NCID,varname1(1:ldf1),NF_FLOAT,3,VAR3DDIMS,VARID)
    istatus = NF_ENDDEF(ncid, iret)
    istatus = nf_put_var_real(ncid,VARID,var)
    call check_err(istatus)
!    istatus = NF_CLOSE (NCID)
    write(*,*)'3-d Netcdf'
    return
end subroutine write3dnetcdfSimple  




subroutine write2dnetcdfSimple(im,jm,ncid,IMID,JMID,var,ldf1,varname1)
!! Write 2D data to netCDF file.
    use poseidon_common_subroutines
    include "netcdf.inc"
    integer :: JMID,IMID,VARID
    integer :: VAR2DDIMS(2)
    real :: var(im,jm)
    character varname1*50

    istatus = NF_REDEF(NCID)
    call define_variable_shape2D(VAR2DDIMS,IMID,JMID)
    istatus = NF_DEF_VAR(NCID,varname1(1:ldf1),NF_FLOAT,2,VAR2DDIMS,VARID)
    istatus = NF_ENDDEF(ncid, iret)
    istatus = nf_put_var_real(ncid,VARID,var)
    call check_err(istatus)
!    istatus = NF_CLOSE (NCID)
    write(*,*)'2-d Netcdf'
    return
end subroutine write2dnetcdfSimple




subroutine write0dnetcdfSimple(ncid,iscid,var,ldf1,varname1)
!! Write non-dimensional data to netCDF file.
    use poseidon_common_subroutines
    include "netcdf.inc"
    integer :: VARID
    integer :: VAR0DDIMS(1)
    real :: var
    character varname1*50

    VAR0DDIMS(1)=iscid
    istatus = NF_REDEF(NCID)
    istatus = NF_DEF_VAR(NCID,varname1(1:ldf1),NF_FLOAT,1,VAR0DDIMS,VARID)
    istatus = NF_ENDDEF(ncid, iret)
    istatus = nf_put_var_real(ncid,VARID,var)
    call check_err(istatus)
!    istatus = NF_CLOSE (NCID)
    return
end subroutine write0dnetcdfSimple


