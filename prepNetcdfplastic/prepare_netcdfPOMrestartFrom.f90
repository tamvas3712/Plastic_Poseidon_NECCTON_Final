program prepare_netcdf_restartFrom
!! Write NetCDF from restart file.
    use poseidon_common_subroutines
    include "netcdf.inc"
    include 'grid.h'
    real :: VAB(IM,JM),EL(IM,JM),ELB(IM,JM), &
    ETB(IM,JM),EGB(IM,JM),UTB(IM,JM),VTB(IM,JM), &
    UB(IM,JM,KB),W(IM,JM,KB),VB(IM,JM,KB), &
    TB(IM,JM,KB),SB(IM,JM,KB), &
    ADX2D(IM,JM),ADY2D(IM,JM),ADVUA(IM,JM), &
    ADVVA(IM,JM),KM(IM,JM,KB),KH(IM,JM,KB),KQ(IM,JM,KB),L(IM,JM,KB), &
    Q2(IM,JM,KB),Q2B(IM,JM,KB),AAM(IM,JM,KB),Q2L(IM,JM,KB), &
    Q2LB(IM,JM,KB),WUBOT(IM,JM),WVBOT(IM,JM),AAM2D(IM,JM), &
    UAB(IM,JM)
    integer :: ncid,time_varid,elb_varid,el_varid,et_varid,etb_varid, &
    egb_varid,utb_varid,ua_varid,va_varid,uab_varid,vab_varid, &
    wubot_varid,wvbot_varid,aam2d_varid,adx2d_varid,ady2d_varid, &
    advua_varid,advva_varid,u_varid,v_varid,ub_varid,vb_varid, &
    w_varid,t_varid,s_varid,tb_varid,sb_varid,rho_varid,km_varid, &
    kh_varid,kq_varid,l_varid,q2_varid,q2l_varid,q2b_varid,q2lb_varid, &
    aam_varid
    parameter (MINCHK=-900)
    integer :: NCID1,NCID2,NCID3
    character CFILE*128
    integer :: ldf1
    real ::  var(im,jm,kb)

!---Open NetCDF files
    status = NF_OPEN('restart0116.nc',0, ncid)
! get variables
    status=nf_inq_varid(ncid,'time',time_varid)
    status=nf_inq_varid(ncid,'elb',elb_varid)
    status=nf_inq_varid(ncid,'el',el_varid)
    status=nf_inq_varid(ncid,'et',et_varid)
    status=nf_inq_varid(ncid,'etb',etb_varid)
    status=nf_inq_varid(ncid,'egb',egb_varid)
    status=nf_inq_varid(ncid,'utb',utb_varid)

    status=nf_inq_varid(ncid,'ua',ua_varid)
    status=nf_inq_varid(ncid,'va',va_varid)
    status=nf_inq_varid(ncid,'uab',uab_varid)
    status=nf_inq_varid(ncid,'vab',vab_varid)
    status=nf_inq_varid(ncid,'wubot',wubot_varid)
    status=nf_inq_varid(ncid,'wvbot',wvbot_varid)
    status=nf_inq_varid(ncid,'aam2d',aam2d_varid)
    status=nf_inq_varid(ncid,'adx2d',adx2d_varid)
    status=nf_inq_varid(ncid,'ady2d',ady2d_varid)
    status=nf_inq_varid(ncid,'advua',advua_varid)
    status=nf_inq_varid(ncid,'advva',advva_varid)

    status=nf_inq_varid(ncid,'u',u_varid)
    status=nf_inq_varid(ncid,'v',v_varid)
    status=nf_inq_varid(ncid,'ub',ub_varid)
    status=nf_inq_varid(ncid,'vb',vb_varid)
    status=nf_inq_varid(ncid,'w',w_varid)

    status=nf_inq_varid(ncid,'t',t_varid)
    status=nf_inq_varid(ncid,'s',s_varid)
    status=nf_inq_varid(ncid,'tb',tb_varid)
    status=nf_inq_varid(ncid,'sb',sb_varid)
    status=nf_inq_varid(ncid,'rho',rho_varid)

    status=nf_inq_varid(ncid,'km',km_varid)
    status=nf_inq_varid(ncid,'kh',kh_varid)
    status=nf_inq_varid(ncid,'kq',kq_varid)
    status=nf_inq_varid(ncid,'l',l_varid)
    status=nf_inq_varid(ncid,'q2',q2_varid)
    status=nf_inq_varid(ncid,'q2b',q2b_varid)
    status=nf_inq_varid(ncid,'q2l',q2l_varid)
    status=nf_inq_varid(ncid,'q2lb',q2lb_varid)
    status=nf_inq_varid(ncid,'amm',aam_varid)
     

    status=nf_get_var_real(ncid,time_varid,time)
    status=nf_get_var_real(ncid,elb_varid,elb)
    status=nf_get_var_real(ncid,el_varid,el)
    status=nf_get_var_real(ncid,etb_varid,etb)
    status=nf_get_var_real(ncid,et_varid,et)
    status=nf_get_var_real(ncid,egb_varid,egb)

    status=nf_get_var_real(ncid,uab_varid,uab)
    status=nf_get_var_real(ncid,vab_varid,vab)
    status=nf_get_var_real(ncid,ua_varid,ua)
    status=nf_get_var_real(ncid,va_varid,va)
    status=nf_get_var_real(ncid,utb_varid,utb)
    status=nf_get_var_real(ncid,vtb_varid,vtb)

    status=nf_get_var_real(ncid,wubot_varid,wubot)
    status=nf_get_var_real(ncid,wvbot_varid,wvbot)
    status=nf_get_var_real(ncid,aam2d_varid,aam2d)
    status=nf_get_var_real(ncid,adx2d_varid,adx2d)
    status=nf_get_var_real(ncid,ady2d_varid,ady2d)
    status=nf_get_var_real(ncid,advua_varid,advua)
    status=nf_get_var_real(ncid,advva_varid,advva)

    status=nf_get_var_real(ncid,u_varid,u)
    status=nf_get_var_real(ncid,v_varid,v)
    status=nf_get_var_real(ncid,ub_varid,ub)
    status=nf_get_var_real(ncid,vb_varid,vb)
    status=nf_get_var_real(ncid,w_varid,w)

    status=nf_get_var_real(ncid,t_varid,t)
    status=nf_get_var_real(ncid,s_varid,s)
    status=nf_get_var_real(ncid,tb_varid,tb)
    status=nf_get_var_real(ncid,sb_varid,sb)
    status=nf_get_var_real(ncid,rho_varid,rho)

    status=nf_get_var_real(ncid,kh_varid,km)
    status=nf_get_var_real(ncid,kh_varid,kh)
    status=nf_get_var_real(ncid,kh_varid,kq)
    status=nf_get_var_real(ncid,l_varid,l)
    status=nf_get_var_real(ncid,q2_varid,q2)
    status=nf_get_var_real(ncid,q2b_varid,q2b)
    status=nf_get_var_real(ncid,q2l_varid,q2l)
    status=nf_get_var_real(ncid,q2lb_varid,q2lb)
     
    status=nf_get_var_real(ncid,aam_varid,aam)

    status=nf_close(ncid)

!---write RESTART
    do k=1,kb
        do j=1,jm
            do i=1,im
                rho(i,j,k)=(rho(i,j,k)*1025.+1000.-1025)/1000.
            enddo
        enddo
    enddo
    write(*,*)t(25,25,1)

    open(70,FILE='RESTART010116med20.18UTC',FORM='UNFORMATTED')
    write(70) TIME,COR,WUBOT,WVBOT,AAM2D,UA,UAB, &
    VA,VAB,EL,ELB,ET,ETB,EGB,UTB,VTB,U,UB,W,V
    write(70) VB,T,TB,S,SB
    write(70) RHO,ADX2D,ADY2D,ADVUA,ADVVA,KM,KH,KQ,L
    write(70) Q2,Q2B,AAM,Q2L,Q2LB
    close(70)

!    open(50,FILE='ts_med20.bin',FORM='UNFORMATTED')
!    write(50)T,S
!    close(50)
    stop
end program








subroutine write3dnetcdf(im,jm,kb,ncid,imid,jmid,klevid,var,ldf1,varname1)
    use poseidon_common_subroutines,only:define_variable_shape3D,check_err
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
end subroutine write3dnetcdf




subroutine write2dnetcdf(im,jm,ncid,IMID,JMID,var,ldf1,varname1)
    use poseidon_common_subroutines,only:define_variable_shape2D,check_err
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
end subroutine write2dnetcdf




subroutine write0dnetcdf(ncid,iscid,var,ldf1,varname1)
    use poseidon_common_subroutines,only:check_err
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
end subroutine write0dnetcdf



