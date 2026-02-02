! io_pnetcdf.F

! parallel NetCDF I/O

! ______________________________________________________________________
subroutine def_var_pnetcdf(ncid,name,nvdims,vdims,varid, &
    long_name,units,coords,lcoords)
!! -?? need to define
# include "mpif.h"
# include "pnetcdf.inc"
    integer :: vdims(nvdims)
    integer :: ncid,nvdims,varid
    logical :: lcoords
    character*(*) name,long_name,units,coords
    integer :: status
    integer(mpi_offset_kind) length
! define variable
    status=nfmpi_def_var(ncid,name,nf_float,nvdims,vdims,varid)
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)
! define attributes
    length=len(trim(long_name))
    status=nfmpi_put_att_text(ncid,varid,'long_name', &
    length,trim(long_name))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)

    length=len(trim(units))
    status=nfmpi_put_att_text(ncid,varid,'units',length,trim(units))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)
! add coordinates attribute, if necessary
    if(lcoords) then
        length=len(trim(coords))
        status=nfmpi_put_att_text(ncid,varid,'coordinates', &
        length,trim(coords))
        call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)
    end if
    return
end subroutine def_var_pnetcdf





subroutine handle_error_pnetcdf(routine,status,nf_noerr)
!! Subroutine to handle error.
    implicit none
    include 'pom.h'
    integer :: status,nf_noerr
    character*(*) routine
    if(status /= nf_noerr) then
        error_status=1
        if(my_task == master_task) write(*,'(/a,a)') &
        'Error: NetCDF routine ',routine
    end if
    return
end subroutine handle_error_pnetcdf

    





subroutine write_output_pnetcdf
!!  Write output data.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_out_file,str_tmp
    integer :: nprint
    integer :: time_dimid,x_dimid,y_dimid,z_dimid
    integer :: z_varid,zz_varid,dx_varid,dy_varid,east_c_varid, &
    east_e_varid,east_u_varid,east_v_varid,north_c_varid, &
    north_e_varid,north_u_varid,north_v_varid,rot_varid, &
    h_varid,fsm_varid,dum_varid,dvm_varid
    integer :: time_varid,uab_varid,vab_varid,elb_varid,u_varid,v_varid, &
    w_varid,t_varid,s_varid,rho_varid,kh_varid
    integer :: ncid,status
    integer :: vdims(4)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(4),edge(4)

! create netcdf file
!      nprint=(iint+time0*86400/dti)/iprint
    nprint=iint/iprint
    write(netcdf_out_file,'(''../out/'',a,''.'',i4.4,''.nc'')') &
    trim(netcdf_file),nprint
!      write(netcdf_out_file,'(''../out/'',a,''.nc'')')
!     $                                          trim(netcdf_file)

    if(my_task == 0) write(*,'(/''writing file '',a)') &
    trim(netcdf_out_file)
    write(*,*)pom_comm,netcdf_out_file
    status=nfmpi_create(pom_comm,netcdf_out_file, &
    nf_clobber+nf_64bit_offset,mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_out_file,status,nf_noerr)

! define global attributes
    length=len(trim(title))
    status=nfmpi_put_att_text(ncid,nf_global,'title',length, &
    trim(title))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)

    str_tmp='output file'
    length=len(trim(str_tmp))
    status=nfmpi_put_att_text(ncid,nf_global,'description',length, &
    trim(str_tmp))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)

! define dimensions
    length=1
    status=nfmpi_def_dim(ncid,'time',length,time_dimid)
    call handle_error_pnetcdf('nf_def_dim: time',status,nf_noerr)
    length=kb
    status=nfmpi_def_dim(ncid,'z',length,z_dimid)
    call handle_error_pnetcdf('nf_def_dim: z',status,nf_noerr)
    length=jm_global
    status=nfmpi_def_dim(ncid,'y',length,y_dimid)
    call handle_error_pnetcdf('nf_def_dim: y',status,nf_noerr)
    length=im_global
    status=nfmpi_def_dim(ncid,'x',length,x_dimid)
    call handle_error_pnetcdf('nf_def_dim: x',status,nf_noerr)

! define variables and their attributes
    vdims(1)=time_dimid
    str_tmp='days since '//time_start
    call def_var_pnetcdf(ncid,'time',1,vdims,time_varid, &
    'time',str_tmp,' ',.false.)

    vdims(1)=z_dimid
    call def_var_pnetcdf(ncid,'z',1,vdims,z_varid, &
    'sigma of cell face','sigma_level',' ',.false.)
    length=22
    status=nfmpi_put_att_text(ncid,z_varid,'standard_name', &
    length,'ocean_sigma_coordinate')
    length=26
    status=nfmpi_put_att_text(ncid,z_varid,'formula_terms', &
    length,'sigma: z eta: elb depth: h')
    call handle_error_pnetcdf('nf_put_att_text: z',status,nf_noerr)

    call def_var_pnetcdf(ncid,'zz',1,vdims,zz_varid, &
    'sigma of cell centre','sigma_level', ' ',.false.)
    length=22
    status=nfmpi_put_att_text(ncid,zz_varid,'standard_name', &
    length,'ocean_sigma_coordinate')
    length=27
    status=nfmpi_put_att_text(ncid,zz_varid,'formula_terms', &
    length,'sigma: zz eta: elb depth: h')
    call handle_error_pnetcdf('nf_put_att_text: zz',status,nf_noerr)

    vdims(1)=x_dimid
    vdims(2)=y_dimid
    call def_var_pnetcdf(ncid,'dx',2,vdims,dx_varid, &
    'grid increment in x','metre','east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'dy',2,vdims,dy_varid, &
    'grid increment in y','metre','east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'east_u',2,vdims,east_u_varid, &
    'easting of u-points','metre','east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'east_v',2,vdims,east_v_varid, &
    'easting of v-points','metre','east_v north_v',.true.)
    call def_var_pnetcdf(ncid,'east_e',2,vdims,east_e_varid, &
    'easting of elevation points','metre','east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'east_c',2,vdims,east_c_varid, &
    'easting of cell corners','metre','east_c north_c',.true.)
    call def_var_pnetcdf(ncid,'north_u',2,vdims,north_u_varid, &
    'northing of u-points','metre','east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'north_v',2,vdims,north_v_varid, &
    'northing of v-points','metre','east_v north_v',.true.)
    call def_var_pnetcdf(ncid,'north_e',2,vdims,north_e_varid, &
    'northing of elevation points','metre','east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'north_c',2,vdims,north_c_varid, &
    'northing of cell corners','metre','east_c north_c',.true.)
    call def_var_pnetcdf(ncid,'rot',2,vdims,rot_varid, &
    'Rotation angle of x-axis wrt. east','degree', &
    'east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'h',2,vdims,h_varid, &
    'undisturbed water depth','metre','east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'fsm',2,vdims,fsm_varid, &
    'free surface mask','dimensionless','east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'dum',2,vdims,dum_varid, &
    'u-velocity mask','dimensionless','east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'dvm',2,vdims,dvm_varid, &
    'v-velocity mask','dimensionless','east_v north_v',.true.)

    vdims(1)=x_dimid
    vdims(2)=y_dimid
    vdims(3)=time_dimid
    call def_var_pnetcdf(ncid,'uab',3,vdims,uab_varid, &
    'depth-averaged u','metre/sec','east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'vab',3,vdims,vab_varid, &
    'depth-averaged v','metre/sec','east_v north_v',.true.)
    call def_var_pnetcdf(ncid,'elb',3,vdims,elb_varid, &
    'surface elevation','metre','east_e north_e',.true.)

    vdims(1)=x_dimid
    vdims(2)=y_dimid
    vdims(3)=z_dimid
    vdims(4)=time_dimid
    call def_var_pnetcdf(ncid,'u',4,vdims,u_varid, &
    'x-velocity','metre/sec','east_u north_u zz',.true.)
    call def_var_pnetcdf(ncid,'v',4,vdims,v_varid, &
    'y-velocity','metre/sec', 'east_v north_v zz',.true.)
    call def_var_pnetcdf(ncid,'w',4,vdims,w_varid, &
    'z-velocity','metre/sec','east_e north_e z',.true.)
    call def_var_pnetcdf(ncid,'t',4,vdims,t_varid, &
    'potential temperature','K','east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'s',4,vdims,s_varid, &
    'salinity x rho / rhoref','PSS','east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'rho',4,vdims,rho_varid, &
    '(density-1000)/rhoref','dimensionless', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'kh',4,vdims,kh_varid, &
    'vertical diffusivity','m2/s', &
    'east_e north_e zz',.true.)

! end definitions
    status=nfmpi_enddef(ncid)
    call handle_error_pnetcdf('nf_enddef: output',status,nf_noerr)

! write data
    start(1)=1
    edge(1)=1
    status=nfmpi_put_vara_real_all(ncid,time_varid,start,edge,time)
    call handle_error_pnetcdf('nf_put_vara_real:time',status,nf_noerr)

    start(1)=1
    edge(1)=kb
    status=nfmpi_put_vara_real_all(ncid,z_varid,start,edge,z)
    call handle_error_pnetcdf('nf_put_var_real: z',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,zz_varid,start,edge,zz)
    call handle_error_pnetcdf('nf_put_var_real: zz',status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    edge(1)=im
    edge(2)=jm
    status=nfmpi_put_vara_real_all(ncid,dx_varid,start,edge,dx)
    call handle_error_pnetcdf('nf_put_var_real: dx',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,dy_varid,start,edge,dy)
    call handle_error_pnetcdf('nf_put_var_real: dy',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,east_u_varid,start,edge, &
    east_u)
    call handle_error_pnetcdf('nf_put_var_real: east_u',status, &
    nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,east_v_varid,start,edge, &
    east_v)
    call handle_error_pnetcdf('nf_put_var_real: east_v',status, &
    nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,east_e_varid,start,edge, &
    east_e)
    call handle_error_pnetcdf('nf_put_var_real: east_e',status, &
    nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,east_c_varid,start,edge, &
    east_c)
    call handle_error_pnetcdf('nf_put_var_real: east_c',status, &
    nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,north_u_varid,start,edge, &
    north_u)
    call handle_error_pnetcdf('nf_put_var_real: north_u',status, &
    nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,north_v_varid,start,edge, &
    north_v)
    call handle_error_pnetcdf('nf_put_var_real: north_v',status, &
    nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,north_e_varid,start,edge, &
    north_e)
    call handle_error_pnetcdf('nf_put_var_real: north_e',status, &
    nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,north_c_varid,start,edge, &
    north_c)
    call handle_error_pnetcdf('nf_put_var_real: north_c',status, &
    nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,rot_varid,start,edge,rot)
    call handle_error_pnetcdf('nf_put_var_real: rot',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,h_varid,start,edge,h)
    call handle_error_pnetcdf('nf_put_var_real: h',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,fsm_varid,start,edge,fsm)
    call handle_error_pnetcdf('nf_put_var_real: fsm',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,dum_varid,start,edge,dum)
    call handle_error_pnetcdf('nf_put_var_real: dum',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,dvm_varid,start,edge,dvm)
    call handle_error_pnetcdf('nf_put_var_real: dvm',status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=1
    status=nfmpi_put_vara_real_all(ncid,uab_varid,start,edge,uab)
    call handle_error_pnetcdf('nf_put_vara_real: uab',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,vab_varid,start,edge,vab)
    call handle_error_pnetcdf('nf_put_vara_real: vab',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,elb_varid,start,edge,elb)
    call handle_error_pnetcdf('nf_put_vara_real: elb',status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    start(4)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=kb
    edge(4)=1
    status=nfmpi_put_vara_real_all(ncid,u_varid,start,edge,u)
    call handle_error_pnetcdf('nf_put_vara_real: u',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,v_varid,start,edge,v)
    call handle_error_pnetcdf('nf_put_vara_real: v',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,w_varid,start,edge,w)
    call handle_error_pnetcdf('nf_put_vara_real: w',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,t_varid,start,edge,t)
    call handle_error_pnetcdf('nf_put_vara_real: t',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,s_varid,start,edge,s)
    call handle_error_pnetcdf('nf_put_vara_real: s',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,rho_varid,start,edge,rho)
    call handle_error_pnetcdf('nf_put_vara_real: rho',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,kh_varid,start,edge,kh)
    call handle_error_pnetcdf('nf_put_vara_real: kh',status,nf_noerr)


! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close: output',status,nf_noerr)

    return
end subroutine write_output_pnetcdf




! ______________________________________________________________________
subroutine write_restart_pnetcdf
!!  Write data to a netCDF file for a seamless restart of the simulation.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_out_file,str_tmp
    integer :: nprint
    integer :: ncid,status
    integer :: time_dimid,x_dimid,y_dimid,z_dimid
    integer :: time_varid,wubot_varid,wvbot_varid,aam2d_varid,ua_varid, &
    uab_varid,va_varid,vab_varid,el_varid,elb_varid,et_varid, &
    etb_varid,egb_varid,utb_varid,vtb_varid,u_varid,ub_varid, &
    w_varid,v_varid,vb_varid,t_varid,tb_varid,s_varid, &
    sb_varid,rho_varid,adx2d_varid,ady2d_varid,advua_varid, &
    advva_varid,km_varid,kh_varid,kq_varid,l_varid,q2_varid, &
    q2b_varid,aam_varid,q2l_varid,q2lb_varid
    integer :: vdims(3)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3)

! create netcdf restart file
!      nprint=(iint+time0*86400/dti)/irestart
    nprint=iint/irestart
!      write(netcdf_out_file,'(''../out/'',a,''.'',i4.4,''.nc'')')
!     $                                       trim(write_rst_file),nprint
    write(netcdf_out_file,'(''../out/'',a,''.nc'')') &
    trim(write_rst_file)

    if(my_task == 0) write(*,'(/''writing file '',a)') &
    trim(netcdf_out_file)
    status=nfmpi_create(pom_comm,netcdf_out_file, &
    nf_clobber+nf_64bit_offset,mpi_info_null,ncid)
    call handle_error_pnetcdf('nf_create',status,nf_noerr)

! define global attributes
    length=len(trim(title))
    status=nfmpi_put_att_text(ncid,nf_global,'title',length, &
    trim(title))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)

    str_tmp='restart file'
    length=len(trim(str_tmp))
    status=nfmpi_put_att_text(ncid,nf_global,'description',length, &
    trim(str_tmp))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)
! define dimensions
    length=1
    status=nfmpi_def_dim(ncid,'time',length,time_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=kb
    status=nfmpi_def_dim(ncid,'z',length,z_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=jm_global
    status=nfmpi_def_dim(ncid,'y',length,y_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=im_global
    status=nfmpi_def_dim(ncid,'x',length,x_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

! define variables and their attributes
    vdims(1)=time_dimid
    str_tmp='days since '//time_start
    call def_var_pnetcdf(ncid,'time',1,vdims,time_varid, &
    'time',str_tmp,' ',.false.)

    vdims(1)=x_dimid
    vdims(2)=y_dimid
    call def_var_pnetcdf(ncid,'wubot',2,vdims,wubot_varid, &
    'x-momentum flux at the bottom', &
    'metre^2/sec^2', &
    'east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'wvbot',2,vdims,wvbot_varid, &
    'y-momentum flux at the bottom', &
    'metre^2/sec^2', &
    'east_v north_v',.true.)
    call def_var_pnetcdf(ncid,'aam2d',2,vdims,aam2d_varid, &
    'vertical average of aam', &
    'metre^2/sec', &
    'east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'ua',2,vdims,ua_varid, &
    'vertical mean of u', &
    'metre/sec', &
    'east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'uab',2,vdims,uab_varid, &
    'vertical mean of u at time -dt', &
    'metre/sec', &
    'east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'va',2,vdims,va_varid, &
    'vertical mean of v', &
    'metre/sec', &
    'east_v north_v',.true.)
    call def_var_pnetcdf(ncid,'vab',2,vdims,vab_varid, &
    'vertical mean of v at time -dt', &
    'metre/sec', &
    'east_v north_v',.true.)
    call def_var_pnetcdf(ncid,'el',2,vdims,el_varid, &
    'surface elevation in external mode', &
    'metre', &
    'east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'elb',2,vdims,elb_varid, &
    'surface elevation in external mode at -dt', &
    'metre', &
    'east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'et',2,vdims,et_varid, &
    'surface elevation in internal mode', &
    'metre', &
    'east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'etb',2,vdims,etb_varid, &
    'surface elevation in internal mode at -dt', &
    'metre', &
    'east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'egb',2,vdims,egb_varid, &
    'surface elevation for pres. grad. at -dt', &
    'metre', &
    'east_e north_e',.true.)
    call def_var_pnetcdf(ncid,'utb',2,vdims,utb_varid, &
    'ua time averaged over dti', &
    'metre/sec', &
    'east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'vtb',2,vdims,vtb_varid, &
    'va time averaged over dti', &
    'metre/sec', &
    'east_v north_v',.true.)
    call def_var_pnetcdf(ncid,'adx2d',2,vdims,adx2d_varid, &
    'vertical integral of advx', &
    '-', &
    'east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'ady2d',2,vdims,ady2d_varid, &
    'vertical integral of advy', &
    '-', &
    'east_v north_v',.true.)
    call def_var_pnetcdf(ncid,'advua',2,vdims,advua_varid, &
    'sum of 2nd, 3rd and 4th terms in eq (18)', &
    '-', &
    'east_u north_u',.true.)
    call def_var_pnetcdf(ncid,'advva',2,vdims,advva_varid, &
    'sum of 2nd, 3rd and 4th terms in eq (19)', &
    '-', &
    'east_v north_v',.true.)

    vdims(1)=x_dimid
    vdims(2)=y_dimid
    vdims(3)=z_dimid
    call def_var_pnetcdf(ncid,'u',3,vdims,u_varid, &
    'x-velocity', &
    'metre/sec', &
    'east_u north_u zz',.true.)
    call def_var_pnetcdf(ncid,'ub',3,vdims,ub_varid, &
    'x-velocity at time -dt', &
    'metre/sec', &
    'east_u north_u zz',.true.)
    call def_var_pnetcdf(ncid,'v',3,vdims,v_varid, &
    'y-velocity', &
    'metre/sec', &
    'east_v north_v zz',.true.)
    call def_var_pnetcdf(ncid,'vb',3,vdims,vb_varid, &
    'y-velocity at time -dt', &
    'metre/sec', &
    'east_v north_v zz',.true.)
    call def_var_pnetcdf(ncid,'w',3,vdims,w_varid, &
    'sigma-velocity', &
    'metre/sec', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'t',3,vdims,t_varid, &
    'potential temperature', &
    'K', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'tb',3,vdims,tb_varid, &
    'potential temperature at time -dt', &
    'K', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'s',3,vdims,s_varid, &
    'salinity x rho / rhoref', &
    'PSS', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'sb',3,vdims,sb_varid, &
    'salinity x rho / rhoref at time -dt', &
    'PSS', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'rho',3,vdims,rho_varid, &
    '(density-1000)/rhoref', &
    'dimensionless', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'km',3,vdims,km_varid, &
    'vertical kinematic viscosity', &
    'metre^2/sec', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'kh',3,vdims,kh_varid, &
    'vertical diffusivity', &
    'metre^2/sec', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'kq',3,vdims,kq_varid, &
    'kq', &
    'metre^2/sec', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'l',3,vdims,l_varid, &
    'turbulence length scale', &
    '-', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'q2',3,vdims,q2_varid, &
    'twice the turbulent kinetic energy', &
    'metre^2/sec^2', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'q2b',3,vdims,q2b_varid, &
    'twice the turbulent kinetic energy at -dt', &
    'metre^2/sec^2', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'aam',3,vdims,aam_varid, &
    'horizontal kinematic viscosity', &
    'metre^2/sec', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'q2l',3,vdims,q2l_varid, &
    'q2 x l', &
    'metre^3/sec^2', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'q2lb',3,vdims,q2lb_varid, &
    'q2 x l at time -dt', &
    'metre^3/sec^2', &
    'east_e north_e zz',.true.)

! end definitions
    status=nfmpi_enddef(ncid)
    call handle_error_pnetcdf('nf_enddef',status,nf_noerr)

! write data
    start(1)=1
    edge(1)=1
    status=nfmpi_put_vara_real_all(ncid,time_varid,start,edge,time)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    edge(1)=im
    edge(2)=jm
    status=nfmpi_put_vara_real_all(ncid,wubot_varid,start,edge,wubot)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,wvbot_varid,start,edge,wvbot)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,aam2d_varid,start,edge,aam2d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,ua_varid,start,edge,ua)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,uab_varid,start,edge,uab)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,va_varid,start,edge,va)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,vab_varid,start,edge,vab)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,el_varid,start,edge,el)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,elb_varid,start,edge,elb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,et_varid,start,edge,et)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,etb_varid,start,edge,etb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,egb_varid,start,edge,egb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,utb_varid,start,edge,utb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,vtb_varid,start,edge,vtb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,adx2d_varid,start,edge,adx2d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,ady2d_varid,start,edge,ady2d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,advua_varid,start,edge,advua)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,advva_varid,start,edge,advva)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=kb
    status=nfmpi_put_vara_real_all(ncid,u_varid,start,edge,u)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,ub_varid,start,edge,ub)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,v_varid,start,edge,v)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,vb_varid,start,edge,vb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,w_varid,start,edge,w)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,t_varid,start,edge,t)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,tb_varid,start,edge,tb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,s_varid,start,edge,s)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,sb_varid,start,edge,sb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,rho_varid,start,edge,rho)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,km_varid,start,edge,km)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,kh_varid,start,edge,kh)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,kq_varid,start,edge,kq)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,l_varid,start,edge,l)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,q2_varid,start,edge,q2)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,q2b_varid,start,edge,q2b)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,aam_varid,start,edge,aam)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,q2l_varid,start,edge,q2l)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,q2lb_varid,start,edge,q2lb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
end subroutine write_restart_pnetcdf

subroutine write_state_pnetcdf(imem) !KTSIARAS
!!  Write data for the current state of the simulation, by creating a netCDF restart file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_out_file,str_tmp
    integer :: nprint
    integer :: ncid,status
    integer :: time_dimid,x_dimid,y_dimid,z_dimid, &
    nstate_3d_dimid,nstate_2d_dimid

    integer :: time_varid,varp_varid,varb_varid

    integer :: vdims1(3),vdims2(4),vdims3(3),vdims4(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start1(3),edge1(3)
    integer(mpi_offset_kind) start2(4),edge2(4)
    integer(mpi_offset_kind) start3(3),edge3(3)
    integer(mpi_offset_kind) start4(2),edge4(2)
    integer :: imem,i,j,k
    character(120) :: state_file

    state_file='state'
    write(*,*)'NSTATE_2D',nstate_2d
! create netcdf restart file
!      nprint=(iint+time0*86400/dti)/irestart
    nprint=iint/irestart
    write(netcdf_out_file,'(''../out/'',a,i2.2,''.nc'')') &
    trim(state_file),imem
    if(my_task == 0) write(*,'(/''writing file '',a)') &
    trim(netcdf_out_file)
    status=nfmpi_create(pom_comm,netcdf_out_file, &
    nf_clobber+nf_64bit_offset,mpi_info_null,ncid)
    call handle_error_pnetcdf('nf_create',status,nf_noerr)

! define global attributes
    length=len(trim(title))
    status=nfmpi_put_att_text(ncid,nf_global,'title',length, &
    trim(title))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)

    str_tmp='ecology restart file'
    length=len(trim(str_tmp))
    status=nfmpi_put_att_text(ncid,nf_global,'description',length, &
    trim(str_tmp))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)
! define dimensions
! define dimensions
    length=kb-1
    status=nfmpi_def_dim(ncid,'z',length,z_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=jm_global
    status=nfmpi_def_dim(ncid,'y',length,y_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=im_global
    status=nfmpi_def_dim(ncid,'x',length,x_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=nstate_3d
    status=nfmpi_def_dim(ncid,'nstate_3d',length,nstate_3d_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=nstate_2d
    status=nfmpi_def_dim(ncid,'nstate_2d',length,nstate_2d_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

! define variables and their attributes

    vdims1(1)=x_dimid
    vdims1(2)=y_dimid
    vdims1(3)=nstate_2d_dimid
    call def_var_pnetcdf(ncid,'varb',3,vdims1,varb_varid, &
    '2d state variables', &
    'various', &
    'east_e north_e',.true.)

    vdims2(1)=x_dimid
    vdims2(2)=y_dimid
    vdims2(3)=z_dimid
    vdims2(4)=nstate_3d_dimid
    call def_var_pnetcdf(ncid,'varp',4,vdims2,varp_varid, &
    '3d state variables', &
    'various', &
    'east_e north_e zz',.true.)

! end definitions
    status=nfmpi_enddef(ncid)
    call handle_error_pnetcdf('nf_enddef',status,nf_noerr)

    do j=1,jm
        do i=1,im
            do k=1,kb-1
                varp(i,j,k,1)=t(i,j,k)
                varp(i,j,k,2)=s(i,j,k)
                varp(i,j,k,3)=u(i,j,k)
                varp(i,j,k,4)=v(i,j,k)
                varp(i,j,k,5)=q2(i,j,k)
                varp(i,j,k,6)=q2l(i,j,k)
            enddo
        enddo
    enddo

    do j=1,jm
        do i=1,im
        !         varb(i,j,1)=et(i,j)
        !          varb(i,j,2)=el(i,j)
        !          varb(i,j,3)=egb(i,j)
        !          varb(i,j,4)=utb(i,j)
        !          varb(i,j,5)=vtb(i,j)
        !          varb(i,j,6)=ua(i,j)
        !          varb(i,j,7)=va(i,j)
            varb(i,j,1)=el(i,j)
            varb(i,j,2)=ua(i,j)
            varb(i,j,3)=va(i,j)
        enddo
    enddo

! write data

    start1(1)=i_global(1)
    start1(2)=j_global(1)
    start1(3)=1
    edge1(1)=im
    edge1(2)=jm
    edge1(3)=nstate_2d
    status=nfmpi_put_vara_real_all(ncid,varb_varid,start1,edge1,varb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start2(1)=i_global(1)
    start2(2)=j_global(1)
    start2(3)=1
    start2(4)=1
    edge2(1)=im
    edge2(2)=jm
    edge2(3)=kb-1
    edge2(4)=nstate_3d
    status=nfmpi_put_vara_real_all(ncid,varp_varid,start2,edge2,varp)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
end subroutine write_state_pnetcdf


subroutine read_state_pnetcdf(imem)  !KTSIARAS
!!  Read initial temperature and salinity from a netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: varid,varbid
    integer :: vdims(4)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start1(4),edge1(4),start2(3),edge2(3)
    integer :: imem,i,j,k
    character(120) :: state_file

    state_file='state'

! open netcdf file
    write(netcdf_ic_file,'(''../in/'',a,i2.2,''.nc'')') &
    trim(state_file),imem

    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'varp',varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:varp',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'varb',varbid)
    call handle_error_pnetcdf('nfmpi_inq_varid:varb',status,nf_noerr)

! get data
    start1(1)=i_global(1)
    start1(2)=j_global(1)
    start1(3)=1
    start1(4)=1
    edge1(1)=im
    edge1(2)=jm
    edge1(3)=kb-1
    edge1(4)=nstate_3d
    status=nfmpi_get_vara_real_all(ncid,varid,start1,edge1,varp)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all-varp', &
    status,nf_noerr)
    start2(1)=i_global(1)
    start2(2)=j_global(1)
    start2(3)=1
    edge2(1)=im
    edge2(2)=jm
    edge2(3)=nstate_2d

    status=nfmpi_get_vara_real_all(ncid,varbid,start2,edge2,varb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all-varb', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

#ifdef sshassim
    do j=1,jm
        do i=1,im
            do k=1,kb-1
                t(i,j,k)=varp(i,j,k,1)
                tb(i,j,k)=t(i,j,k)
            !          s(i,j,k)=varp(i,j,k,2)
            !          sb(i,j,k)=s(i,j,k)
                u(i,j,k)=varp(i,j,k,3)
                ub(i,j,k)=u(i,j,k)
                v(i,j,k)=varp(i,j,k,4)
                vb(i,j,k)=v(i,j,k)
            !          q2(i,j,k)=varp(i,j,k,5)
            !          q2b(i,j,k)=q2(i,j,k)
            !          q2l(i,j,k)=varp(i,j,k,6)
            !          q2lb(i,j,k)=q2l(i,j,k)
            enddo
            t(i,j,kb)=t(i,j,kb-1)
            tb(i,j,kb)=tb(i,j,kb-1)
        !          s(i,j,kb)=s(i,j,kb-1)
        !          sb(i,j,kb)=sb(i,j,kb-1)
        !          q2(i,j,kb)=q2(i,j,kb-1)
        !          q2b(i,j,kb)=q2b(i,j,kb-1)
        !          q2l(i,j,kb)=q2l(i,j,kb-1)
        !          q2lb(i,j,kb)=q2lb(i,j,kb-1)
        enddo
    enddo
    do j=1,jm
        do i=1,im
        !          et(i,j)=varb(i,j,1)
        !          etb(i,j)=et(i,j)
        !          dt(i,j)=h(i,j)+et(i,j)

        !          el(i,j)=varb(i,j,2)
        !          elb(i,j)=el(i,j)
        !          d(i,j)=h(i,j)+el(i,j)

        !          egb(i,j)=varb(i,j,3)

        !          utb(i,j)=varb(i,j,4)
        !          vtb(i,j)=varb(i,j,5)

        !          ua(i,j)=varb(i,j,6)
        !          uab(i,j)=ua(i,j)

        !          va(i,j)=varb(i,j,7)
        !          vab(i,j)=va(i,j)

            el(i,j)=varb(i,j,1)
            elb(i,j)=el(i,j)
            d(i,j)=h(i,j)+el(i,j)

            ua(i,j)=varb(i,j,2)
            uab(i,j)=ua(i,j)
            va(i,j)=varb(i,j,3)
            vab(i,j)=va(i,j)

            et(i,j)=el(i,j)
            etb(i,j)=et(i,j)
            dt(i,j)=h(i,j)+et(i,j)

            egb(i,j)=el(i,j)
            utb(i,j)=ua(i,j)
            vtb(i,j)=va(i,j)
            egb(i,j)=el(i,j)*ispi
            utb(i,j)=ua(i,j)*(d(i,j)+d(i-1,j))*isp2i
            vtb(i,j)=va(i,j)*(d(i,j)+d(i,j-1))*isp2i

        enddo
    enddo
#endif
    do k=1,kbm1
        do j=2,jmm1
            do i=2,imm1
                aam(i,j,k)=horcon*dx(i,j)*dy(i,j) &
                *sqrt( ((u(i+1,j,k)-u(i,j,k))/dx(i,j))**2 &
                +((v(i,j+1,k)-v(i,j,k))/dy(i,j))**2 &
                +.5e0*(.25e0*(u(i,j+1,k)+u(i+1,j+1,k) &
                -u(i,j-1,k)-u(i+1,j-1,k)) &
                /dy(i,j) &
                +.25e0*(v(i+1,j,k)+v(i+1,j+1,k) &
                -v(i-1,j,k)-v(i-1,j+1,k)) &
                /dx(i,j)) **2)
            end do
        end do
    end do
    call exchange3d_mpi(aam(:,:,1:kbm1),im,jm,kbm1)

    call dens(s,t,rho)

! all exchange2d_mpi(adx2d,im,jm)   !KTSIARAS

    write(*,*)'TEST-STATE',t(340,40,1),s(340,40,1),u(340,40,1), &
    v(340,40,1),q2(340,40,2),q2l(340,40,2),el(340,40),ua(340,40), &
    va(340,40)

    return
end subroutine read_state_pnetcdf


subroutine write_hydroibm_pnetcdf(icreate)
!!  Write output data of the hydrodynamics in regards to the individual based model to the *.hydroibm.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_out_file,str_tmp
    integer :: nprint
    integer :: time_dimid,x_dimid,y_dimid,z_dimid
    integer :: z_varid,zz_varid,dx_varid,dy_varid,east_c_varid, &
    east_e_varid,east_u_varid,east_v_varid,north_c_varid, &
    north_e_varid,north_u_varid,north_v_varid,rot_varid, &
    h_varid,fsm_varid,dum_varid,dvm_varid
    integer :: time_varid,uab_varid,vab_varid,elb_varid,u_varid,v_varid, &
    w_varid,t_varid,s_varid,rho_varid,kh_varid,aam_varid
    integer :: ncid,status
    integer :: vdims(4)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(4),edge(4)
    integer :: icreate

    save ncid,time_dimid,x_dimid,y_dimid,z_dimid,u_varid,v_varid, &
    w_varid,t_varid,kh_varid,aam_varid

! create netcdf file
!      nprint=(iint+time0*86400/dti)/iprint
    nprint=iint/iprint
    write(*,*)'HYDROIBM',iint,nprint,time
!      write(netcdf_out_file,'(''../out/'',a,''.'',i4.4,''.nc'')')
!    $                                          trim(netcdf_file),nprint
    write(netcdf_out_file,'(''../out/'',a,''.'',''hydroibm.nc'')') &
    trim(netcdf_file)
!      write(netcdf_out_file,'(''../out/'',a,''.nc'')')
!     $                                          trim(netcdf_file)

    if(my_task == 0) write(*,'(/''writing file '',a)') &
    trim(netcdf_out_file)

    write(*,*)'OK',nprint,icreate

    if(icreate == 0)goto 123
    status=nfmpi_create(pom_comm,netcdf_out_file, &
    nf_clobber+nf_64bit_offset,mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_out_file,status,nf_noerr)


    write(*,*)'OK1'

! define global attributes
    length=len(trim(title))
    status=nfmpi_put_att_text(ncid,nf_global,'title',length, &
    trim(title))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)

    str_tmp='output file'
    length=len(trim(str_tmp))
    status=nfmpi_put_att_text(ncid,nf_global,'description',length, &
    trim(str_tmp))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)

! define dimensions
    length=9
    status=nfmpi_def_dim(ncid,'time',length,time_dimid)
    call handle_error_pnetcdf('nf_def_dim: time',status,nf_noerr)
    length=kb
    status=nfmpi_def_dim(ncid,'z',length,z_dimid)
    call handle_error_pnetcdf('nf_def_dim: z',status,nf_noerr)
    length=jm_global
    status=nfmpi_def_dim(ncid,'y',length,y_dimid)
    call handle_error_pnetcdf('nf_def_dim: y',status,nf_noerr)
    length=im_global
    status=nfmpi_def_dim(ncid,'x',length,x_dimid)
    call handle_error_pnetcdf('nf_def_dim: x',status,nf_noerr)

! define variables and their attributes
    vdims(1)=time_dimid
    str_tmp='days since '//time_start
    call def_var_pnetcdf(ncid,'time',1,vdims,time_varid, &
    'time',str_tmp,' ',.false.)


    vdims(1)=x_dimid
    vdims(2)=y_dimid
    vdims(3)=time_dimid
    call def_var_pnetcdf(ncid,'elb',3,vdims,elb_varid, &
    'ssh','metre','east_e north_e zz',.true.)

    vdims(1)=x_dimid
    vdims(2)=y_dimid
    vdims(3)=z_dimid
    vdims(4)=time_dimid
    call def_var_pnetcdf(ncid,'u',4,vdims,u_varid, &
    'x-velocity','metre/sec','east_u north_u zz',.true.)
    call def_var_pnetcdf(ncid,'v',4,vdims,v_varid, &
    'y-velocity','metre/sec', 'east_v north_v zz',.true.)
    call def_var_pnetcdf(ncid,'w',4,vdims,w_varid, &
    'z-velocity','metre/sec','east_e north_e z',.true.)
    call def_var_pnetcdf(ncid,'t',4,vdims,t_varid, &
    'potential temperature','K','east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'s',4,vdims,s_varid, &
    'salinity','psu','east_e north_e zz',.true.)

    call def_var_pnetcdf(ncid,'aam',4,vdims,aam_varid, &
    'horizontal diffusivity','m2/s', &
    'east_e north_e zz',.true.)
    call def_var_pnetcdf(ncid,'kh',4,vdims,kh_varid, &
    'vertical diffusivity','m2/s', &
    'east_e north_e zz',.true.)

! end definitions
    status=nfmpi_enddef(ncid)
    call handle_error_pnetcdf('nf_enddef: output',status,nf_noerr)

123 continue

!      status=nfmpi_open(pom_comm,netcdf_out_file,write,
!     $mpi_info_null,ncid)
!      call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! write data
    start(1)=nprint+1
    edge(1)=1
    status=nfmpi_put_vara_real_all(ncid,time_varid,start,edge,time)
    call handle_error_pnetcdf('nf_put_vara_real:time',status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=nprint+1
    edge(1)=im
    edge(2)=jm
    edge(3)=1
    status=nfmpi_put_vara_real_all(ncid,elb_varid,start,edge,elb)
    call handle_error_pnetcdf('nf_put_vara_real: elb',status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    start(4)=nprint+1
    edge(1)=im
    edge(2)=jm
    edge(3)=kb
    edge(4)=1
    status=nfmpi_put_vara_real_all(ncid,u_varid,start,edge,u)
    call handle_error_pnetcdf('nf_put_vara_real: u',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,v_varid,start,edge,v)
    call handle_error_pnetcdf('nf_put_vara_real: v',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,w_varid,start,edge,w)
    call handle_error_pnetcdf('nf_put_vara_real: w',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,t_varid,start,edge,t)
    call handle_error_pnetcdf('nf_put_vara_real: t',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,s_varid,start,edge,s)
    call handle_error_pnetcdf('nf_put_vara_real: s',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,aam_varid,start,edge,aam)
    call handle_error_pnetcdf('nf_put_vara_real: aam',status,nf_noerr)
    status=nfmpi_put_vara_real_all(ncid,kh_varid,start,edge,kh)
    call handle_error_pnetcdf('nf_put_vara_real: kh',status,nf_noerr)

! close file
!      status=nfmpi_close(ncid)
!      call handle_error_pnetcdf('nf_close: output',status,nf_noerr)

    return
end subroutine write_hydroibm_pnetcdf



subroutine write_ecologyrestart_pnetcdf !KTSIARAS
!!  Write ecology data for a seamless restart, by writing an ecology *.*.eco.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_out_file,str_tmp
    integer :: nprint
    integer :: ncid,status
    integer :: time_dimid,x_dimid,y_dimid,z_dimid, &
    pstate_dimid,bstate_dimid

    integer :: time_varid,varp_varid,varb_varid
    integer :: chl_varid,netpp_varid,prodb1_varid,xeps_varid,eir_varid, &
    phx_varid,pco2w_varid,fo3ptc_varid,fpto3c_varid,fairmg_varid

    integer :: vdims1(3),vdims2(4),vdims3(3),vdims4(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start1(3),edge1(3)
    integer(mpi_offset_kind) start2(4),edge2(4)
    integer(mpi_offset_kind) start3(3),edge3(3)
    integer(mpi_offset_kind) start4(2),edge4(2)


! create netcdf restart file
!      nprint=(iint+time0*86400/dti)/irestart
    nprint=iint/irestart
!      write(netcdf_out_file,'(''../out/'',a,''.'',i4.4,''eco.nc'')')
!     $                                       trim(write_rst_file),nprint
    write(netcdf_out_file,'(''../out/'',a,''.'',''eco.nc'')') &
    trim(write_rst_file)
    if(my_task == 0) write(*,'(/''writing file '',a)') &
    trim(netcdf_out_file)
    status=nfmpi_create(pom_comm,netcdf_out_file, &
    nf_clobber+nf_64bit_offset,mpi_info_null,ncid)
    call handle_error_pnetcdf('nf_create',status,nf_noerr)

! define global attributes
    length=len(trim(title))
    status=nfmpi_put_att_text(ncid,nf_global,'title',length, &
    trim(title))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)

    str_tmp='ecology restart file'
    length=len(trim(str_tmp))
    status=nfmpi_put_att_text(ncid,nf_global,'description',length, &
    trim(str_tmp))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)
! define dimensions
    length=kb-1
    status=nfmpi_def_dim(ncid,'z',length,z_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=jm_global
    status=nfmpi_def_dim(ncid,'y',length,y_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=im_global
    status=nfmpi_def_dim(ncid,'x',length,x_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=p_state
    status=nfmpi_def_dim(ncid,'p_state',length,pstate_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=b_state
    status=nfmpi_def_dim(ncid,'b_state',length,bstate_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

! define variables and their attributes

    vdims1(1)=x_dimid
    vdims1(2)=y_dimid
    vdims1(3)=bstate_dimid
    call def_var_pnetcdf(ncid,'varb',3,vdims1,varb_varid, &
    'benthic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e',.true.)

    vdims2(1)=x_dimid
    vdims2(2)=y_dimid
    vdims2(3)=z_dimid
    vdims2(4)=pstate_dimid
    call def_var_pnetcdf(ncid,'varp',4,vdims2,varp_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

! end definitions
    status=nfmpi_enddef(ncid)
    call handle_error_pnetcdf('nf_enddef',status,nf_noerr)

! write data

    start1(1)=i_global(1)
    start1(2)=j_global(1)
    start1(3)=1
    edge1(1)=im
    edge1(2)=jm
    edge1(3)=b_state
    status=nfmpi_put_vara_real_all(ncid,varb_varid,start1,edge1,varb)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start2(1)=i_global(1)
    start2(2)=j_global(1)
    start2(3)=1
    start2(4)=1
    edge2(1)=im
    edge2(2)=jm
    edge2(3)=kb-1
    edge2(4)=p_state
    status=nfmpi_put_vara_real_all(ncid,varp_varid,start2,edge2,varp)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
end subroutine write_ecologyrestart_pnetcdf

    subroutine write_ecologydiagn_pnetcdf !KTSIARAS
!!  Write ?? ecology data in *.*.ecodiagn.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_out_file,str_tmp
    integer :: nprint
    integer :: ncid,status
    integer :: time_dimid,x_dimid,y_dimid,z_dimid, &
    pstate_dimid,bstate_dimid

    integer :: time_varid,varp_varid,varb_varid
    integer :: chl_varid,netpp_varid,prodb1_varid,xeps_varid,eir_varid, &
    phx_varid,pco2w_varid,fo3ptc_varid,fpto3c_varid,fairmg_varid

    integer :: vdims1(3),vdims2(4),vdims3(3),vdims4(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start1(3),edge1(3)
    integer(mpi_offset_kind) start2(4),edge2(4)
    integer(mpi_offset_kind) start3(3),edge3(3)
    integer(mpi_offset_kind) start4(2),edge4(2)

! create netcdf restart file
!      nprint=(iint+time0*86400/dti)/irestart
    nprint=iint/irestart
!      write(netcdf_out_file,'(''../out/'',a,''.'',i4.4,''ecodiagn.nc'')')
!     $ trim(write_rst_file),nprint
    write(netcdf_out_file,'(''../out/'',a,''.'',''ecodiagn.nc'')') &
    trim(write_rst_file)
    if(my_task == 0) write(*,'(/''writing file '',a)') &
    trim(netcdf_out_file)
    status=nfmpi_create(pom_comm,netcdf_out_file, &
    nf_clobber+nf_64bit_offset,mpi_info_null,ncid)
    call handle_error_pnetcdf('nf_create',status,nf_noerr)

! define global attributes
    length=len(trim(title))
    status=nfmpi_put_att_text(ncid,nf_global,'title',length, &
    trim(title))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)

    str_tmp='ecology restart file'
    length=len(trim(str_tmp))
    status=nfmpi_put_att_text(ncid,nf_global,'description',length, &
    trim(str_tmp))
    call handle_error_pnetcdf('nf_put_att_text',status,nf_noerr)
! define dimensions
    length=kb-1
    status=nfmpi_def_dim(ncid,'z',length,z_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=jm_global
    status=nfmpi_def_dim(ncid,'y',length,y_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=im_global
    status=nfmpi_def_dim(ncid,'x',length,x_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=p_state
    status=nfmpi_def_dim(ncid,'p_state',length,pstate_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

    length=b_state
    status=nfmpi_def_dim(ncid,'b_state',length,bstate_dimid)
    call handle_error_pnetcdf('nf_def_dim',status,nf_noerr)

! define variables and their attributes

    vdims3(1)=x_dimid
    vdims3(2)=y_dimid
    vdims3(3)=z_dimid
    call def_var_pnetcdf(ncid,'chl',3,vdims3,chl_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

    vdims3(1)=x_dimid
    vdims3(2)=y_dimid
    vdims3(3)=z_dimid
    call def_var_pnetcdf(ncid,'netpp',3,vdims3,netpp_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

    vdims3(1)=x_dimid
    vdims3(2)=y_dimid
    vdims3(3)=z_dimid
    call def_var_pnetcdf(ncid,'prodb1',3,vdims3,prodb1_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

    vdims3(1)=x_dimid
    vdims3(2)=y_dimid
    vdims3(3)=z_dimid
    call def_var_pnetcdf(ncid,'xeps',3,vdims3,xeps_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

    vdims3(1)=x_dimid
    vdims3(2)=y_dimid
    vdims3(3)=z_dimid
    call def_var_pnetcdf(ncid,'eir',3,vdims3,eir_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

    vdims3(1)=x_dimid
    vdims3(2)=y_dimid
    vdims3(3)=z_dimid
    call def_var_pnetcdf(ncid,'phx',3,vdims3,phx_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

    vdims3(1)=x_dimid
    vdims3(2)=y_dimid
    vdims3(3)=z_dimid
    call def_var_pnetcdf(ncid,'pco2w',3,vdims3,pco2w_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

    vdims3(1)=x_dimid
    vdims3(2)=y_dimid
    vdims3(3)=z_dimid
    call def_var_pnetcdf(ncid,'fpto3c',3,vdims3,fpto3c_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

    vdims3(1)=x_dimid
    vdims3(2)=y_dimid
    vdims3(3)=z_dimid
    call def_var_pnetcdf(ncid,'fo3ptc',3,vdims3,fo3ptc_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

    vdims4(1)=x_dimid
    vdims4(2)=y_dimid
    call def_var_pnetcdf(ncid,'fairmg',2,vdims4,fairmg_varid, &
    'pelagic ecology state variables', &
    'mgC or mmolNPSiO2 /m3', &
    'east_e north_e zz',.true.)

! end definitions
    status=nfmpi_enddef(ncid)
    call handle_error_pnetcdf('nf_enddef',status,nf_noerr)

! write data

    start3(1)=i_global(1)
    start3(2)=j_global(1)
    start3(3)=1
    edge3(1)=im
    edge3(2)=jm
    edge3(3)=kb-1
    status=nfmpi_put_vara_real_all(ncid,chl_varid,start3,edge3,chl3d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start3(1)=i_global(1)
    start3(2)=j_global(1)
    start3(3)=1
    edge3(1)=im
    edge3(2)=jm
    edge3(3)=kb-1
    status=nfmpi_put_vara_real_all(ncid,netpp_varid,start3,edge3, &
    netpp3d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start3(1)=i_global(1)
    start3(2)=j_global(1)
    start3(3)=1
    edge3(1)=im
    edge3(2)=jm
    edge3(3)=kb-1
    status=nfmpi_put_vara_real_all(ncid,prodb1_varid,start3,edge3, &
    prodb13d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start3(1)=i_global(1)
    start3(2)=j_global(1)
    start3(3)=1
    edge3(1)=im
    edge3(2)=jm
    edge3(3)=kb-1
    status=nfmpi_put_vara_real_all(ncid,xeps_varid,start3,edge3, &
    xeps3d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start3(1)=i_global(1)
    start3(2)=j_global(1)
    start3(3)=1
    edge3(1)=im
    edge3(2)=jm
    edge3(3)=kb-1
    status=nfmpi_put_vara_real_all(ncid,eir_varid,start3,edge3, &
    eir3d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start3(1)=i_global(1)
    start3(2)=j_global(1)
    start3(3)=1
    edge3(1)=im
    edge3(2)=jm
    edge3(3)=kb-1
    status=nfmpi_put_vara_real_all(ncid,phx_varid,start3,edge3, &
    phx3d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start3(1)=i_global(1)
    start3(2)=j_global(1)
    start3(3)=1
    edge3(1)=im
    edge3(2)=jm
    edge3(3)=kb-1
    status=nfmpi_put_vara_real_all(ncid,pco2w_varid,start3,edge3, &
    pco2w3d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start3(1)=i_global(1)
    start3(2)=j_global(1)
    start3(3)=1
    edge3(1)=im
    edge3(2)=jm
    edge3(3)=kb-1
    status=nfmpi_put_vara_real_all(ncid,fpto3c_varid,start3,edge3, &
    fpto3c3d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start3(1)=i_global(1)
    start3(2)=j_global(1)
    start3(3)=1
    edge3(1)=im
    edge3(2)=jm
    edge3(3)=kb-1
    status=nfmpi_put_vara_real_all(ncid,fo3ptc_varid,start3,edge3, &
    fo3ptc3d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)

    start4(1)=i_global(1)
    start4(2)=j_global(1)
    edge4(1)=im
    edge4(2)=jm
    status=nfmpi_put_vara_real_all(ncid,fairmg_varid,start4,edge4, &
    fairmg2d)
    call handle_error_pnetcdf('nf_put_vara_real',status,nf_noerr)


! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine write_ecologydiagn_pnetcdf


! ______________________________________________________________________
    subroutine read_grid_pnetcdf
!!  Read grid data from netCDF grid file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_grid_file
    integer :: z_varid,zz_varid,dx_varid,dy_varid,east_c_varid, &
    east_e_varid,east_u_varid,east_v_varid,north_c_varid, &
    north_e_varid,north_u_varid,north_v_varid,rot_varid, &
    h_varid,fsm_varid,dum_varid,dvm_varid,rivers_varid
    integer :: ncid,status,i,j,iw
    integer :: vdims(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(2),edge(2)

! open netcdf file
    write(netcdf_grid_file,'(''../in/'',a,''.grid.nc'')') &
    trim(netcdf_file)

    if(my_task == 0) write(*,'(/''reading file POMeco Grid '',a)') &
    trim(netcdf_grid_file)
    status=nfmpi_open(pom_comm,netcdf_grid_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_grid_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'z',z_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: z' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'zz',zz_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: zz' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'dx',dx_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: dx' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'dy',dy_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: dy' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'east_u',east_u_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: east_u' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'east_v',east_v_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: east_v' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'east_e',east_e_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: east_e' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'east_c',east_c_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: east_c' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'north_u',north_u_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: north_u' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'north_v',north_v_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: north_v' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'north_e',north_e_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: north_e' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'north_c',north_c_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: north_c' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'rot',rot_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: rot' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'h',h_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: h' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'fsm',fsm_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: fsm' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'dum',dum_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: dum' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'dvm',dvm_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: dvm' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'rivers',rivers_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: rivers' &
    ,status,nf_noerr)

! get data
    start(1)=1
    edge(1)=kb
    status=nfmpi_get_vara_real_all(ncid,z_varid,start,edge,z)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,zz_varid,start,edge,zz)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    edge(1)=im
    edge(2)=jm
    status=nfmpi_get_vara_real_all(ncid,dx_varid,start,edge,dx)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,dy_varid,start,edge,dy)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,east_u_varid,start,edge, &
    east_u)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,east_v_varid,start,edge, &
    east_v)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,east_e_varid,start,edge, &
    east_e)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,east_c_varid,start,edge, &
    east_c)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,north_u_varid,start,edge, &
    north_u)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,north_v_varid,start,edge, &
    north_v)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,north_e_varid,start,edge, &
    north_e)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,north_c_varid,start,edge, &
    north_c)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,rot_varid,start,edge,rot)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,h_varid,start,edge,h)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,fsm_varid,start,edge,fsm)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,dum_varid,start,edge,dum)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,dvm_varid,start,edge,dvm)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,rivers_varid,start,edge,riv)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    write(*,*)'TEST',my_task,north_e(1,1),north_e(1,jm), &
    east_e(1,1),east_e(im,1)
! close file:
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close: grid',status,nf_noerr)

    iw=0
    do j=1,jm
        do i=1,im
            if(fsm(i,j) == 1.)iw=iw+1
        enddo
    enddo

    write(*,*)'POINTS',iw


    return
    end subroutine read_grid_pnetcdf

! ______________________________________________________________________
    subroutine read_restart_pnetcdf
!!  Read data for a seamless restart, from netCDF restart files.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_in_file
    integer :: ncid,status
    integer :: time_varid,wubot_varid,wvbot_varid,aam2d_varid,ua_varid, &
    uab_varid,va_varid,vab_varid,el_varid,elb_varid,et_varid, &
    etb_varid,egb_varid,utb_varid,vtb_varid,u_varid,ub_varid, &
    w_varid,v_varid,vb_varid,t_varid,tb_varid,s_varid, &
    sb_varid,rho_varid,adx2d_varid,ady2d_varid,advua_varid, &
    advva_varid,km_varid,kh_varid,kq_varid,l_varid,q2_varid, &
    q2b_varid,aam_varid,q2l_varid,q2lb_varid
    integer :: vdims(3)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3)
    integer :: i,j,k

! open netcdf restart file
    write(netcdf_in_file,'(''../in/'',a)') trim(read_rst_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_in_file)
    status=nfmpi_open(pom_comm,netcdf_in_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(trim(read_rst_file),status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'time',time_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: time' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'wubot',wubot_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: wubot' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'wvbot',wvbot_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: wvbot' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'aam2d',aam2d_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: aam2d' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'ua',ua_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: ua' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'uab',uab_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: uab' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'va',va_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: va' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'vab',vab_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: vab' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'el',el_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: el' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'elb',elb_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: elb' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'et',et_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: et' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'etb',etb_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: etb' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'egb',egb_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: egb' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'utb',utb_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: utb' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'vtb',vtb_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: vtb' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'u',u_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: u' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'ub',ub_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: ub' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'v',v_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: v' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'vb',vb_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: vb' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'w',w_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: w' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'t',t_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: t' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'tb',tb_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: tb' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'s',s_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: s' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'sb',sb_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: sb' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'rho',rho_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: rho' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'adx2d',adx2d_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: adx2d' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'ady2d',ady2d_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: ady2d' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'advua',advua_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: advua' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'advva',advva_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: advva' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'km',km_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: km' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'kh',kh_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: kh' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'kq',kq_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: kq' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'l',l_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: l' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'q2',q2_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: q2' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'q2b',q2b_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: q2b' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'aam',aam_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: aam' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'q2l',q2l_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: q2l' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'q2lb',q2lb_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: q2lb' &
    ,status,nf_noerr)

! get data
    start(1)=1
    edge(1)=1
    status=nfmpi_get_vara_real_all(ncid,time_varid,start,edge,time0)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    edge(1)=im
    edge(2)=jm
    status=nfmpi_get_vara_real_all(ncid,wubot_varid,start,edge,wubot)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,wvbot_varid,start,edge,wvbot)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,aam2d_varid,start,edge,aam2d)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,ua_varid,start,edge,ua)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,uab_varid,start,edge,uab)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,va_varid,start,edge,va)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,vab_varid,start,edge,vab)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,el_varid,start,edge,el)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,elb_varid,start,edge,elb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,et_varid,start,edge,et)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,etb_varid,start,edge,etb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,egb_varid,start,edge,egb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,utb_varid,start,edge,utb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,vtb_varid,start,edge,vtb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,adx2d_varid,start,edge,adx2d)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,ady2d_varid,start,edge,ady2d)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,advua_varid,start,edge,advua)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,advva_varid,start,edge,advva)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=kb
    status=nfmpi_get_vara_real_all(ncid,u_varid,start,edge,u)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,ub_varid,start,edge,ub)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,v_varid,start,edge,v)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,vb_varid,start,edge,vb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,w_varid,start,edge,w)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,t_varid,start,edge,t)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,tb_varid,start,edge,tb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,s_varid,start,edge,s)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,sb_varid,start,edge,sb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,rho_varid,start,edge,rho)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,km_varid,start,edge,km)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,kh_varid,start,edge,kh)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,kq_varid,start,edge,kq)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,l_varid,start,edge,l)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,q2_varid,start,edge,q2)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,q2b_varid,start,edge,q2b)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,aam_varid,start,edge,aam)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,q2l_varid,start,edge,q2l)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,q2lb_varid,start,edge,q2lb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    goto 123
! 2-D and 3-D arrays
    do j=1,jm
        do i=1,im
            ua(i,j)=0.e0
            va(i,j)=0.e0
            uab(i,j)=0.e0
            vab(i,j)=0.e0
            el(i,j)=0.e0
            elb(i,j)=0.e0
            etb(i,j)=0.e0
            egb(i,j)=0.e0
            utb(i,j)=0.e0
            vtb(i,j)=0.e0
            adx2d(i,j)=0.e0
            ady2d(i,j)=0.e0
            advua(i,j)=0.e0
            advva(i,j)=0.e0
            drx2d(i,j)=0.e0
            dry2d(i,j)=0.e0
        end do
    end do

    do k=1,kb
        do j=1,jm
            do i=1,im
                u(i,j,k)=0.e0
                v(i,j,k)=0.e0
                ub(i,j,k)=0.e0
                vb(i,j,k)=0.e0
                w(i,j,k)=0.e0
            end do
        end do
    end do
! 123  continue

! KTSIARAS
    do k=1,kb
        do j=1,jm
            do i=1,im
                l(i,j,k)=0.1*dt(i,j)
                q2b(i,j,k)=small
                q2lb(i,j,k)=l(i,j,k)*q2b(i,j,k)
                q2(i,j,k)=q2b(i,j,k)
                q2l(i,j,k)=q2lb(i,j,k)
                kh(i,j,k)=l(i,j,k)*sqrt(q2b(i,j,k))
                km(i,j,k)=kh(i,j,k)
                kq(i,j,k)=kh(i,j,k)
                aam(i,j,k)=aam_init
            end do
        end do
    end do

123 continue

! initialize elevation
    do j=1,jm
        do i=1,im
            d(i,j)=h(i,j)+el(i,j)
            dt(i,j)=h(i,j)+et(i,j)
        end do
    end do

! initialize time
    time=time0

    write(*,*)'TEST-REST',my_task,time,east_e(im/2,jm/2), &
    north_e(im/2,jm/2),t(40,20,1),rho(40,20,1)

!      CALL PRXYZ('TEMP',TIME,t(1,1,1),IM,1,JM,1,KB,1.E0)
!      CALL PRXYZ('SALT',TIME,s(1,1,1),IM,1,JM,1,KB,1.E0)

    return
    end subroutine read_restart_pnetcdf

! ______________________________________________________________________
    subroutine read_initial_ts_pnetcdf(k,zlev,temp,salt)
!!  Read initial temperature and salinity from ts_initial.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    integer :: k
    real :: zlev(k),temp(im,jm,k),salt(im,jm,k)
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: z_varid,t_varid,s_varid
    integer :: vdims(3)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3)

! open netcdf ic file
    write(netcdf_ic_file,'(''../in/'',a,''.ts_initial.nc'')') &
    trim(netcdf_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'z',z_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: z',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'t',t_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: t',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'s',s_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: s',status,nf_noerr)

! get data
    start(1)=1
    edge(1)=k
    status=nfmpi_get_vara_real_all(ncid,z_varid,start,edge,zlev)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=k
    status=nfmpi_get_vara_real_all(ncid,t_varid,start,edge,temp)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,s_varid,start,edge,salt)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_initial_ts_pnetcdf

    subroutine read_clim_tsrho_pnetcdf  !KTSIARAS
!!  Read initial temperature and salinity from ts_clim.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: t_varid,s_varid,rho_varid
    integer :: vdims(4)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(4),edge(4)

! open netcdf file
    write(netcdf_ic_file,'(''../in/'',a,''.ts_clim.nc'')') &
    trim(netcdf_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'TCLIM',t_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:TCLIM',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'SCLIM',s_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:SCLIM',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'RMEAN',rho_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:RMEAN',status,nf_noerr)

! get data
    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    start(4)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=kb
    edge(4)=4
    status=nfmpi_get_vara_real_all(ncid,t_varid,start,edge,ttclim)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,s_varid,start,edge,ssclim)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,rho_varid,start,edge,rrmean)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_clim_tsrho_pnetcdf

    subroutine read_clim_tatco2_pnetcdf  !KTSIARAS
!!  Read initial ta_varid, taco2_varid from taco2clim.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: ta_varid,tco2_varid
    integer :: vdims(3)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3)

! open netcdf file
    write(netcdf_ic_file,'(''../in/'',a,''.taco2clim.nc'')') &
    trim(netcdf_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'tco2',tco2_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:tco2',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'tota',ta_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:tota',status,nf_noerr)

! get data
    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=12
    status=nfmpi_get_vara_real_all(ncid,tco2_varid,start,edge,ttco2)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,ta_varid,start,edge,ttota)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    write(*,*)'TEST-TCO2READ',ttco2(340,40,1),ttota(340,40,1)

    return
    end subroutine read_clim_tatco2_pnetcdf

    subroutine read_satsst_pnetcdf  !KTSIARAS
!!  Read initial sea surface temperature (sst) from satelite data in *.sst.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: sst_varid
    integer :: vdims(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(2),edge(2)

! open netcdf file
    write(netcdf_ic_file,'(''../in/'',a,''.sst.nc'')') &
    trim(netcdf_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'sst',sst_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:sst',status,nf_noerr)

! get data
    start(1)=i_global(1)
    start(2)=j_global(1)
    edge(1)=im
    edge(2)=jm
    status=nfmpi_get_vara_real_all(ncid,sst_varid,start,edge,sstsat)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    write(*,*)'TEST-SSTREAD',sstsat(40,40)

    return
    end subroutine read_satsst_pnetcdf

    subroutine read_ecology_pnetcdf  !KTSIARAS
!!  Read initial ecology variables from *.ecology.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: varid,varbid
    integer :: vdims(4)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start1(4),edge1(4),start2(3),edge2(3)

! open netcdf file
    write(netcdf_ic_file,'(''../in/'',a,''.ecology.nc'')') &
    trim(netcdf_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'varp',varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:varp',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'varb',varbid)
    call handle_error_pnetcdf('nfmpi_inq_varid:varb',status,nf_noerr)

! get data
    start1(1)=i_global(1)
    start1(2)=j_global(1)
    start1(3)=1
    start1(4)=1
    edge1(1)=im
    edge1(2)=jm
    edge1(3)=kb-1
    edge1(4)=p_state
    status=nfmpi_get_vara_real_all(ncid,varid,start1,edge1,varp)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    start2(1)=i_global(1)
    start2(2)=j_global(1)
    start2(3)=1
    edge2(1)=im
    edge2(2)=jm
    edge2(3)=b_state

    status=nfmpi_get_vara_real_all(ncid,varbid,start2,edge2,varb)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)


    return
    end subroutine read_ecology_pnetcdf


    subroutine read_ecolgibrbc_pnetcdf  !KTSIARAS
!!  Read initial ecology variables from gibrbc.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: varid,varbid
    integer :: vdims(4)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(4),edge(4)

! open netcdf file
    write(netcdf_ic_file,'(''../in/'',a,''.gibrbc.nc'')') &
    trim(netcdf_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'pel',varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:pel',status,nf_noerr)

! get data
    start(1)=j_global(1)
    start(2)=1
    start(3)=1
    start(4)=1
    edge(1)=jm
    edge(2)=kb-1
    edge(3)=p_state
    edge(4)=4
    status=nfmpi_get_vara_real_all(ncid,varid,start,edge,varpw)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    write(*,*)'TEST-GIBR',j_global(1),jm,varpw(58,1,5,1), &
    varpw(58,1,6,1),varpw(58,1,3,1),varpw(58,1,39,1)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_ecolgibrbc_pnetcdf

    subroutine read_hydrobc_pnetcdf  !KTSIARAS
!!  Read initial hydro data from hydrobc.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    include 'fine.h'
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: varid,varbid
    integer :: vdims(3)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3),start2(2),edge2(2)

! open netcdf file
    write(netcdf_ic_file,'(''../in/'',a,''.hydrobc.nc'')') &
    trim(netcdf_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    if(NORTHBOUND)then

        status=nfmpi_inq_varid(ncid,'tbn_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:tbn_f',status,nf_noerr)

    ! get data
        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        edge(1)=im
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,tbn_f)  !tbnf is temperature at the northern open boundary at time n+1
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'sbn_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:sbn_f',status,nf_noerr)

        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        edge(1)=im
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,sbn_f)  !sbnf is salinity at the northern open boundary at time n+1
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'ubn_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:ubn_f',status,nf_noerr)

        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        edge(1)=im
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,ubn_f)  !ubn_f is u at the northern open boundary
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'vbn_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:vbn_f',status,nf_noerr)

        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        edge(1)=im
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,vbn_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)


        status=nfmpi_inq_varid(ncid,'eln_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:eln_f',status,nf_noerr)

        start2(1)=i_global(1)
        start2(2)=1
        edge2(1)=im
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,eln_f)  !eln is elevation at the northern open boundary
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'uabn_f',varid)
        call handle_error_pnetcdf('nfmpi_inqvarid:uabn_f',status,nf_noerr)

        start2(1)=i_global(1)
        start2(2)=1
        edge2(1)=im
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,uabn_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'vabn_f',varid)
        call handle_error_pnetcdf('nfmpi_inqvarid:vabn_f',status,nf_noerr)

        start2(1)=i_global(1)
        start2(2)=1
        edge2(1)=im
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,vabn_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        write(*,*)'TEST-HYDROBC',i_global(1),im,tbn_f(18,1,1), &
        eln_f(18,1),uabn_f(18,1)
    endif

    if(SOUTHBOUND)then

        status=nfmpi_inq_varid(ncid,'tbs_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:tbs_f',status,nf_noerr)

    ! get data
        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        edge(1)=im
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,tbs_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'sbs_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:sbs_f',status,nf_noerr)

        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        edge(1)=im
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,sbs_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'ubs_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:ubn_f',status,nf_noerr)

        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        edge(1)=im
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,ubs_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'vbs_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:vbs_f',status,nf_noerr)

        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        edge(1)=im
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,vbs_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)


        status=nfmpi_inq_varid(ncid,'els_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:els_f',status,nf_noerr)

        start2(1)=i_global(1)
        start2(2)=1
        edge2(1)=im
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,els_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'uabs_f',varid)
        call handle_error_pnetcdf('nfmpi_inqvarid:uabs_f',status,nf_noerr)

        start2(1)=i_global(1)
        start2(2)=1
        edge2(1)=im
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,uabs_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'vabs_f',varid)
        call handle_error_pnetcdf('nfmpi_inqvarid:vabs_f',status,nf_noerr)

        start2(1)=i_global(1)
        start2(2)=1
        edge2(1)=im
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,vabs_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        write(*,*)'TEST-HYDROBC-SOUTH',i_global(1),im,tbs_f(18,1,1), &
        els_f(18,1),uabs_f(18,1)
    endif


    if(EASTBOUND)then

        status=nfmpi_inq_varid(ncid,'tbe_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:tbe_f',status,nf_noerr)

    ! get data
        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        edge(1)=jm
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,tbe_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'sbe_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:sbe_f',status,nf_noerr)

        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        edge(1)=jm
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,sbe_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'ube_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:ube_f',status,nf_noerr)

        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        edge(1)=jm
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,ube_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'vbe_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:vbe_f',status,nf_noerr)

        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        edge(1)=jm
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,vbe_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)


        status=nfmpi_inq_varid(ncid,'ele_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:ele_f',status,nf_noerr)

        start2(1)=j_global(1)
        start2(2)=1
        edge2(1)=jm
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,ele_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'uabe_f',varid)
        call handle_error_pnetcdf('nfmpi_inqvarid:uabe_f',status,nf_noerr)

        start2(1)=j_global(1)
        start2(2)=1
        edge2(1)=jm
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,uabe_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'vabe_f',varid)
        call handle_error_pnetcdf('nfmpi_inqvarid:vabe_f',status,nf_noerr)

        start2(1)=j_global(1)
        start2(2)=1
        edge2(1)=jm
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,vabe_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        write(*,*)'TEST-HYDROBC-EAST',i_global(1),im,tbe_f(18,1,1), &
        ele_f(18,1),uabe_f(18,1)
    endif

    if(WESTBOUND)then

        status=nfmpi_inq_varid(ncid,'tbw_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:tbw_f',status,nf_noerr)

    ! get data
        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        edge(1)=jm
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,tbw_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'sbw_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:sbw_f',status,nf_noerr)

        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        edge(1)=jm
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,sbw_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'ubw_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:ubw_f',status,nf_noerr)

        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        edge(1)=jm
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,ubw_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'vbw_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:vbw_f',status,nf_noerr)

        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        edge(1)=jm
        edge(2)=kb
        edge(3)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,vbw_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)


        status=nfmpi_inq_varid(ncid,'elw_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:elw_f',status,nf_noerr)

        start2(1)=j_global(1)
        start2(2)=1
        edge2(1)=jm
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,elw_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'uabw_f',varid)
        call handle_error_pnetcdf('nfmpi_inqvarid:uabw_f',status,nf_noerr)

        start2(1)=j_global(1)
        start2(2)=1
        edge2(1)=jm
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,uabw_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        status=nfmpi_inq_varid(ncid,'vabw_f',varid)
        call handle_error_pnetcdf('nfmpi_inqvarid:vabw_f',status,nf_noerr)

        start2(1)=j_global(1)
        start2(2)=1
        edge2(1)=jm
        edge2(2)=nt
        status=nfmpi_get_vara_real_all(ncid,varid,start2,edge2,vabw_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        write(*,*)'TEST-HYDROBC-WEST',i_global(1),im,tbw_f(18,1,1), &
        elw_f(18,1),uabw_f(18,1)
    endif

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_hydrobc_pnetcdf






    subroutine read_ecobc_pnetcdf  !KTSIARAS
!!  Read initial ecology pelagic variables BCs data from *.eco.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    include 'fine.h'
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: varid,varbid
    integer :: vdims(4)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(4),edge(4)

! open netcdf file
    write(netcdf_ic_file,'(''../in/'',a,''.ecobc.nc'')') &
    trim(netcdf_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    if(NORTHBOUND)then
        status=nfmpi_inq_varid(ncid,'fbn_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:fbn_f',status,nf_noerr)

    ! get data
        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        start(4)=1
        edge(1)=im
        edge(2)=kb-1
        edge(3)=p_state
        edge(4)=nt_eco
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,fbn_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        write(*,*)'TEST-ECOBC',i_global(1),im,fbn_f(58,1,5,1), &
        fbn_f(58,1,6,1),fbn_f(58,1,8,1)
    endif

    if(SOUTHBOUND)then
        status=nfmpi_inq_varid(ncid,'fbs_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:fbs_f',status,nf_noerr)

    ! get data
        start(1)=i_global(1)
        start(2)=1
        start(3)=1
        start(4)=1
        edge(1)=im
        edge(2)=kb-1
        edge(3)=p_state
        edge(4)=nt_eco
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,fbs_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        write(*,*)'TEST-ECOBC',i_global(1),im,fbs_f(58,1,5,1), &
        fbs_f(58,1,6,1),fbs_f(58,1,8,1)

    endif

    if(WESTBOUND)then
        status=nfmpi_inq_varid(ncid,'fbw_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:fbw_f',status,nf_noerr)

    ! get data
        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        start(4)=1
        edge(1)=jm
        edge(2)=kb-1
        edge(3)=p_state
        edge(4)=nt_eco
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,fbw_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        write(*,*)'TEST-ECOBC',j_global(1),jm,p_state,nt_eco, &
        fbw_f(58,1,5,1),fbw_f(58,1,6,1),fbw_f(58,1,8,1)

    endif

    if(EASTBOUND)then
        status=nfmpi_inq_varid(ncid,'fbe_f',varid)
        call handle_error_pnetcdf('nfmpi_inq_varid:fbe_f',status,nf_noerr)

    ! get data
        start(1)=j_global(1)
        start(2)=1
        start(3)=1
        start(4)=1
        edge(1)=jm
        edge(2)=kb-1
        edge(3)=p_state
        edge(4)=nt_eco
        status=nfmpi_get_vara_real_all(ncid,varid,start,edge,fbe_f)
        call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
        status,nf_noerr)

        write(*,*)'TEST-ECOBC',i_global(1),im,fbe_f(58,1,5,1), &
        fbe_f(58,1,6,1),fbe_f(58,1,8,1)

    endif

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_ecobc_pnetcdf


! ______________________________________________________________________
    subroutine read_clim_ts_pnetcdf(k,zlev,temp,salt)
!!  Read initial temperature and salinity data from *.ts_clim.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    integer :: k
    real :: zlev(k),temp(im,jm,k),salt(im,jm,k)
    character(120) :: netcdf_ic_file
    integer :: ncid,status
    integer :: z_varid,t_varid,s_varid
    integer :: vdims(3)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3)

! open netcdf file
    write(netcdf_ic_file,'(''../in/'',a,''.ts_clim.nc'')') &
    trim(netcdf_file)
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_ic_file)
    status=nfmpi_open(pom_comm,netcdf_ic_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_ic_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'z',z_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: z',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'t',t_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: t',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'s',s_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: s',status,nf_noerr)

! get data
    start(1)=1
    edge(1)=k
    status=nfmpi_get_vara_real_all(ncid,z_varid,start,edge,zlev)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=k
    status=nfmpi_get_vara_real_all(ncid,t_varid,start,edge,temp)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,s_varid,start,edge,salt)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_clim_ts_pnetcdf

! ______________________________________________________________________
    subroutine read_wind_pnetcdf(n,wu,wv)
!!  Read wind stress from *.wind.*.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    integer :: n
    real :: wu(im,jm),wv(im,jm)
    integer :: i,j
    character(120) :: netcdf_file2
    integer :: ncid,status
    integer :: wu_varid,wv_varid
    integer :: vdims(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(2),edge(2)

! open netcdf file
    write(netcdf_file2,'(''../in/'',a,''.wind.'',i4.4,''.nc'')') &
    trim(netcdf_file),n
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_file2)
    status=nfmpi_open(pom_comm,netcdf_file2,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_file2,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'wu',wu_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: wu',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'wv',wv_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: wv',status,nf_noerr)

! get data
    start(1)=i_global(1)
    start(2)=j_global(1)
    edge(1)=im
    edge(2)=jm
    status=nfmpi_get_vara_real_all(ncid,wu_varid,start,edge,wu)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,wv_varid,start,edge,wv)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_wind_pnetcdf

    subroutine read_atmos_pnetcdf(n) !KTSIARAS
!!  Read atmospheric data (uairf, vairf, tairf (air force?), rhumf (relative humidity), rain etc.) from *.atmos.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    integer :: n
    integer :: i,j
    character(120) :: netcdf_file2
    integer :: ncid,status
    integer :: uair_varid,vair_varid,tair_varid,rhum_varid,sol_varid, &
    rlond_varid,rain_varid
    integer :: vdims(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3)

! open netcdf file
!      write(netcdf_file2,'(''../in/'',a,''.atmos.'',i4.4,''.nc'')')
!     $                                               trim(netcdf_file),n
    write(netcdf_file2,'(''../in/'',a,''.atmos.nc'')')trim(netcdf_file)

    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_file2)
    write(*,*)'TEST-n',n
    status=nfmpi_open(pom_comm,netcdf_file2,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_file2,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'uair',uair_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: uair',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'vair',vair_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: vair',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'tair',tair_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: tair',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'rhum',rhum_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: rhum',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'sol',sol_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: sol',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'rlond',rlond_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid:rlond',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'rain',rain_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: rain',status,nf_noerr)

! get data
    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=9
    status=nfmpi_get_vara_real_all(ncid,uair_varid,start,edge,uairf)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,vair_varid,start,edge,vairf)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,tair_varid,start,edge,tairf)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,rhum_varid,start,edge,rhumf)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,sol_varid,start,edge,solf)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,rlond_varid,start,edge,rlondf)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,rain_varid,start,edge,rainf)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
     
! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_atmos_pnetcdf

    


subroutine read_restore_tau_interior_pnetcdf(n,k,zlev,tau)
!!  Read restore temperature interior from *.restore_tau_interior.*.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    integer :: n,k
    real :: zlev(k),tau(im,jm,k)
    character(120) :: netcdf_file2
    integer :: ncid,status
    integer :: z_varid,t_varid
    integer :: vdims(3)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3)

! open netcdf file
    write(netcdf_file2, &
    '(''../in/'',a,''.restore_tau_interior.'',i4.4,''.nc'')') &
    trim(netcdf_file),n
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_file2)
    status=nfmpi_open(pom_comm,netcdf_file2,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_file2,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'z',z_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: z',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'tau',t_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: tau',status,nf_noerr)

! get data
    start(1)=1
    edge(1)=k
    status=nfmpi_get_vara_real_all(ncid,z_varid,start,edge,zlev)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=k
    status=nfmpi_get_vara_real_all(ncid,t_varid,start,edge,tau)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_restore_tau_interior_pnetcdf

    


subroutine read_heat_pnetcdf(n,shf,swr)
!!  Read heat flux (shf (short heat flux?), swr (short wave radiation) from *.heat.*.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    real :: shf(im,jm),swr(im,jm)
    integer :: i,j,n
    character(120) :: netcdf_heat_file
    integer :: ncid,status
    integer :: shf_varid,swr_varid
    integer :: vdims(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(2),edge(2)

! open netcdf heat file
    write(netcdf_heat_file,'(''../in/'',a,''.heat.'',i4.4,''.nc'')') &
    trim(netcdf_file),n
    if(my_task == master_task) write(*,'(/''reading file '',a)') &
    trim(netcdf_heat_file)
    status=nfmpi_open(pom_comm,netcdf_heat_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_heat_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'shf',shf_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: shf' &
    ,status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'swr',swr_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: swr' &
    ,status,nf_noerr)

! get data
    start(1)=i_global(1)
    start(2)=j_global(1)
    edge(1)=im
    edge(2)=jm
    status=nfmpi_get_vara_real_all(ncid,shf_varid,start,edge,shf)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,swr_varid,start,edge,swr)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_heat_pnetcdf

! ______________________________________________________________________
    subroutine read_water_pnetcdf(n,wat)
!!  Read water flux data from *.water.*.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    real :: wat(im,jm)
    integer :: i,j,n
    character(120) :: netcdf_water_file
    integer :: ncid,status
    integer :: wat_varid
    integer :: vdims(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(2),edge(2)

! open netcdf heat file
    write(netcdf_water_file,'(''../in/'',a,''.water.'',i4.4,''.nc'')') &
    trim(netcdf_file),n
    if(my_task == master_task) write(*,'(/''reading file '',a)') &
    trim(netcdf_water_file)
    status=nfmpi_open(pom_comm,netcdf_water_file,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_water_file,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'w',wat_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: water' &
    ,status,nf_noerr)

! get data
    start(1)=i_global(1)
    start(2)=j_global(1)
    edge(1)=im
    edge(2)=jm
    status=nfmpi_get_vara_real_all(ncid,wat_varid,start,edge,wat)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_water_pnetcdf

! ______________________________________________________________________
    subroutine read_restore_t_interior_pnetcdf(n,k,zlev,temp)
!!  Read restore temperature interior.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    integer :: n,k
    real :: zlev(k),temp(im,jm,k)
    character(120) :: netcdf_file2
    integer :: ncid,status
    integer :: z_varid,t_varid
    integer :: vdims(3)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3)

! open netcdf ic file
    write(netcdf_file2, &
    '(''../in/'',a,''.restore_t_interior.'',i4.4,''.nc'')') &
    trim(netcdf_file),n
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_file2)
    status=nfmpi_open(pom_comm,netcdf_file2,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_file2,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'z',z_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: z',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'t',t_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: t',status,nf_noerr)

! get data
    start(1)=1
    edge(1)=k
    status=nfmpi_get_vara_real_all(ncid,z_varid,start,edge,zlev)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=k
    status=nfmpi_get_vara_real_all(ncid,t_varid,start,edge,temp)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_restore_t_interior_pnetcdf

! ______________________________________________________________________
    subroutine read_restore_s_interior_pnetcdf(n,k,zlev,salt)
!!  Read restore salinity interior.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    integer :: n,k
    real :: zlev(k),salt(im,jm,k)
    character(120) :: netcdf_file2
    integer :: ncid,status
    integer :: z_varid,s_varid
    integer :: vdims(3)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(3),edge(3)

! open netcdf ic file
    write(netcdf_file2, &
    '(''../in/'',a,''.restore_s_interior.'',i4.4,''.nc'')') &
    trim(netcdf_file),n
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_file2)
    status=nfmpi_open(pom_comm,netcdf_file2,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_file2,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'z',z_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: z',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'s',s_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: s',status,nf_noerr)

! get data
    start(1)=1
    edge(1)=k
    status=nfmpi_get_vara_real_all(ncid,z_varid,start,edge,zlev)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    start(1)=i_global(1)
    start(2)=j_global(1)
    start(3)=1
    edge(1)=im
    edge(2)=jm
    edge(3)=k
    status=nfmpi_get_vara_real_all(ncid,s_varid,start,edge,salt)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_restore_s_interior_pnetcdf

! ______________________________________________________________________
    subroutine read_boundary_conditions_pnetcdf(n,k,zlev,t_w,s_w,u_w, &
    t_e,s_e,u_e,t_n,s_n,v_n,t_s,s_s,v_s)
!!  Read data for boundary conditions from *.bc.*.nc netCDF file.
    implicit none
# include "mpif.h"
# include "pnetcdf.inc"
    include 'pom.h'
    character(120) :: netcdf_file2
    integer :: n,k
    real :: zlev(k)
    real :: t_w(jm,k),s_w(jm,k),u_w(jm),t_e(jm,k),s_e(jm,k),u_e(jm), &
    t_n(im,k),s_n(im,k),v_n(im),t_s(im,k),s_s(im,k),v_s(im)
    integer :: ncid,status
    integer :: z_varid
    integer :: tw_varid,sw_varid,uw_varid
    integer :: te_varid,se_varid,ue_varid
    integer :: tn_varid,sn_varid,vn_varid
    integer :: ts_varid,ss_varid,vs_varid
    integer :: vdims(2)
    integer(mpi_offset_kind) length
    integer(mpi_offset_kind) start(2),edge(2)

! open netcdf ic file
    write(netcdf_file2,'(''../in/'',a,''.bc.'',i4.4,''.nc'')') &
    trim(netcdf_file),n
    if(my_task == 0) write(*,'(/''reading file '',a)') &
    trim(netcdf_file2)
    status=nfmpi_open(pom_comm,netcdf_file2,nf_nowrite, &
    mpi_info_null,ncid)
    call handle_error_pnetcdf(netcdf_file2,status,nf_noerr)

! get variables
    status=nfmpi_inq_varid(ncid,'z',z_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: z',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'tw',tw_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: tw',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'sw',sw_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: sw',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'uw',uw_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: uw',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'te',te_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: te',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'se',se_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: se',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'ue',ue_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: ue',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'tn',tn_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: tn',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'sn',sn_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: sn',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'vn',vn_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: vn',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'ts',ts_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: ts',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'ss',ss_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: ss',status,nf_noerr)
    status=nfmpi_inq_varid(ncid,'vs',vs_varid)
    call handle_error_pnetcdf('nfmpi_inq_varid: vs',status,nf_noerr)

! get data
    start(1)=1
    edge(1)=k
    status=nfmpi_get_vara_real_all(ncid,z_varid,start,edge,zlev)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all', &
    status,nf_noerr)

    start(1)=j_global(1)
    edge(1)=jm
    status=nfmpi_get_vara_real_all(ncid,uw_varid,start,edge,u_w)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: u_w', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,ue_varid,start,edge,u_e)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: u_e', &
    status,nf_noerr)

    start(1)=i_global(1)
    edge(1)=im
    status=nfmpi_get_vara_real_all(ncid,vn_varid,start,edge,v_n)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: v_n', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,vs_varid,start,edge,v_s)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: v_s', &
    status,nf_noerr)

    start(1)=j_global(1)
    start(2)=1
    edge(1)=jm
    edge(2)=k
    status=nfmpi_get_vara_real_all(ncid,tw_varid,start,edge,t_w)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: t_w', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,sw_varid,start,edge,s_w)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: s_w', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,te_varid,start,edge,t_e)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: t_e', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,se_varid,start,edge,s_e)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: s_e', &
    status,nf_noerr)

    start(1)=i_global(1)
    start(2)=1
    edge(1)=im
    edge(2)=k
    status=nfmpi_get_vara_real_all(ncid,tn_varid,start,edge,t_n)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: t_n', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,sn_varid,start,edge,s_n)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: s_n', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,ts_varid,start,edge,t_s)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: t_s', &
    status,nf_noerr)
    status=nfmpi_get_vara_real_all(ncid,ss_varid,start,edge,s_s)
    call handle_error_pnetcdf('nfmpi_get_vara_real_all: s_s', &
    status,nf_noerr)

! close file
    status=nfmpi_close(ncid)
    call handle_error_pnetcdf('nf_close',status,nf_noerr)

    return
    end subroutine read_boundary_conditions_pnetcdf

