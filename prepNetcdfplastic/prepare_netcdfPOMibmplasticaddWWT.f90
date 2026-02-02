program prepare_netcdf_ibmPlastic_WWT
!!  This program reads INIT.DAT and prepares plastic at beaches and Waste Water Treatment plants netcdf data ??
    use ibm_common_subroutines
    include "netcdf.inc"
    include 'grid.h'
    include 'sesame_params.h'
    include 'ibmall.fcm'

    parameter (nsi_local = 3000,nsou=1137)
    integer :: nsi_id,species_id,xfi_id,nfi_id,variant_id,xsi_id,ysi_id, &
    iflagVariant_id,weirate_id,rbufcum_id, &
    conxfi_id,ref_id,iarea_id,indsi_id,rbt_id,fou_id,nschoo_id, &
    icountEgg_id,keepeggs_id,adday_coho_id,fdep_id,icountdays_id, &
    dista_id
    real :: xxfi,nnfi,xxsi,yysi
    real :: alons(nsou),alats(nsou),simicro(nsou),sinano(nsou)
    integer :: isis(nsou),isis1(nsou),isis2(nsou)
    integer :: itype(nsou)
    real :: pop(nsou)
    real :: factsize(2,2)
    real :: pload(4)
    parameter (MINCHK=-900)
    integer :: NCID1,NCID,status
    character CFILE1*128

    write(*,*)'prepNetcdfplastic/prepare_netcdfPOMibmplasticaddWWT.f90'

!---read INIT.DAT (grid+TSclim,Rmean,TS at boundaries)
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    close(50)
     
    nsi=nmax
    write(*,*)'NSI=',nsi

    status = NF_OPEN('../data/pom.ibmplasticNew.nc',0, ncid)
    write(*,*)'OK',filename,ncid
!---get variables
    status=nf_inq_varid(ncid,'species',species_id)
!    status=nf_inq_varid(ncid,'xfi',xfi_id)
    status=nf_inq_varid(ncid,'nfi',nfi_id)
    status=nf_inq_varid(ncid,'variant',variant_id)
    status=nf_inq_varid(ncid,'xsi',xsi_id)
    status=nf_inq_varid(ncid,'ysi',ysi_id)
    status=nf_inq_varid(ncid,'ref',ref_id)
    status=nf_inq_varid(ncid,'iarea',iarea_id)
    status=nf_inq_varid(ncid,'fdep',fdep_id)
    status=nf_inq_varid(ncid,'rbt',rbt_id)
    status=nf_inq_varid(ncid,'fou',fou_id)
    status=nf_inq_varid(ncid,'icountdays',icountdays_id)
    status=nf_inq_varid(ncid,'dista',dista_id)
    status=nf_get_var_int(ncid,species_id,species)
    status=nf_get_var_int(ncid,variant_id,variant)
    status=nf_get_var_int(ncid,iarea_id,iarea)
    status=nf_get_var_int(ncid,ref_id,ref)
    status=nf_get_var_int(ncid,icountdays_id,icountdays)
!    status=nf_get_var_real(ncid,xfi_id,xfi)
    status=nf_get_var_real(ncid,nfi_id,nfi)
    status=nf_get_var_real(ncid,xsi_id,xsi)
    status=nf_get_var_real(ncid,ysi_id,ysi)
    status=nf_get_var_real(ncid,fdep_id,fdep)
    status=nf_get_var_real(ncid,rbt_id,rbt)
    status=nf_get_var_real(ncid,fou_id,fou)
    status=nf_get_var_real(ncid,dista_id,dista)
    status = NF_CLOSE (NCID)
    totmacro1=0.
    totmacro2=0.
    totmacro3=0.

    do k=1,nsi
        nsp=species(k)
        ivariant=variant(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) == 0) &
        totmacro1=totmacro1+nfi(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) == 77) &
        totmacro2=totmacro2+nfi(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) < 0) &
        totmacro3=totmacro3+nfi(k)
    enddo

    write(*,*)'TOTMACRO1',totmacro1,totmacro2,totmacro3

!    call totfish(1,iempty)
!    call gathersiPlastic

!---find empty SIs to fill with new from sources
    call totfish(1,iempty)

    write(*,*)'SOURCES'
!---read sources
    icount=0
    totsis=0
    totload1=0.
    totload2=0.

    open(124,file='../data/wwtMedpoptype.dat')
    do i=1,nsou
        read(124,*)pop(i),icountry,itype(i),ratiotreat
        if(itype(i) < 0.)itype(i)=1
    enddo
    close(124)

    open(14,file='../data/sourcesMed_wwt.dat')
!    open(15,file='../data/sourcesMedWWT.csv')
    do k=1,nsou
        read(14,189,end=1000)alons(k),alats(k), &
        isis2(k),isis1(k),simicro(k),sinano(k),korigin
        icount=icount+1
        write(*,*)'SOURCE',k,isis1(k),isis2(k)
        totsis=totsis+isis1(k)+isis2(k)
        189 format(2(f6.2,1x),I4,1x,I4,1x,2(e12.5,1x),I4)
        xxsi=alons(k)
        yysi=alats(k)
        nsize=2
        factsize(1,1)=0.7
        factsize(2,1)=0.3
        factsize(1,2)=0.5
        factsize(2,2)=0.5
        fact=1

!         write(15,154)alons(k),';',alats(k),';', &
!          isis1(k)*sinano(k)*0.3*0.2,';',isis2(k)*simicro(k)*0.3*0.2,';', &
!          pop(k),';',itype(k)

        154 format(f7.3,a1,f7.3,a1,e12.5,a1,e12.5,a1,f8.1,a1,i1)

    !---xxfi(200um)=0,000016,xxfi(50um)=0,00000025,xxfi(<300)=0,0000081),xxfi(>300)=0,0003)

        do iloop=1,isis1(k)
            do isize=1,nsize
                if(itype(korigin-5000) > 1)then
                    fact=factsize(isize,1)
                else
                    fact=factsize(isize,2)
                endif
                nsp=1
                ivariant=isize
                xxfi=4/3*3.14*(0.5*diam(ivariant,1))**3.* &
                dens(ivariant,1)*1000       !weight(gr)(m=V*rho, V=4/3*R^3)
                nnfi=sinano(k)*fact
                call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !micro
                totload1=totload1+nnfi*xxfi
                totpart1=totpart1+nnfi
            enddo
        enddo

        nsize=4
        scalefactor=1.3
        ttload=0
        do isize=1,nsize
            ivariant=2+isize
            pload(isize)=1./(diam(ivariant,1)*0.5)**scalefactor
            ttload=ttload+pload(isize)
        enddo
        do isize=1,nsize
            pload(isize)=pload(isize)/ttload
        enddo
         
        do iloop=1,isis2(k)
            do isize=1,nsize
                nsp=1
                ivariant=2+isize
                xxfi=4/3*3.14*(0.5*diam(ivariant,1))**3.* &
                dens(ivariant,1)*1000 !weight(gr)(m=V*rho, V=4/3*R^3)

                nnfi=simicro(k)*pload(isize)
                call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !nano
                totload2=totload2+nnfi*xxfi
                totpart2=totpart2+nnfi
            enddo
        enddo
678 continue
    enddo
1000 continue
    close(14)
    call totfish(1,iempty)
    write(*,*)'Sources added',totsis
    write(*,*)'TOTAL PARTICLES<300/>300um',totpart1,totpart2
    write(*,*)'TOTAL BIOMASS<300/>300um',365*totload1*1.e-6, &
    365*totload2*1.e-6
!    if(iempty.lt.50000)then
!        call gathersiPlastic
!    endif
!    call totfish(1,iempty)

!---open NetCDF files
    CFILE1='../data/pom.ibmplasticNew2.nc'
    status=NF_CREATE(CFILE1(1:(INDEX(CFILE1,' '))-1),NF_SHARE,NCID1)!create dataset
    write(*,*)status,NCID1
    status = NF_REDEF(NCID1)
    status = NF_DEF_DIM(NCID1, 'nsi',nsi, nsi_id)
    write(*,*)status,nsi,nsi_id,nsi
    status = NF_REDEF(NCID1)
    status = NF_DEF_VAR(NCID1,'species',NF_INT,1,nsi_id,species_id)
!    status = NF_DEF_VAR(NCID1,'xfi',NF_FLOAT,1,nsi_id,xfi_id)
    status = NF_DEF_VAR(NCID1,'nfi',NF_FLOAT,1,nsi_id,nfi_id)
    status = NF_DEF_VAR(NCID1,'variant',NF_INT,1,nsi_id,variant_id)
    status = NF_DEF_VAR(NCID1,'xsi',NF_FLOAT,1,nsi_id,xsi_id)
    status = NF_DEF_VAR(NCID1,'ysi',NF_FLOAT,1,nsi_id,ysi_id)
    status = NF_DEF_VAR(NCID1,'ref',NF_INT,1,nsi_id,ref_id)
    status = NF_DEF_VAR(NCID1,'iarea',NF_INT,1,nsi_id,iarea_id)
    status = NF_DEF_VAR(NCID1,'fdep',NF_FLOAT,1,nsi_id,fdep_id)
    status = NF_DEF_VAR(NCID1,'rbt',NF_FLOAT,1,nsi_id,rbt_id)
    status = NF_DEF_VAR(NCID1,'fou',NF_FLOAT,1,nsi_id,fou_id)
    status = NF_DEF_VAR(NCID1,'icountdays',NF_INT,1,nsi_id, &
    icountdays_id)
    status = NF_DEF_VAR(NCID1,'dista',NF_FLOAT,1,nsi_id,dista_id)
!    status = NF_DEF_VAR(NCID1,'nschoo',NF_INT,1,nsi_id,nschoo_id)
    status = NF_ENDDEF(ncid1, iret)
    write(*,*)CFILE1
    status = nf_put_var_int(ncid1,species_id,species)
!    status = nf_put_var_real(ncid1,xfi_id,xfi)
    status = nf_put_var_real(ncid1,nfi_id,nfi)
    status = nf_put_var_int(ncid1,variant_id,variant)
    status = nf_put_var_real(ncid1,xsi_id,xsi)
    status = nf_put_var_real(ncid1,ysi_id,ysi)
    status = nf_put_var_int(ncid1,ref_id,ref)
    status = nf_put_var_int(ncid1,iarea_id,iarea)
    status = nf_put_var_int(ncid1,icountdays_id,icountdays)
    status = nf_put_var_real(ncid1,fdep_id,fdep)
    status = nf_put_var_real(ncid1,rbt_id,rbt)
    status = nf_put_var_real(ncid1,fou_id,fou)
    status = nf_put_var_real(ncid1,dista_id,dista)
    status = NF_CLOSE (NCID1)
    totmacro1=0.
    totmacro2=0.
    totmacro3=0.
    do k=1,nsi
        nsp=species(k)
        ivariant=variant(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) == 0) &
        totmacro1=totmacro1+nfi(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) == 77) &
        totmacro2=totmacro2+nfi(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) < 0) &
        totmacro3=totmacro3+nfi(k)
    enddo
    write(*,*)'TOTMACRO1',totmacro1,totmacro2, &
    totmacro3
    stop
end program







subroutine StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin)
!! ??
    use ibm_common_subroutines
    implicit none
    include 'ibmall.fcm'
    integer :: nnn,nn,n,iflagFill,nsp,ivariant,korigin
    real :: xxfi,nnfi,xxsi,yysi,xxsiNew,yysiNew

!---first fill empty S.I
    iflagFill=0
    do nn=1,nmax
        if(nempty(nn) /= 0)then
            nnn=nempty(nn)
            species(nnn)=nsp
            variant(nnn)=ivariant
            iflagFill=1
    !        nfi(nnn)=nnfi*0.5  !test scenario x 0.5
            nfi(nnn)=nnfi
            xfi(nnn)=xxfi
            ref(nnn)=0
            iarea(nnn)=korigin
            nschoo(nnn)=0
            icountdays(nnn)=0
            dista(nnn)=0.
            if(ivariant == 3 .AND. nsp == 2)then
                fou(nnn)=dens(ivariant,nsp)
            else
                fou(nnn)=0.
            endif
            fdep(nnn)=0.
            rbt(nnn)=0.
            nempty(nn)=0
        !    write(*,*)'NEW SI ON EMPTY',nnn
            goto 145
        endif
    enddo

145 continue
    if(iflagFill == 0)then
        write(*,*)'ERROR EMPTY'
    else
        call init_lagrSI(xxsi,yysi,xxsiNew, yysiNew)
        xsi(nnn)=xxsiNew
        ysi(nnn)=yysiNew
!        write(*,*)'OK NEW SI',xxsi,yysi,xxsiNew, yysiNew
    endif
    return
end subroutine StartNew





subroutine totfish(iwrite,icountempty)
!! ??
    include 'ibmall.fcm'
    integer :: ch,i,nn,iwres
    integer :: icountempty,iwrite
    real :: weira(nvariantsmax,nspecies)

    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            weivariant(i,nsp)=0.
            tbvariant(i,nsp)=0.
            tnvariant(i,nsp)=0.
            tsivariant(i,nsp)=0.
        enddo
    enddo
!---Calculation of empty SIs,then fill with new eggs in ersem_fishGrad.F
    do n=1,nmax
        nempty(n)=0
    enddo
    icountempty=0
    do n=1,nsi
        if(variant(n) == 0)then
            icountempty=icountempty+1
            nempty(icountempty)=n
        else
            nsp=species(n)
            ivariant=variant(n)
            tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xfi(n)
            tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)
            tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
            weivariant(ivariant,nsp)=weivariant(ivariant,nsp)+nfi(n)*xfi(n)
        endif
    enddo

    do n=1,nspecies
        do i=1,nvariants(n)
            if(tnvariant(i,n) > 0.)then
                weivariant(i,n)=weivariant(i,n)/tnvariant(i,n)
            else
                weivariant(i,n)=0.
            endif
        enddo
    enddo

    if(iwrite == 1)then
        write(*,*)'NSI=',nsi
        write(*,*)'EMPTY=',icountempty
        do n=1,nspecies
            write(*,*)'SPECIES',n
            adultbiom=0.
            do ivariant=1,nvariants(n)
                write(*,*)'TOTAL BIOMASS',ivariant,tbvariant(ivariant,n)*1.e-6
                write(*,*)'PARTICLES',ivariant,tnvariant(ivariant,n)
                write(*,*)'SIs',ivariant,tsivariant(ivariant,n)
                write(*,*)'PARTICLE WEIGHT(mgr)',ivariant,weivariant(ivariant,n)
            enddo
        enddo
    endif
    return
end subroutine totfish







subroutine init_lagrSI(xilonSI,yilatSI,xxsi, yysi)
!! initialize lagrangian Super Individuals.
    use ibm_common_subroutines
    include 'ibmall.fcm'
    include 'grid.h'
    include 'lagr.h'

    real :: xi,yi !position in cartesian coordinates (m)
    real :: xn,yn,zn
    integer :: icount
    real ::        pi,                g
    parameter ( pi = 3.1415926536, g = 9.81 )
!---Proceed with Initialization - Get Geographic coordinates
!            and Set Cartesian and Grid coordinates

!---Set CARTESIAN coordinates (meters)
    call Geo2Cart(xi, yi, alon(1,1)-(stepx/2.), &
    alat(1,1)-(stepy/2.), xilonSI,yilatSI, pi, dg)
!---position of each particle
    icount=0
50 continue
    icount=icount+1
    factor=1.
    if(icount > 50)factor=5.
    r1 = rand(0)*factor
    r2 = rand(0)
    xn = xi + r1 * rin * cos(2. * pi * r2)
    yn = yi + r1 * rin * sin(2. * pi * r2)
!    zn = 10.
    zn  = 0.
    call FCoord(io, jo, alon(1,1)-(stepx/2.), &
    alat(1,1)-(stepy/2.), stepx, stepy, &
    xn, yn, pi, dg)

!    write(*,*)'TEST',io, jo,h(io, jo),xn,yn

    if(io < 1 .OR. io > im .OR. jo < 1 .OR. jo > jm) goto 50
    if(h(io, jo) <= 1.) goto 50

!---initialize ibm (i,j) and position
    call Cart2Geo(xxsi, yysi, alon(1,1)-(stepx/2.), &
    alat(1,1)-(stepy/2.), xn, yn, pi, dg)

    if(abs(xxsi-xilonSI) > 1.) &
    write(*,*)'RANDX',xi,xn,xi-xn,r1,r2,rin
    if(abs(yysi-yilatSI) > 1.) &
    write(*,*)'RANDY',yi,yn,yi-yn,r1,r2,rin
    return
end subroutine init_lagrSI


