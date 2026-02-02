program prepare_netcdf_ibmPlastic_addRiver
!!  This program adds plastics from river sources
    use poseidon_common_subroutines
    use ibm_common_subroutines
    include "netcdf.inc"
    include 'grid.h'
    include 'ibmallFrag.fcm'

    parameter (nsi_local = 3000,nsou=3250)
    integer :: nsi_id,species_id,xfi_id,nfi_id,variant_id,xsi_id,ysi_id, &
    iflagVariant_id,weirate_id,rbufcum_id, &
    conxfi_id,ref_id,iarea_id,indsi_id,rbt_id,fou_id,nschoo_id, &
    icountEgg_id,keepeggs_id,adday_coho_id,fdep_id,icountdays_id, &
    dista_id,siz_id,fragmt_id,fragind_id

    character indf*2
    real :: xxfi,nnfi,xxsi,yysi
    real :: alons(nsou),alats(nsou),simicro(nsou),simacro(nsou)
    integer :: isis(nsou),iivariant(5),gathall(nvariantsmax,nspecies)
    integer :: iempty
    real ::  pload(5),rsize(5)
    parameter (MINCHK=-900)
    integer :: NCID1,NCID,status
    character CFILE1*128

    write(*,*)'prepNetcdfplastic/prepare_netcdfPOMibmplasticaddRiverFrag.f90'

!    read(*,110) iday2,imo2 !it reads the date and outputs plastics accordingly.
!    write(*,*)iday2,imo2

    read(*,110) iday2
    110 format(1X,i2,1X,i2)
    open(123,file='../data/testsizeRiv.dat',access='append')

!---read INIT.DAT (grid+TSclim,Rmean,TS at boundaries)
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    close(50)
     
    nsi=nmax
    write(*,*)'NSI=',nsi

    status = NF_OPEN('../out/pom.ibmplastic.nc',0, ncid)
    write(*,*)'OK',filename,ncid
!---get variables
    status=nf_inq_varid(ncid,'species',species_id)
    status=nf_inq_varid(ncid,'xfi',xfi_id)
    status=nf_inq_varid(ncid,'siz',siz_id)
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
    status=nf_inq_varid(ncid,'fragmt',fragmt_id)
    status=nf_inq_varid(ncid,'fragind',fragind_id)

    status=nf_get_var_int(ncid,species_id,species)
    status=nf_get_var_int(ncid,variant_id,variant)
    status=nf_get_var_int(ncid,iarea_id,iarea)
    status=nf_get_var_int(ncid,ref_id,ref)
    status=nf_get_var_int(ncid,icountdays_id,icountdays)

    status=nf_get_var_real(ncid,xfi_id,xfi)
    status=nf_get_var_real(ncid,siz_id,siz)
    status=nf_get_var_real(ncid,nfi_id,nfi)
    status=nf_get_var_real(ncid,xsi_id,xsi)
    status=nf_get_var_real(ncid,ysi_id,ysi)
    status=nf_get_var_real(ncid,rbt_id,rbt)
    status=nf_get_var_real(ncid,fou_id,fou)
    status=nf_get_var_real(ncid,fdep_id,fdep)
    status=nf_get_var_real(ncid,dista_id,dista)
    status=nf_get_var_real(ncid,fragmt_id,fragmt)
    status=nf_get_var_real(ncid,fragind_id,fragind)

    status = NF_CLOSE (NCID)
    do k=1,10
        write(*,*)'IBM',species(k),variant(k),ref(k),xsi(k),ysi(k)
    enddo
         
!    call totfish(1,iempty)
!    call gathersiPlastic

!---find empty SIs to fill with new from sources
    call totfish(1,iempty)
    totmacro1=0.
    totmacro2=0.
    totmacro3=0.
    do k=1,nsi
        nsp=species(k)
        ivariant=variant(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) == 0) & !at sea
        totmacro1=totmacro1+nfi(k)
        if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) == 77)& !beach
        totmacro2=totmacro2+nfi(k)
    enddo
    if(ivariant == 1 .AND. nsp == 2 .AND. ref(k) < 0) & !bottom
    totmacro3=totmacro3+nfi(k)
    write(*,*)'TOTMACRO1-SEA/BEACH/BOTTOM',totmacro1,totmacro2, &
    totmacro3

    totmacro3=0.
!---read sources
    icount=0
    totload1=0.
    totload2=0.
    totsis=0.
    write(indf,'(i2.2)')imo2
!    open(14,file='../data/sourcesMedEquaModFill'//indf//'.dat') ! edw diavazoume gia kathe mina anti to annual parakatw. 
    open(14,file='../data/sourcesMedEquaModFillAnnNew.dat') 
    do k=1,nsou
        read(14,189,end=1000)alons(k),alats(k),isis(k),simicro(k),simacro(k),korigin
        icount=icount+1
189     format(2(f6.2,1x),I4,1x,2(e12.5,1x),I4)
        write(*,*)alons(k),alats(k),isis(k),simicro(k),simacro(k),korigin
        write(*,*)'SOURCE',k,isis(k)
        totsis=totsis+isis(k)
        xxsi=alons(k)
        yysi=alats(k)
        totload1=totload1+isis(k)*simicro(k)*0.00036
        totload2=totload2+isis(k)*simacro(k)*0.17

        scalefactor=1.3
      
        ttload=0.
        do isize=1,5
             rsize(isize)=3.5e-4+(isize-1)*0.001
!             write(*,*)'RSIZE_CON',rsize(isize)
             pload(isize)=1./(rsize(isize)*0.5)**scalefactor
             ttload=ttload+pload(isize)
        enddo

       write(*,*)'TTLOAD',ttload



        do iloop=1,isis(k)   !edw spame ta plastika superindividuals se upokatigories tamvas
            ttload2=0
            nsize=5
            do isize=1,nsize
                r1=3.e-4
                r2=50.e-4
                dr=(r2-r1)/float(nsize)
                ii=mod(iday-1,19)+1
                rsize(isize)=r1+dr*(isize-1)+(ii-1)*5.e-5
                write(*,*)'TESTSIZE',iday,ii,isize,rsize(isize)
                pload(isize)=1./(rsize(isize)*0.5)**scalefactor*1.75
                ttload2=ttload2+pload(isize)
            enddo
            ttloadAv=ttloadAv+ttload2/isis(k)
            do isize=1,nsize
                pload(isize)=pload(isize)/ttload
                if(iday.le.19)then
                    write(123,*)'in RiverFrag, fragmentation routines, pload(isize),rsize(isize)',pload(isize),rsize(isize)
                endif
            enddo
            write(*,*)'TTLOAD',ttload,ttloadAv

            do isize=1,nsize
                nsp=1
                nnfi=simicro(k)*pload(isize)
                ssiz=rsize(isize)
                if(ssiz.lt.9.00e-4)then
                    ivariant=3
                else
                    ivariant=4
                endif
                call random_number(r)
                ttfrag=0.
!                ttfrag=-log(r)*tFrag(ivariant,nsp)*0.5*FragRivMicro(ivariant,nsp)
!                ttfrag=tFrag(ivariant,nsp)*FragRivMicro(ivariant,nsp)
                write(*,*)'FRAGMICR',ttfrag
                xxfi=4/3*3.14*(0.5*ssiz)**3.*dens(ivariant,1)*1000  !m=V*rho,V=4/3*R^3
                call StartNew(nsp,ivariant,xxfi,ssiz,nnfi,xxsi,yysi,korigin,ttfrag)
                gathall(ivariant,nsp)=gathall(ivariant,nsp)+1
            enddo
!-------macroplastics
            factSou=1.1
            nsp=2
            do ivariant=1,5
                call random_number(r)
!                ttfrag=-log(r)*tFrag(ivariant,nsp)
                ttfrag=0.
!                ttfrag=-log(r)*tFrag(ivariant,nsp)*0.5*FragRivMacro(ivariant,nsp)
!                ttfrag=tFrag(ivariant,nsp)*FragRivMacro(ivariant,nsp)
!                write(*,*)'FRAGMACR',ttfrag
                xxfi=xfiInit(ivariant,nsp)
!                rsize(isize)=diam1(1,1)+(diam2(6,1)-diam1(1,1))*r !random size 
                ssiz=diam1(ivariant,nsp)+(diam2(ivariant,nsp)-diam1(ivariant,nsp))*r !random size 
!                ssiz=diam(ivariant,nsp)
                nnfi=simacro(k)*riverMacro(ivariant)*riverMacro20(ivariant)*factSou
                call StartNew(nsp,ivariant,xxfi,ssiz,nnfi,xxsi,yysi,korigin,ttfrag)
            enddo
        enddo
    enddo
1000 continue
    close(14)
    call totfish(1,iempty)
    write(*,*)'Sources added'
    write(*,*)'Micro-SIs',(gathall(iage,1),iage=1,6)
    write(*,*)'Macro-SIs',(gathall(iage,2),iage=1,5)
    write(*,*)'TOTAL BIOMASS MICRO/MACRO',365*totload1*1.e-6,365*totload2*1.e-6
    write(*,*)'TOTMACRO1-RIVIN',totmacro1+totmacro2,totmacro3,totmacro1+totmacro2+totmacro3

    ! Gather if empty slots are low
    if(iempty < 250000)then
        write(*,*)'Gathering (River) - empty slots before:',iempty
        call gathersiPlastic
        call totfish(1,iempty)
        write(*,*)'After gathering (River), empty slots:',iempty
    endif


!---open NetCDF files
    CFILE1='../data/pom.ibmplasticNew.nc'
    status=NF_CREATE(CFILE1(1:(INDEX(CFILE1,' '))-1),NF_SHARE,NCID1)!create dataset
    write(*,*)status,NCID1
    status = NF_REDEF(NCID1)
    status = NF_DEF_DIM(NCID1, 'nsi',nsi, nsi_id)
    write(*,*)status,nsi,nsi_id,nsi
    status = NF_REDEF(NCID1)
    status = NF_DEF_VAR(NCID1,'species',NF_INT,1,nsi_id,species_id)
    status = NF_DEF_VAR(NCID1,'xfi',NF_FLOAT,1,nsi_id,xfi_id)
    status = NF_DEF_VAR(NCID1,'siz',NF_FLOAT,1,nsi_id,siz_id)
    status = NF_DEF_VAR(NCID1,'nfi',NF_FLOAT,1,nsi_id,nfi_id)
    status = NF_DEF_VAR(NCID1,'variant',NF_INT,1,nsi_id,variant_id)
    status = NF_DEF_VAR(NCID1,'xsi',NF_FLOAT,1,nsi_id,xsi_id)
    status = NF_DEF_VAR(NCID1,'ysi',NF_FLOAT,1,nsi_id,ysi_id)
    status = NF_DEF_VAR(NCID1,'ref',NF_INT,1,nsi_id,ref_id)
    status = NF_DEF_VAR(NCID1,'iarea',NF_INT,1,nsi_id,iarea_id)
    status = NF_DEF_VAR(NCID1,'fdep',NF_FLOAT,1,nsi_id,fdep_id)
    status = NF_DEF_VAR(NCID1,'rbt',NF_FLOAT,1,nsi_id,rbt_id)
    status = NF_DEF_VAR(NCID1,'fou',NF_FLOAT,1,nsi_id,fou_id)
    status = NF_DEF_VAR(NCID1,'dista',NF_FLOAT,1,nsi_id,dista_id)
    status = NF_DEF_VAR(NCID1,'icountdays',NF_INT,1,nsi_id,icountdays_id)
    status = NF_DEF_VAR(NCID1,'fragmt',NF_FLOAT,1,nsi_id,fragmt_id)
    status = NF_DEF_VAR(NCID1,'fragind',NF_FLOAT,1,nsi_id,fragind_id)
    status = NF_ENDDEF(ncid1, iret)
    write(*,*)CFILE1
    status = nf_put_var_int(ncid1,species_id,species)
    status = nf_put_var_real(ncid1,xfi_id,xfi)
    status = nf_put_var_real(ncid1,siz_id,siz)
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
    status = nf_put_var_real(ncid1,fragmt_id,fragmt)
    status = nf_put_var_real(ncid1,fragind_id,fragind)
    status = NF_CLOSE (NCID1)
    stop
end program







subroutine StartNew(nsp,ivariant,xxfi,ssiz,nnfi,xxsi,yysi,korigin,ttfrag)
!! start a new SI 
    use ibm_common_subroutines
    implicit none
    include 'ibmallFrag.fcm'
    integer :: nnn,nn,n,iflagFill,nsp,ivariant,korigin
    real :: xxfi,nnfi,xxsi,yysi,xxsiNew,yysiNew,ttfrag,ssiz

!---first fill empty S.I
    iflagFill=0
    do nn=1,nmax
        if(nempty(nn) /= 0)then
            if(nempty(nn) < 1 .or. nempty(nn) > nmax) then
                write(*,*)'ERROR: nempty(nn) out of bounds:', nempty(nn)
                stop 'SI creation failed: nempty out of bounds'
            endif
            nnn=nempty(nn)
            species(nnn)=nsp
            variant(nnn)=ivariant
            iflagFill=1
            nfi(nnn)=nnfi
            xfi(nnn)=xxfi
            siz(nnn)=ssiz
            fragmt(nnn)=ttfrag
            fragind(nnn)=0.
            ref(nnn)=0
            iarea(nnn)=korigin
            icountdays(nnn)=0
            nschoo(nnn)=0
            dista(nnn)=0.
            if(nsp == 2 .AND. ivariant <= 4)then
                fou(nnn)=dens(ivariant,nsp)
            else
                fou(nnn)=0.
            endif
            fdep(nnn)=0.
            rbt(nnn)=0.
            nempty(nn)=0
!            write(*,*)'NEW SI ON EMPTY',nnn,nsp,ivariant,nnfi
            goto 145
        endif
    enddo

145 continue
    if(iflagFill == 0)then
        write(*,*)'ERROR EMPTY: No available SI slots. Consider increasing nmax.'
        stop 'SI creation failed: No empty slot'
    else
        call init_lagrSI(xxsi,yysi,xxsiNew, yysiNew)
        xsi(nnn)=xxsiNew
        ysi(nnn)=yysiNew
!        write(*,*)'OK NEW SI',xxsi,yysi,xxsiNew, yysiNew,ivariant
!        write(*,*)'OK NEW SI',nsp,ivariant,nnfi,nnn
    endif
    return
end subroutine StartNew






subroutine totfish(iwrite,icountempty)
!! ??
    include 'ibmallFrag.fcm'
    integer :: ch,i,nn,iwres
    integer :: icountempty,iwrite
    real :: weira(nvariantsmax,nspecies)
    real :: countd(nvariantsmax,nspecies)

    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            weivariant(i,nsp)=0.
            tbvariant(i,nsp)=0.
            tnvariant(i,nsp)=0.
            tsivariant(i,nsp)=0.
            countd(i,nsp)=0.
            tsivariantBea(i,nsp)=0.
            tsivariantBot(i,nsp)=0.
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
            tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xfiInit(ivariant,nsp)
            tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)
            tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
            if(ref(n) > 0)tsivariantBea(i,nsp)=tsivariantBea(i,nsp)+1
            if(ref(n) == -1)tsivariantBot(i,nsp)=tsivariantBot(i,nsp)+1
            weivariant(ivariant,nsp)=weivariant(ivariant,nsp)+nfi(n)*xfiInit(ivariant,nsp)
            countd(ivariant,nsp)=countd(ivariant,nsp)+icountdays(n)*nfi(n)
        endif
    enddo

    do n=1,nspecies
        do i=1,nvariants(n)
            if(tnvariant(i,n) > 0.)then
                weivariant(i,n)=weivariant(i,n)/tnvariant(i,n)
                countd(i,n)=countd(i,n)/tnvariant(i,n)
            else
                weivariant(i,n)=0.
                countd(i,n)=0.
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
                write(*,*)'SIs-BEACH',ivariant,tsivariantBea(ivariant,n)
                write(*,*)'SIs-BOT',ivariant,tsivariantBot(ivariant,n)
!                write(*,*)'PARTICLE WEIGHT(mgr)',ivariant,weivariant(ivariant,n)
                write(*,*)'DAYS',ivariant,countd(ivariant,n)
            enddo
        enddo
    endif
    return
end subroutine totfish







subroutine init_lagrSI(xilonSI,yilatSI,xxsi, yysi)
!! initialize lagrangian Super Individuals.
    use ibm_common_subroutines
    include 'ibmallFrag.fcm'
    include 'grid.h'
    include 'lagr.h'

    real :: xi,yi !position in cartesian coordinates (m)
    real :: xn,yn,zn
    real ::     pi,                g
    parameter ( pi = 3.1415926536, g = 9.81 )


!---Proceed with Initialization - Get Geographic coordinates
!            and Set Cartesian and Grid coordinates
    call Geo2Cart(xi, yi, alon(1,1)-(stepx/2.), &
        alat(1,1)-(stepy/2.), xilonSI,yilatSI, pi, dg)
!---position of each particle
50 continue
    r1 = rand(0)
    r2 = rand(0)
    xn = xi + r1 * rin * cos(2. * pi * r2)
    yn = yi + r1 * rin * sin(2. * pi * r2)
!    zn = 10.
    zn = 0.

    call FCoord(io, jo, alon(1,1)-(stepx/2.), &
    alat(1,1)-(stepy/2.), stepx, stepy, &
    xn, yn, pi, dg)

!    write(*,*)'TEST',io, jo,yn,yi,r2,sin(2. * pi * r2),pi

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



