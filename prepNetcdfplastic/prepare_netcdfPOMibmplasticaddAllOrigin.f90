program WRITE_NETCDF
!!  This program reads INIT.DAT and writes plastic netcdf files
    use poseidon_common_subroutines
    use ibm_common_subroutines
    include "netcdf.inc"
    include 'grid.h'
    include 'sesame_params.h'
    include 'fishIBM_Ori.fcm'
    include 'lagr_Ori.h'

    parameter (nsi_local = 3000,nsou=3250)
    integer :: nsi_id,species_id,xfi_id,nfi_id,variant_id,xsi_id,ysi_id, &
    iflagVariant_id,weirate_id,rbufcum_id, &
    conxfi_id,ref_id,iarea_id,indsi_id,rbt_id,fou_id,nschoo_id, &
    icountEgg_id,keepeggs_id,adday_coho_id,fdep_id,icountdays_id, &
    chardim(2),char_id
    real ::        pi,                g
    parameter ( pi = 3.1415926536, g = 9.81 )
    real :: xilon(n_upper$g),yilat(n_upper$g)
    real :: ref2d(im,jm,nvariantsmax,nspecies)
    character indf*2,indf1*2,indf2*2,indf3*2
    real :: xxfi,nnfi,xxsi,yysi
    real :: alonsRiv(nsou),alatsRiv(nsou)
    real :: simicroRiv(nsou),simacroRiv(nsou)
    real :: alonsWWT(nsou),alatsWWT(nsou)
    real :: simicroWWT(nsou),sinanoWWT(nsou)
    integer :: isisRiv(nsou),isis1wwt(nsou),isis2wwt(nsou),itype(nsou)
    real :: alonsBea(nsou),alatsBea(nsou)
    real :: simacroBea(nsou)
    integer :: isisBea(nsou)
    real :: burial(nvariantsmax,nspecies)
    data burial(1:nvariants1,1)/0.07,0.07,0.07,0.07,0.07,0.07/
    data burial(1:nvariants2,2)/0.01,0.01,0.05,0.05,0.05/
    real ::  pload(4),factsize(2,2)
    integer ::  idone(nmax,nvariantsmax,nspecies)
    integer ::  ngathall(nvariantsmax,nspecies)
    real ::     removed
    integer ::  randomf1
    real :: totallrm(nvariantsmax,nspecies),totall(nvariantsmax,nspecies)
    integer :: bot(nmax)
    real :: allnfi(nvariantsmax,nspecies,nsoumax)
    integer :: allsis(nvariantsmax,nspecies,nsoumax)
    parameter (MINCHK=-900)
    integer :: NCID1,NCID,status
    character CFILE1*128

    read(*,110) iday2,imo2,iyr2
    write(*,*)iday2,imo2,iyr2
    110 format(1X,i2,1X,i2,1X,i2)
!---read INIT.DAT (grid+TSclim,Rmean,TS at boundaries)
    open(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    read(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    close(50)
    do j=1,jm
        do i=1,im
            fsm(i,j)=1.
            if(h(i,j) <= 1.)fsm(i,j)=0.
        enddo
    enddo
!---get coastal sites
!---find coast
    do j=1,jm
        do i=1,im
            coast(i,j)=0
            if(fsm(i,j) == 0.)then
                nav=0
                do jj=-1,1
                    do ii=-1,1
                        if(i+ii > 0 .AND. i+ii <= im .AND. j+jj > 0 &
                         .AND. j+jj <= jm)then
                            nav=(fsm(i+ii,j+jj))+nav
                        endif
                    enddo
                enddo
                if (nav > 0.)then
                    coast(i,j)=1
                endif
            endif
        enddo
    enddo
!    iw = 0
!    do j = 1, jm
!        do i = 1, im
!            if( coast(i,j).eq.1)then
!                iw=iw+1
!                xilon(iw) = alon(i,j)
!                yilat(iw) = alat(i,j)
!                iarea(iw) = 9999
!                write(*,*)i,j,iw,xilon(iw),yilat(iw)
!            endif
!        enddo
!    enddo
!    ncoast=iw
!    123  continue
    nsi=nmax
    write(*,*)'NSI=',nsi

    status = NF_OPEN('../out/pom.ibmplastic.nc',0, ncid)
!    status = NF_OPEN('../data/pom.ibmplastic1520coast2fouCha.nc',0, ncid)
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
!    status=nf_inq_varid(ncid,'nschoo',nschoo_id)
    status=nf_get_var_int(ncid,species_id,species)
    status=nf_get_var_int(ncid,variant_id,variant)
    status=nf_get_var_int(ncid,iarea_id,iarea)
    status=nf_get_var_int(ncid,ref_id,ref)
    status=nf_get_var_int(ncid,icountdays_id,icountdays)
!    status=nf_get_var_int(ncid,nschoo_id,nschoo)
!    status=nf_get_var_real(ncid,xfi_id,xfi)
    status=nf_get_var_real(ncid,nfi_id,nfi)
    status=nf_get_var_real(ncid,xsi_id,xsi)
    status=nf_get_var_real(ncid,ysi_id,ysi)
    status=nf_get_var_real(ncid,rbt_id,rbt)
    status=nf_get_var_real(ncid,fou_id,fou)
    status=nf_get_var_real(ncid,fdep_id,fdep)
    status = NF_CLOSE (NCID)
    write(*,*)'READ'

    do ii=1,100
!       do i=1,200
        if(variant(ii) == 1 .AND. species(ii) == 1)write(*,*)'FDEP',ii,ref(ii),fdep(ii)
    !        if(iarea(ii,i).ne.0)write(*,*)'TEST1',ii,i,species(ii),variant(ii),iarea(ii,i),nfi(ii),ref(ii)
    !    enddo
    enddo
!    goto 345
!---find empty SIs to fill with new from sources
    call totfish(1,iempty)
    write(*,*)'TOT'
    itot=0
    open(34,file='../in/sources.bin', &
!    open(34,file='HindPlastic12assimSinkDepBeach144cha/FISHOUT/sources100102.bin',
    form='unformatted')
    do isou=1,nsoumax
        icount=0
        read(34)icmax
        if(icmax > 0)then
            itot=itot+icmax
            write(*,*)'COUNTSOU-READ',isou,icmax
            read(34)(countsou(isou,ic),ic=1,icmax)
            read(34)(sisou(isou,ic),ic=1,icmax)
            do ic=1,icmax
                nn=sisou(isou,ic)
                if(variant(nn) == 0.)then
                    countsou(isou,ic)=0
                    sisou(isou,ic)=0
                endif
            enddo
            do ic=1,icmax
                if(sisou(isou,ic) <= 500)then
                    nn=sisou(isou,ic)
            !        write(*,*)'TESTSOU1',isou,ic,nn,species(nn),variant(nn),countsou(isou,ic)
                endif
            enddo
    !        do ic=1,icmax
    !            if(countsou(isou,ic).ne.0)then
    !                write(*,*)'ISOU',isou,countsou(isou,ic),sisou(isou,ic)
    !            endif
    !        enddo
        endif
    enddo
    close(34)
!    goto 568
!    stop
    open(45,file='allnfi.dat')
    write(*,*)'COUNTSOU-TOT1',itot
!--read sources
    icount=0
    write(indf,'(i2.2)')imo2
!    open(14,file='../data/sourcesMedEquaModFill'//indf//'.dat')
    open(14,file='../data/sourcesMedEquaModFillAnnNew1.dat')
    do k=1,nsou
        read(14,189,end=1000)alonsRiv(k),alatsRiv(k), &
        isisRiv(k),simicroRiv(k),simacroRiv(k),korigin
        icount=icount+1
        189 format(2(f6.2,1x),I4,1x,2(e12.5,1x),I4)
        write(*,*)alonsRiv(k),alatsRiv(k), &
        isisRiv(k),simicroRiv(k),simacroRiv(k),korigin
        write(*,*)'RIV SOURCE',k,isisRiv(k),korigin
        xxsi=alonsRiv(k)
        yysi=alatsRiv(k)
        do ivariant=1,6
            allsis(ivariant,1,korigin)=isisRiv(k)
        enddo
        do ivariant=1,5
            allsis(ivariant,2,korigin)=isisRiv(k)
        enddo
        do iloop=1,isisRiv(k)
    !---microplastics small
        !    nsize=2
        !    do isize=1,nsize
        !        nsp=1
        !        ivariant=isize
        !        xxfi=4/3*3.14*(0.5*diam(ivariant,1))**3.*dens(ivariant,1)*1000 !weight(gr)(m=V*rho,V=4/3*R^3)
        !        nnfi=simicroRiv(k)*0.7
        !        allnfi(ivariant,1,korigin)=nnfi
        !        call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !micro
        !    enddo
        !---microplastics large
            scalefactor=1.4
            ttload=0
            nsize=4
            do isize=1,nsize
                ivariant=2+isize
                pload(isize)=1./(diam(ivariant,1)*0.5)**scalefactor
                ttload=ttload+pload(isize)
            enddo
            do isize=1,nsize
                pload(isize)=pload(isize)/ttload
            enddo
            do isize=1,nsize
                nsp=1
                ivariant=2+isize
                xxfi=4/3*3.14*(0.5*diam(ivariant,1))**3.* &
                dens(ivariant,1)*1000 !weight(gr)(m=V*rho,V=4/3*R^3)
                nnfi=simicroRiv(k)*pload(isize)*10
                allnfi(ivariant,1,korigin)=nnfi
                call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !nano
            enddo
        !---macroplastics
            nsp=2
            ivariant=1
            xxfi=0.1
            nnfi=1.1*simacroRiv(k)*0.946  !1.1 due to used mean weight 0.185 instead of 0.17
            allnfi(ivariant,2,korigin)=nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (5mm-2cm)
            nsp=2
            ivariant=2
            xxfi=1.
            nnfi=1.1*simacroRiv(k)*0.0475
            allnfi(ivariant,2,korigin)=nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (2cm-20cm)
            nsp=2
            ivariant=3
            xxfi=10.
            nnfi=1.1*simacroRiv(k)*0.0065*0.4
            allnfi(ivariant,2,korigin)=nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (>20cm) bottle
            nsp=2
            ivariant=4
            xxfi=10.
            nnfi=1.1*simacroRiv(k)*0.0065*0.4
            allnfi(ivariant,2,korigin)=nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (>20cm) bag
            nsp=2
            ivariant=5
            xxfi=10.
            nnfi=1.1*simacroRiv(k)*0.0065*0.3
            allnfi(ivariant,2,korigin)=nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro (>20cm) foam
        enddo
    enddo
1000 continue
    close(14)
    call totfish(1,iempty)
    write(*,*)'River Sources added'
123 continue
!---read sources
    icount=0
    totsis=0
!    open(14,file='../data/sourcesMed_wwtNew2aris.dat')
    open(124,file='wwtSourcesMedpoptype211.dat')
    do i=1,1137
        read(124,*)pop,icountry,itype(i),ratiotreat
        if(itype(i) < 0.)itype(i)=1
    enddo
    close(124)
    open(14,file='../data/sourcesMed_wwtNew221.dat')
!    open(14,file='../data/sourcesMed_wwtNew3.dat')
    do k=1,nsou
        read(14,199,end=2000)alonsWWT(k),alatsWWT(k), &
        isis2wwt(k),isis1wwt(k),simicroWWT(k),sinanoWWT(k),korigin
        icount=icount+1
        write(*,*)'SOURCE',k,isis1wwt(k),isis2wwt(k),korigin
        totsis=totsis+isis1wwt(k)+isis2wwt(k)
        199 format(2(f6.2,1x),I4,1x,I4,1x,2(e12.5,1x),I4)
        do ivariant=1,2
            allsis(ivariant,1,korigin)=isis1wwt(k)
        enddo
        do ivariant=3,6
            allsis(ivariant,1,korigin)=isis2wwt(k)
        enddo
        xxsi=alonsWWT(k)
        yysi=alatsWWT(k)
        nsize=2
        factsize(1,1)=0.7
        factsize(2,1)=0.3
        factsize(1,2)=0.5
        factsize(2,2)=0.5
        fact=1.
        do iloop=1,isis1wwt(k)
            do isize=1,nsize
                if(itype(korigin-5000) > 1)then
                    fact=factsize(isize,1)
                else
                    fact=factsize(isize,2)
                endif
                nsp=1
                ivariant=isize
                xxfi=4/3*3.14*(0.5*diam(ivariant,1))**3.* &
                dens(ivariant,1)*1000 !weight(gr)(m=V*rho, V=4/3*R^3)
                nnfi=sinanoWWT(k)*0.3*0.2*fact
                allnfi(ivariant,1,korigin)=nnfi
                call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !micro
            enddo
        enddo
        nsize=4
        scalefactor=1.4
        ttload=0
        do isize=1,nsize
            ivariant=2+isize
            pload(isize)=1./(diam(ivariant,1)*0.5)**scalefactor
            ttload=ttload+pload(isize)
        enddo
        do isize=1,nsize
            pload(isize)=pload(isize)/ttload
        enddo
        do iloop=1,isis2wwt(k)
            do isize=1,nsize
                nsp=1
                ivariant=2+isize
                xxfi=4/3*3.14*(0.5*diam(ivariant,1))**3.* &
                dens(ivariant,1)*1000 !weight(gr)(m=V*rho, V=4/3*R^3)
                nnfi=simicroWWT(k)*0.3*pload(isize)*0.2
                allnfi(ivariant,1,korigin)=nnfi
                call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !nano
            enddo
        enddo
    enddo
2000 continue
    close(14)
    call totfish(1,iempty)
    goto 567
!---find empty SIs to fill with new from sources
    do k=1,nsi
        nsp=species(k)
        ivariant=variant(k)
        if(ivariant /= 0)then
            if(ref(k) == 99)then
                call Geo2Cart(xo(k), yo(k), xleft-(xres/2.), &
                ybot-(xres/2.), xsi(k),ysi(k), pi, dg)
                call FCoord(io, jo, xleft-(xres/2.), &
                ybot-(xres/2.), xres, xres, &
                xo(k), yo(k), pi, dg)
                ref2d(io,jo,ivariant,nsp)=k
        !        write(*,*)'COAST',nsp,ivariant,k,xsi(k),ysi(k),io,jo
        !        if(fsm(io,jo).eq.1)write(*,*)'NO-COAST',nsp,ivariant,k,xsi(k),ysi(k)
            endif
        endif
    enddo
!---first start new beach SI to stay in the beach
    icount=0
    do k=1,nsi
        nsp=species(k)
        ivariant=variant(k)
        iref=ref(k)
        if(nsp == 2 .AND. iref == 77)then
            call Geo2Cart(xo(k), yo(k), xleft-(xres/2.), &
            ybot-(xres/2.), xsi(k),ysi(k), pi, dg)
            call FCoord(io, jo, xleft-(xres/2.), &
            ybot-(xres/2.), xres, xres, &
            xo(k), yo(k), pi, dg)
    !        write(*,*)'BEACH',k,nsp,ivariant,iref,io,jo
            icount=icount+1
            if(ref2d(io,jo,ivariant,nsp) > 0)then
                kk=ref2d(io,jo,ivariant,nsp)
        !        write(*,*)'INIT-COAST',ivariant,k,io,jo,kk,fsm(io,jo)
            else
                fnav=fsm(io,jo)+fsm(io+1,jo)+fsm(io-1,jo)+fsm(io,jo-1)+ &
                fsm(io,jo-1)+fsm(io-1,jo-1)+fsm(io+1,jo+1)+fsm(io+1,jo-1)+ &
                fsm(io-1,jo+1)
                if(fnav == 0.)then
                    do ii=io-2,io+2
                        do jj=jo-2,jo+2
                            fnav=fsm(ii,jj)+fsm(ii+1,jj)+fsm(ii-1,jj)+fsm(ii,jj-1)+ &
                            fsm(ii,jj-1)+fsm(ii-1,jj-1)+fsm(ii+1,jj+1)+fsm(ii+1,jj-1)+ &
                            fsm(ii-1,jj+1)
                            if(fsm(ii,jj) == 0. .AND. fnav > 0.)then
                                if(ref2d(ii,jj,ivariant,nsp) > 0)then
                                    kk=ref2d(ii,jj,ivariant,nsp)
                            !        write(*,*)'FIND-COAST',ivariant,k,io,jo,kk,fsm(io,jo)
                                    goto 678
                                endif
                            endif
                        enddo
                    enddo
                endif
        !        write(*,*)'NOCOAST',ivariant,k,io,jo
678 continue
            endif
            if(ivariant == 1)then
                factBea=0.0005
            elseif(ivariant == 2)then
                factBea=0.0005
            else
                factBea=0.05
            endif
    !        nfi(kk)=nfi(kk)+nfi(k)*factBea
    !        nfi(k)=nfi(k)-nfi(k)*factBea
        endif
    enddo

!---read sources
567 continue
    write(*,*)'START-BEACH',icount
!---read sources
    icount=0
    open(14,file='../data/sourcesMed_coast51.dat')
    do k=1,nsou
        read(14,209,end=3000)alonsBea(k),alatsBea(k), &
        isisBea(k),simacroBea(k),korigin
        icount=icount+1
        write(*,*)'SOURCE-BEACH',k,isisBea(k),korigin
        209 format(2(f6.2,1x),I4,1x,e12.5,1x,I4)
        xxsi=alonsBea(k)
        yysi=alatsBea(k)

!        icount=0
!        do k=1,ncoast
!            icount=icount+1
!            xxsi=xilon(iw)
!            yysi=yilat(iw)
!            isis(k)=1
!            simacro(k)=???
        do ivariant=1,5
            allsis(ivariant,2,korigin)=isisBea(k)
        enddo

        do iloop=1,isisBea(k)
    !       nsp=1
    !       ivariant=1
    !       xxfi=0.0000006
    !       nnfi=simicro(k)*0.7
    !       call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !micro
    !       nsp=1
    !       ivariant=2
    !       xxfi=0.003
    !       nnfi=simicro(k)*0.3
    !       call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !nano
            nsp=2
            ivariant=1
            xxfi=0.1
            nnfi=simacroBea(k)*0.946
            allnfi(ivariant,2,korigin)=nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin)
        !---macro(5mm-2cm)
            nsp=2
            ivariant=2
            xxfi=1.
            nnfi=simacroBea(k)*0.045
            allnfi(ivariant,2,korigin)=nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin)
        !---macro(2cm-20cm)
            nsp=2
            ivariant=3
            xxfi=10.
            nnfi=simacroBea(k)*0.01*0.4
            allnfi(ivariant,2,korigin)=nnfi
        !    write(*,*)'NEW SI',nsp,ivariant,nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro(>20cm) bottle
            nsp=2
            ivariant=4
            xxfi=10.
            nnfi=simacroBea(k)*0.01*0.3
            allnfi(ivariant,2,korigin)=nnfi
        !    write(*,*)'NEW SI',nsp,ivariant,nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro(>20cm) bag
            nsp=2
            ivariant=5
            xxfi=10.
            nnfi=simacroBea(k)*0.01*0.3
            allnfi(ivariant,2,korigin)=nnfi
        !    write(*,*)'NEW SI',nsp,ivariant,nnfi
            call StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin) !macro(>20cm) foam
        enddo
    enddo
3000 continue
    close(14)
    write(*,*)'SOURCES'
568 continue
    call totfish(1,iempty)
    do isou=1,nsoumax
        icount=0
        do ic=1,nsisoumax
            if(countsou(isou,ic) == 0)icount=icount+1
    !        if(countsou(isou,ic).ne.0)write(*,*)'SOU-NEW',isou,countsou(isou,ic),sisou(isou,ic)
        enddo
    !    write(*,*)'COUNTSOU',icount
        if(icount == 0)write(*,*)'LIMIT',isou
    enddo

!---remove randomly burial SIs instead of reducing nfi
!    goto 234
    do k=1,nsi
        nsp=species(k)
        ivariant=variant(k)
        if(ivariant /= 0)then
            if(ref(k) == 77)then
                ngathall(ivariant,nsp)=ngathall(ivariant,nsp)+1
                totall(ivariant,nsp)=totall(ivariant,nsp)+nfi(k)
                idone(ngathall(ivariant,nsp),ivariant,nsp)=k
            endif
        endif
    enddo
    do nsp=1,nspecies
        do ivariant=1,nvariants(nsp)
            icount=0
            removed=0
            write(*,*)'REMOVE BEACH',nsp,ivariant, &
                ngathall(ivariant,nsp)*burial(ivariant,nsp), &
                ngathall(ivariant,nsp)
            do nn=1,ngathall(ivariant,nsp)*burial(ivariant,nsp)
                nnn=randomf1(1,ngathall(ivariant,nsp))
                n=idone(nnn,ivariant,nsp)
                totallrm(ivariant,nsp)=totallrm(ivariant,nsp)+nfi(n)
        !        write(*,*)nn,nnn,n,ref(n),variant(n)
                variant(n)=0
                icount=icount+1
                removed=removed+nfi(n)
            !---reset to zero the source counter
                do i=1,imaxsou
                    iarea2=mod(iarea(n,i),10000)
                    if(iarea2 > 0)then
                        do isou=1,nsoumax
                            if(sisou(iarea2,isou) == n)then
                                countsou(iarea2,isou)=0
                                sisou(iarea2,isou)=0
                            endif
                        enddo
                    endif
                enddo
            enddo
            write(*,*)'REMOVED',nsp,ivariant,icount,removed
        enddo
    enddo
234 continue

    do nsp=1,nspecies
        do ivariant=1,nvariants(nsp)
            write(*,*)'BEACHED',nsp,ivariant,totallrm(ivariant,nsp)/totall(ivariant,nsp)
        enddo
    enddo

!---increase bottle density
    icount=0
    do n=1,nsi
        if(species(n) == 2 .AND. variant(n) == 3 .AND. ref(n) == 0)then
            icount=icount+1
            bot(icount)=n
        endif
    enddo
    do n=1,int(icount*0.012)
        nnn=randomf1(1,icount)
        nn=bot(nnn)
        fou(nn)=1300.
!        write(*,*)'BOTTLE',icount,n,nn,nnn,species(nn),variant(nn)
    enddo
!-----
    call totfish(1,iempty)
    call gathersiPlastic
    if(iempty < 300000)then
        call gathersiPlastic
    endif
    write(*,*)'END GATHER'
345 continue
!---open NetCDF files
    CFILE1='../data/pom.ibmplasticNew.nc'
    status=NF_CREATE(CFILE1(1:(INDEX(CFILE1,' '))-1),NF_SHARE,NCID1)!create dataset
    write(*,*)status,NCID1
    status = NF_REDEF(NCID1)
    status = NF_DEF_DIM(NCID1, 'nsi',nsi, nsi_id)
    istatus = NF_DEF_DIM(NCID1, 'str',imaxsou, char_id)
    chardim(1)=char_id
    chardim(2)=nsi_id
    write(*,*)status,nsi,nsi_id,nsi
    status = NF_REDEF(NCID1)
    status = NF_DEF_VAR(NCID1,'species',NF_INT,1,nsi_id,species_id)
!    status = NF_DEF_VAR(NCID1,'xfi',NF_FLOAT,1,nsi_id,xfi_id)
    status = NF_DEF_VAR(NCID1,'nfi',NF_FLOAT,1,nsi_id,nfi_id)
    status = NF_DEF_VAR(NCID1,'variant',NF_INT,1,nsi_id,variant_id)
    status = NF_DEF_VAR(NCID1,'xsi',NF_FLOAT,1,nsi_id,xsi_id)
    status = NF_DEF_VAR(NCID1,'ysi',NF_FLOAT,1,nsi_id,ysi_id)
    status = NF_DEF_VAR(NCID1,'ref',NF_INT,1,nsi_id,ref_id)
    status = NF_DEF_VAR(NCID1,'iarea',NF_INT,2,chardim,iarea_id)
    status = NF_DEF_VAR(NCID1,'fdep',NF_FLOAT,1,nsi_id,fdep_id)
    status = NF_DEF_VAR(NCID1,'rbt',NF_FLOAT,1,nsi_id,rbt_id)
    status = NF_DEF_VAR(NCID1,'fou',NF_FLOAT,1,nsi_id,fou_id)
    status = NF_DEF_VAR(NCID1,'icountdays',NF_INT,1,nsi_id,icountdays_id)
!    status = NF_DEF_VAR(NCID1,'nschoo',NF_SHORT,1,nsi_id,nschoo_id)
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
!    status = nf_put_var_int(ncid1,nschoo_id,nschoo)
    status = nf_put_var_int(ncid1,icountdays_id,icountdays)
    status = nf_put_var_real(ncid1,fdep_id,fdep)
    status = nf_put_var_real(ncid1,rbt_id,rbt)
    status = nf_put_var_real(ncid1,fou_id,fou)
    status = NF_CLOSE (NCID1)

!    do ii=1,100
!        do i=1,200
!            if(iarea(ii,i).ne.0)write(*,*)'TEST2',ii,i,species(ii),variant(ii),iarea(ii,i),nfi(ii),ref(ii)
!        enddo
!    enddo

    itot=0
    open(34,file='sourcesNew.bin',form='unformatted')
    do isou=1,nsoumax
!      do ic=1,icmax
!          nn=sisou(isou,ic)
!          if(variant(nn).eq.0.)then
!              countsou(isou,ic)=0
!              sisou(isou,ic)=0
!          endif
!      enddo
        do ic=nsisoumax,1,-1
            icmax=0
            if(countsou(isou,ic) /= 0.)then
                icmax=ic
                goto 777
            endif
        enddo
777 continue
        write(34)icmax
        if(icmax > 0)then
            itot=itot+icmax
            write(*,*)'COUNTSOU-WRITE',isou,icmax
            do ic=1,icmax
                if(sisou(isou,ic) <= 500)then
                    nn=sisou(isou,ic)
            !        write(*,*)'TESTSOU2',isou,ic,nn,species(nn),variant(nn),countsou(isou,ic)
                endif
            enddo
            write(34)(countsou(isou,ic),ic=1,icmax)
            write(34)(sisou(isou,ic),ic=1,icmax)
        endif
    enddo
    close(34)
    write(*,*)'COUNTSOU-TOT',itot

    do n=2,nsoumax
        write(45,789)((allnfi(ivariant,nsp,n),ivariant=1,nvariants(nsp)),nsp=1,2)
        write(45,788)((allsis(ivariant,nsp,n),ivariant=1,nvariants(nsp)),nsp=1,2)
    enddo
    close(45)
    
    789 format(11(e12.5,2X))
    788 format(11(i4,2X))
    stop
end program







subroutine StartNew(nsp,ivariant,xxfi,nnfi,xxsi,yysi,korigin)
!! ??
    implicit none
    include 'fishIBM_Ori.fcm'
    integer :: nnn,nn,n,iflagFill,nsp,ivariant,korigin
    real :: xxfi,nnfi,xxsi,yysi,xxsiNew,yysiNew
    integer :: isou

!---first fill empty S.I
    iflagFill=0
    do nn=1,nmax
        if(nempty(nn) /= 0)then
            nnn=nempty(nn)
            species(nnn)=nsp
            variant(nnn)=ivariant
            iflagFill=1
            nfi(nnn)=nnfi
            xfi(nnn)=xxfi
            ref(nnn)=0
            iarea(nnn,1)=korigin+10000
        !---fill source array
            write(*,*)
            do isou=1,nsisoumax
                if(countsou(korigin,isou) == 0)then
                    write(*,*)'StartSou',isou,korigin,nnn
                    countsou(korigin,isou)=1
                    sisou(korigin,isou)=nnn
                    goto 134
                endif
            enddo
134 continue
        !----------------------
            icountdays(nnn)=0
            if(ivariant == 3 .AND. nsp == 2)then
                fou(nnn)=dens(ivariant,nsp)
            else
                fou(nnn)=0.
            endif
            nschoo(nnn)=0
!            icountdays(nnn)=5
            fdep(nnn)=0.
            rbt(nnn)=0.
            nempty(nn)=0
!            write(*,*)'NEW SI ON EMPTY',nnn
            goto 145
        endif
    enddo
145 continue

    if(iflagFill == 0)then
        write(*,*)'ERROR EMPTY'
    else
        call init_lagrSI(xxsi,yysi,xxsiNew, yysiNew,korigin)
        xsi(nnn)=xxsiNew
        ysi(nnn)=yysiNew
!        write(*,*)'OK NEW SI',xxsi,yysi,xxsiNew, yysiNew,ivariant
!        write(*,*)'OK NEW SI',nsp,ivariant,nnfi,nnn
    endif
    return
end subroutine StartNew






subroutine initfish(nsi_local)
!! Initialize Super Individual populations
    include 'fishIBM_Ori.fcm'
    integer :: ch,i,nar,nn
    integer :: icountempty
    real :: factor
    integer :: ipat,jpat,ii,init_nsi(nspecies),ic,iadd,init_nsiall
    integer :: nsp

!---set initial SI polutations
! multiply with factor to get the correct total biomass
    init_nsiall=0
    write(*,*)'Initialise Fish, SPECIES='
    do nsp=1,nspecies
        init_nsi(nsp)=0
        write(*,*)'SPECIES=',nspecies,nvariants(1),nvariants(2)
        ic=0
        do i=1,nvariants(nsp)
            write(*,*)'AGE',i,nsiInit(i,nsp)
            init_nsi(nsp)=init_nsi(nsp)+nsiInit(i,nsp)
            init_nsiall=init_nsiall+nsiInit(i,nsp)
            if(nsiInit(i,nsp) > 0)then
                ic=ic+1
                icvariant(i,nsp)=ic
            endif
        enddo
        write(*,*)'NSIs',init_nsi(nsp)
    enddo
    write(*,*)'NSIs',init_nsiall
!    nsi=init_nsiall
    nsi=nmax

!---Initialize fish of different variants
    iadd=0
    do nsp=1,nspecies
        write(*,*)'Species',nsp
        do i=1,nvariants(nsp)
            write(*,*)'Variant',i
            do nn=1,nsiInit(i,nsp)
                ch=(nvariantloc*(nn-1)+icvariant(i,nsp)+iadd)*10  !nsi1/nsi4+1
                variant(ch)=i
                species(ch)=nsp
                xfi(ch)=xfiInit(i,nsp)
                nfi(ch)=nfiInit(i,nsp)*factorBiom(nsp)
                write(*,*)'Variant',i,ch,real(xfi(ch)),real(nfi(ch))
            enddo
        enddo
        iadd=iadd+init_nsi(nsp)
    enddo
    call totfish(1,iempty)
    return
end subroutine initfish






subroutine totfish(iwrite,icountempty)
!! ??
    include 'fishIBM_Ori.fcm'
    integer :: ch,i,nn,iwres
    integer :: icountempty,iwrite
    real :: weira(nvariantsmax,nspecies)
    real :: countd(nvariantsmax,nspecies)
    parameter (areamed=2504632.)      !km2

    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            weivariant(i,nsp)=0.
            tbvariant(i,nsp)=0.
            tnvariant(i,nsp)=0.
            tnvariant100(i,nsp)=0.
            tnvariantBot(i,nsp)=0.
            tnvariantBea(i,nsp)=0.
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
            tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xfi(n)
            tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)
            tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1
            if(fdep(n) > -10)then
                tnvariant100(ivariant,nsp)=tnvariant100(ivariant,nsp)+ &
                nfi(n)
            endif
            if(ref(n) > 0)then
                tsivariantBea(ivariant,nsp)=tsivariantBea(ivariant,nsp)+1
                tnvariantBea(ivariant,nsp)=tnvariantBea(ivariant,nsp)+nfi(n)
            endif
            if(ref(n) == -1)then
                tsivariantBot(ivariant,nsp)=tsivariantBot(ivariant,nsp)+1
                tnvariantBot(ivariant,nsp)=tnvariantBot(ivariant,nsp)+nfi(n)
            endif
            weivariant(ivariant,nsp)=weivariant(ivariant,nsp)+nfi(n)*xfi(n)
            countd(ivariant,nsp)=countd(ivariant,nsp)+ &
            icountdays(n)*nfi(n)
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
                write(*,*)'PARTICLES',ivariant,tnvariant(ivariant,n)/areamed
                write(*,*)'PARTICLES-10m',ivariant,tnvariant100(ivariant,n)/areamed
                write(*,*)'PARTICLES',ivariant,tnvariantBea(ivariant,n)
                write(*,*)'SIs',ivariant,tsivariant(ivariant,n)
                write(*,*)'SIs-BEACH',ivariant,tsivariantBea(ivariant,n)
                write(*,*)'SIs-BOT',ivariant,tsivariantBot(ivariant,n)
!                write(*,*)'DAYS',ivariant,countd(ivariant,n)
            enddo
        enddo
    endif
    return
end subroutine totfish

    




subroutine init_lagrSI(xilonSI,yilatSI,xxsi, yysi,korigin)
!! Initialize lagrangian Super Individuals ??
    use ibm_common_subroutines
    include 'fishIBM_Ori.fcm'
    include 'grid.h'
    include 'lagr_Ori.h'
    real :: xi,yi !position in cartesian coordinates (m)
    real :: xn,yn,zn
    real ::        pi,                g
    parameter ( pi = 3.1415926536, g = 9.81 )
    integer ::    korigin
    real ::       fact

!---Proceed with Initialization - Get Geographic coordinates
!            and Set Cartesian and Grid coordinates

!---Set CARTESIAN coordinates (meters)
    call Geo2Cart(xi, yi, alon(1,1)-(stepx/2.), &
        alat(1,1)-(stepy/2.), xilonSI,yilatSI, pi, dg)
!---position of each particle
50 continue
    r1 = rand(0)
    r2 = rand(0)
    fact=1.
    if(korigin > 8000)fact=5.  !larger spread around cities for beach macro input
    xn = xi + r1 * rin*fact * cos(2. * pi * r2)
    yn = yi + r1 * rin*fact * sin(2. * pi * r2)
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







subroutine init_lagr(xilon,yilat,nareas)
!! Initialize lagrangian particles ??
    use ibm_common_subroutines
    include 'fishIBM_Ori.fcm'
    include 'grid.h'
    include 'lagr_Ori.h'
    real*4 :: ffsm
    COMMON/FISHMASK/ffsm(im,jm)
    real :: xi(nareas),yi(nareas) !position in cartesian coordinates (m)
    real :: xcg(nareas),ycg(nareas),vcg(nareas) !centre of gravity
!    real xn(nmax),yn(nmax),zn(nmax),rbt(nmax)
    real :: xn(nmax),yn(nmax),zn(nmax)
    integer :: iwres,n1,n2,mb
    real ::        pi,                g
    parameter ( pi = 3.1415926536, g = 9.81 )
!---read FISH MASK
!    open(40,file='FMaskIBMadria10.bin',form='unformatted')
!    read(40)ffsm
!    close(40)
    do j=1,jm
        do i=1,im
            ffsm(i,j)=0.
            if(h(i,j) <= 200. .AND. h(i,j) > 1.)ffsm(i,j)=1.
        enddo
    enddo
    do k=1,nsi
        ref(k)=-9
    end do
    do ms=1,nareas

!---Proceed with Initialization - Get Geographic coordinates
!            and Set Cartesian and Grid coordinates

!---xilon(ms),yilat(ms) specified in ibm.f90
!    print *, 'Source=',ms
!    print *, 'Initial Geographic coordinates=', xilon(ms),yilat(ms)

!---Set GRID coordinates (original i, j): Only to see the depth
        ior = 0
        jor = 0
        call Geo2Grid(ior, jor, alon(1,1)-(stepx/2.), &
        alat(1,1)-(stepy/2.),stepx,stepy,xilon(ms),yilat(ms))
!        print *, 'Max depth of Source grid pos=', h(ior,jor)

!---Set CARTESIAN coordinates (meters)
        call Geo2Cart(xi(ms), yi(ms), alon(1,1)-(stepx/2.), &
        alat(1,1)-(stepy/2.), xilon(ms),yilat(ms), pi, dg)
    enddo

!---Proceed with intializations
!---before other initializations find different bc on land boxes
    call land_bc(lbc, h, im, jm, 1.)
!---assign retention time for coastal areas
    do j = 1, jm
        do i = 1, im
            rbc(i, j) = 0.
            if(h(i, j) <= 1.) rbc(i, j) = rtime(1,1)
        end do
    end do
    write(*,*)'OK'
!---position of each particle
    nn=0
    n1=1
    igrid=1
    do nsp=1,nspecies
        do ms=1,nareas
            write(*,*)'AREA',ms
            n1=n1+nn
            nn=1
            n2=n1+nn-1
    !        write(*,*)'IBM from',n1,n2,nn,weiarea(ms)
            do k=n1,n2
                if(variant(k) == 0)goto 122
                iarea(k,1)=ms
50 continue
                r1 = rand(0)
                r2 = rand(0)
                xn(k) = xi(ms) + r1 * rin * cos(2. * pi * r2)
                yn(k) = yi(ms) + r1 * rin * sin(2. * pi * r2)
            !    zn(k) = 10.
                zn = 0.
                xo(k) = xn(k)
                yo(k) = yn(k)
                zo(k) = zn(k)
                call FCoord(io, jo, alon(1,1)-(stepx/2.), &
                alat(1,1)-(stepy/2.), stepx, stepy, &
                xo(k), yo(k), pi, dg)
                in = io
                jn = jo
                if(h(io, jo) <= 1.) goto 50
                if(h(io, jo) > 1.) then
                    ref(k) = 0
                    rbt(k) = 0.
                else
                    call beaching(rbt(k), ref(k), in, jn, &
                    rbc, lbc, im, jm)
                end if
            !---initialize ibm (i,j) and position
                call Cart2Geo(xsi(k), ysi(k), alon(1,1)-(stepx/2.), &
                alat(1,1)-(stepy/2.), xn(k), yn(k), pi, dg)
            !---Initialization of the gravity centers
                xcg(ms)=0.
                ycg(ms)=0.
                vcg(ms)=0.
122 continue
            enddo                 !k=n1,n2
        enddo                  !ms=1,nareas / Position of each particle
    enddo

    do k=1,nsi
        call Geo2Cart(xo(k), yo(k), alon(1,1)-(stepx/2.), &
        alat(1,1)-(stepy/2.), xsi(k),ysi(k), pi, dg)
        write(*,*)'IBM RES',species(k),xsi(k),ysi(k)
        zo(k)=fdep(k)
    enddo
    return
123 continue
!    write(*,*)'INITIALIZE IBM from RESTART'
    do k=1,nsi
        call Geo2Cart(xo(k), yo(k), alon(1,1)-(stepx/2.), &
        alat(1,1)-(stepy/2.), xsi(k),ysi(k), pi, dg)
!        write(*,*)'IBM RES',xsi(k),ysi(k)
        zo(k)=fdep(k)
    enddo
    return
end subroutine init_lagr


