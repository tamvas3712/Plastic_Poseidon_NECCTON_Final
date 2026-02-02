program read_and_export
    !! ===================================================================
    !! READ IBM PLASTIC SIMULATION DATA WITH FRAGMENTATION AND CALCULATE DAILY TOTALS
    !! ===================================================================
    !! This program:
    !! 1. Reads daily IBM plastic simulation output files with fragmentation dynamics
    !! 2. Processes particle data for each variant and species including size evolution
    !! 3. Calculates daily totals for various compartments (sea, beach, bottom)
    !! 4. Tracks fragmentation metrics (size changes, fragmentation mass, fragmentation index)
    !! 5. Outputs DAILY TOTALS to file (one line per day)
    !! 
    !! Output variables (DAILY TOTALS):
    !! - tnvariant100: Daily particles in surface layer (0-10m) per variant
    !! - tnvariantBea: Daily particles on beaches per variant  
    !! - tbvariant: Daily biomass in water column per variant
    !! - tbvariant100: Daily biomass in surface layer (0-10m) per variant
    !! - tbvariantBea: Daily biomass on beaches per variant (including burial)
    !! - tbvariantBot: Daily biomass on seafloor per variant
    !! - fdepvariant: Daily mean depth of particles per variant
    !! - fdepvariantBot: Daily mean depth of particles on seafloor per variant
    !! - sizvariant: Daily mean size of particles per variant
    !! - fragvariant: Daily mean fragmentation mass per variant
    !! - frigvariant: Daily mean fragmentation index per variant
    ! ===================================================================
    include 'ibmallFrag.fcm'
!       include 'grid.h'
    parameter (im=431,jm=156,kb=25)
    parameter (nobsmicro=873,nobsmacro=430,nobsmicroSize=39)
    parameter (nobsmacroBea=1755)
    parameter (xleft=-7,ybot=30.25,xs=0.1,ys=0.1) !model grid

    include 'fsm3d.h'
    include 'lagr.h'
    parameter (im2=im,jm2=jm)                            !downscaled grid for better resolution
    parameter (unitArea10=9.6450272E+01)                   !km2
    parameter (unitArea20=unitArea10/4.)
    parameter (unitArea240=unitArea10/576.)
    common/coast/totarea,totcoast  !Frag diff Kostas
    
    parameter (unitArea=unitArea10)
    integer :: isiind(nmax)
    integer :: ivariant2, ii2, jj2, kk2
    integer :: nsi_id,species_id,xfi_id,nfi_id,variant_id,xsi_id,ysi_id, &
    iflagVariant_id,weirate_id,rbufcum_id, &
    conxfi_id,ref_id,iarea_id,indsi_id,rbt_id,fou_id,nschoo_id, &
    icountEgg_id,keepeggs_id,adday_coho_id,fdep_id,icountdays_id

!--fish SI read-----------------------------------------------------

    integer :: ch

    real :: h(im,jm),alon(im,jm),alat(im,jm),dx(im,jm),dy(im,jm), &
    z(kb),zz(kb),dz(kb),dzz(kb)
!-------------------------------------------------------------------

!--2-D distributions
    real :: concbiom(im,jm,nvariantsmax,nspecies),    & !  biomass gr/Km2
    conc(im,jm,nvariantsmax,nspecies),        & !  particles/Km2
    conc1(im,jm,nvariantsmax,nspecies),        & !  particles/Km2
    conc2(im,jm,nvariantsmax,nspecies),       &  !  particles/Km2
    concbeach(im,jm,nvariantsmax,nspecies),       &  !  particles/Km2
    concbottom(im,jm,nvariantsmax,nspecies),       &  !  particles/Km2
    sidep(im,jm,nvariantsmax,nspecies),concbt(im,jm), &
    countsi1(im,jm,nvariantsmax,nspecies), &
    countsi2(im,jm,nvariantsmax,nspecies), &
    countsi3(im,jm,nvariantsmax,nspecies)

    real :: concCont(im,jm,100),concCont2(im,jm,100) !ContSize only


    real :: sink2d(im,jm,nvariantsmax,nspecies), &
    density(im,jm,nvariantsmax,nspecies),fou2d(im,jm,nvariantsmax,nspecies), &
    countsink(im,jm,nvariantsmax,nspecies), &
    sidays(im,jm,nvariantsmax,nspecies),sifou(im,jm,nvariantsmax,nspecies), &
    sidist(im,jm,nvariantsmax,nspecies), &
    sifrag(im,jm,nvariantsmax,nspecies),sisiz(im,jm,nvariantsmax,nspecies),sifrig(im,jm,nvariantsmax,nspecies)
 
    real :: conc3dav(37,nvariantsmax),conc3d(im,jm,37,nvariantsmax)
    real :: conc3d_sum(im,jm,37)
    character directory*140,fname1*26,fname*160,fname2*170,chara*1
    character fishname*80

    real :: coast(im,jm),fsm(im,jm)

    real :: fdepav1(365),fdepav2(365),wbav1(365),wbav2(365), &
    hfouav1(365),hfouav2(365),denav1(365),denav2(365), &
    count1(365),count2(365)

    real :: concmean(nvariantsmax,nspecies),concmeanBea(nvariantsmax,nspecies)
    real :: totbiom(nspecies),totbiom100(nspecies),totbiomBea(nspecies), &
    totbiomBot(nspecies)

!--model values at data points (for validation)
    real :: conc_model_macro(100),conc_model_micro(100)
    real :: xlon,xlat,val
    integer :: iseas,iiyear,iimo,iiday,icountval


    OPEN(50,FILE='../data/INITnew.DAT',FORM='UNFORMATTED')
    READ(50) Z,ZZ,DZ,DZZ,ALON,ALAT,DX,DY,H
    CLOSE(50)

!---Initialize totarea before use (even though it's in common block)
    totarea=0.

    do j=1,jm
        do i=1,im
            fsm(i,j)=1.
            if(h(i,j) <= 1.)fsm(i,j)=0.
            if(fsm(i,j) == 1.)totarea=totarea+dx(i,j)*dy(i,j)*1.e-6
        enddo
    enddo

          
!--find coast
    totcoast=0.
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
                    totcoast=totcoast+10000.
                endif
            endif
        enddo
    enddo

    write(*,*)totcoast
!      stop

    write(*,*)'ZZ',zz(kb-1)
    directory='../data/HindPlastic31/FISHOUT/'

    icount=0

!------------------open-------------
    open(133,file='MacroValida_2010_2012med10_modFortran_Tamvas.dat')
    open(144,file='MicroValida_2010_2012med10_modFortran_Tamvas.dat')
    open(155,file='MicroValidaSize_2010_2012med10_modFortran_Tamvas.dat')
    open(166,file='MicroValidaBea_2010_2012med10_modFortran_Tamvas.dat')

    open(123,file='ibm2010_2012med10_modFortran_Tamvas.dat')
!      open(144,file='popdepav_microSize.dat')

    open(12,file='popAll2010_2012dailyWaterColumn_modFortran_Tamvas.bin',form='unformatted')
    open(11,file='popAll2010_2012dailyDep1_modFortran_Tamvas.bin',form='unformatted')
    open(21,file='popAll2010_2012dailyWaterColumn3DTotal_modFortran_Tamvas.bin',form='unformatted')
    !open(13,file='popmicrosize2010_2012annDep10med10FreeCont5.bin',form='unformatted') !ContSize

!       open(13,file='depAll2010seas.bin',form='unformatted')
!       open(15,file='popAll2010seasBot.bin',form='unformatted')
!      open(20,file='popAll2010seasDep10biom.bin'form='unformatted')
!      open(19,file='daysAll2010seasDep10.bin',form='unformatted')
!      open(22,file='distAll2010seasDep10.bin',
!     &form='unformatted')
!       open(14,file='popAll2010_2012monBea.bin',
!     &form='unformatted')
!       open(21,file='pop3dAll2010_2012mon.bin',
!     &form='unformatted')
!       open(16,file='denAll2010seasDep10.bin'
!     &form='unformatted')
!       open(17,file='sinAll2010seasDep10.bin'
!     &form='unformatted')
!       open(18,file='fouAll2010seasDep10.bin',
!     &form='unformatted')
!    open(14,file='popAll2010_2012annBeaContFrag_modFortran_Tamvas.bin',form='unformatted')  ! Opened but not written to (write commented out at line 781)
!    open(21,file='pop3dAll2010_2012mon.bin',form='unformatted')  ! Written to but not opened (write at line 826)
!    open(16,file='fragmAll2010seasDep10FreeContFrag_modFortran_Tamvas.bin',form='unformatted')  ! Opened but not written to (write commented out at line 785)
!    open(17,file='fragindAll2010seasDep10FreeContFrag_modFortran_Tamvas.bin',form='unformatted')  ! Opened but not written to (write commented out at line 786)



    unit1=1.E-6

    ldf=0
    do ii=1,120
        chara=directory(ii:ii)
        if(chara /= ' ')then
            ldf=ldf+1
        endif
    enddo

    fname=directory(1:ldf)//'listdays'
    ldf1=ldf+13
    write(*,*)fname(1:ldf1)

    open(33,file=fname(1:ldf1),status='old')
!    do iday=1,730
!       read(33,'(a26)',end=3000)fname1
!    enddo

    ndays=4018!1492!1492!1826!2191!4018   !tamvas changed here
!    ndays=151
    nsum=1        ! Daily output (1 day per write)
!    nsum=151
    !! Main processing loop: Read and process daily simulation data
    do 20 iday=1,ndays
        !! Read daily file name from list
        read(33,'(a26)',end=3000)fname1
        write(*,*)'Processing file:',fname1
        !! Construct full file path
        fname2=directory(1:ldf)//fname1
        ldf2=ldf+20
        write(*,*)'Full path:',fname2(1:ldf2)
         
        iwrite=1  ! Write data every day

        goto 789
        status = NF_OPEN(fname2(1:ldf2),0, ncid)
        write(*,*)'OK',filename,ncid
    ! get variables
        status=nf_inq_varid(ncid,'species',species_id)
        status=nf_inq_varid(ncid,'nfi',nfi_id)
        status=nf_inq_varid(ncid,'variant',variant_id)
        status=nf_inq_varid(ncid,'xsi',xsi_id)
        status=nf_inq_varid(ncid,'ysi',ysi_id)
        status=nf_inq_varid(ncid,'ref',ref_id)
        status=nf_inq_varid(ncid,'iarea',iarea_id)
        status=nf_inq_varid(ncid,'fdep',fdep_id)
        status=nf_inq_varid(ncid,'rbt',rbt_id)
        status=nf_inq_varid(ncid,'fou',fou_id)
    !      status=nf_inq_varid(ncid,'icountdays',icountdays_id)

        status=nf_get_var_int(ncid,species_id,species)
        status=nf_get_var_int(ncid,variant_id,variant)
        status=nf_get_var_int(ncid,iarea_id,iarea)
        status=nf_get_var_int(ncid,ref_id,ref)
    !      status=nf_get_var_int(ncid,icountdays_id,icountdays)

        status=nf_get_var_real(ncid,nfi_id,nfi)
        status=nf_get_var_real(ncid,xsi_id,xsi)
        status=nf_get_var_real(ncid,ysi_id,ysi)
        status=nf_get_var_real(ncid,rbt_id,rbt)
        status=nf_get_var_real(ncid,fou_id,fou)
        status=nf_get_var_real(ncid,fdep_id,fdep)

        status = NF_CLOSE (NCID)
789 continue

        write(*,*)'Initial NSI count:',nsi

        nsi=nmax

        open(99,file=fname2(1:ldf2),form='unformatted',status='old')
        do nn=1,nmax
            read(99,end=1500)n
            read(99)species(n),xfi(n),nfi(n),variant(n),xsi(n),ysi(n),ref(n),fdep(n), &
            icountdays(n),fou(n),dista(n),siz(n),fragmt(n),fragind(n)
   !         887 format(I2,1X,2(e12.5,1X),I2,1X,4(e12.5,1X),I4,1X,4(e12.5,1X))
          enddo
        close(99)

1500 continue


        nsi=nmax
        write(*,*)'Final NSI count (max particles):',nsi

        do k=1,nsi
            if(species(k) == 1. .AND. variant(k) > 4.)then
                fdep(k)=0.
            endif
        enddo


        icount=icount+1
         
        concbeach3=0.
        icountbotbea=0
    !      nsum=nsum+1

        ic=0

        !! Process each particle (SI) for the current day
        do 30 ch=1,nsi
            factor=1.
                  
        !    if(iarea(ch).eq.1.)then
        !       if(species(ch).eq.2.and.variant(ch).eq.2)factor=0.25
        !       if(species(ch).eq.2.and.variant(ch).eq.1)factor=1.25
        !    endif
            rx= rand(0)
            rr=(2. * rx - 1.)
            ii=nint((xsi(ch)-xleft)/xs)+1
            jj=nint((ysi(ch)-ybot)/ys)+1

            if(variant(ch) == .0 .OR. species(ch) == 0)goto 123

            if(variant(ch).gt.10)then
                write(*,*)'ERROR: Invalid variant number',ch,nsp,variant(ch),nfi(ch),'- setting to 0'
                variant(ch)=0
            endif

            ic=ic+1
!            isiind(ic)=ch   !why??
            nsp=species(ch)
            ivariant=variant(ch)
            iref=ref(ch)
               
            if(ii > im .OR. ii < 1 .OR. jj > jm .OR. jj < 1)goto 123

            !! Dynamic size-based variant assignment for microplastics (fragmentation feature)
            !! Map to production (oldFortran) binning: reported Micropl1-5 correspond to imported variants 3-7.
            !! Use diam1/diam2 thresholds from plasticparams to assign into variants consistent with old codebase.
            if(nsp.eq.1)then
                ! If the imported variant indicates an already-aged particle (>2), remap by size thresholds
                if(ivariant.gt.2)then
                    if    (siz(ch).ge.diam1(1,1).and.siz(ch).lt.diam2(1,1))then
                        variant(ch)=3
                    elseif(siz(ch).ge.diam1(2,1).and.siz(ch).lt.diam2(2,1))then
                        variant(ch)=4
                    elseif(siz(ch).ge.diam1(3,1).and.siz(ch).lt.diam2(3,1))then
                        variant(ch)=5
                    elseif(siz(ch).ge.diam1(4,1).and.siz(ch).lt.diam2(4,1))then
                        variant(ch)=6
                    elseif(siz(ch).ge.diam1(5,1).and.siz(ch).lt.diam2(5,1))then
                        variant(ch)=7
                    elseif(siz(ch).lt.diam1(1,1))then
                        variant(ch)=2
                    endif
                else
                    ! For imported variants 1-2 keep as-is (these are the <0.3mm bins that production excludes)
                    variant(ch)=ivariant
                endif
            endif
        
            ivariant=variant(ch)

!            if(iday.eq.1.and.mod(ivariant,1000).eq.1)write(*,*)'TEST',nsp,ivariant,nfi(ch),siz(ch)

!            if(iday.eq.27.and.mod(ivariant,1000).eq.1)write(*,*)'OK2',ch,ivariant,nsp,ii,jj


        !! Biomass per type (tn/Km2) - uses initial particle weight
            concbiom(ii,jj,ivariant,nsp)=concbiom(ii,jj,ivariant,nsp)+ &
            factor*nfi(ch)*xfiInit(ivariant,nsp)*1.e-6/unitArea/float(nsum)

        !--total biomass
            if(fdep(ch) > -11. .AND. iref == 0)then
                concbt(ii,jj)=concbt(ii,jj)+ &
                factor*nfi(ch)/unitArea/float(nsum)*xfiInit(ivariant,nsp)
            endif

!           if(iday.eq.27)write(*,*)'OK2',ch,ivariant,nsp
                  
        ! concentration (#/Km2)
            if(fdep(ch) > -11. .AND. iref == 0)then
                conc(ii,jj,ivariant,nsp)=conc(ii,jj,ivariant,nsp)+ &
                factor*nfi(ch)/unitArea/float(nsum)
            endif

            if(fdep(ch) < -600. .AND. iref == 0)then
                conc2(ii,jj,ivariant,nsp)=conc2(ii,jj,ivariant,nsp)+ &
                factor*nfi(ch)/unitArea/float(nsum)
            endif

            if(fdep(ch) > -0.3 .AND. iref == 0)then
                conc1(ii,jj,ivariant,nsp)=conc1(ii,jj,ivariant,nsp)+ &
                factor*nfi(ch)/unitArea/float(nsum)

                if(nsp == 1 .AND. ivariant > 1)then !ContSizeFrag
                    isize=nint(siz(ch)/0.0001) !also
                !       write(*,*)'SIZE',ivariant,isize,xfi(ch) !also
                    if(isize.le.100)then
                        concCont(ii,jj,isize)=concCont(ii,jj,isize)+ & !also
                        factor*nfi(ch)/unitArea/float(nsum) !also
                    endif !also
                endif
                if(nsp.eq.2)then
                    isize=nint(siz(ch)/0.002)
!                    write(*,*)'SIZE',ivariant,isize,xfi(ch)
                    if(isize.le.100)then
                        concCont2(ii,jj,isize)=concCont2(ii,jj,isize)+factor*nfi(ch)/unitArea/float(nsum)
                    endif
                endif
            endif

!            if(iday.eq.27)write(*,*)'OK3',ch,ivariant,nsp

        !! Track fragmentation metrics for particles in water column
            if(iref.eq.0)then
                sisiz(ii,jj,ivariant,nsp)=sisiz(ii,jj,ivariant,nsp)+siz(ch)*nfi(ch)      !! Mean size
                countsi3(ii,jj,ivariant,nsp)=countsi3(ii,jj,ivariant,nsp)+nfi(ch)       !! Count for averaging
                sifrag(ii,jj,ivariant,nsp)=sifrag(ii,jj,ivariant,nsp)+fragmt(ch)*nfi(ch) !! Fragmentation mass
                sifrig(ii,jj,ivariant,nsp)=sifrig(ii,jj,ivariant,nsp)+fragind(ch)*nfi(ch) !! Fragmentation index
            endif

            if(nsp == 1 .OR. (nsp == 2 .AND. ivariant == 4))then  !why?? 

            !--3d conc
                if(nsp == 1 .AND. iref == 0)then
                    do k=2,klev
                        ddpt=dpt(k)-dpt(k-1)
                        if(-fdep(ch) >= dpt(k-1) .AND. -fdep(ch) <= dpt(k)) then
                        !--convert to #/m3
                            conc3d(ii,jj,k-1,ivariant)=conc3d(ii,jj,k-1,ivariant)+ &
                            factor*nfi(ch)/unitArea/float(nsum)/ddpt*1.e-6
                        endif
                    enddo
                endif
            !--calculate sinking velocity and density
                rhom = 1025.
                den = dens(ivariant,nsp) !particle density
                denf=1500.
                dia0 = diam(ivariant,nsp) !particle diameter
                dia02= 0.5*dia0       !particle radius
                den0 = dens(ivariant,nsp) !particle density
                            
                hfou=fou(ch)

                dia2 = dia02+hfou
                dia  = 2.*dia2

                if(nsp == 1)then
                    hth=dia02*(((denf-den0)/(denf-rhom))**0.333-1)
                else
                    hth=thic*(rhom-den0)/(denf-rhom)*0.5
                endif

                if(nsp == 2 .AND. ivariant == 4)then
                    den =den0*thic/(thic+2*hfou)+ &
                    denf*2*hfou/(thic+2*hfou)
                    cd=0.3
                else
                    den=(den0*dia02**3.+denf*(dia2**3.-dia02**3.))/(dia2**3.)
                    cd=1.
                endif

                densa(ch)=den

            !--buoyancy-------------------------------------------------------------
                grav=9.806e0
                dc = 9.52 * vk ** (2. / 3.) / &
                (grav** (1. /3.) * (1. - den /rhom) ** (1. / 3.))
                if(dia <= dc) then
                    wb = cd*grav * dia ** 2 * (1. - den / rhom) / (18. * vk)
                else
                    wb = cd*8. / 3. * grav * dia * sign(1., 1. - den / rhom) &
                    * sqrt(abs(1. - den / rhom))
                end if

                if(nsp == 1 .AND. ivariant == 1 .AND. ref(ch) == 0)then
                    id=icountdays(ch)
                    fdepav1(id)=fdepav1(id)+fdep(ch)*nfi(ch)
                    wbav1(id)=wbav1(id)+wb*nfi(ch)
                    hfouav1(id)=hfouav1(id)+fou(ch)*nfi(ch)
                    denav1(id)=denav1(id)+den*nfi(ch)
                    count1(id)=count1(id)+nfi(ch)
                endif
                if(nsp == 1 .AND. ivariant == 2 .AND. ref(ch) == 0)then
                    id=icountdays(ch)
                    fdepav2(id)=fdepav2(id)+fdep(ch)*nfi(ch)
                    wbav2(id)=wbav2(id)+wb*nfi(ch)
                    hfouav2(id)=hfouav2(id)+fou(ch)*nfi(ch)
                    denav2(id)=denav2(id)+den*nfi(ch)
                    count2(id)=count2(id)+nfi(ch)
                endif
                if(fdep(ch) > -500.)then
                    sink2d(ii,jj,ivariant,nsp)=sink2d(ii,jj,ivariant,nsp)+wb
                    density(ii,jj,ivariant,nsp)=density(ii,jj,ivariant,nsp)+den
                    countSink(ii,jj,ivariant,nsp)=countSink(ii,jj,ivariant,nsp)+1
                endif

            endif
        !--end sinking
                   
        !--mean depth
            sidep(ii,jj,ivariant,nsp)=sidep(ii,jj,ivariant,nsp)+fdep(ch)*nfi(ch)
            countsi1(ii,jj,ivariant,nsp)=countsi1(ii,jj,ivariant,nsp)+nfi(ch)
            if(fdep(ch) > -10.)then
            !--mean days at sea
                sidays(ii,jj,ivariant,nsp)=sidays(ii,jj,ivariant,nsp)+ &
                icountdays(ch)*nfi(ch)
                if(dista(ch) < 1.e+6)then
                    sidist(ii,jj,ivariant,nsp)=sidist(ii,jj,ivariant,nsp)+ &
                    dista(ch)*nfi(ch)
                endif

                countsi2(ii,jj,ivariant,nsp)=countsi2(ii,jj,ivariant,nsp)+nfi(ch)
            !--mean biofilm
                sifou(ii,jj,ivariant,nsp)=sifou(ii,jj,ivariant,nsp)+fou(ch)/hth*nfi(ch)
            endif

        !--beach conc.
            !if(ref(ch) == 77 .AND. coast(ii,jj) == 1)then
            if(ref(ch) == 77 .AND. coast(ii,jj) == 1)then
                concbeach(ii,jj,ivariant,nsp)=concbeach(ii,jj,ivariant,nsp)+ &
                factor*nfi(ch)/unitArea/float(nsum)

                if(ivariant == 3 .AND. nsp == 2)then
                              
                    concbeach3=concbeach3+nfi(ch)/5000.
                    ! icountbotbea=icountbotbea+1  ! Moved to monthly summary section
                endif

            endif

        !--bottom conc.
            if(ref(ch) == -1 .OR. (ref(ch) == 0 .AND. &
            fdep(ch) < -0.9*h(ii,jj)))then
                concbottom(ii,jj,ivariant,nsp)=concbottom(ii,jj,ivariant,nsp)+ &
                factor*nfi(ch)/unitArea/float(nsum)
            endif

        123 continue   !in ContSize it is commented out
        30 enddo 

        do kk2=1,klev-1
            do jj2=1,jm
                do ii2=1,im
                    conc3d_sum(ii2,jj2,kk2)=0.
                enddo
            enddo
        enddo
        do ivariant2=3,nvariants(1)
            do kk2=1,klev-1
                do jj2=1,jm
                    do ii2=1,im
                        conc3d_sum(ii2,jj2,kk2)=conc3d_sum(ii2,jj2,kk2)+conc3d(ii2,jj2,kk2,ivariant2)
                    enddo
                enddo
            enddo
        enddo
        do ivariant=3,nvariants(1)
            do k=2,klev2
                icount=0
                do i=1,im
                    do j=1,jm
                        if(conc3d(i,j,k-1,ivariant) > 0.) then
                            conc3dav(k-1,ivariant)=conc3dav(k-1,ivariant)+conc3d(i,j,k-1,ivariant)
                            icount=icount+1
                        endif
                    enddo
                enddo
                if(icount > 0)then
                    conc3dav(k-1,ivariant)=conc3dav(k-1,ivariant)/float(icount)
                endif
            enddo
        enddo

        reftot=0
        beach=0
        beach2=0
        siback=0
        sisource=0
        sibottom=0
        empty=0
        do ch=1,nsi
            ii=nint((xsi(ch)-xleft)/xs)+1
            jj=nint((ysi(ch)-ybot)/ys)+1
             
        !--calculate total gone out of model area
            if(variant(ch) == 0)empty=empty+1
            if(variant(ch) > 0 .AND. species(ch) > 0)then
                if(ref(ch) == -2)then
                    reftot=reftot+1
                endif
                if(ref(ch) == 77)then
                    beach=beach+1
                endif
                if(ref(ch) == 99)then
                    beach2=beach2+1
                endif
                if(iarea(ch))then
                    siback=siback+1
                endif
                if(iarea(ch) > 1)then
                    sisource=sisource+1
                endif
                if(ref(ch) == -1)then
                    sibottom=sibottom+1
                endif
            endif
        !---------------------------------------------------------------
        enddo ! end of Sis

        write(*,*)'=== PARTICLE FATE SUMMARY ==='
        write(*,*)'Particles out-of-domain:',reftot
        write(*,*)'Particles from background sources:',siback
        write(*,*)'Particles from active sources:',sisource
        write(*,*)'Particles on beaches:',beach
        write(*,*)'Particles on beaches (secondary):',beach2
        write(*,*)'Empty particle slots:',empty
        write(*,*)'Particles on seafloor:',sibottom
        call totSI(1,totarea,totcoast)

        do nsp=1,nspecies
            totbiom(nsp)=0.
            totbiomBea(nsp)=0.
            totbiom100(nsp)=0.
            totbiomBot(nsp)=0.
            do ivariant=1,nvariantsmax
                totbiom100(nsp)=totbiom100(nsp)+tbvariant100(ivariant,nsp)*1.e-6
                totbiom(nsp)=totbiom(nsp)+tbvariant(ivariant,nsp)*1.e-6
                totbiomBea(nsp)=totbiomBea(nsp)+ &
                (tbvariantBea(ivariant,nsp)+tbvariantBur(ivariant,nsp))*1.e-6
                !tbvariantBea(ivariant,nsp)*1.e-6
                totbiomBot(nsp)=totbiomBot(nsp)+ &
                tbvariantBot(ivariant,nsp)*1.e-6
                concmean(ivariant,nsp)=concmean(ivariant,nsp)+ &
                tnvariant100(ivariant,nsp)*totarea
                concmeanBea(ivariant,nsp)=concmeanBea(ivariant,nsp)+ &
                tnvariantBea(ivariant,nsp)*totcoast
            enddo
        enddo


        !! Write daily data to output file with fragmentation metrics (every day)
        if(iwrite == 1)then
            write(123,7777) &
        (tnvariant100(ivariant,1),ivariant=1,nvariants(1)), &           !! Surface layer particles (micro)
        (tnvariant100(ivariant,2),ivariant=1,nvariants(2)), &           !! Surface layer particles (macro)
        (tnvariantBea(ivariant,2),ivariant=1,nvariants(2)), &           !! Beach particles (macro)
        (tbvariant(ivariant,1)*1.e-6,ivariant=1,nvariants(1)), &        !! Water column biomass (micro)
        (tbvariant(ivariant,2)*1.e-6,ivariant=1,nvariants(2)), &        !! Water column biomass (macro)
        (tbvariant100(ivariant,1)*1.e-6,ivariant=1,nvariants(1)), &     !! Surface layer biomass (micro)
        (tbvariant100(ivariant,2)*1.e-6,ivariant=1,nvariants(2)), &     !! Surface layer biomass (macro)
        ((tbvariantBea(ivariant,1)+tbvariantBur(ivariant,1))*1.e-6,ivariant=1,nvariants(1)), & !! Beach biomass (micro)
        ((tbvariantBea(ivariant,2)+tbvariantBur(ivariant,2))*1.e-6,ivariant=1,nvariants(2)), & !! Beach biomass (macro)
        (tbvariantBot(ivariant,1)*1.e-6,ivariant=1,nvariants(1)), &     !! Seafloor biomass (micro)
        (tbvariantBot(ivariant,2)*1.e-6,ivariant=1,nvariants(2)), &     !! Seafloor biomass (macro)
        (fdepvariant(ivariant,1),ivariant=1,nvariants(1)), &            !! Mean depth (micro)
        fdepvariant(4,2),fdepvariant(3,2), &                            !! Mean depth (macro variants 3,4)
        (fdepvariantBot(ivariant,1),ivariant=1,nvariants(1)), &         !! Mean seafloor depth (micro)
        fdepvariantBot(4,2), fdepvariantBot(3,2), &                     !! Mean seafloor depth (macro variants 3,4)
        (sizvariant(ivariant,1),ivariant=1,nvariants1), &               !! Mean size (micro)
        (sizvariant(ivariant,2),ivariant=1,nvariants2), &               !! Mean size (macro)
        (fragvariant(ivariant,1),ivariant=1,nvariants1), &              !! Mean fragmentation mass (micro)
        (fragvariant(ivariant,2),ivariant=1,nvariants2), &              !! Mean fragmentation mass (macro)
        (frigvariant(ivariant,1),ivariant=1,nvariants1), &              !! Mean fragmentation index (micro)
        (frigvariant(ivariant,2),ivariant=1,nvariants2)                 !! Mean fragmentation index (macro)

        7777 format(*(e12.5,2X))
        endif  ! End of monthly write condition

       bagbea=bagbea+tnvariantBea(4,2)/float(nsum)


      !          (denvariant(ivariant,1),ivariant=1,nvariants(1)), &
      !          denvariant(4,2),denvariant(3,2)


        write(*,*)'=== DAILY BIOMASS TOTALS (tons) ==='
        write(*,*)'MICROPLASTICS: Water=',totbiom(1),' Surface=',totbiom100(1),' Beach=',totbiomBea(1),' Seafloor=',totbiomBot(1)
        write(*,*)'MACROPLASTICS: Water=',totbiom(2),' Surface=',totbiom100(2),' Beach=',totbiomBea(2),' Seafloor=',totbiomBot(2)

        write(*,*)'=== FRAGMENTATION METRICS ==='
        write(*,*)'MEAN SIZE (m):',(sizvariant(ivariant,1),ivariant=1,nvariants1)
        write(*,*)'MEAN DEPTH (m):',(fdepvariant(ivariant,1),ivariant=1,4)


    !       write(123,7777)(tbvariant100(2,1)+tbvariant100(1,1))*1.e-6,
    !     & (tbvariant100(1,2)+tbvariant100(2,2)+tbvariant100(3,2)+
    !     &  tbvariant100(4,2)+tbvariant100(5,2))*1.e-6,
    !     &      tnvariant100(1,1),tnvariant100(2,1),tnvariant100(1,2),
    !     &      tnvariant100(2,2),tnvariant100(3,2),tnvariant100(4,2),
    !     &      tnvariant100(5,2),
    !     &      1.e-6*tbvariant100(1,1),1.e-6*tbvariant100(2,1),
    !     &      1.e-6*tbvariant100(1,2),1.e-6*tbvariant100(2,2),
    !     &  1.e-6*tbvariant100(3,2),1.e-6*tbvariant100(4,2),1.e-6*tbvariant100(5,2),
    !     &  1.e-6*tbvariantBea(1,1),1.e-6*tbvariantBea(2,1),
    !     &      1.e-6*tbvariantBea(1,2),1.e-6*tbvariantBea(2,2),
    !     &  1.e-6*tbvariantBea(3,2),1.e-6*tbvariantBea(4,2),1.e-6*tbvariantBea(5,2),
    !     &  1.e-6*tbvariantBot(1,1),1.e-6*tbvariantBot(2,1),1.e-6*tbvariantBot(4,2),


        if(iwrite == 1)then
            write(*,*)'iwrite'
            call totSI(1,totarea,totcoast)
              
            write(*,*)'totSI'

            do nsp=1,nspecies
                do ivariant=1,nvariantsmax
                    do i=1,im2
                        do j=1,jm2
!---Prevent division by zero
                            if(countsi1(i,j,ivariant,nsp) > 0.)then
                                sidep(i,j,ivariant,nsp)=sidep(i,j,ivariant,nsp)/countsi1(i,j,ivariant,nsp)
                            else
                                sidep(i,j,ivariant,nsp)=0.
                            endif
                            if(countsi2(i,j,ivariant,nsp) > 0.)then
                                sidays(i,j,ivariant,nsp)=sidays(i,j,ivariant,nsp)/countsi2(i,j,ivariant,nsp)
                                sifou(i,j,ivariant,nsp)=sifou(i,j,ivariant,nsp)/countsi2(i,j,ivariant,nsp)
                                sidist(i,j,ivariant,nsp)=sidist(i,j,ivariant,nsp)/countsi2(i,j,ivariant,nsp)
                            else
                                sidays(i,j,ivariant,nsp)=0.
                                sifou(i,j,ivariant,nsp)=0.
                                sidist(i,j,ivariant,nsp)=0.
                            endif
                            if(countsi3(i,j,ivariant,nsp) > 0.)then
                                sisiz(i,j,ivariant,nsp)=sisiz(i,j,ivariant,nsp)/countsi3(i,j,ivariant,nsp)
                                sifrag(i,j,ivariant,nsp)=sifrag(i,j,ivariant,nsp)/countsi3(i,j,ivariant,nsp)
                                sifrig(i,j,ivariant,nsp)=sifrig(i,j,ivariant,nsp)/countsi3(i,j,ivariant,nsp)
                            else
                                sisiz(i,j,ivariant,nsp)=0.
                                sifrag(i,j,ivariant,nsp)=0.
                                sifrig(i,j,ivariant,nsp)=0.
                            endif
                        enddo
                    enddo
                enddo
            enddo

            do nsp=1,nspecies
                do ivariant=1,nvariantsmax
                    do i=1,im2
                        do j=1,jm2
!---Prevent division by zero
                            if(countsink(i,j,ivariant,nsp) > 0.)then
                                sink2d(i,j,ivariant,nsp)=sink2d(i,j,ivariant,nsp)/ &
                                countsink(i,j,ivariant,nsp)
                                density(i,j,ivariant,nsp)=density(i,j,ivariant,nsp)/ &
                                countsink(i,j,ivariant,nsp)
                            else
                                sink2d(i,j,ivariant,nsp)=0.
                                density(i,j,ivariant,nsp)=0.
                            endif
                        enddo
                    enddo
                enddo
            enddo


        !--write monthly mean fields for eggs/adults etc
            do nsp=1,nspecies
                do ivariant=1,nvariants(nsp)

                    if(nsp == 1)then
                        do k=1,klev-1
                            if(conc3dav(k,ivariant) == 0.)conc3dav(k,ivariant)=-1.E+10
                        enddo
                    endif

                    do j=1,jm
                        do i=1,im
                        !       if(nsp.eq.1.and.ivariant.eq.5)
                        !     &   write(*,*)'TEST1',i,j,conc(i,j,ivariant,nsp)
                            do isize=1,100  !ContSize only
                                if(concCont(i,j,isize) == 0.)concCont(i,j,isize)=-1.E+10 !also
                                if(concCont2(i,j,isize) == 0.)concCont2(i,j,isize)=-1.E+10 !also
                            enddo  !also
         
                            if(conc(i,j,ivariant,nsp) == 0.)conc(i,j,ivariant,nsp)=-1.E+10
                            if(conc1(i,j,ivariant,nsp) == 0.)conc1(i,j,ivariant,nsp)=-1.E+10
                            if(conc2(i,j,ivariant,nsp) == 0.)conc2(i,j,ivariant,nsp)=-1.E+10
                            if(sidep(i,j,ivariant,nsp) == 0.)sidep(i,j,ivariant,nsp)=-1.E+10
                            !if(concbeach(i,j,ivariant,nsp) == 0.)concbeach(i,j,ivariant,nsp)=-1.E+10
                            if(concbottom(i,j,ivariant,nsp) == 0.)concbottom(i,j,ivariant,nsp)=-1.E+10
                            if(sidays(i,j,ivariant,nsp) == 0.)sidays(i,j,ivariant,nsp)=-1.E+10
                            if(sidist(i,j,ivariant,nsp) == 0.)sidist(i,j,ivariant,nsp)=-1.E+10
                            if(sifou(i,j,ivariant,nsp) == 0.)sifou(i,j,ivariant,nsp)=-1.E+10
                            if(sifrag(i,j,ivariant,nsp).eq.0.)sifrag(i,j,ivariant,nsp)=-1.E+10
                            if(sifrig(i,j,ivariant,nsp).eq.0.)sifrig(i,j,ivariant,nsp)=-1.E+10
                            if(sisiz(i,j,ivariant,nsp).eq.0.)sisiz(i,j,ivariant,nsp)=-1.E+10
                            if(nsp == 1)then
                                do k=1,klev-1
                                    if(conc3d(i,j,k,ivariant) == 0.)conc3d(i,j,k,ivariant)=-1.E+10
                                enddo
                            endif
                        enddo
                    enddo
                       
                    do j=1,jm
                        do i=1,im
                            if(concbt(i,j) == 0.)concbt(i,j)=-1.E+10
                        enddo
                    enddo
!                    write(10)(conc2(i,1,ivariant,nsp),i=1,im2*jm2)  ! Written to but not opened (would create fort.10)

                    write(12)(conc(i,1,ivariant,nsp),i=1,im2*jm2)
                !        if(nsp.eq.1.and.ivariant.ge.3)then
                    write(11)(conc1(i,1,ivariant,nsp),i=1,im2*jm2)
                !        endif
                    if(nsp == 1 .AND. ivariant == 1)then
                        do k=1,klev-1
                            write(21)(conc3d_sum(i,1,k),i=1,im2*jm2)
                        enddo
                    endif
                  !  do isize=1,60  !ContSize only
                  !      write(13)(concCont(i,1,isize),i=1,im2*jm2) !also
                  !  enddo  !also
                    !write(13)(sidep(i,1,ivariant,nsp),i=1,im2*jm2)  !CommentedoutContSize
                    !write(14)(concbeach(i,1,ivariant,nsp),i=1,im2*jm2)
                    !write(15)(concbottom(i,1,ivariant,nsp),i=1,im2*jm2)
                !    write(16)(density(i,1,ivariant,nsp),i=1,im2*jm2)
                 !   write(18)(sink2d(i,1,ivariant,nsp),i=1,im2*jm2)
                    !write(16)(sifrag(i,1,ivariant,nsp),i=1,im2*jm2)
                    !write(17)(sifrig(i,1,ivariant,nsp),i=1,im2*jm2)


                    !write(18)(sifou(i,1,ivariant,nsp),i=1,im2*jm2)
                    !write(19)(sidays(i,1,ivariant,nsp),i=1,im2*jm2)
                !    write(21)(sidist(i,1,ivariant,nsp),i=1,im2*jm2)
                enddo
            enddo

            do j=1,jm  !ContSize
                do i=1,im  !also
                    do isize=1,20 !also
                        if(concCont(i,j,isize) == 0.)concCont(i,j,isize)=-1.E+10 !also
                        if(concCont2(i,j,isize) == 0.)concCont2(i,j,isize)=-1.E+10 !also
                    enddo !also
                enddo !also
            enddo !also

            icountbotbea=0
            concbeach3=0.
            do i=1,im
                do j=1,jm
                    if(concbeach(i,j,3,2) > 0.)then
                        concbeach3=concbeach3+concbeach(i,j,3,2)
                        icountbotbea=icountbotbea+1
                    endif
                enddo
            enddo

            concbeach3=concbeach3/float(icountbotbea)*5/1000.
            !write(*,*)'BOTBEAM',concbeach3,icountbotbea*10000.,bagbea !?? frag Kostas
            write(*,*)'BOTBEAM',concbeach3,icountbotbea*unitArea,bagbea

        !    write(20)(concbt(i,1),i=1,im2*jm2)
                
        !    write(21)(conc3d(i,1,1,5),i=1,im2*jm2)
        !    write(21)(conc3d(i,1,1,6),i=1,im2*jm2)
                   
        !    do ivariant=1,4
            do k=1,klev-1
!                write(21)(conc3d(i,1,k,4),i=1,im2*jm2)  ! Written to but not opened (open commented out at line 174, would create fort.21)
            !    write(12)(conc3d(i,1,k,2),i=1,im2*jm2)
            enddo
        !     enddo



!------------------Model validation (adapted from old codebase)
        !! Validation section: Extract model concentrations at observation locations
        !! and write to validation files for comparison with field data
        if(iwrite == 1)then
            !! Macroplastic validation
            open(1,file='macroAllyiannisNewMed10excCurmi.dat',status='old',err=999)
            write(*,*)'=== MACROPLASTIC VALIDATION ==='
            write(*,*)'Processing',nobsmacro,'macroplastic validation points'
            
            do nn=1,nobsmacro
                read(1,*,end=998,err=998)xlon,xlat
                write(*,*)'Point',nn,': Lat=',xlat,'Lon=',xlon
                ii=nint((xlon-xleft)/xs)+1
                jj=nint((xlat-ybot)/ys)+1
                !! Calculate season from current day (approximate: day 1-90=season1, 91-180=season2, etc.)
                iseas=(iday-1)/91+1
                if(iseas > 4)iseas=4
                
                do ivariant=1,nvariants(2)
                    if(ii > 0 .AND. ii <= im .AND. jj > 0 .AND. jj <= jm)then
                        if(conc(ii,jj,ivariant,2) <= 0.)then
                            !! Spatial averaging if concentration is zero at observation point
                            val=0.
                            icountval=0
                            do i=max(1,ii-2),min(im,ii+2)
                                do j=max(1,jj-2),min(jm,jj+2)
                                    if(conc(i,j,ivariant,2) > 0.)then
                                        val=val+conc(i,j,ivariant,2)
                                        icountval=icountval+1
                                    endif
                                enddo
                            enddo
                            if(icountval > 0)then
                                val=val/float(icountval)
                                conc_model_macro(ivariant)=val
                            else
                                conc_model_macro(ivariant)=0.
                            endif
                        else
                            conc_model_macro(ivariant)=conc(ii,jj,ivariant,2)
                        endif
                    else
                        conc_model_macro(ivariant)=0.
                    endif
                enddo
                write(133,*)iseas,conc_model_macro(1),conc_model_macro(2), &
                    conc_model_macro(3)+conc_model_macro(4)+conc_model_macro(5)
            enddo
998         continue
            close(1)
999         continue
            
            !! Microplastic validation
            open(2,file='microAllnew300yiannisNewMed10.dat',status='old',err=888)
            write(*,*)'=== MICROPLASTIC VALIDATION ==='
            write(*,*)'Processing',nobsmicro,'microplastic validation points'
            
            do n=1,nobsmicro
                read(2,*,end=887,err=887)xlon,xlat
                write(*,*)'Point',n,': Lat=',xlat,'Lon=',xlon
                ii=nint((xlon-xleft)/xs)+1
                jj=nint((xlat-ybot)/ys)+1
                !! Calculate season from current day
                iseas=(iday-1)/91+1
                if(iseas > 4)iseas=4
                
                do ivariant=1,nvariants(1)
                    if(ii > 0 .AND. ii <= im .AND. jj > 0 .AND. jj <= jm)then
                        if(conc1(ii,jj,ivariant,1) <= 0.)then
                            !! Spatial averaging if concentration is zero at observation point
                            val=0.
                            icountval=0
                            do i=max(1,ii-2),min(im,ii+2)
                                do j=max(1,jj-2),min(jm,jj+2)
                                    if(conc1(i,j,ivariant,1) > 0.)then
                                        val=val+conc1(i,j,ivariant,1)
                                        icountval=icountval+1
                                    endif
                                enddo
                            enddo
                            if(icountval > 0)then
                                val=val/float(icountval)
                                conc_model_micro(ivariant)=val
                            else
                                conc_model_micro(ivariant)=0.
                            endif
                        else
                            conc_model_micro(ivariant)=conc1(ii,jj,ivariant,1)
                        endif
                    else
                        conc_model_micro(ivariant)=0.
                    endif
                enddo
                !! Write microplastic validation: variants 3,4,5,6+7 combined
                write(144,*)iseas,conc_model_micro(3),conc_model_micro(4), &
                    conc_model_micro(5),conc_model_micro(6)+conc_model_micro(7)
            enddo
887         continue
            close(2)
888         continue
            
            !! Microplastic size distribution validation
            open(3,file='cozar_data_sizeDistribution.dat',status='old',err=777)
            write(*,*)'=== MICROPLASTIC SIZE DISTRIBUTION VALIDATION ==='
            write(*,*)'Processing',nobsmicroSize,'size distribution validation points'
            
            do isize=1,60
                conc_model_micro(isize)=0.
            enddo
            do isize=1,6
                conc_model_macro(isize)=0.
            enddo
            
            do n=1,nobsmicroSize
                read(3,*,end=776,err=776)iiyear,iimo,iiday,xlat,xlon
                write(*,*)'Point',n,': Lat=',xlat,'Lon=',xlon
                ii=nint((xlon-xleft)/xs)+1
                jj=nint((xlat-ybot)/ys)+1
                !! Calculate season from month in observation file
                iseas=(iimo-1)/3+1
                if(iseas > 4)iseas=4
                
                !! Extract microplastic size distribution (60 size bins)
                do isize=1,60
                    if(ii > 0 .AND. ii <= im .AND. jj > 0 .AND. jj <= jm)then
                        if(concCont(ii,jj,isize) <= 0.)then
                            val=0.
                            icountval=0
                            do i=max(1,ii-2),min(im,ii+2)
                                do j=max(1,jj-2),min(jm,jj+2)
                                    if(concCont(i,j,isize) > 0.)then
                                        val=val+concCont(i,j,isize)
                                        icountval=icountval+1
                                    endif
                                enddo
                            enddo
                            if(icountval > 0)then
                                val=val/float(icountval)
                                conc_model_micro(isize)=val
                            else
                                conc_model_micro(isize)=0.
                            endif
                        else
                            conc_model_micro(isize)=concCont(ii,jj,isize)
                        endif
                    else
                        conc_model_micro(isize)=0.
                    endif
                enddo
                
                !! Extract macroplastic concentrations
                do ivariant=1,nvariants(2)
                    if(ii > 0 .AND. ii <= im .AND. jj > 0 .AND. jj <= jm)then
                        if(conc(ii,jj,ivariant,2) <= 0.)then
                            val=0.
                            icountval=0
                            do i=max(1,ii-2),min(im,ii+2)
                                do j=max(1,jj-2),min(jm,jj+2)
                                    if(conc(i,j,ivariant,2) > 0.)then
                                        val=val+conc(i,j,ivariant,2)
                                        icountval=icountval+1
                                    endif
                                enddo
                            enddo
                            if(icountval > 0)then
                                val=val/float(icountval)
                                conc_model_macro(ivariant)=val
                            else
                                conc_model_macro(ivariant)=0.
                            endif
                        else
                            conc_model_macro(ivariant)=conc(ii,jj,ivariant,2)
                        endif
                    else
                        conc_model_macro(ivariant)=0.
                    endif
                enddo
                
                !! Write size distribution validation
                write(155,117)iseas,(conc_model_micro(isize),isize=1,60), &
                    conc_model_macro(1),conc_model_macro(2),conc_model_macro(3), &
                    conc_model_macro(4),conc_model_macro(5)
117             format(I2,1X,65(e12.5,1X))
            enddo
776         continue
            close(3)
777         continue
            
            !! Macroplastic beach validation
            open(1,file='beach_macro.dat',status='old',err=666)
            write(*,*)'=== MACROPLASTIC BEACH VALIDATION ==='
            write(*,*)'Processing',nobsmacroBea,'beach macroplastic validation points'
            
            do n=1,nobsmacroBea
                read(1,*,end=665,err=665)xlon,xlat,iiday,iimo,iiyear
                write(*,*)'Point',n,': Lat=',xlat,'Lon=',xlon
                ii=nint((xlon-xleft)/xs)+1
                jj=nint((xlat-ybot)/ys)+1
                !! Calculate season from month in observation file
                iseas=(iimo-1)/3+1
                if(iseas > 4)iseas=4
                
                do ivariant=1,nvariants(2)
                    if(ii <= 0 .OR. ii > im .OR. jj <= 0 .OR. jj > jm)then
                        conc_model_macro(ivariant)=-88.
                        goto 456
                    endif
                    
                    if(concbeach(ii,jj,ivariant,2) < 0.)then
                        !! Spatial averaging if concentration is negative (missing data marker)
                        val=0.
                        icountval=0
                        do i=max(1,ii-2),min(im,ii+2)
                            do j=max(1,jj-2),min(jm,jj+2)
                                if(concbeach(i,j,ivariant,2) > 0.)then
                                    val=val+concbeach(i,j,ivariant,2)
                                    icountval=icountval+1
                                endif
                            enddo
                        enddo
                        if(icountval > 0)then
                            val=val/float(icountval)
                            conc_model_macro(ivariant)=val
                        else
                            conc_model_macro(ivariant)=0.
                        endif
                    else
                        conc_model_macro(ivariant)=concbeach(ii,jj,ivariant,2)
                    endif
456                 continue
                enddo
                
                write(166,187)iseas,conc_model_macro(1),conc_model_macro(2), &
                    conc_model_macro(3),conc_model_macro(4),conc_model_macro(5)
187             format(I2,2X,6(e12.5,2X))
            enddo
665         continue
            close(1)
666         continue
            
            write(*,*)'=== VALIDATION FILES COMPLETED ==='
        endif
!---end validation

!------------------------------------
            do nsp=1,nspecies

                !if(nsp == 1)then
                !    do k=1,klev2-1
                    !       write(144,189)(conc3dav(k,ivariant),ivariant=1,nvariants(nsp))
                !        189 format(10(e12.5,2X))
                 !   enddo
                !endif


                do ivariant=1,nvariants(nsp)

                    if(nsp == 1)then
                        do k=1,klev-1
                            conc3dav(k,ivariant)=0.
                        enddo
                    endif


                    do i=1,im2
                        do j=1,jm2
                            conc1(i,j,ivariant,nsp)=0.
                            conc2(i,j,ivariant,nsp)=0.
                            conc(i,j,ivariant,nsp)=0.
                            concbt(i,j)=0.
                            concbiom(i,j,ivariant,nsp)=0.
                            concbeach(i,j,ivariant,nsp)=0.
                            concbottom(i,j,ivariant,nsp)=0.
                            sidep(i,j,ivariant,nsp)=0.
                            countsi2(i,j,ivariant,nsp)=0.
                            countsi1(i,j,ivariant,nsp)=0.
                            countsink(i,j,ivariant,nsp)=0.
                            sink2d(i,j,ivariant,nsp)=0.
                            density(i,j,ivariant,nsp)=0.
                            sidays(i,j,ivariant,nsp)=0.
                            sidist(i,j,ivariant,nsp)=0.
                            sisiz(i,j,ivariant,nsp)=0.
                            sifrag(i,j,ivariant,nsp)=0.
                            sifrig(i,j,ivariant,nsp)=0.
                            if(nsp == 1)then
                                do k=1,klev-1
                                    conc3d(i,j,k,ivariant)=0.
                                enddo
                            endif

                        enddo
                    enddo
                enddo
            enddo

!            write(*,*)'NSUM',nsum,conc(130,130,1,1)
        endif

        ! concbeach3=concbeach3/float(icountbotbea)  ! This line is redundant - already calculated above
        write(*,*)'Beach bottle concentration (tons/km2):',concbeach3

              
    20 enddo 


3000 continue

    write(*,*)'=== MEAN CONCENTRATIONS OVER SIMULATION ==='
    do nsp=1,nspecies
        do ivariant=1,nvariants(nsp)
            concmeanBea(ivariant,nsp)=concmeanBea(ivariant,nsp)/float(icount)
            concmean(ivariant,nsp)=concmean(ivariant,nsp)/float(icount)
            write(*,*)'Species',nsp,'Variant',ivariant,': Sea=',concmean(ivariant,nsp),'Beach=',concmeanBea(ivariant,nsp)
        enddo
    enddo

    write(*,*)'SUCCESS: Output file contains DAILY DATA with fragmentation metrics.'
    write(*,*)'         File: ibm2010_2012med10_modFortran_Tamvas.dat'
    stop
end program    




subroutine totSI(iwrite,totarea,totcoast)
    !! ===================================================================
    !! CALCULATE DAILY TOTALS FOR ALL PARTICLE VARIANTS AND SPECIES (FRAGMENTATION VERSION)
    !! ===================================================================
    !! This subroutine:
    !! 1. Processes all particles (SIs) for the current day with fragmentation dynamics
    !! 2. Categorizes particles by location (sea, beach, bottom)
    !! 3. Calculates daily totals for each variant and species including size evolution
    !! 4. Handles different particle states (ref values):
    !!    - ref=0: Particles in water column
    !!    - ref=77: Particles on beaches  
    !!    - ref=-1: Particles on seafloor
    !!    - ref=-2: Particles out of domain
    !! 5. Applies weighting factors for different particle types
    !! 6. Tracks fragmentation metrics (size, fragmentation mass, fragmentation index)
    !! 7. Uses dynamic particle weight calculation based on actual size for microplastics
    ! ===================================================================

    include 'ibmallFrag.fcm'
    integer :: ch,i,nn,iwres
    integer :: icountempty,iwrite
    real :: weira(nvariantsmax,nspecies)
    integer :: countdays(nvariantsmax,nspecies)
    real :: dbg_tb_bea_raw(nvariantsmax,nspecies)
    real :: dbg_tn_bea_raw(nvariantsmax,nspecies)
    integer :: dbg_day
    save dbg_day
    data dbg_day /0/

    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            weivariant(i,nsp)=0.
            tbvariant(i,nsp)=0.
            tbvariant100(i,nsp)=0.
            tbvariantBea(i,nsp)=0.
            tbvariantBot(i,nsp)=0.
            tbvariantBur(i,nsp)=0.
            tnvariantBea(i,nsp)=0.
            tnvariantBot(i,nsp)=0.
            tnvariant(i,nsp)=0.
            tnvariant100(i,nsp)=0.
            tsivariant(i,nsp)=0.
            tsivariant100(i,nsp)=0.
            tsivariantBot(i,nsp)=0.
            tsivariantBea(i,nsp)=0.
            denvariant(i,nsp)=0.
            fdepvariant(i,nsp)=0.
            fdepvariantBot(i,nsp)=0.
            countdays(i,nsp)=0.
            sizvariant(i,nsp)=0.
            fragvariant(i,nsp)=0.
            frigvariant(i,nsp)=0.
            dbg_tb_bea_raw(i,nsp)=0.
            dbg_tn_bea_raw(i,nsp)=0.
        enddo
    enddo

! Calculation of empty SIs,then fill with new eggs in ersem_fishGrad.F
    do n=1,nmax
        nempty(n)=0
    enddo
    icountempty=0
    icountsource=0
    icountback=0

    do n=1,nsi

        factor=1.
    !       if(species(n).eq.2.and.variant(n).ge.3)factor=2.
    !       if(species(n).eq.2.and.variant(n).lt.3)factor=5.

        if(variant(n) == 0)then
            icountempty=icountempty+1
            nempty(icountempty)=n
        else
            if(iarea(n) > 1)icountsource=icountsource+1
            if(iarea(n) == 1)icountback=icountback+1
            nsp=species(n)
            ivariant=variant(n)

            if(nsp.eq.1)then !Kostas Frag 
                !---Calculate dynamic weight for microplastics, check for NaN
                if(isnan(siz(n)) == .FALSE. .AND. &
                   isnan(dens(ivariant,1)) == .FALSE. .AND. siz(n) > 0.)then
                    xxfi=4/3*3.14*(0.5*siz(n))**3.*dens(ivariant,1)*1000!weight(gr)(m=V*rho, V=4/3*R^3)
                else
                    xxfi=0. ! Use fallback value if calculation would produce NaN
                endif
            else
                !---For macroplastics, use initial weight
                if(ivariant <= nvariants(nsp) .AND. ivariant > 0)then
                    xxfi=xfiInit(ivariant,nsp) !Kostas Frag
                else
                    xxfi=0. ! Invalid variant
                endif
            endif

            if(ref(n) == 77)then
!---Prevent NaN propagation by checking for valid values
                if(isnan(nfi(n)) == .FALSE.)then
                    tnvariantBea(ivariant,nsp)=tnvariantBea(ivariant,nsp)+nfi(n)
                endif
                if(nsp == 1)factBea=0.075
                if(nsp == 2 .AND. ivariant <= 2)factBea=0.02
                if(nsp == 2 .AND. ivariant > 2)factBea=0.05
                if(isnan(nfi(n)) == .FALSE. .AND. &
                   isnan(xxfi) == .FALSE. .AND. &
                   isnan(factor) == .FALSE.)then
                    tbvariantBea(ivariant,nsp)=tbvariantBea(ivariant,nsp)+xxfi*nfi(n)*factor
                    if(isnan(factBea) == .FALSE.)then
                        tbvariantBur(ivariant,nsp)=tbvariantBur(ivariant,nsp)+xxfi*nfi(n)*factBea
                    endif
                endif
                tsivariantBea(ivariant,nsp)=tsivariantBea(ivariant,nsp)+1
            endif

            if(ref(n) == -1)then
!---Prevent NaN propagation by checking for valid values
                if(isnan(nfi(n)) == .FALSE. .AND. &
                   isnan(factor) == .FALSE.)then
                    tnvariantBot(ivariant,nsp)=tnvariantBot(ivariant,nsp)+nfi(n)*factor
                endif
                if(isnan(nfi(n)) == .FALSE. .AND. &
                   isnan(xxfi) == .FALSE. .AND. &
                   isnan(factor) == .FALSE.)then
                    tbvariantBot(ivariant,nsp)=tbvariantBot(ivariant,nsp)+xxfi*nfi(n)*factor
                endif
                tsivariantBot(ivariant,nsp)=tsivariantBot(ivariant,nsp)+1
                if(isnan(fdep(n)) == .FALSE. .AND. &
                   isnan(nfi(n)) == .FALSE.)then
                    fdepvariantBot(ivariant,nsp)=fdepvariantBot(ivariant,nsp)+fdep(n)*nfi(n)
                endif
            endif

            if(ref(n) == 0)then
!---Prevent NaN propagation by checking for valid values
                if(isnan(nfi(n)) == .FALSE. .AND. &
                   isnan(xxfi) == .FALSE. .AND. &
                   isnan(factor) == .FALSE.)then
                    tbvariant(ivariant,nsp)=tbvariant(ivariant,nsp)+nfi(n)*xxfi*factor
                endif
                if(isnan(nfi(n)) == .FALSE. .AND. &
                   isnan(siz(n)) == .FALSE.)then
                    sizvariant(ivariant,nsp)=sizvariant(ivariant,nsp)+nfi(n)*siz(n)
                endif
!---BUG FIX: fragvariant should accumulate, not be replaced
                if(isnan(nfi(n)) == .FALSE. .AND. &
                   isnan(fragmt(n)) == .FALSE.)then
                    fragvariant(ivariant,nsp)=fragvariant(ivariant,nsp)+nfi(n)*fragmt(n)
                endif
                if(fdep(n) > -10)then
                    if(fragind(n)>0. .AND. isnan(nfi(n)) == .FALSE.)then
                        frigvariant(ivariant,nsp)=frigvariant(ivariant,nsp)+nfi(n)
                    endif
                    if(isnan(nfi(n)) == .FALSE. .AND. &
                       isnan(xxfi) == .FALSE. .AND. &
                       isnan(factor) == .FALSE.)then
                        tbvariant100(ivariant,nsp)=tbvariant100(ivariant,nsp)+nfi(n)*xxfi*factor
                        tnvariant100(ivariant,nsp)=tnvariant100(ivariant,nsp)+nfi(n)*factor
                        tsivariant100(ivariant,nsp)=tsivariant100(ivariant,nsp)+1
                    endif
                endif
                if(isnan(densa(n)) == .FALSE. .AND. &
                isnan(fdep(n)) == .FALSE. .AND. ref(n) == 0)then
                    tnvariant(ivariant,nsp)=tnvariant(ivariant,nsp)+nfi(n)*factor
                endif
                tsivariant(ivariant,nsp)=tsivariant(ivariant,nsp)+1

                if(isnan(nfi(n)) == .FALSE. .AND. &
                   isnan(xxfi) == .FALSE.)then
                    weivariant(ivariant,nsp)=weivariant(ivariant,nsp)+nfi(n)*xxfi
                endif
            !    if(isnan(fdep(n)))write(*,*)'TESTBAG',fou(n),ref(n),nfi(n)
                if(isnan(fdep(n)) == .FALSE. .AND. ref(n) == 0)then
                    fdepvariant(ivariant,nsp)=fdepvariant(ivariant,nsp)+fdep(n)*nfi(n)
                    denvariant(ivariant,nsp)=denvariant(ivariant,nsp)+densa(n)*nfi(n)
                endif
                if(isnan(nfi(n)) == .FALSE. .AND. &
                   isnan(real(icountdays(n))) == .FALSE.)then
                    countdays(ivariant,nsp)=countdays(ivariant,nsp)+icountdays(n)*nfi(n)
                endif
            endif
        endif
    enddo

    do n=1,nspecies
        do i=1,nvariants(n)
            dbg_tb_bea_raw(i,n)=tbvariantBea(i,n)
            dbg_tn_bea_raw(i,n)=tnvariantBea(i,n)
            if(tnvariant(i,n) > 0.)then
                weivariant(i,n)=weivariant(i,n)/tnvariant(i,n)
                denvariant(i,n)=denvariant(i,n)/tnvariant(i,n)
                fdepvariant(i,n)=fdepvariant(i,n)/tnvariant(i,n)
                countdays(i,n)=countdays(i,n)/tnvariant(i,n)
                sizvariant(i,n)=sizvariant(i,n)/tnvariant(i,n)
                fragvariant(i,n)=fragvariant(i,n)/tnvariant(i,n)
            else
                weivariant(i,n)=0.
                fdepvariant(i,n)=0.
                countdays(i,n)=0.
                denvariant(i,n)=0.
                sizvariant(i,n)=0.
                fragvariant(i,n)=0.
                frigvariant(i,n)=0.
            endif
            if(tnvariantBot(i,n) > 0.)then
                fdepvariantBot(i,n)=fdepvariantBot(i,n)/tnvariantBot(i,n)
            else
                fdepvariantBot(i,n)=0.
            endif

!---Prevent division by zero and NaN propagation
            if(totarea > 0. .AND. isnan(totarea) == .FALSE.)then
                tnvariant100(i,n)=tnvariant100(i,n)/totarea
                tnvariant(i,n)=tnvariant(i,n)/totarea
                frigvariant(i,n)=frigvariant(i,n)/totarea
                tnvariantBot(i,n)=tnvariantBot(i,n)/totarea
            else
                tnvariant100(i,n)=0.
                tnvariant(i,n)=0.
                frigvariant(i,n)=0.
                tnvariantBot(i,n)=0.
            endif
            tbvariant100(i,n)=tbvariant100(i,n)
        !    tnvariantBea(i,n)=tnvariantBea(i,n)/tsivariantBea(i,n)
            if(totcoast > 0. .AND. isnan(totcoast) == .FALSE.)then
                tnvariantBea(i,n)=tnvariantBea(i,n)/totcoast
            else
                tnvariantBea(i,n)=0.
            endif
            tbvariantBea(i,n)=tbvariantBea(i,n)
            tbvariantBot(i,n)=tbvariantBot(i,n)
        enddo
    enddo

    ! Append per-day diagnostics for beached particles (raw and normalized)
    dbg_day = dbg_day + 1
    open(992,file='debug_beach_daily_frag.txt',status='unknown',position='append')
    write(992,*) 'DAY',dbg_day,' RAW_MICRO_tbBea_tons=', &
         sum(dbg_tb_bea_raw(1:nvariants(1),1))*1.e-6, &
        ' RAW_MICRO_tnBea=',sum(dbg_tn_bea_raw(1:nvariants(1),1)), &
        ' NORM_MICRO_tbBea_tons=',sum(tbvariantBea(1:nvariants(1),1))*1.e-6, &
        ' NORM_MICRO_tnBea_per_km=',sum(tnvariantBea(1:nvariants(1),1))
    close(992)

    if(iwrite == 1)then
    !               write(*,*)'NSI=',nsi
    !               write(*,*)'EMPTY=',icountempty
    !               write(*,*)'SIs Source',icountsource
    !               write(*,*)'SIs Background',icountback
    !              do n=1,nspecies
    !               write(*,*)'SPECIES',n
        adultbiom=0.
    !              do ivariant=1,nvariants(n)
    !                write(*,*)'TOTAL BIOMASS',ivariant,tbvariant(ivariant,n)*1.e-6
    !                write(*,*)'PARTICLES',ivariant,tnvariant(ivariant,n)
    !                write(*,*)'SIs',ivariant,tsivariant(ivariant,n)
    !                write(*,*)'PARTICLE WEIGHT(mgr)',ivariant,weivariant(ivariant,n)
    !                write(*,*)'DEPTH(m)',ivariant,fdepvariant(ivariant,n)
    !                 write(*,*)'DAYS-AT-SEA',ivariant,countdays(ivariant,n)
    !                write(*,*)'DENS',ivariant,denvariant(ivariant,n)
    !               enddo
    !               enddo
        write(*,*)'=== PARTICLE STATISTICS WITH FRAGMENTATION ==='
        write(*,*)'Variant | Surface(tons) | Beach(tons) | Particles | Beach(#/m) | FragIndex'
        write(*,*)'MICRO1  |',tbvariant100(1,1)*1.e-6,'|',tbvariantBea(1,1)*1.e-6,'|',tnvariant100(1,1)*totarea,'|',tnvariantBea(1,1)*totcoast,'|',frigvariant(1,1)
        write(*,*)'MICRO2  |',tbvariant100(2,1)*1.e-6,'|',tbvariantBea(2,1)*1.e-6,'|',tnvariant100(2,1)*totarea,'|',tnvariantBea(2,1)*totcoast,'|',frigvariant(2,1)
        write(*,*)'MICRO3  |',tbvariant100(3,1)*1.e-6,'|',tbvariantBea(3,1)*1.e-6,'|',tnvariant100(3,1)*totarea,'|',tnvariantBea(3,1)*totcoast,'|',frigvariant(3,1)
        write(*,*)'MICRO4  |',tbvariant100(4,1)*1.e-6,'|',tbvariantBea(4,1)*1.e-6,'|',tnvariant100(4,1)*totarea,'|',tnvariantBea(4,1)*totcoast,'|',frigvariant(4,1)
        write(*,*)'MICRO5  |',tbvariant100(5,1)*1.e-6,'|',tbvariantBea(5,1)*1.e-6,'|',tnvariant100(5,1)*totarea,'|',tnvariantBea(5,1)*totcoast,'|',frigvariant(5,1)
        write(*,*)'MICRO6  |',tbvariant100(6,1)*1.e-6,'|',tbvariantBea(6,1)*1.e-6,'|',tnvariant100(6,1)*totarea,'|',tnvariantBea(6,1)*totcoast,'|',frigvariant(6,1)
        write(*,*)'MICRO7  |',tbvariant100(7,1)*1.e-6,'|',tbvariantBea(7,1)*1.e-6,'|',tnvariant100(7,1)*totarea,'|',tnvariantBea(7,1)*totcoast,'|',frigvariant(7,1)
        write(*,*)'MACRO1  |',tbvariant100(1,2)*1.e-6,'|',tbvariantBea(1,2)*1.e-6,'|',tnvariant100(1,2)*totarea,'|',tnvariantBea(1,2)*totcoast,'|',frigvariant(1,2)
        write(*,*)'MACRO2  |',tbvariant100(2,2)*1.e-6,'|',tbvariantBea(2,2)*1.e-6,'|',tnvariant100(2,2)*totarea,'|',tnvariantBea(2,2)*totcoast,'|',frigvariant(2,2)
        write(*,*)'MACRO3  |',tbvariant100(3,2)*1.e-6,'|',tbvariantBea(3,2)*1.e-6,'|',tnvariant100(3,2)*totarea,'|',tnvariantBea(3,2)*totcoast,'|',frigvariant(3,2)
        write(*,*)'MACRO4  |',tbvariant100(4,2)*1.e-6,'|',tbvariantBea(4,2)*1.e-6,'|',tnvariant100(4,2)*totarea,'|',tnvariantBea(4,2)*totcoast,'|',frigvariant(4,2)
        write(*,*)'MACRO5  |',tbvariant100(5,2)*1.e-6,'|',tbvariantBea(5,2)*1.e-6,'|',tnvariant100(5,2)*totarea,'|',tnvariantBea(5,2)*totcoast,'|',frigvariant(5,2)


    endif

    return
end Subroutine totSI

