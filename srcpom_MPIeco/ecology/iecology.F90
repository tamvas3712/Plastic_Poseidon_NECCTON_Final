#ifdef ERSEM
    
subroutine iecology
!! Initialise ecology main subroutine
    include 'pom.h'
    INCLUDE 'rivers.h'
    include 'mappings.h'

!..initialise integration paprameters

    INTEGER :: iyr_n
    INTEGER :: is,n,i,j
    real :: work2d(im,jm),work(im,jm,kb)

    write(*,*) 'Initializing Ecology'

    iyr_n=iyr
    if(iyr_n >= 2000)then
        iyr_n=iyr_n-2000
    else
        iyr_n=iyr_n-1900
    endif

!..No of days in annual cycle (sesame parameter)
!..in respect to the julian year.
    cycle = 365.

!..read data files
!--H(I,J)->bath(n_upper$)
!        call depth2ersem

!        call setup_3to1_mapping(fsm, im, jm, kb)
    call setup_3to1_mapping
    write(*,*)'TEST-MAPPING',n_comp,n_upper$

    call read_ecology_pnetcdf

#ifdef fine
    call read_ecobc_pnetcdf
#else
    call read_ecolgibrbc_pnetcdf
#endif
    call read_clim_tatco2_pnetcdf
    call read_satsst_pnetcdf
            
    do is=1,p_state
        fact=1.
        do n=1,n_comp
            i=i3d(n)
            j=j3d(n)
            k=k3d(n)
        !         if(is.eq.n1p.or.is.eq.n3n)fact=0.7
            stvar(is,n)=varp(i,j,k,is)*fact
        enddo
    enddo


    do is=1,b_state
        do n=n_comp-n_upper$+1, n_comp
            i=i3d(n)
            j=j3d(n)
            stvar(is+p_state,n)=varb(i,j,is)
        enddo
    enddo
     

    do i=1,N_COMP
        do n = 1, I_STATE
            bvar(n,i)=stvar(n,i)
        enddo
    enddo

    do is=1,p_state
        write(*,*)'TEST-READPEL',varp(5,100,1,is),stvar(is,1000)
    enddo

    do is=1,b_state
        write(*,*)'TEST-READBEN',varb(5,100,is)
    enddo

    include 'sesame-integers.dat'

    CALL set_fluxes_to_zero
    CALL set_initial_conditions

    write(*,*)'TEST-MAPPING',n_comp,n_upper$

    write(*,*)'set_initial_conditions',itr(3),itr(39)

!- initial conditions for fish

!        if(iswFISH$.eq.1)then
!        if(filename.eq.'ECOR010575.18UTC')then

!           call initfish(0,iyr_n, imo, iday)
!           call init_lagr(0)

!        else
!           call initfish(1,iyr_n, imo, iday)
!           call init_lagr(1)
!        endif
!        endif




!--assign Dard Sat. Chl-a
!--first calculate long-term average 2000-2007

    do imonth=1,12
        DARD_CHLAAV(imonth)=0.
        do iyear=1,8
            DARD_CHLAAV(imonth)=DARD_CHLAAV(imonth)+ &
            DARD_CHLA_00_07(imonth+(iyear-1)*12) /8.
        enddo
    enddo

    if(iyr >= 0 .AND. iyr <= 7)then
    !--set Year's Chla
        do imonth=1,12
            DARD_CHLA(imonth)=DARD_CHLA_00_07(imonth+(iyr-0)*12)
        enddo
    !--use previous year Dec if imo=1
        if(imo == 1 .AND. iyr > 0)then
            DARD_CHLA(12)=DARD_CHLA_00_07(12+(iyr-1-0)*12)
        endif
    !--use next year January if imo=12
        if(imo == 12 .AND. iyr < 7)then
            DARD_CHLA(1)=DARD_CHLA_00_07(1+(iyr+1-0)*12)
        endif
         
    else
        do imonth=1,12
            DARD_CHLA(imonth)=DARD_CHLAAV(imonth)
        enddo
               
    endif

    write(*,*)imo,iyr
    write(*,*)'DARD_CHLA',(DARD_CHLA(i),i=1,12)


!--Assign river loads
!--calculate 95-99 average
    do i=1995,1999
        do nr=1,nriver
            anoloadno3_00(nr)=anoloadno3_00(nr)+ &
            anoloadno3(nr,i-iyr0+1)/5.
            anoloadpo4_00(nr)=anoloadpo4_00(nr)+ &
            anoloadpo4(nr,i-iyr0+1)/5.
        enddo
    enddo

#ifdef present

#ifdef varload
    if(iyr_n >= iyr0 .AND. iyr_n <= iyr0+nyr-1)then
        do nr=1,nriver
            anoloadno3T(nr)=anoloadno3(nr,iyr_n-iyr0+1)
            anoloadpo4T(nr)=anoloadpo4(nr,iyr_n-iyr0+1)
        enddo
    else
    !      do nr=1,nriver
    !       anoloadno3T(nr)=1.
    !       anoloadpo4T(nr)=1.
    !      enddo
        do nr=1,nriver
            anoloadno3T(nr)=anoloadno3_00(nr)
            anoloadpo4T(nr)=anoloadpo4_00(nr)
        enddo

    endif
#else

    do nr=1,nriver
        anoloadno3T(nr)=anoloadno3_00(nr)
        anoloadpo4T(nr)=anoloadpo4_00(nr)
    enddo

#endif

#else
!--Scenarios  1.BAU30 2.BAU50  3.PT30 4.PT50 5.DB30 6.DB50
    do nr=1,nriver
        anoloadno3T(nr)=anoloadno3_Sc(nr,isc)
        anoloadpo4T(nr)=anoloadpo4_Sc(nr,isc)
    enddo
#endif

    write(*,*)'LOADS'
    do nr=1,nriver
        write(*,*)'NO3,PO4',nr,anoloadno3T(nr),anoloadpo4T(nr)
    enddo

!--calculate 95-99 runoff average
    do i=1995,1999
        do nr=1,nriver
            ano_q_riv00(nr)=ano_q_riv00(nr)+ &
            anoq(nr,i-iyr0+1)/5.
        enddo
    enddo


#ifdef present
#ifdef varq
!--interannual variability
    if(iyr_n >= iyr0 .AND. iyr_n <= iyr0+nyr-1)then
        do nr=1,nriver
            ano_q_rivT(nr)=anoq(nr,iyr_n-iyr0+1)
        enddo
    else
        do nr=1,nriver
            ano_q_rivT(nr)=1.
        enddo
    endif

#else
!--average 95-99 runoff
    do nr=1,nriver
        ano_q_rivT(nr)=ano_q_riv00(nr)
    enddo

#endif
#else
!--future scenario
    do nr=1,nriver
        ano_q_rivT(nr)=anoq_Sc(nr,isc)
    enddo
#endif

!--write or read nesting sections -----------------------

!      call nesting_eco_init(iday,imo,iyr,ihour)

!------------------------------------------------

    return
end subroutine iecology
#else
subroutine iecology
    return
end subroutine iecology
#endif
