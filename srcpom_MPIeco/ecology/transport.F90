#ifdef ERSEM
    subroutine TRANSPORT
!! transport main subroutine
    include 'pom.h'
    include 'mappings.h'



!      real fbio(im_local,jm_local,kb),ffbio(im_local,jm_local,kb),
!     &   fbbio(im_local,jm_local,kb)
    real :: fbio(im,jm,kb),ffbio(im,jm,kb), &
    fbbio(im,jm,kb)
!      real delfix(im,jm,kb),delfiy(im,jm,kb)

    real :: zfluxes(im,jm)
    real :: var3d(im,jm,kb)

!      write(*,*)'TEST',my_task

    call exchange2d_mpi(dt,im,jm)   !KTSIARAS
    call exchange2d_mpi(et,im,jm)   !KTSIARAS
    call exchange2d_mpi(etf,im,jm)   !KTSIARAS

    call exchange3d_mpi(u(:,:,1:kbm1),im,jm,kbm1) !KTSIARAS
    call exchange3d_mpi(v(:,:,1:kbm1),im,jm,kbm1)
    call exchange3d_mpi(w(:,:,1:kb),im,jm,kb)
    call exchange3d_mpi(kh(:,:,1:kb),im,jm,kb)


    do n = 1, I_STATE

        if (itr(n) > 10) then

            call nmap1to3zero(stvar, fbio, n)
            call nmap1to3zero(bvar, fbbio, n)


        !--prevent from ecology calculation in row=1
            do k=1,kb
                do i=1,im
                    if(n_south == -1) then
                        fbio(i,1,k)=fbbio(i,1,k)
                    endif
                    if(n_north == -1) then
                        fbio(i,jm,k)=fbbio(i,jm,k)
                    endif
                enddo
                do j=1,jm
                    if(n_east == -1) then
                        fbio(im,j,k) = fbbio(im,j,k)
                    endif
                    if(n_west == -1) then
                        fbio(1,j,k) = fbbio(1,j,k)
                    endif
                enddo
            enddo

            call exchange3d_mpi(fbio(:,:,1:kbm1),im,jm,kbm1)
            call exchange3d_mpi(fbbio(:,:,1:kbm1),im,jm,kbm1)
             
            call advtl_lin(fbbio,fbio,ffbio,dti,n)
                     

            do k=1,kb
                do i=1,im
                    if(n_south == -1) then
                        ffbio(i,1,k)=fbio(i,1,k)
                    endif
                    if(n_north == -1) then
                        ffbio(i,jm,k)=fbio(i,jm,k)
                    endif
                enddo
                do j=1,jm
                    if(n_east == -1) then
                        ffbio(im,j,k) = fbio(im,j,k)
                    endif
                    if(n_west == -1) then
                        ffbio(1,j,k) = fbio(1,j,k)
                    endif
                enddo
            enddo

        !          if (n .eq. 9.and.mod(iint-1,10).eq.0.and.my_task.eq.0)then
        !          CALL PRXYZ('ADVT1',TIME,fbio(1,1,1),IM,1,JM,1,KB,1.E-0)
        !          CALL PRXYZ('ADVT',TIME,ffbio(1,1,1),IM,1,JM,1,KB,1.E-2)
        !          endif

            tarel=0.5/86400.
            advcorinv=1./advcor(n)
            do i=1,im
                do j=1,jm
                    if(n == talk .OR. n == o3c)then
                        if(ffbio(i,j,1) > 0.)then
                            if(n == talk)then
                            !             relax = ((taclim(i,j)+30.)*advcorinv-ffbio(i,j,1))
                                relax = ((taclim(i,j)+45.)*advcorinv-ffbio(i,j,1)) &
                                *tarel/ffbio(i,j,1)
                            elseif(n == o3c)then
                            !             relax = ((tco2clim(i,j)+50.)*advcorinv-ffbio(i,j,1))
                                relax = ((tco2clim(i,j)+80.)*advcorinv-ffbio(i,j,1)) &
                                *tarel/ffbio(i,j,1)
                            endif
                        else
                            relax =0.0
                        endif
                        zfluxes(i,j)=(empbio(i,j)-relax)*ffbio(i,j,1)*fsm(i,j)
                    !            zfluxes(i,j)=0.0
                    !             zfluxes(i,j)=1.5*empbio(i,j)*ffbio(i,j,1)*fsm(i,j)
                    !            if(i.eq.80.and.j.eq.80)write(*,*)'TAREL',n,zfluxes(i,j),
                    !     & empbio(i,j),relax,ffbio(i,j,1),taclim(i,j),tco2clim(i,j)
                    else
                        zfluxes(i,j)=0.0
                    endif
                enddo
            enddo

            call proft2(ffbio,zfluxes,dti)


            call exchange3d_mpi(ffbio(:,:,1:kbm1),im,jm,kbm1)
        !          call exchange3d_mpi(fbbio(:,:,1:kbm1),im,jm,kbm1)

        !--DARD and RIVERS nutrient input

            if (n <= 39) then !only for pelagic variables
                call adv_inputs(FFbio, Fbio,n)
            endif

        !         if (n .eq. 3)write(*,*)'TCO2',fbio(155,135,1)

        !         if (n .eq. 3.and.iint.eq.2)then
        !          CALL PRXYZ('DIC',TIME,fbio(1,1,1),IM,10,JM,10,KB,1.E0)
        !         endif
        !         if(n.eq.39.and.iint.eq.2)then
        !         do nn = 1, N_COMP
        !          i = i3d(nn)
        !          j = j3d(nn)
        !          k = k3d(nn)
        !          var3d(i, j, k) = real(pco2w(nn))
        !        enddo
        !         CALL PRXYZ('TOTA',TIME,fbio(1,1,1),IM,10,JM,10,KB,1.E0)
        !         CALL PRXYZ('pCO2',TIME,var3d(1,1,1),IM,10,JM,10,KB,1.E0)
        !         endif

        !         if (n .eq. 39)then
        !          do nn = 1, N_COMP
        !          i = i3d(nn)
        !          j = j3d(nn)
        !          k = k3d(nn)
        !          var3d(i, j, k) = real(pco2w(nn))
        !         enddo
        !         write(*,*)'TOTA',fbio(155,135,1),var3d(155,135,1)
        !        endif



        !--open boundary condition
            if (n <= 39) then !only for pelagic variables
                CALL BOUND_ECO(fbio,ffbio,N)
            endif


            do k=1,kb
                do j=1,jm
                    do i=1,im
                        fbio(i,j,k)=fbio(i,j,k)+.5*smoth* &
                        (ffbio(I,J,K)+fbbio(I,J,K)-2.E0*fbio(I,J,K))
                    enddo
                enddo
            enddo


        !--nesting for coarse run(write sections)
        ! ifdef coarse_run
        !         if (n .le. 39) then !only for pelagic variables
        !         call nesting_eco(evol,iend_of_run,n,ifirst,0)
        !         endif
        
        ! endif

        !--prevent from ecology calculation in row=1
            do k=1,kb
                do i=1,im
                    if(n_south == -1) then
                        fbio(i,1,k)=ffbio(i,1,k)
                    endif
                    if(n_north == -1) then
                        fbio(i,jm,k)=ffbio(i,jm,k)
                    endif
                enddo
                do j=1,jm
                    if(n_east == -1) then
                        fbio(im,j,k) = ffbio(im,j,k)
                    endif
                    if(n_west == -1) then
                        fbio(1,j,k) = ffbio(1,j,k)
                    endif
                enddo
            enddo


        !-----------------------------------------------------------

        !         Reinit the sequence (write the current values from 3D (POM, hydro) back to 1D ERSEM for ecology)
            call nmap3to1(ffbio, stvar, n)

        !         write(*,*)'TESTECO2',n,stvar(n,19633)

            call nmap3to1(fbio, bvar, n)
        endif

    
    !  End of the itrvar < 10 jump
    


    enddo

     
    return
    end subroutine TRANSPORT
#else
    subroutine transport_ecology
    return
    end subroutine transport_ecology
#endif
