subroutine gathersiPlastic
!! In order to avoid a high increase of Super Individuals (SIs), they are merged together if they are proximal
!! 
!! @details This subroutine implements particle aggregation to control computational cost by merging
!! nearby Super Individuals (SIs) that represent similar plastic particles. The algorithm:
!! - Divides the domain into a coarse grid (igrid=4) for spatial binning
!! - Identifies SIs within the same grid cell that meet merging criteria
!! - Merges SIs based on proximity, species, variant, and reference conditions
!! - Updates particle properties using weighted averages
!! - Maintains mass conservation during aggregation
!!
!! Merging criteria include:
!! - Same species (microplastics vs macroplastics)
!! - Same variant (plastic type and age)
!! - Same reference (source identification)
!! - Distance less than distmax(variant) threshold
!! - Area conditions (sources merged with background)
!!
!! When SIs are merged, properties are combined as:
!! - Position: Average of merged particle positions
!! - Size (xfi): Weighted average by particle number (nfi)
!! - Number (nfi): Sum of merged particle numbers
!! - Fouling (fou): Weighted average by particle number
!! - Distance (dista): Weighted average by particle number
!! - Age (icountdays): Weighted average by particle number
!! - School size (nschoo): Incremented to track aggregation history
!!
!! The algorithm uses multiple iterations (iloop=500) and different reference
!! categories (iir=[0,77,-1]) with varying aggregation factors (fact=[0.6,0.2,0.1])
!! to control the level of particle merging.
!!
!! @note This routine is essential for maintaining computational efficiency in long simulations
!! @see lagr_move.F90 for particle transport calculations
    use poseidon_common_subroutines
    use ibm_common_subroutines
    include 'ibmall.fcm'
    include 'grid.h'
    include 'lagr.h'

    integer :: maxsi
    parameter (maxsi=10000,igrid=4)
    parameter (im2=im/igrid+1,jm2=jm/igrid+1)
    integer ::  siloc(im2,jm2,maxsi)
    integer ::  nsiloc(im2,jm2)
    real ::     ansiloc(im2,jm2)
    integer ::  idone(im2*jm2)
    integer :: variant1,variant2,icountday1,icountday2
    integer :: nschoo1,nschoo2
    real :: nfi1,nfi2,dista1,dista2
    integer :: nsivariant(nvariantsmax,nspecies),nsivariantall(nvariantsmax,nspecies)
    integer :: ngath(nvariantsmax,nspecies),gathall(nvariantsmax,nspecies)
    integer :: iir(3)
    integer :: iivariant,k,n,ivariant,n1,n2,nsp,iref,iiref,ref1,ref2
    real :: fact(3)
    data iir/0,77,-1/
    data fact/0.6,0.2,0.1/
    write(*,*)'START GATHER'

    xs=(alon(2,1)-alon(1,1))*igrid
    ys=(alat(1,2)-alat(1,1))*igrid

    do 5 nnsp=1,nspecies
    !--only microplastics (merge background with sources)
        do 10 iivariant=1,nvariants(nnsp)
            gathall(iivariant,nnsp)=0
            nsivariantall(iivariant,nnsp)=0
            do 12 ir=1,3
                iiref=iir(ir)
                ffact=fact(ir)
                write(*,*)'GATH',nnsp,iivariant,iiref
                nsivariant(iivariant,nnsp)=0
                ngath(iivariant,nnsp)=0
                do k=1,maxsi
                    do j=1,jm2
                        do i=1,im2
                            siloc(i,j,k)=0
                        enddo
                    enddo
                enddo
                do j=1,jm2
                    do i=1,im2
                        nsiloc(i,j)=0
                    enddo
                enddo
            ! place all si in the 2-D grid
                do n=1,nsi
                    x=xsi(n)
                    y=ysi(n)
                    ii=int((x-(alon(1,1)-xs*0.5))/xs)+1
                    jj=int((y-(alat(1,1)-ys*0.5))/ys)+1
                    ivariant=variant(n)
                    nsp=species(n)
                    iiarea=iarea(n)
                    iref=ref(n)
                    if(variant(n) == iivariant .AND. nsp == nnsp &
                !     .and..iiarea.gt.1.and.iref.eq.iiref)then !gather only SIs from sources (keep initial SIs)
                     .AND. iref == iiref)then
                !        if(variant(n).eq.iivariant.and.nsp.eq.nnsp)then
                        nsivariant(ivariant,nnsp)=nsivariant(ivariant,nnsp)+1 !calculate #of SIs for each variant
                        nsivariantall(ivariant,nnsp)=nsivariantall(ivariant,nnsp)+1
                        do k=1,maxsi
                            if(siloc(ii,jj,k) == 0)then
                                siloc(ii,jj,k)=n
                                nsiloc(ii,jj)=k
                                ansiloc(ii,jj)=float(nsiloc(ii,jj))
                                goto 123
                            endif
                        enddo
123 continue

                !        if(nsiloc(ii,jj).lt.maxsi.and.siloc(ii,jj,k).gt.0)then
                    !        nsiloc(ii,jj)=nsiloc(ii,jj)+1
                    !        k=nsiloc(ii,jj)
                    !        siloc(ii,jj,k)=n
                !        endif

                    endif
                enddo

                write(*,*)'OK',nnsp,iivariant,nsivariant(iivariant,nnsp)

                if(nsivariant(iivariant,nnsp) <= nsiVariants(iivariant,nnsp)*ffact)goto 12

        !        write(*,*)'NSI',nsi
        !        CALL PRXY('NSILOC',TIME,ansiloc(1,1),IM,1,JM,1,1.E+1)
        !        stop

            ! gather si when in the same grid point within specified radius
                slon=alon(1,1)-(xs/2.)
                slat=alat(1,1)-(ys/2.)
                ngathall=0
                do n=1,im2*jm2
                    j=(n-1)/im2+1
                    i=mod(n-1,im2)+1
                    if(nsiloc(i,j) > 1)then
                        ngathall=ngathall+1
                        idone(ngathall)=n
                    endif
                enddo
                write(*,*)'GATHER',iiref,ngathall,nsiVariants(iivariant,nnsp)*ffact,nsivariant(iivariant,nnsp)
                do iloop=1,500
                    do nn=1,ngathall
                        nnn=randomf(1,ngathall)
                        n=idone(nnn)
                        j=(n-1)/im2+1
                        i=mod(n-1,im2)+1
                !        do k=1,nsiloc(i,j)-1
                        do k=1,1
                            n1=siloc(i,j,k)
                            species1=species(n1)
                            variant1=variant(n1)
                            icountday1=icountdays(n1)
                            nschoo1=nschoo(n1)
                            nfi1=nfi(n1)
                            dista1=dista(n1)
                            iarea1=iarea(n1)
                            ref1=ref(n1)
                    !        if(nnsp.eq.1.and.iivariant.eq.1)write(*,*)'TEST1',ref1,nn,k
                    !        write(*,*)'TEST',i,j,k,nsiloc(i,j)
                        ! calculate x,y coordinates in (m)
                            call Geo2Cart(x1, y1, slon, slat, xsi(n1),ysi(n1), pi, dg)
                    !        write(*,*)'TEST2',i,j,k
                            do kk=k+1,nsiloc(i,j)
                                n2=siloc(i,j,kk)
                                species2=species(n2)
                                variant2=variant(n2)
                                icountday2=icountdays(n2)
                    !            nschoo2=nschoo(n2)
                                nfi2=nfi(n2)
                                dista2=dista(n2)
                                iarea2=iarea(n2)
                                ref2=ref(n2)
                                call Geo2Cart(x2, y2, slon, slat, xsi(n2),ysi(n2), pi, dg)
                                dist=sqrt((x1-x2)**2.+(y1-y2)**2.)*1.E-3 ! distance in Km
                    !            write(*,*)'TEST3',i,j,k,kk,nn
                                ddist=distmax(variant2)
                    !            if(nnsp.eq.1.and.iivariant.eq.1.and.ir.eq.2)write(*,*)'TEST2',i,j,kk,ref1,ref2,dist
                                if(species1 == species2 .AND. variant1 == variant2 .AND. dist < ddist &
                        !          if(species1.eq.species2.and.variant1.eq.variant2 &
                                 .AND. iarea2*iarea1 > 1 &
                                 .AND. ref1 == ref2)then
                            !          if(iarea1+iarea2.gt.2)then  !gather sources with background (not background with background)
                                    if(nsivariant(variant1,nnsp) > nsiVariants(variant1,nnsp)*ffact)then
                                        nsivariant(variant1,nnsp)=nsivariant(variant1,nnsp)-1
                                        nsivariantall(variant1,nnsp)=nsivariantall(variant1,nnsp)-1
                                        ngath(variant1,nnsp)=ngath(variant1,nnsp)+1
                                !        write(*,*)'GATHER',i,j,k,kk,variant1,nsivariant(variant1,nnsp),ngath(variant1,nnsp)
                                !        write(*,*)'GATHER1',i,j,k,kk,variant1,nsivariant(variant1),ngath(variant1)
                                        if(iarea1 == 1 .AND. iarea2 > 1)iarea(n1)=iarea2
                                        variant(n2)=0
                                        gathered(n2)=n1
                            !            if(ref1.eq.0)then
                                        xsi(n1)=0.5*(xsi(n1)+xsi(n2))
                                        ysi(n1)=0.5*(ysi(n1)+ysi(n2))
                            !            endif
                                        xfi(n1)=(xfi(n1)*real(nfi(n1))+xfi(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                        fdep(n1)=(fdep(n1)*real(nfi(n1))+fdep(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                        fou(n1)=(fou(n1)*real(nfi(n1))+fou(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                        dista(n1)=(dista(n1)*real(dista(n1))+dista(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                        if(dista(n1) > 1.e+35)dista(n1)=0.
                                        nfi(n1)=nfi(n1)+nfi(n2)
                                        icountdays(n1)=(icountdays(n1)*real(nfi(n1))+ &
                                        icountdays(n2)*real(nfi(n2)))/ &
                                        (nfi(n1)+nfi(n2))
                                        nschoo(n1)=nschoo(n1)+1
                            !            if(nnsp.eq.1.and.iivariant.eq.1)write(*,*)'TEST3',dist,nsivariant(variant1,nnsp)
                                    else
                                        goto 125
                                    endif
                            !       endif
                                endif
                            enddo
                        enddo
                    enddo
                enddo
125 continue
                if(ngath(iivariant,nnsp) > 0)then
                    write(*,*)'GATHERED',iloop,ir,nnsp,iivariant,ngath(iivariant,nnsp),nsivariant(iivariant,nnsp)
                    gathall(iivariant,nnsp)=gathall(iivariant,nnsp)+ngath(iivariant,nnsp)
                endif
            12 END DO
        10 END DO
!        CALL PRXY('NSILOC',TIME,ansiloc(1,1),IM,1,JM,1,1.E+1)
    5 END DO

    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            if(gathall(i,nsp) > 0)then
                write(*,*)'GATHERED-ALL',nsp,i,gathall(i,nsp),nsivariantall(i,nsp)
            endif
        enddo
    enddo
    return
end subroutine gathersiPlastic

