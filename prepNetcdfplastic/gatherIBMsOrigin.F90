subroutine gathersiPlastic
!! In order to avoid a high increase of Super Individuals (SIs), they are merged together if they are proximal
    use poseidon_common_subroutines,only:randomf
    use ibm_common_subroutines,only:Geo2Cart
    include 'fishIBM_Ori.fcm'
    include 'grid.h'
    include 'lagr_Ori.h'
!    parameter (nsoumax=10000,nsisoumax=1000)
    integer :: maxsi
    parameter (maxsi=10000,igrid=4)
    parameter (im2=im/igrid+1,jm2=jm/igrid+1)
    integer ::  siloc(im2,jm2,maxsi)
    integer ::  nsiloc(im2,jm2)
    real ::     ansiloc(im2,jm2)
    integer ::  idone(im2*jm2)
    integer :: variant1,variant2,icountday1,icountday2
    integer :: nschoo1,nschoo2
    real :: nfi1,nfi2
    integer :: nsivariant(nvariantsmax,nspecies),nsivariantall(nvariantsmax,nspecies)
    integer :: ngath(nvariantsmax,nspecies),gathall(nvariantsmax,nspecies)
    integer :: iir(3)
    integer :: iivariant,k,n,ivariant,n1,n2,nsp,iref,iiref,ref1,ref2
    integer :: iareatot(nmax)
    real :: fact(3)
    data iir/0,-1,77/
    data fact/0.7,0.1,0.2/
    write(*,*)'START GATHER',pi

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
                    do k=1,imaxsou
                        iareatot(n)=iareatot(n)+mod(iarea(n,k),10000)
                    enddo
                    ivariant=variant(n)
                    nsp=species(n)
                    iiarea=mod(iarea(n,1),10000)
                    iref=ref(n)
                    if(variant(n) == iivariant .AND. nsp == nnsp &
                !     .and.iiarea.gt.1.and.iref.eq.iiref)then !gather only SIs from sources (keep initial SIs)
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

                ! gather SIs when in the same grid point within specified radius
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
                do iloop=1,200
                    do nn=1,ngathall
                        nnn=randomf(1,ngathall)
                        n=idone(nnn)
                !        write(*,*)'TESTRA',nn,nnn,n,ref(n),variant(n)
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
                            ref1=ref(n1)
                            iarea1=iareatot(n1)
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
                                ref2=ref(n2)
                                iarea2=iareatot(n2)
                                call Geo2Cart(x2, y2, slon, slat, xsi(n2),ysi(n2), pi, dg)
                                dist=sqrt((x1-x2)**2.+(y1-y2)**2.)*1.E-3 ! distance in Km
                    !            write(*,*)'TEST3',i,j,k,kk,nn
                                ddist=distmax(variant2)
                    !            if(nnsp.eq.1.and.iivariant.eq.1.and.ir.eq.2)write(*,*)'TEST2',i,j,kk,ref1,ref2,dist
                                if(species1 == species2 .AND. variant1 == variant2 .AND. dist < ddist &
                        !        if(species1.eq.species2.and.variant1.eq.variant2
                                 .AND. iarea2*iarea1 > 1 &
                                 .AND. ref1 == ref2)then
                        !          if(iarea1+iarea2.gt.2)then  !gather sources with background (not background with background)
                                    if(nsivariant(variant1,nnsp) > nsiVariants(variant1,nnsp)*ffact)then
                                        nsivariant(variant1,nnsp)=nsivariant(variant1,nnsp)-1
                                        nsivariantall(variant1,nnsp)=nsivariantall(variant1,nnsp)-1
                                        ngath(variant1,nnsp)=ngath(variant1,nnsp)+1
                                !        write(*,*)'GATHER',i,j,k,kk,variant1,nsivariant(variant1,nnsp),ngath(variant1,nnsp)
                                !        write(*,*)'GATHER1',i,j,k,kk,variant1,nsivariant(variant1),ngath(variant1)
                                !        if(iarea1.eq.1.and.iarea2.gt.1)iarea(n1)=iarea2
                                        variant(n2)=0
                                        gathered(n2)=n1
                            !            if(ref1.eq.0)then
                                        xsi(n1)=0.5*(xsi(n1)+xsi(n2))
                                        ysi(n1)=0.5*(ysi(n1)+ysi(n2))
                            !            endif
                                        ilast1=0
                                        ilast2=0
                                        do isou1=1,imaxsou
                                            iarea1=mod(iarea(n1,isou1),10000)
                                            if(iarea1 >= 1)ilast1=ilast1+1
                                            iarea2=mod(iarea(n2,isou1),10000)
                                            if(iarea2 >= 1)ilast2=ilast2+1
                                        enddo
                                        if(n1 < 1000)write(*,*)'TESTG',n1,n2,nfi(n1),nfi(n2),nfi(n1)+nfi(n2),ilast1,ilast2
                                        xfi(n1)=(xfi(n1)*real(nfi(n1))+xfi(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                        fdep(n1)=(fdep(n1)*real(nfi(n1))+fdep(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                        fou(n1)=(fou(n1)*real(nfi(n1))+fou(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                        nfi(n1)=nfi(n1)+nfi(n2)
                                        icountdays(n1)=(icountdays(n1)*real(nfi(n1))&
                                                       +icountdays(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                        nschoo(n1)=nschoo(n1)+1
                                !        if(ilast1.gt.190.or.ilast2.gt.190)write(*,*)'LAST',ilast2,ilast1,iarea(n1,1),iarea(n2,1)
                                        if(ilast1 == imaxsou)write(*,*)'EXCEED MAXSOU',n1
                                        if(ilast2 == imaxsou)write(*,*)'EXCEED MAXSOU',n2
                                        do 30 isou2=1,ilast2
                                            iarea2=mod(iarea(n2,isou2),10000)
                                            narea2=iarea(n2,isou2)/10000
                                            iflagSou=0
                                !            if(n1.lt.1000)write(*,*)'ISOU2',isou2,iarea2
                                            do 32 isou1=1,ilast1
                                                iisou1=isou1
                                                iarea1=mod(iarea(n1,isou1),10000)
                                                iarea2=mod(iarea(n2,isou2),10000)
                                    !            if(n1.lt.1000)write(*,*)'ISOU1',isou1,iarea1
                                                if(iarea1 == iarea2)then
                                                    iarea(n1,isou1)=iarea(n1,isou1)+narea2*10000
                                                    iarea(n2,isou2)=0
                                        !            if(n1.eq.85)write(*,*)'SOUG1',isou1,iarea(n1,isou1)/10000,narea2
                                        !            write(*,*)'GATHOLD',n1,isou1,iarea(n1,isou1),iarea1,countsou(iarea1,1)
                                                    iflagSou=1
                                                    !--fill source array
                                                    do isoumax=1,nsisoumax
                                                        if(sisou(iarea1,isoumax) == n1)then
                                                            countsou(iarea1,isoumax)=iarea(n1,isou1)/10000
                                                            if(n1 < 1000)write(*,*)'SOUGATH1',n1,n2,isou1,isou2, &
                                                            iarea(n1,isou1),countsou(iarea1,isoumax),isoumax
                                                        endif
                                                        if(sisou(iarea1,isoumax) == n2)then
                                                            countsou(iarea1,isoumax)=0
                                                            sisou(iarea1,isoumax)=0
                                                !            write(*,*)'SOUGATH-ZERO1',n2
                                                        endif
                                                    enddo
                                    !            goto 332
                                                endif
                                            32 END DO
332 continue

                                            if(iflagSou == 0 .AND. iisou1+1 < imaxsou)then
                                                iarea(n1,iisou1+1)=iarea(n2,isou2)
                                                ilast1=ilast1+1
                                                iarea(n2,isou2)=0
                                                if(n1 < 1000)write(*,*)'FLAGSOU2',iisou1+1,ilast1, &
                                                iarea(n1,iisou1+1),iarea2,n2
                                                !--fill source array
                                                do isoumax=1,nsisoumax
                                                    if(sisou(iarea2,isoumax) == n2)then
                                                        sisou(iarea2,isoumax)=n1
                                                        countsou(iarea2,isoumax)=iarea(n1,iisou1+1)/10000
                                                        if(n1 < 1000)write(*,*)'SOUGATH2',n1,n2,iisou1,isou2, &
                                                        iarea(n1,iisou1+1),countsou(iarea2,isoumax),isoumax
                                            !            cycle
                                                    endif
                                                enddo
                                            endif
                                        30 enddo

                            !            do isou2=1,imaxsou
                            !                iarea(n2,isou2)=0
                            !            enddo
                            !           if(nnsp.eq.1.and.iivariant.eq.1)write(*,*)'TEST3',dist,nsivariant(variant1,nnsp)

                                    else
                                        goto 125
                                    endif
                        !          endif
                                endif
                            enddo
                        enddo
                    enddo
                enddo
125 continue
                if(ngath(iivariant,nnsp) > 0)then
                    write(*,*)'GATHERED',ir,nnsp,iivariant,ngath(iivariant,nnsp),nsivariant(iivariant,nnsp)
                    gathall(iivariant,nnsp)=gathall(iivariant,nnsp)+ngath(iivariant,nnsp)
                endif
            12 enddo
        10 enddo
!        CALL PRXY('NSILOC',TIME,ansiloc(1,1),IM,1,JM,1,1.E+1)
    5 enddo

    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            if(gathall(i,nsp) > 0)then
                write(*,*)'GATHERED-ALL',nsp,i,gathall(i,nsp),nsivariantall(i,nsp)
            endif
        enddo
    enddo

!    open(34,file='sourcesNew.bin', form='unformatted')
!    do isou=2,nsoumax
!        if(icountsou(isou).gt.0)then
    !        write(*,*)'iSOU',isou,icountsou(isou),countsou(isou,icountsou(isou)),sisou(isou,icountsou(isou))
    !        write(34)icountsou(isou)
    !        write(34)(countsou(isou,ic),ic=1,icountsou(isou))
    !        write(34)(sisou(isou,ic),ic=1,icountsou(isou))
    !    endif
!    enddo
!    close(34)
    return
end subroutine gathersiPlastic


