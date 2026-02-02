module ibm_common_subroutines
!! Common subroutines for Individual-Based Model (IBM) particle tracking
!! 
!! @details This module contains specialized subroutines for Lagrangian particle
!! tracking in the plastic pollution simulation, including:
!! - Beach interaction and retention time calculations
!! - Coordinate transformations (Cartesian, Geographic, Grid)
!! - Particle boundary handling and reflection
!! - Velocity interpolation in sigma coordinates
!! - Particle initialization and management
!!
!! Key subroutines include:
!! - beaching: Calculate beach retention time and reflection direction
!! - Cart2Geo/Geo2Cart: Coordinate system conversions
!! - Geo2Grid: Geographic to grid coordinate transformation
!! - goback: Handle particle return from beach to sea
!! - INTERP_SIGMA: Interpolate velocities to particle positions
!! - initfish: Initialize Super Individuals (SIs)
!! - init_lagr: Initialize Lagrangian particles
!! - StartNew: Create new particles from sources
!! - totfish: Count and manage particle populations
!!
!! @note This module is essential for all IBM particle tracking operations
!! @see poseidon_common_subroutines.f90 for general utilities
!write "use ibm_common_subroutines" where you need these subroutines
!Implicit NONE
contains


subroutine beaching(rbt, ref, in, jn, bc, lbc, im, jm)
!! This routine provides the retention time to the beach
!! and a reflection flag which defines the way that the
!! particle has to go back to the sea (the direction it came from originally).
!! 
!! @details Calculates beach retention time and reflection direction for particles
!! that have beached. Uses exponential distribution for retention time modeling.
!!
!! @param[out] rbt Beach retention time in hours
!! @param[out] ref Reflection flag indicating return direction
!! @param[in] in Grid I index of particle location
!! @param[in] jn Grid J index of particle location
!! @param[in] bc Beach retention rate array (im,jm)
!! @param[in] lbc Beach reflection direction array (im,jm)
!! @param[in] im Number of grid points in I direction
!! @param[in] jm Number of grid points in J direction
!!
!! The retention time follows an exponential distribution with parameter
!! bc(in,jn). The reflection flag (ref) indicates the direction the particle
!! should take when returning to sea, based on the local beach configuration.
    integer :: ref, lbc(im, jm)
    real ::    bc(im, jm), rbt
    double precision :: ro

!   find retention time to the beach
!   assume that the particle remaining to
!   the beach follows an exponentional
!   distribution.
    ro = rand(0)
    ok = -alog(0.5) / bc(in, jn)
    do 10 j = 1, 100
        if(ro > exp(-ok * j)) then
            rbt = float(j)
            go to 20
        end if
    10 enddo
20 continue

!   assign a reflection flag according to the way a particle hits the beach
    ref = lbc(in, jn)
    if(lbc(in, jn) <= 0) then
        print *, 'error in ref value occured (not beached)'
    endif
    return
end subroutine beaching





subroutine Cart2Geo(xg, yg, slon, slat, xc, yc, pi, dg)
!! Converts the Cartesian coordinates to Geographic coordinates.
    real :: yg, xg          !Output fields: Geographic coordinates
    real :: slon, slat      !Starting Lon/Lat grid coordinates
    real :: xc, yc          !Cartesian coordinates
    real :: aa, pi, dg      !work field aa, pi=3.14..., dg=1degree in meters
    yg = slat + (yc / dg)
    aa = pi * yg / 180.
    xg = slon + (xc / (dg * cos(aa)))
!    print *, 'Geographic coordinates=', xg, yg
    return
end subroutine Cart2Geo





subroutine FCoord(ip,jp,slon,slat,stepx,stepy,xc,yc,pi,dg)
    real :: slon, slat, step, xc, yk, xg, yg
!    print *,'FCoord(Cart): xc,yc=',xc,yc

!   Transform from Cartesian to Geographic coordinates
    call Cart2Geo(xg, yg, slon, slat, xc, yc, pi, dg)
!    print *,'Fcoord(Geo): xg,yg=',xg,yg

!   Transform from Geographic to Grid coordinates
    call Geo2Grid(ip,jp,slon,slat,stepx,stepy,xg,yg)
!    print *,'Fcoord(Grid): ip,jp=',ip,jp
    return
end subroutine FCoord





subroutine Geo2Cart(xc, yc, slon, slat, xg, yg, pi, dg)
!! Converts Geographic coordinates to Cartesian (in meters)
    real :: xc, yc          !Output fields: Cartesian coordinates
    real :: slon, slat      !Starting Lon/Lat grid coordinates
    real :: xg, yg          !Geographic coordinates
    real :: aa, pi, dg      !work field aa, pi=3.14..., dg=1degree in meters

    yc = (yg - slat) * dg
    aa = pi * yg / 180.
    xc = (xg - slon) * (dg*cos(aa))
!    print *,'Cartesian coordinates=',xc, yc,slon, slat, xg, yg
    return
end subroutine Geo2Cart




   
subroutine Geo2Grid(ip,jp,slon,slat,stepx,stepy,xg,yg)
!! Geospatial coordinates to grid coordinates transformation.
    integer :: ip, jp       !Output fields: Particle Grid coordinates
    real ::    slon, slat   !Starting grid Geographic coordinates
    real ::    stepx, stepy !Model grid step
    real ::    xg, yg       !Particle Geographic coordinates

!---Transform from Geographic to Grid coordinates
    ip = int((xg-slon)/stepx)+1
    jp = int((yg-slat)/stepy)+1
!    print *,'Grid coordinates=', ip, jp
    return
end subroutine Geo2Grid





subroutine  goback(rbt,ref,xn,yn,xo,yo,dt,io,jo,im,jm,km,dx,dy,zz_os,u_os,v_os,h)
!! In case a particle is on the beach
!! Find remaining beaching time (rbt)
!! and if it has to go back to the sea
!! assign new coordinates taking into
!! account the way of beaching (ref).
!! Index -2 belongs to boxes outside of the field       (escaped)
!! Index -1 belongs to bottom boxes                     (bottom)
!! Index 0 belongs to water boxes without land contact  (water)
!! Index 1 belongs to land boxes without water contact. (land)
!! Index 2 to land boxes with water contact             (||)
!! to the left or to the  right.
!! Index 3 to land boxes with water contact             (=)
!! to the or to the bottom.
!! Index 4 to land boxes with more than one             (|_)
!! water box contact

    integer :: ref
    real :: u_os(im, jm, km), v_os(im, jm, km), h(im, jm)
    real :: zz_os(km)

    rbt = rbt - dt / 3600
!    write(*,*)'TEST REF',ref,rbt

    if(rbt <= 0) then
        call  INTERP_SIGMA(uloc, vloc, io, jo, im, jm, km, dx, dy, &
        zz_os, u_os, v_os, h, xo, yo, 0.)
!        print *, 'IO, JO', io, jo, ' ** REF', ref
        if(ref == 1) then
            xn = xo
            yn = yo
            rbt = 0.
            ref = 0
        else if(ref == 2) then
            xn = xo
            yn = yo + vloc * dt
            rbt = 0.
            ref = 0
        else if(ref == 3) then
            xn = xo + uloc * dt
            yn = yo
            rbt = 0.
            ref = 0
!            print *, 'IO, JO', io, jo, yn,yo,xn,xo
        else if(ref == 4) then
            difx = abs(xn -xo)
            dify = abs(yn -yo)
            if(difx >= dify) then
                xn = xo + uloc * dt
                yn = yo
                rbt = 0.
                ref = 0
            else
                xn = xo
                yn = yo + vloc * dt
                rbt = 0.
                ref = 0
            endif
        else if(ref == 77) then
            xn = xo
            yn = yo
            rbt = 0.
            ref = 0
        else
            print *, 'error in beaching bad flag ref'
        end if
    end if
    return
end subroutine 





subroutine INTERP_SIGMA(uloc,vloc,i,j,im,jm,km,dx,dy,zz,u,v,h,xp,yp,zp)
!! This routine provides local horizontal velocities
!! from 3d arrays by linear interpolation.
!! Arrays are provided from POM and are in sigma coordinates.

    real :: u(im, jm, km), v(im, jm, km), h(im, jm)
    real :: zz(km)

    if(abs(zp) > h(i, j)) then
        uloc = 0.
        vloc = 0.
        return
    end if

!    print *, 'zp',zp
!    print *, zz

!---find u at left side
    hm = 0.5 * (h(i, j) + h(i-1, j))

!---if particle is in the first half box
    if(zp > zz(1) * hm) then
        ul = u(i, j, 1)
    !         print *, 'first half ', ul
        go to 10
    end if

    do k = 2, km
        if(zp <= zz(k-1) * hm .AND. &
        zp > zz(k) * hm) then
            u1 = u(i, j, k-1)
            u2 = u(i, j, k)
            ul = u2 + (u1 - u2) * (zp - zz(k) * hm) / &
            (zz(k-1) * hm - zz(k) * hm)
!            print *, i, j, k, u(i, j, k), u(i, j, k-1)
!            print *, 'ul',  k, u1, u2, ul, zz(k-1)*hm, zz(k)*hm
            go to 10
        end if
    end do
10 continue

!---find u at right side
    hm = 0.5 * (h(i, j) + h(i+1, j))

!---if particle is in the first half box
    if(zp > zz(1) * hm) then
        ur = u(i+1, j, 1)
!        print *, 'first half ', ur
        go to 20
    end if

    do k = 2, km
        if(zp <= zz(k-1) * hm .AND. &
        zp > zz(k) * hm) then
            u1 = u(i+1, j, k-1)
            u2 = u(i+1, j, k)
            ur = u2 + (u1 - u2) * (zp - zz(k) * hm) / &
            (zz(k-1) * hm - zz(k) * hm)
!            print*, 'sig',  k, u1, u2, ur, zz(k-1)*hm, zz(k)*hm
            go to 20
        end if
    end do
20 continue

!---find v at down side
    hm = 0.5 * (h(i, j) + h(i, j-1))

!---if particle is in the first half box
    if(zp > zz(1) * hm) then
        vd = v(i, j, 1)
!        print *, 'first half ', vd
        go to 30
    end if

    do k = 2, km
        if(zp <= zz(k-1) * hm .AND. &
        zp > zz(k) * hm) then
            v1 = v(i, j, k-1)
            v2 = v(i, j, k)
            vd = v2 + (v1 - v2) * (zp - zz(k) * hm) / &
            (zz(k-1) * hm - zz(k) * hm)
!            print *, i, j, k, v(i, j, k), v(i, j, k-1)
!            print *, 'vd',  k, v1, v2, vd, zz(k-1)*hm, zz(k)*hm
            go to 30
        end if
    end do
30 continue

!---find v at upper side
    hm = 0.5 * (h(i, j) + h(i, j+1))

!---if particle is in the first half box
    if(zp > zz(1) * hm) then
        vu = v(i, j+1, 1)
!        print *, 'first half ', vd
        go to 40
    end if

    do k = 2, km
        if(zp <= zz(k-1) * hm .AND. &
        zp > zz(k) * hm) then
            v1 = v(i, j+1, k-1)
            v2 = v(i, j+1, k)
            vu = v2 + (v1 - v2) * (zp - zz(k) * hm) / &
            (zz(k-1) * hm - zz(k) * hm)
!            print *, 'vu',  k, v1, v2, vu, zz(k-1)*hm, zz(k)*hm
            go to 40
        end if
    end do
40 continue

    uloc = ul + (ur - ul) * (xp - (i - 1) * dx) / dx
    vloc = vd + (vu - vd) * (yp - (j - 1) * dy) / dy
!    print *, 'uloc, vloc, xp, yp, i, j', uloc, vloc, xp, yp, i, j
    return
end subroutine INTERP_SIGMA










subroutine INTERP_SIGMAav(uloc,vloc,i,j,im,jm,km,dx,dy,z,u,v,h,xp,yp,zp1,zp2)
!! This routine provides local horizontal velocities
!! from 3d arrays by linear interpolation.
!! Arrays are provided from POM and are in sigma coord.

    real :: u(im, jm, km), v(im, jm, km), h(im, jm)
    real :: z(km),dz,ztot,zp1,zp2

!---dim
!    if(abs(zp) .gt. h(i, j)) then
!        uloc = 0.
!        vloc = 0.
!        return
!    end if

!    print *, 'zp',zp
!    print *, z

!---find u at left and right side
    hm = 0.5*(h(i, j)+h(i+1,j))

    ztot=0.
    do k = 1, km
        if(ztot <= zp2 .AND. ztot >= zp1 )then
            if(k /= km)then
                dz=(z(k)-z(k+1))*hm
            else
                dz=(z(km-1)-z(km))*hm
            endif
            u1 = u(i, j, k)
            u2 = u(i+1, j, k)
            ul = ul+ u1 * dz
            ur = ur+ u2 * dz
            ztot=ztot+ dz
!            print *, i, j, k, u(i, j, k), u(i, j, k-1)
!            write(*,*) 'sigmaverage',  k, u1, u2, dz,ul
        end if
    end do

    ul = ul/ztot
    ur = ur/ztot
!    write(*,*) 'ul', ul,ur,ztot
!---find v at up and down side
    hm = 0.5 * (h(i, j) + h(i, j-1))

    ztot=0.
    do k = 1, km
        if(ztot <= zp2 .AND. ztot >= zp1 )then
            if(k /= km)then
                dz=(z(k)-z(k+1))*hm
            else
                dz=(z(km-1)-z(km))*hm
            endif
            v1 = v(i, j, k)
            v2 = v(i, j-1, k)
            vu = vu+ v1 * dz
            vd = vd+ v2 * dz
            ztot=ztot+ dz
        end if
    end do

    vd = vd/ztot
    vu = vu/ztot

    uloc = ul + (ur - ul) * (xp - (i - 1) * dx) / dx
    vloc = vd + (vu - vd) * (yp - (j - 1) * dy) / dy
!    print *, 'uloc', uloc, vloc, xp, yp, i, j
    return
end subroutine INTERP_SIGMAav




!-- gt (c) 27/01/00
subroutine land_bc(lbc, h, im, jm, land_val)
!! This subroutine sets coastal
!! boundary indices for particle reflections
!! It is assumed that
!! index -2 belongs to boxes outside of the field       (escaped)
!! index -1 belongs to bottom boxes                     (bottom)
!! index 0 belongs to water boxes without land contact  (water)
!! index 1 belongs to land boxes without water contact  (land)
!! Index 2 to land boxes with water contact             (||)
!! to the left or to the  right
!! Index 3 to land boxes with water contact             (=)
!! to the or to the bottom.
!! Index 4 to land boxes with more than                 (|_)
!! a water box contact

    real ::    h(im, jm), land_val
    integer :: lbc(im, jm), iwork(im, jm)

    do j = 1, jm
        do i = 1,im
            iwork(i, j) = 0
            lbc(i, j) = 0
        end do
    end do

    do 10 j = 1, jm
        do 15 i = 1, im
            if(h(i, j) <= land_val) then
                iwork(i, j) = 1
            else
                iwork(i, j) = 0
            end if
        15 END DO
    10 END DO

    do 20 j = 2, jm - 1
        do 25 i = 2, im - 1
            ic = iwork(i, j)
            iu = iwork(i, j+1)
            id = iwork(i, j-1)
            il = iwork(i-1, j)
            ir = iwork(i+1, j)
            if(ic == 1) then
            !---for left and right
                if(ir == 0 ) then
                    lbc(i, j) = 2
                    goto 30
                end if
                if(il == 0) then
                    lbc(i, j) = 2
                    goto 30
                end if
            !---for top and bottom
                if(iu == 0) then
                    lbc(i, j) = 3
                    goto 30
                end if
                if(id == 0) then
                    lbc(i, j) = 3
                    goto 30
                end if
30 continue
            !---for land boxes adjacent with two water boxes making a corner
                if(ir == 0 .AND. iu == 0) then
                    lbc(i, j) = 4
                    goto 25
                end if
                if(ir == 0 .AND. id == 0) then
                    lbc(i, j) = 4
                    goto 25
                end if
                if(il == 0 .AND. iu == 0) then
                    lbc(i, j) = 4
                    goto 25
                end if
                if(il == 0 .AND. id == 0) then
                    lbc(i, j) = 4
                    goto 25
                end if
            end if
        25 END DO
    20 END DO

!---consider the limits
    do j = 1, jm
    !---left
        if(iwork(1, j) == 1) then
            if(iwork(2, j) == 0) lbc(1, j) = 2
            if(iwork(2, j) == 0 .AND. iwork(1, j+1) == 0) &
            lbc(1, j) = 4
            if(iwork(2, j) == 0 .AND. iwork(1, j-1) == 0) &
            lbc(1, j) = 4
        end if
    !---right
        if(iwork(im, j) == 1) then
            if(iwork(im-1, j) == 0) lbc(im, j) = 2
            if(iwork(im-1, j) == 0 .AND. iwork(im, j+1) == 0) &
            lbc(im, j) = 4
            if(iwork(im-1, j) == 0 .AND. iwork(im, j-1) == 0) &
            lbc(im, j) = 4
        end if
    end do

    do i = 1, im
    !---bottom
        if(iwork(i, 1) == 1) then
            if(iwork(i, 2) == 0) lbc(i, 1) = 3
            if(iwork(i, 2) == 0 .AND. iwork(i+1, 1) == 0) &
            lbc(i, 1) = 4
            if(iwork(i, 2) == 0 .AND. iwork(i-1, 1) == 0) &
            lbc(i, 1) = 4
        end if
    !---top
        if(iwork(i, jm) == 1) then
            if(iwork(i, jm-1) == 0) lbc(i, jm) = 3
            if(iwork(i, jm-1) == 0 .AND. iwork(i+1, jm) == 0) &
            lbc(i, jm) = 4
            if(iwork(i, jm-1) == 0 .AND. iwork(i-1, jm) == 0) &
            lbc(i, jm) = 4
        end if
    end do

    do j = 1, jm
        do i = 1,im
            if(lbc(i, j) == 0) lbc(i, j) = iwork(i, j)
        end do
    end do

    return
end subroutine land_bc







end module ibm_common_subroutines
