subroutine INTERP_SIGMA(uloc,vloc,i,j,im,jm,km,dx,dy,zz,u,v,h,xp,yp,zp)
!! This routine provides local horizontal velocities from 3d arrays by linear interpolation.
!! Arrays are provided from POM and are in sigma coord.
!! 
!! @details This subroutine interpolates horizontal velocities (u,v) from the 3D
!! sigma-coordinate grid to a specific particle position. It performs bilinear
!! interpolation in both horizontal and vertical directions using sigma levels.
!!
!! @param[out] uloc Interpolated u-velocity at particle position
!! @param[out] vloc Interpolated v-velocity at particle position
!! @param[in] i,j Grid indices of particle location
!! @param[in] im,jm,km Grid dimensions
!! @param[in] dx,dy Grid spacing
!! @param[in] zz Sigma level depths (km)
!! @param[in] u,v 3D velocity arrays (im,jm,km)
!! @param[in] h Bathymetry array (im,jm)
!! @param[in] xp,yp Particle coordinates in grid space
!! @param[in] zp Particle depth (positive downward)
!!
!! The interpolation process:
!! 1. Checks if particle is within water column
!! 2. Finds u-velocity at left and right grid points at particle depth
!! 3. Finds v-velocity at bottom and top grid points at particle depth
!! 4. Performs bilinear interpolation to particle position
!!
!! Sigma coordinate handling:
!! - Uses sigma levels (zz) scaled by local depth (h)
!! - Linear interpolation between sigma levels
!! - Handles surface and bottom boundary conditions
!!
!! @note This subroutine is critical for accurate particle advection
!! @see INTERP_SIGMAav for depth-averaged interpolation

    real :: u(im, jm, km), v(im, jm, km), h(im, jm)
    real :: zz(km)

    if(abs(zp) > h(i, j)) then
        uloc = 0.
        vloc = 0.
        return
    end if

!    print *, 'zp',zp
!    print *, zz

!   find u at left side
    hm = 0.5 * (h(i, j) + h(i-1, j))

!   if particle is in the first half box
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

!   find u at right side
    hm = 0.5 * (h(i, j) + h(i+1, j))

!   if particle is in the first half box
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

!   find v at down side
    hm = 0.5 * (h(i, j) + h(i, j-1))

!   if particle is in the first half box
    if(zp > zz(1) * hm) then
        vd = v(i, j, 1)
!        print *, 'first half ', vd
        go to 30
    end if
    do k = 2, km
        if(zp <= zz(k-1) * hm .AND. zp > zz(k) * hm) then
            v1 = v(i, j, k-1)
            v2 = v(i, j, k)
            vd = v2 + (v1 - v2) * (zp - zz(k) * hm) / (zz(k-1) * hm - zz(k) * hm)
!            print *, i, j, k, v(i, j, k), v(i, j, k-1)
!            print *, 'vd',  k, v1, v2, vd, zz(k-1)*hm, zz(k)*hm
            go to 30
        end if
    end do
30 continue

!   find v at upper side
    hm = 0.5 * (h(i, j) + h(i, j+1))

!   if particle is in the first half box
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
!! This routine provides local horizontal velocities from 3d arrays by linear interpolation.
!! Arrays are provided from POM and are in sigma coord.
!! 
!! @details This subroutine performs depth-averaged interpolation of horizontal
!! velocities (u,v) from the 3D sigma-coordinate grid. It averages velocities
!! over a specified depth range and then interpolates to particle position.
!!
!! @param[out] uloc Depth-averaged interpolated u-velocity at particle position
!! @param[out] vloc Depth-averaged interpolated v-velocity at particle position
!! @param[in] i,j Grid indices of particle location
!! @param[in] im,jm,km Grid dimensions
!! @param[in] dx,dy Grid spacing
!! @param[in] z Sigma level depths (km)
!! @param[in] u,v 3D velocity arrays (im,jm,km)
!! @param[in] h Bathymetry array (im,jm)
!! @param[in] xp,yp Particle coordinates in grid space
!! @param[in] zp1,zp2 Upper and lower depth bounds for averaging
!!
!! The depth-averaging process:
!! 1. Identifies sigma levels within the specified depth range
!! 2. Calculates layer thicknesses (dz) for each level
!! 3. Averages u-velocities at left and right grid points
!! 4. Averages v-velocities at bottom and top grid points
!! 5. Performs bilinear interpolation to particle position
!!
!! Key differences from INTERP_SIGMA:
!! - Averages over depth range instead of single depth
!! - Uses layer thickness weighting for averaging
!! - Suitable for particles with vertical extent or mixed layer dynamics
!!
!! @note This subroutine is useful for depth-averaged particle tracking
!! @see INTERP_SIGMA for single-depth interpolation

    real :: u(im, jm, km), v(im, jm, km), h(im, jm)
    real :: z(km),dz,ztot,zp1,zp2

! dim
!      if(abs(zp) .gt. h(i, j)) then
!         uloc = 0.
!         vloc = 0.
!         return
!      end if

!      print *, 'zp',zp
!      print *, z


!   find u at left and right side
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
!      write(*,*) 'ul', ul,ur,ztot


!     find v at up and down side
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

