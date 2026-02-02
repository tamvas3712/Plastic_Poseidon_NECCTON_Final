subroutine vertical_val(floc,i,j,im,jm,km,zz,f_sig,h,zp)
!! ===================================================================
!! VERTICAL INTERPOLATION FOR 3D FIELDS
!! ===================================================================
!! This subroutine performs linear interpolation to extract values
!! from 3D sigma-coordinate fields at a specific depth.
!!
!! The routine:
!! 1. Handles sigma-coordinate interpolation for POM fields
!! 2. Performs linear interpolation between vertical levels
!! 3. Handles boundary conditions (surface and bottom)
!! 4. Returns interpolated values at particle depth
!!
!! Used extensively in Lagrangian particle tracking to get:
!! - Current velocities at particle depth
!! - Temperature and salinity for density calculations
!! - Turbulent mixing coefficients
!! - Bacterial concentrations for biofouling
!!
!! @note Essential for 3D particle tracking in sigma coordinates
!! @see lagr_move, lagr_moveFrag
!! @param floc - Output interpolated value
!! @param i - Grid index i
!! @param j - Grid index j
!! @param im - Number of grid points in x-direction
!! @param jm - Number of grid points in y-direction
!! @param km - Number of vertical levels
!! @param zz - Sigma coordinate levels (km)
!! @param f_sig - 3D field in sigma coordinates (im,jm,km)
!! @param h - Water depth field (im,jm)
!! @param zp - Particle depth (negative, in meters)
!! @return None - updates floc with interpolated value

    real :: f_sig(im, jm, km), h(im, jm)
    real :: zz(km)

!! Handle particles below bottom or above surface
    if(abs(zp) > h(i, j)) then
        floc = f_sig(i, j, km)
        return
    end if

!! Handle particles in the surface layer (first half box)
    if(zp > zz(1) * h(i, j)) then
        floc = f_sig(i, j, 1)
        go to 10
    end if

!! Linear interpolation between vertical levels
    do k = 2, km
        if(zp <= zz(k-1) * h(i, j) .AND. &
        zp > zz(k) * h(i, j)) then
            f1 = f_sig(i, j, k-1)
            f2 = f_sig(i, j, k)
            floc = f2 + (f1 - f2) * (zp - zz(k) * h(i, j)) / &
            (zz(k-1) * h(i, j) - zz(k) * h(i, j))
            go to 10
        end if
    end do
10 continue

    return
end subroutine vertical_val
