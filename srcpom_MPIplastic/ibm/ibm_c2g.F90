subroutine Cart2Geo (xg, yg, slon, slat, xc, yc, pi, dg)
!! Converts Cartesian coordinates to Geographic coordinates
!! 
!! @details This subroutine converts Cartesian coordinates in meters to
!! geographic coordinates (longitude, latitude). It is the inverse of
!! the Geo2Cart transformation and accounts for Earth's curvature.
!!
!! @param[out] xg,yg Geographic coordinates (longitude, latitude)
!! @param[in] slon,slat Starting longitude/latitude of local coordinate system
!! @param[in] xc,yc Cartesian coordinates in meters
!! @param[in] pi Mathematical constant π
!! @param[in] dg Distance in meters per degree of latitude
!!
!! The transformation:
!! - yg = slat + (yc / dg)
!! - xg = slon + (xc / (dg * cos(aa)))
!! where aa = π * yg / 180 (latitude in radians)
!!
!! Coordinate system:
!! - Inverse of Geo2Cart transformation
!! - Uses local tangent plane approximation
!! - Accounts for latitude-dependent longitude spacing
!! - Assumes spherical Earth geometry
!!
!! Applications:
!! - Converting particle positions back to geographic coordinates
!! - Output and visualization of particle trajectories
!! - Interface with geographic data systems
!!
!! @note This subroutine is the inverse of Geo2Cart
!! @see ibm_g2c.F90 for geographic to Cartesian conversion
    real :: yg, xg          !Output fields: Geographic coordinates
    real :: slon, slat      !Starting Lon/Lat grid coordinates
    real :: xc, yc          !Cartesian coordinates
    real :: aa, pi, dg      !work field aa, pi=3.14..., dg=1degree in meters

    yg = slat + (yc / dg)
    aa = pi * yg / 180.
    xg = slon + (xc / (dg * cos(aa)))
!      print *, 'Geographic coordinates=', xg, yg

    return
end subroutine Cart2Geo
