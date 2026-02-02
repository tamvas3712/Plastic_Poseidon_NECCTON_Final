subroutine Geo2Cart (xc, yc, slon, slat, xg, yg, pi, dg)
!! Converts Geographic coordinates to Cartesian (in meters)
!! 
!! @details This subroutine converts geographic coordinates (longitude, latitude)
!! to Cartesian coordinates in meters. It accounts for the Earth's curvature
!! and uses a local tangent plane approximation.
!!
!! @param[out] xc,yc Cartesian coordinates in meters
!! @param[in] slon,slat Starting longitude/latitude of local coordinate system
!! @param[in] xg,yg Geographic coordinates (longitude, latitude)
!! @param[in] pi Mathematical constant π
!! @param[in] dg Distance in meters per degree of latitude
!!
!! The transformation:
!! - yc = (yg - slat) * dg
!! - xc = (xg - slon) * (dg * cos(aa))
!! where aa = π * yg / 180 (latitude in radians)
!!
!! Coordinate system:
!! - Uses local tangent plane approximation
!! - Accounts for latitude-dependent longitude spacing
!! - Assumes spherical Earth geometry
!! - dg represents meters per degree at the equator
!!
!! @note This subroutine is used for accurate distance calculations
!! @see ibm_c2g.F90 for Cartesian to geographic conversion
    real :: xc, yc          !Output fields: Cartesian coordinates
    real :: slon, slat      !Starting Lon/Lat grid coordinates
    real :: xg, yg          !Geographic coordinates
    real :: aa, pi, dg      !work field aa, pi=3.14..., dg=1degree in meters

    yc = (yg - slat) * dg
    aa = pi * yg / 180.
    xc = (xg - slon) * (dg*cos(aa))

!      print *,'Cartesian coordinates=',xc, yc,slon, slat, xg, yg

    return
end subroutine Geo2Cart
