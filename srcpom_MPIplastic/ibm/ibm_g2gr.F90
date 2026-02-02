subroutine Geo2Grid (ip,jp,slon,slat,stepx,stepy,xg,yg)
!! Transform from Geographic to Grid coordinates
!! 
!! @details This subroutine converts geographic coordinates (longitude, latitude)
!! to model grid indices. It performs a simple linear transformation based on
!! the grid origin and spacing.
!!
!! @param[out] ip,jp Grid indices (I,J) of particle location
!! @param[in] slon,slat Starting longitude/latitude of grid origin
!! @param[in] stepx,stepy Grid spacing in longitude/latitude
!! @param[in] xg,yg Geographic coordinates (longitude, latitude)
!!
!! The transformation:
!! - ip = int((xg-slon)/stepx) + 1
!! - jp = int((yg-slat)/stepy) + 1
!!
!! Grid indexing:
!! - Uses 1-based indexing (Fortran convention)
!! - Assumes regular grid spacing
!! - Handles coordinate system transformations
!!
!! @note This subroutine is used for particle grid localization
!! @see ibm_g2c.F90 for geographic to Cartesian conversion
    integer :: ip, jp       !Output fields: Particle Grid coordinates
    real ::    slon, slat   !Starting grid Geographic coordinates
    real ::    stepx, stepy !Model grid step
    real ::    xg, yg       !Particle Geographic coordinates

!     Transform from Geographic to Grid coordinates
    ip = int((xg-slon)/stepx)+1
    jp = int((yg-slat)/stepy)+1

!      print *,'Grid coordinates=', ip, jp

    return
end subroutine Geo2Grid
