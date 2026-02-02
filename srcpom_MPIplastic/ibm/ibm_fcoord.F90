subroutine FCoord (ip,jp,slon,slat,stepx,stepy,xc,yc,pi,dg)
!! Transform from Cartesian to Geographic and from Geographic to Grid coordinates
!! 
!! @details This subroutine performs a two-step coordinate transformation:
!! first from Cartesian to Geographic coordinates, then from Geographic
!! to Grid coordinates. It combines the functionality of Cart2Geo and
!! Geo2Grid in a single call.
!!
!! @param[out] ip,jp Grid indices (I,J) of particle location
!! @param[in] slon,slat Starting longitude/latitude of grid origin
!! @param[in] stepx,stepy Grid spacing in longitude/latitude
!! @param[in] xc,yc Cartesian coordinates in meters
!! @param[in] pi Mathematical constant π
!! @param[in] dg Distance in meters per degree of latitude
!!
!! The transformation sequence:
!! 1. Cartesian → Geographic: (xc,yc) → (xg,yg)
!!    - Uses Cart2Geo subroutine
!!    - Accounts for Earth's curvature
!! 2. Geographic → Grid: (xg,yg) → (ip,jp)
!!    - Uses Geo2Grid subroutine
!!    - Converts to model grid indices
!!
!! Applications:
!! - Converting particle positions from Cartesian space to grid indices
!! - Interface between different coordinate systems
!! - Particle localization in model grid
!!
!! @note This subroutine combines Cart2Geo and Geo2Grid functionality
!! @see ibm_c2g.F90 for Cartesian to geographic conversion
!! @see ibm_g2gr.F90 for geographic to grid conversion
    real :: slon, slat, step, xc, yk, xg, yg

!      print *,'FCoord(Cart): xc,yc=',xc,yc

! Transform from Cartesian to Geographic coordinates
    call Cart2Geo (xg, yg, slon, slat, xc, yc, pi, dg)
!      print *,'Fcoord(Geo): xg,yg=',xg,yg

!     Transform from Geographic to Grid coordinates
    call Geo2Grid (ip,jp,slon,slat,stepx,stepy,xg,yg)
!      print *,'Fcoord(Grid): ip,jp=',ip,jp

    return
end subroutine FCoord
