!**********************************************************************
! fsm3d.h - last change: 10/04/97 (ank)
!        INCLUDED IN: fsm3d.f, output.f, sig2car.f, pom2grads.f
!**********************************************************************
!! 3D Land-Sea Mask and Standard Depth Definitions.
!!
!! @details This header file defines the 3D land-sea mask and
!! standard depth levels used for output visualization and
!! coordinate transformations in the POSEIDON model.
!!
!! Standard depth levels (klev = 25):
!! - Surface to 2000m in 25 predefined levels
!! - Optimized for Mediterranean Sea bathymetry
!! - Used for sigma to Cartesian coordinate conversion
!!
!! Variables:
!! - klev: Number of standard depth levels (25)
!! - dpt: Array of standard depths in meters
!! - fsm3d: 3D land-sea mask for output processing
!!
!! Depth levels (meters):
!! 0, 5, 10, 15, 20, 25, 30, 35, 40, 50, 80, 100, 120, 160, 200,
!! 240, 280, 340, 420, 500, 620, 850, 1250, 1750, 2000
!!
!! @note Essential for output visualization and coordinate conversion
!! @see sig2car.f90 for sigma to Cartesian conversion
    integer :: klev
    parameter (klev = 25)
    real :: dpt(klev)

    real :: fsm3d
    common / fsm3d_out / fsm3d(im,jm,klev)

!     Standard depths for output
!     --------------------------
    data dpt / 0., 5., 10., 15., 20., 25., 30., 35., 40., &
    50., 80., 100., 120., 160., 200., 240., 280., &
    340., 420., 500., 620., 850., 1250., 1750., 2000. /


