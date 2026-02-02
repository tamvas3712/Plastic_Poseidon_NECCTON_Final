!! Grid Definitions for MED10 and MED20 Models.
!!
!! @details This header file defines grid parameters and common blocks
!! for both the fine (MED10) and coarse (MED20) resolution models.
!! It provides the grid dimensions and coordinate arrays needed for
!! interpolation between different resolution grids.
!!
!! Grid specifications:
!! - MED20 (coarse): 872x317x25 levels
!! - MED10 (fine): 431x156x25 levels
!! - kmat: Additional parameter (5)
!! - kl: Additional parameter (105)
!!
!! Common blocks:
!! - FINE: MED10 grid variables (h, alon, alat, dx, dy, fsm, z, zz, dz, dzz)
!! - COARSE: MED20 grid variables (h2, alon2, alat2, dx2, dy2, fsm2, z2, zz2, dz2, dzz2)
!!
!! Variables in each grid:
!! - h: Bathymetry (meters)
!! - alon, alat: Longitude and latitude coordinates
!! - dx, dy: Grid spacing in x and y directions
!! - fsm: Land-sea mask (1=ocean, 0=land)
!! - z, zz: Sigma coordinate levels
!! - dz, dzz: Sigma coordinate spacing
!!
!! @note Essential for grid interpolation and multi-resolution modeling
!! @see make_bac_initMED10fromMED20new.f90 for grid interpolation
    parameter(im2=872,jm2=317,kb2=25, &
    im=431,jm=156,kb=25, &
    kmat=5,kl=105)

    COMMON/FINE/h(im,jm),alon(im,jm),alat(im,jm), &
    dx(im,jm),dy(im,jm),fsm(im,jm),dum(im,jm),dvm(im,jm), &
    z(kb),zz(kb),dz(kb),dzz(kb)

    COMMON/COARSE/h2(im2,jm2),alon2(im2,jm2),alat2(im2,jm2), &
    dx2(im2,jm2),dy2(im2,jm2),fsm2(im2,jm2),dum2(im2,jm2), &
    dvm2(im2,jm2), &
    z2(kb2),zz2(kb2),dz2(kb2),dzz2(kb2)


