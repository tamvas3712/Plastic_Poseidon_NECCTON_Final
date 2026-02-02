!    ECOLOGY....
!**********************************************************************
!    ecooutput.h
!               INCLUDED IN: output.f
!**********************************************************************
!! Ecological Output Variables and CO2 Parameters.
!!
!! @details This header file defines arrays for storing ecological
!! model output variables and CO2-related parameters. It includes
!! both 1D arrays for individual components and 2D/3D arrays for
!! hydrodynamic variables.
!!
!! Ecological variables (1D arrays):
!! - Nutrients: n1pmm (phosphate), n3nmm (nitrate), n4nmm (ammonia), n5smm (silicate)
!! - Phytoplankton: p1cmm, p2cmm, p3cmm, p4cmm (different size classes)
!! - Zooplankton: z4cmm, z5cmm, z6cmm (different trophic levels)
!! - Bacteria: b1cmm
!! - Organic matter: r1cmm, r6cmm (refractory and labile)
!! - Chlorophyll: chlmm
!! - Oxygen: o2omm
!! - Net primary production: netppmm
!!
!! CO2 and carbonate system:
!! - Total alkalinity: totamm
!! - pH: phxmm
!! - Carbonate species: carbamm, bicarbmm, Carbmm
!! - CO2 partial pressure: pco2wmm
!! - CO2 concentration: cco2mm
!! - Air-sea CO2 flux: fairmm
!!
!! Hydrodynamic variables (2D/3D arrays):
!! - Sea surface height: elemm
!! - Temperature and salinity: tmm, smm
!! - Current velocities: umm, vmm
!! - Vertical diffusivity: akhmm
!!
!! @note Essential for ecological model output processing
!! @see make_monCO2newSeas.f90 for CO2 data processing
    real :: n1pmm(N_COMP), n3nmm(N_COMP), n4nmm(N_COMP), n5smm(N_COMP), &
    p1cmm(N_COMP), p2cmm(N_COMP), p3cmm(N_COMP), z5cmm(N_COMP), &
    z6cmm(N_COMP), b1cmm(N_COMP), r6cmm(N_COMP), r1cmm(N_COMP), &
    p4cmm(N_COMP), z4cmm(N_COMP), chlmm(N_COMP), &
    o2omm(N_COMP), netppmm(N_COMP), prodB1mm(N_COMP), &
    xepsmm(N_COMP), eirmm(N_COMP),o3cmm(N_COMP),o4nmm(N_COMP), &
    totamm(N_COMP) ,phxmm(N_COMP), carbamm(N_COMP),bicarbmm(N_COMP), &
    Carbmm(N_COMP),pco2wmm(N_COMP),cco2mm(N_COMP),fairmm(N_COMP)
    real :: q6pmm(I_COMPb:N_COMP),q1pmm(I_COMPb:N_COMP), &
    q6cmm(I_COMPb:N_COMP),q6nmm(I_COMPb:N_COMP), &
    q6smm(I_COMPb:N_COMP),g2omm(I_COMPb:N_COMP)

    real :: elemm(im,jm),tmm(im,jm,kb),smm(im,jm,kb),akhmm(im,jm,kb), &
    umm(im,jm,kb),vmm(im,jm,kb)

    common / eco_outarr / n1pmm, n3nmm, n4nmm, n5smm, p1cmm, p2cmm, &
    p3cmm, z5cmm, z6cmm, b1cmm, r6cmm, r1cmm, &
    p4cmm, z4cmm, chlmm, o2omm, netppmm,o3cmm,o4nmm, &
    prodB1mm, xepsmm, eirmm,q6pmm,q1pmm, &
    elemm, tmm, smm, akhmm, umm, vmm, &
    totamm, phxmm, carbamm, bicarbmm,Carbmm, pco2wmm, cco2mm,fairmm
                          
