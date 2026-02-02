#ifdef ERSEM

subroutine set_fluxes_to_zero
!!     subroutine to reset the source terms and
!!     fluxes to zero in the model
    implicit none
    include 'sesame.fcm'
    integer :: I,J
!	do J=1,I_state
!          do I=1,n_comp
!            SCCC(I,J)= 0.0
!            WSICCC(I,J)=0.0
!	    WSOCCC(I,J)=0.0
!	    WTICCC(I,J)=0.0
!            SDCCC(I,J)=0.0
!	  enddo
!        enddo

    do i=1, N_COMP
        do j = 1, I_STATE
            srvar(j,i) = 0.0
            wsi(j,i) = 0.0
            wso(j,i) = 0.0
        !            wti(j,i) = 0.0
            sdvar(j,i) = 0.0
        enddo
    enddo

    call zero_flux(M1p)
    call zero_flux(M3n)
    call zero_flux(M4n)
    call zero_flux(M5s)
!	call zero_flux(M11p)
!	call zero_flux(M14n)
!	call zero_flux(M6e)
!	call zero_flux(M24n)
!	call zero_flux(M21p)
!	call zero_flux(m15s)
!	call zero_flux(m25s)
!	call zero_flux(m26e)
!	call zero_flux(m13n)
!	call zero_flux(m23n)


!-----------------------------------------------------
! Definition of other global variables:
!-----------------------------------------------------

!	call zero_flux(ZNn)
! N2-production from the sediments (Not according the rules)
    call zero_flux(SUNQ)
! daylength in hours
    call zero_flux(ESS)
! silt concentration in the water
!	call zero_flux(ETW)
! temperature in the water
!	call zero_flux(BOC1)
! biological oxygen demand
!	call zero_flux(ESAT)
! % OXYGEN SATURATION
    call zero_flux(OSAT)
! Oxygen saturation (mMol/m3)
    call zero_flux(AOU)
! apparent oxygen utilisation (mMol/m3) +ve = utilisation
!	call zero_flux(POC)
! sum of all particulate carbon state variables (mgC/m3)
!	call zero_flux(ZIc)
! sum of all mesozooplankton state variables (mgC/m3)
!	call zero_flux(PIc)
! sum of all phytoplankton states (mgC/m3)
!	call zero_flux(CHL)
! chlorophyll-a concentration (mg/m3)
!	call zero_flux(EIR)
! light in the water (Watt/m2/day)
!	call zero_flux(xEPS)
! vertical extinction (1/m)
    call zero_flux(eiPI)
! correction for light and daylength
    call zero_flux(eiAI)
! benthic light limitation factor
!	call zero_flux(cPIi)
! IrrOPT  in the equation of Steele
!	call zero_flux(EDZ)
! vertical diffusion coeff (m2/s)
!	call zero_flux(EQ2)
! TURBULENT KINETIC ENERGY
!	call zero_flux(EU1)
! HORIZONTAL VELOCITY (EAST)
!	call zero_flux(EV1)
! HORIZONTAL VELOCITY  (NORTH)
!	call zero_flux(EW1)
! Vertical upwelling velocity
!	call zero_flux(EDENS)
! Density of water
!	call zero_flux(elen)
! Mixing length of tke
!	call zero_flux(mld)
! Mixed layer depth
!	call zero_flux(runB1)
!	call zero_flux(GPP)
! gross primary production
!	call zero_flux(BBOD)
! BENTHIC BIOLOGICAL OXYGEN DEMAND
!	call zero_flux(pP1PI)
! proportion of P1 in total P
!	call zero_flux(pP2PI)
! proportion of P2 in total P
!	call zero_flux(pP3PI)
! proportion of P3 in total P
!	call zero_flux(pP4PI)
! proportion of P4 in total P
    call zero_flux(netP1)
! net diatom productivity
    call zero_flux(netP2)
! net flagellate productivity
    call zero_flux(netP3)
! net picoplankton productivity
    call zero_flux(netP4)
! net dinoflagellates productivity
!	call zero_flux(netpp)
! net primary productivity
!	call zero_flux(netb)
! net bacterial productivity
!	call zero_flux(dindip1)
!	call zero_flux(dindip2)
!	call zero_flux(N3nprod)
! otal uptake of N3n by phytoplankton
!	call zero_flux(N4nprod)
! otal uptake of N4n by phytoplankton
!	call zero_flux(fratio)
! ration (N3nprod/(N3nprod+N4nprod)
!	call zero_flux(fzp)
!	call zero_flux(fzn)
!	call zero_flux(fpp)
!	call zero_flux(fpn)
!	call zero_flux(fps)
!	call zero_flux(ppp)
!	call zero_flux(FN1)
!= jm1n1p
!	call zero_flux(FN3)
!= jm3n3n
!	call zero_flux(FN4)
!= jm4n4n
!	call zero_flux(FN5)
!= jm5n5s
!	call zero_flux(DNT)
!= jm13g4n+jm23g
!	call zero_flux(wtn1p)
!	call zero_flux(wtn3n)
!	call zero_flux(wtn4n)
!	call zero_flux(wtn5s)
!	call zero_flux(div)
! store for depth integrated values
!	call zero_flux(dif)
! store for depth integrated fluxes
!	call zero_flux(dip)
! store for depth integrated proportions
!	call zero_flux(tota)
! total alkalinity
!	call zero_flux(pco2w)
! partial pressure co2 in water
!	call zero_flux(zz1)
!	call zero_flux(zz2)
!	call zero_flux(zz3)
!	call zero_flux(zz4)
!	call zero_flux(Balc)
!	call zero_flux(Baln)
!	call zero_flux(Balp)
!	call zero_flux(Bals)
!	call zero_flux(beneps)
!	call zero_flux(wind)
!-----------------------------------------------------
! Definition of budget variables:
!-----------------------------------------------------

! BT = mass benthos in resp. C,N,P,S (mgC/m2 resp. mmol/m2)
!	call zero_flux(BTc)
!	call zero_flux(BTn)
!	call zero_flux(BTp)
!	call zero_flux(BTs)

! PT = mass pelagic in resp. C,N,P,S (mgC/m3 resp. mmol/m3)
!	call zero_flux(PTc)
!	call zero_flux(PTn)
!	call zero_flux(PTp)
!	call zero_flux(PTs)

! BT = total benthic mass in resp. C,N,P (mega tons C resp mega mol)
!	call zero_flux(MBTc)
!	call zero_flux(MBTn)
!	call zero_flux(MBTp)
!	call zero_flux(MBTs)

! PT = total pelagic mass in resp. C,N,P (mega tons C resp mega mol)
!	call zero_flux(MPTc)
!	call zero_flux(MPTn)
!	call zero_flux(MPTp)
!	call zero_flux(MPTs)

! Total mass in resp. C,N,P (mega tons C resp mega mol)
! TMx(1) pelagic mass
! TMx(2) benthic mass
!	call zero_flux(TMc)
!	call zero_flux(TMn)
!	call zero_flux(TMp)
!	call zero_flux(TMs)

! mineralization in benthos
!	call zero_flux(fBTO3c)
!	call zero_flux(fBTNIn)
!	call zero_flux(fBTNIp)
!	call zero_flux(fBTNIs)


! mineralization in pelagic
!	call zero_flux(fPTO3c)
!	call zero_flux(fPTNIn)
!	call zero_flux(fPTNIp)
!	call zero_flux(fPTNIs)

! uptake of anorganic compounds in pelagic
!	call zero_flux(fO3PTc)
!	call zero_flux(fNIPTn)
!	call zero_flux(fNIPTp)
!	call zero_flux(fNIPTs)

!-----------------------------------------------------
! Definition of transport variables
!-----------------------------------------------------



! wTIPTC = net total transport over boundaries
!	call zero_flux(wBOPTc)
!	call zero_flux(wBOPTn)
!	call zero_flux(wBOPTp)
!	call zero_flux(wBOPTs)
!	call zero_flux(wBIPTc)
!	call zero_flux(wBIPTn)
!	call zero_flux(wBIPTp)
!	call zero_flux(wBIPTs)



!-----------------------------------------------------
! Other variables that are used in the pelagic model
! as exchange variables between the different submodels:
!-----------------------------------------------------

! fluxes
    call zero_flux(fP1R6c)
    call zero_flux(fP2R6c)
    call zero_flux(fP3R6c)
    call zero_flux(fP4R6c)
!	call zero_flux(fP1R1c)
!	call zero_flux(fP2R1c)
!	call zero_flux(fP3R1c)
!	call zero_flux(fP4R1c)
!	call zero_flux(fP1R6p)
!	call zero_flux(fP2R6p)
!	call zero_flux(fP3R6p)
!	call zero_flux(fP4R6p)
!	call zero_flux(fP1R1p)
!	call zero_flux(fP2R1p)
!	call zero_flux(fP3R1p)
!	call zero_flux(fP4R1p)
!	call zero_flux(fP1R6n)
!	call zero_flux(fP2R6n)
!	call zero_flux(fP3R6n)
!	call zero_flux(fP4R6n)
!	call zero_flux(fP1R1n)
!	call zero_flux(fP2R1n)
!	call zero_flux(fP3R1n)
!	call zero_flux(fP4R1n)
!	call zero_flux(fP1R6s)
!	call zero_flux(fP1N5s)
    call zero_flux(fP1O3c)
    call zero_flux(fP2O3c)
    call zero_flux(fP3O3c)
    call zero_flux(fP4O3c)

    call zero_flux(fO3P1c)
    call zero_flux(fO3P2c)
    call zero_flux(fO3P3c)
    call zero_flux(fO3P4c)
    call zero_flux(fN4P1n)
    call zero_flux(fN4P2n)
    call zero_flux(fN4P3n)
    call zero_flux(fN4P4n)
    call zero_flux(fN3P1n)
    call zero_flux(fN3P2n)
    call zero_flux(fN3P3n)
    call zero_flux(fN3P4n)
!	call zero_flux(fNIP1n)
!	call zero_flux(fNIP2n)
!	call zero_flux(fNIP3n)
!	call zero_flux(fNIP4n)
    call zero_flux(fN1P1p)
    call zero_flux(fN1P2p)
    call zero_flux(fN1P3p)
    call zero_flux(fN1P4p)
!	call zero_flux(fN5P1s)

!	call zero_flux(fR1B1c)
!	call zero_flux(fR6B1c)
!	call zero_flux(fR6B1c)
    call zero_flux(fN4N3n)
!	call zero_flux(fB1R1c)
!	call zero_flux(fR1B1n)
!	call zero_flux(fR1B1p)
!	call zero_flux(fR1NIn)
!	call zero_flux(fR1N1p)
!	call zero_flux(fB1R1p)
!	call zero_flux(fB1R1n)

!	call zero_flux(fP1Z5c)
!	call zero_flux(fP2Z5c)
!	call zero_flux(fP3Z5c)
!	call zero_flux(fP4Z5c)
!	call zero_flux(fZ6Z5c)
!	call zero_flux(fB1Z5c)
!	call zero_flux(fR6Z5c)
!	call zero_flux(fZ5R6c)
!	call zero_flux(fZ5R6n)
!	call zero_flux(fZ5R6p)
!	call zero_flux(fZ5R1c)
!	call zero_flux(fZ5R1n)
!	call zero_flux(fZ5R1p)
!	call zero_flux(fZ5RIn)
!	call zero_flux(fZ5RIp)
!	call zero_flux(fZ5Z5c)

!	call zero_flux(fP2Z6c)
!	call zero_flux(fP3Z6c)
!	call zero_flux(fR6Z6c)
!	call zero_flux(fB1Z6c)
!	call zero_flux(fZ6R6c)
!	call zero_flux(fZ6R6n)
!	call zero_flux(fZ6R6p)
!	call zero_flux(fZ6R1c)
!	call zero_flux(fZ6R1n)
!	call zero_flux(fZ6R1p)
!	call zero_flux(fZ6RIn)
!	call zero_flux(fZ6RIp)
!	call zero_flux(fZ6Z6c)

!	call zero_flux(fP1Z4c)
!	call zero_flux(fP2Z4c)
!	call zero_flux(fP3Z4c)
!	call zero_flux(fP4Z4c)
!	call zero_flux(fZ6Z4c)
!	call zero_flux(fB1Z4c)
!	call zero_flux(fZ5Z4c)
!	call zero_flux(fZ4Z4c)
!	call zero_flux(fR6Z4c)
!	call zero_flux(fR6Z4c)
!	call zero_flux(fZ4R6c)
!	call zero_flux(fZ4R6n)
!	call zero_flux(fZ4R6p)
!	call zero_flux(fZ4R1c)
!	call zero_flux(fZ4R1n)
!	call zero_flux(fZ4R1p)
      
    call zero_flux(fB1O3c)
    call zero_flux(fZ4O3c)
    call zero_flux(fZ5O3c)
    call zero_flux(fZ6O3c)
    call zero_flux(fB1N1p)
!	call zero_flux(fZ4N1p)
    call zero_flux(fZ5N1p)
    call zero_flux(fZ6N1p)
    call zero_flux(fB1NIn)
!	call zero_flux(fZ4NIn)
    call zero_flux(fZ5NIn)
    call zero_flux(fZ6NIn)

!	call zero_flux(fO2PTo)
!	call zero_flux(fPTO2o)

!	call zero_flux(fAIRCO2)

!	call zero_flux(exc)


! Quota of nutrients in states with varying ratios
    call zero_flux(qnP1c)
    call zero_flux(qpP1c)
    call zero_flux(qsP1c)
    call zero_flux(qnP2c)
    call zero_flux(qpP2c)
    call zero_flux(qnP3c)
    call zero_flux(qpP3c)
    call zero_flux(qnP4c)
    call zero_flux(qpP4c)
    call zero_flux(qnZ5c)
    call zero_flux(qpZ5c)
    call zero_flux(qpZ6c)
    call zero_flux(qnZ6c)
    call zero_flux(qnB1c)
    call zero_flux(qpB1c)
    call zero_flux(qnR6c)
    call zero_flux(qpR6c)
    call zero_flux(qsR6c)
!	call zero_flux(qnQ6c)
!	call zero_flux(qpQ6c)
!	call zero_flux(qsQ6c)
!	call zero_flux(qnQ1c)
!	call zero_flux(qpQ1c)

! output of nutlim
    call zero_flux(iNIP2)
    call zero_flux(iNIP1)
    call zero_flux(iNIP3)
    call zero_flux(iNIP4)
    call zero_flux(iNP1s)


!-----------------------------------------------------
! benthic globals
!-----------------------------------------------------

! variables for overview etc.
    call zero_flux(YIc)
! Y2+Y3+Y4
    call zero_flux(HIc)
! H1+H2
!	call zero_flux(YMc)
! Macrobenthos Y2+Y3
    call zero_flux(Aero)
! - D1m
!	call zero_flux(An)
! - D2m
    call zero_flux(Tur_enh)
! Turbation enhancement
    call zero_flux(Irr_enh)
! Irrigation enhancement

! variable nutrient quotas
    call zero_flux(qpA1c)
    call zero_flux(qnA1c)
    call zero_flux(qsA1c)

! utput of benthic nutrient limitation
    call zero_flux(iNIA1)
    call zero_flux(iN5A1)

! Input
!	call zero_flux(wVIBTc)
!	call zero_flux(wVIBTn)
!	call zero_flux(wVIBTp)
!	call zero_flux(wVIBTs)
!	call zero_flux(wVIBTo)
! Export
!	call zero_flux(wVOBTc)
!	call zero_flux(wVOBTn)
!	call zero_flux(wVOBTp)
!	call zero_flux(wVOBTs)
!	call zero_flux(wVOBTo)


!	call zero_flux(fA1Q6c)
!	call zero_flux(fA1Q1c)
!	call zero_flux(fA1G3c)
!	call zero_flux(fG3A1c)
!	call zero_flux(fA1Q6p)
!	call zero_flux(fA1Q1p)
!	call zero_flux(fN1A1p)
!	call zero_flux(fA1Q6n)
!	call zero_flux(fA1Q1n)
!	call zero_flux(fNIA1n)
!	call zero_flux(fN3A1n)
!	call zero_flux(fN4A1n)
!	call zero_flux(fA1Q6s)
!	call zero_flux(fA1N5s)
!	call zero_flux(fN5A1s)
!	call zero_flux(xfA1Y2c)
!	call zero_flux(xfA1Y3c)
!	call zero_flux(xfA1Y4c)

!	call zero_flux(netA1)
!	call zero_flux(benprod)

! or bennut
!	call zero_flux(stepbx)
!	call zero_flux(bneff)
!	call zero_flux(wSIQIn)
!	call zero_flux(pdepth)
   return
   end subroutine set_fluxes_to_zero




    subroutine zero_flux(var)
    implicit none
    include 'sesame_params.h'

    real :: var(N_COMP)
    integer :: n

    do n = 1, N_COMP
        var(n) = 0.0
    enddo
            
    return
    end subroutine zero_flux
#else
    subroutine reset_fluxes_to_zero
    return
    end subroutine reset_fluxes_to_zero
#endif
