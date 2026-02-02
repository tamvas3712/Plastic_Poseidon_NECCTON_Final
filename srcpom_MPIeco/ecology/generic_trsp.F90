#ifdef ERSEM
!***********************************************************************
!* Version 11   May 1996                                              **
!*                                                                    **
!***********************************************************************
!*  FILE:  generic_trsp.for          general transport routines       **
!***********************************************************************



SUBROUTINE calc_sedimentation(delt)
!!  Subroutine to calculate IMPORT and EXPORT due to sedimentation
!!  (in the most simple way)
!!  This routine is called from nd15-main dependent on iswECOL$
    include 'sesame.fcm'

    integer :: outbox, inbox
    real :: r
    logical :: haslower

!	call varsedimnt(pii,sdpii,wsipii,wsopii)

    do i = 1, N_COMP
        outbox = i
        inbox = lower$(outbox)
        haslower = inbox.ne.0
        do j = 1, I_STATE
            if ( haslower .AND. (sdvar(j,outbox) > 0.)) then
                r=sdvar(j,outbox)*stvar(j,outbox) / &
                pdepth(outbox)*pvol(outbox)
                wso(j,outbox)=wso(j,outbox)+r/pvol(outbox)
                wsi(j,inbox)=wsi(j,inbox)+r/pvol(inbox)
            endif
        enddo
    enddo

! Calculate here the import of PI by sedimentation for inbox
! PI is imported proportional to the amounts of P1,P2,P3,P4 being
! transported into inbox
! ST XXX
! TODO fix this...
!      if (inbox.ne.0) then
!       call export_PIi(outbox,inbox,wSIP1c(inbox)*pvol(inbox),delt)
!       call export_PIi(outbox,inbox,wSIP2c(inbox)*pvol(inbox),delt)
!       call export_PIi(outbox,inbox,wSIP3c(inbox)*pvol(inbox),delt)
!       call export_PIi(outbox,inbox,wSIP4c(inbox)*pvol(inbox),delt)
!      endif

    RETURN
    end SUBROUTINE calc_sedimentation






SUBROUTINE export_PIi(outbox,inbox,trsp_mass,delt)
!!     Subroutine to calculate 'IMPORT' of IOPT (PIi) by transports
!!     like advection, diffusion, sedimentation
!!     This routine must be called once for each group of phytoplankton
!!     after the EXPORTS of those groups are calculated in the
!!     transport modules ( calc_sedimentation, calc_advect_trsp,
!!                         calc_diff_trsp )
    include 'sesame.fcm'
    include 'pprod.fcm'
    integer :: inbox,outbox
    real :: trsp_mass,mass,imp_PIi(N_COMP),imp_PI(N_COMP)

    if (iswtPIi$ == 1 ) then
    
    ! Correct for actual timestep
        mass = trsp_mass * delt

    ! Calculate the import of biomass and of PIi
        imp_PIi(inbox) = imp_PIi(inbox) + mass* stvar(PIi,outbox)
        imp_PI(inbox)  = imp_PI(inbox)  + mass
    endif
    return
    end SUBROUTINE export_PIi




#else
    subroutine generic_trnsp
!!     Subroutine to evaluate the change of IOPT (PIi) by imports by
!!     advection, diffusion, sedimentation
!!     This routine must be called once before transport terms are
!!     added to the SCCC array in trsp_to_rates
    return
    end subroutine generic_trnsp
#endif
