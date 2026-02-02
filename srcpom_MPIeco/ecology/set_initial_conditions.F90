#ifdef ersem
subroutine set_initial_conditions
!! set ersem initial conditions main loop
    implicit none
    include 'sesame.fcm'

!        call set_sesame_parameters

    call set_bacteria_parameters

    call set_pprod_parameters

    call set_miczo_parameters

    call set_mesoz_parameters

    call set_pel_parameters


!        call set_ben_parameters
         
    call set_ben_nioz_parameters

    call set_benold_parameters

    call set_benthos_parameters

    call set_ox_parameters
    call set_nut_morf_parameters

    call set_morf_parameters
           
    call  set_fmatrix_parameters
    return

    end subroutine set_initial_conditions



! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_sesame_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    integer :: i
    include 'sesame-integers.dat'
    return
    end subroutine set_sesame_parameters

! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_pprod_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'pprod.fcm'
    include 'pprod.dat'
    return
    end subroutine set_pprod_parameters

! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_miczo_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'microzoo.fcm'
    include 'microzoo.dat'
    return
    end subroutine set_miczo_parameters

! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_mesoz_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'mesozoo.fcm'
    include 'mesozoo.dat'
    return
    end subroutine set_mesoz_parameters

! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_pel_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'pel.fcm'
    include 'pel.dat'
    return
    end subroutine set_pel_parameters

! cccccccccccccccccccccccccccccccccccccccccc
!       subroutine set_ben_parameters
! cccccccccccccccccccccccccccccccccccccccccc
!	implicit none
!	include 'sesame.fcm'
!        include 'ndzben.fcm'
!        include 'ndzben.dat'
!	j =j
!	i = i
!        return
!        end


! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_benold_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'ndznut_oldb.fcm'
    include 'ndznut_oldb.dat'

    return
    end subroutine set_benold_parameters

! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_ben_nioz_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'ndznut_nioz.fcm'
    include 'ndznut_nioz.dat'

    return
    end subroutine set_ben_nioz_parameters

! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_ox_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'ox.fcm'
    include 'ox.dat'
    return
    end subroutine set_ox_parameters


! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_nut_morf_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'nut_morf.fcm'
    write(*,*)'test-mapping',n_comp,n_upper$

    include 'nut_morf.dat'
    return
    end subroutine set_nut_morf_parameters


! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_morf_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'd3morf.fcm'
    include 'd3morf.dat'
    write(6,*) 'epsp2$',epsp2$
    write(6,*)'latit', xlatit$(1)
    return
    end subroutine set_morf_parameters
     
! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_benthos_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'benthos.fcm'
    include 'benthos.dat'
           
    return
    end subroutine set_benthos_parameters
            
! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_bacteria_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'bacteria.fcm'
    include 'bacteria.dat'
           
    return
    end subroutine set_bacteria_parameters

! cccccccccccccccccccccccccccccccccccccccccc
    subroutine set_fmatrix_parameters
! cccccccccccccccccccccccccccccccccccccccccc
    implicit none
    include 'sesame.fcm'
    include 'fmatrix.fcm'
    include 'fmatrix.dat'
           
    return
    end subroutine set_fmatrix_parameters
#else
    subroutine SET_INITIAL_CONDITIONS
    return
    end subroutine SET_INITIAL_CONDITIONS
#endif
