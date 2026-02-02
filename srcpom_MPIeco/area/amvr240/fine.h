    LOGICAL :: NORTHBOUND,SOUTHBOUND,WESTBOUND,EASTBOUND

! ---- Specify which boundaries of the fine grid model are to be nested
    PARAMETER (NORTHBOUND=.FALSE.)
    PARAMETER (SOUTHBOUND=.FALSE.)
    PARAMETER (WESTBOUND=.TRUE.)
    PARAMETER (EASTBOUND=.FALSE.)

    integer :: nfre,nfre_eco,nt,nt_eco
    parameter (nfre=3,nfre_eco=24)                 !hourly frequency of BCs
!      PARAMETER (NT=24/nfre+1,NT_ECO=24/nfre_eco+1)  !number of daily BCs
    PARAMETER (NT=1,NT_ECO=1)  !number of daily BCs

!------------------------------------------------------------

    real :: &
    ubn_f          ,& !  u at the northern open boundary interpolated from coarse model
    ubs_f          ,& !  u at the southern open boundary interpolated from coarse model
    ube_f          ,& !  u at the eastern open boundary interpolated from coarse model
    ubw_f          ,& !  u at the western open boundary interpolated from coarse model
    vbn_f          ,& !  v at the northern open boundary interpolated from coarse model
    vbs_f          ,& !  v at the southern open boundary interpolated from coarse model
    vbe_f          ,& !  v at the eastern open boundary interpolated from coarse model
    vbw_f          ,& !  v at the western open boundary interpolated from coarse model
    tbn_f          ,& !  t at the northern open boundary interpolated from coarse model
    tbs_f          ,& !  t at the southern open boundary interpolated from coarse model
    tbe_f          ,& !  t at the eastern open boundary interpolated from coarse model
    tbw_f          ,& !  t at the western open boundary interpolated from coarse model
    sbn_f          ,& !  s at the northern open boundary interpolated from coarse model
    sbs_f          ,& !  s at the southern open boundary interpolated from coarse model
    sbe_f          ,& !  s at the eastern open boundary interpolated from coarse model
    sbw_f          ,& !  s at the western open boundary interpolated from coarse model
    eln_f          ,& !  el at the northern open boundary interpolated from coarse model
    els_f          ,& !  el at the southern open boundary interpolated from coarse model
    ele_f          ,& !  el at the eastern open boundary interpolated from coarse model
    elw_f          ,& !  el at the western open boundary interpolated from coarse model
    uabn_f         ,& !  uab at the northern open boundary interpolated from coarse model
    uabs_f         ,& !  uab at the southern open boundary interpolated from coarse model
    uabe_f         ,& !  uab at the eastern open boundary interpolated from coarse model
    uabw_f         ,& !  uab at the western open boundary interpolated from coarse model
    vabn_f         ,& !  vab at the northern open boundary interpolated from coarse model
    vabs_f         ,& !  vab at the southern open boundary interpolated from coarse model
    vabe_f         ,& !  vab at the eastern open boundary interpolated from coarse model
    vabw_f         ,& !  vab at the western open boundary interpolated from coarse model
    fbw_f          ,& !  ecology pelagic variables BCs
    fbe_f          ,& !  ecology pelagic variables BCs
    fbs_f          ,& !  ecology pelagic variables BCs
    fbn_f           ! ecology pelagic variables BCs


    common/bdry_fine/ &
    ubn_f(im_local,kb,nt), &
    ubs_f(im_local,kb,nt), &
    ube_f(jm_local,kb,nt), &
    ubw_f(jm_local,kb,nt), &
    vbn_f(im_local,kb,nt), &
    vbs_f(im_local,kb,nt), &
    vbe_f(jm_local,kb,nt), &
    vbw_f(jm_local,kb,nt), &
    tbn_f(im_local,kb,nt), &
    tbs_f(im_local,kb,nt), &
    tbe_f(jm_local,kb,nt), &
    tbw_f(jm_local,kb,nt), &
    sbn_f(im_local,kb,nt), &
    sbs_f(im_local,kb,nt), &
    sbe_f(jm_local,kb,nt), &
    sbw_f(jm_local,kb,nt), &
    eln_f(im_local,nt), &
    els_f(im_local,nt), &
    ele_f(jm_local,nt), &
    elw_f(jm_local,nt), &
    uabn_f(im_local,nt), &
    uabs_f(im_local,nt), &
    uabe_f(jm_local,nt), &
    uabw_f(jm_local,nt), &
    vabn_f(im_local,nt), &
    vabs_f(im_local,nt), &
    vabe_f(jm_local,nt), &
    vabw_f(jm_local,nt), &
    fbw_f(jm_local,kb-1,p_state,nt_eco), &
    fbe_f(jm_local,kb-1,p_state,nt_eco), &
    fbn_f(im_local,kb-1,p_state,nt_eco), &
    fbs_f(im_local,kb-1,p_state,nt_eco)
