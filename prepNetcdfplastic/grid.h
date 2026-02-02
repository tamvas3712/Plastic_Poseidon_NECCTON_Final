    PARAMETER (IM1=431,JM1=156) !original grid
    PARAMETER (IM=431,JM=156,KB=25) !modified grid to fit decomposition

    parameter(XLEFT=-7,YBOT=30.25,XRES=0.1,YRES=0.1)

    PARAMETER (KBM1=KB-1,IMM1=IM-1,JMM1=JM-1)

    real :: rbc
    integer :: lbc
    common / modelgrid / h(im,jm),alon(im,jm),alat(im,jm), &
    dx(im,jm),dy(im,jm),fsm(im,jm),dum(im,jm),dvm(im,jm), &
    z(kb),zz(kb),dz(kb),dzz(kb), &
    et(im,jm),ua(im,jm),va(im,jm),t(im,jm,kb),s(im,jm,kb), &
    u(im,jm,kb),v(im,jm,kb),fbio(im,jm,kb), &
    rbc(im,jm),lbc(im,jm),coast(im,jm)

    real :: art(im,jm),aru(im,jm),arv(im,jm),ang(im,jm), &
    cor(im,jm),rho(im,jm,kb), &
    tclim(im,jm,kb,4),sclim(im,jm,kb,4), &
    rrmean(im,jm,kb,4),rmean(im,jm,kb)

    real :: TBNO(IM,KB,4),TBWO(JM,KB,4), &
    SBNO(IM,KB,4),SBWO(JM,KB,4), &
    TBSO(IM,KB,4),TBEO(JM,KB,4), &
    SBSO(IM,KB,4),SBEO(JM,KB,4)

!--old grid
    common / modelgrid1 / h1(im1,jm1),alon1(im1,jm1),alat1(im1,jm1), &
    dx1(im1,jm1),dy1(im1,jm1), &
    fsm1(im1,jm1),dum1(im1,jm1),dvm1(im1,jm1), &
    et1(im1,jm1),ua1(im1,jm1),va1(im1,jm1), &
    t1(im1,jm1,kb),s1(im1,jm1,kb), &
    u1(im1,jm1,kb),v1(im1,jm1,kb),fbio1(im1,jm1,kb)

    real :: art1(im1,jm1),aru1(im1,jm1),arv1(im1,jm1),ang1(im1,jm1), &
    cor1(im1,jm1),rho1(im1,jm1,kb), &
    tclim1(im1,jm1,kb,4),sclim1(im1,jm1,kb,4), &
    rrmean1(im1,jm1,kb,4),rmean1(im1,jm1,kb)


    real :: TBNO1(IM1,KB,4),TBWO1(JM1,KB,4), &
    SBNO1(IM1,KB,4),SBWO1(JM1,KB,4), &
    TBSO1(IM1,KB,4),TBEO1(JM1,KB,4), &
    SBSO1(IM1,KB,4),SBEO1(JM1,KB,4)

    real :: east_u(im,jm),east_v(im,jm),east_e(im,jm),east_c(im,jm), &
    north_u(im,jm),north_v(im,jm),north_e(im,jm),north_c(im,jm), &
    rot(im,jm)

