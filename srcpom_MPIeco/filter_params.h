    REAL*4 ::     foubli,error_std
    REAL*4 ::     epsilonSEEK,alphaHyb,factLb

    INTEGER ::    dimstate, dimbase, nitend, nvarobs,dimbasePart,ijsearch
    INTEGER ::    NSTATE_3D,NSTATE_2D,NSTATES

    PARAMETER (NSTATE_3D=6) !T,S,U,V,Q2,Q2L                   !hydro
!      PARAMETER (NSTATE_2D=7)!EL,ET,EGB,UTB,VTB,UA,VA            !hydro
    PARAMETER (NSTATE_2D=3) !EL,UA,VA            !hydro
    PARAMETER (NSTATES=NSTATE_2D+NSTATE_3D)

    PARAMETER (dimstate =NSTATE_3D*N_COMPg+NSTATE_2D*n_upper$g)   !state dimension

!--PARAMETERS-----------------------------------------------------------------------------
    PARAMETER (dimbase = 100,dimbasePart = 6,                    & ! base/ensemble size
    epsilonSEEK = 1.,                                & ! SEEK gradient parameter
    foubli = 0.85,                                   & ! forgeting factor
    error_std = 0.37,                                & ! error for Twin
    alphaHyb=0.95,                                   & ! weight for Hybrid scheme
    factLb=1.,                                      & ! deflation of base Lb
    ijsearch=3)                                    !radius of local correction
!-----------------------------------------------------------------------------------------


