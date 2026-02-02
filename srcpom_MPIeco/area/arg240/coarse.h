! --- specify number of nests
    INTEGER :: NESTS
    PARAMETER (NESTS = 1)

    LOGICAL :: NESTTIME
    LOGICAL :: NORTHBOUND_F(NESTS),SOUTHBOUND_F(NESTS), &
    WESTBOUND_F(NESTS),EASTBOUND_F(NESTS)

! --- Step 1
! ---- Specify which boundaries of the fine grid model are open
    DATA  NORTHBOUND_F/.FALSE./
    DATA  SOUTHBOUND_F/.TRUE./
    DATA  WESTBOUND_F/.TRUE./
    DATA  EASTBOUND_F/.FALSE./


! --- Step 2
! ---- Specify south-north latitude and west-east longitude of fine grid model
!      Specify horizontal resolution of fine grid

    REAL :: LAT_SOUTH_F(NESTS),LAT_NORTH_F(NESTS), &
    LON_WEST_F(NESTS),LON_EAST_F(NESTS)
    DATA LAT_SOUTH_F/ 37.433/
    DATA LAT_NORTH_F/ 37.508/
    DATA LON_WEST_F / 22.979/
    DATA LON_EAST_F / 23.133/

    REAL :: RESX_F(NESTS), RESY_F(NESTS)
    DATA RESX_F/1920. /
    DATA RESY_F/1920. /
! --- Step 3
! ---- How often coarse grid model BCs are to be written?(in hours)
    PARAMETER ( TIMENEST_ECO = 24.,TIMENEST=3.)


!------------------------------------------------------------
    INTEGER :: OUT_UNIT_NEST(NESTS),OUT_UNIT_NEST_ECO(NESTS)
    INTEGER :: OUT_UNIT_NESTcoa(NESTS)
    DATA OUT_UNIT_NEST/ 200/
    DATA OUT_UNIT_NEST_ECO/ 201/
    DATA OUT_UNIT_NESTcoa/ 301/
    CHARACTER FILE_NEST_OUT*19

    LOGICAL :: FIRST_WRITE
    DATA FIRST_WRITE/.TRUE./

