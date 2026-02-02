! --- specify number of nested models. Here we specify the BCs and the program will output the data at these BCs for later use in a nested model simulation.
    INTEGER :: NESTS
    PARAMETER (NESTS = 2)

    LOGICAL :: NESTTIME
    LOGICAL :: NORTHBOUND_F(NESTS),SOUTHBOUND_F(NESTS), &
    WESTBOUND_F(NESTS),EASTBOUND_F(NESTS)

! --- Step 1
! ---- Specify which boundaries of the fine grid model are open
    DATA  NORTHBOUND_F/.FALSE.,.FALSE./
    DATA  SOUTHBOUND_F/.TRUE.,.FALSE./
    DATA  WESTBOUND_F/.FALSE.,.TRUE./
    DATA  EASTBOUND_F/.FALSE.,.TRUE./


! --- Step 2
! ---- Specify south-north latitude and west-east longitude of fine grid model
!      Specify horizontal resolution of fine grid

    REAL :: LAT_SOUTH_F(NESTS),LAT_NORTH_F(NESTS), &
    LON_WEST_F(NESTS),LON_EAST_F(NESTS)
    DATA LAT_SOUTH_F/ 38.7, 30.4/
    DATA LAT_NORTH_F/ 41.033, 41.0/
    DATA LON_WEST_F / 22.533, 19.5/
    DATA LON_EAST_F / 27.0, 30.0/

    REAL :: RESX_F(NESTS), RESY_F(NESTS)
    DATA RESX_F/60.,30. /
    DATA RESY_F/60.,30. /
! --- Step 3
! ---- How often coarse grid model BCs are to be written?(in hours)
    PARAMETER ( TIMENEST_ECO = 24.,TIMENEST=3.)

!------------------------------------------------------------

    INTEGER :: OUT_UNIT_NEST(NESTS),OUT_UNIT_NEST_ECO(NESTS)
    DATA OUT_UNIT_NEST/ 200,202/
    DATA OUT_UNIT_NEST_ECO/ 201,203/

    CHARACTER FILE_NEST_OUT*19

    LOGICAL :: FIRST_WRITE
    DATA FIRST_WRITE/.TRUE./


