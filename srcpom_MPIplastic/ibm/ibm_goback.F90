subroutine  goback(rbt,ref,xn,yn,xo,yo,dt,io,jo,im,jm,km,dx,dy,zz_os,u_os,v_os,h)
!! In case a particle is on the beach, find remaining beaching time (rbt).
!! If it has to go back to the sea, assign new coordinates taking into
!! account the way of beaching (ref).
!! Index -2 belongs to boxes outside of the field. (escaped)
!! Index -1 belongs to bottom boxes. (bottom)
!! Index 0 belongs to water boxes without land contact. (water)
!! Index 1 belongs to land boxes without water contact. (land)
!! Index 2 to land boxes with water contact to the left or to the  right.(||)
!! Index 3 to land boxes with water contact to the top or to the bottom.(=)
!! Index 4 to land boxes with more than one orientation to water box contact.(|_) 
!! 
!! @details This subroutine handles particle return from beach to sea based on
!! beach retention time and reflection direction. It determines when particles
!! should return to the water and calculates their new positions using local
!! velocity fields.
!!
!! @param[in,out] rbt Beach retention time (hours) - decremented by dt
!! @param[in,out] ref Reflection flag - reset to 0 when particle returns
!! @param[out] xn,yn New particle coordinates after return
!! @param[in] xo,yo Original particle coordinates on beach
!! @param[in] dt Time step (seconds)
!! @param[in] io,jo Grid indices of particle location
!! @param[in] im,jm,km Grid dimensions
!! @param[in] dx,dy Grid spacing
!! @param[in] zz_os Sigma level depths (km)
!! @param[in] u_os,v_os 3D velocity arrays (im,jm,km)
!! @param[in] h Bathymetry array (im,jm)
!!
!! Return mechanisms based on reflection flag:
!! - ref=1: Particle stays at original position (no return)
!! - ref=2: Particle returns in vertical direction (||)
!! - ref=3: Particle returns in horizontal direction (=)
!! - ref=4: Particle returns in dominant direction (|_)
!! - ref=77: Particle stays at original position (special case)
!!
!! The algorithm:
!! 1. Decrements beach retention time by time step
!! 2. When retention time expires (rbt <= 0):
!!    - Interpolates local velocities at particle position
!!    - Calculates new position based on reflection direction
!!    - Resets retention time and reflection flag
!!
!! @note This subroutine is essential for realistic beach dynamics
!! @see ibm_landbc.F90 for boundary condition classification

    integer :: ref
    real :: u_os(im, jm, km), v_os(im, jm, km), h(im, jm)
    real :: zz_os(km)

    rbt = rbt - dt / 3600
!      write(*,*)'TEST REF',ref,rbt

    if(rbt <= 0) then
        call  INTERP_SIGMA(uloc,vloc,io,jo,im,jm,km,dx,dy,zz_os,u_os,v_os,h,xo,yo,0.)
!        print *, 'IO, JO', io, jo, ' ** REF', ref
        if(ref == 1) then
            xn = xo
            yn = yo
            rbt = 0.
            ref = 0
        else if(ref == 2) then
!            write(*,*)'GOBACK-2',xn,xo,uloc*dt,vloc * dt
            xn = xo
            yn = yo + vloc * dt
            rbt = 0.
            ref = 0
        else if(ref == 3) then
!            write(*,*)'GOBACK-3',xn,xo,uloc*dt,vloc * dt
            xn = xo + uloc * dt
            yn = yo
            rbt = 0.
            ref = 0
!          print *, 'IO, JO', io, jo, yn,yo,xn,xo
        else if(ref == 4) then
!            write(*,*)'GOBACK-4',xn,xo,uloc*dt,vloc * dt
            difx = abs(xn -xo)
            dify = abs(yn -yo)
            if(difx >= dify) then
                xn = xo + uloc * dt
                yn = yo
                rbt = 0.
                ref = 0
            else
                xn = xo
                yn = yo + vloc * dt
                rbt = 0.
                ref = 0
            endif
        else if(ref == 77) then
            xn = xo
            yn = yo
            rbt = 0.
            ref = 0
        else
            print *, 'error in particle beaching -  bad flag ref'
        end if
    end if

    return
end subroutine 
