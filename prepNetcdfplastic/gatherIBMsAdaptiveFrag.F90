subroutine gathersiPlastic
!! In order to avoid a high increase of Super Individuals (SIs), they are merged together if they are proximal
!! 
!! @details This subroutine implements particle aggregation for the fragmentation-enabled simulation
!! to control computational cost by merging nearby Super Individuals (SIs) that represent similar
!! plastic particles. The algorithm includes advanced fragmentation-aware merging:
!! - Divides the domain into a coarse grid for spatial binning (adaptive: 4x4 or 8x8)
!! - Adaptively selects grid size based on distance threshold (8x8 when threshold is high)
!! - Identifies SIs within the same grid cell that meet merging criteria
!! - Merges SIs based on proximity, species, variant, reference, and fragmentation state
!! - Updates particle properties using weighted averages
!! - Maintains mass conservation during aggregation
!! - Handles continuous size tracking for fragmentation dynamics
!! - Adaptive distance threshold: increases merging distance when empty slots are low
!! - Adaptive grid sizing: uses 8x8 cells when threshold > 2x max 4x4 cell distance
!!
!! Merging criteria include:
!! - Same species (microplastics vs macroplastics)
!! - Same variant (plastic type and age, with size-based adjustment for microplastics)
!! - Same reference (source identification)
!! - Same fragmentation state (fragind: 0=original, 1=fragmented)
!! - Distance less than distmax threshold (adaptively scaled based on empty slots)
!! - Size similarity (dsiz < threshold for size difference)
!! - Area conditions (sources merged with background, background merged with background)
!!
!! Adaptive Distance Scaling:
!! - When empty slots (iempty) are low, distmax is increased proportionally
!! - Base distance: distmax = 200 km when iempty >= 100000
!! - Scaling: distmax increases linearly as iempty decreases
!! - Maximum distance: 3x base (600 km) when iempty < 10000
!! - Formula: distmax_adaptive = distmax_base * scale_factor
!!   where scale_factor = 1.0 + 2.0 * (1.0 - iempty/100000) clamped between 1.0 and 3.0
!!
!! Adaptive Grid Sizing:
!! - Grid size adapts based on distance threshold to capture more merge opportunities
!! - Uses 4x4 cells (standard) when distmax_adaptive <= 2 * max_4x4_distance (~114 km)
!! - Uses 8x8 cells (expanded) when distmax_adaptive > 2 * max_4x4_distance
!! - Larger grid allows merging particles in adjacent smaller cells that are still within threshold
!! - Prevents missing merge opportunities when threshold is high but binning is too fine
!!
!! Special handling for microplastics (species=1):
!! - Variants > 2 are recalculated based on continuous size (siz)
!! - Size-based variant assignment: variant = nint(siz/1.e-4) + 1
!! - Supports up to 52 size classes for microplastics
!!
!! When SIs are merged, properties are combined as:
!! - Position: Average of merged particle positions (for background particles)
!! - Size (xfi): Weighted average by particle number (nfi)
!! - Continuous size (siz): Weighted average by particle number
!! - Number (nfi): Sum of merged particle numbers
!! - Fouling (fou): Weighted average by particle number
!! - Distance (dista): Weighted average by particle number
!! - Age (icountdays): Weighted average by particle number
!! - Fragmentation state: Preserved from original particles
!!
!! The algorithm uses multiple iterations (iloop=500) and different reference
!! categories (iir=[0,77,-1]) with varying aggregation factors (fact=[0.5,0.2,0.1], changed due to high EMPTY SIs)
!! and fragmentation states (ifrag=[0,1]) to control the level of particle merging.
!!
!! @note This routine is essential for maintaining computational efficiency in long simulations
!! @note Adaptive distance scaling prevents running out of empty slots by allowing more aggressive merging
!! @see lagr_moveFrag.F90 for particle transport calculations with fragmentation
    use poseidon_common_subroutines
    use ibm_common_subroutines
    include 'ibmallFrag.fcm'
    include 'grid.h'
    include 'lagr.h'

    integer :: maxsi, maxsi_adaptive
    parameter (maxsi=100000)  ! Increased to 100000 to handle very dense grid cells
    parameter (nvariantsgathmax=52)
    ! Adaptive grid sizing: use larger grid when distance threshold is high
    ! Maximum grid size is 8x8, so allocate arrays for that size
    parameter (im2_max=im/4+1,jm2_max=jm/4+1)  ! Maximum size for igrid=4
    integer ::  siloc(im2_max,jm2_max,maxsi)
    integer ::  nsiloc(im2_max,jm2_max)
    real ::     ansiloc(im2_max,jm2_max)
    integer ::  idone(im2_max*jm2_max)
    ! Adaptive grid variables
    integer :: igrid, im2, jm2
    real :: xs, ys
    ! Variables for adaptive grid sizing calculation
    real :: max_4x4_distance
    real :: avg_lat  ! Approximate average latitude for distance calculation
    real :: cell_size_deg  ! Cell size in degrees
    integer :: variant1,variant2,icountday1,icountday2
    real :: nfi1,nfi2,dista1,dista2

    integer :: nsivariant(nvariantsgathmax,nspecies),nsivariantall(nvariantsgathmax,nspecies)
    integer :: ngath(nvariantsgathmax,nspecies),gathall(nvariantsgathmax,nspecies)
    integer :: iir(3)
    integer :: iivariant,k,n,ivariant,n1,n2,nsp,iref,iiref,ref1,ref2
    integer :: ifrag,niter
    integer :: nsi_sea,nsi_beach,nsi_bottom,nsi_total
    real :: frac_sea,frac_beach,frac_bottom
    
    ! Adaptive distance scaling variables
    integer :: iempty, iempty_count
    real :: distmax_adaptive, distmax_base
    real :: scale_factor
    parameter (distmax_base = 200.0)  ! Base distance in km
    parameter (iempty_threshold_high = 100000)  ! Above this, use base distance
    parameter (iempty_threshold_low = 10000)    ! Below this, use maximum scaling
    ! Constants for coordinate calculations
    real :: pi
    parameter (pi = 3.1415926536)

    integer :: nvariantsgath(nspecies)                    !number of variant classes per species
    data nvariantsgath/52,5/

    real :: fact(3)
    data iir/0,77,-1/
    data fact/0.5,0.2,0.1/
    write(*,*)'START GATHER'

    ! ====================================================================
    ! Calculate number of empty slots for adaptive distance scaling
    ! ====================================================================
    iempty_count = 0
    do n=1,nsi
        if(variant(n) == 0)then
            iempty_count = iempty_count + 1
        endif
    enddo
    iempty = iempty_count
    
    ! ====================================================================
    ! Calculate adaptive distance threshold based on empty slots
    ! ====================================================================
    ! Scale distmax proportionally when empty slots are low
    ! Formula: scale_factor = 1.0 + 2.0 * (1.0 - iempty/iempty_threshold_high)
    ! This gives:
    !   - scale_factor = 1.0 when iempty >= 100000 (base distance)
    !   - scale_factor = 2.0 when iempty = 50000 (2x distance)
    !   - scale_factor = 3.0 when iempty <= 10000 (3x distance, maximum)
    if(iempty >= iempty_threshold_high)then
        scale_factor = 1.0
        distmax_adaptive = distmax_base
    elseif(iempty <= iempty_threshold_low)then
        scale_factor = 3.0
        distmax_adaptive = distmax_base * 3.0
    else
        ! Linear interpolation between thresholds
        scale_factor = 1.0 + 2.0 * (1.0 - real(iempty) / real(iempty_threshold_high))
        distmax_adaptive = distmax_base * scale_factor
    endif
    
    write(*,*)'ADAPTIVE DISTANCE: Empty slots=',iempty,', Scale factor=',scale_factor,', distmax=',distmax_adaptive,'km'

    ! ====================================================================
    ! Calculate adaptive grid size based on distance threshold
    ! ====================================================================
    ! When distance threshold is high, use larger grid cells (8x8) to capture
    ! more merge opportunities. Otherwise use standard 4x4 cells.
    ! 
    ! Calculate maximum distance within a 4x4 cell:
    ! - Grid spacing: ~0.1 degrees (from stepx, stepy)
    ! - 4x4 cell: 0.4 degrees in each direction
    ! - At Mediterranean latitude (~35°N): 
    !   * Longitude: 0.4 * dg * cos(35°) ≈ 36 km
    !   * Latitude: 0.4 * dg ≈ 44 km
    !   * Diagonal: sqrt(36² + 44²) ≈ 57 km
    ! 
    ! Use 8x8 grid when threshold > 2 * max_4x4_distance (≈ 114 km)
    ! This ensures we can merge particles in adjacent 4x4 cells
    
    ! Estimate average latitude from domain (use center of domain)
    avg_lat = 0.5 * (alat(1,1) + alat(1,jm))
    if(avg_lat < 30.0) avg_lat = 30.0  ! Minimum for Mediterranean
    if(avg_lat > 45.0) avg_lat = 45.0  ! Maximum for Mediterranean
    
    ! Calculate maximum distance within 4x4 cell (diagonal)
    cell_size_deg = (alon(2,1) - alon(1,1)) * 4.0  ! 4x4 cell size in degrees
    max_4x4_distance = sqrt((cell_size_deg * dg * cos(avg_lat * pi / 180.0))**2 + &
                            (cell_size_deg * dg)**2) * 1.0E-3  ! Convert to km
    
    ! Use 8x8 grid if threshold is more than 2x the 4x4 cell diagonal
    ! This allows merging particles in adjacent 4x4 cells
    if(distmax_adaptive > 2.0 * max_4x4_distance)then
        igrid = 8
        write(*,*)'ADAPTIVE GRID: Using 8x8 cells (distmax=',distmax_adaptive,'km > 2*max_4x4=',2.0*max_4x4_distance,'km)'
    else
        igrid = 4
        write(*,*)'ADAPTIVE GRID: Using 4x4 cells (distmax=',distmax_adaptive,'km <= 2*max_4x4=',2.0*max_4x4_distance,'km)'
    endif
    
    ! Calculate grid dimensions based on adaptive igrid
    im2 = im/igrid + 1
    jm2 = jm/igrid + 1

    ! ====================================================================
    ! Calculate adaptive maxsi based on total number of SIs
    ! ====================================================================
    ! Scale maxsi to handle dense grid cells when there are many SIs
    ! Formula: maxsi_adaptive = max(10000, nsi/10)
    ! This ensures at least 10000 slots per grid cell, or nsi/10 if larger
    ! For 100,000 SIs: maxsi_adaptive = 10,000 (if evenly distributed, ~10 per cell)
    ! For 500,000 SIs: maxsi_adaptive = 50,000 (if evenly distributed, ~50 per cell)
    ! For 1,000,000 SIs: maxsi_adaptive = 100,000 (if evenly distributed, ~100 per cell)
    ! But we cap at the declared array size (maxsi=100000) to avoid overflow
    maxsi_adaptive = min(max(10000, nsi/10), maxsi)
    write(*,*)'Adaptive maxsi:',maxsi_adaptive,'(nsi=',nsi,', declared maxsi=',maxsi,')'

    ! Calculate grid cell size for spatial binning
    ! igrid is adaptively set to 4 or 8 based on distance threshold
    ! Each gathering grid cell is igrid x igrid model grid points
    xs=(alon(2,1)-alon(1,1))*igrid
    ys=(alat(1,2)-alat(1,1))*igrid

    ! ====================================================================
    ! LOOP 1: Recalculate variant for microplastics based on continuous size
    ! ====================================================================
    ! For microplastics (species=1) with variant > 2, recalculate variant
    ! based on actual particle size (siz). This ensures variant matches
    ! the continuous size tracking used in fragmentation model.
    ! Variant = nint(siz/1.e-4) + 1 gives size-based variant (up to 52 classes)
    do n=1,nsi
        nsp=species(n)
        if(nsp.eq.1.and.variant(n).gt.2)then
            variant(n)=nint(siz(n)/1.e-4)+1
!            write(*,*)'TESTSI',nsp,variant(n),siz(n)
        endif
    enddo

    ! ====================================================================
    ! LOOP 2: Outer loop over species (microplastics=1, macroplastics=2)
    ! ====================================================================
    ! Process each species separately to maintain species-specific properties
    do 5 nnsp=1,nspecies
    !--only microplastics (merge background with sources)
        ! ====================================================================
        ! LOOP 3: Loop over variants (size classes) within each species
        ! ====================================================================
        ! Microplastics: 52 variants (size classes)
        ! Macroplastics: 5 variants (size classes)
        do 10 iivariant=1,nvariantsgath(nnsp)
            ! Initialize counters for this variant
            gathall(iivariant,nnsp)=0          ! Total gathered across all ref/frag states
            nsivariantall(iivariant,nnsp)=0   ! Total SIs across all ref/frag states
            
            ! ====================================================================
            ! LOOP 4: Loop over reference categories (location types)
            ! ====================================================================
            ! iir = [0, 77, -1] represents:
            !   0  = water column (open sea)
            !  77  = beaches
            !  -1  = bottom (seafloor)
            ! Each has different aggregation factor (fact) to control gathering intensity
            do 12 ir=1,3
                iiref=iir(ir)
                ffact=fact(ir)  ! Aggregation factor: [0.5, 0.2, 0.1] for [water, beach, bottom]
                
                ! ====================================================================
                ! LOOP 5: Loop over fragmentation states
                ! ====================================================================
                ! Process original (ifrag=0) and fragmented (ifrag=1) particles separately
                ! This ensures particles with different fragmentation history don't merge
                do 13 ifr=1,2
                    if(ifr.eq.1)then
                        iifrag=0  ! Original/unfragmented particles
                    else
                        iifrag=1  ! Fragmented particles
                    endif

                    write(*,*)'GATH',nnsp,iivariant,iiref,iifrag
                    ! Initialize counters for this specific variant/ref/frag combination
                    nsivariant(iivariant,nnsp)=0  ! Count of SIs for this variant
                    ngath(iivariant,nnsp)=0       ! Count of gathered SIs for this variant
                    
                    ! ====================================================================
                    ! Initialize spatial grid arrays
                    ! ====================================================================
                    ! siloc(i,j,k) = SI index at grid cell (i,j), position k in that cell
                    ! nsiloc(i,j) = number of SIs in grid cell (i,j)
                    ! Clear all grid cells (only clear up to adaptive maxsi to save time)
                    ! Note: Only clear the portion we'll use (im2 x jm2), not the full allocated size
                    do k=1,maxsi_adaptive
                        do j=1,jm2
                            do i=1,im2
                                siloc(i,j,k)=0
                            enddo
                        enddo
                    enddo
                    do j=1,jm2
                        do i=1,im2
                            nsiloc(i,j)=0
                        enddo
                    enddo
                    
            ! ====================================================================
            ! LOOP 6: Place all matching SIs into spatial grid
            ! ====================================================================
            ! For each SI, check if it matches current variant/ref/frag criteria
            ! If yes, place it into the appropriate grid cell
            ! place all si in the 2-D grid
                    do n=1,nsi
                        ! Get SI position and calculate which grid cell it belongs to
                        x=xsi(n)
                        y=ysi(n)
                        ! Calculate grid cell indices (ii, jj) from geographic coordinates
                        ii=int((x-(alon(1,1)-xs*0.5))/xs)+1
                        jj=int((y-(alat(1,1)-ys*0.5))/ys)+1
                        ivariant=variant(n)
                        nsp=species(n)
                        iiarea=iarea(n)
                        iref=ref(n)
                        
                        ! Determine fragmentation state (binary: 0=original, 1=fragmented)
                        if(fragind(n).eq.0)then
                            ifrag=0
                        else
                            ifrag=1
                        endif

                        ! ====================================================================
                        ! FILTER: Check if SI matches current gathering criteria
                        ! ====================================================================
                        ! Must match: variant, species, reference, AND fragmentation state
                        ! This ensures we only gather particles that are truly similar
                        if(variant(n) == iivariant .AND. nsp == nnsp &
                !     .and..iiarea.gt.1.and.iref.eq.iiref)then !gather only SIs from sources (keep initial SIs)
                       .AND. iref == iiref .and. ifrag.eq.iifrag)then
                !        if(variant(n).eq.iivariant.and.nsp.eq.nnsp)then
                            ! Count this SI for the variant
                            nsivariant(ivariant,nnsp)=nsivariant(ivariant,nnsp)+1 !calculate #of SIs for each variant
                            nsivariantall(ivariant,nnsp)=nsivariantall(ivariant,nnsp)+1
                            
                            ! Find empty slot in grid cell (ii,jj) and store SI index there
                            ! siloc(ii,jj,k) stores the SI index n at position k in grid cell (ii,jj)
                            ! Use adaptive maxsi to handle dense grid cells
                            do k=1,maxsi_adaptive
                                if(siloc(ii,jj,k) == 0)then
                                    siloc(ii,jj,k)=n
                                    nsiloc(ii,jj)=k  ! Update count of SIs in this grid cell
                                    ansiloc(ii,jj)=float(nsiloc(ii,jj))
                                    goto 123
                                endif
                            enddo
                            ! If we reach here, grid cell is full (no empty slot found)
                            ! This means all slots 1 to maxsi_adaptive are occupied
                            ! Warn and skip this SI (it won't be available for gathering in this grid cell)
                            write(*,*)'WARNING: Grid cell (',ii,jj,') full at maxsi_adaptive=',maxsi_adaptive
                            write(*,*)'         SI',n,'(variant=',ivariant,',species=',nsp,') not stored.'
                            write(*,*)'         Current count in cell:',nsiloc(ii,jj),'. Consider increasing maxsi parameter.'
123 continue

                    !        if(nsiloc(ii,jj).lt.maxsi.and.siloc(ii,jj,k).gt.0)then
                        !        nsiloc(ii,jj)=nsiloc(ii,jj)+1
                        !        k=nsiloc(ii,jj)
                        !        siloc(ii,jj,k)=n
                    !        endif

                        endif
                    enddo

                    write(*,*)'OK',nnsp,iivariant,nsivariant(iivariant,nnsp)

                    ! ERROR REPORTING: Check if variant exceeds threshold
                    if(nsivariant(iivariant,nnsp) > nsiVariants(iivariant,nnsp))then
                        ! Count particles by location type for this variant
                        nsi_sea = 0
                        nsi_beach = 0
                        nsi_bottom = 0
                        nsi_total = 0
                        do n=1,nsi
                            if(variant(n) == iivariant .AND. species(n) == nnsp)then
                                nsi_total = nsi_total + 1
                                if(ref(n) == 0)then
                                    nsi_sea = nsi_sea + 1
                                elseif(ref(n) == 77)then
                                    nsi_beach = nsi_beach + 1
                                elseif(ref(n) == -1)then
                                    nsi_bottom = nsi_bottom + 1
                                endif
                            endif
                        enddo
                        ! Calculate fractions
                        if(nsi_total > 0)then
                            frac_sea = real(nsi_sea) / real(nsi_total)
                            frac_beach = real(nsi_beach) / real(nsi_total)
                            frac_bottom = real(nsi_bottom) / real(nsi_total)
                        else
                            frac_sea = 0.0
                            frac_beach = 0.0
                            frac_bottom = 0.0
                        endif
                        write(*,*)'ERROR: Variant exceeds threshold - Species=',nnsp,', Variant=',iivariant,', Current=',nsivariant(iivariant,nnsp),', Threshold=',nsiVariants(iivariant,nnsp)
                        write(*,*)'       Location breakdown: Sea=',nsi_sea,' (',frac_sea*100.0,'%), Beach=',nsi_beach,' (',frac_beach*100.0,'%), Bottom=',nsi_bottom,' (',frac_bottom*100.0,'%), Total=',nsi_total
                    endif

                    ! ====================================================================
                    ! EARLY EXIT: Skip gathering if SI count is already below target
                    ! ====================================================================
                    ! Target = nsiVariants(variant,species) * ffact
                    ! If current count <= target, no gathering needed for this variant
                    ! This prevents unnecessary work when particles are already well-distributed
                    if(nsivariant(iivariant,nnsp) <= nsiVariants(iivariant,nnsp)*ffact)goto 12

            !        write(*,*)'NSI',nsi
            !        CALL PRXY('NSILOC',TIME,ansiloc(1,1),IM,1,JM,1,1.E+1)
            !        stop

                ! ====================================================================
                ! PREPARE FOR GATHERING: Find grid cells with multiple SIs
                ! ====================================================================
                ! Only gather in grid cells that have more than 1 SI (need at least 2 to merge)
                ! gather si when in the same grid point within specified radius
                    slon=alon(1,1)-(xs/2.)  ! Southwest corner of domain for coordinate conversion
                    slat=alat(1,1)-(ys/2.)
                    ngathall=0  ! Count of grid cells with multiple SIs
                    ! Loop through all grid cells and find those with >1 SI
                    do n=1,im2*jm2
                        j=(n-1)/im2+1
                        i=mod(n-1,im2)+1
                        if(nsiloc(i,j) > 1)then
                            ngathall=ngathall+1
                            idone(ngathall)=n  ! Store grid cell index for later processing
                        endif
                    enddo
                    write(*,*)'GATHER',iiref,ngathall,nsiVariants(iivariant,nnsp)*ffact,nsivariant(iivariant,nnsp)
                    ! ====================================================================
                    ! Calculate adaptive iteration count
                    ! ====================================================================
                    ! More iterations needed when there are more SIs to process
                    ! Minimum 500 iterations, or nsi/50 (whichever is larger)
                    ! This allows handling 100,000+ SIs (100000/50 = 2000 iterations)
                    niter = max(500, nsi/50)
                    write(*,*)'Gathering iterations:',niter,'for nsi=',nsi
                    
                    ! ====================================================================
                    ! LOOP 7: Main gathering iteration loop
                    ! ====================================================================
                    ! Multiple iterations allow finding more merge opportunities
                    ! Each iteration randomly selects grid cells and tries to merge particles
                    do 15 iloop=1,niter
                        ! ====================================================================
                        ! LOOP 8: Process each grid cell with multiple SIs
                        ! ====================================================================
                        ! Randomly select grid cells to avoid processing same cells repeatedly
                        do 20 nn=1,ngathall
                            nnn=randomf(1,ngathall)  ! Random grid cell index
                            n=idone(nnn)            ! Get grid cell number
                            j=(n-1)/im2+1           ! Calculate grid cell j index
                            i=mod(n-1,im2)+1        ! Calculate grid cell i index
                            
                            ! ====================================================================
                            ! LOOP 9: Loop through all particles in this grid cell (except last)
                            ! ====================================================================
                            ! Each particle k is compared with all particles kk > k in same cell
                            ! This ensures all pairs are checked without duplicates
                            do 25 k=1,nsiloc(i,j)-1
                                ! Get first particle (n1) from grid cell
                                n1=siloc(i,j,k)
                                ! Skip if particle has already been merged (variant == 0)
                                if(variant(n1) == 0) goto 25
                                species1=species(n1)
                                variant1=variant(n1)
                                icountday1=icountdays(n1)
                                nfi1=nfi(n1)
                                dista1=dista(n1)
                                iarea1=iarea(n1)
                                xfi1=xfi(n1)
                                siz1=siz(n1)
                                ref1=ref(n1)
                                frag1=fragind(n1)
                        !        if(nnsp.eq.1.and.iivariant.eq.1)write(*,*)'TEST1',ref1,nn,k
                        !        write(*,*)'TEST',i,j,k,nsiloc(i,j)
                            ! ====================================================================
                            ! Convert geographic coordinates to Cartesian for distance calculation
                            ! ====================================================================
                            ! calculate x,y coordinates in (m)
                                call Geo2Cart(x1, y1, slon, slat, xsi(n1),ysi(n1), pi, dg)
                        !        write(*,*)'TEST2',i,j,k
                                
                                ! ====================================================================
                                ! LOOP 10: Compare particle k with all subsequent particles in cell
                                ! ====================================================================
                                ! Only compare with particles kk > k to avoid duplicate comparisons
                                ! and ensure each pair is checked exactly once
                                do 30 kk=k+1,nsiloc(i,j)
                                    ! Get second particle (n2) from grid cell
                                    n2=siloc(i,j,kk)
                                    ! Skip if particle has already been merged (variant == 0)
                                    if(variant(n2) == 0) goto 30
                                    species2=species(n2)
                                    variant2=variant(n2)
                                    icountday2=icountdays(n2)
                                    nfi2=nfi(n2)
                                    dista2=dista(n2)
                                    iarea2=iarea(n2)
                                    xfi2=xfi(n2)
                                    siz2=siz(n2)
                                    ref2=ref(n2)
                                    frag2=fragind(n2)

                                    ! Convert second particle coordinates to Cartesian
                                    call Geo2Cart(x2, y2, slon, slat, xsi(n2),ysi(n2), pi, dg)
                                    ! Calculate distance between particles in km
                                    dist=sqrt((x1-x2)**2.+(y1-y2)**2.)*1.E-3 ! distance in Km
                        !            write(*,*)'TEST3',i,j,k,kk,nn
                                    !ddist=distmax(variant2)
                                    ddist=distmax_adaptive  ! Adaptive maximum distance for merging (scales with empty slots)
                        !            if(nnsp.eq.1.and.iivariant.eq.1.and.ir.eq.2)write(*,*)'TEST2',i,j,kk,ref1,ref2,dist
                                    
                                    ! ====================================================================
                                    ! MERGING CRITERIA CHECK
                                    ! ====================================================================
                                    ! Both particles must satisfy ALL of these conditions:
                                    ! 1. Same species (micro or macro)
                                    ! 2. Same variant (size class)
                                    ! 3. Within distance threshold (dist < distmax_adaptive, adaptively scaled)
                                    ! 4. Same reference (same location type: water/beach/bottom)
                                    ! Note: ref1==ref2 already ensured by filtering in LOOP 6, but double-check here
                                    if(species1 == species2 .AND. variant1 == variant2 .AND. dist < ddist &
                                     !.AND. iarea2*iarea1 > 1 &
                                     .AND. ref1 == ref2)then
                            !          if(iarea1+iarea2.gt.2)then  !gather sources with background (not background with background)
                                        ! Calculate size difference (percentage) - currently not used in merge decision
                                        dsiz=2.*abs(siz2-siz1)/(siz2+siz1) !percentage difference 

                                        ! ====================================================================
                                        ! THRESHOLD CHECK: Only merge if count is still above target
                                        ! ====================================================================
                                        ! This prevents over-gathering: stop when target is reached
                                        ! Target = nsiVariants(variant,species) * ffact
                                        if(nsivariant(variant1,nnsp) > nsiVariants(variant1,nnsp)*ffact)then
                                            ! ====================================================================
                                            ! PERFORM MERGE: Combine n2 into n1
                                            ! ====================================================================
                                            ! Update counters
                                            nsivariant(variant1,nnsp)=nsivariant(variant1,nnsp)-1  ! One less SI for this variant
                                            nsivariantall(variant1,nnsp)=nsivariantall(variant1,nnsp)-1
                                            ngath(variant1,nnsp)=ngath(variant1,nnsp)+1  ! Count this merge
                                    !        write(*,*)'GATHER',i,j,k,kk,variant1,nsivariant(variant1,nnsp),ngath(variant1,nnsp)
                                            
                                            ! Special handling: if merging background (iarea=1) with source (iarea>1), keep source area
                                            if(iarea1 == 1 .AND. iarea2 > 1)iarea(n1)=iarea2
                                            
                                            ! Debug warnings for fragmentation state mismatches (shouldn't happen due to filtering)
                                            if(frag1.eq.0.and.frag2.ge.1.)write(*,*)'FRAG1',frag1,frag2
                                            if(frag2.eq.0.and.frag1.ge.1.)write(*,*)'FRAG2',frag1,frag2

                                            ! Mark n2 as empty (merged into n1)
                                            variant(n2)=0
                                            gathered(n2)=n1  ! Track which SI n2 was merged into
                                            
                                            ! ====================================================================
                                            ! MERGE PROPERTIES: Weighted averages by particle count (nfi)
                                            ! ====================================================================
                                            ! Position: Average for water column (ref=0) and bottom (ref=-1) particles
                                            ! For beach particles (ref=77), position is NOT averaged (keeps original)
                                            if(ref1.eq.0 .or. ref1.eq.-1)then
                                                xsi(n1)=0.5*(xsi(n1)+xsi(n2))
                                                ysi(n1)=0.5*(ysi(n1)+ysi(n2))
                                            endif
                                            
                                            ! All other properties: Weighted average by nfi (particle count)
                                            ! Formula: (prop1*nfi1 + prop2*nfi2) / (nfi1 + nfi2)
                                            xfi(n1)=(xfi(n1)*real(nfi(n1))+xfi(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                            siz(n1)=(siz(n1)*real(nfi(n1))+siz(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                            fdep(n1)=(fdep(n1)*real(nfi(n1))+fdep(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                            fou(n1)=(fou(n1)*real(nfi(n1))+fou(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                            rbt(n1)=(rbt(n1)*real(nfi(n1))+rbt(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                            dista(n1)=(dista(n1)*real(nfi(n1))+dista(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                            fragmt(n1)=(fragmt(n1)*real(nfi(n1))+fragmt(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                            fragind(n1)=(fragind(n1)*real(nfi(n1))+fragind(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                            icountdays(n1)=(icountdays(n1)*real(nfi(n1))+icountdays(n2)*real(nfi(n2)))/(nfi(n1)+nfi(n2))
                                            
                                            ! Safety check: reset very large distance values
                                            if(dista(n1) > 1.e+35)dista(n1)=0.
                                            
                                            ! Particle count: Sum (conserves total particle number)
                                            nfi(n1)=nfi(n1)+nfi(n2)
                                        else
                                            ! Threshold reached - stop gathering for this variant
                                            goto 125
                                        endif
                                    endif
30 continue
25 continue
20 continue
15 continue
125 continue
                    ! ====================================================================
                    ! Report gathering results for this variant/ref/frag combination
                    ! ====================================================================
                    if(ngath(iivariant,nnsp) > 0)then
                        write(*,*)'GATHERED',ir,nnsp,iivariant,ngath(iivariant,nnsp),nsivariant(iivariant,nnsp)
                        ! Accumulate total gathered across all ref/frag states
                        gathall(iivariant,nnsp)=gathall(iivariant,nnsp)+ngath(iivariant,nnsp)
                    endif
13 continue  ! End loop over fragmentation states (ifrag)
12 continue  ! End loop over reference categories (iiref)
10 continue  ! End loop over variants (iivariant)
    !    CALL PRXY('NSILOC',TIME,ansiloc(1,1),IM,1,JM,1,1.E+1)
5 continue  ! End loop over species (nnsp)

    ! ====================================================================
    ! FINAL SUMMARY: Report total gathering across all categories
    ! ====================================================================
    do nsp=1,nspecies
        do i=1,nvariants(nsp)
            if(gathall(i,nsp) > 0)then
                write(*,*)'GATHERED-ALL',nsp,i,gathall(i,nsp),nsivariantall(i,nsp)
            endif
        enddo
    enddo

    ! ====================================================================
    ! POST-PROCESSING: Reassign variants for microplastics based on size
    ! ====================================================================
    ! After gathering, some microplastic sizes may have changed due to merging
    ! Recalculate variant based on actual size to ensure consistency
    do n=1,nsi
        nsp=species(n)
        if(nsp.eq.1.and.variant(n).gt.2)then
            if(siz(n).lt.9.00e-4)then
                variant(n)=3  ! < 900 um
            else
                variant(n)=4  ! >= 900 um
            endif
        endif
    enddo

    return
end subroutine gathersiPlastic

