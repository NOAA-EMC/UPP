! This is a test program for UPP.
!
! This program tests the CALWXT_BOURG_POST() subroutine.
!
! The CALWXT_BOURG_POST() subroutine has branches that depend on the outcome
! of random_number(). Tests for those branches will be less robust and the outcome
! of the test code coverage calculation will be inconsistent. 
!
! Alyson Stahl, 11/2026
program test_calwxt_bourg
    implicit none
    ! 
    integer :: res = 0
    !
    interface
        subroutine CALWXT_BOURG_POST(im, ista_2l, iend_2u, ista, iend, jm, &
                                    jsta_2l, jend_2u, jsta, jend, lm, lp1, &
                                    iseed, g, pthresh, t, q, pmid, pint, lmh, &
                                    prec, zint, ptype, me)
            integer, intent(in):: im, jm, jsta_2l, jend_2u, jsta, jend, lm, lp1, &
                                 iseed, me, ista_2l, iend_2u, ista, iend  
            real, intent(in):: g, pthresh
            real, intent(in), dimension(ista_2l:iend_2u,jsta_2l:jend_2u,lm)  :: t, q, pmid
            real, intent(in), dimension(ista_2l:iend_2u,jsta_2l:jend_2u,lp1) :: pint, zint
            real, intent(in), dimension(ista_2l:iend_2u,jsta_2l:jend_2u)     :: lmh, prec  
            integer, intent(out) :: ptype(ista:iend,jsta:jend)  
        end subroutine CALWXT_BOURG_POST
    end interface

    call test_snow_and_rain(res)
    if (res .ne. 0) stop 10

    call test_ice_pellets_and_rain(res)
    if (res .ne. 0) stop 20

    call test_freezing_rain_and_rain(res)
    if (res .ne. 0) stop 30
    
    call test_areane_transition_no_melting(res)
    if (res .ne. 0) stop 40

    call test_areane_transition_melting(res)
    if (res .ne. 0) stop 50

    call test_areane_transition_melting_transition(res)
    if (res .ne. 0) stop 60

    call test_no_precipitation(res)
    if (res .ne. 0) stop 70

    print *, "SUCCESS!"

contains
    subroutine test_snow_and_rain(res)
        integer, parameter :: ntests = 10, nlevs = 3
        integer, intent(inout) :: res
        !
        integer :: ista = 1, ista_2l = 1
        integer :: im = 1, iend = 1, iend_2u = 1
        integer :: jsta = 1, jsta_2l = 1
        !
        integer :: jm, jend, jend_2u
        integer :: lm, lp1, iseed
        !
        integer :: me = 0 ! unused in the subroutine
        real :: g, pthresh
        real, dimension(1, ntests, nlevs) :: t, q, pmid
        real, dimension(1, ntests, nlevs+1) :: pint, zint
        real, dimension(1, ntests) :: lmh, prec
        integer, dimension(1, ntests) :: ptype
        ! 
        integer :: k

        ! These tests exercise the areape < 2.0 regime. 
        ! The outcome for ptype is either snow (1) or rain (8).

        jm = ntests
        jend = jm
        jend_2u = jm

        lm = nlevs
        lp1 = lm + 1

        iseed = 1
        g = 9.81

        pthresh = 1.0e-6
        prec = 1.0e-4
        lmh = 3.0
        q = 0.003

        pmid(:, :, 1) = 67500.0
        pmid(:, :, 2) = 80000.0
        pmid(:, :, 3) = 92500.0

        pint(:, :, 1) = 60000.0
        pint(:, :, 2) = 75000.0
        pint(:, :, 3) = 85000.0
        pint(:, :, 4) = 100000.0

        zint(:, :, 1) = 3000.0
        zint(:, :, 2) = 2000.0
        zint(:, :, 3) = 1000.0
        zint(:, :, 4) = 0.0

        t(:, :, 1) = 250.0
        t(:, :, 2) = 260.0

        ! Test Case 1: surfw < 5.6 => ptype = 1 (snow)
        t(1, 1, 3) = 272.15

        ! Test Case 2: surfw > 13.2 => ptype = 8 (rain)
        t(1, 2, 3) = 274.15

        ! Test Case 3: surfw transition zone => ptype = 1 (snow) or 8 (rain)
        ! Case run multiple times for increased chances of getting both randomized outcomes.
        t(:, 3:ntests, 3) = 273.40

        call CALWXT_BOURG_POST(im, ista_2l, iend_2u, ista, iend, jm, &
                            jsta_2l, jend_2u, jsta, jend, lm, lp1, &
                            iseed, g, pthresh, t, q, pmid, pint, lmh, &
                            prec, zint, ptype, me)

        if (ptype(1,1) .ne. 1) then
            print *, "Test Case 1 failed. Expected ptype = 1, but got: ", ptype(1,1) 
            res = 1
        end if

        if (ptype(1,2) .ne. 8) then
            print *, "Test Case 2 failed. Expected ptype = 8, but got: ", ptype(1,2) 
            res = 1
        end if

        do k = 3, ntests
            if (ptype(1,k) .ne. 1 .and. ptype(1,k) .ne. 8) then
                print *, "Test Case ", k, " failed. Expected ptype = 1 or 8, but got: ", ptype(1,k) 
                res = 1
            end if
        end do
    end subroutine test_snow_and_rain

    subroutine test_ice_pellets_and_rain(res)
        integer, parameter :: ntests = 10, nlevs = 3
        integer, intent(inout) :: res
        !
        integer :: ista = 1, ista_2l = 1
        integer :: im = 1, iend = 1, iend_2u = 1
        integer :: jsta = 1, jsta_2l = 1
        !
        integer :: jm, jend, jend_2u
        integer :: lm, lp1, iseed
        !
        integer :: me = 0 ! unused in the subroutine
        real :: g, pthresh
        real, dimension(1, ntests, nlevs) :: t, q, pmid
        real, dimension(1, ntests, nlevs+1) :: pint, zint
        real, dimension(1, ntests) :: lmh, prec
        integer, dimension(1, ntests) :: ptype
        ! 
        integer :: k

        ! These tests exercise the regime where areape >= 2.0 and areane > 66.0+0.66*areape
        ! The outcome for ptype is either ice pellets (2) or rain (8)

        jm = ntests
        jend = jm
        jend_2u = jm

        lm = nlevs
        lp1 = lm + 1

        iseed = 1
        g = 9.81

        pthresh = 1.0e-6
        prec = 1.0e-4
        lmh = 3.0
        q = 0.005

        pmid(:, :, 1) = 70000.0
        pmid(:, :, 2) = 80000.0
        pmid(:, :, 3) = 90000.0

        pint(:, :, 1) = 60000.0
        pint(:, :, 2) = 75000.0
        pint(:, :, 3) = 85000.0
        pint(:, :, 4) = 100000.0

        zint(:, :, 1) = 3000.0
        zint(:, :, 2) = 2000.0
        zint(:, :, 3) = 1000.0
        zint(:, :, 4) = 0.0

        t(:, :, 1) = 280.0
        t(:, :, 2) = 260.0

        ! Test Case 1: surfw < 5.6 => ptype = 2 (ice pellets)
        t(1, 1, 3) = 273.2

        ! Test Case 2: surfw > 13.2 => ptype = 8 (rain)
        t(1, 2, 3) = 280.0

        ! Test Case 3: surfw transition zone => ptype = 2 (ice pellets) or 8 (rain)
        ! Case run multiple times for increased chances of getting both randomized outcomes.
        t(1, 3:ntests, 3) = 273.45

        call CALWXT_BOURG_POST(im, ista_2l, iend_2u, ista, iend, jm, &
                            jsta_2l, jend_2u, jsta, jend, lm, lp1, &
                            iseed, g, pthresh, t, q, pmid, pint, lmh, &
                            prec, zint, ptype, me)

        if (ptype(1,1) .ne. 2) then
            print *, "Test Case 1 failed. Expected ptype = 2, but got: ", ptype(1,1) 
            res = 1
        end if

        if (ptype(1,2) .ne. 8) then
            print *, "Test Case 2 failed. Expected ptype = 8, but got: ", ptype(1,2) 
            res = 1
        end if

        do k = 3, ntests
            if (ptype(1,k) .ne. 2 .and. ptype(1,k) .ne. 8) then
                print *, "Test Case ", k, " failed. Expected ptype = 2 or 8, but got: ", ptype(1,k) 
                res = 1
            end if
        end do
    end subroutine test_ice_pellets_and_rain

    subroutine test_freezing_rain_and_rain(res)
        integer, parameter :: ntests = 3, nlevs = 3
        integer, intent(inout) :: res
        !
        integer :: ista = 1, ista_2l = 1
        integer :: im = 1, iend = 1, iend_2u = 1
        integer :: jsta = 1, jsta_2l = 1
        !
        integer :: jm, jend, jend_2u
        integer :: lm, lp1, iseed
        !
        integer :: me = 0 ! unused in the subroutine
        real :: g, pthresh
        real, dimension(1, ntests, nlevs) :: t, q, pmid
        real, dimension(1, ntests, nlevs+1) :: pint, zint
        real, dimension(1, ntests) :: lmh, prec
        integer, dimension(1, ntests) :: ptype
        ! 

        ! These tests exercise the regime where areape >= 2.0 and areane < 46.0+0.66*areape
        ! The outcome for ptype is either freezing rain (4) or rain (8)

        jm = ntests
        jend = jm
        jend_2u = jm

        lm = nlevs
        lp1 = lm + 1

        iseed = 1
        g = 9.81

        pthresh = 1.0e-6
        prec = 1.0e-4
        lmh = 3.0
        q = 0.005

        pmid(:, :, 1) = 70000.0
        pmid(:, :, 2) = 80000.0
        pmid(:, :, 3) = 90000.0

        pint(:, :, 1) = 60000.0
        pint(:, :, 2) = 75000.0
        pint(:, :, 3) = 85000.0
        pint(:, :, 4) = 100000.0

        zint(:, :, 1) = 3000.0
        zint(:, :, 2) = 2000.0
        zint(:, :, 3) = 1000.0
        zint(:, :, 4) = 0.0

        t(:, :, 1) = 280.0
        t(:, :, 2) = 270.15

        ! Test Case 1: tlmhk < 273.15 => ptype = 4 (freezing rain)
        t(1, 1, 3) = 272.15

        ! Test Case 2: tlmhk > 273.15 => ptype = 8 (rain)
        t(1, 2, 3) = 274.15

        ! Test Case 3: tlmhk = 273.15 => ptype = 8 (rain) 
        t(1, 3, 3) = 273.15

        call CALWXT_BOURG_POST(im, ista_2l, iend_2u, ista, iend, jm, &
                            jsta_2l, jend_2u, jsta, jend, lm, lp1, &
                            iseed, g, pthresh, t, q, pmid, pint, lmh, &
                            prec, zint, ptype, me)


        if (ptype(1,1) .ne. 4) then
            print *, "Test Case 1 failed. Expected ptype = 4, but got: ", ptype(1,1) 
            res = 1
        end if

        if (ptype(1,2) .ne. 8) then
            print *, "Test Case 2 failed. Expected ptype = 8, but got: ", ptype(1,2) 
            res = 1
        end if

        if (ptype(1,3) .ne. 8) then
            print *, "Test Case 3 failed. Expected ptype = 8, but got: ", ptype(1,2) 
            res = 1
        end if

    end subroutine test_freezing_rain_and_rain

    subroutine test_areane_transition_no_melting(res)
        integer, parameter :: ntests = 10, nlevs = 3
        integer, intent(inout) :: res
        !
        integer :: ista = 1, ista_2l = 1
        integer :: im = 1, iend = 1, iend_2u = 1
        integer :: jsta = 1, jsta_2l = 1
        !
        integer :: jm, jend, jend_2u
        integer :: lm, lp1, iseed
        !
        integer :: me = 0 ! unused in the subroutine
        real :: g, pthresh
        real, dimension(1, ntests, nlevs) :: t, q, pmid
        real, dimension(1, ntests, nlevs+1) :: pint, zint
        real, dimension(1, ntests) :: lmh, prec
        integer, dimension(1, ntests) :: ptype
        ! 
        integer :: k

        ! These tests exercise the regime where
        !   - areape >= 2.0 
        !   - 46.0+0.66*areape <= areane <= 66.0+0.66*areape (transition zone)
        !   - tlmhk < 273.15
        ! The outcome for ptype is either ice pellets (2) or freezing rain (4)

        ! This test runs a single set of inputs multiple times for increased chances of getting 
        ! both randomized outcomes.

        jm = ntests
        jend = jm
        jend_2u = jm

        lm = nlevs
        lp1 = lm + 1

        iseed = 1
        g = 9.81

        pthresh = 1.0e-6
        prec = 1.0e-4
        lmh = 3.0
        q = 0.005

        pmid(:, :, 1) = 70000.0
        pmid(:, :, 2) = 80000.0
        pmid(:, :, 3) = 90000.0

        pint(:, :, 1) = 60000.0
        pint(:, :, 2) = 75000.0
        pint(:, :, 3) = 85000.0
        pint(:, :, 4) = 100000.0

        zint(:, :, 1) = 3000.0
        zint(:, :, 2) = 2000.0
        zint(:, :, 3) = 1000.0
        zint(:, :, 4) = 0.0

        t(:, :, 1) = 280.0
        t(:, :, 2) = 270.15
        t(:, :, 3) = 270.15

        call CALWXT_BOURG_POST(im, ista_2l, iend_2u, ista, iend, jm, &
                            jsta_2l, jend_2u, jsta, jend, lm, lp1, &
                            iseed, g, pthresh, t, q, pmid, pint, lmh, &
                            prec, zint, ptype, me)

        do k = 1, ntests
            if (ptype(1,k) .ne. 2 .and. ptype(1,k) .ne. 4) then
                print *, "Test Case ", k, " failed. Expected ptype = 2 or 4, but got: ", ptype(1,k) 
                res = 1
            end if
        end do
    end subroutine test_areane_transition_no_melting

    subroutine test_areane_transition_melting(res)
        integer, parameter :: ntests = 10, nlevs = 3
        integer, intent(inout) :: res
        !
        integer :: ista = 1, ista_2l = 1
        integer :: im = 1, iend = 1, iend_2u = 1
        integer :: jsta = 1, jsta_2l = 1
        !
        integer :: jm, jend, jend_2u
        integer :: lm, lp1, iseed
        !
        integer :: me = 0 ! unused in the subroutine
        real :: g, pthresh
        real, dimension(1, ntests, nlevs) :: t, q, pmid
        real, dimension(1, ntests, nlevs+1) :: pint, zint
        real, dimension(1, ntests) :: lmh, prec
        integer, dimension(1, ntests) :: ptype
        ! 
        integer :: k

        ! These tests exercise the regime where
        !   - areape >= 2.0 
        !   - 46.0+0.66*areape <= areane <= 66.0+0.66*areape (transition zone)
        !   - tlmhk > 273.15
        !   - surfw > 13.2
        ! The outcome for ptype is always rain (8), but it can be returned in different randomized paths.

        ! This test runs a single set of inputs multiple times for increased chances of getting 
        ! both randomized outcomes.

        jm = ntests
        jend = jm
        jend_2u = jm

        lm = nlevs
        lp1 = lm + 1

        iseed = 1
        g = 9.81

        pthresh = 1.0e-6
        prec = 1.0e-4
        lmh = 3.0
        q = 0.005

        pmid(:, :, 1) = 70000.0
        pmid(:, :, 2) = 80000.0
        pmid(:, :, 3) = 90000.0

        pint(:, :, 1) = 60000.0
        pint(:, :, 2) = 75000.0
        pint(:, :, 3) = 85000.0
        pint(:, :, 4) = 100000.0

        zint(:, :, 1) = 3000.0
        zint(:, :, 2) = 2000.0
        zint(:, :, 3) = 1000.0
        zint(:, :, 4) = 0.0
        
        t(:, :, 1) = 280.0
        t(:, :, 2) = 267.15
        t(:, :, 3) = 274.15

        call CALWXT_BOURG_POST(im, ista_2l, iend_2u, ista, iend, jm, &
                            jsta_2l, jend_2u, jsta, jend, lm, lp1, &
                            iseed, g, pthresh, t, q, pmid, pint, lmh, &
                            prec, zint, ptype, me)

        do k = 1, ntests
            if (ptype(1,k) .ne. 8) then
                print *, "Test Case ", k, " failed. Expected ptype = 8, but got: ", ptype(1,k) 
                res = 1
            end if
        end do

    end subroutine test_areane_transition_melting

    subroutine test_areane_transition_melting_transition(res)
        integer, parameter :: ntests = 20, nlevs = 3
        integer, intent(inout) :: res
        !
        integer :: ista = 1, ista_2l = 1
        integer :: im = 1, iend = 1, iend_2u = 1
        integer :: jsta = 1, jsta_2l = 1
        !
        integer :: jm, jend, jend_2u
        integer :: lm, lp1, iseed
        !
        integer :: me = 0 ! unused in the subroutine
        real :: g, pthresh
        real, dimension(1, ntests, nlevs) :: t, q, pmid
        real, dimension(1, ntests, nlevs+1) :: pint, zint
        real, dimension(1, ntests) :: lmh, prec
        integer, dimension(1, ntests) :: ptype
        ! 
        integer :: k

        ! These tests exercise the regime where
        !   - areape >= 2.0 
        !   - 46.0+0.66*areape <= areane <= 66.0+0.66*areape (transition zone)
        !   - 5.6 <= surfw <= 13.2 (transition)
        ! The outcome for ptype is either ice pellets (2) or rain (8)

        ! This test runs a single set of inputs multiple times for increased chances of getting 
        ! both randomized outcomes.

        jm = ntests
        jend = jm
        jend_2u = jm

        lm = nlevs
        lp1 = lm + 1

        iseed = 1
        g = 9.81

        pthresh = 1.0e-6
        prec = 1.0e-4
        lmh = 3.0
        q = 0.005

        pmid(:, :, 1) = 70000.0
        pmid(:, :, 2) = 80000.0
        pmid(:, :, 3) = 90000.0

        pint(:, :, 1) = 60000.0
        pint(:, :, 2) = 75000.0
        pint(:, :, 3) = 85000.0
        pint(:, :, 4) = 100000.0

        zint(:, :, 1) = 3000.0
        zint(:, :, 2) = 2000.0
        zint(:, :, 3) = 1000.0
        zint(:, :, 4) = 0.0

        t(:, :, 1) = 280.0
        t(:, :, 2) = 267.15
        t(:, :, 3) = 273.40

        call CALWXT_BOURG_POST(im, ista_2l, iend_2u, ista, iend, jm, &
                            jsta_2l, jend_2u, jsta, jend, lm, lp1, &
                            iseed, g, pthresh, t, q, pmid, pint, lmh, &
                            prec, zint, ptype, me)

        do k = 1, ntests
            if (ptype(1,k) .ne. 2 .and. ptype(1,k) .ne. 8) then
                print *, "Test Case ", k, " failed. Expected ptype = 2 or 8, but got: ", ptype(1,k) 
                res = 1
            end if
        end do
    end subroutine test_areane_transition_melting_transition

    subroutine test_no_precipitation(res)
        integer, parameter :: ntests = 4, nlevs = 3
        integer, intent(inout) :: res
        !
        integer :: ista = 1, ista_2l = 1
        integer :: im = 1, iend = 1, iend_2u = 1
        integer :: jsta = 1, jsta_2l = 1
        !
        integer :: jm, jend, jend_2u
        integer :: lm, lp1, iseed
        !
        integer :: me = 0 ! unused in the subroutine
        real :: g, pthresh
        real, dimension(1, ntests, nlevs) :: t, q, pmid
        real, dimension(1, ntests, nlevs+1) :: pint, zint
        real, dimension(1, ntests) :: lmh, prec
        integer, dimension(1, ntests) :: ptype
        ! 
        integer :: k

        ! These tests exercise the regime where prec <= pthresh.
        ! The outcome for ptype is always 0 (no precipitation)

        jm = ntests
        jend = jm
        jend_2u = jm

        lm = nlevs
        lp1 = lm + 1

        iseed = 1
        g = 9.81
        pthresh = 1.0e-6
        prec = 0.0
        lmh = 3.0
        q = 0.005

        pmid(:, :, 1) = 70000.0
        pmid(:, :, 2) = 80000.0
        pmid(:, :, 3) = 90000.0

        pint(:, :, 1) = 60000.0
        pint(:, :, 2) = 75000.0
        pint(:, :, 3) = 85000.0
        pint(:, :, 4) = 100000.0

        zint(:, :, 1) = 3000.0
        zint(:, :, 2) = 2000.0
        zint(:, :, 3) = 1000.0
        zint(:, :, 4) = 0.0

        ! For all test cases, prec < pthresh.

        ! Test Case 1: If prec > pthresh, code would enter areape < 2.0 block.
        t(:, 1, :) = 267.15

        ! Test Case 2: If prec > pthresh, code would enter areape >= 2.0 
        ! and areane > 66.0+0.66*areape block
        t(:, 2, 1) = 280.0
        t(:, 2, 2) = 267.15
        t(:, 2, 3) = 267.15

        ! Test Case 3: If prec > pthresh, code would enter areape >= 2.0 
        ! and areane < 46.0+0.66*areape block
        t(:, 3, 1) = 280.0
        t(:, 3, 2) = 273.40
        t(:, 3, 3) = 270.15

        ! Test Case 4: If prec > pthresh, code would enter areape >= 2.0 
        ! and 46.0+0.66*areape <= areane <= 66.0+0.66*areape block
        t(:, 4, 1) = 280.0
        t(:, 4, 2) = 273.40
        t(:, 4, 3) = 267.15

        call CALWXT_BOURG_POST(im, ista_2l, iend_2u, ista, iend, jm, &
                            jsta_2l, jend_2u, jsta, jend, lm, lp1, &
                            iseed, g, pthresh, t, q, pmid, pint, lmh, &
                            prec, zint, ptype, me)

        do k = 1, ntests
            if (ptype(1,k) .ne. 0) then
                print *, "Test Case ", k, " failed. Expected ptype = 0, but got: ", ptype(1,k) 
                res = 1
            end if
        end do
    end subroutine test_no_precipitation
end program test_calwxt_bourg
