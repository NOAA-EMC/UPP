! This is a test program for UPP.
!
! This program tests the ALLOCATE_ALL() and DE_ALLOCATE() subroutines.
!
! These routines allocate/deallocate A LOT of arrays. For efficiency, this test
! program just verifies that the conditionally allocated arrays are allocated/deallocated
! correctly and that certain options allocate the expected arrays. 
!
! Alyson Stahl, 12/2026
program test_alloc_dealloc
    use allocate_all_upp_mod 
    use de_allocate_upp_mod
    !
    use vrbls4d
    use vrbls3d
    use vrbls2d
    use ctlblk_mod
    implicit none

    real, parameter :: tol = 1e-6
    integer :: res = 0

    ! Give distinct values to bounds so that we can test the expected one is being used:
    ! Lower bounds
    ista_2l = 2
    jsta_2l = 3
    
    ! Upper bounds
    iend_2u = 3
    jend_2u = 4
    jvend_2u = 5
    lm = 6
    lp1 = 7
    nsoil = 8

    ! Other inputs
    me = 1
    SPVAL = 9.9e10

    d3d_on = .false.
    gtg_on = .false.
    aqf_on = .false.
    gocart_on = .false.
    gccpp_on = .false.
    nasa_on = .false.
    d2d_chem = .false.

    ! Test Case 1: All options off. No conditional arrays allocated/deallocated
    call run_test(res)

    if (res .ne. 0) stop 10

    ! Test Case 2: Only d3d_on = True
    ! Allocates/deallocates arrays for dynamic 3D fields from GFS
    d3d_on = .true.
    call run_test(res)

    if (res .ne. 0) stop 11
    d3d_on = .false.

    ! Test Case 3: Only gtg_on = True
    ! Allocates/deallocates arrays for GTG
    gtg_on = .true.
    call run_test(res)

    if (res .ne. 0) stop 12
    gtg_on = .false.

    ! Test Case 4: Only aqf_on = True
    ! Allocates/deallocates arrays for Air Quality Forecasting
    aqf_on = .true.
    call run_test(res)

    if (res .ne. 0) stop 13
    aqf_on = .false.

    ! Tests 5-19 test all combinations of gocart_on, gccpp_on, nasa_on and d2d_chem.
    ! Some of these options should only work if others also enabled.

    ! Test Case 5: Only gocart_on = True
    ! Allocates/deallocates shared aerosol arrays
    gocart_on = .true.
    call run_test(res)

    if (res .ne. 0) stop 14
    gocart_on = .false.

    ! Test Case 6: Only gccpp_on = True
    ! Allocates/deallocates shared aerosol arrays
    gccpp_on = .true.
    call run_test(res)

    if (res .ne. 0) stop 15
    gccpp_on = .false.

    ! Test Case 7: Only nasa_on = True
    ! Allocates/deallocates shared aerosol and NASA GOCART arrays
    nasa_on = .true.
    call run_test(res)

    if (res .ne. 0) stop 16
    nasa_on = .false.

    ! Test Case 8: Only d2d_chem = True
    ! No conditional arrays are allocated. This option requires gocart_on, gccpp_on, or nasa_on to be True.
    d2d_chem = .true.
    call run_test(res)

    if (res .ne. 0) stop 17
    d2d_chem = .false.

    ! Test Case 9: gocart_on = True and gccpp_on = True
    ! Allocates/deallocates shared aerosol arrays
    gocart_on = .true.
    gccpp_on = .true.
    call run_test(res)

    if (res .ne. 0) stop 18
    gocart_on = .false.
    gccpp_on = .false.

    ! Test Case 10: gocart_on = True and nasa_on = True
    ! Allocates/deallocates shared aerosol and NASA GOCART arrays
    gocart_on = .true.
    nasa_on = .true.
    call run_test(res)

    if (res .ne. 0) stop 19
    gocart_on = .false.
    nasa_on = .false.

    ! Test Case 11: gocart_on = True and d2d_chem = True
    ! Allocates/deallocates shared aerosol and 2D aerosol/chemical tracer arrays
    gocart_on = .true.
    d2d_chem = .true.
    call run_test(res)

    if (res .ne. 0) stop 20
    gocart_on = .false.
    d2d_chem = .false.
    ! Test Case 12: gccpp_on = True and nasa_on = True
    ! Allocates/deallocates shared aerosol arrays and NASA GOCART arrays
    gccpp_on = .true.
    nasa_on = .true.

    call run_test(res)

    if (res .ne. 0) stop 21
    gccpp_on = .false.
    nasa_on = .false.
    
    ! Test Case 13: gccpp_on = True and d2d_chem = True
    ! Allocates/deallocates shared aerosol arrays and 2D aerosol/chemical tracer arrays
    gccpp_on = .true.
    d2d_chem = .true.
    call run_test(res)

    if (res .ne. 0) stop 22
    gccpp_on = .false.
    d2d_chem = .false.

    ! Test Case 14: nasa_on = True and d2d_chem = True
    ! Allocates/deallocates shared aerosol, NASA GOCART, and 2D aerosol/chemical tracer arrays
    nasa_on = .true.
    d2d_chem = .true.
    call run_test(res)

    if (res .ne. 0) stop 23
    nasa_on = .false.
    d2d_chem = .false.

    ! Test Case 15: gocart_on = True, gccpp_on = True, and nasa_on = True
    ! Allocates/deallocates shared aerosol arrays and NASA GOCART arrays
    gocart_on = .true.
    gccpp_on = .true.
    nasa_on = .true.
    call run_test(res)

    if (res .ne. 0) stop 24
    gocart_on = .false.
    gccpp_on = .false.
    nasa_on = .false.
    
    ! Test Case 16: gocart_on = True, gccpp_on = True and d2d_chem = True
    ! Allocates/deallocates shared aerosol arrays and 2D aerosol/chemical tracer arrays
    gocart_on = .true.
    gccpp_on = .true.
    d2d_chem = .true.
    call run_test(res)

    if (res .ne. 0) stop 25
    gocart_on = .false.
    gccpp_on = .false.
    d2d_chem = .false.
    
    ! Test Case 17: gocart_on = True, nasa_on = True and d2d_chem = True
    ! Allocates/deallocates shared aerosol, NASA GOCART, and 2D aerosol/chemical tracer arrays
    gocart_on = .true.
    nasa_on = .true.
    d2d_chem = .true.
    call run_test(res)

    if (res .ne. 0) stop 26
    gocart_on = .false.
    nasa_on = .false.
    d2d_chem = .false.

    ! Test Case 18: gccpp_on = True, nasa_on = True and d2d_chem = True
    ! Allocates/deallocates shared aerosol, NASA GOCART, and 2D aerosol/chemical tracer arrays
    gccpp_on = .true.
    nasa_on = .true.
    d2d_chem = .true.
    call run_test(res)

    if (res .ne. 0) stop 27
    gccpp_on = .false.
    nasa_on = .false.
    d2d_chem = .false.

    ! Test Case 19: gocart_on = True, gccpp_on = True, nasa_on = True and d2d_chem = True
    ! Allocates/deallocates shared aerosol, NASA GOCART, and 2D aerosol/chemical tracer arrays
    gocart_on = .true.
    gccpp_on = .true.
    nasa_on = .true.
    d2d_chem = .true.
    call run_test(res)

    if (res .ne. 0) stop 28
    gocart_on = .false.
    gccpp_on = .false.
    nasa_on = .false.
    d2d_chem = .false.

    print *, "SUCCESS!"
contains
    subroutine run_test(res)
        integer, intent(inout) :: res
        integer :: alloc_res, dealloc_res
        logical :: shared_on

        call ALLOCATE_ALL()

        shared_on = gocart_on .or. gccpp_on .or. nasa_on

        alloc_res = 0
        call check_d3d_arrays_alloc(d3d_on, alloc_res)
        if (alloc_res .ne. 0) then
            print *, "Check failed d3d_on = ", d3d_on
            res = 1
        end if

        alloc_res = 0
        call check_gtg_arrays_alloc(gtg_on, alloc_res)
        if (alloc_res .ne. 0) then
            print *, "Check failed for gtg_on = ", gtg_on
            res = 1
        end if

        alloc_res = 0
        call check_shared_gocart_gccpp_nasa_arrays_alloc(shared_on, alloc_res)
        if (alloc_res .ne. 0) then
            print *, "Check failed for gocart_on = ", gocart_on, ", gccpp_on = ", &
                gccpp_on, ", and nasa_on = ", nasa_on 
            res = 1
        end if

        alloc_res = 0
        call check_nasa_arrays_alloc(nasa_on, alloc_res)
        if (alloc_res .ne. 0) then
            print *, "Check failed for nasa_on = ", nasa_on
            res = 1
        end if

        alloc_res = 0
        call check_d2d_chem_arrays_alloc(shared_on .and. d2d_chem, alloc_res)
        if (alloc_res .ne. 0) then
            print *, "Check failed for d2d_chem = ", d2d_chem, " with gocart_on = ", &
                gocart_on, ", gccpp_on = ", gccpp_on, ", and nasa_on = ", nasa_on 
            res = 1
        end if

        alloc_res = 0
        call check_aqf_arrays_alloc(aqf_on, alloc_res)
        if (alloc_res .ne. 0) then
            print *, "Check failed for aqf_on = ", aqf_on
            res = 1
        end if

        if (res .ne. 0) then
            print *, "ALLOCATE_ALL() failed for: "
            print *, "  d3d_on = ", d3d_on
            print *, "  gtg_on = ", gtg_on
            print *, "  gocart_on = ", gocart_on
            print *, "  gccpp_on = ", gccpp_on
            print *, "  nasa_on = ", nasa_on
            print *, "  d2d_chem = ", d2d_chem
            print *, "  aqf_on = ", aqf_on
        end if

        ! Now deallocate. This should still run if ALLOCATE_ALL() failed.
        call DE_ALLOCATE()

        dealloc_res = 0
        call check_dealloc_all(dealloc_res)

        if (dealloc_res .ne. 0) then
            print *, "DE_ALLOCATE() failed for: "
            print *, "  d3d_on = ", d3d_on
            print *, "  gtg_on = ", gtg_on
            print *, "  gocart_on = ", gocart_on
            print *, "  gccpp_on = ", gccpp_on
            print *, "  nasa_on = ", nasa_on
            print *, "  d2d_chem = ", d2d_chem
            print *, "  aqf_on = ", aqf_on
        end if

        if (alloc_res .ne. 0 .or. dealloc_res .ne. 0) then
            res = 1
        end if
        
        ! Allocated in ALLOCATE_ALL() through set_ifi_dims(), but is not
        ! deallocated in DE_ALLOCATE().
        deallocate(ifi_flight_levels)
    end subroutine run_test
!
!   Check that arrays were allocated
!
    subroutine check_d3d_arrays_alloc(expect_alloc, res)
        logical, intent(in) :: expect_alloc
        integer, intent(inout) :: res

        !
        ! Real 3D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm
        ! Initialized with SPVAL
        call check_alloc_3D(vdifftt, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: vdifftt"
                return
        endif

        call check_alloc_3D(vdiffmois, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: vdiffmois"
                return
        endif

        call check_alloc_3D(dconvmois, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dconvmois"
                return
        endif

        call check_alloc_3D(sconvmois, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sconvmois"
                return
        endif

        call check_alloc_3D(nradtt, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: nradtt"
                return
        endif

        call check_alloc_3D(o3vdiff, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: o3vdiff"
                return
        endif

        call check_alloc_3D(o3prod, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: o3prod"
                return
        endif

        call check_alloc_3D(o3tndy, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: o3tndy"
                return
        endif

        call check_alloc_3D(mwpv, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: mwpv"
                return
        endif

        call check_alloc_3D(unknown, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                 SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: unknown"
                return
        endif

        call check_alloc_3D(vdiffzacce, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: vdiffzacce"
                return
        endif

        call check_alloc_3D(zgdrag, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: zgdrag"
                return
        endif

        call check_alloc_3D(cnvctummixing, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: cnvctummixing"
                return
        endif

        call check_alloc_3D(vdiffmacce, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: vdiffmacce"
                return
        endif

        call check_alloc_3D(mgdrag, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: mgdrag"
                return
        endif

        call check_alloc_3D(cnvctvmmixing, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: cnvctvmmixing"
                return
        endif

        call check_alloc_3D(ncnvctcfrac, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ncnvctcfrac"
                return
        endif

        call check_alloc_3D(cnvctumflx, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: cnvctumflx"
                return
        endif

        call check_alloc_3D(cnvctdmflx, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: cnvctdmflx"
                return
        endif

        call check_alloc_3D(cnvctdetmflx, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: cnvctdetmflx"
                return
        endif

        call check_alloc_3D(cnvctzgdrag, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: cnvctzgdrag"
                return
        endif

        call check_alloc_3D(cnvctmgdrag, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: cnvctmgdrag"
                return
        endif

    end subroutine check_d3d_arrays_alloc

    subroutine check_gtg_arrays_alloc(expect_alloc, res)
        logical, intent(in) :: expect_alloc
        integer, intent(inout) :: res

        !
        ! Real 3D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm
        ! Initialized with SPVAL
        call check_alloc_3D(catedr, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: catedr"
                return
        endif

        call check_alloc_3D(mwt, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: mwt"
                return
        endif

        call check_alloc_3D(gtg, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: gtg"
                return
        endif

        call check_alloc_3D(cit, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: cit"
                return
        endif

    end subroutine check_gtg_arrays_alloc

    subroutine check_shared_gocart_gccpp_nasa_arrays_alloc(expect_alloc, res)
        logical, intent(in) :: expect_alloc
        integer, intent(inout) :: res

        !
        ! Real 2D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u
        ! Initialized with SPVAL
        call check_alloc_2D(dusmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dusmass"
                return
        endif

        call check_alloc_2D(ducmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ducmass"
                return
        endif

        call check_alloc_2D(dusmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dusmass25"
                return
        endif

        call check_alloc_2D(ducmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ducmass25"
                return
        endif

        call check_alloc_2D(susmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: susmass"
                return
        endif

        call check_alloc_2D(sucmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sucmass"
                return
        endif

        call check_alloc_2D(susmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: susmass25"
                return
        endif

        call check_alloc_2D(sucmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sucmass25"
                return
        endif

        call check_alloc_2D(ocsmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ocsmass"
                return
        endif

        call check_alloc_2D(occmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: occmass"
                return
        endif

        call check_alloc_2D(ocsmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ocsmass25"
                return
        endif

        call check_alloc_2D(occmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: occmass25"
                return
        endif

        call check_alloc_2D(bcsmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bcsmass"
                return
        endif

        call check_alloc_2D(bccmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bccmass"
                return
        endif

        call check_alloc_2D(bcsmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bcsmass25"
                return
        endif

        call check_alloc_2D(bccmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bccmass25"
                return
        endif

        call check_alloc_2D(sssmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sssmass"
                return
        endif

        call check_alloc_2D(sscmass, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sscmass"
                return
        endif

        call check_alloc_2D(sssmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sssmass25"
                return
        endif

        call check_alloc_2D(sscmass25, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sscmass25"
                return
        endif

        call check_alloc_2D(dustcb, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dustcb"
                return
        endif

        call check_alloc_2D(occb, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: occb"
                return
        endif

        call check_alloc_2D(bccb, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bccb"
                return
        endif

        call check_alloc_2D(sulfcb, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sulfcb"
                return
        endif

        call check_alloc_2D(pp25cb, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: pp25cb"
                return
        endif

        call check_alloc_2D(pp10cb, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: pp10cb"
                return
        endif

        call check_alloc_2D(sscb, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sscb"
                return
        endif

        call check_alloc_2D(dustallcb, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dustallcb"
                return
        endif

        call check_alloc_2D(ssallcb, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ssallcb"
                return
        endif

        call check_alloc_2D(dustpm, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dustpm"
                return
        endif

        call check_alloc_2D(dustpm10, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dustpm10"
                return
        endif

        call check_alloc_2D(sspm, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sspm"
                return
        endif

        call check_alloc_2D(maod, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: maod"
                return
        endif

        !
        ! Real 3D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm
        ! Initialized with SPVAL
        call check_alloc_3D(ext, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ext"
                return
        endif

        call check_alloc_3D(asy, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: asy"
                return
        endif

        call check_alloc_3D(ssa, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ssa"
                return
        endif

        call check_alloc_3D(sca, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sca"
                return
        endif

        call check_alloc_3D(rhomid, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: rhomid"
                return
        endif

        !
        ! Real 4D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm,nbin_du
        ! Initialized with SPVAL
        call check_alloc_4D(dust, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, 1, nbin_du, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dust"
                return
        endif

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm,nbin_ss
        ! Initialized with SPVAL
        call check_alloc_4D(salt, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, 1, nbin_ss, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: salt"
                return
        endif

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm,nbin_bc
        ! Initialized with SPVAL
        call check_alloc_4D(soot, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, 1, nbin_bc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: soot"
                return
        endif

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm,nbin_oc
        ! Initialized with SPVAL
        call check_alloc_4D(waso, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, 1, nbin_oc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: waso"
                return
        endif

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm,nbin_su
        ! Initialized with SPVAL
        call check_alloc_4D(suso, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, 1, nbin_su, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: suso"
                return
        endif

        call check_alloc_4D(pp25, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, 1, nbin_su, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: pp25"
                return
        endif

        call check_alloc_4D(pp10, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, 1, nbin_su, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: pp10"
                return
        endif

    end subroutine check_shared_gocart_gccpp_nasa_arrays_alloc

    subroutine check_nasa_arrays_alloc(expect_alloc, res)
        logical, intent(in) :: expect_alloc
        integer, intent(inout) :: res

        !
        ! Real 2D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u
        ! Initialized with SPVAL
        call check_alloc_2D(no3cb, ista_2l, iend_2u, jsta_2l, jend_2u, SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: no3cb"
                return
        endif

        call check_alloc_2D(nh4cb, ista_2l, iend_2u, jsta_2l, jend_2u, SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: nh4cb"
                return
        endif

        !
        ! Real 4D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm,nbin_no3
        ! Initialized with SPVAL
        call check_alloc_4D(no3, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, 1, nbin_no3, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: no3"
                return
        endif

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm,nbin_nh4
        ! Initialized with SPVAL
        call check_alloc_4D(nh4, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, 1, nbin_nh4, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: nh4"
                return
        endif

    end subroutine check_nasa_arrays_alloc

    subroutine check_d2d_chem_arrays_alloc(expect_alloc, res)
        logical, intent(in) :: expect_alloc
        integer, intent(inout) :: res

        !
        ! Real 3D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,nbin_du
        ! Initialized with SPVAL
        call check_alloc_3D(duem, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_du, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: duem"
                return
        endif

        call check_alloc_3D(dusd, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_du, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dusd"
                return
        endif

        call check_alloc_3D(dudp, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_du, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dudp"
                return
        endif

        call check_alloc_3D(duwt, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_du, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: duwt"
                return
        endif

        call check_alloc_3D(dusv, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_du, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: dusv"
                return
        endif

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,nbin_su
        ! Initialized with SPVAL
        call check_alloc_3D(suem, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_su, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: suem"
                return
        endif

        call check_alloc_3D(susd, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_su, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: susd"
                return
        endif

        call check_alloc_3D(sudp, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_su, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sudp"
                return
        endif

        call check_alloc_3D(suwt, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_su, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: suwt"
                return
        endif

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,nbin_oc
        ! Initialized with SPVAL
        call check_alloc_3D(ocem, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_oc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ocem"
                return
        endif

        call check_alloc_3D(ocsd, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_oc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ocsd"
                return
        endif

        call check_alloc_3D(ocdp, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_oc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ocdp"
                return
        endif

        call check_alloc_3D(ocwt, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_oc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ocwt"
                return
        endif

        call check_alloc_3D(ocsv, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_oc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ocsv"
                return
        endif

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,nbin_bc
        ! Initialized with SPVAL
        call check_alloc_3D(bcem, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_bc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bcem"
                return
        endif

        call check_alloc_3D(bcsd, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_bc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bcsd"
                return
        endif

        call check_alloc_3D(bcdp, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_bc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bcdp"
                return
        endif

        call check_alloc_3D(bcwt, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_bc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bcwt"
                return
        endif

        call check_alloc_3D(bcsv, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_bc, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: bcsv"
                return
        endif

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,nbin_ss
        ! Initialized with SPVAL
        call check_alloc_3D(ssem, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_ss, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ssem"
                return
        endif

        call check_alloc_3D(sssd, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_ss, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sssd"
                return
        endif

        call check_alloc_3D(ssdp, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_ss, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: ssdp"
                return
        endif

        call check_alloc_3D(sswt, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_ss, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sswt"
                return
        endif

        call check_alloc_3D(sssv, ista_2l, iend_2u, jsta_2l, jend_2u, 1, nbin_ss, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: sssv"
                return
        endif
    end subroutine check_d2d_chem_arrays_alloc

    subroutine check_aqf_arrays_alloc(expect_alloc, res)
        logical, intent(in) :: expect_alloc
        integer, intent(inout) :: res

        !
        ! Real 3D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u,lm
        ! Initialized with SPVAL
        call check_alloc_3D(avgozcon, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: avgozcon"
                return
        endif

        call check_alloc_3D(avgpmtf, ista_2l, iend_2u, jsta_2l, jend_2u, 1, lm, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: avgpmtf"
                return
        endif

        !
        ! Real 2D Arrays
        !

        ! Bounds ista_2l:iend_2u,jsta_2l:jend_2u
        ! Initialized with SPVAL
        call check_alloc_2D(aqm_aod550, ista_2l, iend_2u, jsta_2l, jend_2u, &
                SPVAL, expect_alloc, res)
        if (res .ne. 0) then
                print *, "Test failed for: aqm_aod550"
                return
        endif

    end subroutine check_aqf_arrays_alloc
!
!   Check that all arrays were deallocated
!
    subroutine check_dealloc_all(res)
        integer, intent(inout) :: res

        call check_dealloc_2D(dusmass, "dusmass", res)
        call check_dealloc_2D(ducmass, "ducmass", res)
        call check_dealloc_2D(dusmass25, "dusmass25", res)
        call check_dealloc_2D(ducmass25, "ducmass25", res)
        call check_dealloc_2D(susmass, "susmass", res)
        call check_dealloc_2D(sucmass, "sucmass", res)
        call check_dealloc_2D(susmass25, "susmass25", res)
        call check_dealloc_2D(sucmass25, "sucmass25", res)
        call check_dealloc_2D(ocsmass, "ocsmass", res)
        call check_dealloc_2D(occmass, "occmass", res)
        call check_dealloc_2D(ocsmass25, "ocsmass25", res)
        call check_dealloc_2D(occmass25, "occmass25", res)
        call check_dealloc_2D(bcsmass, "bcsmass", res)
        call check_dealloc_2D(bccmass, "bccmass", res)
        call check_dealloc_2D(bcsmass25, "bcsmass25", res)
        call check_dealloc_2D(bccmass25, "bccmass25", res)
        call check_dealloc_2D(sssmass, "sssmass", res)
        call check_dealloc_2D(sscmass, "sscmass", res)
        call check_dealloc_2D(sssmass25, "sssmass25", res)
        call check_dealloc_2D(sscmass25, "sscmass25", res)
        call check_dealloc_2D(dustcb, "dustcb", res)
        call check_dealloc_2D(occb, "occb", res)
        call check_dealloc_2D(bccb, "bccb", res)
        call check_dealloc_2D(sulfcb, "sulfcb", res)
        call check_dealloc_2D(pp25cb, "pp25cb", res)
        call check_dealloc_2D(pp10cb, "pp10cb", res)
        call check_dealloc_2D(sscb, "sscb", res)
        call check_dealloc_2D(dustallcb, "dustallcb", res)
        call check_dealloc_2D(ssallcb, "ssallcb", res)
        call check_dealloc_2D(dustpm, "dustpm", res)
        call check_dealloc_2D(dustpm10, "dustpm10", res)
        call check_dealloc_2D(sspm, "sspm", res)
        call check_dealloc_2D(maod, "maod", res)
        call check_dealloc_2D(no3cb, "no3cb", res)
        call check_dealloc_2D(nh4cb, "nh4cb", res)
        call check_dealloc_2D(aqm_aod550, "aqm_aod550", res)

        call check_dealloc_3D(vdifftt, "vdifftt", res)
        call check_dealloc_3D(vdiffmois, "vdiffmois", res)
        call check_dealloc_3D(dconvmois, "dconvmois", res)
        call check_dealloc_3D(sconvmois, "sconvmois", res)
        call check_dealloc_3D(nradtt, "nradtt", res)
        call check_dealloc_3D(o3vdiff, "o3vdiff", res)
        call check_dealloc_3D(o3prod, "o3prod", res)
        call check_dealloc_3D(o3tndy, "o3tndy", res)
        call check_dealloc_3D(mwpv, "mwpv", res)
        call check_dealloc_3D(unknown, "unknown", res)
        call check_dealloc_3D(vdiffzacce, "vdiffzacce", res)
        call check_dealloc_3D(zgdrag, "zgdrag", res)
        call check_dealloc_3D(cnvctummixing, "cnvctummixing", res)
        call check_dealloc_3D(vdiffmacce, "vdiffmacce", res)
        call check_dealloc_3D(mgdrag, "mgdrag", res)
        call check_dealloc_3D(cnvctvmmixing, "cnvctvmmixing", res)
        call check_dealloc_3D(ncnvctcfrac, "ncnvctcfrac", res)
        call check_dealloc_3D(cnvctumflx, "cnvctumflx", res)
        call check_dealloc_3D(cnvctdmflx, "cnvctdmflx", res)
        call check_dealloc_3D(cnvctdetmflx, "cnvctdetmflx", res)
        call check_dealloc_3D(cnvctzgdrag, "cnvctzgdrag", res)
        call check_dealloc_3D(cnvctmgdrag, "cnvctmgdrag", res)
        call check_dealloc_3D(catedr, "catedr", res)
        call check_dealloc_3D(mwt, "mwt", res)
        call check_dealloc_3D(gtg, "gtg", res)
        call check_dealloc_3D(cit, "cit", res)
        call check_dealloc_3D(ext, "ext", res)
        call check_dealloc_3D(asy, "asy", res)
        call check_dealloc_3D(ssa, "ssa", res)
        call check_dealloc_3D(sca, "sca", res)
        call check_dealloc_3D(rhomid, "rhomid", res)
        call check_dealloc_3D(duem, "duem", res)
        call check_dealloc_3D(dusd, "dusd", res)
        call check_dealloc_3D(dudp, "dudp", res)
        call check_dealloc_3D(duwt, "duwt", res)
        call check_dealloc_3D(dusv, "dusv", res)
        call check_dealloc_3D(suem, "suem", res)
        call check_dealloc_3D(susd, "susd", res)
        call check_dealloc_3D(sudp, "sudp", res)
        call check_dealloc_3D(suwt, "suwt", res)
        call check_dealloc_3D(ocem, "ocem", res)
        call check_dealloc_3D(ocsd, "ocsd", res)
        call check_dealloc_3D(ocdp, "ocdp", res)
        call check_dealloc_3D(ocwt, "ocwt", res)
        call check_dealloc_3D(ocsv, "ocsv", res)
        call check_dealloc_3D(bcem, "bcem", res)
        call check_dealloc_3D(bcsd, "bcsd", res)
        call check_dealloc_3D(bcdp, "bcdp", res)
        call check_dealloc_3D(bcwt, "bcwt", res)
        call check_dealloc_3D(bcsv, "bcsv", res)
        call check_dealloc_3D(ssem, "ssem", res)
        call check_dealloc_3D(sssd, "sssd", res)
        call check_dealloc_3D(ssdp, "ssdp", res)
        call check_dealloc_3D(sswt, "sswt", res)
        call check_dealloc_3D(sssv, "sssv", res)
        call check_dealloc_3D(avgozcon, "avgozcon", res)
        call check_dealloc_3D(avgpmtf, "avgpmtf", res)

        call check_dealloc_4D(dust, "dust", res)
        call check_dealloc_4D(salt, "salt", res)
        call check_dealloc_4D(soot, "soot", res)
        call check_dealloc_4D(waso, "waso", res)
        call check_dealloc_4D(suso, "suso", res)
        call check_dealloc_4D(pp25, "pp25", res)
        call check_dealloc_4D(pp10, "pp10", res)
        call check_dealloc_4D(no3, "no3", res)
        call check_dealloc_4D(nh4, "nh4", res)

    end subroutine check_dealloc_all
!
! Check that an array is deallocated
!
    subroutine check_dealloc_2D(arr, name, res)
        real, allocatable, intent(inout) :: arr(:,:)
        character(len=*), intent(in) :: name
        integer, intent(inout) :: res

        if (allocated(arr)) then
            print *, "Deallocation failed for: ", name
            deallocate(arr)
            res = 1
        end if
    end subroutine check_dealloc_2D

    subroutine check_dealloc_3D(arr, name, res)
        real, allocatable, intent(inout) :: arr(:,:,:)
        character(len=*), intent(in) :: name
        integer, intent(inout) :: res

        if (allocated(arr)) then
            print *, "Deallocation failed for: ", name
            deallocate(arr)
            res = 1
        end if
    end subroutine check_dealloc_3D

    subroutine check_dealloc_4D(arr, name, res)
        real, allocatable, intent(inout) :: arr(:,:,:,:)
        character(len=*), intent(in) :: name
        integer, intent(inout) :: res

        if (allocated(arr)) then
            print *, "Deallocation failed for: ", name
            deallocate(arr)
            res = 1
        end if
    end subroutine check_dealloc_4D
!
!   Check that an array was allocated and initialized correctly
!
    subroutine check_alloc_2D(arr, il, iu, jl, ju, val, expect_alloc, res)
        integer, intent(in) :: il, iu, jl, ju
        real, allocatable, intent(in) :: arr(:,:)
        real, intent(in) :: val
        logical, intent(in) :: expect_alloc
        integer, intent(inout) :: res

        if (.not. expect_alloc) then
            if (allocated(arr)) then
                print *, "Error: Array allocated when it should not be."
                res = 1
            end if
            return
        end if

        if (.not. allocated(arr)) then
            print *, "Error: Array not allocated."
            res = 1
        else
            if (any(lbound(arr) /= [il, jl]) .or. &
                any(ubound(arr) /= [iu, ju])) then
                print *, "Error: Array has incorrect bounds"
                res = 1
            end if

            if (any(.not. (abs(arr - val) <= tol))) then
                print *, "Error: Array not intialized with expected value."
                res = 1
            end if
        end if
    end subroutine check_alloc_2D

    subroutine check_alloc_3D(arr, il, iu, jl, ju, kl, ku, val, expect_alloc, res)
        integer, intent(in) :: il, iu, jl, ju, kl, ku
        real, allocatable, intent(in) :: arr(:,:,:)
        real, intent(in) :: val
        logical, intent(in) :: expect_alloc
        integer, intent(inout) :: res

        if (.not. expect_alloc) then
            if (allocated(arr)) then
                print *, "Error: Array allocated when it should not be."
                res = 1
            end if
            return
        end if

        if (.not. allocated(arr)) then
            print *, "Error: Array not allocated."
            res = 1
        else
            if (any(lbound(arr) /= [il, jl, kl]) .or. &
                any(ubound(arr) /= [iu, ju, ku])) then
                print *, "Error: Array has incorrect bounds"
                res = 1
            end if

            if (any(.not. (abs(arr - val) <= tol))) then
                print *, "Error: Array not initialized with expected value."
                res = 1
            end if
        end if
    end subroutine check_alloc_3D

    subroutine check_alloc_4D(arr, il, iu, jl, ju, kl, ku, ll, lu, val, expect_alloc, res)
        integer, intent(in) :: il, iu, jl, ju, kl, ku, ll, lu
        real, allocatable, intent(in) :: arr(:,:,:,:)
        real, intent(in) :: val
        logical, intent(in) :: expect_alloc
        integer, intent(inout) :: res

        if (.not. expect_alloc) then
            if (allocated(arr)) then
                print *, "Error: Array allocated when it should not be."
                res = 1
            end if
            return
        end if

        if (.not. allocated(arr)) then
            print *, "Error: Array not allocated."
            res = 1
        else
            if (any(lbound(arr) /= [il, jl, kl, ll]) .or. &
                any(ubound(arr) /= [iu, ju, ku, lu])) then
                print *, "Error: Array has incorrect bounds"
                res = 1
            end if

            if (any(.not. (abs(arr - val) <= tol))) then
                print *, "Error: Array not initialized with expected value."
                res = 1
            end if
        end if
    end subroutine check_alloc_4D
end program test_alloc_dealloc


