! This is a test program for UPP.
!
! This program tests the mxwind() subroutine.
!
! Alyson Stahl, 12/2026
program test_mxwind
    implicit none

    real, parameter :: tol = 1.0e-6
    integer :: res = 0

    interface
        subroutine mxwind(km,p,u,v,t,h,pmw,umw,vmw,tmw,hmw)
            integer, intent(in):: km
            real, intent(in), dimension(km):: p,u,v,t,h
            real, intent(out):: pmw,umw,vmw,tmw,hmw
        end subroutine mxwind
    end interface

    call test_interior_maximum_peak_above_level(res)
    if (res .ne. 0) stop 10

    call test_interior_maximum_peak_below_level(res)
    if (res .ne. 0) stop 20

    call test_maximum_at_lower_search_boundary(res)
    if (res .ne. 0) stop 30

    call test_maximum_at_upper_search_boundary(res)
    if (res .ne. 0) stop 40
    
    print *, "SUCCESS!"
contains
    subroutine test_interior_maximum_peak_above_level(res)
        integer, intent(inout) :: res
        !
        integer, parameter :: km = 7
        real :: p(km), u(km), v(km), t(km), h(km)
        real :: pmw, umw, vmw, tmw, hmw
        real :: exp_pmw, exp_umw, exp_vmw, exp_tmw, exp_hmw

        ! Test Case 1: Interior maximum with peak above the model level.
        ! This test case exercises the branches where kmw != klim(1) and 
        ! kmw != kmlim(2) and dhmw > 0.
        p = (/ 5000.0, 10000.0, 20000.0, 30000.0, 50000.0, 70000.0, 100000.0 /)
        u = (/ 10.0, 15.0, 45.0, 50.0, 30.0, 20.0, 10.0 /)
        v = 0.0
        t = (/ 220.0, 220.0, 225.0, 235.0, 255.0, 270.0, 290.0 /)
        h = (/ 20000.0, 16000.0, 12000.0, 9000.0, 6000.0, 3000.0, 0.0 /)

        exp_pmw = 27375.052734375
        exp_umw = 51.1250
        exp_vmw = 0.0
        exp_tmw = 232.0
        exp_hmw = 9900.0

        call mxwind(km,p,u,v,t,h,pmw,umw,vmw,tmw,hmw)

        if (abs(pmw - exp_pmw) > tol) then
            print *, "Test failed for pmw: expected ", exp_pmw, " got ", pmw
            res = 1
        end if
        if (abs(umw - exp_umw) > tol) then
            print *, "Test failed for umw: expected ", exp_umw, " got ", umw
            res = 1
        end if
        if (abs(vmw - exp_vmw) > tol) then
            print *, "Test failed for vmw: expected ", exp_vmw, " got ", vmw
            res = 1
        end if
        if (abs(tmw - exp_tmw) > tol) then
            print *, "Test failed for tmw: expected ", exp_tmw, " got ", tmw
            res = 1
        end if
        if (abs(hmw - exp_hmw) > tol) then
            print *, "Test failed for hmw: expected ", exp_hmw, " got ", hmw
            res = 1
        end if

    end subroutine test_interior_maximum_peak_above_level

    subroutine test_interior_maximum_peak_below_level(res)
        integer, intent(inout) :: res
        !
        integer, parameter :: km = 7
        real :: p(km), u(km), v(km), t(km), h(km)
        real :: pmw, umw, vmw, tmw, hmw
        real :: exp_pmw, exp_umw, exp_vmw, exp_tmw, exp_hmw

        ! Test Case 2: Interior maximum with peak below the model level.
        ! This test case exercises the branches where kmw != klim(1) and 
        ! kmw != kmlim(2) and dhmw <= 0.
        p = (/ 5000.0, 10000.0, 20000.0, 30000.0, 50000.0, 70000.0, 100000.0 /)
        u = (/ 10.0, 15.0, 30.0, 50.0, 45.0, 20.0, 10.0 /)
        v = 0.0
        t = (/ 220.0, 220.0, 225.0, 235.0, 255.0, 270.0, 290.0 /)
        h = (/ 20000.0, 16000.0, 12000.0, 9000.0, 6000.0, 3000.0, 0.0 /)

        exp_pmw = 34136.468750
        exp_umw = 51.1250
        exp_vmw = 0.0
        exp_tmw = 241.0
        exp_hmw = 8100.0

        call mxwind(km,p,u,v,t,h,pmw,umw,vmw,tmw,hmw)
        
        if (abs(pmw - exp_pmw) > tol) then
            print *, "Test failed for pmw: expected ", exp_pmw, " got ", pmw
            res = 1
        end if
        if (abs(umw - exp_umw) > tol) then
            print *, "Test failed for umw: expected ", exp_umw, " got ", umw
            res = 1
        end if
        if (abs(vmw - exp_vmw) > tol) then
            print *, "Test failed for vmw: expected ", exp_vmw, " got ", vmw
            res = 1
        end if
        if (abs(tmw - exp_tmw) > tol) then
            print *, "Test failed for tmw: expected ", exp_tmw, " got ", tmw
            res = 1
        end if
        if (abs(hmw - exp_hmw) > tol) then
            print *, "Test failed for hmw: expected ", exp_hmw, " got ", hmw
            res = 1
        end if

    end subroutine test_interior_maximum_peak_below_level

    subroutine test_maximum_at_lower_search_boundary(res)
        integer, intent(inout) :: res
        !
        integer, parameter :: km = 7
        real :: p(km), u(km), v(km), t(km), h(km)
        real :: pmw, umw, vmw, tmw, hmw
        real :: exp_pmw, exp_umw, exp_vmw, exp_tmw, exp_hmw

        ! Test Case 3: Maximum at the lower search boundary.
        ! This test case exercises the branches where kmw == klim(1).
        p = (/ 5000.0, 10000.0, 20000.0, 30000.0, 50000.0, 70000.0, 100000.0 /)
        u = (/ 10.0, 15.0, 30.0, 40.0, 50.0, 20.0, 10.0 /)
        v = 0.0
        t = (/ 220.0, 220.0, 225.0, 235.0, 255.0, 270.0, 290.0 /)
        h = (/ 20000.0, 16000.0, 12000.0, 9000.0, 6000.0, 3000.0, 0.0 /)

        exp_pmw = 50000.0
        exp_umw = 50.0
        exp_vmw = 0.0
        exp_tmw = 255.0
        exp_hmw = 6000.0

        call mxwind(km,p,u,v,t,h,pmw,umw,vmw,tmw,hmw)

        if (abs(pmw - exp_pmw) > tol) then
            print *, "Test failed for pmw: expected ", exp_pmw, " got ", pmw
            res = 1
        end if
        if (abs(umw - exp_umw) > tol) then
            print *, "Test failed for umw: expected ", exp_umw, " got ", umw
            res = 1
        end if
        if (abs(vmw - exp_vmw) > tol) then
            print *, "Test failed for vmw: expected ", exp_vmw, " got ", vmw
            res = 1
        end if
        if (abs(tmw - exp_tmw) > tol) then
            print *, "Test failed for tmw: expected ", exp_tmw, " got ", tmw
            res = 1
        end if
        if (abs(hmw - exp_hmw) > tol) then
            print *, "Test failed for hmw: expected ", exp_hmw, " got ", hmw
            res = 1
        end if

    end subroutine test_maximum_at_lower_search_boundary

    subroutine test_maximum_at_upper_search_boundary(res)
        integer, intent(inout) :: res
        !
        integer, parameter :: km = 7
        real :: p(km), u(km), v(km), t(km), h(km)
        real :: pmw, umw, vmw, tmw, hmw
        real :: exp_pmw, exp_umw, exp_vmw, exp_tmw, exp_hmw

        ! Test Case 4: Maximum at the upper search boundary.
        ! This test case exercises the branches where kmw == kmlim(2).
        p = (/ 5000.0, 10000.0, 20000.0, 30000.0, 50000.0, 70000.0, 100000.0 /)
        u = (/ 10.0, 15.0, 50.0, 40.0, 30.0, 20.0, 10.0 /)
        v = 0.0
        t = (/ 220.0, 220.0, 225.0, 235.0, 255.0, 270.0, 290.0 /)
        h = (/ 20000.0, 16000.0, 12000.0, 9000.0, 6000.0, 3000.0, 0.0 /)

        exp_pmw = 20000.0
        exp_umw = 50.0
        exp_vmw = 0.0
        exp_tmw = 225.0
        exp_hmw = 12000.0
    
        call mxwind(km,p,u,v,t,h,pmw,umw,vmw,tmw,hmw)

        if (abs(pmw - exp_pmw) > tol) then
            print *, "Test failed for pmw: expected ", exp_pmw, " got ", pmw
            res = 1
        end if
        if (abs(umw - exp_umw) > tol) then
            print *, "Test failed for umw: expected ", exp_umw, " got ", umw
            res = 1
        end if
        if (abs(vmw - exp_vmw) > tol) then
            print *, "Test failed for vmw: expected ", exp_vmw, " got ", vmw
            res = 1
        end if
        if (abs(tmw - exp_tmw) > tol) then
            print *, "Test failed for tmw: expected ", exp_tmw, " got ", tmw
            res = 1
        end if
        if (abs(hmw - exp_hmw) > tol) then
            print *, "Test failed for hmw: expected ", exp_hmw, " got ", hmw
            res = 1
        end if
        
    end subroutine test_maximum_at_upper_search_boundary
end program test_mxwind