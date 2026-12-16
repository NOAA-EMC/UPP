! This is a test program for UPP.
!
! This program tests the get_postfilename() subroutine.
!
! Alyson Stahl, 11/2026
program test_get_postfilename
    use get_postfilename_mod, only: get_postfilename
    use iso_c_binding, only : c_char, c_int, c_null_char
    implicit none

    integer, parameter :: n_env_names = 5
    character(len=6), parameter :: env_names(n_env_names) = &
        [character(len=6) :: 'COMSP', 'tmmark', 'PGBOUT', 'IPVOUT', 'D3DOUT']
    ! 
    integer :: res = 0
    
    interface
        integer(c_int) function c_setenv(name, value, overwrite) bind(C, name='setenv')
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: name(*), value(*)
            integer(c_int), value :: overwrite
        end function c_setenv
    end interface

    call test_empty_gfs_fname(res)
    if (res .ne. 0) stop 10

    call test_gfs_names(res)
    if (res .ne. 0) stop 20

    call test_no_prefix_no_suffix(res)
    if (res .ne. 0) stop 30

    call test_suffix_no_prefix(res)
    if (res .ne. 0) stop 40

    call test_prefix_no_suffix(res)
    if (res .ne. 0) stop 50
    
    call test_prefix_and_suffix(res)
    if (res .ne. 0) stop 60

    call test_ritehd_false(res)
    if (res .ne. 0) stop 70

    print *, "SUCCESS!"

contains
    subroutine test_empty_gfs_fname(res)
        use ctlblk_mod,  only : ifhr, me, modelname, ifmin
        use rqstfld_mod, only : ritehd, datset, iget
        !
        integer, intent(inout) :: res
        character(len=255) :: fname
        character(len=255) :: exp_fname = "testGFS.GrbF06"
        !

        ! All test cases return default filename for GFS which is:
        !       datset + '.GrbF' + ifhr

        ritehd = .true.
        me = 0
        ifhr = 6
        ifmin = 30
        modelname = 'GFS'
        datset = 'testGFS'
        iget = 0
        
        ! Test Case 1: iget = 0 and environment variables not set
        fname = ' '
        call clear_env_vars(res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 1 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 2: iget != 0 and environment variables not set
        fname = ' '
        iget = 1
        call clear_env_vars(res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 2 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 3: iget = 0 and D3DOUT set.
        fname = ' '
        iget = 0
        call set_env_vars('D3DOUT', 'D3DOUT_fname.Grb', res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 3 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 4: IPVOUT set, invalid datset name, and iget = 0
        fname = ' '
        call clear_env_vars(res)
        if (res .ne. 0) return
        call set_env_vars('IPVOUT', 'IPVOUT_fname.Grb', res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 4 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 5: iget != 0, IPVOUT not set, and invalid datset name
        fname = ' '
        iget = 1
        call clear_env_vars(res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 5 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 6: IPV datset name, IPVOUT not set, and iget = 0
        fname = ' '
        datset = 'IPVtest'
        exp_fname = 'IPVtest.GrbF06'

        call clear_env_vars(res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 6 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if
    end subroutine test_empty_gfs_fname

    subroutine test_gfs_names(res)
        use ctlblk_mod,  only : ifhr, me, modelname, ifmin
        use rqstfld_mod, only : ritehd, datset, iget
        !
        integer, intent(inout) :: res
        character(len=255) :: fname, exp_fname
        !

        ! Tests cases where modelname = GFS and the filename is not
        ! the default setting

        ritehd = .true.
        me = 0
        ifhr = 6
        ifmin = 30
        modelname = 'GFS'
        datset = 'IPVtest'
        iget = 1
        fname = ' '

        ! Test Case 1: FNAME = D3DOUT
        fname = ' '
        exp_fname = 'D3DOUT_fname.Grb'
        call clear_env_vars(res)
        if (res .ne. 0) return
        call set_env_vars('D3DOUT', trim(exp_fname), res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 1 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 2: FNAME = IPVOUT
        fname = ' '
        exp_fname = 'IPVOUT_fname.Grb'
        call clear_env_vars(res)
        if (res .ne. 0) return
        call set_env_vars('IPVOUT', trim(exp_fname), res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 2 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 3: FNAME = PGBOUT
        fname = ' '
        exp_fname = 'PGBOUT_fname.Grb'
        call clear_env_vars(res)
        if (res .ne. 0) return
        call set_env_vars('PGBOUT', trim(exp_fname), res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 3 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if
    end subroutine test_gfs_names

    subroutine test_no_prefix_no_suffix(res)
        use ctlblk_mod,  only : ifhr, me, modelname, ifmin
        use rqstfld_mod, only : ritehd, datset, iget
        !
        integer, intent(inout) :: res
        character(len=255) :: fname, exp_fname
        !

        ! Tests cases where modelname != GFS and the prefix ('COMSP') and 
        ! suffix ('tmmark') env variables are empty.

        ritehd = .true.
        me = 0
        modelname = ''
        datset = 'test_datset_names'
        iget = 0
        fname = ' '

        call clear_env_vars(res)
        if (res .ne. 0) return

        ! Test Case 1: IFMIN >= 1
        fname = ' '
        ifhr = 6
        ifmin = 30
        exp_fname = 'test_datset_names.GrbF06.30'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 1 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 2: IFMIN < 1
        fname = ' '
        ifhr = 6
        ifmin = 0
        exp_fname = 'test_datset_names.GrbF06'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 2 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

    end subroutine test_no_prefix_no_suffix

    subroutine test_suffix_no_prefix(res)
        use ctlblk_mod,  only : ifhr, me, modelname, ifmin
        use rqstfld_mod, only : ritehd, datset, iget
        !
        integer, intent(inout) :: res
        character(len=255) :: fname, exp_fname
        !

        ! Tests cases where modelname != GFS and the prefix ('COMSP') env variable
        ! is empty, but the suffix ('tmmark') env variable is set.

        ritehd = .true.
        me = 0
        modelname = ''
        datset = 'test_suffix_names'
        iget = 0
        fname = ' '

        call clear_env_vars(res)
        if (res .ne. 0) return

        call set_env_vars('tmmark', 'grb2', res)
        if (res .ne. 0) return

        ! Test Case 1: IFMIN >= 1 and IHR < 100
        fname = ' '
        ifhr = 6
        ifmin = 30
        exp_fname = 'test_suffix_names06.30.grb2'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 1 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 2: IFMIN >= 1 and IHR >= 100
        fname = ' '
        ifhr = 100
        ifmin = 1
        exp_fname = 'test_suffix_names100.01.grb2'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 2 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 3: IFMIN < 1 and IHR < 100
        fname = ' '
        ifhr = 99
        ifmin = 0
        exp_fname = 'test_suffix_names99.grb2'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 3 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 4: IFMIN < 1 and IHR >= 100
        fname = ' '
        ifhr = 101
        ifmin = 0
        exp_fname = 'test_suffix_names101.grb2'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 4 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if
    end subroutine test_suffix_no_prefix

    subroutine test_prefix_no_suffix(res)
        use ctlblk_mod,  only : ifhr, me, modelname, ifmin
        use rqstfld_mod, only : ritehd, datset, iget
        !
        integer, intent(inout) :: res
        character(len=255) :: fname, exp_fname
        !

        ! Tests cases where modelname != GFS and the prefix ('COMSP') env variable
        ! is set, but the suffix ('tmmark') env variable is empty.

        ritehd = .true.
        me = 0
        modelname = ''
        datset = 'test_prefix_names'
        iget = 0
        fname = ' '

        call clear_env_vars(res)
        if (res .ne. 0) return

        call set_env_vars('COMSP', '/tmp/prefix/', res)
        if (res .ne. 0) return

        ! Test Case 1: IFMIN >= 1 and IHR < 100
        fname = ' '
        ifhr = 6
        ifmin = 30
        exp_fname = '/tmp/prefix/test_prefix_names06.30.'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 1 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 2: IFMIN >= 1 and IHR >= 100
        fname = ' '
        ifhr = 100
        ifmin = 1
        exp_fname = '/tmp/prefix/test_prefix_names100.01.'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 2 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 3: IFMIN < 1 and IHR < 100
        fname = ' '
        ifhr = 99
        ifmin = 0
        exp_fname = '/tmp/prefix/test_prefix_names99.'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 3 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 4: IFMIN < 1 and IHR >= 100
        fname = ' '
        ifhr = 101
        ifmin = 0
        exp_fname = '/tmp/prefix/test_prefix_names101.'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 4 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if
    end subroutine test_prefix_no_suffix

    subroutine test_prefix_and_suffix(res)
        use ctlblk_mod,  only : ifhr, me, modelname, ifmin
        use rqstfld_mod, only : ritehd, datset, iget
        !
        integer, intent(inout) :: res
        character(len=255) :: fname, exp_fname
        !

        ! Tests cases where modelname != GFS and both the prefix ('COMSP')
        ! and suffix ('tmmark') env variables are set.

        ritehd = .true.
        me = 0
        modelname = ''
        datset = 'test_full'
        iget = 0
        fname = ' '

        call clear_env_vars(res)
        if (res .ne. 0) return

        call set_env_vars('COMSP', '/tmp/prefix/', res)
        if (res .ne. 0) return

        call set_env_vars('tmmark', 'grb2', res)
        if (res .ne. 0) return

        ! Test Case 1: IFMIN >= 1 and IHR < 100
        fname = ' '
        ifhr = 6
        ifmin = 30
        exp_fname = '/tmp/prefix/test_full06.30.grb2'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 1 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 2: IFMIN >= 1 and IHR >= 100
        fname = ' '
        ifhr = 100
        ifmin = 1
        exp_fname = '/tmp/prefix/test_full100.01.grb2'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 2 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 3: IFMIN < 1 and IHR < 100
        fname = ' '
        ifhr = 99
        ifmin = 0
        exp_fname = '/tmp/prefix/test_full99.grb2'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 3 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if

        ! Test Case 4: IFMIN < 1 and IHR >= 100
        fname = ' '
        ifhr = 101
        ifmin = 0
        exp_fname = '/tmp/prefix/test_full101.grb2'
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 4 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if
    end subroutine test_prefix_and_suffix

    subroutine test_ritehd_false(res)
        use ctlblk_mod,  only : ifhr, me, modelname, ifmin
        use rqstfld_mod, only : ritehd, datset, iget
        !
        integer, intent(inout) :: res
        character(len=255) :: fname, exp_fname
        !

        ! Tests case where RITEHD = .FALSE. which will exit without
        ! setting fname.

        ritehd = .false.
        me = 0
        ifhr = 6
        ifmin = 30
        modelname = ''
        datset = 'test'
        iget = 0
        fname = ' '
        exp_fname = ' '

        call clear_env_vars(res)
        if (res .ne. 0) return
        call get_postfilename(fname)

        if (trim(fname) /= trim(exp_fname)) then
            print *, "Test Case 1 failed. Expected "//trim(exp_fname)//", but got: "//trim(fname)
            res = 1
        end if
    end subroutine test_ritehd_false

    subroutine clear_env_vars(res)
        integer, intent(inout) :: res
        integer(c_int) :: ierr
        integer :: n
        do n = 1, n_env_names
            ierr = c_setenv(trim(env_names(n))//c_null_char, ''//c_null_char, 1_c_int)
            if (ierr .ne. 0) then
                print *, "Error occurred with setenv for environment variable entry ", n
                res = 1
            end if
        end do
    end subroutine clear_env_vars

    subroutine set_env_vars(name, val, res)
        character(len=*), intent(in) :: name, val
        integer, intent(inout) :: res
        integer(c_int) :: ierr

        ierr = c_setenv(trim(name)//c_null_char, trim(val)//c_null_char, 1_c_int)
        if (ierr .ne. 0) then
            print *, "Error occurred with setenv for environment variable ", trim(name)
            res = 1
        end if
    end subroutine set_env_vars
end program test_get_postfilename

