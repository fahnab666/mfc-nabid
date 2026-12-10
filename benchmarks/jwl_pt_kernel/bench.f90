!> Per-cell cost and accuracy of the JWL/ambient mixing rules and of Fast PT from each start, on cells with a known
!! equilibrium. Uses src/common/m_jwl_pt.fpp itself (run.sh strips the Fypp lines).
!! Usage: bench cells_air.txt out_prefix
program bench

    use m_precision_select, only: wp
    use m_jwl_pt

    implicit none

    integer, parameter :: nmeth = 27
    character(len=24)  :: names(nmeth)
    type(jwl_pt_parameters) :: mat
    real(wp), allocatable   :: cell(:,:), err(:,:)
    integer, allocatable    :: steps(:,:)
    logical, allocatable    :: good(:,:)
    real(wp)                :: seconds(nmeth), check, pres, temp, aj, aa, c2, scale
    integer                 :: ncell, i, k, rep, nrep, u
    integer(kind=8)         :: t0, t1, rate
    character(len=256)      :: fin, prefix

    names = [character(len=24) :: 'CW', 'ED', 'additive', 'CWR', 'CWS-R', 'TSG(rho)', 'TSG(CW)', 'TSG(CWS)', 'SG start', &
             & 'FastPT default', 'FastPT CW', 'FastPT CWS', 'FastPT TSG(rho)', 'FastPT TSG(CW)', 'FastPT TSG(CWS)', &
             & 'FastPT ED', 'FastPT SG', '4x4 default', '4x4 TSG(CWS)', 'FastPT warm', '4x4 warm', 'F-Newton default', &
             & 'F-Newton CW', 'F-Newton CWS', 'F-Newton TSG(CW)', 'F-Newton TSG(CWS)', 'F-Newton warm']

    call get_command_argument(1, fin)
    call get_command_argument(2, prefix)
    open (newunit=u, file=trim(fin), status='old', action='read')
    read (u, *) mat%a, mat%b, mat%r1, mat%r2, mat%omega, mat%rho0, mat%t0, mat%cv_j, mat%cv_a, mat%gamma_a, mat%pi_a, mat%air
    mat%qv_j = 0._wp; mat%qv_a = 0._wp
    read (u, *) ncell
    allocate (cell(6, ncell), err(ncell, nmeth), steps(ncell, nmeth), good(ncell, nmeth))
    do i = 1, ncell
        read (u, *) cell(:, i)
    end do
    close (u)

    ! one pass for accuracy and Newton counts, then timed repeats until each method has run at least 0.3 s
    do k = 1, nmeth
        do i = 1, ncell
            call run(k, i, pres, temp, good(i, k), steps(i, k))
            scale = cell(4, i) + mat%pi_a
            err(i, k) = abs(pres - cell(4, i))/scale
        end do
    end do
    call system_clock(count_rate=rate)
    check = 0._wp
    do k = 1, nmeth
        nrep = 1
        do
            call system_clock(t0)
            do rep = 1, nrep
                do i = 1, ncell
                    call run(k, i, pres, temp, good(1, nmeth), steps(1, nmeth))
                    check = check + pres
                end do
            end do
            call system_clock(t1)
            seconds(k) = real(t1 - t0, wp)/real(rate, wp)
            if (seconds(k) >= 0.3_wp) exit
            nrep = 2*nrep
        end do
        seconds(k) = seconds(k)/real(nrep, wp)
    end do
    ! the timed passes overwrote column nmeth of good and steps; redo it
    do i = 1, ncell
        call run(nmeth, i, pres, temp, good(i, nmeth), steps(i, nmeth))
        err(i, nmeth) = abs(pres - cell(4, i))/(cell(4, i) + mat%pi_a)
    end do

    open (newunit=u, file=trim(prefix)//'_summary.txt', status='replace')
    write (u, '(A)') '# method  ns_per_cell  states_returned  cells  mean_newton  max_newton'
    do k = 1, nmeth
        write (u, '(A24,1X,ES12.5,1X,I8,1X,I8,1X,F9.4,1X,I6)') names(k), seconds(k)/real(ncell, wp)*1.e9_wp, &
            & count(good(:, k)), ncell, real(sum(steps(:, k)), wp)/real(ncell, wp), maxval(steps(:, k))
    end do
    close (u)
    open (newunit=u, file=trim(prefix)//'_errors.bin', access='stream', status='replace')
    write (u) ncell, nmeth, err, merge(1, 0, good)
    close (u)
    print '(A,ES12.4)', ' checksum ', check

contains

    !> Method k on cell i: closed forms give their own (p, T), fraction rules the representation at their split, the solvers PT.
    subroutine run(k, i, pres, temp, ok, nit)

        integer, intent(in)   :: k, i
        real(wp), intent(out) :: pres, temp
        logical, intent(out)  :: ok
        integer, intent(out)  :: nit
        real(wp)              :: mj, ma, rhoe, aj, aa, c2
        integer, parameter    :: rules(6) = [pt_rule_cw, pt_rule_cws, pt_rule_tsg_rho, pt_rule_tsg_cw, pt_rule_tsg_cws, pt_rule_sg]
        integer, parameter    :: starts(5) = [pt_rule_default, pt_rule_cw, pt_rule_cws, pt_rule_tsg_cw, pt_rule_tsg_cws]

        mj = cell(1, i); ma = cell(2, i); rhoe = cell(3, i)
        nit = 0; pres = 0._wp; temp = 0._wp
        select case (k)
        case (1:3)
            call s_pt_closed_form(k, mj, ma, rhoe, mat, pres, temp, ok)
        case (4:9)
            call s_pt_rule_fraction(rules(k - 3), mj, ma, rhoe, mat, aj, aa, ok)
            if (ok) call s_pt_assigned_state(mj, ma, rhoe, mat, aj, aa, pres, temp, ok)
        case (10:17)
            call s_jwl_pt_equilibrium(mj, ma, rhoe, 0._wp, k - 10, mat, pres, temp, aj, aa, c2, ok, nit)
        case (18)
            call s_jwl_pt_equilibrium_matrix(mj, ma, rhoe, 0._wp, pt_rule_default, mat, pres, temp, aj, aa, c2, ok, nit)
        case (19)
            call s_jwl_pt_equilibrium_matrix(mj, ma, rhoe, 0._wp, pt_rule_tsg_cws, mat, pres, temp, aj, aa, c2, ok, nit)
        case (20)
            ! warm start: the split carried from the previous step, here the exact one perturbed by 1e-6
            call s_jwl_pt_equilibrium(mj, ma, rhoe, cell(6, i)*(1._wp + 1.e-6_wp), pt_rule_default, mat, pres, temp, aj, aa, c2, &
                                      & ok, nit)
        case (21)
            call s_jwl_pt_equilibrium_matrix(mj, ma, rhoe, cell(6, i)*(1._wp + 1.e-6_wp), pt_rule_default, mat, pres, temp, aj, &
                                             & aa, c2, ok, nit)
        case (22:26)
            ! Fast PT as written in the paper: Newton on F in the products volume fraction
            call s_fast_pt(mj, ma, rhoe, 0._wp, starts(k - 21), mat, pres, temp, aj, aa, c2, ok, nit)
        case (27)
            call s_fast_pt(mj, ma, rhoe, cell(6, i)*(1._wp + 1.e-6_wp), pt_rule_default, mat, pres, temp, aj, aa, c2, ok, nit)
        end select
        if (.not. ok) pres = -huge(1._wp)

    end subroutine run

end program bench
