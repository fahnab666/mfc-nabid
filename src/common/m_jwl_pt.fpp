!>
!! @file
!! @brief Scalar JWL/stiffened-gas pressure-temperature equilibrium.

#:include 'macros.fpp'

!> @brief Conservative scalar PT equilibrium for one JWL and one ideal or stiffened constituent, or air in chemical equilibrium.
module m_jwl_pt

    use m_precision_select, only: wp
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    implicit none

    private
    public :: jwl_pt_parameters, s_jwl_pt_equilibrium, s_jwl_pt_equilibrium_matrix, s_pt_cw_guess, s_jwl_wall_density, &
        & s_pt_rule_fraction, s_pt_closed_form, s_pt_assigned_state, s_pt_law, s_fast_pt, s_fast_pt_relax, s_pt_diag_eval, &
        & s_pt_closed_form_wall_density

    !> Volume-fraction rules (jwl_pt_start): the Fast PT start, or with jwl_pt_rule the closure itself.
    integer, parameter, public :: pt_rule_default = 0, pt_rule_cw = 1, pt_rule_cws = 2, pt_rule_tsg_rho = 3, pt_rule_tsg_cw = 4, &
        & pt_rule_tsg_cws = 5, pt_rule_ed = 6, pt_rule_sg = 7
    !> Closed forms with their own (p, T) (s_pt_closed_form): composition weighted, equal density, additive (Dalton).
    integer, parameter, public :: pt_law_cw = 1, pt_law_ed = 2, pt_law_additive = 3, pt_law_cws = 4

    !> Constituent data in the same energy and temperature convention as m_eos. air = 1 replaces the ideal ambient by the
    !! equilibrium air below, with pi_a = 0, cv_a = air_cvl and gamma_a = air_ru/(air_ml air_cvl), its values under 300 K.
    type jwl_pt_parameters
        real(wp) :: a, b, r1, r2, omega, rho0, t0
        real(wp) :: cv_j, cv_a, gamma_a, pi_a, qv_j, qv_a
        integer  :: air = 0
    end type jwl_pt_parameters

    !> Air in chemical equilibrium along the 300 bar isobar (Cantera 3.2.0, NASA-9 data): energy u_a = a T^2 + b T + c from u_a(0) =
    !! 0 and molar mass M = a T^2 + b T + c on equal pieces from air_tlo to 20 000 K (the last piece extends above), c_v = air_cvl
    !! and M = air_ml below air_tlo, p_a = rho_a air_ru T/M. M does not rise with T.
    ! equilibrium air table (benchmarks/jwl_pt_kernel/air/air_table.py)
    integer, parameter          :: air_pieces = 20
    real(wp), parameter, public :: air_tlo = 300.0_wp, air_dt = 985.0_wp, air_ru = 8314.46_wp
    real(wp), parameter, public :: air_cvl = 713.0736008106242_wp, air_ml = 28.850932593465078_wp
    ! 300 to 1285 K
    ! 1285 to 2270 K
    ! 2270 to 3255 K
    ! 3255 to 4240 K
    ! 4240 to 5225 K
    ! 5225 to 6210 K
    ! 6210 to 7195 K
    ! 7195 to 8180 K
    ! 8180 to 9165 K
    ! 9165 to 10150 K
    ! 10150 to 11135 K
    ! 11135 to 12120 K
    ! 12120 to 13105 K
    ! 13105 to 14090 K
    ! 14090 to 15075 K
    ! 15075 to 16060 K
    ! 16060 to 17045 K
    ! 17045 to 18030 K
    ! 18030 to 19015 K
    real(wp), parameter :: air_u(3, air_pieces) = reshape([0.10309023291767475_wp, 651.2194610600193_wp, 9278.120962590736_wp, &
         & 0.0851546859022506_wp, 697.3138168896594_wp, -20337.502657953068_wp, 0.11321831454461062_wp, 569.9049428533449_wp, &
         & 124271.56937326386_wp, 0.2568059836064744_wp, -364.85078273938825_wp, 1645586.5127754372_wp, 0.15371230411767278_wp, &
         & 509.38361932564953_wp, -207790.41960244323_wp, -0.03411068378050927_wp, 2472.133842861652_wp, -5335475.37859025_wp, &
         & 0.2809912864263579_wp, -1441.4326271076384_wp, 6816148.510664397_wp, 0.7281916121643497_wp, -7876.64531447734_wp, &
         & 29966826.1534769_wp, 1.0159759968491133_wp, -12584.797847920076_wp, 49223170.01525768_wp, 0.7220004730581122_wp, &
         & -7196.226496831022_wp, 24530041.798892103_wp, -0.28356014871847474_wp, 13216.654125233692_wp, -79065327.35808632_wp, &
         & -0.8750905147692092_wp, 26390.035377183547_wp, -152408127.47831714_wp, -0.6183499675432674_wp, 20166.64451242672_wp, &
         & -114694378.83789077_wp, -0.220937188329733_wp, 9750.455569239983_wp, -46442300.787659675_wp, 0.042610255676447134_wp, &
         & 2323.688597145827_wp, 5879272.5307436595_wp, 0.1966440695781353_wp, -2320.4308919900714_wp, 40884323.180105485_wp, &
         & 0.29036709412839096_wp, -5330.814440544284_wp, 65057703.074995816_wp, 0.3496934674716673_wp, -7353.250507816574_wp, &
         & 82293914.45832391_wp, 0.38440991957439313_wp, -8605.125770640869_wp, 93579569.95268492_wp, 0.39532248303614026_wp, &
         & -9020.13055909111_wp, 97525227.97887558_wp], [3, air_pieces])  ! 19015 to 20000 K
    ! 300 to 1285 K
    ! 1285 to 2270 K
    ! 2270 to 3255 K
    ! 3255 to 4240 K
    ! 4240 to 5225 K
    ! 5225 to 6210 K
    ! 6210 to 7195 K
    ! 7195 to 8180 K
    ! 8180 to 9165 K
    ! 9165 to 10150 K
    ! 10150 to 11135 K
    ! 11135 to 12120 K
    ! 12120 to 13105 K
    ! 13105 to 14090 K
    ! 14090 to 15075 K
    ! 15075 to 16060 K
    ! 16060 to 17045 K
    ! 17045 to 18030 K
    ! 18030 to 19015 K
    real(wp), parameter :: air_m(3, air_pieces) = reshape([0.0_wp, 0.0_wp, 28.850932593465078_wp, 0.0_wp, 0.0_wp, &
         & 28.850932593465078_wp, -9.103279837819574e-08_wp, 0.00041328890463700863_wp, 28.381849686702072_wp, &
         & -4.580127051049429e-07_wp, 0.0028023280974281326_wp, 24.493688400434518_wp, -2.607826356218575e-07_wp, &
         & 0.0011298171082115686_wp, 28.039411697573637_wp, 1.9489657409136681e-07_wp, -0.003632030633291626_wp, &
         & 40.47973892225073_wp, -1.2515058881012073e-08_wp, -0.00105597815177468_wp, 32.48109596714061_wp, &
         & -2.6440778676803546e-07_wp, 0.0025687582025195866_wp, 19.44110693256699_wp, -2.5907612099354505e-07_wp, &
         & 0.0024815321504489236_wp, 19.797861485535996_wp, 3.280157454111151e-08_wp, -0.002868586008701331_wp, &
         & 44.314777949842046_wp, 3.329557614454314e-07_wp, -0.008961716002859025_wp, 75.23741267019234_wp, &
         & 3.3822071242416383e-07_wp, -0.009078966461155396_wp, 75.8902045967574_wp, 1.8991873314738017e-07_wp, &
         & -0.00548412648348616_wp, 54.10547433208181_wp, 7.800207928805278e-08_wp, -0.0025507909858331896_wp, &
         & 34.88479348371073_wp, 1.9298240902260652e-08_wp, -0.0008965168201215672_wp, 23.230431986272347_wp, &
         & -8.144678963899953e-09_wp, -6.9112786156825e-05_wp, 16.9938740802631_wp, -2.012272510415292e-08_wp, &
         & 0.0003156220558681003_wp, 13.90445329880295_wp, -2.3682029065383985e-08_wp, 0.00043695872790646724_wp, &
         & 12.87036151135597_wp, -2.1968921505100587e-08_wp, 0.000375184069282648_wp, 13.427260058849702_wp, &
         & -1.7076329151170055e-08_wp, 0.0001891187820626699_wp, 15.196275777093643_wp], [3, air_pieces])  ! 19015 to 20000 K
    ! end of equilibrium air table

contains

    !> Equilibrium-air energy u_a, heat capacity c_v, gas constant R = air_ru/M and dR/dT at T.
    subroutine s_pt_air(temp, ua, cva, rg, drg)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)  :: temp
        real(wp), intent(out) :: ua, cva, rg, drg
        real(wp)              :: mm
        integer               :: k

        if (temp <= air_tlo) then
            ua = air_cvl*temp; cva = air_cvl; rg = air_ru/air_ml; drg = 0._wp
            return
        end if
        k = min(int((temp - air_tlo)/air_dt) + 1, air_pieces)
        ua = (air_u(1, k)*temp + air_u(2, k))*temp + air_u(3, k)
        cva = 2._wp*air_u(1, k)*temp + air_u(2, k)
        mm = (air_m(1, k)*temp + air_m(2, k))*temp + air_m(3, k)
        rg = air_ru/mm
        drg = -rg*(2._wp*air_m(1, k)*temp + air_m(2, k))/mm

    end subroutine s_pt_air

    !> Root T of kp T + ka u_a(T) = en: one quadratic in the piece that brackets en, unique since u_a increases.
    function f_pt_air_temperature(kp, ka, en) result(temp)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in) :: kp, ka, en
        real(wp)             :: temp, hi, qa, qb, qc, disc
        integer              :: k

        if (ka <= 0._wp) then
            temp = en/kp
            return
        end if
        if (en <= (kp + ka*air_cvl)*air_tlo) then
            temp = en/(kp + ka*air_cvl)
            return
        end if
        do k = 1, air_pieces
            hi = air_tlo + air_dt*real(k, wp)
            if (k == air_pieces) exit
            if (kp*hi + ka*((air_u(1, k)*hi + air_u(2, k))*hi + air_u(3, k)) >= en) exit
        end do
        qa = ka*air_u(1, k); qb = kp + ka*air_u(2, k); qc = ka*air_u(3, k) - en
        if (abs(qa)*hi < 1.e-14_wp*abs(qb)) then
            temp = -qc/qb
        else
            disc = sqrt(max(qb*qb - 4._wp*qa*qc, 0._wp))
            if (qb > 0._wp) then
                temp = -2._wp*qc/(qb + disc)
            else
                temp = (-qb + disc)/(2._wp*qa)
            end if
        end if

    end function f_pt_air_temperature

    !> Caloric reference e_c and p_c = rho^2 de_c/drho. JWL's nonzero reference temperature is retained.
    subroutine s_pt_curve(rho, mat, ec, pc, dpc)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: rho
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: ec, pc, dpc
        real(wp)                            :: ea, eb, tref

        ea = mat%a*exp(-mat%r1*mat%rho0/rho)
        eb = mat%b*exp(-mat%r2*mat%rho0/rho)
        tref = 0._wp
        if (mat%t0 > 0._wp) tref = mat%t0*(rho/mat%rho0)**mat%omega
        ec = (ea/mat%r1 + eb/mat%r2)/mat%rho0 - mat%cv_j*tref
        pc = ea + eb - mat%omega*rho*mat%cv_j*tref
        dpc = ((ea*mat%r1 + eb*mat%r2)*mat%rho0/rho)/rho - mat%omega*mat%cv_j*(1._wp + mat%omega)*tref

    end subroutine s_pt_curve

    !> Composition-weighted (CW) law with coefficients blended by the products' heat-capacity share, mapped to a product volume
    !! fraction through the ambient EOS. The ambient cold energy pihat/rho keeps T exact at Y = 0 for a stiffened gas.
    subroutine s_pt_cw_guess(mj, ma, rhoe, mat, alpha, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: alpha
        logical, intent(out)                :: ok
        real(wp)                            :: rho, e, weight, ec, pc, dpc, omega, pihat, pres, temp, rhoa, ua, cva, rg, drg

        alpha = 0._wp; ok = .false.
        rho = mj + ma
        if (.not. (mj > 0._wp .and. ma > 0._wp .and. rho > 0._wp)) return
        if (.not. (mat%cv_j > 0._wp .and. mat%cv_a > 0._wp .and. mat%gamma_a > 0._wp)) return
        e = (rhoe - mj*mat%qv_j - ma*mat%qv_a)/rho
        weight = mj*mat%cv_j/(mj*mat%cv_j + ma*mat%cv_a)
        omega = mat%gamma_a + weight*(mat%omega - mat%gamma_a)
        pihat = (1._wp - weight)*mat%pi_a
        call s_pt_curve(rho, mat, ec, pc, dpc)
        if (mat%air /= 0) then
            temp = f_pt_air_temperature(mj*mat%cv_j, ma, rho*(e - weight*ec))
            if (.not. (ieee_is_finite(temp) .and. temp > 0._wp)) return
            call s_pt_air(temp, ua, cva, rg, drg)
            pres = weight*pc + temp*(mj*mat%omega*mat%cv_j + ma*rg)
            if (.not. (ieee_is_finite(pres) .and. pres > 0._wp)) return
            rhoa = pres/(rg*temp)
        else
            pres = weight*(pc - omega*rho*ec) + omega*rho*e - (omega + 1._wp)*pihat
            temp = (rho*(e - weight*ec) - pihat)/(mj*mat%cv_j + ma*mat%cv_a)
            if (.not. (ieee_is_finite(pres) .and. ieee_is_finite(temp))) return
            if (.not. (temp > 0._wp .and. pres + mat%pi_a > 0._wp)) return
            rhoa = (pres + mat%pi_a)/(mat%gamma_a*mat%cv_a*temp)
        end if
        if (.not. (ieee_is_finite(rhoa) .and. rhoa > 0._wp)) return
        alpha = 1._wp - ma/rhoa
        ok = ieee_is_finite(alpha) .and. alpha > epsilon(1._wp) .and. alpha < 1._wp - epsilon(1._wp)

    end subroutine s_pt_cw_guess

    !> Heat capacity cm and thermal-pressure coefficients am (products) and bm (ambient), per unit volume, and the internal energy
    !! re without the formation energies.
    subroutine s_pt_coefficients(mj, ma, rhoe, mat, cm, am, bm, re)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: cm, am, bm, re

        cm = mj*mat%cv_j + ma*mat%cv_a
        am = mj*mat%omega*mat%cv_j
        bm = ma*mat%gamma_a*mat%cv_a
        re = rhoe - mj*mat%qv_j - ma*mat%qv_a

    end subroutine s_pt_coefficients

    !> One law p = ob (re - ecv) + pcw - (1 + ob) spi of a closed form, with T = (re - ecv - spi)/cm and dpi the density derivative
    !! of its stiffness term at fixed composition. CW takes the cold terms at rho weighted by the heat-capacity share w, equal
    !! density weights them by Y, and the additive rule takes them at the partial density m_j. CWS is CW with spi = pi s at the
    !! relaxed ambient fraction s, which the caller sets.
    subroutine s_pt_law(law, mj, ma, mat, cm, ob, ecv, pcw, spi, dpi)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)                 :: law
        real(wp), intent(in)                :: mj, ma
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: cm, ob, ecv, pcw, spi, dpi
        real(wp)                            :: rho, rc, weight, wp_cold, k, ec, pc, dpc

        rho = mj + ma
        cm = mj*mat%cv_j + ma*mat%cv_a
        ob = (mj*mat%omega*mat%cv_j + ma*mat%gamma_a*mat%cv_a)/cm
        select case (law)
        case (pt_law_cw, pt_law_cws)
            weight = mj*mat%cv_j/cm; wp_cold = weight; rc = rho; k = 1._wp; spi = (1._wp - weight)*mat%pi_a
        case (pt_law_ed)
            weight = mj/rho; wp_cold = weight; rc = rho; k = 1._wp; spi = (ma/rho)*mat%pi_a
        case default
            weight = mj/rho; wp_cold = 1._wp; rc = mj; k = weight; spi = mat%pi_a
        end select
        ecv = 0._wp; pcw = 0._wp; dpi = 0._wp
        if (mj > 0._wp) then
            call s_pt_curve(rc, mat, ec, pc, dpc)
            ecv = weight*rho*ec
            pcw = wp_cold*pc
            dpi = weight*(ec + pc/rc) - wp_cold*k*dpc/ob
        end if

    end subroutine s_pt_law

    !> Pressure and temperature of a closed form (pt_law_*).
    subroutine s_pt_closed_form(law, mj, ma, rhoe, mat, pres, temp, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)                 :: law
        real(wp), intent(in)                :: mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp
        logical, intent(out)                :: ok
        real(wp)                            :: cm, ob, ecv, pcw, spi, dpi, re, ua, cva, rg, drg

        call s_pt_law(law, mj, ma, mat, cm, ob, ecv, pcw, spi, dpi)
        re = rhoe - mj*mat%qv_j - ma*mat%qv_a
        if (mat%air /= 0) then
            temp = f_pt_air_temperature(mj*mat%cv_j, ma, re - ecv)
            call s_pt_air(temp, ua, cva, rg, drg)
            pres = pcw + temp*(mj*mat%omega*mat%cv_j + ma*rg)
        else
            pres = ob*(re - ecv) + pcw - (1._wp + ob)*spi
            temp = (re - ecv - spi)/cm
        end if
        ok = ieee_is_finite(pres) .and. ieee_is_finite(temp) .and. temp > 0._wp .and. pres > 0._wp

    end subroutine s_pt_closed_form

    !> Exact representation at an assigned split: T from the energy and p = aj p_j + aa p_a at that T.
    subroutine s_pt_assigned_state(mj, ma, rhoe, mat, aj, aa, pres, temp, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe, aj, aa
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp
        logical, intent(out)                :: ok
        real(wp)                            :: cm, am, bm, re, ec, pc, dpc, ua, cva, rg, drg

        call s_pt_coefficients(mj, ma, rhoe, mat, cm, am, bm, re)
        call s_pt_curve(mj/aj, mat, ec, pc, dpc)
        if (mat%air /= 0) then
            temp = f_pt_air_temperature(mj*mat%cv_j, ma, re - mj*ec)
            call s_pt_air(temp, ua, cva, rg, drg)
            pres = aj*pc + (am + ma*rg)*temp
        else
            temp = (re - mj*ec - mat%pi_a*aa)/cm
            pres = aj*pc + (am + bm)*temp - mat%pi_a*aa
        end if
        ok = ieee_is_finite(pres) .and. ieee_is_finite(temp) .and. temp > 0._wp .and. pres > 0._wp

    end subroutine s_pt_assigned_state

    !> CWS: CW with the ambient volume fraction s = bm T/(p + pi) solved together with T and p. s is the smaller root of (1 + ob) pi
    !! s^2 - (K + bm pi/cm) s + bm E/cm = 0, E = re - w rho e_c(rho), K = pi + ob E + w p_c(rho).
    subroutine s_pt_cws_fraction(mj, ma, rhoe, mat, aj, aa, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: aj, aa
        logical, intent(out)                :: ok
        real(wp)                            :: cm, am, bm, re, weight, ob, ec, pc, dpc, en, kk, qa, qb, qc, disc, temp, pres

        aj = 0._wp; aa = 0._wp; ok = .false.
        call s_pt_coefficients(mj, ma, rhoe, mat, cm, am, bm, re)
        weight = mj*mat%cv_j/cm; ob = (am + bm)/cm
        call s_pt_curve(mj + ma, mat, ec, pc, dpc)
        en = re - weight*(mj + ma)*ec
        kk = mat%pi_a + ob*en + weight*pc
        qa = (1._wp + ob)*mat%pi_a; qb = kk + bm*mat%pi_a/cm; qc = bm*en/cm
        disc = qb*qb - 4._wp*qa*qc
        if (.not. (en > 0._wp .and. disc >= 0._wp .and. qb > 0._wp)) return
        aa = 2._wp*qc/(qb + sqrt(disc))
        aj = 1._wp - aa
        temp = (en - mat%pi_a*aa)/cm
        pres = kk - qa*aa - mat%pi_a
        ok = ieee_is_finite(aa) .and. aa > 0._wp .and. aa < 1._wp .and. temp > 0._wp .and. pres + mat%pi_a > 0._wp

    end subroutine s_pt_cws_fraction

    !> Tangent stiffened gas: the products cold energy replaced by its tangent at density rhohat (and equilibrium air by its tangent
    !! at temperature thot). The larger root of A2 aj^2 + B1 aj + C0 = 0 is the only one in (0, 1) with positive model temperature;
    !! aa comes from the same quadratic in 1 - aj.
    subroutine s_pt_tsg_fraction(rhohat, thot, mj, ma, rhoe, mat, aj, aa, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: rhohat, thot, mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: aj, aa
        logical, intent(out)                :: ok
        real(wp)                            :: cm, am, bm, re, ec, pc, dpc, qq, kk, a2, b1, c0, sq, b1s, c0s, ua, cva, rg, drg

        aj = 0._wp; aa = 0._wp; ok = .false.
        call s_pt_coefficients(mj, ma, rhoe, mat, cm, am, bm, re)
        call s_pt_curve(rhohat, mat, ec, pc, dpc)
        qq = pc + mat%pi_a
        kk = re - mj*(ec + pc/rhohat) - mat%pi_a
        if (mat%air /= 0) then
            call s_pt_air(thot, ua, cva, rg, drg)
            cm = mj*mat%cv_j + ma*cva; bm = ma*rg
            kk = kk - ma*(ua - cva*thot)
        end if
        if (.not. (kk + qq > 0._wp .and. qq > 0._wp .and. ieee_is_finite(kk))) return
        a2 = qq*(am + bm + cm); b1 = (am + bm)*kk - qq*(am + cm); c0 = -am*kk
        sq = sqrt(b1*b1 - 4._wp*a2*c0)
        if (b1 <= 0._wp) then
            aj = (-b1 + sq)/(2._wp*a2)
        else
            aj = -2._wp*c0/(b1 + sq)
        end if
        b1s = -(2._wp*a2 + b1); c0s = a2 + b1 + c0
        sq = sqrt(b1s*b1s - 4._wp*a2*c0s)
        if (b1s < 0._wp) then
            aa = 2._wp*c0s/(-b1s + sq)
        else
            aa = (-b1s - sq)/(2._wp*a2)
        end if
        ok = ieee_is_finite(aj) .and. ieee_is_finite(aa) .and. aj > 0._wp .and. aj < 1._wp .and. aa > 0._wp .and. aa < 1._wp

    end subroutine s_pt_tsg_fraction

    !> Root of the problem without the cold curve (the stiffened-gas start 1 - s_SG; alpha_0 = am/(am + bm) for an ideal ambient).
    subroutine s_pt_sg_fraction(mj, ma, rhoe, mat, aj, aa, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: aj, aa
        logical, intent(out)                :: ok
        real(wp)                            :: cm, am, bm, re, qa, qb, qc, bb, cc, sq, ec, pc, dpc, ua, cva, rg, drg

        call s_pt_coefficients(mj, ma, rhoe, mat, cm, am, bm, re)
        if (mat%air /= 0) then
            ! b at T(1), the temperature with the products filling the cell
            call s_pt_curve(mj, mat, ec, pc, dpc)
            call s_pt_air(max(f_pt_air_temperature(mj*mat%cv_j, ma, re - mj*ec), 0._wp), ua, cva, rg, drg)
            aj = am/(am + ma*rg); aa = ma*rg/(am + ma*rg)
        else if (mat%pi_a == 0._wp) then
            aj = am/(am + bm); aa = bm/(am + bm)
        else
            qa = mat%pi_a*(cm + am + bm); qb = mat%pi_a*(cm + bm) + (am + bm)*re; qc = bm*re
            aa = 2._wp*qc/(qb + sqrt(qb*qb - 4._wp*qa*qc))
            aj = 1._wp - aa
            if (aa >= 0.5_wp) then
                ! alpha small: take it from the same quadratic written in alpha, so that it keeps its digits
                bb = qb - 2._wp*qa; cc = am*(mat%pi_a - re); sq = sqrt(bb*bb - 4._wp*qa*cc)
                if (bb > 0._wp) then
                    aj = 2._wp*cc/(-bb - sq)
                else
                    aj = (-bb + sq)/(2._wp*qa)
                end if
            end if
        end if
        ok = ieee_is_finite(aj) .and. ieee_is_finite(aa) .and. aj > 0._wp .and. aj < 1._wp .and. aa > 0._wp .and. aa < 1._wp

    end subroutine s_pt_sg_fraction

    !> Volume fractions of a rule (pt_rule_*); ok is false where the rule has no admissible fraction.
    subroutine s_pt_rule_fraction(rule, mj, ma, rhoe, mat, aj, aa, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)                 :: rule
        real(wp), intent(in)                :: mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: aj, aa
        logical, intent(out)                :: ok
        real(wp)                            :: rhohat, thot, re, ec, pc, dpc
        integer                             :: r

        aj = 0._wp; aa = 0._wp; ok = .false.
        if (.not. (mj > 0._wp .and. ma > 0._wp)) return
        ! Without stiffness CWS is CW.
        r = rule
        if (mat%air /= 0 .and. rule == pt_rule_cws) r = pt_rule_cw
        if (mat%air /= 0 .and. rule == pt_rule_tsg_cws) r = pt_rule_tsg_cw
        select case (r)
        case (pt_rule_cw)
            call s_pt_cw_guess(mj, ma, rhoe, mat, aj, ok)
            aa = 1._wp - aj
        case (pt_rule_cws)
            call s_pt_cws_fraction(mj, ma, rhoe, mat, aj, aa, ok)
        case (pt_rule_tsg_rho, pt_rule_tsg_cw, pt_rule_tsg_cws)
            rhohat = mj + ma
            if (r == pt_rule_tsg_cw) call s_pt_cw_guess(mj, ma, rhoe, mat, aj, ok)
            if (r == pt_rule_tsg_cws) call s_pt_cws_fraction(mj, ma, rhoe, mat, aj, aa, ok)
            if (ok) rhohat = mj/aj
            thot = 0._wp
            if (mat%air /= 0) then
                ! The air tangent is taken at T_CW for TSG(CW) and at T(1) otherwise.
                re = rhoe - mj*mat%qv_j - ma*mat%qv_a
                if (ok) then
                    call s_pt_curve(mj + ma, mat, ec, pc, dpc)
                    thot = f_pt_air_temperature(mj*mat%cv_j, ma, re - mj*mat%cv_j/(mj*mat%cv_j + ma*mat%cv_a)*(mj + ma)*ec)
                else
                    call s_pt_curve(mj, mat, ec, pc, dpc)
                    thot = f_pt_air_temperature(mj*mat%cv_j, ma, re - mj*ec)
                end if
                ok = .false.
                if (.not. (ieee_is_finite(thot) .and. thot > 0._wp)) return
            end if
            call s_pt_tsg_fraction(rhohat, thot, mj, ma, rhoe, mat, aj, aa, ok)
        case (pt_rule_ed)
            aj = mj/(mj + ma); aa = ma/(mj + ma); ok = .true.
        case (pt_rule_sg)
            call s_pt_sg_fraction(mj, ma, rhoe, mat, aj, aa, ok)
        end select

    end subroutine s_pt_rule_fraction

    !> Damped isothermal wall-density inverse with a checked pressure residual.
    subroutine s_jwl_wall_density(rho_from, p_from, p_to, mat, rho_to, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: rho_from, p_from, p_to
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: rho_to
        logical, intent(out)                :: ok
        real(wp)                            :: ec, pc, dpc, temp, thermal, residual, derivative, allowance, step, trial, fc, dc
        integer                             :: it, inner
        logical                             :: accepted

        rho_to = rho_from
        ok = .false.
        if (.not. (rho_from > 0._wp .and. p_from > 0._wp .and. p_to > 0._wp)) return
        if (.not. (mat%omega > 0._wp .and. mat%cv_j > 0._wp .and. mat%t0 >= 0._wp)) return
        if (.not. (ieee_is_finite(rho_from) .and. ieee_is_finite(p_from) .and. ieee_is_finite(p_to))) return
        call s_pt_curve(rho_from, mat, ec, pc, dpc)
        temp = (p_from - pc)/(mat%omega*rho_from*mat%cv_j)
        if (.not. (temp > 0._wp .and. ieee_is_finite(temp))) return

        do it = 1, 80
            call s_pt_curve(rho_to, mat, ec, pc, dpc)
            thermal = mat%omega*rho_to*mat%cv_j*temp
            residual = pc + thermal - p_to
            derivative = dpc + mat%omega*mat%cv_j*temp
            if (.not. (ieee_is_finite(residual) .and. ieee_is_finite(derivative))) return
            if (derivative <= 0._wp) return
            allowance = 16._wp*epsilon(1._wp)*(abs(pc) + abs(thermal) + abs(p_to))
            if (abs(residual) <= allowance) then
                ok = .true.
                return
            end if
            ! Stay positive without flooring density; backtrack until the pressure residual decreases.
            step = max(-0.5_wp*rho_to, min(0.5_wp*rho_to, residual/derivative))
            accepted = .false.
            do inner = 1, 24
                trial = rho_to - step
                call s_pt_curve(trial, mat, ec, pc, dpc)
                fc = pc + mat%omega*trial*mat%cv_j*temp - p_to
                dc = dpc + mat%omega*mat%cv_j*temp
                if (ieee_is_finite(fc) .and. dc > 0._wp .and. abs(fc) < abs(residual)) then
                    accepted = .true.
                    exit
                end if
                step = 0.5_wp*step
            end do
            if (.not. accepted) return
            rho_to = trial
        end do

    end subroutine s_jwl_wall_density

    !> Residual in log(alpha_j/alpha_a). Compute both volumes independently, including near a pure phase.
    subroutine s_pt_trial(x, mj, ma, rhoe, mat, aj, aa, temp, pj, pa, residual, derivative)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: x, mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: aj, aa, temp, pj, pa, residual, derivative
        real(wp)                            :: z, rj, ra, ec, pc, dpc, cvsum, dtemp, ua, cva, rg, drg

        z = exp(-abs(x))
        if (x >= 0._wp) then
            aj = 1._wp/(1._wp + z); aa = z/(1._wp + z)
        else
            aj = z/(1._wp + z); aa = 1._wp/(1._wp + z)
        end if
        rj = mj/aj; ra = ma/aa
        call s_pt_curve(rj, mat, ec, pc, dpc)
        if (mat%air /= 0) then
            temp = f_pt_air_temperature(mj*mat%cv_j, ma, rhoe - mj*(ec + mat%qv_j) - ma*mat%qv_a)
            call s_pt_air(temp, ua, cva, rg, drg)
            cvsum = mj*mat%cv_j + ma*cva
            dtemp = pc*aj*aa/cvsum
            pj = pc + mat%omega*rj*mat%cv_j*temp
            pa = ra*rg*temp
            residual = pj - pa
            derivative = -(dpc + mat%omega*mat%cv_j*temp)*rj*aa + mat%omega*rj*mat%cv_j*dtemp - ra*(aj*rg*temp + (rg + drg*temp) &
                           & *dtemp)
            return
        end if
        cvsum = mj*mat%cv_j + ma*mat%cv_a
        temp = (rhoe - mj*(ec + mat%qv_j) - ma*mat%qv_a - mat%pi_a*aa)/cvsum
        dtemp = (pc + mat%pi_a)*aj*aa/cvsum
        pj = pc + mat%omega*rj*mat%cv_j*temp
        pa = mat%gamma_a*ra*mat%cv_a*temp - mat%pi_a
        residual = pj - pa
        derivative = -(dpc + mat%omega*mat%cv_j*temp)*rj*aa + mat%omega*rj*mat%cv_j*dtemp - mat%gamma_a*mat%cv_a*ra*(aj*temp &
                       & + dtemp)

    end subroutine s_pt_trial

    !> Equilibrium sound speed from dv/dp along de = -p dv at fixed constituent masses.
    subroutine s_pt_sound(mj, ma, aj, aa, pres, temp, mat, c2, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, aj, aa, pres, temp
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: c2
        logical, intent(out)                :: ok
        real(wp)                            :: rj, ra, rho, yj, ya, ec, pc, dpc, jp, jt, ap, at, vp, vt, ep, et, dvs
        real(wp)                            :: ua, cva, rg, drg

        rho = mj + ma; rj = mj/aj; ra = ma/aa
        yj = mj/rho; ya = ma/rho
        call s_pt_curve(rj, mat, ec, pc, dpc)
        dpc = dpc + mat%omega*mat%cv_j*temp
        ok = dpc > 0._wp
        c2 = 0._wp
        if (.not. ok) return
        jp = 1._wp/dpc; jt = -mat%omega*rj*mat%cv_j/dpc
        if (mat%air /= 0) then
            call s_pt_air(temp, ua, cva, rg, drg)
            ap = 1._wp/(rg*temp); at = -ra*(rg + drg*temp)/(rg*temp)
        else
            cva = mat%cv_a
            ap = 1._wp/(mat%gamma_a*mat%cv_a*temp); at = -ra/temp
        end if
        vp = -yj*jp/rj**2 - ya*ap/ra**2
        vt = -yj*jt/rj**2 - ya*at/ra**2
        ep = yj*pc*jp/rj**2 - ya*mat%pi_a*ap/ra**2
        et = yj*mat%cv_j + ya*cva + yj*pc*jt/rj**2 - ya*mat%pi_a*at/ra**2
        ok = et + pres*vt > 0._wp
        if (.not. ok) return
        dvs = vp - vt*(ep + pres*vp)/(et + pres*vt)
        ok = dvs < 0._wp
        if (.not. ok) return
        c2 = -1._wp/(rho**2*dvs)
        ok = ieee_is_finite(c2) .and. c2 > 0._wp

    end subroutine s_pt_sound

    !> Accept only a finite, positive, hyperbolic equilibrium with a measured pressure residual.
    subroutine s_pt_accept(x, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok, tol_in)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: x, mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp, aj, aa, c2
        logical, intent(out)                :: ok
        real(wp), intent(in), optional      :: tol_in
        real(wp)                            :: pj, pa, residual, derivative, tol, roundoff, scale, allowance

        call s_pt_trial(x, mj, ma, rhoe, mat, aj, aa, temp, pj, pa, residual, derivative)
        tol = max(64._wp*epsilon(1._wp), 1.e-10_wp)
        if (present(tol_in)) then
            if (tol_in > 0._wp) tol = max(64._wp*epsilon(1._wp), tol_in)
        end if
        pres = pj
        ! Subtracting the ambient stiffness has an unavoidable precision-dependent error bound.
        roundoff = 8._wp*epsilon(1._wp)*(abs(pa + mat%pi_a) + abs(mat%pi_a))
        scale = max(abs(pj), abs(pa), tiny(1._wp))
        allowance = tol*scale
        ! Do not turn an unresolved pressure into success through an oversized roundoff allowance.
        if (roundoff <= sqrt(epsilon(1._wp))*scale) allowance = max(allowance, roundoff)
        c2 = 0._wp
        ok = ieee_is_finite(pres) .and. ieee_is_finite(temp) .and. temp > 0._wp .and. pres > 0._wp .and. abs(residual) <= allowance
        if (ok) call s_pt_sound(mj, ma, aj, aa, pres, temp, mat, c2, ok)

    end subroutine s_pt_accept

    !> CW residual gate: if |p_j - p_a| <= 1e-4 max(|p_j|, |p_a|) at the CW split, return the split refined by one Newton step in
    !! rho_j, with p the mean of the constituent pressures, if the refined residual is within tau**2. Since x = ln(m_j) - ln(rho_j -
    !! Y rho), that step is x - ln(1 + R/R_x).
    subroutine s_pt_gate(x, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: x, mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp, aj, aa, c2
        logical, intent(out)                :: ok
        real(wp), parameter                 :: tau = 1.e-4_wp
        real(wp)                            :: pj, pa, residual, derivative, ratio

        pres = 0._wp; c2 = 0._wp; ok = .false.
        call s_pt_trial(x, mj, ma, rhoe, mat, aj, aa, temp, pj, pa, residual, derivative)
        if (.not. (abs(residual) <= tau*max(abs(pj), abs(pa)) .and. derivative /= 0._wp)) return
        ratio = 1._wp + residual/derivative
        if (.not. (ieee_is_finite(ratio) .and. ratio > 0._wp)) return
        call s_pt_trial(x - log(ratio), mj, ma, rhoe, mat, aj, aa, temp, pj, pa, residual, derivative)
        pres = 0.5_wp*(pj + pa)
        ! A Newton step from a residual of tau leaves O(tau**2); a larger one means the step failed, so the solver takes over.
        ok = ieee_is_finite(pres) .and. ieee_is_finite(temp) .and. temp > 0._wp .and. pres > 0._wp .and. abs(residual) &
                            & <= max(tau*tau, 64._wp*epsilon(1._wp))*max(abs(pj), abs(pa))
        if (ok) call s_pt_sound(mj, ma, aj, aa, pres, temp, mat, c2, ok)

    end subroutine s_pt_gate

    !> Input check and the closed forms for a cell holding one phase; done is false when both phases are present.
    subroutine s_pt_single_phase(mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok, done)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp, aj, aa, c2
        logical, intent(out)                :: ok, done
        real(wp)                            :: ec, pc, dpc, tref, pref, dpref, ua, cva, rg, drg

        pres = 0._wp; temp = 0._wp; aj = 0._wp; aa = 0._wp; c2 = 0._wp; ok = .false.; done = .true.
        if (.not. (mj >= 0._wp .and. ma >= 0._wp .and. mj + ma > 0._wp .and. ieee_is_finite(rhoe))) return
        if (.not. (mat%cv_j > 0._wp .and. mat%cv_a > 0._wp .and. mat%gamma_a > 0._wp)) return
        if (mj == 0._wp) then
            aa = 1._wp
            if (mat%air /= 0) then
                temp = f_pt_air_temperature(0._wp, ma, rhoe - ma*mat%qv_a)
                call s_pt_air(temp, ua, cva, rg, drg)
                pres = ma*rg*temp
                c2 = rg*temp*(1._wp + (rg + drg*temp)/cva)
            else
                temp = (rhoe - ma*mat%qv_a - mat%pi_a)/(ma*mat%cv_a)
                pres = mat%gamma_a*ma*mat%cv_a*temp - mat%pi_a
                c2 = (1._wp + mat%gamma_a)*(pres + mat%pi_a)/ma
            end if
        else if (ma == 0._wp) then
            aj = 1._wp
            call s_pt_curve(mj, mat, ec, pc, dpc)
            temp = (rhoe/mj - ec - mat%qv_j)/mat%cv_j
            pres = pc + mat%omega*mj*mat%cv_j*temp
            tref = mat%t0*(mj/mat%rho0)**mat%omega
            pref = pc + mat%omega*mj*mat%cv_j*tref
            dpref = dpc + mat%omega*mat%cv_j*(1._wp + mat%omega)*tref
            c2 = dpref + (1._wp + mat%omega)*(pres - pref)/mj
        else
            done = .false.
            return
        end if
        ok = temp > 0._wp .and. pres > 0._wp .and. c2 > 0._wp .and. ieee_is_finite(c2)

    end subroutine s_pt_single_phase

    !> Safeguarded Newton in x from x0: steps limited to 4 and halved until |p_j - p_a| decreases.
    subroutine s_pt_newton(x0, limit, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok, nit)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: x0, limit, mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp, aj, aa, c2
        logical, intent(out)                :: ok
        integer, intent(inout)              :: nit
        real(wp)                            :: x, candidate, dx, pj, pa, residual, derivative, fc, dc
        integer                             :: it, inner

        x = x0
        do it = 1, 24
            call s_pt_accept(x, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok)
            if (ok) return
            nit = nit + 1
            call s_pt_trial(x, mj, ma, rhoe, mat, aj, aa, temp, pj, pa, residual, derivative)
            if (.not. ieee_is_finite(derivative) .or. derivative == 0._wp) return
            dx = max(-4._wp, min(4._wp, residual/derivative))
            do inner = 1, 12
                candidate = max(-limit, min(limit, x - dx))
                call s_pt_trial(candidate, mj, ma, rhoe, mat, aj, aa, temp, pj, pa, fc, dc)
                if (ieee_is_finite(fc) .and. abs(fc) < abs(residual)) exit
                dx = 0.5_wp*dx
            end do
            if (inner > 12) return
            x = candidate
        end do

    end subroutine s_pt_newton

    !> Root in the bracket [left, right] (fl = residual at left) by Newton steps kept inside it, else bisection.
    subroutine s_pt_bracket(left, right, fl, mj, ma, rhoe, mat, x, pres, temp, aj, aa, c2, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(inout)             :: left, right, fl
        real(wp), intent(in)                :: mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: x, pres, temp, aj, aa, c2
        logical, intent(out)                :: ok
        real(wp)                            :: candidate, dx, pj, pa, fc, dc
        integer                             :: it

        x = 0.5_wp*(left + right)
        do it = 1, 100
            call s_pt_accept(x, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok)
            if (ok) return
            call s_pt_trial(x, mj, ma, rhoe, mat, aj, aa, temp, pj, pa, fc, dc)
            if (.not. ieee_is_finite(fc)) return
            if ((fl <= 0._wp .and. fc >= 0._wp) .or. (fl >= 0._wp .and. fc <= 0._wp)) then
                right = x
            else
                left = x; fl = fc
            end if
            candidate = 0.5_wp*(left + right)
            if (dc /= 0._wp) then
                dx = x - fc/dc
                if (dx > left .and. dx < right) candidate = dx
            end if
            if (candidate == x) return
            x = candidate
        end do

    end subroutine s_pt_bracket

    !> Scan [-limit, limit] in 128 cells, refine every sign change, and return the accepted root nearest x0.
    subroutine s_pt_scan(x0, limit, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: x0, limit, mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp, aj, aa, c2
        logical, intent(out)                :: ok
        real(wp)                            :: x, left, right, fl, fprev, previous, trial, pj, pa, residual, derivative, distance
        real(wp)                            :: pbest, tbest, abest, bbest, cbest
        integer                             :: scan
        logical                             :: accepted

        previous = -limit
        call s_pt_trial(previous, mj, ma, rhoe, mat, aj, aa, temp, pj, pa, fprev, derivative)
        distance = huge(1._wp)
        ok = .false.
        do scan = 1, 128
            trial = -limit + 2._wp*limit*real(scan, wp)/128._wp
            call s_pt_trial(trial, mj, ma, rhoe, mat, aj, aa, temp, pj, pa, residual, derivative)
            if (ieee_is_finite(fprev) .and. ieee_is_finite(residual)) then
                if ((fprev <= 0._wp .and. residual >= 0._wp) .or. (fprev >= 0._wp .and. residual <= 0._wp)) then
                    left = previous; right = trial; fl = fprev
                    call s_pt_bracket(left, right, fl, mj, ma, rhoe, mat, x, pres, temp, aj, aa, c2, accepted)
                    if (accepted .and. abs(x - x0) < distance) then
                        distance = abs(x - x0)
                        pbest = pres; tbest = temp; abest = aj; bbest = aa; cbest = c2
                        ok = .true.
                    end if
                end if
            end if
            previous = trial; fprev = residual
        end do
        if (ok) then
            pres = pbest; temp = tbest; aj = abest; aa = bbest; c2 = cbest
        end if

    end subroutine s_pt_scan

    !> Start of the PT solve. The default is the CW split, or TSG(CWS) for a stiffened ambient, where CW often has no split.
    pure integer function f_pt_start(start, mat)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)                 :: start
        type(jwl_pt_parameters), intent(in) :: mat

        f_pt_start = start
        if (start == pt_rule_default .and. mat%pi_a > 0._wp) f_pt_start = pt_rule_cws

    end function f_pt_start

    !> Fast PT: keep the existing split if it is in equilibrium; else the predictor behind the residual gate; else a safeguarded
    !! Newton in x = ln(alpha_j/alpha_a); else a bracketed scan. Mass and energy are conserved and failure is explicit. The default
    !! start gates the CW split and iterates from the carried split (else alpha_j = Y); any other start (pt_rule_*) gates and
    !! iterates from that rule's split. nit counts Newton updates (the gate counts one, the scan 128).
    subroutine s_jwl_pt_equilibrium(mj, ma, rhoe, alpha_guess, start, mat, pres, temp, aj, aa, c2, ok, nit)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe, alpha_guess
        integer, intent(in)                 :: start
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp, aj, aa, c2
        logical, intent(out)                :: ok
        integer, intent(out)                :: nit
        real(wp)                            :: limit, x0, alpha_cw, aj0, aa0
        logical                             :: done, cw_ok
        integer                             :: rule

        nit = 0
        rule = f_pt_start(start, mat)
        call s_pt_single_phase(mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok, done)
        if (done) return
        x0 = log(mj) - log(ma)
        if (start == pt_rule_default .and. alpha_guess > epsilon(1._wp) .and. alpha_guess < 1._wp - epsilon(1._wp)) then
            x0 = log(alpha_guess) - log(1._wp - alpha_guess)
            call s_pt_accept(x0, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok)
            if (ok) return
        end if
        if (rule == pt_rule_default) then
            call s_pt_cw_guess(mj, ma, rhoe, mat, alpha_cw, cw_ok)
            if (cw_ok) then
                x0 = log(alpha_cw) - log(1._wp - alpha_cw)
                nit = 1
                call s_pt_gate(x0, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok)
                if (ok) return
            end if
        else
            call s_pt_rule_fraction(rule, mj, ma, rhoe, mat, aj0, aa0, cw_ok)
            if (cw_ok) then
                x0 = log(aj0) - log(aa0)
                nit = 1
                call s_pt_gate(x0, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok)
                if (ok) return
            end if
        end if
        ! The volume coordinate has no subtraction of nearly equal densities and no dimensional floor.
        limit = -2.5_wp*log(epsilon(1._wp))
        x0 = max(-limit, min(limit, x0))
        call s_pt_newton(x0, limit, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok, nit)
        if (.not. ok) then
            nit = nit + 128
            call s_pt_scan(x0, limit, mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok)
        end if

    end subroutine s_jwl_pt_equilibrium

    !> F = alpha_a (p_j - p_a)/T at the split (aj, aa) with T from the energy, its derivative in aj, T' = dT/daj and the ambient
    !! thermal-pressure coefficient bm. F decreases in aj and is convex for a stiffened ambient, and its zero is the PT state.
    subroutine s_pt_residual_full(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm, pc, dpc, cva, rg, drg)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: aj, aa, mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: temp, tp, f, df, bm, pc, dpc, cva, rg, drg
        real(wp)                            :: cm, am, re, rj, ec, pp, g, gp, dbm, ua

        am = mj*mat%omega*mat%cv_j
        re = rhoe - mj*mat%qv_j - ma*mat%qv_a
        rj = mj/aj
        call s_pt_curve(rj, mat, ec, pc, dpc)
        pp = pc + mat%pi_a
        if (mat%air /= 0) then
            temp = f_pt_air_temperature(mj*mat%cv_j, ma, re - mj*ec)
            call s_pt_air(temp, ua, cva, rg, drg)
            cm = mj*mat%cv_j + ma*cva; bm = ma*rg; dbm = ma*drg
        else
            cva = mat%cv_a; rg = mat%gamma_a*mat%cv_a; drg = 0._wp
            cm = mj*mat%cv_j + ma*cva; bm = ma*rg; dbm = 0._wp
            temp = (re - mj*ec - mat%pi_a*aa)/cm
        end if
        tp = pp/cm
        g = pp/temp + am/aj
        gp = -dpc*rj/(aj*temp) - pp*tp/(temp*temp) - am/(aj*aj)
        f = aa*g - bm
        df = -g + aa*gp - dbm*tp

    end subroutine s_pt_residual_full

    subroutine s_pt_residual(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: aj, aa, mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: temp, tp, f, df, bm
        real(wp)                            :: pc, dpc, cva, rg, drg

        call s_pt_residual_full(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm, pc, dpc, cva, rg, drg)

    end subroutine s_pt_residual

    !> Start of Fast PT with T above its rounding level tau and F >= 0: the root without the cold curve if it qualifies, else a
    !! search on the bracket [sU, sL] of the ambient volume fraction, where L points have T <= tau and U points have T > tau and F <
    !! 0. Each step tries the Newton point from U or the zero of the chord of the concave T, and a bisection follows any step that
    !! did not halve the bracket. ns counts the steps; ok is false when no such point is resolvable.
    subroutine s_fast_pt_start(mj, ma, rhoe, mat, have_u, su0, tu0, fu0, dfu0, sl0, aj, aa, ns, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe, su0, tu0, fu0, dfu0, sl0
        type(jwl_pt_parameters), intent(in) :: mat
        logical, intent(in)                 :: have_u
        real(wp), intent(out)               :: aj, aa
        integer, intent(out)                :: ns
        logical, intent(out)                :: ok
        real(wp)                            :: re, ecmax, ec, pc, dpc, tau, sl, su, tl, tu, fu, dfu, x, w, wb, temp, tp, f, df, bm
        logical                             :: inside, accel, have_tl
        integer                             :: k

        ns = 0
        re = rhoe - mj*mat%qv_j - ma*mat%qv_a
        ecmax = (mat%a/mat%r1 + mat%b/mat%r2)/mat%rho0
        call s_pt_sg_fraction(mj, ma, rhoe, mat, aj, aa, inside)
        sl = 1._wp; have_tl = .false.; tl = 0._wp
        if (inside) sl = aa
        if (sl0 < sl) sl = sl0
        if (sl < 1._wp) then
            call s_pt_residual(1._wp - sl, sl, mj, ma, rhoe, mat, tl, tp, f, df, bm)
            have_tl = .true.
        end if
        if (mat%air /= 0) then
            tau = 8._wp*epsilon(1._wp)*(abs(re) + mj*ecmax)/(mj*mat%cv_j + ma*mat%cv_a)
        else
            ec = ecmax
            if (sl < 1._wp) call s_pt_curve(mj/(1._wp - sl), mat, ec, pc, dpc)
            tau = 8._wp*epsilon(1._wp)*(abs(re) + mj*ec + mat%pi_a*sl)/(mj*mat%cv_j + ma*mat%cv_a)
        end if
        ok = inside .and. sl == aa .and. tl > tau
        if (ok) return
        if (have_u .and. tu0 > tau .and. su0 < sl) then
            su = su0; tu = tu0; fu = fu0; dfu = dfu0
        else
            su = 0._wp
            call s_pt_residual(1._wp, 0._wp, mj, ma, rhoe, mat, tu, tp, fu, dfu, bm)
            if (.not. tu > tau) return
        end if
        x = su + fu/dfu
        accel = .true.; wb = sl - su
        do k = 1, 400
            if (.not. (x > su .and. x < sl)) then
                x = 0.5_wp*(su + sl); accel = .false.
            end if
            call s_pt_residual(1._wp - x, x, mj, ma, rhoe, mat, temp, tp, f, df, bm)
            if (.not. temp > tau) then
                sl = x; tl = temp; have_tl = .true.
            else
                if (f >= 0._wp) then
                    aj = 1._wp - x; aa = x; ns = k; ok = .true.
                    return
                end if
                su = x; tu = temp; fu = f; dfu = df
            end if
            w = sl - su
            if (w <= 4._wp*epsilon(1._wp)*sl) return
            if (accel .and. w > 0.5_wp*wb) then
                x = 0.5_wp*(su + sl); accel = .false.; wb = w
                cycle
            end if
            wb = w; accel = .true.
            x = su + fu/dfu
            if (.not. (x > su .and. x < sl)) then
                x = 0.5_wp*(su + sl)
                if (have_tl) x = su + (sl - su)*(tu - tau)/(tu - tl)
            end if
        end do

    end subroutine s_fast_pt_start

    !> Fast PT as analysed in the paper: Newton on F in the products volume fraction. The carried split alpha_guess, else the split
    !! of the rule start (pt_rule_*, the default being CW for an ideal ambient and TSG(CWS) for a stiffened one), is taken if F >= 0
    !! there, at once or after one Newton step; otherwise s_fast_pt_start supplies the start. From F >= 0 the iterates rise to the
    !! root, so the loop ends at |F|/bm <= tol or at the rounding floor, where the best iterate is returned. A step on T F replaces
    !! the Newton step where T still changes fast. nit counts Newton steps and start-phase steps.
    subroutine s_fast_pt(mj, ma, rhoe, alpha_guess, start, mat, pres, temp, aj, aa, c2, ok, nit, tol_in)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe, alpha_guess
        integer, intent(in)                 :: start
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp, aj, aa, c2
        logical, intent(out)                :: ok
        integer, intent(out)                :: nit
        real(wp), intent(in), optional      :: tol_in
        real(wp)                            :: tol, tp, f, df, bm, d, q, th, phi, phi_prev, phi_best, aj_best, aa_best
        real(wp)                            :: aj2, aa2, t2, tp2, f2, df2, bm2, re, ec, pc, dpc, cva, rg, drg
        real(wp)                            :: pc2, dpc2, cva2, rg2, drg2, temp_best, bm_best, pc_best, dpc_best
        real(wp)                            :: cva_best, rg_best, drg_best, rho, rj, ra, yj, ya, jp, jt, ap, at
        real(wp)                            :: vp, vt, ep, et, dvs, dpct, su0, tu0, fu0, dfu0, sl0
        logical                             :: done, have, trial, have_u
        integer                             :: rule, n, ns

        nit = 0
        call s_pt_single_phase(mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok, done)
        if (done) return
        ok = .false.
        tol = max(1.e-6_wp, 64._wp*epsilon(1._wp))
        if (present(tol_in)) then
            if (tol_in > 0._wp) tol = max(tol_in, 64._wp*epsilon(1._wp))
        end if
        ! An equilibrium with T > 0 exists exactly when the products filling the cell alone leave T > 0.
        re = rhoe - mj*mat%qv_j - ma*mat%qv_a
        ec = (mat%a/mat%r1 + mat%b/mat%r2)/mat%rho0
        if (.not. (mat%a >= 0._wp .and. mat%b >= 0._wp .and. re > mj*ec)) then
            call s_pt_curve(mj, mat, ec, pc, dpc)
            if (.not. (re > mj*ec)) return
        end if
        n = 0; ns = 0; trial = .false.; have_u = .false.; su0 = 0._wp; tu0 = 0._wp; fu0 = 0._wp; dfu0 = 0._wp; sl0 = 1._wp
        if (start == pt_rule_default .and. alpha_guess > epsilon(1._wp) .and. alpha_guess < 1._wp - epsilon(1._wp)) then
            aj = alpha_guess; aa = 1._wp - alpha_guess
            call s_pt_residual_full(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm, pc, dpc, cva, rg, drg)
            if (temp > 0._wp .and. ieee_is_finite(temp) .and. ieee_is_finite(f) .and. ieee_is_finite(df)) then
                if (f >= -tol*bm) then
                    trial = .true.
                else if (df < 0._wp) then
                    have_u = .true.; su0 = aa; tu0 = temp; fu0 = f; dfu0 = df
                    d = -f/df; aj2 = aj + d; aa2 = aa - d
                    if (aj2 > 0._wp .and. aa2 > 0._wp) then
                        call s_pt_residual_full(aj2, aa2, mj, ma, rhoe, mat, t2, tp2, f2, df2, bm2, pc2, dpc2, cva2, rg2, drg2)
                        if (t2 > 0._wp .and. ieee_is_finite(t2) .and. ieee_is_finite(f2) .and. ieee_is_finite(df2)) then
                            if (f2 >= -tol*bm2) then
                                aj = aj2; aa = aa2; temp = t2; tp = tp2; f = f2; df = df2; bm = bm2
                                pc = pc2; dpc = dpc2; cva = cva2; rg = rg2; drg = drg2
                                n = 1; trial = .true.
                            else
                                su0 = aa2; tu0 = t2; fu0 = f2; dfu0 = df2
                            end if
                        else if (t2 <= 0._wp) then
                            sl0 = min(sl0, aa2)
                        end if
                    end if
                end if
            else if (temp <= 0._wp) then
                sl0 = min(sl0, aa)
            end if
        end if
        if (.not. trial) then
            rule = f_pt_start(start, mat)
            if (rule == pt_rule_default) rule = pt_rule_cw
            call s_pt_rule_fraction(rule, mj, ma, rhoe, mat, aj, aa, have)
            if (have) then
                call s_pt_residual_full(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm, pc, dpc, cva, rg, drg)
                if (temp > 0._wp .and. ieee_is_finite(temp) .and. ieee_is_finite(f) .and. ieee_is_finite(df)) then
                    if (f >= -tol*bm) then
                        trial = .true.
                    else if (df < 0._wp) then
                        if (.not. have_u .or. aa > su0) then
                            have_u = .true.; su0 = aa; tu0 = temp; fu0 = f; dfu0 = df
                        end if
                        d = -f/df; aj2 = aj + d; aa2 = aa - d
                        if (aj2 > 0._wp .and. aa2 > 0._wp) then
                            call s_pt_residual_full(aj2, aa2, mj, ma, rhoe, mat, t2, tp2, f2, df2, bm2, pc2, dpc2, cva2, rg2, drg2)
                            if (t2 > 0._wp .and. ieee_is_finite(t2) .and. ieee_is_finite(f2) .and. ieee_is_finite(df2)) then
                                if (f2 >= -tol*bm2) then
                                    aj = aj2; aa = aa2; temp = t2; tp = tp2; f = f2; df = df2; bm = bm2
                                    pc = pc2; dpc = dpc2; cva = cva2; rg = rg2; drg = drg2
                                    n = 1; trial = .true.
                                else if (aa2 > su0) then
                                    su0 = aa2; tu0 = t2; fu0 = f2; dfu0 = df2
                                end if
                            else if (t2 <= 0._wp) then
                                sl0 = min(sl0, aa2)
                            end if
                        end if
                    end if
                else if (temp <= 0._wp) then
                    sl0 = min(sl0, aa)
                end if
            end if
        end if
        if (.not. trial) then
            call s_fast_pt_start(mj, ma, rhoe, mat, have_u, su0, tu0, fu0, dfu0, sl0, aj, aa, ns, have)
            nit = ns
            if (.not. have) return
            call s_pt_residual_full(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm, pc, dpc, cva, rg, drg)
        end if
        phi_prev = huge(1._wp); phi_best = huge(1._wp); aj_best = aj; aa_best = aa
        temp_best = temp; bm_best = bm; pc_best = pc; dpc_best = dpc; cva_best = cva; rg_best = rg; drg_best = drg
        do
            phi = f/bm
            if (abs(phi) < abs(phi_best)) then
                phi_best = phi; aj_best = aj; aa_best = aa; temp_best = temp; bm_best = bm
                pc_best = pc; dpc_best = dpc; cva_best = cva; rg_best = rg; drg_best = drg
            end if
            if (abs(phi) <= tol) exit
            d = -f/df
            if ((n > 0 .and. abs(phi) >= abs(phi_prev)) .or. n >= 200 .or. abs(d) <= 2._wp*epsilon(1._wp)*min(aj, aa)) then
                aj = aj_best; aa = aa_best; temp = temp_best; bm = bm_best
                pc = pc_best; dpc = dpc_best; cva = cva_best; rg = rg_best; drg = drg_best
                exit
            end if
            n = n + 1; phi_prev = phi
            th = d*tp/temp
            if (f > 0._wp .and. th > 0.5_wp .and. th < 1._wp) then
                q = d/(1._wp - th)
                if (q < aa) then
                    call s_pt_residual_full(aj + q, aa - q, mj, ma, rhoe, mat, t2, tp2, f2, df2, bm2, pc2, dpc2, cva2, rg2, drg2)
                    if (t2 > 0._wp .and. f2 >= 0._wp) then
                        aj = aj + q; aa = aa - q; temp = t2; tp = tp2; f = f2; df = df2; bm = bm2
                        pc = pc2; dpc = dpc2; cva = cva2; rg = rg2; drg = drg2
                        cycle
                    end if
                    if (t2 > 0._wp) d = max(d, q - f2/df2)
                end if
            end if
            if (d >= aa) d = 0.5_wp*aa
            if (-d >= aj) d = -0.5_wp*aj
            aj = aj + d; aa = aa - d
            if (.not. (aj > 0._wp .and. aa > 0._wp)) return
            call s_pt_residual_full(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm, pc, dpc, cva, rg, drg)
            if (.not. (temp > 0._wp .and. ieee_is_finite(f) .and. ieee_is_finite(df))) return
        end do
        nit = n + ns
        if (mat%air /= 0) then
            pres = aj*pc + (mj*mat%omega*mat%cv_j + bm)*temp
        else
            pres = aj*pc + (mj*mat%omega*mat%cv_j + bm)*temp - mat%pi_a*aa
        end if
        ok = ieee_is_finite(pres) .and. ieee_is_finite(temp) .and. temp > 0._wp .and. pres > 0._wp
        if (.not. ok) return
        rho = mj + ma; rj = mj/aj; ra = ma/aa; yj = mj/rho; ya = ma/rho
        dpct = dpc + mat%omega*mat%cv_j*temp
        ok = dpct > 0._wp
        c2 = 0._wp
        if (.not. ok) return
        jp = 1._wp/dpct; jt = -mat%omega*rj*mat%cv_j/dpct
        if (mat%air /= 0) then
            ap = 1._wp/(rg*temp); at = -ra*(rg + drg*temp)/(rg*temp)
        else
            ap = 1._wp/(mat%gamma_a*mat%cv_a*temp); at = -ra/temp
        end if
        vp = -yj*jp/rj**2 - ya*ap/ra**2
        vt = -yj*jt/rj**2 - ya*at/ra**2
        ep = yj*pc*jp/rj**2 - ya*mat%pi_a*ap/ra**2
        et = yj*mat%cv_j + ya*cva + yj*pc*jt/rj**2 - ya*mat%pi_a*at/ra**2
        ok = et + pres*vt > 0._wp
        if (.not. ok) return
        dvs = vp - vt*(ep + pres*vp)/(et + pres*vt)
        ok = dvs < 0._wp
        if (.not. ok) return
        c2 = -1._wp/(rho**2*dvs)
        ok = ieee_is_finite(c2) .and. c2 > 0._wp

    end subroutine s_fast_pt

    !> Fast residual-only evaluation (no dpc, tp, gp, df) for the volume-fraction gate.
    subroutine s_pt_residual_val(aj, aa, mj, ma, rhoe, mat, temp, f, bm)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: aj, aa, mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: temp, f, bm
        real(wp)                            :: cm, re, rj, ec, pc, dpc, ua, cva, rg, drg

        re = rhoe - mj*mat%qv_j - ma*mat%qv_a
        rj = mj/aj
        call s_pt_curve(rj, mat, ec, pc, dpc)
        if (mat%air /= 0) then
            temp = f_pt_air_temperature(mj*mat%cv_j, ma, re - mj*ec)
            call s_pt_air(temp, ua, cva, rg, drg)
            bm = ma*rg
        else
            rg = mat%gamma_a*mat%cv_a
            cm = mj*mat%cv_j + ma*mat%cv_a; bm = ma*rg
            temp = (re - mj*ec - mat%pi_a*aa)/cm
        end if
        f = aa*((pc + mat%pi_a)/temp + mj*mat%omega*mat%cv_j/aj) - bm

    end subroutine s_pt_residual_val

    !> Fast PT relaxation for flow callers that only need (aj, aa, ok, nit): skips pres, temp, c2 and uses residual-only gate.
    subroutine s_fast_pt_relax(mj, ma, rhoe, alpha_guess, start, mat, aj, aa, ok, nit, hot_rej, tol_in, used_scan)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe, alpha_guess
        integer, intent(in)                 :: start
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: aj, aa
        logical, intent(out)                :: ok, hot_rej
        integer, intent(out)                :: nit
        real(wp), intent(in), optional      :: tol_in
        logical, intent(out), optional      :: used_scan
        real(wp)                            :: tol, temp, tp, f, df, bm, d, q, th, phi, phi_prev, phi_best, aj_best, aa_best
        real(wp)                            :: aj2, aa2, t2, tp2, f2, df2, bm2, re, ec, pc, dpc, su0, tu0, fu0, dfu0, sl0
        real(wp)                            :: temp_best
        logical                             :: have, trial, have_u
        integer                             :: rule, n, ns

        nit = 0; hot_rej = .false.
        if (present(used_scan)) used_scan = .false.
        if (.not. (mj >= 0._wp .and. ma >= 0._wp .and. mj + ma > 0._wp .and. ieee_is_finite(rhoe))) then
            aj = 0._wp; aa = 0._wp; ok = .false.; return
        end if
        if (mj == 0._wp) then
            aj = 0._wp; aa = 1._wp; ok = .true.; return
        end if
        if (ma == 0._wp) then
            aj = 1._wp; aa = 0._wp; ok = .true.; return
        end if
        ok = .false.
        tol = max(1.e-6_wp, 64._wp*epsilon(1._wp))
        if (present(tol_in)) then
            if (tol_in > 0._wp) tol = max(tol_in, 64._wp*epsilon(1._wp))
        end if
        re = rhoe - mj*mat%qv_j - ma*mat%qv_a
        ec = (mat%a/mat%r1 + mat%b/mat%r2)/mat%rho0
        if (.not. (mat%a >= 0._wp .and. mat%b >= 0._wp .and. re > mj*ec)) then
            call s_pt_curve(mj, mat, ec, pc, dpc)
            if (.not. (re > mj*ec)) return
        end if
        n = 0; ns = 0; trial = .false.; have_u = .false.; su0 = 0._wp; tu0 = 0._wp; fu0 = 0._wp; dfu0 = 0._wp; sl0 = 1._wp
        if (start == pt_rule_default .and. alpha_guess > epsilon(1._wp) .and. alpha_guess < 1._wp - epsilon(1._wp)) then
            aj = alpha_guess; aa = 1._wp - alpha_guess
            call s_pt_residual_val(aj, aa, mj, ma, rhoe, mat, temp, f, bm)
            if (temp > 0._wp .and. ieee_is_finite(temp) .and. ieee_is_finite(f) .and. abs(f) <= tol*bm) then
                ok = .true.; return
            end if
            call s_pt_residual(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm)
            if (temp > 0._wp .and. ieee_is_finite(temp) .and. ieee_is_finite(f) .and. ieee_is_finite(df)) then
                if (f >= -tol*bm) then
                    trial = .true.
                else if (df < 0._wp) then
                    have_u = .true.; su0 = aa; tu0 = temp; fu0 = f; dfu0 = df
                    d = -f/df; aj2 = aj + d; aa2 = aa - d
                    if (aj2 > 0._wp .and. aa2 > 0._wp) then
                        call s_pt_residual(aj2, aa2, mj, ma, rhoe, mat, t2, tp2, f2, df2, bm2)
                        if (t2 > 0._wp .and. ieee_is_finite(t2) .and. ieee_is_finite(f2) .and. ieee_is_finite(df2)) then
                            if (f2 >= -tol*bm2) then
                                aj = aj2; aa = aa2; temp = t2; tp = tp2; f = f2; df = df2; bm = bm2
                                n = 1; trial = .true.
                            else
                                su0 = aa2; tu0 = t2; fu0 = f2; dfu0 = df2
                            end if
                        else if (t2 <= 0._wp) then
                            sl0 = min(sl0, aa2)
                        end if
                    end if
                end if
            else if (temp <= 0._wp) then
                sl0 = min(sl0, aa)
            end if
            if (.not. trial) hot_rej = .true.
        end if
        if (.not. trial) then
            rule = f_pt_start(start, mat)
            if (rule == pt_rule_default) rule = pt_rule_cw
            call s_pt_rule_fraction(rule, mj, ma, rhoe, mat, aj, aa, have)
            if (have) then
                call s_pt_residual_val(aj, aa, mj, ma, rhoe, mat, temp, f, bm)
                if (temp > 0._wp .and. ieee_is_finite(temp) .and. ieee_is_finite(f) .and. abs(f) <= tol*bm) then
                    ok = .true.; return
                end if
                call s_pt_residual(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm)
                if (temp > 0._wp .and. ieee_is_finite(temp) .and. ieee_is_finite(f) .and. ieee_is_finite(df)) then
                    if (f >= -tol*bm) then
                        trial = .true.
                    else if (df < 0._wp) then
                        if (.not. have_u .or. aa > su0) then
                            have_u = .true.; su0 = aa; tu0 = temp; fu0 = f; dfu0 = df
                        end if
                        d = -f/df; aj2 = aj + d; aa2 = aa - d
                        if (aj2 > 0._wp .and. aa2 > 0._wp) then
                            call s_pt_residual(aj2, aa2, mj, ma, rhoe, mat, t2, tp2, f2, df2, bm2)
                            if (t2 > 0._wp .and. ieee_is_finite(t2) .and. ieee_is_finite(f2) .and. ieee_is_finite(df2)) then
                                if (f2 >= -tol*bm2) then
                                    aj = aj2; aa = aa2; temp = t2; tp = tp2; f = f2; df = df2; bm = bm2
                                    n = 1; trial = .true.
                                else if (aa2 > su0) then
                                    su0 = aa2; tu0 = t2; fu0 = f2; dfu0 = df2
                                end if
                            else if (t2 <= 0._wp) then
                                sl0 = min(sl0, aa2)
                            end if
                        end if
                    end if
                else if (temp <= 0._wp) then
                    sl0 = min(sl0, aa)
                end if
            end if
        end if
        if (.not. trial) then
            call s_fast_pt_start(mj, ma, rhoe, mat, have_u, su0, tu0, fu0, dfu0, sl0, aj, aa, ns, have)
            if (present(used_scan)) used_scan = (ns > 0)
            nit = ns
            if (.not. have) return
            call s_pt_residual(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm)
        end if
        phi_prev = huge(1._wp); phi_best = huge(1._wp); aj_best = aj; aa_best = aa; temp_best = temp
        do
            phi = f/bm
            if (abs(phi) < abs(phi_best)) then
                phi_best = phi; aj_best = aj; aa_best = aa; temp_best = temp
            end if
            if (abs(phi) <= tol) exit
            d = -f/df
            if ((n > 0 .and. abs(phi) >= abs(phi_prev)) .or. n >= 200 .or. abs(d) <= 2._wp*epsilon(1._wp)*min(aj, aa)) then
                aj = aj_best; aa = aa_best; temp = temp_best
                exit
            end if
            n = n + 1; phi_prev = phi
            th = d*tp/temp
            if (f > 0._wp .and. th > 0.5_wp .and. th < 1._wp) then
                q = d/(1._wp - th)
                if (q < aa) then
                    call s_pt_residual(aj + q, aa - q, mj, ma, rhoe, mat, t2, tp2, f2, df2, bm2)
                    if (t2 > 0._wp .and. f2 >= 0._wp) then
                        aj = aj + q; aa = aa - q; temp = t2; tp = tp2; f = f2; df = df2; bm = bm2
                        cycle
                    end if
                    if (t2 > 0._wp) d = max(d, q - f2/df2)
                end if
            end if
            if (d >= aa) d = 0.5_wp*aa
            if (-d >= aj) d = -0.5_wp*aj
            aj = aj + d; aa = aa - d
            if (.not. (aj > 0._wp .and. aa > 0._wp)) return
            call s_pt_residual(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm)
            if (.not. (temp > 0._wp .and. ieee_is_finite(f) .and. ieee_is_finite(df))) return
        end do
        nit = n + ns
        ok = ieee_is_finite(temp) .and. temp > 0._wp

    end subroutine s_fast_pt_relax

    !> Full PT equilibrium in (rho_j, rho_a, T, p) by a scaled 4x4 Newton system: from the given volume fraction, then, if that
    !! fails or none is usable, from the CW predictor (else alpha_j = Y_j).
    subroutine s_jwl_pt_equilibrium_matrix(mj, ma, rhoe, alpha_guess, start, mat, pres, temp, aj, aa, c2, ok, nit, tol_in)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe, alpha_guess
        integer, intent(in)                 :: start
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp, aj, aa, c2
        logical, intent(out)                :: ok
        integer, intent(out)                :: nit
        real(wp), intent(in), optional      :: tol_in
        real(wp)                            :: alpha_cw, aa0
        logical                             :: done, cw_ok
        integer                             :: rule

        nit = 0
        rule = f_pt_start(start, mat)
        call s_pt_single_phase(mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok, done)
        if (done) return
        ! The 4x4 system is written for constant heat capacities.
        if (mat%air /= 0) then
            ok = .false.
            return
        end if
        if (rule /= pt_rule_ed .and. alpha_guess > epsilon(1._wp) .and. alpha_guess < 1._wp - epsilon(1._wp)) then
            call s_pt_matrix_newton(mj, ma, rhoe, alpha_guess, mat, pres, temp, aj, aa, c2, ok, nit, tol_in)
            if (ok) return
        end if
        if (rule == pt_rule_default) then
            call s_pt_cw_guess(mj, ma, rhoe, mat, alpha_cw, cw_ok)
        else
            call s_pt_rule_fraction(rule, mj, ma, rhoe, mat, alpha_cw, aa0, cw_ok)
        end if
        if (.not. cw_ok) alpha_cw = mj/(mj + ma)
        call s_pt_matrix_newton(mj, ma, rhoe, alpha_cw, mat, pres, temp, aj, aa, c2, ok, nit, tol_in)

    end subroutine s_jwl_pt_equilibrium_matrix

    !> Damped 4x4 Newton from the split alpha_guess. Every iterate is tested with the Fast PT acceptance, so the pressure tolerance
    !! is relative to p and the returned state conserves energy exactly.
    subroutine s_pt_matrix_newton(mj, ma, rhoe, alpha_guess, mat, pres, temp, aj, aa, c2, ok, nit, tol_in)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe, alpha_guess
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: pres, temp, aj, aa, c2
        logical, intent(out)                :: ok
        integer, intent(inout)              :: nit
        real(wp), intent(in), optional      :: tol_in
        real(wp)                            :: rho, x(4), f(4), jac(4, 4), step(4), trial(4), ft(4), jt(4, 4)
        real(wp)                            :: tscale, scale, norm0, norm1, damp, aguess, pj, pa, residual, derivative
        integer                             :: it, ls
        logical                             :: solved

        rho = mj + ma
        ! Scales use the energy without qv, so a common shift of the formation energies leaves the iteration unchanged.
        tscale = max(abs(rhoe - mj*mat%qv_j - ma*mat%qv_a)/(mj*mat%cv_j + ma*mat%cv_a), 1._wp)
        scale = max(rho*tscale*max(mat%cv_j, mat%cv_a), 1._wp)
        ! Unknowns rho_k/rho, T/tscale, p/scale; start at the guessed split with T from energy and p = p_j.
        aguess = min(1._wp - epsilon(1._wp), max(epsilon(1._wp), alpha_guess))
        call s_pt_trial(log(aguess) - log(1._wp - aguess), mj, ma, rhoe, mat, aj, aa, temp, pj, pa, residual, derivative)
        x(1) = mj/(rho*aj); x(2) = ma/(rho*aa); x(3) = max(temp/tscale, 1.e-8_wp); x(4) = max(pj/scale, 1.e-8_wp)
        do it = 1, 2000
            call s_pt_accept(log(mj*x(2)) - log(ma*x(1)), mj, ma, rhoe, mat, pres, temp, aj, aa, c2, ok, tol_in)
            if (ok) return
            nit = nit + 1
            call s_pt_matrix_system(x, mj, ma, rhoe, mat, rho, tscale, scale, f, jac)
            norm0 = maxval(abs(f))
            if (.not. ieee_is_finite(norm0)) return
            call s_pt_solve4(jac, -f, step, solved)
            if (.not. solved) return
            damp = 1._wp
            do ls = 1, 24
                trial = x + damp*step
                if (minval(trial(1:3)) > 0._wp) then
                    call s_pt_matrix_system(trial, mj, ma, rhoe, mat, rho, tscale, scale, ft, jt)
                    norm1 = maxval(abs(ft))
                    if (ieee_is_finite(norm1) .and. norm1 < norm0) exit
                end if
                damp = 0.5_wp*damp
            end do
            if (ls > 24) return
            x = trial
        end do

    end subroutine s_pt_matrix_newton

    !> Residual and analytic Jacobian of the four PT equations; pressure and energy rows share the scale ps.
    subroutine s_pt_matrix_system(x, mj, ma, rhoe, mat, rs, ts, ps, f, j)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: x(4), mj, ma, rhoe, rs, ts, ps
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: f(4), j(4, 4)
        real(wp)                            :: rj, ra, t, p, ec, pc, dpc, pj, pa

        rj = x(1)*rs; ra = x(2)*rs; t = x(3)*ts; p = x(4)*ps
        call s_pt_curve(rj, mat, ec, pc, dpc)
        pj = pc + mat%omega*rj*mat%cv_j*t
        pa = mat%gamma_a*ra*mat%cv_a*t - mat%pi_a
        f(1) = (pj - p)/ps; f(2) = (pa - p)/ps
        f(3) = mj/rj + ma/ra - 1._wp
        f(4) = (mj*(ec + mat%qv_j + mat%cv_j*t) + ma*(mat%qv_a + mat%cv_a*t + mat%pi_a/ra) - rhoe)/ps
        j = 0._wp
        j(1, 1) = rs*(dpc + mat%omega*mat%cv_j*t)/ps; j(1, 3) = mat%omega*rj*mat%cv_j*ts/ps; j(1, 4) = -1._wp
        j(2, 2) = rs*mat%gamma_a*mat%cv_a*t/ps; j(2, 3) = mat%gamma_a*ra*mat%cv_a*ts/ps; j(2, 4) = -1._wp
        j(3, 1) = -mj*rs/rj**2; j(3, 2) = -ma*rs/ra**2
        j(4, 1) = mj*pc*rs/rj**2/ps; j(4, 2) = -ma*mat%pi_a*rs/ra**2/ps
        j(4, 3) = (mj*mat%cv_j + ma*mat%cv_a)*ts/ps

    end subroutine s_pt_matrix_system

    !> Gaussian elimination with partial pivoting for the 4x4 Newton update.
    subroutine s_pt_solve4(a, b, x, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)  :: a(4, 4), b(4)
        real(wp), intent(out) :: x(4)
        logical, intent(out)  :: ok
        real(wp)              :: m(4, 5), scale, tmp
        integer               :: i, j, k, piv

        m(:,1:4) = a; m(:,5) = b; ok = .false.
        do k = 1, 3
            piv = k
            do i = k + 1, 4
                if (abs(m(i, k)) > abs(m(piv, k))) piv = i
            end do
            if (abs(m(piv, k)) <= tiny(1._wp)) return
            if (piv /= k) then
                do j = k, 5
                    tmp = m(k, j); m(k, j) = m(piv, j); m(piv, j) = tmp
                end do
            end if
            do i = k + 1, 4
                scale = m(i, k)/m(k, k); m(i,k:5) = m(i,k:5) - scale*m(k,k:5)
            end do
        end do
        if (abs(m(4, 4)) <= tiny(1._wp)) return
        x(4) = m(4, 5)/m(4, 4)
        do i = 3, 1, -1
            tmp = m(i, 5)
            do j = i + 1, 4
                tmp = tmp - m(i, j)*x(j)
            end do
            if (abs(m(i, i)) <= tiny(1._wp)) return
            x(i) = tmp/m(i, i)
        end do
        ok = all(ieee_is_finite(x))

    end subroutine s_pt_solve4

    !> Optional post-solve diagnostics: detect F < 0 (above-root) return, optionally apply one admissible below-root Newton step,
    !! and measure the mixed-cell sound-speed ratio c_HLLC / c_PT for constant-caloric mixtures.
    subroutine s_pt_diag_eval(mj, ma, rhoe, mat, aj, aa, restore, above_root, restored, changed, ratio, ratio_ok, pres_pr_out, &
                              & pres_pr_ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        real(wp), intent(in)                :: mj, ma, rhoe
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(inout)             :: aj, aa
        logical, intent(in)                 :: restore
        logical, intent(out)                :: above_root, restored, changed, ratio_ok
        real(wp), intent(out)               :: ratio
        real(wp), intent(out), optional     :: pres_pr_out
        logical, intent(out), optional      :: pres_pr_ok
        real(wp)                            :: temp, tp, f, df, bm, d, aj2, aa2, t2, tp2, f2, df2, bm2
        real(wp)                            :: rho, rj, ra, ec, pc, dpc, pres, c2_pt, kj, ka, c2_hllc
        logical                             :: ok_pt

        above_root = .false.; restored = .false.; changed = .false.; ratio = 0._wp; ratio_ok = .false.
        if (present(pres_pr_out)) pres_pr_out = 0._wp
        if (present(pres_pr_ok)) pres_pr_ok = .false.
        if (.not. (mj > 0._wp .and. ma > 0._wp .and. aj > 0._wp .and. aa > 0._wp)) return
        call s_pt_residual(aj, aa, mj, ma, rhoe, mat, temp, tp, f, df, bm)
        above_root = (temp > 0._wp .and. ieee_is_finite(f) .and. f < 0._wp)
        if (restore .and. above_root .and. ieee_is_finite(df) .and. df < 0._wp) then
            d = -f/df
            aj2 = aj + d; aa2 = aa - d
            if (aj2 > 0._wp .and. aa2 > 0._wp .and. ieee_is_finite(aj2) .and. ieee_is_finite(aa2)) then
                call s_pt_residual(aj2, aa2, mj, ma, rhoe, mat, t2, tp2, f2, df2, bm2)
                if (t2 > 0._wp .and. ieee_is_finite(f2) .and. f2 >= 0._wp) then
                    restored = .true.
                    changed = (aj2 /= aj .or. aa2 /= aa)
                    aj = aj2; aa = aa2; temp = t2
                end if
            end if
        end if
        if (mat%air /= 0 .or. .not. (temp > 0._wp .and. ieee_is_finite(temp))) return
        rho = mj + ma; rj = mj/aj; ra = ma/aa
        call s_pt_curve(rj, mat, ec, pc, dpc)
        if (present(pres_pr_out)) then
            pres_pr_out = pc + mat%omega*rj*mat%cv_j*temp
            if (present(pres_pr_ok)) pres_pr_ok = ieee_is_finite(pres_pr_out)
        end if
        pres = mat%gamma_a*ra*mat%cv_a*temp - mat%pi_a
        if (.not. (ieee_is_finite(pres) .and. pres + mat%pi_a > 0._wp)) return
        call s_pt_sound(mj, ma, aj, aa, pres, temp, mat, c2_pt, ok_pt)
        if (.not. (ok_pt .and. c2_pt > 0._wp)) return
        kj = rj*(dpc + mat%omega*(1._wp + mat%omega)*mat%cv_j*temp)
        ka = (1._wp + mat%gamma_a)*(pres + mat%pi_a)
        c2_hllc = (aj*kj + aa*ka)/rho
        if (c2_hllc > 0._wp .and. ieee_is_finite(c2_hllc/c2_pt)) then
            ratio = sqrt(c2_hllc/c2_pt)
            ratio_ok = ieee_is_finite(ratio)
        end if

    end subroutine s_pt_diag_eval

    !> Isothermal density scaling factor for a closed-form JWL mixture closure (pt_law_*) at a slip IBM ghost point. Keeps Y_GP =
    !! Y_IP and solves p_law(scale*mj_ip, scale*ma_ip, T_ip) = pres_gp. When pres_gp == pres_ip, returns 1.
    subroutine s_pt_closed_form_wall_density(law, mj_ip, ma_ip, sa_ip, pres_ip, pres_gp, mat, scale_gp, ok)

        $:GPU_ROUTINE(parallelism='[seq]')

        integer, intent(in)                 :: law
        real(wp), intent(in)                :: mj_ip, ma_ip, sa_ip, pres_ip, pres_gp
        type(jwl_pt_parameters), intent(in) :: mat
        real(wp), intent(out)               :: scale_gp
        logical, intent(out)                :: ok
        real(wp)                            :: cm, ob, ecv, pcw, spi, dpi, temp_ip, lo, hi, mid, f_mid
        integer                             :: iter

        scale_gp = 1._wp; ok = .true.
        if (abs(pres_gp - pres_ip) <= 1.e-14_wp*max(abs(pres_ip), 1._wp)) return
        ok = .false.
        if (.not. (mj_ip >= 0._wp .and. ma_ip >= 0._wp .and. mj_ip + ma_ip > 0._wp)) return
        call s_pt_law(law, mj_ip, ma_ip, mat, cm, ob, ecv, pcw, spi, dpi)
        if (law == pt_law_cws) spi = sa_ip*mat%pi_a
        if (.not. (cm > 0._wp .and. ob > 0._wp)) return
        temp_ip = (pres_ip - pcw + spi)/(ob*cm)
        if (.not. (temp_ip > 0._wp .and. ieee_is_finite(temp_ip))) return
        lo = 1.e-4_wp; hi = 1.e2_wp
        do iter = 1, 80
            mid = sqrt(lo*hi)
            call s_pt_law(law, mid*mj_ip, mid*ma_ip, mat, cm, ob, ecv, pcw, spi, dpi)
            if (law == pt_law_cws) spi = sa_ip*mat%pi_a
            f_mid = ob*cm*temp_ip + pcw - spi - pres_gp
            if (abs(f_mid) <= 1.e-10_wp*max(abs(pres_gp), 1._wp)) then
                scale_gp = mid; ok = .true.; return
            end if
            if (f_mid > 0._wp) then
                hi = mid
            else
                lo = mid
            end if
        end do
        scale_gp = sqrt(lo*hi)
        ok = ieee_is_finite(scale_gp) .and. scale_gp > 0._wp

    end subroutine s_pt_closed_form_wall_density

end module m_jwl_pt
