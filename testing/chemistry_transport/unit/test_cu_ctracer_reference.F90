! Cross-check of the convective gas operator against Laura Fowler's cuctracer (reference/cu_ntiedtke_ctrans.F90,
! verbatim from PACE-DAAQ/MMM-physics), on new Tiedtke's real columns (columns/ntiedtke_*.txt).
!
! cuctracer takes new Tiedtke's indices, which the exports do not hold. They are derived from the fluxes (k = 1 at
! the ground; mfu(k) and mfd(k) are on half level nz+1-k, counted from the top): kctop and kdtop are the highest
! half levels with updraft and downdraft flux (kdtop = nz+1, the scheme's value, without a downdraft), lddraf is
! whether the downdraft has flux, and kcbot is the top of the scheme's sub-cloud ramp, the highest half level with
! updraft flux from which mfu_b*((p(1) - p(g))/(p(1) - p(b)))**e (e = 2 for mid-level convection) gives the flux on
! every face g below it within 1e-12 relative. On the synthetic columns of ntiedtke_column.F90 the derivation must
! give the scheme's own kcbot, kctop, kdtop and lddraf.
!
! The derived indices put no flux on half levels kctop-1 and kdtop-1, the last ones cuctracer's masks keep. A hand
! column with indices set one half level lower puts flux there: cu_ntiedtke_ctrans_run must give the tendencies
! worked by hand from the routine within 1e-12 of the largest, and conserve mass on dp/g.
!
! Hand columns (columns/cuctracer_hand.txt, written by columns/make_cuctracer_hand.py) run the routine's branches
! that the captured fixtures do not reach: its lowest-layer correction, its least flux, a downdraft that ends above
! the ground, and its gate on kcbot - kctop. Each carries its indices, derived from its fluxes, and the tendency of
! the variant that reproduces cuctracer; the script checks that the variant differs by more than 1e-3 of its largest
! tendency from the variant with that branch switched off (for the gate: is zero where the ungated one is not). Per
! hand column: cu_ntiedtke_ctrans_run equals the variant within 1e-12 of its largest tendency (both exactly zero for
! the gate) and conserves mass on dp/g, and the routine shows the branch: a gas in the lowest layer ends at zero
! within 1e-12 of its start; every flux is below the least flux, 1e-10; the downdraft has no flux on the top face
! of layer 1; kcbot - kctop < 1 and the routine transports once kcbot is one half level lower.
!
! Each fixture carries, after the column and its reference, a step dt_x at which our Courant number is at most
! 0.5 (one substep) and cuctracer's moist one, the updraft flux on a half level over the mass of the layer above
! per step, is at most 0.8 (it does not scale the fluxes); the derived indices; the production operator's
! one-step tendency from the independent layer-budget reference; and the tendency of the one-step variant that
! reproduces cuctracer (ntiedtke_reference.CUCTRACER: entering concentration, downdraft started 10/90, net
! compensation with the layer above, the scheme's moist coordinates, its gate, masks, lowest-layer correction and
! least flux). The gases are passed to cuctracer as they are. At dt_x, per fixture:
!   - the Fortran derivation of the indices gives the fixture's;
!   - both Courant numbers are within their limits;
!   - cu_ntiedtke_ctrans_run equals the variant within 1e-12 of the variant's largest tendency;
!   - the production tendency (q(dt_x) - q0)/dt_x equals its reference within 1e-13 of the largest;
!   - both conserve mass in their own coordinates, ours on m_d and cuctracer's on dp/g, within 1e-12;
!   - the m_d-weighted L1 difference between the production tendency and cuctracer's, over the production
!     tendency's L1 norm, is within l1_bound, for each species that is neither uniform nor zero.
! cuctracer skips mid-level convection: on the mid-level column it must return exactly zero, and the L1 check is
! not made there. cuctracer reads the updraft's detrainment only from layer kctop-1 (counted from the top, the layer
! just above the plume's top face) down, so it never reads the detrainment higher up that the detrainment_outside
! column exports and the production adapter drops.
program test_cu_ctracer_reference

   use mpas_kind_types, only: RKIND
   use unit_assert, only: check, finish
   use cu_ntiedtke_ctrans, only: cu_ntiedtke_ctrans_run
   use mpas_atmphys_cu_gas, only: cu_gas_ntiedtke_plumes, cu_gas_operator
   use mpas_atmphys_pbl_edmf, only: pbl_edmf_column
   use mpas_atmphys_tracer_column, only: relative_mass_residual
   use ntiedtke_column, only: nz_column => nz, ncol, column_name, column_set, direct_output, make_columns, &
                              run_direct

   implicit none

   ! gravity of the scheme's pressure layers in the capture (MPAS gravity)
   real(RKIND), parameter :: g = 9.80616_RKIND
   ! Regression pin, not a threshold from the specification: 1.5 times the largest L1 difference between the
   ! production tendency and cuctracer's measured over every captured column that cuctracer transports
   ! (measure_cu_ntiedtke.py --measure on the six-hour 120-km capture, measured 2026-12-15: 0.906478, the
   ! aloft species in a deep column; the downdraft's compensation with the layer above makes most of it).
   real(RKIND), parameter :: l1_bound = 1.5_RKIND*0.906478_RKIND
   character(len=*), parameter :: cases(7) = [character(len=20) :: 'deep_max_courant', 'deep_median', &
                                              'deep_max_downdraft', 'shallow_median', 'midlevel_max_base', &
                                              'shallow_max_courant', 'detrainment_outside']
   type(column_set) :: set
   type(direct_output) :: dout
   logical, dimension(ncol) :: ldcum, lddraf
   integer, dimension(ncol) :: kctype, kcbot, kctop, kdtop
   real(RKIND), dimension(ncol,nz_column) :: pmfu, pmfd

   character(len=4096) :: dir
   character(len=2048) :: comment
   real(RKIND), allocatable :: m_d(:), p(:), mfu(:), mfd(:), detru(:), detrd(:), qtu(:), qtd(:), qv(:)
   real(RKIND), allocatable :: q0(:,:), qref(:,:), r_py(:,:), r_var(:,:), q(:,:), r_prod(:,:), r_ctr(:,:)
   real(RKIND), allocatable :: Mu(:,:), Du(:,:), Nd(:,:), Dd(:,:), Eu(:,:), Ed(:,:), m_moist(:)
   ! the hand column with flux on the masked half levels
   real(RKIND) :: h_mfu(8), h_mfd(8), h_du(8), h_dd(8), h_p(9), h_q(1,8), h_r(1,8), h_expect(8,2)
   integer :: h_ix(3,2), j
   real(RKIND) :: dt, dt_x, courant, courant_moist, worst_prod, worst_ctr, worst_var, worst_mass, l1(5), den
   integer :: ic, i, k, n, nz, nt, nsub_ref, nsub, nclosed, ktype, status, errflg, ix_ref(4), d_kcbot, d_kctop, &
              d_kdtop
   logical :: ok, ok_plumes, ok_op, d_lddraf, midlevel

   ! the derivation of the indices on the synthetic columns, against the scheme's own
   call make_columns(set)
   call run_direct(set, dout, ldcum=ldcum, lddraf=lddraf, kctype=kctype, kcbot=kcbot, kctop=kctop, kdtop=kdtop, &
                   pmfu=pmfu, pmfd=pmfd)
   do i = 1, ncol
      if (kctype(i) == 0) cycle
      call derive_indices(pmfu(i,nz_column:1:-1), pmfd(i,nz_column:1:-1), set%pint(i,:,1), kctype(i), d_kcbot, &
                          d_kctop, d_kdtop, d_lddraf)
      write(*,'(a,a,a,3i4,a,l2,a,3i4,a,l2)') 'synthetic ', trim(column_name(i)), ': scheme kcbot kctop kdtop', &
         kcbot(i), kctop(i), kdtop(i), ' lddraf', lddraf(i), '; derived', d_kcbot, d_kctop, d_kdtop, ' lddraf', &
         d_lddraf
      call check(d_kcbot == kcbot(i) .and. d_kctop == kctop(i) .and. d_kdtop == kdtop(i) .and. &
                 (d_lddraf .eqv. lddraf(i)), trim(column_name(i))//': the indices derived from the fluxes are '// &
                 'the scheme''s kcbot, kctop, kdtop and lddraf')
   end do
   call check(count(kctype /= 0) == 3 .and. count(lddraf) >= 1, &
              'the synthetic columns cover three active types and a downdraft')

   ! Flux on the half levels the masks keep last. Eight layers of dp = 100 Pa; an updraft rooted in layer 1 with
   ! flux 1 on faces 2 to 5 (export indices 1 to 4), detraining in layer 5; a downdraft with flux 1/2 on faces 2
   ! to 4, entering in layer 4 and leaving in layer 1 (the self-test's hand column of ntiedtke_reference). The
   ! fluxes give kcbot 8, kctop 5, kdtop 6. With kctop 6 and kdtop 7, set by hand, flux lies on half levels
   ! kctop-1 and kdtop-1, where cuctracer keeps the fluxes but not the plume gas, and the downdraft starts on
   ! half level kdtop with flux flowing into it. The expected tendencies, times the layer mass, are worked by
   ! hand from the routine (the Python variant gives them too): F2 = 1.85, F3 = 2.35, F4 = 2.85, F5 = 3.5 with
   ! the indices from the fluxes, and F2 = 1.4, F3 = 1.9, F4 = 3, F5 = 0 one half level lower (dt = 1 s).
   h_mfu = 0.0_RKIND
   h_mfu(1:4) = 1.0_RKIND
   h_mfd = 0.0_RKIND
   h_mfd(1:3) = -0.5_RKIND
   h_du = 0.0_RKIND
   h_du(5) = 1.0_RKIND
   h_dd = 0.0_RKIND
   h_p = [(1800.0_RKIND - 100.0_RKIND*k, k = 0, 8)]
   h_q(1,:) = [4.0_RKIND, 3.0_RKIND, 2.0_RKIND, 1.0_RKIND, 0.5_RKIND, 0.25_RKIND, 0.0_RKIND, 0.0_RKIND]
   h_ix(:,1) = [8, 5, 6]
   h_ix(:,2) = [8, 6, 7]
   h_expect(:,1) = [-1.85_RKIND, -0.5_RKIND, -0.5_RKIND, -0.65_RKIND, 3.5_RKIND, 0.0_RKIND, 0.0_RKIND, &
                    0.0_RKIND]*g/100.0_RKIND
   h_expect(:,2) = [-1.4_RKIND, -0.5_RKIND, -1.1_RKIND, 3.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND, &
                    0.0_RKIND]*g/100.0_RKIND
   call derive_indices(h_mfu, h_mfd, h_p, 1, d_kcbot, d_kctop, d_kdtop, d_lddraf)
   call check(all([d_kcbot, d_kctop, d_kdtop] == h_ix(:,1)) .and. d_lddraf .and. h_mfu(10-h_ix(2,2)) > 0.0_RKIND &
              .and. h_mfd(10-h_ix(3,2)) < 0.0_RKIND, 'masked half levels: the fluxes give kcbot 8, kctop 5, '// &
              'kdtop 6, and one half level lower flux lies on half levels kctop-1 and kdtop-1')
   do j = 1, 2
      call ctrans(h_mfu, h_mfd, h_du, h_dd, h_p, h_q, 1, h_ix(1,j), h_ix(2,j), h_ix(3,j), .true., 1.0_RKIND, h_r, &
                  errflg)
      worst_var = maxval(abs(h_r(1,:) - h_expect(:,j)))/maxval(abs(h_expect(:,j)))
      worst_ctr = relative_mass_residual((h_p(1:8) - h_p(2:9))/g, h_q(1,:), h_q(1,:) + h_r(1,:))
      write(*,'(a,2i3,2(a,es9.2))') 'measured masked half levels, kctop kdtop', h_ix(2,j), h_ix(3,j), &
         ': |ctr - hand|/max ', worst_var, ', mass residual ', worst_ctr
      call check(errflg == 0 .and. worst_var <= 1.0e-12_RKIND, 'masked half levels, kctop '// &
                 achar(iachar('0') + h_ix(2,j))//': cu_ntiedtke_ctrans_run gives the tendencies worked by hand '// &
                 'within 1e-12 of the largest')
      call check(worst_ctr <= 1.0e-12_RKIND, 'masked half levels, kctop '//achar(iachar('0') + h_ix(2,j))// &
                 ': cuctracer conserves mass on dp/g')
   end do

   call get_environment_variable('CHEMPAS_UNIT_COLUMNS', dir, status=status)
   call check(status == 0, 'fixture directory is set (CHEMPAS_UNIT_COLUMNS)')
   if (status /= 0) call finish('test_cu_ctracer_reference')

   call hand_columns(trim(dir)//'/cuctracer_hand.txt')

   do ic = 1, size(cases)
      call read_case(trim(dir)//'/ntiedtke_'//trim(cases(ic))//'.txt', ok)
      call check(ok, trim(cases(ic))//': the fixture is readable and carries the cuctracer cross-check')
      if (.not. ok) cycle
      midlevel = ktype == 3

      call derive_indices(mfu, mfd, p, ktype, d_kcbot, d_kctop, d_kdtop, d_lddraf)
      call check(all([d_kcbot, d_kctop, d_kdtop, merge(1, 0, d_lddraf)] == ix_ref), &
                 trim(cases(ic))//': the Fortran derivation of the indices gives the fixture''s')

      ! the production operator for one step dt_x
      call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd, qtu, qtd, qv, Mu, Du, Nd, Dd, nclosed, ok_plumes)
      call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok_op)
      courant = dt_x*maxval((Eu(:,1) + Mu(1:nz,1) + Ed(:,1) + Nd(2:nz+1,1))/m_d)
      courant_moist = 0.0_RKIND
      do k = 1, nz - 1
         if (nz + 1 - k >= d_kctop) courant_moist = max(courant_moist, mfu(k)*g*dt_x/(p(k+1) - p(k+2)))
      end do
      q = q0
      call pbl_edmf_column(dt_x, m_d, Mu, Eu, Nd, Ed, q, nsub, ok)
      call check(ok .and. ok_plumes .and. ok_op .and. nsub == 1 .and. courant <= 0.5_RKIND .and. &
                 courant_moist <= 0.8_RKIND, trim(cases(ic))//': at dt_x our Courant number is at most 0.5 (one '// &
                 'substep) and cuctracer''s moist one at most 0.8 (no flux scaling)')
      r_prod = (q - q0)/dt_x
      worst_prod = maxval(abs(r_prod - r_py))/maxval(abs(r_py))
      call check(worst_prod <= 1.0e-13_RKIND, &
                 trim(cases(ic))//': the production tendency equals its reference within 1e-13 of the largest')
      worst_mass = 0.0_RKIND
      do n = 1, nt
         worst_mass = max(worst_mass, relative_mass_residual(m_d, q0(n,:), q(n,:)))
      end do
      call check(worst_mass <= 1.0e-12_RKIND, trim(cases(ic))//': the production operator conserves mass on m_d')

      ! cuctracer, top-down, with the gases as they are and no scavenging
      call ctrans(mfu, mfd, detru, detrd, p, q0, ktype, d_kcbot, d_kctop, d_kdtop, d_lddraf, dt_x, r_ctr, errflg)
      call check(errflg == 0, trim(cases(ic))//': cu_ntiedtke_ctrans_run succeeds')
      if (midlevel) then
         call check(all(r_ctr == 0.0_RKIND) .and. all(r_var == 0.0_RKIND), &
                    trim(cases(ic))//': cuctracer skips mid-level convection (zero tendency), as the variant does')
         worst_var = 0.0_RKIND
      else
         worst_var = maxval(abs(r_ctr - r_var))/maxval(abs(r_var))
         call check(worst_var <= 1.0e-12_RKIND, trim(cases(ic))// &
                    ': cu_ntiedtke_ctrans_run equals the variant within 1e-12 of its largest tendency')
      end if
      worst_ctr = 0.0_RKIND
      do n = 1, nt
         worst_ctr = max(worst_ctr, relative_mass_residual(m_moist, q0(n,:), q0(n,:) + dt_x*r_ctr(n,:)))
      end do
      call check(worst_ctr <= 1.0e-12_RKIND, trim(cases(ic))//': cuctracer conserves mass on dp/g')

      l1 = 0.0_RKIND
      if (.not. midlevel) then
         ok = .true.
         do n = 1, nt
            if (all(q0(n,:) == q0(n,1))) cycle                ! uniform or zero: no transport to compare
            den = sum(m_d*abs(r_prod(n,:)))
            if (den > 0.0_RKIND) then
               l1(n) = sum(m_d*abs(r_prod(n,:) - r_ctr(n,:)))/den
               ok = ok .and. l1(n) <= l1_bound
            else
               ok = ok .and. all(r_ctr(n,:) == 0.0_RKIND)
            end if
         end do
         call check(ok, trim(cases(ic))//': the L1 difference from cuctracer is within the frozen bound')
      end if

      write(*,'(a,a,a,f10.4,9(a,es9.2))') 'measured ', trim(cases(ic)), ': dt_x ', dt_x, ' s, courant ', courant, &
         ', moist courant ', courant_moist, ', |ctr - variant|/max ', worst_var, ', |prod - reference|/max ', &
         worst_prod, ', mass residual ours ', worst_mass, ' cuctracer ', worst_ctr, ', L1 bottom ', l1(1), &
         ' aloft ', l1(2), ' gradient ', l1(3)
   end do

   call finish('test_cu_ctracer_reference')

contains

   subroutine read_case(path, found)
      character(len=*), intent(in) :: path
      logical, intent(out) :: found
      integer :: u, row, ios

      if (allocated(m_d)) deallocate(m_d, p, mfu, mfd, detru, detrd, qtu, qtd, qv, q0, qref, r_py, r_var, q, &
                                     r_prod, r_ctr, Mu, Du, Nd, Dd, Eu, Ed, m_moist)
      open(newunit=u, file=path, status='old', action='read', iostat=ios)
      found = ios == 0
      if (.not. found) return
      read(u, '(a)', iostat=ios) comment
      if (ios == 0) read(u, *, iostat=ios) nz, nt, nsub_ref, ktype
      found = ios == 0
      if (.not. found) then
         close(u)
         return
      end if
      allocate(m_d(nz), p(nz+1), mfu(nz), mfd(nz), detru(nz), detrd(nz), qtu(nz), qtd(nz), qv(nz), m_moist(nz))
      allocate(q0(nt,nz), qref(nt,nz), r_py(nt,nz), r_var(nt,nz), q(nt,nz), r_prod(nt,nz), r_ctr(nt,nz))
      allocate(Mu(nz+1,1), Du(nz,1), Nd(nz+1,1), Dd(nz,1), Eu(nz,1), Ed(nz,1))
      read(u, *, iostat=ios) dt
      if (ios == 0) read(u, *, iostat=ios) m_d
      if (ios == 0) read(u, *, iostat=ios) p
      if (ios == 0) read(u, *, iostat=ios) mfu
      if (ios == 0) read(u, *, iostat=ios) mfd
      if (ios == 0) read(u, *, iostat=ios) detru
      if (ios == 0) read(u, *, iostat=ios) detrd
      if (ios == 0) read(u, *, iostat=ios) qtu
      if (ios == 0) read(u, *, iostat=ios) qtd
      if (ios == 0) read(u, *, iostat=ios) qv
      do row = 1, nt
         if (ios == 0) read(u, *, iostat=ios) q0(row,:)
      end do
      do row = 1, nt
         if (ios == 0) read(u, *, iostat=ios) qref(row,:)
      end do
      ! the cross-check: a comment line, dt_x, the indices (kcbot, kctop, kdtop, lddraf as 1 or 0), the production
      ! tendency's reference and the variant's tendency [s-1]
      if (ios == 0) read(u, '(a)', iostat=ios) comment
      if (ios == 0) read(u, *, iostat=ios) dt_x
      if (ios == 0) read(u, *, iostat=ios) ix_ref
      do row = 1, nt
         if (ios == 0) read(u, *, iostat=ios) r_py(row,:)
      end do
      do row = 1, nt
         if (ios == 0) read(u, *, iostat=ios) r_var(row,:)
      end do
      close(u)
      found = ios == 0 .and. comment(1:1) == '#'
      m_moist = (p(1:nz) - p(2:nz+1))/g
   end subroutine read_case

   ! the hand columns, in the order make_cuctracer_hand.py writes them
   subroutine hand_columns(path)
      character(len=*), intent(in) :: path
      character(len=*), parameter :: expected(4) = [character(len=12) :: 'lowest', 'least_flux', 'above_ground', &
                                                    'gate']
      character(len=2048) :: line
      character(len=12) :: hname
      real(RKIND), allocatable :: hp(:), hfu(:), hfd(:), hdu(:), hdd(:), hq(:,:), hv(:,:), hr(:,:), hr2(:,:), hm(:)
      real(RKIND) :: hdt, hworst, hmass
      integer :: u, ios, ncase, c, hnz, hnt, row, hix(5), flag, flag2, a, b
      logical :: branch

      line = ''
      ncase = 0
      open(newunit=u, file=path, status='old', action='read', iostat=ios)
      if (ios == 0) read(u, '(a)', iostat=ios) line
      if (ios == 0) read(u, *, iostat=ios) ncase
      call check(ios == 0 .and. line(1:1) == '#' .and. ncase == size(expected), &
                 'hand columns: cuctracer_hand.txt is readable and holds four cases')
      if (ios /= 0 .or. ncase /= size(expected)) return
      do c = 1, ncase
         read(u, '(a)', iostat=ios) line
         if (ios == 0) read(u, *, iostat=ios) hnz, hnt
         if (ios /= 0) exit
         if (allocated(hp)) deallocate(hp, hfu, hfd, hdu, hdd, hq, hv, hr, hr2, hm)
         allocate(hp(hnz+1), hfu(hnz), hfd(hnz), hdu(hnz), hdd(hnz), hq(hnt,hnz), hv(hnt,hnz), hr(hnt,hnz), &
                  hr2(hnt,hnz), hm(hnz))
         read(u, *, iostat=ios) hdt
         if (ios == 0) read(u, *, iostat=ios) hix
         if (ios == 0) read(u, *, iostat=ios) hp
         if (ios == 0) read(u, *, iostat=ios) hfu
         if (ios == 0) read(u, *, iostat=ios) hfd
         if (ios == 0) read(u, *, iostat=ios) hdu
         if (ios == 0) read(u, *, iostat=ios) hdd
         do row = 1, hnt
            if (ios == 0) read(u, *, iostat=ios) hq(row,:)
         end do
         do row = 1, hnt
            if (ios == 0) read(u, *, iostat=ios) hv(row,:)
         end do
         if (ios /= 0) exit
         a = index(line, "'")
         b = index(line(a+1:), "'")
         hname = ''
         if (a > 0 .and. b > 1) hname = line(a+1:a+b-1)
         call check(line(1:1) == '#' .and. hname == expected(c), 'hand columns: case '//trim(expected(c))// &
                    ' is in its place')
         hm = (hp(1:hnz) - hp(2:hnz+1))/g
         call ctrans(hfu, hfd, hdu, hdd, hp, hq, hix(1), hix(2), hix(3), hix(4), hix(5) == 1, hdt, hr, flag)
         if (all(hv == 0.0_RKIND)) then
            hworst = merge(0.0_RKIND, huge(1.0_RKIND), all(hr == 0.0_RKIND))
         else
            hworst = maxval(abs(hr - hv))/maxval(abs(hv))
         end if
         hmass = 0.0_RKIND
         do row = 1, hnt
            hmass = max(hmass, relative_mass_residual(hm, hq(row,:), hq(row,:) + hdt*hr(row,:)))
         end do
         select case (trim(hname))
         case ('lowest')
            branch = any(hq(:,1) > 0.0_RKIND .and. abs(hq(:,1) + hdt*hr(:,1)) <= 1.0e-12_RKIND*hq(:,1))
         case ('least_flux')
            branch = any(hfu > 0.0_RKIND) .and. all(hfu < 1.0e-10_RKIND) .and. all(-hfd < 1.0e-10_RKIND)
         case ('above_ground')
            branch = hix(5) == 1 .and. hfd(1) == 0.0_RKIND .and. any(hfd < 0.0_RKIND)
         case ('gate')
            call ctrans(hfu, hfd, hdu, hdd, hp, hq, hix(1), hix(2) + 1, hix(3), hix(4), hix(5) == 1, hdt, hr2, &
                        flag2)
            branch = hix(2) - hix(3) < 1 .and. all(hr == 0.0_RKIND) .and. flag2 == 0 .and. any(hr2 /= 0.0_RKIND)
         case default
            branch = .false.
         end select
         write(*,'(a,a,a,5i4,2(a,es9.2))') 'measured hand column ', trim(hname), ': ktype kcbot kctop kdtop '// &
            'lddraf', hix, ', |ctr - variant|/max ', hworst, ', mass residual ', hmass
         call check(flag == 0 .and. hworst <= 1.0e-12_RKIND, 'hand column '//trim(hname)// &
                    ': cu_ntiedtke_ctrans_run equals the variant within 1e-12 of its largest tendency')
         call check(hmass <= 1.0e-12_RKIND, 'hand column '//trim(hname)//': cuctracer conserves mass on dp/g')
         call check(branch, 'hand column '//trim(hname)//': the routine runs the branch')
      end do
      call check(ios == 0 .and. c == ncase + 1, 'hand columns: every case is read whole')
      close(u)
   end subroutine hand_columns

   ! cu_ntiedtke_ctrans_run on one column given as new Tiedtke's exports (k = 1 at the ground), turned top-down,
   ! with the gases q_in(n,k) as they are, no scavenging and the indices given; r(n,k) is its tendency
   subroutine ctrans(fu, fd, du, dd, pi, q_in, kt, kb, kc, kd, draft, step, r, flag)
      real(RKIND), intent(in) :: fu(:), fd(:), du(:), dd(:), pi(:), q_in(:,:), step
      integer, intent(in) :: kt, kb, kc, kd
      logical, intent(in) :: draft
      real(RKIND), intent(out) :: r(:,:)
      integer, intent(out) :: flag
      real(RKIND) :: tracer(1,size(fu),size(q_in,1)), tend(1,size(fu),size(q_in,1)), ph(1,size(pi)), &
                     gh(1,size(pi)), up(1,size(fu)), down(1,size(fu)), up_detr(1,size(fu)), down_detr(1,size(fu)), &
                     scav(size(q_in,1))
      character(len=256) :: msg
      integer :: nl, kk

      nl = size(fu)
      do kk = 1, nl
         tracer(1,nl+1-kk,:) = q_in(:,kk)
         up(1,nl+1-kk) = fu(kk)
         down(1,nl+1-kk) = fd(kk)
         up_detr(1,nl+1-kk) = du(kk)
         down_detr(1,nl+1-kk) = dd(kk)
      end do
      ph(1,:) = pi(nl+1:1:-1)
      gh = 0.0_RKIND
      scav = 0.0_RKIND
      tend = -1.0_RKIND
      call cu_ntiedtke_ctrans_run(klon=1, klev=nl, nchem=size(q_in,1), ldcum=[.true.], lddraf=[draft], &
                                  kctype=[kt], kcbot=[kb], kctop=[kc], kdtop=[kd], grav=g, ztmst=step, &
                                  do_scav=.false., fscav=scav, chem=tracer, ptenc=tend, ghti=gh, paph=ph, pmfu=up, &
                                  pmfd=down, pmfude_rate=up_detr, pmfdde_rate=down_detr, errmsg=msg, errflg=flag)
      do kk = 1, nl
         r(:,kk) = tend(1,nl+1-kk,:)
      end do
   end subroutine ctrans

   ! new Tiedtke's indices of a column from its fluxes, as described at the top of this file
   subroutine derive_indices(fu, fd, pi, kt, kbot, ktop, kdown, draft)
      real(RKIND), intent(in) :: fu(:), fd(:), pi(:)
      integer, intent(in) :: kt
      integer, intent(out) :: kbot, ktop, kdown
      logical, intent(out) :: draft
      integer :: nl, kk, b, e
      logical :: fits

      nl = size(fu)
      ktop = -1
      do kk = nl, 1, -1
         if (fu(kk) > 0.0_RKIND) then
            ktop = nl + 1 - kk
            exit
         end if
      end do
      draft = any(fd < 0.0_RKIND)
      kdown = nl + 1
      do kk = nl, 1, -1
         if (fd(kk) < 0.0_RKIND) then
            kdown = nl + 1 - kk
            exit
         end if
      end do
      e = merge(2, 1, kt == 3)
      kbot = -1
      if (.not. fu(1) > 0.0_RKIND) return
      do b = 2, nl                                          ! face b holds fu(b-1), half level nl+2-b
         if (.not. fu(b-1) > 0.0_RKIND) cycle
         fits = .true.
         do kk = 2, b - 1                                   ! the faces below it
            fits = fits .and. abs(fu(kk-1) - fu(b-1)*((pi(1) - pi(kk))/(pi(1) - pi(b)))**e) <= 1.0e-12_RKIND*fu(b-1)
         end do
         if (fits) kbot = nl + 2 - b
      end do
   end subroutine derive_indices

end program test_cu_ctracer_reference
