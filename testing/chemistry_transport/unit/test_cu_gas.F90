! Unit tests for the convective transport of MICM gases: the operator from a scheme's plumes, the held operator,
! new Tiedtke's adapter and store, and the capability check:
!   - cu_gas_operator: entrainment from a scheme's plume fluxes and detrainment by continuity,
!     Eu(k) = Mu(k+1) - Mu(k) + Du(k) and Ed(k) = Nd(k) - Nd(k+1) + Dd(k), on hand-built plumes with exact
!     expected values; rejection of every inconsistent export, with Eu and Ed zero; zeroing of
!     roundoff-negative entrainment; no downdrafts. A flux or detrainment shifted one layer against the rest of
!     a consistent export is rejected by continuity; a downdraft just past its tolerance is rejected and one just
!     inside it accepted; the tolerance is each plume's own, shown with a weak second updraft.
!   - the held operator: activity of stored, empty, invalid and never-stored columns; plumes that do not match
!     the cache's faces, layers or plume counts are stored as invalid and inactive; a NaN export is stored as
!     invalid and inactive without comparing it (this program stops on an invalid floating-point operation);
!     cu_gas_apply is pbl_edmf_column on cu_gas_operator's output, bitwise, also on thin upper layers (m_d
!     falling by 100 over the column) at a 720-s step; cu_gas_cache_complete with a column missing, with every
!     column stored and after a refresh; the refresh stamp and transport_operator_valid; finalize, then setup,
!     starts clean.
!   - cu_gas_ntiedtke_plumes: one column of new Tiedtke's moist exports as the dry (Mu, Du, Nd, Dd), with exact
!     expected values worked by hand: a dry asymmetric export (the downdraft's detrainment is exported one
!     layer up); one humidity in both conventions; plume water that changes between faces; zero plume water on
!     faces with flux, which takes the environment's dry fraction of the layer the air leaves (below the face for
!     the updraft, above it for the downdraft), and plume water of 1e-300 there, which is plume water; the
!     closure of a downdraft ending at the lowest half level, counted only above roundoff; detrainment exported
!     in a layer that touches no face with that plume's flux (the updraft's two layers above its top face, and
!     the downdraft's that the export's stagger puts in a layer that touches a face with updraft flux only),
!     dropped, so that every output equals bitwise that of the export without it; NaN plume water on faces
!     without flux, which must never be compared (with gfortran this program stops on an invalid floating-point
!     operation); every rejection, with zero outputs, among them inputs of different sizes for each input and
!     infinite plume water on a face with flux.
!   - cu_gas_cache_store_ntiedtke_column: the adapter, then the store; the census of a refresh after storing one
!     column of each type and one closed layer, kept until the next refresh and cleared by finalize; the
!     updraft's detrainment outside the plume, dropped, stored and counted under its type with no closure; an
!     export with the updraft's detrainment one layer up, closed twice by the adapter, its detrainment above the
!     plume dropped, and stored, so that only its closures show it; exports that do not match the cache, and a
!     NaN export, stored as invalid and inactive, and counted by the next census as stored columns with no
!     convection type and no closure (the export too short for the cache has a closure the adapter made).
!   - cu_gas_capability: convection off is supported at any interval and thread count; new Tiedtke is supported
!     at intervals >= dt with one thread, as is Grell-Freitas with its default closures; any other scheme has no
!     adapter; an active scheme at an interval < dt or with two threads is rejected, the scheme named
!     before the interval and the interval before the threads. Without initialization transport is not enabled.
program test_cu_gas

   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
   use mpas_kind_types, only: RKIND, I8KIND, StrKIND
   use unit_assert, only: check, finish
   use mpas_atmphys_cu_gas, only: cu_gas_operator, cu_gas_cache_setup, cu_gas_cache_store_column, &
                                  cu_gas_cache_refreshed, cu_gas_begin_step, cu_gas_refresh_time, &
                                  cu_gas_active, cu_gas_apply, cu_gas_finalize, cu_gas_ntiedtke_plumes, &
                                  cu_gas_cache_store_ntiedtke_column, cu_gas_cache_complete, cu_gas_census, &
                                  cu_gas_capability, cu_gas_enabled
   use mpas_atmphys_pbl_edmf, only: pbl_edmf_column
   use mpas_atmphys_tracer_column, only: transport_operator_valid, relative_mass_residual

   implicit none

   integer, parameter :: nz = 10, nt = 3, nc = 4
   real(RKIND), parameter :: dt = 60.0_RKIND
   real(RKIND) :: Mu(nz+1,2), Du(nz,2), Nd(nz+1,1), Dd(nz,1), Eu(nz,2), Ed(nz,1)
   real(RKIND) :: Nd0(nz+1,0), Dd0(nz,0), Ed0(nz,0)
   real(RKIND) :: Eu_expected(nz), Ed_expected(nz)
   real(RKIND) :: m_d(nz), q0(nt,nz), qa(nt,nz), qb(nt,nz)
   logical :: ok
   integer :: k, nsub

   ! one column of new Tiedtke's exports (na layers, as the wrapper gives them) and its dry operator; the
   ! expected values of the dry hand export (hand_export)
   integer, parameter :: na = 6
   real(RKIND), parameter :: Mu_dry(na+1) = [0.0_RKIND, 2.0_RKIND, 3.0_RKIND, 2.5_RKIND, 1.5_RKIND, 0.0_RKIND, &
                                             0.0_RKIND]
   real(RKIND), parameter :: Du_dry(na) = [0.0_RKIND, 0.0_RKIND, 1.0_RKIND, 1.0_RKIND, 1.5_RKIND, 0.0_RKIND]
   real(RKIND), parameter :: Nd_dry(na+1) = [0.0_RKIND, 0.5_RKIND, 1.0_RKIND, 0.75_RKIND, 0.0_RKIND, 0.0_RKIND, &
                                             0.0_RKIND]
   real(RKIND), parameter :: Dd_dry(na) = [0.5_RKIND, 0.75_RKIND, 0.25_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
   real(RKIND), parameter :: Eu_dry(na) = [2.0_RKIND, 1.0_RKIND, 0.5_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
   real(RKIND), parameter :: Ed_dry(na) = [0.0_RKIND, 0.25_RKIND, 0.5_RKIND, 0.75_RKIND, 0.0_RKIND, 0.0_RKIND]
   ! the expected values of the zero-water export (zero_water_export), worked by hand below
   real(RKIND), parameter :: Mu_zero(na+1) = [0.0_RKIND, 16.0_RKIND/9, 12.0_RKIND/5, 315.0_RKIND/128, &
                                              189.0_RKIND/128, 0.0_RKIND, 0.0_RKIND]
   real(RKIND), parameter :: Du_zero(na) = [0.0_RKIND, 8.0_RKIND/45, 63.0_RKIND/64, 63.0_RKIND/64, 189.0_RKIND/128, &
                                            0.0_RKIND]
   real(RKIND), parameter :: Eu_zero(na) = [16.0_RKIND/9, 4.0_RKIND/5, 669.0_RKIND/640, 0.0_RKIND, 0.0_RKIND, &
                                            0.0_RKIND]
   real(RKIND), parameter :: Nd_zero(na+1) = [0.0_RKIND, 63.0_RKIND/128, 16.0_RKIND/17, 189.0_RKIND/256, 0.0_RKIND, &
                                              0.0_RKIND, 0.0_RKIND]
   real(RKIND), parameter :: Dd_zero(na) = [63.0_RKIND/128, 189.0_RKIND/256, 189.0_RKIND/256 - 8.0_RKIND/17, &
                                            0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
   real(RKIND), parameter :: Ed_zero(na) = [0.0_RKIND, 63.0_RKIND/128 - 16.0_RKIND/17 + 189.0_RKIND/256, &
                                            8.0_RKIND/17, 189.0_RKIND/256, 0.0_RKIND, 0.0_RKIND]
   real(RKIND) :: mfu(na), mfd(na), detru(na), detrd(na), qtu(na), qtd(na), qv(na), nan
   real(RKIND) :: Mu1(na+1,1), Du1(na,1), Nd1(na+1,1), Dd1(na,1), Eu1(na,1), Ed1(na,1)
   real(RKIND) :: Mu2(na+1,2), Dd7(na+1,1)
   integer :: nclosed
   ! the adapter's outputs saved for comparison (save_outputs, same_as_saved)
   real(RKIND) :: Mu1s(na+1,1), Du1s(na,1), Nd1s(na+1,1), Dd1s(na,1)
   integer :: nclosed_s
   logical :: ok_s

   ! thin upper layers: four species (gradient, pulse, uniform, zero) on m_d falling by 100 over the column
   real(RKIND), parameter :: dt_thin = 720.0_RKIND
   real(RKIND) :: m_thin(nz), qt0(4,nz), qta(4,nz), qtb(4,nz), worst
   ! one weak updraft: its flux is 2**-10, so its own tolerance is about 9.8e-16
   real(RKIND), parameter :: weak = 2.0_RKIND**(-10)
   character(len=*), parameter :: fields(4) = [character(len=21) :: 'updraft flux', 'updraft detrainment', &
                                                'downdraft flux', 'downdraft detrainment']
   logical :: interior
   integer :: counts(5), field, s, n

   ! capability
   logical :: supported
   character(len=StrKIND) :: reason

   ! ---- hand cases
   call valid_plumes(Mu, Du, Nd, Dd)
   ! updraft 1 rooted in layer 3 (M(3) = 0 < M(4)), entraining in 3-7, detraining over layers 6-8
   Eu_expected = [0.0_RKIND, 0.0_RKIND, 2.0_RKIND, 1.0_RKIND, 1.0_RKIND, 0.5_RKIND, 0.5_RKIND, 0.0_RKIND, &
                  0.0_RKIND, 0.0_RKIND]
   ! downdraft from layer 5 (N(6) = 0 < N(5)) that ends in layer 1, all of it detraining there
   Ed_expected = [0.0_RKIND, 0.25_RKIND, 0.25_RKIND, 0.25_RKIND, 1.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND, &
                  0.0_RKIND, 0.0_RKIND]
   call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
   call check(ok, 'consistent plumes are accepted')
   call check(all(Eu(:,1) == Eu_expected), 'updraft rooted in layer 3, detraining over 6-8: Eu is exact')
   call check(all(Eu(:,2) == 0.0_RKIND), 'an updraft with no flux has no entrainment')
   call check(all(Ed(:,1) == Ed_expected), 'downdraft from layer 5 ending in layer 1: Ed is exact')

   ! ---- no downdrafts
   call cu_gas_operator(Mu, Du, Nd0, Dd0, Eu, Ed0, ok)
   call check(ok .and. all(Eu(:,1) == Eu_expected) .and. all(Eu(:,2) == 0.0_RKIND), &
              'ndown = 0: accepted, Eu unchanged')

   ! ---- roundoff-negative entrainment becomes zero
   ! tol = 1e-12*maxval(Mu(:,1)) = 4e-12; layer 8 detrains 1.5*(1 - 2**-50): Eu(8) ~ -1.3e-15
   call valid_plumes(Mu, Du, Nd, Dd)
   Du(8,1) = 1.5_RKIND*(1.0_RKIND - 2.0_RKIND**(-50))
   call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
   call check(ok .and. all(Eu(:,1) == Eu_expected), 'updraft: entrainment in [-tol, 0) is accepted as 0')
   call valid_plumes(Mu, Du, Nd, Dd)
   Dd(1,1) = 1.0_RKIND - 2.0_RKIND**(-50)
   call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
   call check(ok .and. all(Ed(:,1) == Ed_expected), 'downdraft: entrainment in [-tol, 0) is accepted as 0')

   ! ---- rejections: ok false, Eu and Ed zero
   call valid_plumes(Mu, Du, Nd, Dd)
   Mu(5,1) = ieee_value(1.0_RKIND, ieee_quiet_nan)
   call expect_rejected('a NaN updraft flux is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Dd(2,1) = ieee_value(1.0_RKIND, ieee_positive_inf)
   call expect_rejected('an infinite downdraft detrainment is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   ! each negative value below is balanced so that no entrainment is negative
   Mu(10,2) = -1.0_RKIND
   Du(9,2) = 1.0_RKIND
   call expect_rejected('a negative updraft flux is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Mu(7,1) = 4.5_RKIND
   Du(6:7,1) = [-0.5_RKIND, 3.5_RKIND]
   call expect_rejected('a negative updraft detrainment is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Nd(3,1) = -1.0_RKIND
   Dd(3,1) = 2.25_RKIND
   call expect_rejected('a negative downdraft flux is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Nd(2,1) = 2.25_RKIND
   Dd(1:2,1) = [2.25_RKIND, -0.75_RKIND]
   call expect_rejected('a negative downdraft detrainment is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Mu(1,1) = 1.0_RKIND
   Du(1,1) = 1.0_RKIND
   call expect_rejected('updraft flux through the ground face is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Mu(nz+1,1) = 1.0_RKIND
   call expect_rejected('updraft flux through the model top is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Nd(1,1) = 1.0_RKIND
   call expect_rejected('downdraft flux through the ground face is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Nd(nz+1,1) = 1.0_RKIND
   Dd(nz,1) = 1.0_RKIND
   call expect_rejected('downdraft flux through the model top is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Du(10,1) = 0.5_RKIND
   call expect_rejected('updraft detrainment in a layer with no flux through either face is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Dd(8,1) = 0.5_RKIND
   call expect_rejected('downdraft detrainment in a layer with no flux through either face is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Du(8,1) = 1.5_RKIND - 5.0e-12_RKIND
   call expect_rejected('updraft entrainment below -1e-12*maxval(M) is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Dd(2,1) = 0.25_RKIND
   call expect_rejected('downdraft entrainment below -1e-12*maxval(N) is rejected')

   ! ---- a one-layer shifted export
   ! The valid plumes moved up one layer as a whole are a consistent export, accepted with the entrainment moved
   ! up too. Shifting one of its four fields by one more layer, up or down, against the other three leaves every
   ! value finite and nonnegative and the ground and top faces empty, so only continuity (or detrainment where
   ! the plume has no flux) can reject it.
   call shifted_export(0, 0)
   call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
   call check(ok .and. all(Eu(:,1) == eoshift(Eu_expected, -1)) .and. all(Ed(:,1) == eoshift(Ed_expected, -1)), &
              'the valid plumes moved up one layer as a whole are accepted, Eu and Ed moved with them')
   do field = 1, 4
      do s = -1, 1, 2
         call shifted_export(field, s)
         interior = all(Mu >= 0.0_RKIND) .and. all(Du >= 0.0_RKIND) .and. all(Nd >= 0.0_RKIND) .and. &
                    all(Dd >= 0.0_RKIND) .and. all(Mu(1,:) == 0.0_RKIND) .and. all(Mu(nz+1,:) == 0.0_RKIND) .and. &
                    all(Nd(1,:) == 0.0_RKIND) .and. all(Nd(nz+1,:) == 0.0_RKIND)
         Eu = 1.0_RKIND
         Ed = 1.0_RKIND
         call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
         call check(interior .and. .not. ok .and. all(Eu == 0.0_RKIND) .and. all(Ed == 0.0_RKIND), &
                    trim(fields(field))//' shifted one layer '//trim(merge('up  ', 'down', s < 0))// &
                    ' against the rest of the export: rejected')
      end do
   end do

   ! ---- the downdraft's tolerance, from both sides
   ! tol = 1e-12*maxval(Nd) = 1.5e-12; Ed(1) = Dd(1) - Nd(2) = -x
   call valid_plumes(Mu, Du, Nd, Dd)
   Dd(1,1) = 1.0_RKIND - 1.01_RKIND*1.5e-12_RKIND
   call expect_rejected('downdraft entrainment 1 percent past -1e-12*maxval(N) is rejected')
   call valid_plumes(Mu, Du, Nd, Dd)
   Dd(1,1) = 1.0_RKIND - 0.99_RKIND*1.5e-12_RKIND
   call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
   call check(ok .and. all(Ed(:,1) == Ed_expected) .and. all(Eu(:,1) == Eu_expected), &
              'downdraft entrainment 1 percent inside -1e-12*maxval(N) is accepted as 0')

   ! ---- the tolerance is each plume's own
   ! A weak second updraft rooted in layer 4 detrains its flux 2**-10 in layer 5, short by 2**-49 (about 1.8e-15):
   ! within the column's largest flux times 1e-12 (4e-12) but past the weak plume's own tolerance (about 9.8e-16),
   ! so it is rejected. Short by 2**-51 (about 4.4e-16) it is within its own tolerance and accepted as 0.
   call valid_plumes(Mu, Du, Nd, Dd)
   Mu(5,2) = weak
   Du(5,2) = weak - 2.0_RKIND**(-49)
   call expect_rejected('a weak updraft past its own tolerance is rejected, though within the strong one''s')
   call valid_plumes(Mu, Du, Nd, Dd)
   Mu(5,2) = weak
   Du(5,2) = weak - 2.0_RKIND**(-51)
   call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
   call check(ok .and. all(Eu(:,1) == Eu_expected) .and. Eu(4,2) == weak .and. &
              all(Eu([1,2,3,5,6,7,8,9,10],2) == 0.0_RKIND), &
              'a weak updraft within its own tolerance is accepted, its roundoff entrainment as 0')

   ! ---- held operator: activity
   do k = 1, nz
      m_d(k) = 100.0_RKIND + 10.0_RKIND*k
      q0(:,k) = [1.0e-9_RKIND*k, 5.0e-8_RKIND*exp(-0.5_RKIND*(k - 2)**2), real(nz + 1 - k, RKIND)*1.0e-10_RKIND]
   end do
   call check(.not. cu_gas_active(1), 'before setup no column is active')
   call cu_gas_cache_setup(nz, nc, 2, 1)
   call valid_plumes(Mu, Du, Nd, Dd)
   call cu_gas_cache_store_column(1, Mu, Du, Nd, Dd, ok)
   call check(ok .and. cu_gas_active(1), 'a stored column with plumes is active')
   call cu_gas_cache_store_column(2, 0.0_RKIND*Mu, 0.0_RKIND*Du, 0.0_RKIND*Nd, 0.0_RKIND*Dd, ok)
   call check(ok .and. .not. cu_gas_active(2), 'a stored column without plumes is inactive')
   call cu_gas_cache_store_column(3, Mu, Du, Nd, Dd, ok)
   Mu(5,1) = ieee_value(1.0_RKIND, ieee_quiet_nan)
   call cu_gas_cache_store_column(3, Mu, Du, Nd, Dd, ok)
   call check(.not. ok .and. .not. cu_gas_active(3), 'an invalid column replaces an active one and is inactive')
   qa = q0
   call cu_gas_apply(3, dt, m_d, qa)
   call check(all(transfer(qa, [0_I8KIND]) == transfer(q0, [0_I8KIND])), 'an invalid column is stored as zero')
   call check(.not. cu_gas_active(4), 'a column never stored is inactive')
   ! a NaN on a face below any flux: the activity of an invalid export must never compare it
   call valid_plumes(Mu, Du, Nd, Dd)
   call cu_gas_cache_store_column(3, Mu, Du, Nd, Dd, ok)
   Mu(2,1) = ieee_value(1.0_RKIND, ieee_quiet_nan)
   call cu_gas_cache_store_column(3, Mu, Du, Nd, Dd, ok)
   call check(.not. ok .and. .not. cu_gas_active(3), 'a NaN export is stored as invalid and inactive, without a trap')

   ! ---- held operator: plumes that do not match the cache (nz levels, two updrafts, one downdraft)
   ! each replaces the active column 2, which is then stored empty and inactive
   call valid_plumes(Mu, Du, Nd, Dd)
   call store_mismatch(Mu(1:nz,:), Du, Nd, Dd, 'updraft flux on layers instead of faces')
   call store_mismatch(Mu, Du, Nd(1:nz,:), Dd, 'downdraft flux on layers instead of faces')
   call store_mismatch(Mu, Mu, Nd, Dd, 'updraft detrainment on faces instead of layers')
   call store_mismatch(Mu, Du, Nd, Nd, 'downdraft detrainment on faces instead of layers')
   call store_mismatch(Mu(:,1:1), Du(:,1:1), Nd, Dd, 'one updraft for a cache of two')
   call store_mismatch(Mu(:,1:1), Du, Nd, Dd, 'updraft flux and detrainment for different numbers of plumes')
   call store_mismatch(Mu, Du, Nd0, Dd0, 'no downdraft for a cache of one')
   call store_mismatch(Mu, Du, Nd, Dd0, 'downdraft flux and detrainment for different numbers of plumes')

   ! ---- held operator: apply is pbl_edmf_column on cu_gas_operator's output
   call valid_plumes(Mu, Du, Nd, Dd)
   call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
   qb = q0
   call pbl_edmf_column(dt, m_d, Mu, Eu, Nd, Ed, qb, nsub, ok)
   call check(ok .and. nsub > 1, 'the stored plumes need more than one substep at this time step')
   qa = q0
   call cu_gas_apply(1, dt, m_d, qa)
   call check(all(transfer(qa, [0_I8KIND]) == transfer(qb, [0_I8KIND])), 'cu_gas_apply is pbl_edmf_column, bitwise')

   ! ---- held operator on thin upper layers at a 720-s step
   ! m_d falls from 1000 to 10 kg m-2 over the column, so the largest Courant number, 54.3, is in layer 7, where
   ! the updraft detrains: 55 substeps
   do k = 1, nz
      m_thin(k) = 1000.0_RKIND*100.0_RKIND**(-real(k - 1, RKIND)/real(nz - 1, RKIND))
      qt0(:,k) = [1.0e-9_RKIND*k, 5.0e-8_RKIND*exp(-0.5_RKIND*(k - 2)**2), 3.0e-9_RKIND, 0.0_RKIND]
   end do
   qtb = qt0
   call pbl_edmf_column(dt_thin, m_thin, Mu, Eu, Nd, Ed, qtb, nsub, ok)
   call check(ok .and. nsub == 55, 'thin upper layers at 720 s: the stored plumes need 55 substeps')
   qta = qt0
   call cu_gas_apply(1, dt_thin, m_thin, qta, nsub)
   call check(nsub == 55, 'CU adapter returns the substeps used for the budget')
   call check(all(transfer(qta, [0_I8KIND]) == transfer(qtb, [0_I8KIND])), &
              'thin upper layers: cu_gas_apply is pbl_edmf_column, bitwise')
   worst = 0.0_RKIND
   do n = 1, 4
      worst = max(worst, relative_mass_residual(m_thin, qt0(n,:), qta(n,:)))
   end do
   call check(worst <= 1.0e-12_RKIND, 'thin upper layers: mass residual per call <= 1e-12')
   ok = all(abs(qta(3,:) - qt0(3,:)) <= 1.0e-20_RKIND + 1.0e-12_RKIND*qt0(3,:)) .and. all(qta(4,:) == 0.0_RKIND)
   do n = 1, 4
      ok = ok .and. all(qta(n,:) >= -(1.0e-20_RKIND + 1.0e-12_RKIND*maxval(qt0(n,:))))
   end do
   call check(ok, 'thin upper layers: nonnegative, uniform profile unchanged, zero species exactly zero')

   ! ---- every column stored since the last refresh
   call check(.not. cu_gas_cache_complete(), 'with a column never stored the cache is not complete')
   call cu_gas_cache_store_column(4, 0.0_RKIND*Mu, 0.0_RKIND*Du, 0.0_RKIND*Nd, 0.0_RKIND*Dd, ok)
   call check(ok .and. cu_gas_cache_complete(), 'with every column stored the cache is complete')

   ! ---- refresh stamp
   call check(cu_gas_refresh_time() == -1.0_RKIND, 'never refreshed: refresh time is -1')
   call cu_gas_cache_refreshed(600.0_RKIND, 1800.0_RKIND)
   call check(.not. cu_gas_cache_complete(), 'a refresh clears the marks: the cache is not complete after it')
   ! Change the gas at the bottom on each step, as a source or a chemistry solve could.
   ! Compare to three separate model steps with the same plumes and the current gas.
   qta = qt0
   do n = 1, 3
      call cu_gas_begin_step(600.0_RKIND)
      qta(1,1) = qta(1,1) + n*1.e-8_RKIND
      qtb = qta
      call pbl_edmf_column(600.0_RKIND, m_thin, Mu, Eu, Nd, Ed, qtb, nsub, ok)
      call cu_gas_apply(1, 600.0_RKIND, m_thin, qta)
      call check(ok .and. all(transfer(qta, [0_I8KIND]) == transfer(qtb, [0_I8KIND])), &
                 'held operator uses the model step and current gas')
   end do
   call check(cu_gas_refresh_time() == 600.0_RKIND, 'refreshed at 600 s: three 600-s steps of a 1800-s interval run')
   do n = 1, nc
      call cu_gas_cache_store_column(n, 0.0_RKIND*Mu, 0.0_RKIND*Du, 0.0_RKIND*Nd, 0.0_RKIND*Dd, ok)
   end do
   call cu_gas_cache_refreshed(2400.0_RKIND, 1800.0_RKIND)
   call cu_gas_begin_step(600.0_RKIND)
   qta = qt0
   call cu_gas_apply(1, 600.0_RKIND, m_thin, qta)
   call check(.not. cu_gas_active(1) .and. all(transfer(qta,[0_I8KIND]) == transfer(qt0,[0_I8KIND])), &
              'a zero refresh clears the previous active plume and its tendency')
   call check(transport_operator_valid(0, 3.0_RKIND, 3.0_RKIND), 'default interval: valid in the refresh step')
   call check(.not. transport_operator_valid(1, 3.0_RKIND, 3.0_RKIND), 'default interval: stale one step later')
   call check(transport_operator_valid(2, 3.0_RKIND, 9.0_RKIND), '9 s interval: valid two steps after refresh')
   call check(.not. transport_operator_valid(3, 3.0_RKIND, 9.0_RKIND), '9 s interval: stale three steps after')
   call check(transport_operator_valid(3, 3.0_RKIND, 10.0_RKIND), '10 s interval: valid three steps after refresh')
   call check(.not. transport_operator_valid(4, 3.0_RKIND, 10.0_RKIND), '10 s interval: stale four steps after')
   call check(.not. transport_operator_valid(-1, 3.0_RKIND, 9.0_RKIND), 'never refreshed: not valid')

   ! ---- finalize, then setup without downdrafts, starts clean
   call cu_gas_finalize()
   call check(.not. cu_gas_active(1) .and. cu_gas_refresh_time() == -1.0_RKIND, 'finalize clears the cache and stamp')
   call cu_gas_cache_setup(nz, 2, 2, 0)
   call check(.not. cu_gas_active(1) .and. .not. cu_gas_active(2), 'a new cache starts inactive')
   call cu_gas_cache_store_column(2, Mu, Du, Nd0, Dd0, ok)
   call check(ok .and. cu_gas_active(2) .and. .not. cu_gas_active(1), 'ndown = 0: a stored column is active')
   call cu_gas_operator(Mu, Du, Nd0, Dd0, Eu, Ed0, ok)
   qb = q0
   call pbl_edmf_column(dt, m_d, Mu, Eu, Nd0, Ed0, qb, nsub, ok)
   qa = q0
   call cu_gas_apply(2, dt, m_d, qa)
   call check(ok .and. all(transfer(qa, [0_I8KIND]) == transfer(qb, [0_I8KIND])), &
              'ndown = 0: cu_gas_apply is pbl_edmf_column, bitwise')
   call cu_gas_finalize()

   ! ---- new Tiedtke's exports as a dry operator: the dry hand export
   ! updraft from the ground to the top face of layer 4, detraining in layers 3 to 5; downdraft from the top
   ! face of layer 3 to the top face of layer 1. The export holds the downdraft's detrainment in layer k+1 at k,
   ! so Dd(2:3) = detrd(1:2), and what reaches the top face of layer 1 detrains there, Dd(1) = Nd(2).
   call hand_export()
   call adapt()
   call check(ok .and. nclosed == 0, 'new Tiedtke, dry hand export: accepted, no layer closed')
   call check(all(Mu1(:,1) == Mu_dry) .and. all(Du1(:,1) == Du_dry), &
              'new Tiedtke, dry hand export: Mu and Du are exact')
   call check(all(Nd1(:,1) == Nd_dry) .and. all(Dd1(:,1) == Dd_dry) .and. Dd1(1,1) == Nd1(2,1), &
              'new Tiedtke, dry hand export: Nd and Dd are exact, Dd(2:3) = detrd(1:2), Dd(1) = Nd(2)')
   call cu_gas_operator(Mu1, Du1, Nd1, Dd1, Eu1, Ed1, ok)
   call check(ok .and. all(Eu1(:,1) == Eu_dry) .and. all(Ed1(:,1) == Ed_dry), &
              'new Tiedtke, dry hand export: cu_gas_operator accepts it, Eu and Ed are exact')

   ! ---- one humidity in both conventions
   ! vapor mixing ratio 0.02 is the specific content 0.02/1.02, so every dry fraction is 1/1.02. Compared within
   ! 1e-15 of the column's largest flux: the reconciliation may leave roundoff where the dry result is zero.
   call hand_export()
   qv = 0.02_RKIND
   qtu = 0.02_RKIND/1.02_RKIND
   qtd = 0.02_RKIND/1.02_RKIND
   call adapt()
   call check(ok .and. nclosed == 0 .and. near(Mu1(:,1), Mu_dry/1.02_RKIND) .and. &
              near(Du1(:,1), Du_dry/1.02_RKIND) .and. near(Nd1(:,1), Nd_dry/1.02_RKIND) .and. &
              near(Dd1(:,1), Dd_dry/1.02_RKIND), &
              'new Tiedtke, qv = 0.02 and plume water 0.02/1.02: every output is the dry one over 1.02')

   ! ---- plume water that changes between faces, in a dry environment
   ! Layers with no moist entrainment (Eum = 0, Edm = 0). The updraft 2, 2, 1 on the top faces of layers 1 to 3
   ! carries 0, 1/32, 1/64 of water: it moistens through layer 2, so the dry air it loses detrains there (Du(2) =
   ! 1/16, Eu(2) = 0), and dries through layer 3, where it detrains at its upper face's dry fraction 63/64 and
   ! entrains the dry air it gains (Eu(3) = 1/32). The downdraft 1, 1, 1/2 on the top faces of layers 3 to 1
   ! carries 0, 1/32, 1/64: it moistens through layer 3 (Dd(3) = 1/32) and dries through layer 2, where it
   ! detrains at its lower face's dry fraction 63/64 (Dd(2) = 63/128, Ed(2) = 1/64), as in layer 1. The water
   ! 0.5 on faces without flux belongs to no plume and must not be used.
   mfu = [2.0_RKIND, 2.0_RKIND, 1.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
   detru = [0.0_RKIND, 0.0_RKIND, 1.0_RKIND, 1.0_RKIND, 0.0_RKIND, 0.0_RKIND]
   qtu = [0.0_RKIND, 1.0_RKIND/32, 1.0_RKIND/64, 0.5_RKIND, 0.5_RKIND, 0.5_RKIND]
   mfd = [-0.5_RKIND, -1.0_RKIND, -1.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
   detrd = [0.5_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
   qtd = [1.0_RKIND/64, 1.0_RKIND/32, 0.0_RKIND, 0.5_RKIND, 0.5_RKIND, 0.5_RKIND]
   qv = 0.0_RKIND
   call adapt()
   call check(ok .and. nclosed == 0 .and. &
              all(Mu1(:,1) == [0.0_RKIND, 2.0_RKIND, 31.0_RKIND/16, 63.0_RKIND/64, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]) &
              .and. all(Nd1(:,1) == [0.0_RKIND, 63.0_RKIND/128, 31.0_RKIND/32, 1.0_RKIND, 0.0_RKIND, 0.0_RKIND, &
                                     0.0_RKIND]), &
              'plume water changing between faces: accepted, Mu and Nd at each face''s dry fraction')
   call check(all(Du1(:,1) == [0.0_RKIND, 1.0_RKIND/16, 63.0_RKIND/64, 63.0_RKIND/64, 0.0_RKIND, 0.0_RKIND]), &
              'updraft moistening through layer 2 and drying through layer 3: Du as the rule gives')
   call check(all(Dd1(:,1) == [63.0_RKIND/128, 63.0_RKIND/128, 1.0_RKIND/32, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]), &
              'downdraft moistening through layer 3 and drying through layer 2: Dd as the rule gives')
   call cu_gas_operator(Mu1, Du1, Nd1, Dd1, Eu1, Ed1, ok)
   call check(ok .and. all(Eu1(:,1) == [2.0_RKIND, 0.0_RKIND, 1.0_RKIND/32, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]) .and. &
              all(Ed1(:,1) == [0.0_RKIND, 1.0_RKIND/64, 0.0_RKIND, 1.0_RKIND, 0.0_RKIND, 0.0_RKIND]) .and. &
              all(Du1 >= 0.0_RKIND) .and. all(Dd1 >= 0.0_RKIND), &
              'plume water changing between faces: every rate is nonnegative, Eu and Ed are exact')
   ! an updraft moister than the air it entrains: in layer 1 it entrains 2 of moist air at vapor mixing ratio 1/4
   ! (dry fraction 1/(1+1/4) = 4/5) and carries 2 at specific water 1/4 (dry fraction 3/4) through the top face,
   ! so the dry air in excess detrains: Du(1) = 2*4/5 - 2*3/4 = 1/10, and Eu(1) = 8/5
   call hand_export()
   qv(1) = 0.25_RKIND
   qtu(1) = 0.25_RKIND
   call adapt()
   call check(ok .and. nclosed == 0 .and. Mu1(2,1) == 1.5_RKIND .and. abs(Du1(1,1) - 0.1_RKIND) <= 1.0e-15_RKIND, &
              'an updraft moister than the air it entrains: the excess dry air detrains, Du(1) = 1/10')
   call cu_gas_operator(Mu1, Du1, Nd1, Dd1, Eu1, Ed1, ok)
   call check(ok .and. abs(Eu1(1,1) - 1.6_RKIND) <= 1.0e-15_RKIND, &
              'an updraft moister than the air it entrains: Eu(1) = 8/5, the dry part of its moist entrainment')

   ! ---- zero plume water on a face with flux
   ! A plume water of exactly zero on a face with flux is a value the scheme never set: the face takes the dry
   ! fraction fe = 1/(1+qv) of the layer the air leaves, below the face for the updraft, above it for the
   ! downdraft. The dry hand export's fluxes with qv = 1/8, 1/4, 1/16, 1/32 in layers 1 to 4 (fe = 8/9, 4/5,
   ! 16/17, 32/33: different on the two sides of every zero face), zero water on the updraft's faces 2 and 3 and
   ! on the downdraft's face 3, and water 1/64 (dry fraction 63/64) on the plumes' other faces with flux.
   ! Updraft: fu(2) = fe(1) = 8/9 and fu(3) = fe(2) = 4/5, so Mu(2) = 16/9 and Mu(3) = 12/5. Layer 1 entrains 2
   ! of moist air at 8/9 and carries all of it on (Du(1) = 0, Eu(1) = 16/9). Through layer 2 the plume moistens
   ! from 8/9 to 4/5 and its dry air in excess, 16/9 + 4/5 - 12/5 = 8/45, detrains (Du(2) = 8/45, Eu(2) = 4/5).
   ! Through layer 3 it dries to 63/64: Du(3) = 63/64 and Eu(3) = 315/128 - 12/5 + 63/64 = 669/640. Layers 4 and 5
   ! detrain at 63/64 and entrain nothing.
   ! Downdraft: fd(3) = fe(3) = 16/17, so Nd(2:4) = 63/128, 16/17, 189/256. Layer 4 entrains 3/4 at 32/33 but
   ! carries 189/256 through face 4 (Ed(4) = 189/256, Dd(4) = 0). Through layer 3 the plume moistens from 63/64
   ! to 16/17: it entrains 1/2 at 16/17 and detrains 1/4 at 16/17 with its dry air in excess (Ed(3) = 8/17,
   ! Dd(3) = 189/256 - 8/17). Through layer 2 it dries to 63/64 and detrains 3/4 at 63/64 (Dd(2) = 189/256,
   ! Ed(2) = 63/128 - 16/17 + 189/256); layer 1 takes what reaches face 2, Dd(1) = Nd(2) = 63/128.
   ! Values that do not depend on fe are exact; the others are compared within 1e-15 of the largest flux, 3.
   call zero_water_export()
   call adapt()
   call check(ok .and. nclosed == 0 .and. all(within(Mu1(:,1), Mu_zero)) .and. &
              all(Mu1([1,4,5,6,7],1) == Mu_zero([1,4,5,6,7])), &
              'zero updraft water on faces 2 and 3: Mu(2) = 2*fe(1) and Mu(3) = 3*fe(2), the layer below each face')
   call check(all(within(Du1(:,1), Du_zero)) .and. all(Du1([1,3,4,5,6],1) == Du_zero([1,3,4,5,6])), &
              'zero updraft water: Du as the rule gives, Du(2) = 8/45')
   call check(all(within(Nd1(:,1), Nd_zero)) .and. all(Nd1([1,2,4,5,6,7],1) == Nd_zero([1,2,4,5,6,7])), &
              'zero downdraft water on face 3: Nd(3) = fe(3), the layer above the face')
   call check(all(within(Dd1(:,1), Dd_zero)) .and. all(Dd1([1,2,4,5,6],1) == Dd_zero([1,2,4,5,6])), &
              'zero downdraft water: Dd as the rule gives, Dd(3) = 189/256 - 8/17')
   call cu_gas_operator(Mu1, Du1, Nd1, Dd1, Eu1, Ed1, ok)
   call check(ok .and. all(within(Eu1(:,1), Eu_zero)) .and. all(Eu1(4:6,1) == Eu_zero(4:6)), &
              'zero updraft water: cu_gas_operator accepts it, Eu(1:3) = 16/9, 4/5, 669/640')
   call check(ok .and. all(within(Ed1(:,1), Ed_zero)) .and. all(Ed1([1,4,5,6],1) == Ed_zero([1,4,5,6])), &
              'zero downdraft water: cu_gas_operator accepts it, Ed(2:4) = 63/128 - 16/17 + 189/256, 8/17, 189/256')
   ! A plume water of 1e-300 is plume water: on the updraft's face 3 and the downdraft's face 3 the dry fraction is
   ! 1 - 1e-300, which rounds to 1, so Mu(3) = 3 and Nd(3) = 1 exactly; face 2 still has zero updraft water.
   call zero_water_export()
   qtu(2) = 1.0e-300_RKIND
   qtd(2) = 1.0e-300_RKIND
   call adapt()
   call check(ok .and. nclosed == 0 .and. Mu1(3,1) == 3.0_RKIND .and. Nd1(3,1) == 1.0_RKIND .and. &
              within(Mu1(2,1), Mu_zero(2)), &
              'plume water 1e-300 on a face with flux is plume water (dry fraction 1 - 1e-300), not unset')

   ! ---- closure of a downdraft that ends at the lowest half level
   ! detrd(1) = 1/4 is below Nm(3) - Nm(2) = 1/2, so it implies moist entrainment -1/4 in layer 2: the scheme's
   ! rule raises the detrainment to 1/2 and counts the layer
   call hand_export()
   detrd(1) = 0.25_RKIND
   call adapt()
   call check(ok .and. nclosed == 1, 'downdraft ending at the lowest half level with too little detrainment: '// &
              'closed, nclosed = 1')
   call check(all(Mu1(:,1) == Mu_dry) .and. all(Du1(:,1) == Du_dry) .and. all(Nd1(:,1) == Nd_dry) .and. &
              all(Dd1(:,1) == [0.5_RKIND, 0.5_RKIND, 0.25_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]), &
              'closed downdraft: Dd(2) is raised to 1/2, everything else as in the dry hand export')
   call cu_gas_operator(Mu1, Du1, Nd1, Dd1, Eu1, Ed1, ok)
   call check(ok .and. all(Ed1(:,1) == [0.0_RKIND, 0.0_RKIND, 0.5_RKIND, 0.75_RKIND, 0.0_RKIND, 0.0_RKIND]), &
              'closed downdraft: cu_gas_operator accepts it, Ed(2) = 0')
   ! a raise of 2**-52, below 1e-12 times the largest flux 3, is made but not counted
   detrd(1) = 0.5_RKIND - 2.0_RKIND**(-52)
   call adapt()
   call check(ok .and. nclosed == 0 .and. Dd1(2,1) == 0.5_RKIND, 'a closure of roundoff size is made, not counted')

   ! ---- detrainment exported in a layer that touches no face with that plume's flux
   ! The scheme leaves such values where its final plume never reads them; the adapter drops them before its
   ! closing rule, and a dropped value is no closure. The updraft's top face is face 5 (mfu(4)): layer 5, just
   ! above it, touches it and keeps its detrainment (the dry hand export's Du(5) = 3/2), but layer 6, between faces
   ! 6 and 7, is two layers above it. detru(6) = 5, more than the column's largest flux, must leave every output
   ! bit for bit as in the dry hand export.
   call hand_export()
   call adapt()
   call save_outputs()
   call hand_export()
   detru(6) = 5.0_RKIND
   call adapt()
   call check(ok .and. same_as_saved(), 'updraft detrainment two layers above its top face: dropped, every '// &
              'output and nclosed bitwise as without it')
   call cu_gas_operator(Mu1, Du1, Nd1, Dd1, Eu1, Ed1, ok)
   call check(ok .and. all(Eu1(:,1) == Eu_dry) .and. all(Ed1(:,1) == Ed_dry), &
              'updraft detrainment outside the plume: cu_gas_operator accepts the result, Eu and Ed exact')
   ! The downdraft has flux on faces 2 to 4 (mfd(1:3)), and the export holds its detrainment in layer k+1 at k:
   ! detrd(4) = 1/2 lies in layer 5, between faces 5 and 6, neither of which carries downdraft flux (face 5
   ! carries the updraft's). Without the stagger it would lie in layer 4, which touches face 4.
   call hand_export()
   detrd(4) = 0.5_RKIND
   call adapt()
   call check(ok .and. same_as_saved(), 'downdraft detrainment that the stagger puts in a layer with no '// &
              'downdraft flux on either face: dropped, every output and nclosed bitwise as without it')
   call cu_gas_operator(Mu1, Du1, Nd1, Dd1, Eu1, Ed1, ok)
   call check(ok .and. all(Eu1(:,1) == Eu_dry) .and. all(Ed1(:,1) == Ed_dry), &
              'downdraft detrainment outside the plume: cu_gas_operator accepts the result, Eu and Ed exact')

   ! ---- NaN plume water
   nan = ieee_value(1.0_RKIND, ieee_quiet_nan)
   call hand_export()
   qtu(5:6) = nan
   qtd(4:6) = nan
   call adapt()
   call check(ok .and. nclosed == 0 .and. all(Mu1(:,1) == Mu_dry) .and. all(Du1(:,1) == Du_dry) .and. &
              all(Nd1(:,1) == Nd_dry) .and. all(Dd1(:,1) == Dd_dry), &
              'NaN plume water on faces without flux: accepted, the dry result unchanged')
   call hand_export()
   qtu(2) = nan
   call expect_adapter_rejected('NaN updraft water on a face with flux is rejected')
   call hand_export()
   qtd(2) = nan
   call expect_adapter_rejected('NaN downdraft water on a face with flux is rejected')
   mfu = 0.0_RKIND
   mfd = 0.0_RKIND
   detru = 0.0_RKIND
   detrd = 0.0_RKIND
   qtu = nan
   qtd = nan
   qv = 0.01_RKIND
   call adapt()
   call check(ok .and. nclosed == 0 .and. all(Mu1 == 0.0_RKIND) .and. all(Du1 == 0.0_RKIND) .and. &
              all(Nd1 == 0.0_RKIND) .and. all(Dd1 == 0.0_RKIND), &
              'an export without plumes (NaN plume water everywhere): accepted, zero operator')

   ! ---- rejections: ok false, nclosed 0 and the outputs zero
   call hand_export()
   call set_outputs()
   call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd, qtu, qtd, qv(1:na-1), Mu1, Du1, Nd1, Dd1, nclosed, ok)
   call check(rejected(), 'new Tiedtke: inputs of different sizes are rejected')
   call set_outputs()
   call cu_gas_ntiedtke_plumes(mfu, mfd(1:na-1), detru, detrd, qtu, qtd, qv, Mu1, Du1, Nd1, Dd1, nclosed, ok)
   call check(rejected(), 'new Tiedtke: mfd one layer short is rejected')
   call set_outputs()
   call cu_gas_ntiedtke_plumes(mfu, mfd, detru(1:na-1), detrd, qtu, qtd, qv, Mu1, Du1, Nd1, Dd1, nclosed, ok)
   call check(rejected(), 'new Tiedtke: detru one layer short is rejected')
   call set_outputs()
   call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd(1:na-1), qtu, qtd, qv, Mu1, Du1, Nd1, Dd1, nclosed, ok)
   call check(rejected(), 'new Tiedtke: detrd one layer short is rejected')
   call set_outputs()
   call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd, qtu(1:na-1), qtd, qv, Mu1, Du1, Nd1, Dd1, nclosed, ok)
   call check(rejected(), 'new Tiedtke: qtu one layer short is rejected')
   call set_outputs()
   call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd, qtu, qtd(1:na-1), qv, Mu1, Du1, Nd1, Dd1, nclosed, ok)
   call check(rejected(), 'new Tiedtke: qtd one layer short is rejected')
   call set_outputs()
   Dd7 = 9.0_RKIND
   call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd, qtu, qtd, qv, Mu1, Du1, Nd1, Dd7, nclosed, ok)
   call check(.not. ok .and. nclosed == 0 .and. all(Mu1 == 0.0_RKIND) .and. all(Du1 == 0.0_RKIND) .and. &
              all(Nd1 == 0.0_RKIND) .and. all(Dd7 == 0.0_RKIND), &
              'new Tiedtke: an output with one layer too many is rejected')
   call set_outputs()
   Mu2 = 9.0_RKIND
   call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd, qtu, qtd, qv, Mu2, Du1, Nd1, Dd1, nclosed, ok)
   call check(.not. ok .and. nclosed == 0 .and. all(Mu2 == 0.0_RKIND) .and. all(Du1 == 0.0_RKIND) .and. &
              all(Nd1 == 0.0_RKIND) .and. all(Dd1 == 0.0_RKIND), 'new Tiedtke: an output for two plumes is rejected')
   call hand_export()
   mfu(2) = nan
   call expect_adapter_rejected('new Tiedtke: a NaN updraft flux is rejected')
   call hand_export()
   mfd(2) = ieee_value(1.0_RKIND, ieee_negative_inf)
   call expect_adapter_rejected('new Tiedtke: an infinite downdraft flux is rejected')
   call hand_export()
   detru(3) = nan
   call expect_adapter_rejected('new Tiedtke: a NaN updraft detrainment is rejected')
   call hand_export()
   detrd(1) = ieee_value(1.0_RKIND, ieee_positive_inf)
   call expect_adapter_rejected('new Tiedtke: an infinite downdraft detrainment is rejected')
   call hand_export()
   qv(4) = nan
   call expect_adapter_rejected('new Tiedtke: a NaN vapor mixing ratio is rejected')
   call hand_export()
   mfu(2) = -1.0_RKIND
   call expect_adapter_rejected('new Tiedtke: a negative updraft flux is rejected')
   call hand_export()
   mfd(2) = 1.0_RKIND
   call expect_adapter_rejected('new Tiedtke: a positive downdraft flux is rejected')
   call hand_export()
   detru(3) = -1.0_RKIND
   call expect_adapter_rejected('new Tiedtke: a negative updraft detrainment is rejected')
   call hand_export()
   detrd(2) = -0.25_RKIND
   call expect_adapter_rejected('new Tiedtke: a negative downdraft detrainment is rejected')
   call hand_export()
   qv(1) = -1.0e-3_RKIND
   call expect_adapter_rejected('new Tiedtke: a negative vapor mixing ratio is rejected')
   call hand_export()
   mfu(na) = 1.0_RKIND
   call expect_adapter_rejected('new Tiedtke: updraft flux through the model top is rejected')
   call hand_export()
   mfd(na) = -1.0_RKIND
   call expect_adapter_rejected('new Tiedtke: downdraft flux through the model top is rejected')
   call hand_export()
   detrd(na) = 1.0_RKIND
   call expect_adapter_rejected('new Tiedtke: downdraft detrainment above the model top is rejected')
   call hand_export()
   qtu(3) = -1.0e-3_RKIND
   call expect_adapter_rejected('new Tiedtke: negative updraft water on a face with flux is rejected')
   call hand_export()
   qtu(1) = 1.0_RKIND
   call expect_adapter_rejected('new Tiedtke: updraft water of 1 on a face with flux is rejected')
   call hand_export()
   qtu(2) = ieee_value(1.0_RKIND, ieee_positive_inf)
   call expect_adapter_rejected('new Tiedtke: infinite updraft water on a face with flux is rejected')
   call hand_export()
   qtd(2) = ieee_value(1.0_RKIND, ieee_positive_inf)
   call expect_adapter_rejected('new Tiedtke: infinite downdraft water on a face with flux is rejected')
   call hand_export()
   qtd(3) = -1.0e-3_RKIND
   call expect_adapter_rejected('new Tiedtke: negative downdraft water on a face with flux is rejected')
   call hand_export()
   qtd(1) = 1.0_RKIND
   call expect_adapter_rejected('new Tiedtke: downdraft water of 1 on a face with flux is rejected')

   ! ---- new Tiedtke's columns in the cache, and the census of a refresh
   ! column 1 deep, with the downdraft closed at the lowest half level (detrd(1) = 1/4, one closure); column 2
   ! shallow (no downdraft); column 3 mid-level (an updraft detraining in layer 3); column 4 without convection
   call cu_gas_cache_setup(na, 4, 1, 1)
   call cu_gas_census(counts)
   call check(all(counts == 0), 'census before the first refresh: zero')
   call hand_export()
   detrd(1) = 0.25_RKIND
   call cu_gas_cache_store_ntiedtke_column(1, 1, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   call check(ok .and. cu_gas_active(1), 'new Tiedtke, deep column with one closure: stored and active')
   call hand_export()
   mfd = 0.0_RKIND
   detrd = 0.0_RKIND
   call cu_gas_cache_store_ntiedtke_column(2, 2, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   call check(ok .and. cu_gas_active(2), 'new Tiedtke, shallow column: stored and active')
   call hand_export()
   mfu = [1.0_RKIND, 1.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
   detru = [0.0_RKIND, 0.0_RKIND, 1.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
   mfd = 0.0_RKIND
   detrd = 0.0_RKIND
   call cu_gas_cache_store_ntiedtke_column(3, 3, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   call check(ok .and. cu_gas_active(3), 'new Tiedtke, mid-level column: stored and active')
   call check(.not. cu_gas_cache_complete(), 'new Tiedtke: with column 4 not yet stored the cache is not complete')
   mfu = 0.0_RKIND
   detru = 0.0_RKIND
   call cu_gas_cache_store_ntiedtke_column(4, 0, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   call check(ok .and. .not. cu_gas_active(4) .and. cu_gas_cache_complete(), &
              'new Tiedtke, column without convection: stored, inactive, and the cache is complete')
   call cu_gas_census(counts)
   call check(all(counts == 0), 'census before the refresh: still the last refresh''s (zero)')
   ! the deep column's operator is the closed dry hand export
   hand_closed: block
      real(RKIND) :: Mu6(na+1,1), Du6(na,1), Nd6(na+1,1), Dd6(na,1), Eu6(na,1), Ed6(na,1)
      real(RKIND) :: m6(na), q6(nt,na), r6(nt,na)
      logical :: ok_plumes6, ok_op6, ok_column6
      call hand_export()
      detrd(1) = 0.25_RKIND
      call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd, qtu, qtd, qv, Mu6, Du6, Nd6, Dd6, nclosed, ok_plumes6)
      call cu_gas_operator(Mu6, Du6, Nd6, Dd6, Eu6, Ed6, ok_op6)
      m6 = m_d(1:na)
      q6 = q0(:,1:na)
      r6 = q6
      call pbl_edmf_column(dt, m6, Mu6, Eu6, Nd6, Ed6, r6, nsub, ok_column6)
      call cu_gas_apply(1, dt, m6, q6)
      call check(ok_plumes6 .and. ok_op6 .and. ok_column6 .and. &
                 all(transfer(q6, [0_I8KIND]) == transfer(r6, [0_I8KIND])), &
                 'new Tiedtke: the stored operator is the adapter''s, then cu_gas_operator''s, bitwise')
   end block hand_closed
   call cu_gas_cache_refreshed(0.0_RKIND, 720.0_RKIND)
   call cu_gas_census(counts)
   call check(all(counts == [4, 1, 1, 1, 1]), &
              'census of the refresh: 4 columns stored, 1 deep, 1 shallow, 1 mid-level, 1 layer closed')
   call check(.not. cu_gas_cache_complete(), 'new Tiedtke: after the refresh no column is marked stored')
   ! the next refresh's census replaces it: every column stored again without convection
   mfu = 0.0_RKIND
   mfd = 0.0_RKIND
   detru = 0.0_RKIND
   detrd = 0.0_RKIND
   do k = 1, 4
      call cu_gas_cache_store_ntiedtke_column(k, 0, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   end do
   call cu_gas_census(counts)
   call check(all(counts == [4, 1, 1, 1, 1]), 'census between refreshes: the last refresh''s')
   call cu_gas_cache_refreshed(720.0_RKIND, 720.0_RKIND)
   call cu_gas_census(counts)
   call check(all(counts == [4, 0, 0, 0, 0]) .and. .not. any([(cu_gas_active(k), k = 1, 4)]), &
              'census of the next refresh: 4 columns, no convection, nothing active')

   ! the updraft's detrainment two layers above its top face is dropped: the deep column is stored and active,
   ! and the census counts it under its type with no closure
   call hand_export()
   detru(6) = 5.0_RKIND
   call cu_gas_cache_store_ntiedtke_column(1, 1, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   call check(ok .and. cu_gas_active(1), 'new Tiedtke, updraft detrainment outside the plume: stored and active')
   call store_empty_columns()
   call cu_gas_cache_refreshed(1440.0_RKIND, 720.0_RKIND)
   call cu_gas_census(counts)
   call check(all(counts == [4, 1, 0, 0, 0]), &
              'census with the updraft detrainment outside the plume: 1 deep column, no layer closed')

   ! The updraft's detrainment exported one layer up: the adapter closes layers 3 and 5 (two closures) and drops
   ! the 3/2 now exported in layer 6, which touches no face with updraft flux. Before the drop, the store rejected
   ! this export for its detrainment above the updraft. Now the store accepts it: an export shifted one layer up,
   ! like one shifted down, is seen only through its closures in the census.
   call hand_export()
   detru = eoshift(detru, -1)
   call adapt()
   call check(ok .and. nclosed == 2 .and. Du1(6,1) == 0.0_RKIND .and. all(Mu1(6:7,1) == 0.0_RKIND), &
              'new Tiedtke, updraft detrainment one layer up: the adapter closes two layers and drops the '// &
              'detrainment above the updraft')
   call cu_gas_cache_store_ntiedtke_column(1, 1, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   call check(ok .and. cu_gas_active(1), 'new Tiedtke, updraft detrainment one layer up: stored and active')
   call store_empty_columns()
   call cu_gas_cache_refreshed(2160.0_RKIND, 720.0_RKIND)
   call cu_gas_census(counts)
   call check(all(counts == [4, 1, 0, 0, 2]), &
              'census with the updraft detrainment one layer up: 1 deep column, its 2 closures counted')

   ! exports that do not match the cache, and a NaN export: invalid and inactive, and in the next census a stored
   ! column with no convection type and no closure. The export one layer too short has the deep column's closure
   ! (detrd(1) = 1/4), which the adapter makes before the store rejects the plumes' shape.
   call hand_export()
   detrd(1) = 0.25_RKIND
   call cu_gas_cache_store_ntiedtke_column(1, 1, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   call cu_gas_cache_store_ntiedtke_column(1, 1, mfu(1:na-1), mfd(1:na-1), detru(1:na-1), detrd(1:na-1), &
                                           qtu(1:na-1), qtd(1:na-1), qv(1:na-1), ok)
   call check(.not. ok .and. .not. cu_gas_active(1), 'new Tiedtke: an export with one layer too few is rejected')
   call store_empty_columns()
   call cu_gas_cache_refreshed(2880.0_RKIND, 720.0_RKIND)
   call cu_gas_census(counts)
   call check(all(counts == [4, 0, 0, 0, 0]), &
              'census after an export with one layer too few: no convection type and no closure counted')
   call hand_export()
   call cu_gas_cache_store_ntiedtke_column(1, 1, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   mfu(1) = ieee_value(1.0_RKIND, ieee_quiet_nan)
   call cu_gas_cache_store_ntiedtke_column(1, 1, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   call check(.not. ok .and. .not. cu_gas_active(1), 'new Tiedtke: a NaN export is stored as invalid and inactive')
   call store_empty_columns()
   call cu_gas_cache_refreshed(3600.0_RKIND, 720.0_RKIND)
   call cu_gas_census(counts)
   call check(all(counts == [4, 0, 0, 0, 0]), 'census after a NaN export: no convection type counted')
   call cu_gas_finalize()
   call cu_gas_census(counts)
   call check(all(counts == 0), 'finalize clears the census')
   call cu_gas_cache_setup(na, 2, 1, 0)
   call hand_export()
   call cu_gas_cache_store_ntiedtke_column(1, 1, mfu, mfd, detru, detrd, qtu, qtd, qv, ok)
   call check(.not. ok .and. .not. cu_gas_active(1), 'new Tiedtke: a cache without downdrafts rejects the column')
   call cu_gas_finalize()

   ! ---- capability: one case for each row of the table, then the interval and thread rules
   call check(.not. cu_gas_enabled(), 'without initialization convective gas transport is not enabled')
   call capability('off', 720, 1)
   call check(supported .and. len_trim(reason) == 0, 'convection off is supported (and transports nothing)')
   call capability('cu_ntiedtke', 720, 1)
   call check(supported .and. len_trim(reason) == 0, 'new Tiedtke at the default interval, one thread, is supported')
   call capability('cu_grell_freitas', 720, 1)
   call check(supported .and. len_trim(reason) == 0, 'Grell-Freitas supports the default closures')
   call cu_gas_capability('cu_grell_freitas', 720._RKIND, 720._RKIND, 1, supported, reason, 0, 8)
   call check(supported, 'Grell-Freitas supports deep 0, shallow 8')
   call cu_gas_capability('cu_grell_freitas', 720._RKIND, 720._RKIND, 1, supported, reason, 1, 8)
   call check(.not. supported .and. index(reason, 'closure_deep') > 0, 'reject a different deep closure')
   call cu_gas_capability('cu_grell_freitas', 720._RKIND, 720._RKIND, 1, supported, reason, 0, 0)
   call check(.not. supported .and. index(reason, 'closure_shallow') > 0, 'reject a different shallow closure')
   call capability('cu_grell_freitas', 720, 2)
   call check(.not. supported .and. index(reason, 'OpenMP') > 0, 'Grell-Freitas with two threads is rejected')
   call capability('cu_kain_fritsch', 720, 1)
   call check(.not. supported .and. index(reason, 'no MICM gas adapter for this convection scheme') > 0, &
              'Kain-Fritsch is rejected: no adapter')
   call capability('cu_tiedtke', 720, 1)
   call check(.not. supported .and. index(reason, 'no MICM gas adapter for this convection scheme') > 0, &
              'original Tiedtke is rejected: no adapter')
   call capability('cu_other', 720, 1)
   call check(.not. supported .and. index(reason, 'no MICM gas adapter for this convection scheme') > 0, &
              'an unknown convection scheme is rejected: no adapter')
   call capability('cu_ntiedtke', 1800, 1)
   call check(supported .and. len_trim(reason) == 0, 'new Tiedtke at 2.5 steps')
   call capability('cu_grell_freitas', 2160, 1)
   call check(supported .and. len_trim(reason) == 0, 'Grell-Freitas at 3 steps')
   call capability('cu_ntiedtke', 600, 1)
   call check(.not. supported .and. index(reason, 'config_conv_interval') > 0, 'interval shorter than one model step')
   call capability('cu_ntiedtke', 720, 2)
   call check(.not. supported .and. index(reason, 'OpenMP') > 0, 'new Tiedtke with two OpenMP threads is rejected')
   call capability('cu_ntiedtke', 600, 2)
   call check(.not. supported .and. index(reason, 'config_conv_interval') > 0 .and. index(reason, 'OpenMP') == 0, &
              'new Tiedtke at an interval < dt with two threads: the interval is named first')
   call capability('cu_grell_freitas', 600, 2)
   call check(.not. supported .and. index(reason, 'config_conv_interval') > 0 .and. index(reason, 'OpenMP') == 0, &
              'Grell-Freitas at an interval < dt with two threads: the interval is named first')
   call capability('off', 600, 2)
   call check(supported .and. len_trim(reason) == 0, 'convection off at an interval < dt with two threads is supported')

   call finish('test_cu_gas')

contains

   ! Updraft 1 rooted in layer 3, detraining over 6-8; updraft 2 empty; downdraft from layer 5 to layer 1.
   subroutine valid_plumes(Mu, Du, Nd, Dd)
      real(RKIND), intent(out) :: Mu(:,:), Du(:,:), Nd(:,:), Dd(:,:)

      Mu = 0.0_RKIND
      Du = 0.0_RKIND
      Nd = 0.0_RKIND
      Dd = 0.0_RKIND
      Mu(4:8,1) = [2.0_RKIND, 3.0_RKIND, 4.0_RKIND, 3.0_RKIND, 1.5_RKIND]
      Du(6:8,1) = [1.5_RKIND, 2.0_RKIND, 1.5_RKIND]
      Nd(2:5,1) = [1.0_RKIND, 1.5_RKIND, 1.25_RKIND, 1.0_RKIND]
      Dd(1:2,1) = [1.0_RKIND, 0.75_RKIND]
   end subroutine valid_plumes

   subroutine expect_rejected(name)
      character(len=*), intent(in) :: name

      Eu = 1.0_RKIND
      Ed = 1.0_RKIND
      call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
      call check(.not. ok .and. all(Eu == 0.0_RKIND) .and. all(Ed == 0.0_RKIND), name)
   end subroutine expect_rejected

   ! The valid plumes moved up one layer as a whole; then field 1 to 4 (Mu, Du, Nd, Dd) shifted one more layer
   ! up (s = -1) or down (s = 1) against the other three. Field 0 shifts nothing more.
   subroutine shifted_export(field, s)
      integer, intent(in) :: field, s

      call valid_plumes(Mu, Du, Nd, Dd)
      Mu = eoshift(Mu, -1, dim=1)
      Du = eoshift(Du, -1, dim=1)
      Nd = eoshift(Nd, -1, dim=1)
      Dd = eoshift(Dd, -1, dim=1)
      select case (field)
      case (1)
         Mu = eoshift(Mu, s, dim=1)
      case (2)
         Du = eoshift(Du, s, dim=1)
      case (3)
         Nd = eoshift(Nd, s, dim=1)
      case (4)
         Dd = eoshift(Dd, s, dim=1)
      end select
   end subroutine shifted_export

   ! Store the valid plumes in column 2, active, then plumes that do not match the cache: rejected, and stored
   ! empty and inactive, so that applying the column changes nothing.
   subroutine store_mismatch(Mx, Dx, Ny, Dy, name)
      real(RKIND), intent(in) :: Mx(:,:), Dx(:,:), Ny(:,:), Dy(:,:)
      character(len=*), intent(in) :: name
      real(RKIND) :: Mv(nz+1,2), Dv(nz,2), Nv(nz+1,1), Dw(nz,1)
      logical :: active_before

      call valid_plumes(Mv, Dv, Nv, Dw)
      call cu_gas_cache_store_column(2, Mv, Dv, Nv, Dw, ok)
      active_before = ok .and. cu_gas_active(2)
      call cu_gas_cache_store_column(2, Mx, Dx, Ny, Dy, ok)
      qa = q0
      call cu_gas_apply(2, dt, m_d, qa)
      call check(active_before .and. .not. ok .and. .not. cu_gas_active(2) .and. &
                 all(transfer(qa, [0_I8KIND]) == transfer(q0, [0_I8KIND])), &
                 'plumes that do not match the cache, '//name//': rejected, stored empty and inactive')
   end subroutine store_mismatch

   ! New Tiedtke's exports as the wrapper gives them, index k from the ground: fluxes and plume water on the top
   ! face of layer k, the updraft's detrainment in layer k and the downdraft's in layer k+1. Dry, with an
   ! updraft from the ground to the top face of layer 4 and a downdraft from the top face of layer 3.
   subroutine hand_export()
      mfu = [2.0_RKIND, 3.0_RKIND, 2.5_RKIND, 1.5_RKIND, 0.0_RKIND, 0.0_RKIND]
      detru = [0.0_RKIND, 0.0_RKIND, 1.0_RKIND, 1.0_RKIND, 1.5_RKIND, 0.0_RKIND]
      mfd = [-0.5_RKIND, -1.0_RKIND, -0.75_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
      detrd = [0.75_RKIND, 0.25_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
      qtu = 0.0_RKIND
      qtd = 0.0_RKIND
      qv = 0.0_RKIND
   end subroutine hand_export

   ! The dry hand export's fluxes and detrainment with zero plume water on the updraft's faces 2 and 3 (k = 1, 2)
   ! and on the downdraft's face 3 (k = 2), water 1/64 on the plumes' other faces with flux, and qv 1/8, 1/4,
   ! 1/16, 1/32 in layers 1 to 4.
   subroutine zero_water_export()
      call hand_export()
      qtu = [0.0_RKIND, 0.0_RKIND, 1.0_RKIND/64, 1.0_RKIND/64, 0.0_RKIND, 0.0_RKIND]
      qtd = [1.0_RKIND/64, 0.0_RKIND, 1.0_RKIND/64, 0.0_RKIND, 0.0_RKIND, 0.0_RKIND]
      qv = [1.0_RKIND/8, 1.0_RKIND/4, 1.0_RKIND/16, 1.0_RKIND/32, 0.0_RKIND, 0.0_RKIND]
   end subroutine zero_water_export

   ! outputs that the adapter must overwrite
   subroutine set_outputs()
      Mu1 = 9.0_RKIND
      Du1 = 9.0_RKIND
      Nd1 = 9.0_RKIND
      Dd1 = 9.0_RKIND
      nclosed = -1
   end subroutine set_outputs

   subroutine adapt()
      call set_outputs()
      call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd, qtu, qtd, qv, Mu1, Du1, Nd1, Dd1, nclosed, ok)
   end subroutine adapt

   logical function rejected()
      rejected = .not. ok .and. nclosed == 0 .and. all(Mu1 == 0.0_RKIND) .and. all(Du1 == 0.0_RKIND) .and. &
                 all(Nd1 == 0.0_RKIND) .and. all(Dd1 == 0.0_RKIND)
   end function rejected

   ! save the adapter's last outputs, for same_as_saved
   subroutine save_outputs()
      Mu1s = Mu1
      Du1s = Du1
      Nd1s = Nd1
      Dd1s = Dd1
      nclosed_s = nclosed
      ok_s = ok
   end subroutine save_outputs

   ! the adapter's last outputs equal the saved ones, bit for bit
   logical function same_as_saved()
      same_as_saved = (ok .eqv. ok_s) .and. nclosed == nclosed_s .and. &
                      all(transfer(Mu1, [0_I8KIND]) == transfer(Mu1s, [0_I8KIND])) .and. &
                      all(transfer(Du1, [0_I8KIND]) == transfer(Du1s, [0_I8KIND])) .and. &
                      all(transfer(Nd1, [0_I8KIND]) == transfer(Nd1s, [0_I8KIND])) .and. &
                      all(transfer(Dd1, [0_I8KIND]) == transfer(Dd1s, [0_I8KIND]))
   end function same_as_saved

   ! store columns 2 to 4 of the cache without convection
   subroutine store_empty_columns()
      real(RKIND) :: zero(na)
      logical :: stored
      integer :: icol

      zero = 0.0_RKIND
      do icol = 2, 4
         call cu_gas_cache_store_ntiedtke_column(icol, 0, zero, zero, zero, zero, zero, zero, zero, stored)
      end do
   end subroutine store_empty_columns

   subroutine expect_adapter_rejected(name)
      character(len=*), intent(in) :: name

      call adapt()
      call check(rejected(), name)
   end subroutine expect_adapter_rejected

   ! cu_gas_capability, with a reason that it must overwrite (cleared when supported)
   subroutine capability(convection_scheme, seconds, nthreads)
      character(len=*), intent(in) :: convection_scheme
      integer, intent(in) :: seconds, nthreads

      reason = 'not set'
      call cu_gas_capability(convection_scheme, real(seconds,RKIND), 720._RKIND, nthreads, supported, reason)
   end subroutine capability

   ! x is y within 1e-15 of the humid hand export's largest dry flux, 3/1.02
   logical function near(x, y)
      real(RKIND), intent(in) :: x(:), y(:)

      near = size(x) == size(y)
      if (near) near = all(abs(x - y) <= 1.0e-15_RKIND*3.0_RKIND/1.02_RKIND)
   end function near

   ! x is y within 1e-15 of the hand export's largest moist flux, 3
   elemental logical function within(x, y)
      real(RKIND), intent(in) :: x, y

      within = abs(x - y) <= 1.0e-15_RKIND*3.0_RKIND
   end function within

end program test_cu_gas
