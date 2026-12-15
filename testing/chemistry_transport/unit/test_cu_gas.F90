! Unit tests for the convective gas operator (C2 of the convective transport plan):
!   - cu_gas_operator: entrainment from a scheme's plume fluxes and detrainment by continuity,
!     Eu(k) = Mu(k+1) - Mu(k) + Du(k) and Ed(k) = Nd(k) - Nd(k+1) + Dd(k), on hand-built plumes with exact
!     expected values; rejection of every inconsistent export, with Eu and Ed zero; zeroing of
!     roundoff-negative entrainment; no downdrafts.
!   - the held operator: activity of stored, empty, invalid and never-stored columns; cu_gas_apply is
!     pbl_edmf_column on cu_gas_operator's output, bitwise; the refresh stamp and transport_operator_valid;
!     finalize, then setup, starts clean.
program test_cu_gas

   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
   use mpas_kind_types, only: RKIND, I8KIND
   use unit_assert, only: check, finish
   use mpas_atmphys_cu_gas, only: cu_gas_operator, cu_gas_cache_setup, cu_gas_cache_store_column, &
                                  cu_gas_cache_refreshed, cu_gas_begin_step, cu_gas_refresh_time, &
                                  cu_gas_active, cu_gas_apply, cu_gas_finalize
   use mpas_atmphys_pbl_edmf, only: pbl_edmf_column
   use mpas_atmphys_tracer_column, only: transport_operator_valid

   implicit none

   integer, parameter :: nz = 10, nt = 3, nc = 4
   real(RKIND), parameter :: dt = 60.0_RKIND
   real(RKIND) :: Mu(nz+1,2), Du(nz,2), Nd(nz+1,1), Dd(nz,1), Eu(nz,2), Ed(nz,1)
   real(RKIND) :: Nd0(nz+1,0), Dd0(nz,0), Ed0(nz,0)
   real(RKIND) :: Eu_expected(nz), Ed_expected(nz)
   real(RKIND) :: m_d(nz), q0(nt,nz), qa(nt,nz), qb(nt,nz)
   logical :: ok
   integer :: k, nsub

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

   ! ---- held operator: apply is pbl_edmf_column on cu_gas_operator's output
   call valid_plumes(Mu, Du, Nd, Dd)
   call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok)
   qb = q0
   call pbl_edmf_column(dt, m_d, Mu, Eu, Nd, Ed, qb, nsub, ok)
   call check(ok .and. nsub > 1, 'the stored plumes need more than one substep at this time step')
   qa = q0
   call cu_gas_apply(1, dt, m_d, qa)
   call check(all(transfer(qa, [0_I8KIND]) == transfer(qb, [0_I8KIND])), 'cu_gas_apply is pbl_edmf_column, bitwise')

   ! ---- refresh stamp
   call check(cu_gas_refresh_time() == -1.0_RKIND, 'never refreshed: refresh time is -1')
   call cu_gas_cache_refreshed(600.0_RKIND, 1800.0_RKIND)
   call cu_gas_begin_step(600.0_RKIND)
   call cu_gas_begin_step(600.0_RKIND)
   call cu_gas_begin_step(600.0_RKIND)
   call check(cu_gas_refresh_time() == 600.0_RKIND, 'refreshed at 600 s: three 600-s steps of a 1800-s interval run')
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

end program test_cu_gas
