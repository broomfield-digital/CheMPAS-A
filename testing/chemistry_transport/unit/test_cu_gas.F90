! Unit tests for the convective gas operator (C2 of the convective transport plan):
!   - cu_gas_operator: entrainment from a scheme's plume fluxes and detrainment by continuity,
!     Eu(k) = Mu(k+1) - Mu(k) + Du(k) and Ed(k) = Nd(k) - Nd(k+1) + Dd(k), on hand-built plumes with exact
!     expected values; rejection of every inconsistent export, with Eu and Ed zero; zeroing of
!     roundoff-negative entrainment; no downdrafts.
program test_cu_gas

   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
   use mpas_kind_types, only: RKIND
   use unit_assert, only: check, finish
   use mpas_atmphys_cu_gas, only: cu_gas_operator

   implicit none

   integer, parameter :: nz = 10
   real(RKIND) :: Mu(nz+1,2), Du(nz,2), Nd(nz+1,1), Dd(nz,1), Eu(nz,2), Ed(nz,1)
   real(RKIND) :: Nd0(nz+1,0), Dd0(nz,0), Ed0(nz,0)
   real(RKIND) :: Eu_expected(nz), Ed_expected(nz)
   logical :: ok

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
