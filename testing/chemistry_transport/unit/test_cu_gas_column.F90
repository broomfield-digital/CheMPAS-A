! Column tests for the convective gas operator against exact references (columns/plume_*.txt, from
! make_plume_fixtures.py): cu_gas_operator's entrainment from the exported flux and detrainment, then
! pbl_edmf_column, must take the reference's number of substeps and agree with its exact rational solution of
! the layer-budget form within 1e-13 of each species' largest initial value. The frozen thresholds are
! checked at their fixed values: mass residual per call and over 1000 calls, the uniform profile, the
! nonnegativity floor, a zero species exactly zero, and invariance to species order.
program test_cu_gas_column

   use mpas_kind_types, only: RKIND, I8KIND, StrKIND
   use unit_assert, only: check, finish
   use mpas_atmphys_cu_gas, only: cu_gas_operator
   use mpas_atmphys_pbl_edmf, only: pbl_edmf_column
   use mpas_atmphys_tracer_column, only: relative_mass_residual

   implicit none

   character(len=*), parameter :: cases(5) = [character(len=16) :: 'deep', 'updown', 'midlevel', 'courant', &
                                              'twoplumes']
   character(len=StrKIND) :: dir
   real(kind=RKIND), allocatable :: m_d(:), Mu(:,:), Du(:,:), Nd(:,:), Dd(:,:), Eu(:,:), Ed(:,:)
   real(kind=RKIND), allocatable :: q0(:,:), qref(:,:), q(:,:), qp(:,:)
   real(kind=RKIND) :: dt, worst, floor_value
   integer :: ic, n, nz, nt, nup, ndown, nsub_ref, nsub, step, status
   logical :: ok, ok_op

   call get_environment_variable('CHEMPAS_UNIT_COLUMNS', dir, status=status)
   call check(status == 0, 'fixture directory is set (CHEMPAS_UNIT_COLUMNS)')
   if (status /= 0) call finish('test_cu_gas_column')

   do ic = 1, size(cases)
      call read_case(trim(dir)//'/plume_'//trim(cases(ic))//'.txt', ok)
      call check(ok, trim(cases(ic))//': reference fixture is readable')
      if (.not. ok) cycle
      call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok_op)
      call check(ok_op, trim(cases(ic))//': the exported plumes are accepted')
      q = q0
      call pbl_edmf_column(dt, m_d, Mu, Eu, Nd, Ed, q, nsub, ok)
      call check(ok .and. nsub == nsub_ref, trim(cases(ic))//': substeps match the reference')

      ok = .true.
      do n = 1, nt
         ok = ok .and. all(abs(q(n,:) - qref(n,:)) <= 1.0e-13_RKIND*maxval(abs(q0(n,:))))
      end do
      call check(ok, trim(cases(ic))//': matches the exact layer-budget solution within 1e-13')

      worst = 0.0_RKIND
      do n = 1, nt
         worst = max(worst, relative_mass_residual(m_d, q0(n,:), q(n,:)))
      end do
      call check(worst <= 1.0e-12_RKIND, trim(cases(ic))//': mass residual per call <= 1e-12')

      ok = .true.
      do n = 1, nt
         floor_value = -(1.0e-20_RKIND + 1.0e-12_RKIND*maxval(q0(n,:)))
         ok = ok .and. all(q(n,:) >= floor_value)
         if (all(q0(n,:) == 0.0_RKIND)) ok = ok .and. all(q(n,:) == 0.0_RKIND)
         if (all(q0(n,:) == q0(n,1)) .and. q0(n,1) > 0.0_RKIND) &
            ok = ok .and. all(abs(q(n,:) - q0(n,:)) <= 1.0e-20_RKIND + 1.0e-12_RKIND*q0(n,:))
      end do
      call check(ok, trim(cases(ic))//': nonnegative, uniform profile unchanged, zero species exactly zero')

      ! Species order does not change any result bit.
      qp = q0(nt:1:-1,:)
      call pbl_edmf_column(dt, m_d, Mu, Eu, Nd, Ed, qp, nsub, ok)
      call check(ok .and. bitwise_equal(qp(nt:1:-1,:), q), trim(cases(ic))//': species permutation is bitwise invariant')

      q = q0
      do step = 1, 1000
         call pbl_edmf_column(dt, m_d, Mu, Eu, Nd, Ed, q, nsub, ok)
      end do
      worst = 0.0_RKIND
      do n = 1, nt
         worst = max(worst, relative_mass_residual(m_d, q0(n,:), q(n,:)))
      end do
      call check(worst <= 1.0e-10_RKIND, trim(cases(ic))//': mass residual after 1000 calls <= 1e-10')
   end do

   call finish('test_cu_gas_column')

contains

   subroutine read_case(path, found)
      character(len=*), intent(in) :: path
      logical, intent(out) :: found
      character(len=256) :: comment
      integer :: u, row, ios

      if (allocated(m_d)) deallocate(m_d, Mu, Du, Nd, Dd, Eu, Ed, q0, qref)
      open(newunit=u, file=path, status='old', action='read', iostat=ios)
      found = ios == 0
      if (.not. found) return
      read(u, '(a)') comment
      read(u, *) nz, nt, nup, ndown, nsub_ref
      read(u, *) dt
      allocate(m_d(nz), Mu(nz+1,nup), Du(nz,nup), Nd(nz+1,ndown), Dd(nz,ndown), Eu(nz,nup), Ed(nz,ndown))
      allocate(q0(nt,nz), qref(nt,nz))
      read(u, *) m_d
      do row = 1, nup
         read(u, *) Mu(:,row)
      end do
      do row = 1, nup
         read(u, *) Du(:,row)
      end do
      do row = 1, ndown
         read(u, *) Nd(:,row)
      end do
      do row = 1, ndown
         read(u, *) Dd(:,row)
      end do
      do row = 1, nt
         read(u, *) q0(row,:)
      end do
      do row = 1, nt
         read(u, *) qref(row,:)
      end do
      close(u)
   end subroutine read_case

   logical function bitwise_equal(a, b)
      real(kind=RKIND), intent(in) :: a(:,:), b(:,:)

      bitwise_equal = all(transfer(a, [0_I8KIND]) == transfer(b, [0_I8KIND]))
   end function bitwise_equal

end program test_cu_gas_column
