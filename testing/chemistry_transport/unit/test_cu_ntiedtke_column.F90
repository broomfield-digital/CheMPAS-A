! Column tests for new Tiedtke's plumes as a dry gas operator, on real columns of the 120-km global case
! (columns/ntiedtke_*.txt, from make_ntiedtke_fixtures.py on a capture of three convection calls of a six-hour run;
! ntiedtke_detrainment_outside.txt on a capture of all its calls). Each fixture holds one column of
! new Tiedtke's exports as the convection driver stores them, its dry layer mass, and a reference computed
! independently: the adapter written again from its rule, then the layer-budget form in 50-digit decimal
! arithmetic. Stored through cu_gas_cache_store_ntiedtke_column and applied with cu_gas_apply, each column must
! be counted under its type by the refresh's census, with the closures the reference counted; take the
! reference's number of substeps; and agree with the reference within 1e-13 of each species' largest initial
! value. The frozen thresholds are checked at their fixed values: mass residual per call and over 1000 calls,
! the uniform profile, the nonnegativity floor, a zero species exactly zero, and invariance to species order.
! The shallow column with the largest Courant number must take at least five substeps. The mid-level column must
! have a face with flux and zero plume water, which the adapter gives the environment's dry fraction. The
! detrainment_outside column must have exported detrainment in a layer that touches no face with that plume's
! flux, which the adapter drops. No captured column had a closure, so there is no largest_closure fixture.
program test_cu_ntiedtke_column

   use mpas_kind_types, only: RKIND, I8KIND, StrKIND
   use unit_assert, only: check, finish
   use mpas_atmphys_cu_gas, only: cu_gas_cache_setup, cu_gas_cache_store_ntiedtke_column, cu_gas_cache_refreshed, &
                                  cu_gas_begin_step, cu_gas_apply, cu_gas_census, cu_gas_active, cu_gas_finalize, &
                                  cu_gas_ntiedtke_plumes, cu_gas_operator
   use mpas_atmphys_pbl_edmf, only: pbl_edmf_column
   use mpas_atmphys_tracer_column, only: relative_mass_residual

   implicit none

   character(len=*), parameter :: cases(7) = [character(len=20) :: 'deep_max_courant', 'deep_median', &
                                              'deep_max_downdraft', 'shallow_median', 'midlevel_max_base', &
                                              'shallow_max_courant', 'detrainment_outside']
   character(len=StrKIND) :: dir
   character(len=2048) :: comment
   real(kind=RKIND), allocatable :: m_d(:), p(:), mfu(:), mfd(:), detru(:), detrd(:), qtu(:), qtd(:), qv(:)
   real(kind=RKIND), allocatable :: q0(:,:), qref(:,:), q(:,:), qp(:,:), qd(:,:)
   real(kind=RKIND), allocatable :: Mu(:,:), Du(:,:), Nd(:,:), Dd(:,:), Eu(:,:), Ed(:,:)
   real(kind=RKIND) :: dt, worst, worst_1000, agreement, uniform, floor_margin, floor_value, scale
   integer :: ic, n, nz, nt, nsub_ref, ktype, nclosed_ref, nclosed, nsub, step, status, counts(5)
   logical :: ok, ok_op, ok_store, ok_plumes, ok_column

   call get_environment_variable('CHEMPAS_UNIT_COLUMNS', dir, status=status)
   call check(status == 0, 'fixture directory is set (CHEMPAS_UNIT_COLUMNS)')
   if (status /= 0) call finish('test_cu_ntiedtke_column')

   do ic = 1, size(cases)
      call read_case(trim(dir)//'/ntiedtke_'//trim(cases(ic))//'.txt', ok)
      call check(ok, trim(cases(ic))//': reference fixture is readable and states nclosed')
      if (.not. ok) cycle
      ! new Tiedtke never sets the updraft's water on the top face of the lowest layer of a mid-level column, a face
      ! with flux: this column exercises the adapter's environmental dry fraction there
      if (trim(cases(ic)) == 'midlevel_max_base') &
         call check(any(mfu > 0.0_RKIND .and. qtu == 0.0_RKIND), &
                    trim(cases(ic))//': a face with updraft flux has zero plume water')
      ! this column exercises the adapter's drop of detrainment outside the plume
      if (trim(cases(ic)) == 'detrainment_outside') &
         call check(detrains_outside(), &
                    trim(cases(ic))//': exported detrainment in a layer that touches no face with that plume''s flux')

      ! one column, stored as the convection driver stores it, then the refresh's census
      call cu_gas_cache_setup(nz, 1, 1, 1)
      call cu_gas_cache_store_ntiedtke_column(1, ktype, mfu, mfd, detru, detrd, qtu, qtd, qv, ok_store)
      call check(ok_store .and. cu_gas_active(1), trim(cases(ic))//': the captured export is stored and active')
      call cu_gas_cache_refreshed(0.0_RKIND, dt)
      call cu_gas_census(counts)
      call check(all(counts == [1, merge(1, 0, ktype == 1), merge(1, 0, ktype == 2), merge(1, 0, ktype == 3), &
                                nclosed_ref]), &
                 trim(cases(ic))//': the census counts the column under its type, with the reference''s closures')
      call cu_gas_begin_step(dt)

      ! The stored operator is the adapter's plumes through cu_gas_operator: pbl_edmf_column on them gives the
      ! number of substeps, and cu_gas_apply must give its result bitwise.
      call cu_gas_ntiedtke_plumes(mfu, mfd, detru, detrd, qtu, qtd, qv, Mu, Du, Nd, Dd, nclosed, ok_plumes)
      call cu_gas_operator(Mu, Du, Nd, Dd, Eu, Ed, ok_op)
      qd = q0
      call pbl_edmf_column(dt, m_d, Mu, Eu, Nd, Ed, qd, nsub, ok_column)
      call check(ok_plumes .and. ok_op .and. ok_column .and. nclosed == nclosed_ref .and. nsub == nsub_ref, &
                 trim(cases(ic))//': substeps match the reference')
      ! the largest Courant numbers of the case are in shallow columns: this one must substep heavily
      if (trim(cases(ic)) == 'shallow_max_courant') &
         call check(nsub_ref >= 5, trim(cases(ic))//': the reference takes at least five substeps')
      q = q0
      call cu_gas_apply(1, dt, m_d, q)
      call check(bitwise_equal(q, qd), trim(cases(ic))//': cu_gas_apply applies the stored operator, bitwise')

      ok = .true.
      agreement = 0.0_RKIND
      do n = 1, nt
         scale = 1.0e-13_RKIND*maxval(abs(q0(n,:)))
         ok = ok .and. all(abs(q(n,:) - qref(n,:)) <= scale)
         if (scale > 0.0_RKIND) agreement = max(agreement, maxval(abs(q(n,:) - qref(n,:)))/scale)
      end do
      call check(ok, trim(cases(ic))//': matches the independent reference within 1e-13')

      worst = 0.0_RKIND
      do n = 1, nt
         worst = max(worst, relative_mass_residual(m_d, q0(n,:), q(n,:)))
      end do
      call check(worst <= 1.0e-12_RKIND, trim(cases(ic))//': mass residual per call <= 1e-12')

      ok = .true.
      uniform = 0.0_RKIND
      do n = 1, nt
         if (all(q0(n,:) == q0(n,1)) .and. q0(n,1) > 0.0_RKIND) then
            ok = ok .and. all(abs(q(n,:) - q0(n,:)) <= 1.0e-20_RKIND + 1.0e-12_RKIND*q0(n,:))
            uniform = max(uniform, maxval(abs(q(n,:) - q0(n,:))/(1.0e-20_RKIND + 1.0e-12_RKIND*q0(n,:))))
         end if
      end do
      call check(ok, trim(cases(ic))//': uniform profile unchanged within atol 1e-20, rtol 1e-12')

      ok = .true.
      do n = 1, nt
         if (all(q0(n,:) == 0.0_RKIND)) ok = ok .and. all(q(n,:) == 0.0_RKIND)
      end do
      call check(ok, trim(cases(ic))//': a zero species stays exactly zero')

      ok = .true.
      floor_margin = 0.0_RKIND
      do n = 1, nt
         floor_value = -(1.0e-20_RKIND + 1.0e-12_RKIND*maxval(q0(n,:)))
         ok = ok .and. all(q(n,:) >= floor_value)
         floor_margin = max(floor_margin, -minval(q(n,:))/abs(floor_value))
      end do
      call check(ok, trim(cases(ic))//': nonnegative within the roundoff floor')

      ! Species order does not change any result bit.
      qp = q0(nt:1:-1,:)
      call cu_gas_apply(1, dt, m_d, qp)
      call check(bitwise_equal(qp(nt:1:-1,:), q), trim(cases(ic))//': species permutation is bitwise invariant')

      q = q0
      do step = 1, 1000
         call cu_gas_apply(1, dt, m_d, q)
      end do
      worst_1000 = 0.0_RKIND
      do n = 1, nt
         worst_1000 = max(worst_1000, relative_mass_residual(m_d, q0(n,:), q(n,:)))
      end do
      call check(worst_1000 <= 1.0e-10_RKIND, trim(cases(ic))//': mass residual after 1000 calls <= 1e-10')

      write(*,'(a,a,a,i0,a,i0,5(a,es9.2))') 'measured ', trim(cases(ic)), ': ktype ', ktype, ', nsub ', nsub, &
         ', |q - reference|/(1e-13 max|q0|) ', agreement, ', residual per call ', worst, ', after 1000 calls ', &
         worst_1000, ', uniform deviation/(atol + rtol q) ', uniform, ', most negative q/|floor| ', floor_margin
      call cu_gas_finalize()
   end do

   call finish('test_cu_ntiedtke_column')

contains

   ! A fixture that cannot be opened, is short or does not parse gives found = .false. and a message.
   subroutine read_case(path, found)
      character(len=*), intent(in) :: path
      logical, intent(out) :: found
      character(len=256) :: msg
      integer :: u, row, ios, i

      if (allocated(m_d)) deallocate(m_d, p, mfu, mfd, detru, detrd, qtu, qtd, qv, q0, qref, Mu, Du, Nd, Dd, Eu, Ed)
      msg = ''
      open(newunit=u, file=path, status='old', action='read', iostat=ios, iomsg=msg)
      found = ios == 0
      if (.not. found) then
         write(*,'(a)') 'read_case: '//trim(path)//': '//trim(msg)
         return
      end if
      read(u, '(a)', iostat=ios, iomsg=msg) comment
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) nz, nt, nsub_ref, ktype
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) dt
      if (ios == 0 .and. (nz < 1 .or. nt < 1)) then
         ios = -1
         msg = 'nz and nt must be positive'
      end if
      if (ios == 0) then
         allocate(m_d(nz), p(nz+1), mfu(nz), mfd(nz), detru(nz), detrd(nz), qtu(nz), qtd(nz), qv(nz))
         allocate(q0(nt,nz), qref(nt,nz))
         allocate(Mu(nz+1,1), Du(nz,1), Nd(nz+1,1), Dd(nz,1), Eu(nz,1), Ed(nz,1))
         read(u, *, iostat=ios, iomsg=msg) m_d
      end if
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) p
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) mfu
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) mfd
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) detru
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) detrd
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) qtu
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) qtd
      if (ios == 0) read(u, *, iostat=ios, iomsg=msg) qv
      do row = 1, nt
         if (ios == 0) read(u, *, iostat=ios, iomsg=msg) q0(row,:)
      end do
      do row = 1, nt
         if (ios == 0) read(u, *, iostat=ios, iomsg=msg) qref(row,:)
      end do
      close(u)
      found = ios == 0
      if (.not. found) then
         write(*,'(a)') 'read_case: '//trim(path)//': '//trim(msg)
         return
      end if
      ! the closures the reference's adapter made, stated in the comment as "nclosed N"
      i = index(comment, 'nclosed ')
      found = i > 0
      if (found) then
         read(comment(i+8:), *, iostat=ios) nclosed_ref
         found = ios == 0
      end if
      if (.not. found) write(*,'(a)') 'read_case: '//trim(path)//': the comment does not state "nclosed N"'
   end subroutine read_case

   ! The export has detrainment in a layer that touches no face with that plume's flux. Layer k lies between faces
   ! k and k+1, which carry mfu(k-1) and mfu(k) (the ground face carries none); the updraft's detrainment there is
   ! detru(k), the downdraft's detrd(k-1).
   logical function detrains_outside()
      integer :: k

      detrains_outside = detru(1) > 0.0_RKIND .and. mfu(1) == 0.0_RKIND
      do k = 2, nz
         detrains_outside = detrains_outside .or. &
                            (detru(k) > 0.0_RKIND .and. mfu(k-1) == 0.0_RKIND .and. mfu(k) == 0.0_RKIND) .or. &
                            (detrd(k-1) > 0.0_RKIND .and. mfd(k-1) == 0.0_RKIND .and. mfd(k) == 0.0_RKIND)
      end do
   end function detrains_outside

   logical function bitwise_equal(a, b)
      real(kind=RKIND), intent(in) :: a(:,:), b(:,:)

      bitwise_equal = all(transfer(a, [0_I8KIND]) == transfer(b, [0_I8KIND]))
   end function bitwise_equal

end program test_cu_ntiedtke_column
