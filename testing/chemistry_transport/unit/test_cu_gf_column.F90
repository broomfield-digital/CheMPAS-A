! Real Grell-Freitas exports from the global case, compared with the independent
! dry entrainment and 50-digit layer budgets in columns/make_gf_fixtures.py.
program test_cu_gf_column
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use mpas_kind_types, only: RKIND, I8KIND, StrKIND
   use unit_assert, only: check, finish
   use mpas_atmphys_cu_gas, only: cu_gas_cache_setup, cu_gas_cache_store_gf_column, cu_gas_cache_refreshed, &
                                  cu_gas_begin_step, cu_gas_apply, cu_gas_census, cu_gas_active, cu_gas_finalize, &
                                  cu_gas_gf_plumes, cu_gas_operator
   use mpas_atmphys_pbl_edmf, only: pbl_edmf_column
   use mpas_atmphys_tracer_column, only: relative_mass_residual
   implicit none
   integer, parameter :: nz = 55, nt = 5
   character(len=*), parameter :: names(5) = [character(len=10) :: 'deep', 'shallow', 'combined', 'downdraft', 'inactive']
   integer :: u, i, k, n, step, ios, dims(3), mask, rank, ordinal, cell, expected, nsub, counts(5)
   character(len=StrKIND) :: dir
   character(len=16) :: name
   real(RKIND) :: dt, m(nz), qv(nz), flux(nz,3), det(nz,3), water(nz,3), nan
   real(RKIND) :: mu(nz+1,2), du(nz,2), eu(nz,2), nd(nz+1,1), dd(nz,1), ed(nz,1)
   real(RKIND) :: initial(nt,nz), ref(nt,nz), q(nt,nz), direct(nt,nz), perm(nt,nz)
   real(RKIND) :: scale, agreement, worst, long_run
   logical :: ok, valid

   call get_environment_variable('CHEMPAS_UNIT_COLUMNS', dir, status=ios)
   if (ios == 0) open(newunit=u, file=trim(dir)//'/gf_columns.txt', status='old', action='read', iostat=ios)
   if (ios == 0) read(u,*,iostat=ios) dims
   call check(ios == 0, 'read the GF fixture')
   if (ios /= 0) call finish('test_cu_gf_column')
   call check(all(dims == [size(names),nz,nt]), 'fixture dimensions')
   call cu_gas_cache_setup(nz,1,2,1)
   do i = 1, size(names)
      read(u,*) name, mask, dt, expected, rank, ordinal, cell
      do k = 1, nz
         read(u,*) flux(k,:), det(k,:), water(k,:), qv(k), m(k), initial(:,k), ref(:,k)
      end do
      call check(name == names(i) .and. dt == 720 .and. all(m > 0), trim(name)//' capture')
      if (i <= 3) call check(mask == i, trim(name)//' expected deep/shallow combination')
      if (name == 'downdraft') call check(any(flux(:,3) > 0) .and. expected > 1, 'strong downdraft with substeps')
      if (name == 'inactive') call check(mask == 0, 'inactive fixture last, after an active column')

      call cu_gas_cache_store_gf_column(1, flux, det, water, qv, ok)
      call check(ok .and. (cu_gas_active(1) .eqv. mask /= 0), trim(name)//' store and activation')
      call cu_gas_cache_refreshed((i-1)*dt, dt)
      call cu_gas_census(counts)
      call check(all(counts == [1,ibits(mask,0,1),ibits(mask,1,1),0,0]), trim(name)//' plume census')
      call cu_gas_begin_step(dt)
      call cu_gas_gf_plumes(flux, det, water, qv, mu, du, nd, dd, ok)
      call check(ok, trim(name)//' moist continuity and dry conversion')
      call cu_gas_operator(mu, du, nd, dd, eu, ed, ok)
      call check(ok, trim(name)//' dry continuity')
      direct = initial
      call pbl_edmf_column(dt, m, mu, eu, nd, ed, direct, nsub, ok)
      call check(ok .and. nsub == expected, trim(name)//' reference substep count')
      q = initial
      call cu_gas_apply(1, dt, m, q)
      call check(same_bits(q, direct), trim(name)//' apply the stored operator once')
      if (mask == 0) then
         call check(same_bits(q, initial), 'inactive refresh clears preceding active operator')
      else
         call check(any(q(3,:) /= initial(3,:)), trim(name)//' redistributes the gradient')
      end if
      agreement = 0
      worst = 0
      valid = .true.
      do n = 1, nt
         scale = maxval(initial(n,:))
         if (scale > 0) agreement = max(agreement, maxval(abs(q(n,:)-ref(n,:)))/scale)
         valid = valid .and. all(q(n,:) >= -(1.e-20_RKIND + 1.e-12_RKIND*scale))
         worst = max(worst, relative_mass_residual(m, initial(n,:), q(n,:)))
      end do
      call check(agreement <= 1.e-13_RKIND, trim(name)//' agreement with independent layer budgets')
      call check(valid, trim(name)//' nonnegative to roundoff')
      call check(worst <= 1.e-12_RKIND, trim(name)//' single-call mass conservation')
      call check(all(abs(q(4,:)-initial(4,:)) <= 1.e-20_RKIND + 1.e-12_RKIND*initial(4,:)), trim(name)//' uniform')
      call check(all(q(5,:) == 0), trim(name)//' exact zero')
      perm = initial(nt:1:-1,:)
      call cu_gas_apply(1, dt, m, perm)
      call check(same_bits(perm(nt:1:-1,:), q), trim(name)//' bitwise invariant to species permutation')
      do step = 2, 1000
         call cu_gas_apply(1, dt, m, q)
      end do
      long_run = 0
      do n = 1, nt
         long_run = max(long_run, relative_mass_residual(m, initial(n,:), q(n,:)))
      end do
      call check(long_run <= 1.e-10_RKIND .and. all(q(5,:) == 0), trim(name)//' mass and exact zero after 1000 calls')
      write(*,'(a,a,a,i0,3(a,es10.3))') 'measured GF ',trim(name),', nsub ',nsub,', relative error ',agreement, &
                                          ', residual per call ',worst,', after 1000 calls ',long_run
   end do
   close(u)

   ! Hand plume: face 2 carries 1.125 moist and 1 dry, all of it detraining in layer 2.
   ! The extra face water is a mixing ratio, including condensate.
   flux = 0
   det = 0
   qv = 0.125_RKIND
   nan = ieee_value(0._RKIND, ieee_quiet_nan)
   water = nan
   flux(2,1) = 1.125_RKIND
   det(2,1) = flux(2,1)
   water(2,1) = qv(1)
   call cu_gas_gf_plumes(flux, det, water, qv, mu, du, nd, dd, ok)
   call check(ok .and. mu(2,1) == 1 .and. du(2,1) == 1, 'dry conversion ignores undefined water on unused faces')
   water(2,1) = nan
   call cu_gas_cache_store_gf_column(1, flux, det, water, qv, ok)
   call check(.not.ok .and. .not.cu_gas_active(1), 'NaN on a carrying face rejected')
   water(2,1) = -0.01_RKIND
   call cu_gas_cache_store_gf_column(1, flux, det, water, qv, ok)
   call check(.not.ok, 'negative plume water rejected')
   water(2,1) = 0
   call cu_gas_cache_store_gf_column(1, flux, det, water, qv, ok)
   call check(ok, 'dry plume with zero water accepted')
   det(2,1) = 0
   call cu_gas_cache_store_gf_column(1, flux, det, water, qv, ok)
   call check(.not.ok .and. .not.cu_gas_active(1), 'negative moist entrainment rejected before dry correction')
   call cu_gas_gf_plumes(flux(:,:2), det, water, qv, mu, du, nd, dd, ok)
   call check(.not.ok, 'missing plume rejected')
   call cu_gas_finalize()
   call finish('test_cu_gf_column')

contains

   logical function same_bits(a,b)
      real(RKIND), intent(in) :: a(:,:), b(:,:)
      same_bits = all(transfer(a,[0_I8KIND]) == transfer(b,[0_I8KIND]))
   end function same_bits
end program test_cu_gf_column
