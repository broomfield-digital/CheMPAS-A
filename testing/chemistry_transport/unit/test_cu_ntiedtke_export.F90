! New Tiedtke's final plumes, exported by the MMM-physics patch from cu_ntiedtke_run and handed out by the MPAS
! wrapper (physics_wrf/module_cu_ntiedtke.F), on four columns (ntiedtke_column.F90): deep with a downdraft,
! shallow, inactive and mid-level. In the scheme, jk counts from the top; pmfu(jk) >= 0 and pmfd(jk) <= 0 are on
! the top face of layer jk, pmfu_detr(jk) is in layer jk and pmfd_detr(jk) in layer jk-1.
!   - The exports are passive: with and without them, cu_ntiedtke_run's own outputs, and the wrapper's
!     tendencies and precipitation, are bitwise equal (the wrapper also with unallocated export arrays).
!   - The columns give the four convection types (kctype 1, 2, 0, 3), deep with a downdraft and shallow
!     without, so each type is exercised. The inactive column exports exact zeros (fluxes, detrainment and
!     entrainment; its plume humidities are the environment's), and pmfd_detr(1) is zero in every column.
!   - In each active column: pmfu >= 0, pmfd <= 0, both zero at jk = 1, pmfu(klev) > 0 (the updraft reaches the
!     lowest face), pmfu_detr(kctop-1) = pmfu(kctop) (what leaves layer kctop detrains in the layer above), and
!     entrainment from continuity is not below -1e-12 times the column's largest flux for either plume:
!       updraft, layer jk:   pmfu(jk) - pmfu(jk+1) + pmfu_detr(jk), with pmfu(klev+1) = 0;
!       downdraft, layer jk: N(jk+1) - N(jk) + D, N = -pmfd, N(klev+1) = 0, D = pmfd_detr(jk+1) for jk < klev
!                            and N(klev) in the lowest layer.
!   - Plume total water lies in [0, 0.05] on faces with flux: pqu+plu where pmfu > 0, pqd where pmfd < 0.
!   - The scheme never sets the updraft's water at jk = klev in a column that is not convective when cuascn starts,
!     so the mid-level column exports pqu+plu = 0 there under pmfu > 0, and the deep and shallow columns, convective
!     from the lowest level, export it positive.
!   - The wrapper's arrays at MPAS layer k are the direct exports at jk = kte+kts-k (bitwise), qtu_gas is
!     pqu+plu and qtd_gas is pqd.
!   - The wrapper given six of the seven exports returns an error (errflg /= 0, with a message).
!   - cu_gas_ntiedtke_plumes turns each active column's exports, with the column's vapor mixing ratio, into a
!     dry operator that cu_gas_operator accepts, with no layer closed (nclosed = 0); the inactive column gives
!     a zero operator.
! The columns are found by their expected type, so the checks on one type do not depend on the columns' order.
program test_cu_ntiedtke_export

   use mpas_kind_types, only: RKIND, I8KIND
   use unit_assert, only: check, finish
   use ntiedtke_column, only: nz, kme, ncol, column_name, sentinel, column_set, wrapper_output, direct_output, &
                              make_columns, run_wrapper, run_direct
   use mpas_atmphys_cu_gas, only: cu_gas_ntiedtke_plumes, cu_gas_operator

   implicit none

   integer, parameter :: expected_type(ncol) = [1, 2, 0, 3]
   type(column_set) :: set
   type(wrapper_output) :: wout(3), wpart
   type(direct_output) :: dout(2)
   integer, dimension(:,:), allocatable :: ktype_gas, ktype_none, ktype_part
   real(RKIND), dimension(:,:,:), allocatable :: mfu_gas, mfd_gas, detru_gas, detrd_gas, qtu_gas, qtd_gas
   real(RKIND), dimension(:,:,:), allocatable :: mfu_none, mfd_none, detru_none, detrd_none, qtu_none, qtd_none
   real(RKIND), dimension(:,:,:), allocatable :: mfu_part, mfd_part, detru_part, detrd_part, qtu_part, qtd_part
   logical, dimension(ncol) :: ldcum, lddraf
   integer, dimension(ncol) :: kctype, kcbot, kctop, kdtop
   real(RKIND), dimension(ncol,nz) :: pmfu, pmfd, udet, ddet, uent, dent, pqu, plu, pqd
   real(RKIND) :: eu(nz), ed(nz), n(nz+1), fmax
   real(RKIND) :: Mu1(nz+1,1), Du1(nz,1), Nd1(nz+1,1), Dd1(nz,1), Eu1(nz,1), Ed1(nz,1)
   logical :: ok_plumes, ok_operator
   integer :: nclosed
   character(len=8) :: name
   integer :: i, jk, ideep, ishallow, inone, imid

   ideep = findloc(expected_type, 1, dim=1)
   ishallow = findloc(expected_type, 2, dim=1)
   inone = findloc(expected_type, 0, dim=1)
   imid = findloc(expected_type, 3, dim=1)
   call make_columns(set)

   ! the wrapper without the exports, with them, and with unallocated arrays for them
   call run_wrapper(set, wout(1))
   allocate(ktype_gas(ncol,1), mfu_gas(ncol,kme,1), mfd_gas(ncol,kme,1), detru_gas(ncol,kme,1), &
            detrd_gas(ncol,kme,1), qtu_gas(ncol,kme,1), qtd_gas(ncol,kme,1))
   ktype_gas = -1
   mfu_gas = sentinel
   mfd_gas = sentinel
   detru_gas = sentinel
   detrd_gas = sentinel
   qtu_gas = sentinel
   qtd_gas = sentinel
   call run_wrapper(set, wout(2), ktype_gas, mfu_gas, mfd_gas, detru_gas, detrd_gas, qtu_gas, qtd_gas)
   call run_wrapper(set, wout(3), ktype_none, mfu_none, mfd_none, detru_none, detrd_none, qtu_none, qtd_none)
   ! cu_ntiedtke_run directly, without and with every export
   call run_direct(set, dout(1))
   call run_direct(set, dout(2), ldcum, lddraf, kctype, kcbot, kctop, kdtop, pmfu, pmfd, udet, ddet, uent, dent, &
                   pqu, plu, pqd)
   call check(all(wout(:)%errflg == 0) .and. all(dout(:)%errflg == 0), 'wrapper and direct calls succeed')
   ! six of the seven exports (qtd_gas not allocated, so absent): the wrapper reports an error
   allocate(ktype_part(ncol,1), mfu_part(ncol,kme,1), mfd_part(ncol,kme,1), detru_part(ncol,kme,1), &
            detrd_part(ncol,kme,1), qtu_part(ncol,kme,1))
   call run_wrapper(set, wpart, ktype_part, mfu_part, mfd_part, detru_part, detrd_part, qtu_part, qtd_part)
   write(*,'(a,i0,a,a)') 'wrapper with six of the seven exports: errflg ', wpart%errflg, ', errmsg: ', &
      trim(wpart%errmsg)
   call check(wpart%errflg /= 0 .and. len_trim(wpart%errmsg) > 0, &
              'wrapper with six of the seven exports: errflg /= 0 and an error message')

   call check(same_direct(dout(2), dout(1)), &
              'cu_ntiedtke_run with the exports: its own outputs are unchanged (bitwise)')
   call check(same_wrapper(wout(2), wout(1)), &
              'wrapper with the exports: tendencies and precipitation are unchanged (bitwise)')
   call check(same_wrapper(wout(3), wout(1)), &
              'wrapper with unallocated export arrays: tendencies and precipitation are unchanged (bitwise)')
   call check(any(wout(1)%raincv(:,1) > 0.0_RKIND) .and. any(wout(1)%rthcuten /= 0.0_RKIND .and. &
              wout(1)%rthcuten /= sentinel), 'the scheme rains and heats (the comparison is not vacuous)')

   do i = 1, ncol
      write(*,'(a,a8,a,i2,a,l2,a,l2,3(a,i3))') 'column ', column_name(i), ': kctype', kctype(i), ' ldcum', &
         ldcum(i), ' lddraf', lddraf(i), ' kcbot', kcbot(i), ' kctop', kctop(i), ' kdtop', kdtop(i)
   end do
   call check(kctype(ideep) == 1 .and. ldcum(ideep) .and. lddraf(ideep), 'deep column: kctype = 1, with a downdraft')
   call check(kctype(ishallow) == 2 .and. ldcum(ishallow) .and. .not. lddraf(ishallow), &
              'shallow column: kctype = 2, no downdraft')
   call check(kctype(inone) == 0 .and. .not. ldcum(inone) .and. .not. lddraf(inone), 'inactive column: kctype = 0')
   call check(kctype(imid) == 3 .and. ldcum(imid), 'mid-level column: kctype = 3')

   call check(all(pmfu(inone,:) == 0.0_RKIND) .and. all(pmfd(inone,:) == 0.0_RKIND) .and. &
              all(udet(inone,:) == 0.0_RKIND) .and. all(ddet(inone,:) == 0.0_RKIND) .and. &
              all(uent(inone,:) == 0.0_RKIND) .and. all(dent(inone,:) == 0.0_RKIND), &
              'inactive column: the scheme exports exact zeros')
   call check(ktype_gas(inone,1) == 0 .and. all(mfu_gas(inone,1:nz,1) == 0.0_RKIND) .and. &
              all(mfd_gas(inone,1:nz,1) == 0.0_RKIND) .and. all(detru_gas(inone,1:nz,1) == 0.0_RKIND) .and. &
              all(detrd_gas(inone,1:nz,1) == 0.0_RKIND), 'inactive column: the wrapper exports exact zeros')
   call check(all(ddet(:,1) == 0.0_RKIND), 'every column: pmfd_detr is zero at jk = 1')

   do i = 1, ncol
      if (expected_type(i) == 0) cycle
      name = column_name(i)
      call check(all(pmfu(i,:) >= 0.0_RKIND) .and. all(pmfd(i,:) <= 0.0_RKIND) .and. pmfu(i,1) == 0.0_RKIND &
                 .and. pmfd(i,1) == 0.0_RKIND, trim(name)//': pmfu >= 0, pmfd <= 0, both zero at jk = 1')
      call check(pmfu(i,nz) > 0.0_RKIND, trim(name)//': pmfu > 0 on the top face of the lowest layer')
      call check(kctop(i) >= 2 .and. kctop(i) <= nz, trim(name)//': 2 <= kctop <= klev')
      if (kctop(i) >= 2 .and. kctop(i) <= nz) then
         write(*,'(a,a,2es12.4)') trim(name), ': pmfu(kctop), pmfu_detr(kctop-1) =', pmfu(i,kctop(i)), &
            udet(i,kctop(i)-1)
         call check(pmfu(i,kctop(i)) > 0.0_RKIND .and. udet(i,kctop(i)-1) == pmfu(i,kctop(i)), &
                    trim(name)//': pmfu_detr(kctop-1) == pmfu(kctop) > 0')
      end if
      ! entrainment from continuity, layer jk
      do jk = 1, nz
         eu(jk) = pmfu(i,jk) + udet(i,jk)
         if (jk < nz) eu(jk) = eu(jk) - pmfu(i,jk+1)
      end do
      n(1:nz) = -pmfd(i,:)
      n(nz+1) = 0.0_RKIND
      do jk = 1, nz - 1
         ed(jk) = n(jk+1) - n(jk) + ddet(i,jk+1)
      end do
      ed(nz) = n(nz+1) - n(nz) + n(nz)
      fmax = max(maxval(pmfu(i,:)), maxval(n))
      write(*,'(a,a,3es12.4)') trim(name), ': largest flux, least updraft and downdraft entrainment =', fmax, &
         minval(eu), minval(ed)
      call check(minval(eu) >= -1.0e-12_RKIND*fmax .and. minval(ed) >= -1.0e-12_RKIND*fmax, &
                 trim(name)//': entrainment from continuity >= -1e-12 * largest flux, both plumes')
      call check(all(pqu(i,:) + plu(i,:) >= 0.0_RKIND .and. pqu(i,:) + plu(i,:) <= 0.05_RKIND .or. &
                     pmfu(i,:) <= 0.0_RKIND) .and. &
                 all(pqd(i,:) >= 0.0_RKIND .and. pqd(i,:) <= 0.05_RKIND .or. pmfd(i,:) >= 0.0_RKIND), &
                 trim(name)//': 0 <= pqu+plu <= 0.05 and 0 <= pqd <= 0.05 on faces with flux')
   end do
   call check(any(pmfd(ideep,:) < 0.0_RKIND) .and. all(pmfd(ishallow,:) == 0.0_RKIND), &
              'the downdraft flux is nonzero in the deep column and zero in the shallow one')
   ! the adapter gives a face with flux and zero plume water the environment's dry fraction: this is where the
   ! scheme leaves one
   do i = 1, ncol
      if (expected_type(i) == 0) cycle
      write(*,'(a,a,2es12.4)') trim(column_name(i)), ': pmfu, pqu+plu at jk = klev =', pmfu(i,nz), &
         pqu(i,nz) + plu(i,nz)
   end do
   call check(pmfu(imid,nz) > 0.0_RKIND .and. pqu(imid,nz) + plu(imid,nz) == 0.0_RKIND, &
              'mid-level column: pqu+plu = 0 with pmfu > 0 at jk = klev')
   call check(all(pmfu([ideep, ishallow],nz) > 0.0_RKIND) .and. &
              all(pqu([ideep, ishallow],nz) + plu([ideep, ishallow],nz) > 0.0_RKIND), &
              'deep and shallow columns: pqu+plu > 0 with pmfu > 0 at jk = klev')

   ! wrapper index k = kts..kte holds the scheme's jk = kte+kts-k (kts = 1, kte = nz)
   call check(all(ktype_gas(:,1) == kctype), 'ktype_gas is the scheme''s kctype')
   call check(bits(mfu_gas(:,1:nz,1), pmfu(:,nz:1:-1)) .and. bits(mfd_gas(:,1:nz,1), pmfd(:,nz:1:-1)), &
              'mfu_gas(k) and mfd_gas(k) are pmfu and pmfd at jk = kte+kts-k (bitwise)')
   call check(bits(detru_gas(:,1:nz,1), udet(:,nz:1:-1)) .and. bits(detrd_gas(:,1:nz,1), ddet(:,nz:1:-1)), &
              'detru_gas(k) and detrd_gas(k) are pmfu_detr and pmfd_detr at jk = kte+kts-k (bitwise)')
   call check(bits(qtu_gas(:,1:nz,1), pqu(:,nz:1:-1) + plu(:,nz:1:-1)) .and. &
              bits(qtd_gas(:,1:nz,1), pqd(:,nz:1:-1)), &
              'qtu_gas(k) and qtd_gas(k) are pqu+plu and pqd at jk = kte+kts-k (bitwise)')

   ! the wrapper's exports as a dry operator, then its entrainment. Printed for the active columns, over the
   ! column's largest moist flux: the least entrainment by continuity before cu_gas_operator zeroes roundoff
   ! (least_entrainment).
   do i = 1, ncol
      name = column_name(i)
      call cu_gas_ntiedtke_plumes(mfu_gas(i,1:nz,1), mfd_gas(i,1:nz,1), detru_gas(i,1:nz,1), detrd_gas(i,1:nz,1), &
                                  qtu_gas(i,1:nz,1), qtd_gas(i,1:nz,1), set%qv(i,1:nz,1), Mu1, Du1, Nd1, Dd1, &
                                  nclosed, ok_plumes)
      call cu_gas_operator(Mu1, Du1, Nd1, Dd1, Eu1, Ed1, ok_operator)
      if (expected_type(i) == 0) then
         call check(ok_plumes .and. nclosed == 0 .and. ok_operator .and. all(Mu1 == 0.0_RKIND) .and. &
                    all(Du1 == 0.0_RKIND) .and. all(Nd1 == 0.0_RKIND) .and. all(Dd1 == 0.0_RKIND) .and. &
                    all(Eu1 == 0.0_RKIND) .and. all(Ed1 == 0.0_RKIND), &
                    trim(name)//': cu_gas_ntiedtke_plumes gives a zero operator')
         cycle
      end if
      fmax = max(maxval(mfu_gas(i,1:nz,1)), maxval(-mfd_gas(i,1:nz,1)))
      write(*,'(a,a,i3,a,2es11.3)') trim(name), ': nclosed', nclosed, ', least_entrainment Eu Ed', &
         minval(Mu1(2:nz+1,1) - Mu1(1:nz,1) + Du1(:,1))/fmax, minval(Nd1(1:nz,1) - Nd1(2:nz+1,1) + Dd1(:,1))/fmax
      call check(ok_plumes .and. ok_operator .and. nclosed == 0 .and. any(Mu1 > 0.0_RKIND) .and. &
                 (any(Nd1 > 0.0_RKIND) .eqv. any(mfd_gas(i,1:nz,1) < 0.0_RKIND)), &
                 trim(name)//': cu_gas_ntiedtke_plumes and cu_gas_operator accept it, nclosed = 0')
   end do

   call finish('test_cu_ntiedtke_export')

contains

   logical function same_direct(a, b)
      type(direct_output), intent(in) :: a, b
      same_direct = bits(a%pu, b%pu) .and. bits(a%pv, b%pv) .and. bits(a%pt, b%pt) .and. bits(a%pqv, b%pqv) &
                    .and. bits(a%pqc, b%pqc) .and. bits(a%pqi, b%pqi) .and. bits(a%zprecc, b%zprecc)
   end function same_direct

   logical function same_wrapper(a, b)
      type(wrapper_output), intent(in) :: a, b
      same_wrapper = bits(a%raincv, b%raincv) .and. bits(a%pratec, b%pratec) .and. &
                     bits(a%rthcuten, b%rthcuten) .and. bits(a%rqvcuten, b%rqvcuten) .and. &
                     bits(a%rqccuten, b%rqccuten) .and. bits(a%rqicuten, b%rqicuten) .and. &
                     bits(a%rucuten, b%rucuten) .and. bits(a%rvcuten, b%rvcuten) .and. &
                     all(a%cu_act_flag .eqv. b%cu_act_flag)
   end function same_wrapper

   logical function bits(a, b)
      ! bitwise equality of two real arrays of one shape
      real(RKIND), intent(in) :: a(..), b(..)
      real(RKIND), allocatable :: x(:), y(:)
      call flat(a, x)
      call flat(b, y)
      bits = size(x) == size(y)
      if (bits) bits = all(transfer(x, [0_I8KIND]) == transfer(y, [0_I8KIND]))
   end function bits

   subroutine flat(a, x)
      real(RKIND), intent(in) :: a(..)
      real(RKIND), allocatable, intent(out) :: x(:)
      select rank (a)
      rank (1)
         x = a
      rank (2)
         x = reshape(a, [size(a)])
      rank (3)
         x = reshape(a, [size(a)])
      rank default
         error stop 'flat: unexpected rank'
      end select
   end subroutine flat

end program test_cu_ntiedtke_export
