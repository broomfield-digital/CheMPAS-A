! Exercise the same optional argument and tile bounds used by driver_convection.
program test_cu_gf_export
   use mpas_kind_types, only: RKIND
   use unit_assert, only: check, finish
   use ntiedtke_column, only: column_set, make_columns, nz, kme, ncol
   use module_cu_gf, only: cu_grell_freitas, gf_gas_level, gf_deep, gf_shallow, gf_down, gf_export_up, gf_empty, neg_check
   use mpas_atmphys_cu_gas, only: cu_gas_cache_setup, cu_gas_cache_store_gf_column, cu_gas_active, &
                                  cu_gas_cache_refreshed, cu_gas_census, cu_gas_finalize
   implicit none

   type(column_set) :: met
   type(gf_gas_level), allocatable :: gas(:,:,:,:)
   real(RKIND) :: tend(ncol,kme,1,4), plain(ncol,kme,1,4), diag(ncol,1,6), baseline(ncol,1,6)
   logical :: ok, deep(ncol), shallow(ncol)
   integer :: i, counts(5)

   call make_columns(met)
   call run(plain, baseline)
   allocate(gas(nz,3,ncol,1))
   gas = gf_gas_level(-1.,-1.,-1.)
   call run(tend, diag)
   call check(all(plain == tend) .and. all(baseline == diag), 'passive export preserves tendencies and diagnostics')
   call check(all(gas%flux >= 0.) .and. all(gas%detrainment >= 0.), 'all exports initialized and nonnegative')
   call check(all(gas(1,:,:,:)%flux == 0.), 'ground face closed')
   call cu_gas_cache_setup(nz,ncol,2,1)
   do i = 1,ncol
      deep(i) = any(gas(:,gf_deep,i,1)%flux > 0.)
      shallow(i) = any(gas(:,gf_shallow,i,1)%flux > 0.)
      call check(deep(i) .eqv. (diag(i,1,3) > 0.), 'deep flux follows final cuten mask')
      call check(shallow(i) .eqv. (diag(i,1,6) > 0.), 'shallow flux follows final xmb_shallow')
      call check(gas(1,gf_down,i,1)%detrainment == gas(2,gf_down,i,1)%flux, 'downdraft ends in layer 1')
      call cu_gas_cache_store_gf_column(i,gas(:,:,i,1)%flux,gas(:,:,i,1)%detrainment,gas(:,:,i,1)%water, &
                                       met%qv(i,1:nz,1),ok)
      call check(ok .and. (cu_gas_active(i) .eqv. (deep(i) .or. shallow(i))), 'valid gas operator and mask')
   end do
   call check(any(deep) .and. any(gas(:,gf_down,:,:)%flux > 0.), 'deep convection with a downdraft')
   call check(any(shallow), 'shallow convection')
   call check(any(.not. (deep .or. shallow)), 'inactive column')
   call cu_gas_cache_refreshed(0._RKIND,720._RKIND)
   call cu_gas_census(counts)
   call check(all(counts == [ncol,count(deep),count(shallow),0,0]), 'census follows active plumes')
   call cu_gas_finalize()
   call test_faces()
   call test_limiters()
   call finish('test_cu_gf_export')

contains

   subroutine run(ten, d)
      real(RKIND), intent(out) :: ten(ncol,kme,1,4), d(ncol,1,6)
      real(RKIND) :: zero(ncol,kme,1), surface(ncol,1), sunlight(ncol,1)
      integer :: kpbl(ncol,1), k22(ncol,1), kbcon(ncol,1), ktop(ncol,1), c, top

      zero = 0.
      ten = 0.
      d = 0.
      surface = 0.
      sunlight = 400.
      kpbl = 8
      call cu_grell_freitas(itimestep=2,dt=720.,dxcell=met%dx,areacell=met%dx**2, &
           u=met%u,v=met%v,t=met%t,w=met%w,q=met%qv,p=met%p,pi=met%exner,rho=met%rho, &
           dz8w=met%dz,p8w=met%pint,xland=met%xland,ht=surface,hfx=met%hfx,qfx=met%qfx,gsw=sunlight, &
           rqvften=zero,rthften=zero,rthblten=met%thften,rqvblten=met%qvften,rthraten=zero,kpbl=kpbl, &
           xlv=2.5e6,cp=1004.5,g=9.80616,r_v=461.6,ichoice_deep=0,ichoice_shallow=8,ishallow_g3=1, &
           htop=d(:,:,1),hbot=d(:,:,2),raincv=d(:,:,3),pratec=d(:,:,4),xmb_total=d(:,:,5),xmb_shallow=d(:,:,6), &
           k22_shallow=k22,kbcon_shallow=kbcon,ktop_shallow=ktop,rthcuten=ten(:,:,:,1),rqvcuten=ten(:,:,:,2), &
           rqccuten=ten(:,:,:,3),rqicuten=ten(:,:,:,4),ims=1,ime=ncol,jms=1,jme=1,kms=1,kme=kme, &
           ids=1,ide=ncol+1,jds=1,jde=2,kds=1,kde=kme,its=1,ite=ncol,jts=1,jte=1,kts=1,kte=nz,gas=gas)
      if (.not. allocated(gas)) return
      do c = 1, ncol
         if (d(c,1,6) <= 0) cycle
         top = ktop(c,1)
         call check(gas(top,gf_shallow,c,1)%flux > 0 .and. &
                    gas(top,gf_shallow,c,1)%detrainment == gas(top,gf_shallow,c,1)%flux .and. &
                    all(gas(top+1:,gf_shallow,c,1)%flux == 0), 'shallow discharge at the diagnosed cloud top')
      end do
   end subroutine run

   subroutine test_faces()
      type(gf_gas_level) :: plume(5)
      plume = gf_empty
      call gf_export_up(plume,4,0.25_RKIND,[0.1,0.5,1.,0.75,0.], &
                        [0.,0.125,0.25,0.125,0.],[0.013,0.012,0.010,0.008,0.])
      call check(all(plume%flux == [0.,0.125,0.25,0.1875,0.]), 'cup level k is the lower face of layer k')
      call check(all(plume%detrainment == [0.,0.03125,0.0625,0.1875,0.]), 'scale detrainment and discharge at top')
      call check(all(plume%water == [0.,0.012,0.010,0.008,0.]), 'unscaled water on the corresponding faces')
   end subroutine test_faces

   subroutine test_limiters()
      real(RKIND) :: heat(1,2), humidity(1,2), moisture(1,2), condensate(1,2), subq(1,2), subt(1,2), rain(1), scale(1)
      heat = 1200.04_RKIND/86400
      humidity = 0.001_RKIND + 1.e-10_RKIND
      moisture = -0.004_RKIND
      condensate = 0.
      subq = 0.
      subt = 0.
      rain = 1.
      call neg_check(1,subt,subq,1.,humidity,moisture,heat,condensate,rain,1,1,1,2,1,2,scale)
      call check(abs(scale(1)-0.25_RKIND) < 1.e-14_RKIND .and. rain(1) == scale(1), &
                 'the deep flux scale includes the heating and moisture limits')
   end subroutine test_limiters
end program test_cu_gf_export
