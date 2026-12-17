! Model test double for mpas_atmphys_cu_gas (never part of a production build): the realized-increment proof of
! the convective leg (check_realized_increment.sh), and a capture of raw plume exports from a real
! run. build_model.sh --doubles copies it over the production module. The mode comes from the environment variable
! CHEMPAS_TEST_CU_GAS at init:
!   source     q(n,k) += dt*S1*n*(1 + 0.5*cos(k)) [kg/kg/s]
!   plume      one updraft of dry mass flux M0 on faces 2-10, rooted in layer 1 and detraining all of it in
!              layer 10, with compensating subsidence (pbl_edmf_column)
!   capture    enabled but never active (no column is transported). At the refreshes listed in
!              CHEMPAS_TEST_CU_CAPTURE (one-based, comma-separated), each rank appends its exports
!              to cu_capture.NNNN.bin (new Tiedtke, ktype /= 0) or gf_capture.NNNN.bin (Grell-Freitas,
!              all owned columns). NNNN is the MPI rank. A run started again in the same directory,
!              including a restart, replaces the capture and counts its refresh ordinals from 1 again.
!   otherwise  disabled (the production behaviour before a scheme exports plumes)
!check_realized_increment.py predicts the realized increments of source and plume independently, applying this leg
!after the PBL double's. The double stores no operator, so its plume census is zero in every mode.
!The double is not thread-safe: the capture's buffers and counters are module variables updated without
!synchronization, and nothing checks the number of threads. build_model.sh builds it with OPENMP=false.
!
!Capture file: unformatted stream, big-endian (the build's -fconvert). For each listed refresh, a header
!   int32 ordinal, nz, ncolumns;  real64 time (model time of the convection call [s])
!For Grell-Freitas (gf_capture.NNNN.bin), each owned column, including inactive ones:
!   int32 iCell, activity (deep = 1, shallow = 2, both = 3), then real64 arrays as for new Tiedtke below,
!   with flux(3), detrainment(3), water(3), qv, m_d (nz values per field), then p (nz+1).
!For new Tiedtke, each column with ktype /= 0, in the order the driver stored them:
!   int32 iCell (the rank's local cell index), ktype (1 deep, 2 shallow, 3 mid-level);
!   real64 mfu, mfd, detru, detrd, qtu, qtd, qv, m_d (nz values each, k = 1 at the ground), then p (nz+1 values).
!mfu..qv are the arrays the convection driver hands to cu_gas_cache_store_ntiedtke_column: new Tiedtke's exports
!as cu_ntiedtke_driver flips them, and qv_p. From the physics state the scheme received (mpas_atmphys_vars):
!   m_d = rho_p/(1+qv_p)*dz_p [kg m-2]   the dry layer mass; rho_p = zz*rho_zz*(1+qv_p) and dz_p is the zgrid
!                                        spacing, so this is zz*rho_zz*dz, the quantity the transport core gives
!                                        cu_gas_apply (column_dry_mass), up to rounding
!   p   = pres2_hyd_p [Pa]               hydrostatic pressure on the nz+1 interfaces from the ground; the scheme's
!                                        layers, p(k) - p(k+1) = gravity*m_d(k)*(1+qv_p(k))
 module mpas_atmphys_cu_gas
 use,intrinsic:: iso_fortran_env,only: int32,real64
 use mpas_kind_types,only: RKIND,StrKIND
 use mpas_derived_types,only: block_type
 use mpas_pool_routines,only: mpas_pool_get_dimension,mpas_pool_get_config
 use mpas_log,only: mpas_log_write
 use mpas_atmphys_pbl_edmf,only: pbl_edmf_column
 use mpas_atmphys_utilities,only: physics_error_fatal

 implicit none
 private
 public:: cu_gas_init,cu_gas_enabled,cu_gas_active,cu_gas_apply,cu_gas_finalize,cu_gas_begin_step, &
         cu_gas_refresh_time,cu_gas_census
!the routines the physics drivers call (they act only in mode capture):
 public:: cu_gas_cache_store_ntiedtke_column,cu_gas_cache_store_gf_column,cu_gas_cache_refreshed
!no-op stand-ins for three more production routines (the double applies its own known operator); it has no
!cu_gas_capability, cu_gas_ntiedtke_plumes or cu_gas_cache_complete:
 public:: cu_gas_operator,cu_gas_cache_setup,cu_gas_cache_store_column

 integer,parameter:: MODE_OFF = 0, MODE_SOURCE = 1, MODE_PLUME = 2, MODE_CAPTURE = 3
 real(kind=RKIND),parameter:: S1 = 2.e-13_RKIND           ! [kg/kg/s]
 real(kind=RKIND),parameter:: M0 = 0.05_RKIND             ! [kg m-2 s-1]
 integer,parameter:: plume_top = 10                       ! the plume crosses faces 2..plume_top
 integer,save:: mode = MODE_OFF

!capture: the refresh ordinals to write, the refreshes so far, the rank's file, the number of layers, and the
!columns buffered for the current refresh
 integer,dimension(:),allocatable,save:: capture_at
 integer,save:: refreshes = 0
 character(len=StrKIND),save:: capture_file = ''
 integer,save:: nz_capture = 0
 integer,save:: nbuf = 0
 integer(kind=int32),dimension(:,:),allocatable,save:: ibuf   ! (2,nCellsSolve) iCell, ktype
 real(kind=real64),dimension(:,:,:),allocatable,save:: vbuf   ! (nz,8 or 11,nCellsSolve)
 real(kind=real64),dimension(:,:),allocatable,save:: pbuf     ! (nz+1,nCellsSolve) interface pressure

 contains

 subroutine cu_gas_init(block,nTransport)
 type(block_type),intent(in):: block
 integer,intent(in):: nTransport
 character(len=StrKIND):: value
 integer:: status

 value = ''
 call get_environment_variable('CHEMPAS_TEST_CU_GAS',value,status=status)
 select case(trim(value))
    case('source')
       mode = MODE_SOURCE
    case('plume')
       mode = MODE_PLUME
    case('capture')
       mode = MODE_CAPTURE
    case default
       mode = MODE_OFF
 end select
 call mpas_log_write('[transport-test] CU gas test double: mode = '//trim(value)//', nTransport = $i', &
                     intArgs=(/nTransport/))
 if(mode == MODE_CAPTURE) call capture_init(block)
 end subroutine cu_gas_init

 subroutine capture_init(block)
!read the refresh ordinals, size the column buffer, and create the rank's capture file empty.
 type(block_type),intent(in):: block
 character(len=StrKIND):: value
 integer,pointer:: nVertLevels,nCellsSolve
 character(len=StrKIND),pointer:: scheme
 logical:: gf
 integer:: i,n,status,unit

 value = ''
 call get_environment_variable('CHEMPAS_TEST_CU_CAPTURE',value,status=status)
 if(status /= 0 .or. len_trim(value) == 0 .or. verify(trim(value),'0123456789,') /= 0) &
    call physics_error_fatal('[transport-test] CU capture: set CHEMPAS_TEST_CU_CAPTURE to the refresh ordinals '// &
                             'to capture, comma-separated and counted from 1')
 n = 1
 do i = 1, len_trim(value)
    if(value(i:i) == ',') n = n + 1
 enddo
 call capture_free()
 allocate(capture_at(n))
 capture_at(:) = 0
 read(value,*,iostat=status) capture_at
 if(status /= 0 .or. any(capture_at < 1)) &
    call physics_error_fatal('[transport-test] CU capture: CHEMPAS_TEST_CU_CAPTURE = '//trim(value)// &
                             ' is not a list of refresh ordinals counted from 1')

 nullify(nVertLevels,nCellsSolve)
 call mpas_pool_get_dimension(block%dimensions,'nVertLevels',nVertLevels)
 call mpas_pool_get_dimension(block%dimensions,'nCellsSolve',nCellsSolve)
 nz_capture = nVertLevels
 call mpas_pool_get_config(block%configs,'config_convection_scheme',scheme)
 gf = scheme == 'cu_grell_freitas'
 allocate(ibuf(2,nCellsSolve),vbuf(nVertLevels,merge(11,8,gf),nCellsSolve),pbuf(nVertLevels+1,nCellsSolve))
 nbuf = 0
 refreshes = 0

 write(capture_file,'(a,i4.4,a)') merge('gf_capture.','cu_capture.',gf),block%domain%dminfo%my_proc_id,'.bin'
!status='replace': a capture left in this directory by an earlier run, or by the run being restarted, is lost
 open(newunit=unit,file=trim(capture_file),access='stream',form='unformatted',status='replace',action='write', &
      iostat=status)
 if(status == 0) close(unit,iostat=status)
 if(status /= 0) call physics_error_fatal('[transport-test] CU capture: cannot create '//trim(capture_file))
 call mpas_log_write('[transport-test] CU capture: refreshes '//trim(value)//' to '//trim(capture_file))
 end subroutine capture_init

 logical function cu_gas_enabled()
 cu_gas_enabled = mode /= MODE_OFF
 end function cu_gas_enabled

 logical function cu_gas_active(iCell)
 integer,intent(in):: iCell
 cu_gas_active = mode == MODE_SOURCE .or. mode == MODE_PLUME
 end function cu_gas_active

 subroutine cu_gas_apply(iCell,dt,m_d,q,substeps)
 integer,optional,intent(out):: substeps
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in):: dt
 real(kind=RKIND),intent(in),dimension(:):: m_d
 real(kind=RKIND),intent(inout),dimension(:,:):: q
 real(kind=RKIND),dimension(size(m_d)+1,1):: Mu
 real(kind=RKIND),dimension(size(m_d),1):: Eu
 real(kind=RKIND),dimension(size(m_d)+1,0):: Nd
 real(kind=RKIND),dimension(size(m_d),0):: Ed
 logical:: ok
 integer:: k,n,nsub

 if(present(substeps)) substeps = 1
 select case(mode)
    case(MODE_SOURCE)
       do k = 1, size(q,2)
       do n = 1, size(q,1)
          q(n,k) = q(n,k) + dt*S1*n*(1._RKIND + 0.5_RKIND*cos(real(k,RKIND)))
       enddo
       enddo
    case(MODE_PLUME)
       if(size(m_d) <= plume_top) call physics_error_fatal('[transport-test] CU gas test double: the plume '// &
                                                           'needs more than 10 levels')
!entrainment by continuity, Eu(k) = Mu(k+1) - Mu(k) + Du(k) with Du(10) = M0: all of it in layer 1.
       Mu(:,1) = 0._RKIND
       Mu(2:plume_top,1) = M0
       Eu(:,1) = 0._RKIND
       Eu(1,1) = M0
       call pbl_edmf_column(dt,m_d,Mu,Eu,Nd,Ed,q,nsub,ok)
       if(present(substeps)) substeps = nsub
       if(.not.ok) call physics_error_fatal('[transport-test] CU gas test double: plume transport failed')
 end select
 end subroutine cu_gas_apply

 subroutine cu_gas_cache_store_ntiedtke_column(iCell,ktype,mfu,mfd,detru,detrd,qtu,qtd,qv,ok)
!capture: buffer column iCell, raw, when this refresh is listed and the column has convection (ktype /= 0); the
!physics grid has a single j row. Every other mode stores nothing. ok is always true.
 use mpas_atmphys_vars,only: rho_p,qv_p,dz_p,pres2_hyd_p,jts,kts,kte
 integer,intent(in):: iCell,ktype
 real(kind=RKIND),intent(in),dimension(:):: mfu,mfd,detru,detrd,qtu,qtd,qv
 logical,intent(out):: ok
 integer:: n

 ok = .true.
 if(mode /= MODE_CAPTURE .or. ktype == 0) return
 if(.not.any(capture_at == refreshes+1)) return
 if(size(mfu) /= nz_capture .or. kte-kts+1 /= nz_capture) &
    call physics_error_fatal('[transport-test] CU capture: a column does not have nVertLevels layers')
 if(nbuf >= size(ibuf,2)) &
    call physics_error_fatal('[transport-test] CU capture: more columns stored than the rank owns in one refresh')

 n = nbuf + 1
 nbuf = n
 ibuf(1,n) = int(iCell,int32)
 ibuf(2,n) = int(ktype,int32)
 vbuf(:,1,n) = real(mfu,real64)
 vbuf(:,2,n) = real(mfd,real64)
 vbuf(:,3,n) = real(detru,real64)
 vbuf(:,4,n) = real(detrd,real64)
 vbuf(:,5,n) = real(qtu,real64)
 vbuf(:,6,n) = real(qtd,real64)
 vbuf(:,7,n) = real(qv,real64)
 vbuf(:,8,n) = real(rho_p(iCell,kts:kte,jts)/(1._RKIND+qv_p(iCell,kts:kte,jts))*dz_p(iCell,kts:kte,jts),real64)
 pbuf(:,n)   = real(pres2_hyd_p(iCell,kts:kte+1,jts),real64)
 end subroutine cu_gas_cache_store_ntiedtke_column

 subroutine cu_gas_cache_store_gf_column(iCell,flux,detrainment,water,qv,ok)
 use mpas_atmphys_vars,only: rho_p,dz_p,pres2_hyd_p,jts,kts,kte
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in):: flux(:,:),detrainment(:,:),water(:,:),qv(:)
 logical,intent(out):: ok
 integer:: n

 ok = .true.
 if(mode /= MODE_CAPTURE) return
 if(.not.any(capture_at == refreshes+1)) return
 n = nbuf + 1
 if(n > size(ibuf,2) .or. size(vbuf,2) /= 11 .or. size(qv) /= nz_capture) &
    call physics_error_fatal('[transport-test] invalid Grell-Freitas capture dimensions')
 nbuf = n
 ibuf(1,n) = iCell
 ibuf(2,n) = merge(1,0,any(flux(:,1) > 0)) + merge(2,0,any(flux(:,2) > 0))
 vbuf(:,1:3,n) = flux
 vbuf(:,4:6,n) = detrainment
 vbuf(:,7:9,n) = water
 vbuf(:,10,n) = qv
 vbuf(:,11,n) = rho_p(iCell,kts:kte,jts)/(1._RKIND+qv)*dz_p(iCell,kts:kte,jts)
 pbuf(:,n) = pres2_hyd_p(iCell,kts:kte+1,jts)
 end subroutine cu_gas_cache_store_gf_column

 subroutine cu_gas_cache_refreshed(time_s,interval_s)
!capture: count this refresh and, when it is listed, append its header and buffered columns to the rank's file.
 real(kind=RKIND),intent(in):: time_s,interval_s
 integer:: n,status,unit

 if(mode /= MODE_CAPTURE) return
 refreshes = refreshes + 1
 if(.not.any(capture_at == refreshes)) return

 open(newunit=unit,file=trim(capture_file),access='stream',form='unformatted',status='old',position='append', &
      action='write',iostat=status)
 if(status == 0) write(unit,iostat=status) int(refreshes,int32),int(nz_capture,int32),int(nbuf,int32), &
                                           real(time_s,real64)
 do n = 1, nbuf
    if(status /= 0) exit
    write(unit,iostat=status) ibuf(:,n),vbuf(:,:,n),pbuf(:,n)
 enddo
 if(status == 0) close(unit,iostat=status)
 if(status /= 0) call physics_error_fatal('[transport-test] CU capture: cannot append to '//trim(capture_file))
 call mpas_log_write('[transport-test] CU capture: refresh $i at t = $r s, $i columns to '//trim(capture_file), &
                     intArgs=(/refreshes,nbuf/),realArgs=(/time_s/))
 nbuf = 0
 end subroutine cu_gas_cache_refreshed

 subroutine cu_gas_begin_step(dt)
 real(kind=RKIND),intent(in):: dt
 end subroutine cu_gas_begin_step

 real(kind=RKIND) function cu_gas_refresh_time()
 cu_gas_refresh_time = -1._RKIND
 end function cu_gas_refresh_time

 subroutine cu_gas_census(counts)
 integer,intent(out),dimension(5):: counts
 counts(:) = 0
 end subroutine cu_gas_census

 subroutine cu_gas_finalize
 mode = MODE_OFF
 call capture_free()
 end subroutine cu_gas_finalize

 subroutine capture_free
 if(allocated(capture_at)) deallocate(capture_at)
 if(allocated(ibuf)) deallocate(ibuf)
 if(allocated(vbuf)) deallocate(vbuf)
 if(allocated(pbuf)) deallocate(pbuf)
 refreshes  = 0
 nz_capture = 0
 nbuf       = 0
 end subroutine capture_free

 pure subroutine cu_gas_operator(Mu,Du,Nd,Dd,Eu,Ed,ok)
 real(kind=RKIND),intent(in),dimension(:,:):: Mu,Du,Nd,Dd
 real(kind=RKIND),intent(out),dimension(:,:):: Eu,Ed
 logical,intent(out):: ok
 Eu(:,:) = 0._RKIND
 Ed(:,:) = 0._RKIND
 ok = .true.
 end subroutine cu_gas_operator

 subroutine cu_gas_cache_setup(nlevels,ncells,nup,ndown)
 integer,intent(in):: nlevels,ncells,nup,ndown
 end subroutine cu_gas_cache_setup

 subroutine cu_gas_cache_store_column(iCell,Mu,Du,Nd,Dd,ok)
 integer,intent(in):: iCell
 real(kind=RKIND),intent(in),dimension(:,:):: Mu,Du,Nd,Dd
 logical,intent(out):: ok
 ok = .true.
 end subroutine cu_gas_cache_store_column

 end module mpas_atmphys_cu_gas
