! Model test double for mpas_atmphys_cu_gas (realized-increment proof of the convective leg; never part of a
! production build). check_realized_increment.sh copies it over the production module in a scratch worktree. The
! mode comes from the environment variable CHEMPAS_TEST_CU_GAS at init:
!   source     q(n,k) += dt*S1*n*(1 + 0.5*cos(k)) [kg/kg/s]
!   plume      one updraft of dry mass flux M0 on faces 2-10, rooted in layer 1 and detraining all of it in
!              layer 10, with compensating subsidence (pbl_edmf_column)
!   otherwise  disabled (the production behaviour before a scheme exports plumes)
!check_realized_increment.py predicts the realized increments independently, applying this leg after the PBL
!double's. The double stores no scheme's columns, so its plume census is zero in every mode.
 module mpas_atmphys_cu_gas
 use mpas_kind_types,only: RKIND,StrKIND
 use mpas_derived_types,only: block_type
 use mpas_log,only: mpas_log_write
 use mpas_atmphys_pbl_edmf,only: pbl_edmf_column
 use mpas_atmphys_utilities,only: physics_error_fatal

 implicit none
 private
 public:: cu_gas_init,cu_gas_enabled,cu_gas_active,cu_gas_apply,cu_gas_finalize,cu_gas_begin_step, &
         cu_gas_refresh_time,cu_gas_census
!the rest of the production interface, as no-ops (the double applies its own known operator):
 public:: cu_gas_operator,cu_gas_cache_setup,cu_gas_cache_store_column,cu_gas_cache_refreshed

 integer,parameter:: MODE_OFF = 0, MODE_SOURCE = 1, MODE_PLUME = 2
 real(kind=RKIND),parameter:: S1 = 2.e-13_RKIND           ! [kg/kg/s]
 real(kind=RKIND),parameter:: M0 = 0.05_RKIND             ! [kg m-2 s-1]
 integer,parameter:: plume_top = 10                       ! the plume crosses faces 2..plume_top
 integer,save:: mode = MODE_OFF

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
    case default
       mode = MODE_OFF
 end select
 call mpas_log_write('[transport-test] CU gas test double: mode = '//trim(value)//', nTransport = $i', &
                     intArgs=(/nTransport/))
 end subroutine cu_gas_init

 logical function cu_gas_enabled()
 cu_gas_enabled = mode /= MODE_OFF
 end function cu_gas_enabled

 logical function cu_gas_active(iCell)
 integer,intent(in):: iCell
 cu_gas_active = mode /= MODE_OFF
 end function cu_gas_active

 subroutine cu_gas_apply(iCell,dt,m_d,q)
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
       if(.not.ok) call physics_error_fatal('[transport-test] CU gas test double: plume transport failed')
 end select
 end subroutine cu_gas_apply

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
 end subroutine cu_gas_finalize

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

 subroutine cu_gas_cache_refreshed(time_s,interval_s)
 real(kind=RKIND),intent(in):: time_s,interval_s
 end subroutine cu_gas_cache_refreshed

 end module mpas_atmphys_cu_gas
