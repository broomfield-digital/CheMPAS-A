! Four synthetic columns for the new Tiedtke unit tests, in the MPAS orientation (k = 1 at the ground): 55
! layers with interfaces at 30000*((k-1)/55)**1.7 m, surface pressure 1010 hPa, hydrostatic with the virtual
! temperature T*(1+0.608*qv), vapour from a relative humidity over water, u = 5 m/s, v = 0, no condensate, and
! below 1500 m the tendencies qvften = 5e-8 kg/kg/s and thften = 2e-5 K/s. Columns 1 to 4 are meant to give
! deep convection with a downdraft, shallow convection, no convection and mid-level convection. They run
! through the MPAS wrapper cu_ntiedtke_driver (physics_wrf/module_cu_ntiedtke.F), or through
! cu_ntiedtke_pre_run and cu_ntiedtke_run directly, as the wrapper calls them: dt = 720 s, stepcu = 1,
! dx = 120 km, and itimestep = 0, since at itimestep = 1 the wrapper zeroes the tendencies.
module ntiedtke_column

   use mpas_kind_types, only: RKIND
   use cu_ntiedtke, only: cu_ntiedtke_init, cu_ntiedtke_run
   use cu_ntiedtke_pre, only: cu_ntiedtke_pre_run
   use module_cu_ntiedtke, only: cu_ntiedtke_driver

   implicit none
   private
   public :: nz, kme, ncol, column_name, sentinel, column_set, wrapper_output, direct_output, make_columns, &
             run_wrapper, run_direct

   integer, parameter :: nz = 55, kme = nz + 1, ncol = 4
   character(len=*), parameter :: column_name(ncol) = [character(len=8) :: 'deep', 'shallow', 'inactive', &
                                                       'midlevel']
   real(RKIND), parameter :: g = 9.80616_RKIND, rd = 287.0_RKIND, rv = 461.6_RKIND, cp = 7.0_RKIND*rd/2.0_RKIND
   real(RKIND), parameter :: xlv = 2.5e6_RKIND, xls = 2.85e6_RKIND, xlf = 3.5e5_RKIND
   real(RKIND), parameter :: p0 = 1.0e5_RKIND, psfc = 101000.0_RKIND, dt = 720.0_RKIND, dx = 120000.0_RKIND
   real(RKIND), parameter :: sentinel = -7.0_RKIND

   ! wrapper inputs, (ims:ime,kms:kme,jms:jme) = (1:ncol,1:kme,1:1)
   type column_set
      real(RKIND), dimension(ncol,kme,1) :: dz, p, pint, exner, rho, t, qv, qc, qi, u, v, w, qvften, thften
      real(RKIND), dimension(ncol,1) :: qfx, hfx, xland, dx
   end type column_set

   type wrapper_output
      real(RKIND), dimension(ncol,1) :: raincv, pratec
      real(RKIND), dimension(ncol,kme,1) :: rthcuten, rqvcuten, rqccuten, rqicuten, rucuten, rvcuten
      logical, dimension(ncol,1) :: cu_act_flag
      integer :: errflg
      character(len=256) :: errmsg
   end type wrapper_output

   ! cu_ntiedtke_run's own outputs, in the scheme's orientation (jk = 1 at the top)
   type direct_output
      real(RKIND), dimension(ncol,nz) :: pu, pv, pt, pqv, pqc, pqi
      real(RKIND), dimension(ncol) :: zprecc
      integer :: errflg
   end type direct_output

contains

   subroutine make_columns(set)
      type(column_set), intent(out) :: set
      real(RKIND) :: zi(kme), zl(nz), pi, z, rh, es, p1, tv
      integer :: i, k

      pi = acos(-1.0_RKIND)
      do k = 1, kme
         zi(k) = 30000.0_RKIND*(real(k-1, RKIND)/real(nz, RKIND))**1.7_RKIND
      end do
      do k = 1, nz
         zl(k) = 0.5_RKIND*(zi(k) + zi(k+1))
      end do

      set%qc = 0.0_RKIND
      set%qi = 0.0_RKIND
      set%u = 5.0_RKIND
      set%v = 0.0_RKIND
      set%qvften = 0.0_RKIND
      set%thften = 0.0_RKIND
      set%dx = dx
      do i = 1, ncol
         set%pint(i,1,1) = psfc
         do k = 1, nz
            z = zl(k)
            select case (i)
            case (1)
               set%t(i,k,1) = max(300.0_RKIND - 6.8e-3_RKIND*z, 195.0_RKIND)
               rh = 0.90_RKIND
               if (z > 1000.0_RKIND) rh = max(0.80_RKIND - 0.35_RKIND*(z - 1000.0_RKIND)/12000.0_RKIND, 0.1_RKIND)
            case (2)
               set%t(i,k,1) = max(295.0_RKIND - 9.0e-3_RKIND*min(z, 1500.0_RKIND) &
                                  + 4.0_RKIND*min(max((z - 1500.0_RKIND)/300.0_RKIND, 0.0_RKIND), 1.0_RKIND) &
                                  - 5.5e-3_RKIND*max(z - 1800.0_RKIND, 0.0_RKIND), 205.0_RKIND)
               rh = merge(0.80_RKIND, 0.25_RKIND, z <= 1500.0_RKIND)
            case (3)
               set%t(i,k,1) = max(285.0_RKIND - 3.0e-3_RKIND*z, 210.0_RKIND)
               rh = 0.40_RKIND
            case (4)
               set%t(i,k,1) = max(300.0_RKIND - 6.8e-3_RKIND*z, 195.0_RKIND)
               rh = merge(0.95_RKIND, 0.35_RKIND, z > 3500.0_RKIND .and. z < 9000.0_RKIND)
            end select
            ! vapour from the pressure of an isothermal half layer, then the layer in hydrostatic balance
            ! with its virtual temperature
            p1 = set%pint(i,k,1)*exp(-g*(zl(k) - zi(k))/(rd*set%t(i,k,1)))
            es = 610.78_RKIND*exp(17.2693882_RKIND*(set%t(i,k,1) - 273.16_RKIND)/(set%t(i,k,1) - 35.86_RKIND))
            set%qv(i,k,1) = rh*0.622_RKIND*es/(p1 - es)
            tv = set%t(i,k,1)*(1.0_RKIND + 0.608_RKIND*set%qv(i,k,1))
            set%p(i,k,1) = set%pint(i,k,1)*exp(-g*(zl(k) - zi(k))/(rd*tv))
            set%pint(i,k+1,1) = set%pint(i,k,1)*exp(-g*(zi(k+1) - zi(k))/(rd*tv))
            ! This density counts the vapour twice: p/(rd*tv) is already the moist density, and the factor
            ! (1+qv) adds it again (up to about 2 percent). Only cu_ntiedtke_pre_run reads it, for the pressure
            ! velocity dot = -0.5*grav*rho*(w(k)+w(k+1)) (physics_wrf/cu_ntiedtke_pre.F), which it makes as much
            ! stronger. rho*dz is not the layer mass: derive no layer mass from it.
            set%rho(i,k,1) = set%p(i,k,1)/(rd*tv)*(1.0_RKIND + set%qv(i,k,1))
            set%exner(i,k,1) = (set%p(i,k,1)/p0)**(rd/cp)
            set%dz(i,k,1) = zi(k+1) - zi(k)
            if (z < 1500.0_RKIND) then
               set%qvften(i,k,1) = 5.0e-8_RKIND
               set%thften(i,k,1) = 2.0e-5_RKIND
            end if
         end do
         do k = 1, kme
            select case (i)
            case (1)
               set%w(i,k,1) = 0.02_RKIND*sin(pi*min(zi(k), 14000.0_RKIND)/14000.0_RKIND)
            case (4)
               set%w(i,k,1) = 0.08_RKIND*sin(pi*min(max(zi(k) - 3000.0_RKIND, 0.0_RKIND), 7000.0_RKIND)/7000.0_RKIND)
            case default
               set%w(i,k,1) = 0.0_RKIND
            end select
         end do
         ! layer values at kme are not read by the wrapper
         set%t(i,kme,1) = set%t(i,nz,1)
         set%qv(i,kme,1) = set%qv(i,nz,1)
         set%p(i,kme,1) = set%p(i,nz,1)
         set%rho(i,kme,1) = set%rho(i,nz,1)
         set%exner(i,kme,1) = set%exner(i,nz,1)
         set%dz(i,kme,1) = set%dz(i,nz,1)
      end do
      ! surface fluxes (kg m-2 s-1, W m-2) and the surface: water (xland = 2) or land (xland = 1)
      set%qfx(:,1) = [1.2e-4_RKIND, 1.2e-4_RKIND, 0.0_RKIND, 1.0e-5_RKIND]
      set%hfx(:,1) = [20.0_RKIND, 20.0_RKIND, -10.0_RKIND, 5.0_RKIND]
      set%xland(:,1) = [2.0_RKIND, 2.0_RKIND, 2.0_RKIND, 1.0_RKIND]
   end subroutine make_columns

   subroutine run_wrapper(set, out, ktype_gas, mfu_gas, mfd_gas, detru_gas, detrd_gas, qtu_gas, qtd_gas)
      ! The export arrays are passed on to the wrapper's optional explicit-shape dummies as a driver passes
      ! them: allocated, absent, or not allocated. Outputs the wrapper does not write keep the sentinel.
      type(column_set), intent(in) :: set
      type(wrapper_output), intent(out) :: out
      integer, dimension(:,:), allocatable, intent(inout), optional :: ktype_gas
      real(RKIND), dimension(:,:,:), allocatable, intent(inout), optional :: mfu_gas, mfd_gas, detru_gas, &
                                                                            detrd_gas, qtu_gas, qtd_gas

      out%raincv = sentinel
      out%pratec = sentinel
      out%rthcuten = sentinel
      out%rqvcuten = sentinel
      out%rqccuten = sentinel
      out%rqicuten = sentinel
      out%rucuten = sentinel
      out%rvcuten = sentinel
      out%cu_act_flag = .false.
      call cu_ntiedtke_driver(dt=dt, itimestep=0, stepcu=1, raincv=out%raincv, pratec=out%pratec, &
                              qfx=set%qfx, hfx=set%hfx, u3d=set%u, v3d=set%v, w=set%w, t3d=set%t, qv3d=set%qv, &
                              qc3d=set%qc, qi3d=set%qi, pi3d=set%exner, rho3d=set%rho, qvften=set%qvften, &
                              thften=set%thften, dz8w=set%dz, pcps=set%p, p8w=set%pint, xland=set%xland, &
                              cu_act_flag=out%cu_act_flag, dx=set%dx, f_qc=.true., f_qi=.true., grav=g, &
                              xlf=xlf, xls=xls, xlv=xlv, rd=rd, rv=rv, cp=cp, rthcuten=out%rthcuten, &
                              rqvcuten=out%rqvcuten, rqccuten=out%rqccuten, rqicuten=out%rqicuten, &
                              rucuten=out%rucuten, rvcuten=out%rvcuten, ktype_gas=ktype_gas, mfu_gas=mfu_gas, &
                              mfd_gas=mfd_gas, detru_gas=detru_gas, detrd_gas=detrd_gas, qtu_gas=qtu_gas, &
                              qtd_gas=qtd_gas, &
                              ids=1, ide=ncol+1, jds=1, jde=2, kds=1, kde=kme, ims=1, ime=ncol, jms=1, jme=1, &
                              kms=1, kme=kme, its=1, ite=ncol, jts=1, jte=1, kts=1, kte=nz, &
                              errmsg=out%errmsg, errflg=out%errflg)
   end subroutine run_wrapper

   subroutine run_direct(set, out, ldcum, lddraf, kctype, kcbot, kctop, kdtop, pmfu, pmfd, pmfu_detr, pmfd_detr, &
                         pmfu_entr, pmfd_entr, pqu, plu, pqd)
      ! cu_ntiedtke_pre_run and cu_ntiedtke_run on the four columns, with the inputs and constants the
      ! wrapper gives them. Each export is passed on to cu_ntiedtke_run when present.
      type(column_set), intent(in) :: set
      type(direct_output), intent(out) :: out
      logical, dimension(ncol), intent(out), optional :: ldcum, lddraf
      integer, dimension(ncol), intent(out), optional :: kctype, kcbot, kctop, kdtop
      real(RKIND), dimension(ncol,nz), intent(out), optional :: pmfu, pmfd, pmfu_detr, pmfd_detr, pmfu_entr, &
                                                                 pmfd_entr, pqu, plu, pqd
      real(RKIND), dimension(ncol,nz) :: dz, p, t, rho, qv, qc, qi, u, v, qvften, thften, qvftenz, thftenz, &
                                         prsl, ghtl, omg
      real(RKIND), dimension(ncol,kme) :: pint, w, prsi, ghti
      real(RKIND) :: delt
      integer :: slimsk(ncol), im, kx, kx1, errflg
      character(len=256) :: errmsg

      call cu_ntiedtke_init(con_cp=cp, con_rd=rd, con_rv=rv, con_xlv=xlv, con_xls=xls, con_xlf=xlf, &
                            con_grav=g, errmsg=errmsg, errflg=errflg)
      dz = set%dz(:,1:nz,1)
      p = set%p(:,1:nz,1)
      t = set%t(:,1:nz,1)
      rho = set%rho(:,1:nz,1)
      qv = set%qv(:,1:nz,1)
      qc = set%qc(:,1:nz,1)
      qi = set%qi(:,1:nz,1)
      u = set%u(:,1:nz,1)
      v = set%v(:,1:nz,1)
      qvften = set%qvften(:,1:nz,1)
      thften = set%thften(:,1:nz,1)
      pint = set%pint(:,:,1)
      w = set%w(:,:,1)
      call cu_ntiedtke_pre_run(its=1, ite=ncol, kts=1, kte=nz, im=im, kx=kx, kx1=kx1, itimestep=0, stepcu=1, &
                               dt=dt, grav=g, xland=set%xland(:,1), dz=dz, pres=p, presi=pint, t=t, rho=rho, &
                               qv=qv, qc=qc, qi=qi, u=u, v=v, w=w, qvften=qvften, thften=thften, &
                               qvftenz=qvftenz, thftenz=thftenz, slimsk=slimsk, delt=delt, prsl=prsl, &
                               ghtl=ghtl, tf=out%pt, qvf=out%pqv, qcf=out%pqc, qif=out%pqi, uf=out%pu, &
                               vf=out%pv, prsi=prsi, ghti=ghti, omg=omg, errmsg=errmsg, errflg=errflg)
      call cu_ntiedtke_run(pu=out%pu, pv=out%pv, pt=out%pt, pqv=out%pqv, pqc=out%pqc, pqi=out%pqi, &
                           pqvf=qvftenz, ptf=thftenz, poz=ghtl, pzz=ghti, pomg=omg, pap=prsl, paph=prsi, &
                           evap=set%qfx(:,1), hfx=set%hfx(:,1), zprecc=out%zprecc, lndj=slimsk, lq=im, km=kx, &
                           km1=kx1, dt=delt, dx=set%dx(:,1), ldcum=ldcum, lddraf=lddraf, kctype=kctype, &
                           kcbot=kcbot, kctop=kctop, kdtop=kdtop, pmfu=pmfu, pmfd=pmfd, pmfu_detr=pmfu_detr, &
                           pmfd_detr=pmfd_detr, pmfu_entr=pmfu_entr, pmfd_entr=pmfd_entr, pqu=pqu, plu=plu, &
                           pqd=pqd, errmsg=errmsg, errflg=out%errflg)
   end subroutine run_direct

end module ntiedtke_column
