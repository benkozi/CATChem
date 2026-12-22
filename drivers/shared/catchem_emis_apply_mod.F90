!> \file catchem_emis_apply_mod.F90
!! \brief The emission step the drivers share: one field onto the tracers, from plain arrays.
!!
!! No ESMF and no CCPP. A driver (the NUOPC cap, a CCPP scheme) hands over one emission field as columns by
!! the field's own level count, the meteorology the step reads, the tracer array it writes and the clock as
!! integers; the step scales the flux, applies the biomass-burning diurnal cycle, distributes a surface flux
!! in the vertical, converts units per mapped species and adds to (or replaces) the tracers. Nothing here
!! allocates a per-field copy: the field is read in place and one caller-owned work array holds the scaled,
!! distributed flux.
!!
!! Conventions: level 1 is the surface for the flux, the meteorology and the tracers. Every real is
!! `catchem_emis_kind` (8 bytes): the kind of the core's buffers, of an ESMF_KIND_R8 import and of kind_phys.
!! Arrays are explicit shape, so a caller passes a rank-3 block (nx, ny, levels) as columns by sequence
!! association, with no remapping pointer.
!!
!! Errors return as a code and a message. A warning (the step went on) is CC_SUCCESS with a message.
module catchem_emis_apply_mod
   use, intrinsic :: iso_c_binding, only: c_double
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use catchem_bridge_precision, only: is_exact_zero
   use catchem_bridge_error, only: CC_SUCCESS, CC_FAILURE
   use catchem_bridge_constants, only: g0, AIRMW

   implicit none
   private

   public :: catchem_emis_kind
   public :: catchem_emis_rule_t
   public :: catchem_emis_target_t
   public :: catchem_emis_bb_factor_i
   public :: catchem_emis_apply_field
   public :: catchem_emis_distribute_vertical
   public :: catchem_emis_biomass_diurnal

   !> The real kind of every array of this module.
   integer, parameter :: catchem_emis_kind = c_double
   integer, parameter :: ek = catchem_emis_kind

   !> Avogadro's number as the emission step has always used it (the 2019 SI value).
   real(ek), parameter :: EMIS_AVO = 6.02214076e23_ek
   !> A kg/m2/s value above this is a fill value (MAPL's "undefval").
   real(ek), parameter :: EMIS_ACCEPT = 1.e+15_ek
   !> Observed ocean surface DMS rarely exceeds ~100 nmol/L; this rejects unmasked land/fill-value
   !! contamination smeared into coastal cells by conservative regridding.
   real(ek), parameter :: DMS_OCEAN_NMOLL_MAX = 1.e+3_ek

   !> How one field of an emission category is applied.
   type :: catchem_emis_rule_t
      character(len=64) :: category = ''            !< Category name, for the messages
      character(len=64) :: field = ''               !< Field name, for the messages
      character(len=32) :: units = 'kg/m2/s'        !< The field's units: kg/m2/s, mol/mol, 1/cm3, nmol/l
      character(len=32) :: vertical_dist = 'none'   !< none, P100, P500, Ppbl, aviation, aviation_lto/_cds/_crs
      character(len=16) :: apply_method = 'add'     !< add (accumulate) or replace (overwrite the tracer)
      real(ek) :: category_scale = 1.0_ek           !< The category's scale factor
      real(ek) :: global_scale = 1.0_ek             !< The scale factor of all external emissions
      logical :: surface_only = .false.             !< Read level 1 of the field only (a surface category)
      logical :: reverse_vertical = .false.         !< A 3-D field arrives top down: flip it
      logical :: diurnal_bb = .false.               !< Apply the biomass-burning diurnal cycle
      logical :: use_oc_fbb = .false.               !< Limit organic and brown carbon with the caller's limiter
   end type catchem_emis_rule_t

   !> One tracer a field maps to.
   type :: catchem_emis_target_t
      character(len=64) :: name = ''      !< Species name, for the messages
      integer :: index = 0                !< The species' position in the tracer array's last dimension
      real(ek) :: scale = 1.0_ek          !< The map's scale factor
      logical :: is_gas = .false.         !< A gas converts with its molecular weight, an aerosol does not
      real(ek) :: mw = 0.0_ek             !< Molecular weight [g/mol], read for a gas
      character(len=64) :: mie_name = ''  !< Optics class; `oc` and `br` take the biomass-burning limiter
   end type catchem_emis_target_t

   abstract interface
      !> The biomass-burning limiter a driver supplies: a factor per column for one optics class.
      !! A nonzero rc means "not available"; the emission is then retained and a warning returned.
      subroutine catchem_emis_bb_factor_i(n_columns, n_levels, flux, rh, mie_name, scale_factor, dt, factor, rc)
         import :: ek
         integer, intent(in) :: n_columns, n_levels
         real(ek), intent(in) :: flux(n_columns, n_levels)  !< Scaled, distributed flux [kg/m2/s]
         real(ek), intent(in) :: rh(n_columns, n_levels)    !< Relative humidity
         character(len=*), intent(in) :: mie_name           !< Optics class of the target species
         real(ek), intent(in) :: scale_factor               !< The target's map scale factor
         real(ek), intent(in) :: dt                         !< Time step [s]
         real(ek), intent(out) :: factor(n_columns)         !< Scaling factor, 0 to 1
         integer, intent(out) :: rc
      end subroutine catchem_emis_bb_factor_i
   end interface

contains

   !> \brief Apply one emission field to the tracers it maps to.
   !!
   !! The field has one level (a surface flux) or `nz` levels; anything else is refused. A surface flux stays
   !! in level 1 unless the rule distributes it. Cells with no positive flux are left alone (after the clear
   !! of a `replace` rule), so the levels a surface flux never reaches are not visited.
   !!
   !! \param[in]    rule      How the field is applied
   !! \param[in]    ntarget   Number of mapped tracers
   !! \param[in]    targets   The mapped tracers
   !! \param[in]    ncol      Number of columns
   !! \param[in]    nz        Number of model levels
   !! \param[in]    nlev      The field's own level count: 1 or nz
   !! \param[in]    flux      The field, columns by nlev, read in place
   !! \param[in]    delp      Layer pressure thickness [Pa]
   !! \param[in]    airden    Dry air density [kg/m3]
   !! \param[in]    dt        Time step [s]
   !! \param[in]    hour, minute, second  Time of day (UTC), for the diurnal cycle
   !! \param[in]    ntrac     Number of tracers
   !! \param[inout] chem      The tracers, columns by nz by ntrac
   !! \param[inout] work      Caller-owned scratch, columns by nz; its content on return is not defined
   !! \param[out]   rc        CC_SUCCESS, or CC_FAILURE with nothing written
   !! \param[out]   msg       Blank, or the error, or (with CC_SUCCESS) the warnings
   !! \param[in]    pblh      Boundary-layer height [m]; needed by a vertical distribution
   !! \param[in]    lon, lat  Coordinates [degrees]; needed by the diurnal cycle
   !! \param[in]    rh        Relative humidity; needed by the biomass-burning limiter
   !! \param[in]    bb_factor The driver's biomass-burning limiter
   subroutine catchem_emis_apply_field(rule, ntarget, targets, ncol, nz, nlev, flux, delp, airden, dt, &
      hour, minute, second, ntrac, chem, work, rc, msg, pblh, lon, lat, rh, bb_factor)
      type(catchem_emis_rule_t), intent(in) :: rule
      integer, intent(in) :: ntarget
      type(catchem_emis_target_t), intent(in) :: targets(ntarget)
      integer, intent(in) :: ncol, nz, nlev
      real(ek), intent(in) :: flux(ncol, nlev)
      real(ek), intent(in) :: delp(ncol, nz), airden(ncol, nz)
      real(ek), intent(in) :: dt
      integer, intent(in) :: hour, minute, second
      integer, intent(in) :: ntrac
      real(ek), intent(inout) :: chem(ncol, nz, ntrac)
      real(ek), intent(inout) :: work(ncol, nz)
      integer, intent(out) :: rc
      character(len=*), intent(out) :: msg
      real(ek), intent(in), optional :: pblh(ncol), lon(ncol), lat(ncol), rh(ncol, nz)
      procedure(catchem_emis_bb_factor_i), optional :: bb_factor

      integer :: c, k, t, ktop, idx, localrc
      logical :: replace, apply_bb, limited
      real(ek) :: converter, dqa, scale_factor
      real(ek), allocatable :: f_bb(:)
      character(len=32) :: units

      rc = CC_SUCCESS
      msg = ''

      if (nlev /= 1 .and. nlev /= nz) then
         write(msg, '(5A,I0,A,I0)') 'emission field ', trim(rule%category), '/', trim(rule%field), ' has ', nlev, &
            ' levels, expected 1 or ', nz
         rc = CC_FAILURE
         return
      end if
      do t = 1, ntarget
         if (targets(t)%index < 1 .or. targets(t)%index > ntrac) then
            write(msg, '(7A,I0,A,I0)') 'emission target ', trim(targets(t)%name), ' of ', trim(rule%category), '/', &
               trim(rule%field), ' has tracer index ', targets(t)%index, ', outside 1 to ', ntrac
            rc = CC_FAILURE
            return
         end if
      end do

      ! 1. The scaled flux on the model's levels: work(:, 1:ktop). Above ktop nothing is defined yet.
      if (nlev == 1 .or. rule%surface_only) then
         ktop = 1
         work(:, 1) = flux(:, 1) * rule%category_scale * rule%global_scale
      else if (rule%reverse_vertical) then
         ktop = nz
         do k = 1, nz
            work(:, k) = flux(:, nz + 1 - k) * rule%category_scale * rule%global_scale
         end do
      else
         ktop = nz
         work(:, :) = flux(:, :) * rule%category_scale * rule%global_scale
      end if

      ! 2. The biomass-burning diurnal cycle acts on the surface flux.
      if (rule%diurnal_bb .and. present(lon) .and. present(lat)) then
         call catchem_emis_biomass_diurnal(ncol, work(:, 1), lon, lat, hour, minute, second, dt)
      end if

      ! 3. The vertical distribution spreads the surface flux over a height range.
      if (trim(rule%vertical_dist) /= 'none' .and. trim(rule%vertical_dist) /= '') then
         if (.not. present(pblh)) then
            call add_warning(msg, 'Missing PBLH for vertical distribution')
         else if (.not. known_vertical_dist(rule%vertical_dist)) then
            call add_warning(msg, 'Unrecognized vertical_dist option: '//trim(rule%vertical_dist)// &
               '; skipping vertical distribution')
         else
            if (ktop < nz) work(:, ktop + 1:nz) = 0.0_ek
            ktop = nz
            call catchem_emis_distribute_vertical(ncol, nz, work, delp, airden, pblh, rule%vertical_dist, localrc)
         end if
      end if

      replace = trim(rule%apply_method) == 'replace'
      units = rule%units
      select case (trim(units))
       case ('nmol/l', 'nmol/L', 'NMOL/L', '1/cm3', '1/cm^3', '#/cm3', 'molec/cm3', 'mol/mol', 'MOL/MOL', 'kg/m2/s', 'KG/M2/S')
         continue
       case default
         call add_warning(msg, 'Unrecognized emission field units: '//trim(units))
      end select

      ! 4. Each mapped tracer takes the flux in its own units.
      do t = 1, ntarget
         idx = targets(t)%index
         scale_factor = targets(t)%scale
         if (targets(t)%is_gas) then
            converter = AIRMW / targets(t)%mw * 1.0e6_ek
         else
            converter = 1.0e9_ek
         end if

         ! The limiter applies to the organic and brown carbon optics classes, by the species' configured
         ! optics metadata, never by tracer name.
         apply_bb = rule%use_oc_fbb .and. .not. targets(t)%is_gas .and. &
            (lower(trim(targets(t)%mie_name)) == 'oc' .or. lower(trim(targets(t)%mie_name)) == 'br')
         limited = .false.
         if (apply_bb .and. present(rh) .and. present(bb_factor)) then
            if (.not. allocated(f_bb)) allocate(f_bb(ncol))
            if (ktop < nz) then
               work(:, ktop + 1:nz) = 0.0_ek
               ktop = nz
            end if
            call bb_factor(ncol, nz, work, rh, trim(targets(t)%mie_name), scale_factor, dt, f_bb, localrc)
            if (localrc == CC_SUCCESS) then
               limited = .true.
            else
               call add_warning(msg, 'Mie fire limiter unavailable for target '//trim(targets(t)%name)// &
                  ' (emission retained)')
            end if
         end if

         ! A replace rule clears first: a cell with no flux, a missing value or a rejected one must not keep
         ! the previous step's value in the persistent tracer buffer.
         if (replace) chem(:, :, idx) = 0.0_ek

         do k = 1, ktop
            do c = 1, ncol
               if (work(c, k) > 0.0_ek) then
                  select case (trim(units))
                   case ('nmol/l', 'nmol/L', 'NMOL/L')
                     ! Reject unmasked fill-value/land contamination before it reaches the DMS emission.
                     if (.not. ieee_is_finite(work(c, k)) .or. work(c, k) > DMS_OCEAN_NMOLL_MAX) cycle
                     dqa = work(c, k) * scale_factor
                   case ('1/cm3', '1/cm^3', '#/cm3', 'molec/cm3')
                     dqa = work(c, k) * scale_factor / EMIS_AVO * AIRMW / airden(c, k) * 1.e3_ek
                   case ('mol/mol', 'MOL/MOL')
                     dqa = work(c, k) * scale_factor * 1.e6_ek
                   case ('kg/m2/s', 'KG/M2/S')
                     if (1.01_ek * work(c, k) / rule%category_scale / rule%global_scale > EMIS_ACCEPT) cycle
                     dqa = work(c, k) * scale_factor * dt * g0 / delp(c, k) * converter
                   case default
                     dqa = 0.0_ek
                  end select

                  if (limited) dqa = dqa * f_bb(c)

                  if (replace) then
                     chem(c, k, idx) = dqa
                  else
                     chem(c, k, idx) = chem(c, k, idx) + dqa
                  end if
               end if
            end do
         end do
      end do

      if (allocated(f_bb)) deallocate(f_bb)
   end subroutine catchem_emis_apply_field

   !> \brief Distribute a surface flux in the vertical
   !!
   !! Based on GOCART2G SulfateDistributeEmissions and distribute_aviation_emissions:
   !! - P100: uniformly from the surface to 100 m
   !! - P500: uniformly from 100 m to 500 m
   !! - Ppbl: uniformly from the surface to the boundary-layer height (at least 100 m)
   !! - aviation: the surface to 10000 m (LTO + CDS + CRS)
   !! - aviation_lto: 0 to 100 m; aviation_cds: 100 to 9000 m; aviation_crs: 9000 to 10000 m
   !!
   !! Pressure-based fractions, following GOCART2G: the pressures at the target heights are found by walking
   !! up from the surface, and each layer takes the share of the flux its pressure overlap with the target
   !! range has. A column with no surface flux, or whose range is empty, is left as it is.
   !!
   !! \param[in]    ncol, nz       Columns and levels (level 1 is the surface)
   !! \param[inout] flux           In: the surface flux in level 1. Out: the distributed flux
   !! \param[in]    delp           Layer pressure thickness [Pa]
   !! \param[in]    airden         Air density [kg/m3]
   !! \param[in]    pblh           Boundary-layer height [m]
   !! \param[in]    vertical_dist  The option
   !! \param[out]   rc             CC_FAILURE when the option is not one of the above (nothing changed)
   subroutine catchem_emis_distribute_vertical(ncol, nz, flux, delp, airden, pblh, vertical_dist, rc)
      integer, intent(in) :: ncol, nz
      real(ek), intent(inout) :: flux(ncol, nz)
      real(ek), intent(in) :: delp(ncol, nz)
      real(ek), intent(in) :: airden(ncol, nz)
      real(ek), intent(in) :: pblh(ncol)
      character(len=*), intent(in) :: vertical_dist
      integer, intent(out) :: rc

      integer :: c, k
      real(ek) :: ps, p0, p1, z0_col, z1_col, dz, deltaz, deltap
      real(ek) :: p100, p500, pPBL, p9000, p10000, zpbl
      logical :: found100, found500, foundPBL, found9000, found10000
      real(ek) :: f_dist, emis_sfc
      real(ek) :: p_top, p_bot

      ! Aviation layers [m], the GOCART2G convention: LTO 0 to 100, CDS 100 to 9000, CRS 9000 to 10000.
      real(ek), parameter :: AVN_CDS_TOP = 9.0e3_ek
      real(ek), parameter :: AVN_CRS_TOP = 10.0e3_ek

      rc = CC_SUCCESS
      if (.not. known_vertical_dist(vertical_dist)) then
         rc = CC_FAILURE
         return
      end if

      do c = 1, ncol
         emis_sfc = flux(c, 1)
         if (is_exact_zero(emis_sfc)) cycle

         ! Surface pressure: the sum of the layer thicknesses.
         ps = 0.0_ek
         do k = 1, nz
            ps = ps + delp(c, k)
         end do

         ! The pressures at the target heights, walking up from the surface.
         p0 = ps
         z0_col = 0.0_ek
         p100 = 0.0_ek; found100 = .false.
         p500 = 0.0_ek; found500 = .false.
         pPBL = 0.0_ek; foundPBL = .false.
         p9000 = 0.0_ek; found9000 = .false.
         p10000 = 0.0_ek; found10000 = .false.

         do k = 1, nz
            p1 = p0 - delp(c, k)
            dz = delp(c, k) / (airden(c, k) * g0)
            z1_col = z0_col + dz

            if (.not. found100 .and. z0_col < 100.0_ek .and. z1_col >= 100.0_ek) then
               deltaz = z1_col - 100.0_ek
               deltap = deltaz * airden(c, k) * g0
               p100 = p1 + deltap
               found100 = .true.
            end if

            if (.not. found500 .and. z0_col < 500.0_ek .and. z1_col >= 500.0_ek) then
               deltaz = z1_col - 500.0_ek
               deltap = deltaz * airden(c, k) * g0
               p500 = p1 + deltap
               found500 = .true.
            end if

            zpbl = max(pblh(c), 100.0_ek)
            if (.not. foundPBL .and. z0_col < zpbl .and. z1_col >= zpbl) then
               deltaz = z1_col - zpbl
               deltap = deltaz * airden(c, k) * g0
               pPBL = p1 + deltap
               foundPBL = .true.
            end if

            if (.not. found9000 .and. z0_col < AVN_CDS_TOP .and. z1_col >= AVN_CDS_TOP) then
               deltaz = z1_col - AVN_CDS_TOP
               deltap = deltaz * airden(c, k) * g0
               p9000 = p1 + deltap
               found9000 = .true.
            end if

            if (.not. found10000 .and. z0_col < AVN_CRS_TOP .and. z1_col >= AVN_CRS_TOP) then
               deltaz = z1_col - AVN_CRS_TOP
               deltap = deltaz * airden(c, k) * g0
               p10000 = p1 + deltap
               found10000 = .true.
            end if

            p0 = p1
            z0_col = z1_col
         end do

         ! A height the column never reaches takes the pressure at the column's top.
         if (.not. found100) p100 = p0
         if (.not. found500) p500 = p0
         if (.not. foundPBL) pPBL = p0
         if (.not. found9000) p9000 = p0
         if (.not. found10000) p10000 = p0

         ! p_bot is the higher pressure (lower height), p_top the lower pressure.
         select case (trim(vertical_dist))
          case ('P100', 'p100')
            p_bot = ps
            p_top = p100
          case ('P500', 'p500')
            p_bot = p100
            p_top = p500
          case ('Ppbl', 'ppbl', 'PBL', 'pbl')
            p_bot = ps
            p_top = pPBL
          case ('aviation', 'AVIATION')
            p_bot = ps
            p_top = p10000
          case ('aviation_lto', 'AVIATION_LTO')
            p_bot = ps
            p_top = p100
          case ('aviation_cds', 'AVIATION_CDS')
            p_bot = p100
            p_top = p9000
          case ('aviation_crs', 'AVIATION_CRS')
            p_bot = p9000
            p_top = p10000
          case default
            cycle
         end select

         if (p_bot - p_top <= 0.0_ek) cycle

         flux(c, :) = 0.0_ek

         p0 = ps
         do k = 1, nz
            p1 = p0 - delp(c, k)

            ! The share of the target range this layer covers; p0 is the layer's bottom, p1 its top.
            f_dist = 0.0_ek
            if (p0 <= p_bot .and. p1 >= p_top) then
               f_dist = delp(c, k) / (p_bot - p_top)
            else if (p0 > p_bot .and. p1 >= p_top .and. p1 < p_bot) then
               f_dist = (p_bot - max(p1, p_top)) / (p_bot - p_top)
            else if (p0 <= p_bot .and. p0 > p_top .and. p1 < p_top) then
               f_dist = (min(p0, p_bot) - p_top) / (p_bot - p_top)
            else if (p0 > p_bot .and. p1 < p_top) then
               f_dist = 1.0_ek
            end if

            flux(c, k) = emis_sfc * f_dist

            p0 = p1
         end do
      end do
   end subroutine catchem_emis_distribute_vertical

   !> \brief Apply the diurnal cycle to a biomass-burning surface flux
   !!
   !! Ported from GOCART2G Chem_BiomassDiurnal: a GOES-12 derived profile (2003-2007) modulates daily-mean
   !! fire emissions. Below 30 degrees latitude a strong afternoon peak (about 2x) and near zero at night; at
   !! 50 degrees and above a flat cycle; a linear blend between. The normalization keeps the daily total.
   !!
   !! \param[in]    ncol                  Number of columns
   !! \param[inout] emission              Surface flux, modified in place
   !! \param[in]    lon, lat              Coordinates [degrees]
   !! \param[in]    hour, minute, second  Time of day (UTC)
   !! \param[in]    dt                    Model time step [s]; the normalization stride is
   !!                                     max(1, nint(dt / 360)), following GOCART
   subroutine catchem_emis_biomass_diurnal(ncol, emission, lon, lat, hour, minute, second, dt)
      integer, intent(in) :: ncol
      real(ek), intent(inout) :: emission(ncol)
      real(ek), intent(in) :: lon(ncol)
      real(ek), intent(in) :: lat(ncol)
      integer, intent(in) :: hour, minute, second
      real(ek), intent(in) :: dt

      ! 240 bins a day of 360 seconds
      integer, parameter :: N = 240
      real(ek), parameter :: DT_DIURNAL = 86400.0_ek / N

      real(ek), parameter :: Boreal(N) = 1.0_ek

      real(ek), parameter :: NonBoreal(N) = (/ &
         0.0121_ek, 0.0150_ek, 0.0172_ek, 0.0185_ek, 0.0189_ek, 0.0184_ek, &
         0.0174_ek, 0.0162_ek, 0.0151_ek, 0.0141_ek, 0.0133_ek, 0.0126_ek, &
         0.0121_ek, 0.0117_ek, 0.0115_ek, 0.0114_ek, 0.0114_ek, 0.0116_ek, &
         0.0120_ek, 0.0126_ek, 0.0133_ek, 0.0142_ek, 0.0151_ek, 0.0159_ek, &
         0.0167_ek, 0.0174_ek, 0.0180_ek, 0.0184_ek, 0.0187_ek, 0.0189_ek, &
         0.0190_ek, 0.0190_ek, 0.0191_ek, 0.0192_ek, 0.0192_ek, 0.0193_ek, &
         0.0194_ek, 0.0194_ek, 0.0193_ek, 0.0192_ek, 0.0190_ek, 0.0187_ek, &
         0.0185_ek, 0.0182_ek, 0.0180_ek, 0.0178_ek, 0.0177_ek, 0.0176_ek, &
         0.0174_ek, 0.0172_ek, 0.0169_ek, 0.0166_ek, 0.0162_ek, 0.0158_ek, &
         0.0153_ek, 0.0149_ek, 0.0144_ek, 0.0138_ek, 0.0132_ek, 0.0126_ek, &
         0.0118_ek, 0.0109_ek, 0.0101_ek, 0.0092_ek, 0.0085_ek, 0.0081_ek, &
         0.0080_ek, 0.0083_ek, 0.0091_ek, 0.0102_ek, 0.0117_ek, 0.0135_ek, &
         0.0157_ek, 0.0182_ek, 0.0210_ek, 0.0240_ek, 0.0273_ek, 0.0308_ek, &
         0.0345_ek, 0.0387_ek, 0.0432_ek, 0.0483_ek, 0.0540_ek, 0.0606_ek, &
         0.0683_ek, 0.0775_ek, 0.0886_ek, 0.1022_ek, 0.1188_ek, 0.1388_ek, &
         0.1625_ek, 0.1905_ek, 0.2229_ek, 0.2602_ek, 0.3025_ek, 0.3500_ek, &
         0.4031_ek, 0.4623_ek, 0.5283_ek, 0.6016_ek, 0.6824_ek, 0.7705_ek, &
         0.8650_ek, 0.9646_ek, 1.0676_ek, 1.1713_ek, 1.2722_ek, 1.3662_ek, &
         1.4491_ek, 1.5174_ek, 1.5685_ek, 1.6014_ek, 1.6173_ek, 1.6200_ek, &
         1.6150_ek, 1.6082_ek, 1.6040_ek, 1.6058_ek, 1.6157_ek, 1.6353_ek, &
         1.6651_ek, 1.7045_ek, 1.7513_ek, 1.8024_ek, 1.8541_ek, 1.9022_ek, &
         1.9429_ek, 1.9738_ek, 1.9947_ek, 2.0072_ek, 2.0132_ek, 2.0141_ek, &
         2.0096_ek, 1.9994_ek, 1.9829_ek, 1.9604_ek, 1.9321_ek, 1.8977_ek, &
         1.8562_ek, 1.8052_ek, 1.7419_ek, 1.6646_ek, 1.5738_ek, 1.4734_ek, &
         1.3693_ek, 1.2676_ek, 1.1724_ek, 1.0851_ek, 1.0052_ek, 0.9317_ek, &
         0.8637_ek, 0.8004_ek, 0.7414_ek, 0.6862_ek, 0.6348_ek, 0.5871_ek, &
         0.5434_ek, 0.5037_ek, 0.4682_ek, 0.4368_ek, 0.4097_ek, 0.3864_ek, &
         0.3667_ek, 0.3499_ek, 0.3355_ek, 0.3231_ek, 0.3123_ek, 0.3029_ek, &
         0.2944_ek, 0.2862_ek, 0.2773_ek, 0.2670_ek, 0.2547_ek, 0.2402_ek, &
         0.2238_ek, 0.2061_ek, 0.1882_ek, 0.1712_ek, 0.1562_ek, 0.1434_ek, &
         0.1332_ek, 0.1251_ek, 0.1189_ek, 0.1141_ek, 0.1103_ek, 0.1071_ek, &
         0.1043_ek, 0.1018_ek, 0.0996_ek, 0.0979_ek, 0.0968_ek, 0.0964_ek, &
         0.0966_ek, 0.0970_ek, 0.0973_ek, 0.0970_ek, 0.0959_ek, 0.0938_ek, &
         0.0909_ek, 0.0873_ek, 0.0831_ek, 0.0784_ek, 0.0732_ek, 0.0676_ek, &
         0.0618_ek, 0.0565_ek, 0.0521_ek, 0.0491_ek, 0.0475_ek, 0.0473_ek, &
         0.0480_ek, 0.0492_ek, 0.0504_ek, 0.0514_ek, 0.0519_ek, 0.0521_ek, &
         0.0520_ek, 0.0517_ek, 0.0513_ek, 0.0510_ek, 0.0507_ek, 0.0507_ek, &
         0.0508_ek, 0.0512_ek, 0.0515_ek, 0.0518_ek, 0.0519_ek, 0.0518_ek, &
         0.0513_ek, 0.0506_ek, 0.0496_ek, 0.0482_ek, 0.0465_ek, 0.0443_ek, &
         0.0418_ek, 0.0387_ek, 0.0351_ek, 0.0310_ek, 0.0263_ek, 0.0214_ek /)

      integer :: c, k, ndt, NN, kk
      real(ek) :: secs, secs_local, aBoreal, aNonBoreal, alpha
      real(ek) :: fBoreal, fNonBoreal

      ! The normalization averages the 360 s bins a model step of dt seconds visits.
      ndt = max(1, nint(dt / DT_DIURNAL))
      fBoreal = 0.0_ek
      fNonBoreal = 0.0_ek
      NN = 0
      do kk = 1, N, ndt
         NN = NN + 1
         fBoreal = fBoreal + Boreal(kk)
         fNonBoreal = fNonBoreal + NonBoreal(kk)
      end do
      fBoreal = fBoreal / real(NN, ek)
      fNonBoreal = fNonBoreal / real(NN, ek)

      ! Seconds since the beginning of the day (UTC)
      secs = 3600.0_ek * hour + 60.0_ek * minute + second

      do c = 1, ncol
         if (is_exact_zero(emission(c))) cycle

         ! The bin at the column's local time: 240 seconds per degree of longitude.
         secs_local = secs + 240.0_ek * lon(c)
         k = 1 + mod(nint(secs_local / DT_DIURNAL), N)
         if (k < 1) k = N + k

         aBoreal = Boreal(k) / fBoreal
         aNonBoreal = NonBoreal(k) / fNonBoreal

         if (lat(c) >= 50.0_ek) then
            emission(c) = aBoreal * emission(c)
         else if (lat(c) >= 30.0_ek) then
            alpha = (lat(c) - 30.0_ek) / 20.0_ek
            emission(c) = (1.0_ek - alpha) * aNonBoreal * emission(c) + &
               alpha * aBoreal * emission(c)
         else
            emission(c) = aNonBoreal * emission(c)
         end if
      end do
   end subroutine catchem_emis_biomass_diurnal

   !> True for the options catchem_emis_distribute_vertical distributes.
   pure logical function known_vertical_dist(vertical_dist) result(known)
      character(len=*), intent(in) :: vertical_dist
      select case (trim(vertical_dist))
       case ('P100', 'p100', 'P500', 'p500', 'Ppbl', 'ppbl', 'PBL', 'pbl', &
          'aviation', 'AVIATION', &
          'aviation_lto', 'AVIATION_LTO', &
          'aviation_cds', 'AVIATION_CDS', &
          'aviation_crs', 'AVIATION_CRS')
         known = .true.
       case default
         known = .false.
      end select
   end function known_vertical_dist

   !> Append a warning to the message, separated from an earlier one.
   subroutine add_warning(msg, text)
      character(len=*), intent(inout) :: msg
      character(len=*), intent(in) :: text
      if (len_trim(msg) == 0) then
         msg = text
      else if (index(msg, text) == 0) then
         msg = trim(msg)//'; '//text
      end if
   end subroutine add_warning

   !> Lowercase a string (ASCII only).
   pure function lower(str) result(low)
      character(len=*), intent(in) :: str
      character(len=len(str)) :: low
      integer :: i, ic
      low = str
      do i = 1, len(str)
         ic = iachar(str(i:i))
         if (ic >= iachar('A') .and. ic <= iachar('Z')) low(i:i) = achar(ic + 32)
      end do
   end function lower

end module catchem_emis_apply_mod
