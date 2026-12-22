!> \file test_emis_apply.f90
!! \brief Unit tests for the drivers' shared emission step (catchem_emis_apply_mod).
!!
!! The module has no ESMF and no CCPP: every input is a plain array, so the cases below are hand-computed on
!! three columns and four levels (level 1 is the surface, every layer is 50 m thick).

!> The biomass-burning limiters the tests hand to the step (module procedures, so no trampoline is needed).
module test_emis_apply_limiters
   use, intrinsic :: iso_c_binding, only: c_double
   use catchem_bridge_error, only: CC_SUCCESS
   implicit none
   private
   public :: half_factor, failing_factor
contains

   subroutine half_factor(n_columns, n_levels, flux, rh_in, mie_name, scale_factor, dt_in, factor, rc_out)
      integer, intent(in) :: n_columns, n_levels
      real(c_double), intent(in) :: flux(n_columns, n_levels), rh_in(n_columns, n_levels)
      character(len=*), intent(in) :: mie_name
      real(c_double), intent(in) :: scale_factor, dt_in
      real(c_double), intent(out) :: factor(n_columns)
      integer, intent(out) :: rc_out
      factor = 0.5_c_double
      rc_out = CC_SUCCESS
      if (len_trim(mie_name) == 0 .or. scale_factor < 0.0_c_double .or. dt_in < 0.0_c_double) rc_out = 1
      if (any(flux(:, 2:n_levels) /= 0.0_c_double) .or. any(rh_in /= 0.5_c_double)) rc_out = 1
   end subroutine half_factor

   subroutine failing_factor(n_columns, n_levels, flux, rh_in, mie_name, scale_factor, dt_in, factor, rc_out)
      integer, intent(in) :: n_columns, n_levels
      real(c_double), intent(in) :: flux(n_columns, n_levels), rh_in(n_columns, n_levels)
      character(len=*), intent(in) :: mie_name
      real(c_double), intent(in) :: scale_factor, dt_in
      real(c_double), intent(out) :: factor(n_columns)
      integer, intent(out) :: rc_out
      factor = 0.0_c_double
      rc_out = 1
      if (size(flux) < 0 .or. size(rh_in) < 0 .or. len(mie_name) < 0 .or. scale_factor < dt_in) rc_out = 1
   end subroutine failing_factor

end module test_emis_apply_limiters

program test_emis_apply
   use, intrinsic :: iso_c_binding, only: c_double
   use testing_mod, only: assert, assert_close
   use catchem_bridge_precision, only: fp
   use catchem_bridge_error, only: CC_SUCCESS
   use catchem_emis_apply_mod, only: catchem_emis_rule_t, catchem_emis_target_t, catchem_emis_apply_field, &
      catchem_emis_distribute_vertical, catchem_emis_biomass_diurnal
   use test_emis_apply_limiters, only: half_factor, failing_factor

   implicit none

   integer, parameter :: ncol = 3, nz = 4, ntrac = 3
   real(c_double), parameter :: g0 = 9.80665_c_double, airmw = 28.9644_c_double
   real(c_double), parameter :: rho = 1.2_c_double, dz = 50.0_c_double, dt = 600.0_c_double
   real(c_double), parameter :: sentinel = 7.0_c_double
   real(fp), parameter :: tol = 1.0e-12_fp

   real(c_double) :: delp(ncol, nz), airden(ncol, nz), pblh(ncol), lon(ncol), lat(ncol), rh(ncol, nz)
   real(c_double) :: work(ncol, nz), chem(ncol, nz, ntrac), chem_thin(ncol, nz, ntrac)
   real(c_double) :: flux1(ncol, 1), fluxz(ncol, nz), flux_bad(ncol, 2)
   real(c_double) :: expected, layer
   type(catchem_emis_rule_t) :: rule
   type(catchem_emis_target_t) :: targets(2)
   character(len=256) :: msg
   integer :: rc, k

   airden = rho
   delp = rho * g0 * dz
   layer = rho * g0 * dz
   pblh = 120.0_c_double
   lon = 0.0_c_double
   lat = 60.0_c_double
   rh = 0.5_c_double
   flux1(:, 1) = [1.0e-9_c_double, 0.0_c_double, 3.0e-9_c_double]
   do k = 1, nz
      fluxz(:, k) = flux1(:, 1) * real(k, c_double)
   end do

   write(*,*) 'Testing the shared emission step...'

   ! --- Test 1: a one-level field, added to an aerosol tracer ---------------------------------------------
   write(*,*) 'Test 1: one-level field, aerosol, add'
   call reset()
   targets(1) = aerosol(2, 0.5_c_double)
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert(rc == CC_SUCCESS, 'one-level field returns success')
   call assert(len_trim(msg) == 0, 'one-level field returns no message')
   expected = sentinel + 1.0e-9_c_double * 0.5_c_double * dt * g0 / layer * 1.0e9_c_double
   call assert_close(chem(1, 1, 2), expected, tol, 'surface cell holds the converted flux')
   call assert_close(chem(2, 1, 2), sentinel, tol, 'a zero flux leaves the cell alone')
   call assert_close(chem(3, 1, 2), sentinel + 3.0_c_double * (expected - sentinel), tol, 'the flux scales linearly')
   call assert(all(chem(:, 2:nz, 2) == sentinel), 'levels above the surface are untouched')
   call assert(all(chem(:, :, 1) == sentinel) .and. all(chem(:, :, 3) == sentinel), 'other tracers are untouched')

   ! --- Test 2: the category and global scales multiply the flux ------------------------------------------
   write(*,*) 'Test 2: category and global scales'
   call reset()
   rule%category_scale = 2.0_c_double
   rule%global_scale = 3.0_c_double
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert_close(chem(1, 1, 2), sentinel + 6.0_c_double * (expected - sentinel), tol, 'scales multiply')

   ! --- Test 3: a surface category in an nz-deep field reads level 1 only ---------------------------------
   write(*,*) 'Test 3: surface category in an nz-level field equals the one-level field'
   call reset()
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem_thin, work, rc, msg)
   rule%surface_only = .true.
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, nz, fluxz, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert(rc == CC_SUCCESS, 'nz-level surface field returns success')
   call assert(all(chem == chem_thin), 'one level and nz levels give the same tracers, bit for bit')

   ! --- Test 4: a 3-D field writes every level, and flips when asked --------------------------------------
   write(*,*) 'Test 4: 3-D field, every level, reverse_vertical'
   call reset()
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, nz, fluxz, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   do k = 1, nz
      call assert_close(chem(1, k, 2), sentinel + real(k, c_double) * (expected - sentinel), tol, '3-D level k')
   end do
   call reset()
   rule%reverse_vertical = .true.
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, nz, fluxz, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   do k = 1, nz
      call assert_close(chem(1, k, 2), sentinel + real(nz + 1 - k, c_double) * (expected - sentinel), tol, &
         'reversed 3-D level k')
   end do

   ! --- Test 5: a gas converts with its molecular weight; two targets share one field ---------------------
   write(*,*) 'Test 5: gas conversion and two targets'
   call reset()
   targets(1) = aerosol(1, 1.0_c_double)
   targets(2) = gas(3, 0.25_c_double, 64.0_c_double)
   call catchem_emis_apply_field(rule, 2, targets, ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert_close(chem(1, 1, 1), sentinel + 1.0e-9_c_double * dt * g0 / layer * 1.0e9_c_double, tol, 'aerosol target')
   call assert_close(chem(1, 1, 3), sentinel + 1.0e-9_c_double * 0.25_c_double * dt * g0 / layer * &
      (airmw / 64.0_c_double * 1.0e6_c_double), tol, 'gas target')
   call assert(all(chem(:, :, 2) == sentinel), 'an unmapped tracer is untouched')

   ! --- Test 6: replace clears the tracer first -----------------------------------------------------------
   write(*,*) 'Test 6: apply_method replace'
   call reset()
   rule%apply_method = 'replace'
   rule%units = 'nmol/l'
   targets(1) = aerosol(2, 2.0_c_double)
   flux1(:, 1) = [5.0_c_double, 0.0_c_double, 2.0e3_c_double]
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert_close(chem(1, 1, 2), 10.0_c_double, tol, 'replace writes the scaled value')
   call assert_close(chem(2, 1, 2), 0.0_c_double, tol, 'replace clears a cell with no flux')
   call assert_close(chem(3, 1, 2), 0.0_c_double, tol, 'an ocean DMS value above 1000 nmol/L is rejected')
   call assert(all(chem(:, 2:nz, 2) == 0.0_c_double), 'replace clears every level')
   call assert(all(chem(:, :, 1) == sentinel), 'replace leaves other tracers alone')
   flux1(:, 1) = [1.0e-9_c_double, 0.0_c_double, 3.0e-9_c_double]

   ! --- Test 7: the other units ---------------------------------------------------------------------------
   write(*,*) 'Test 7: mol/mol, 1/cm3, the kg/m2/s fill guard, unknown units'
   call reset()
   rule%units = 'mol/mol'
   targets(1) = aerosol(2, 1.0_c_double)
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert_close(chem(1, 1, 2), sentinel + 1.0e-9_c_double * 1.0e6_c_double, tol, 'mol/mol becomes ppm')
   call reset()
   rule%units = '1/cm3'
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1 * 1.0e24_c_double, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert_close(chem(1, 1, 2), sentinel + 1.0e15_c_double / 6.02214076e23_c_double * airmw / rho * 1.0e3_c_double, &
      1.0e-9_fp, 'number density converts with air density')
   call reset()
   flux1(3, 1) = 2.0e15_c_double
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert_close(chem(3, 1, 2), sentinel, tol, 'a kg/m2/s fill value (above 1e15) is skipped')
   call assert(chem(1, 1, 2) > sentinel, 'the valid cell beside a fill value is applied')
   flux1(3, 1) = 3.0e-9_c_double
   call reset()
   rule%units = 'furlongs'
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert(rc == CC_SUCCESS, 'unknown units are a warning, not a failure')
   call assert(index(msg, 'Unrecognized emission field units: furlongs') > 0, 'unknown units are named: '//trim(msg))
   call assert(all(chem == sentinel), 'unknown units change nothing')

   ! --- Test 8: vertical distribution ---------------------------------------------------------------------
   write(*,*) 'Test 8: vertical distribution'
   call reset()
   rule%vertical_dist = 'P100'
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg, pblh=pblh)
   call assert(rc == CC_SUCCESS .and. len_trim(msg) == 0, 'P100 succeeds: '//trim(msg))
   expected = 1.0e-9_c_double * dt * g0 / layer * 1.0e9_c_double
   call assert_close(chem(1, 1, 2), sentinel + 0.5_c_double * expected, tol, 'P100 puts half in the first 50 m layer')
   call assert_close(chem(1, 2, 2), sentinel + 0.5_c_double * expected, tol, 'P100 puts half in the second 50 m layer')
   call assert(all(chem(:, 3:nz, 2) == sentinel), 'P100 puts nothing above 100 m')
   call assert(all(chem(2, :, 2) == sentinel), 'P100 leaves a column with no flux alone')
   call reset()
   rule%vertical_dist = 'P500'
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg, pblh=pblh)
   call assert(all(chem(1, 1:2, 2) == sentinel), 'P500 puts nothing below 100 m')
   call assert_close(chem(1, 3, 2) + chem(1, 4, 2), 2.0_c_double * sentinel + expected, tol, &
      'P500 conserves the column total')
   call reset()
   rule%vertical_dist = 'Ppbl'
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg, pblh=pblh)
   call assert_close(chem(1, 3, 2), sentinel + expected * 20.0_c_double / 120.0_c_double, 1.0e-9_fp, &
      'a 120 m boundary layer takes 20 m of the third layer')
   call assert_close(sum(chem(1, :, 2)), 4.0_c_double * sentinel + expected, 1.0e-9_fp, 'Ppbl conserves the column total')
   call reset()
   rule%vertical_dist = 'P100'
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert(rc == CC_SUCCESS, 'a missing PBLH is a warning')
   call assert(index(msg, 'Missing PBLH for vertical distribution') > 0, 'the missing PBLH is named: '//trim(msg))
   call assert_close(chem(1, 1, 2), sentinel + expected, tol, 'without PBLH the flux stays at the surface')
   call reset()
   rule%vertical_dist = 'sideways'
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg, pblh=pblh)
   call assert(index(msg, 'Unrecognized vertical_dist option: sideways') > 0, 'an unknown option is named: '//trim(msg))
   call assert_close(chem(1, 1, 2), sentinel + expected, tol, 'an unknown option leaves the flux at the surface')

   ! The distribution routine on its own: a 3-D input keeps only its surface value, spread over the range.
   work = 0.0_c_double
   work(:, 1) = flux1(:, 1)
   call catchem_emis_distribute_vertical(ncol, nz, work, delp, airden, pblh, 'aviation_lto', rc)
   call assert(rc == CC_SUCCESS, 'aviation_lto is a known option')
   call assert_close(sum(work(3, :)), 3.0e-9_c_double, 1.0e-21_fp, 'aviation_lto conserves the surface flux')
   call assert(work(3, 3) == 0.0_c_double .and. work(3, 4) == 0.0_c_double, 'aviation_lto stays below 100 m')

   ! --- Test 9: the biomass-burning diurnal cycle ---------------------------------------------------------
   write(*,*) 'Test 9: biomass-burning diurnal cycle'
   call reset()
   rule%diurnal_bb = .true.
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 14, 0, 0, &
      ntrac, chem, work, rc, msg, lon=lon, lat=lat)
   call assert_close(chem(1, 1, 2), sentinel + expected, tol, 'the boreal cycle is flat')
   lat = 0.0_c_double
   call reset()
   rule%diurnal_bb = .true.
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 14, 0, 0, &
      ntrac, chem, work, rc, msg, lon=lon, lat=lat)
   call assert(chem(1, 1, 2) - sentinel > 1.5_c_double * expected, 'the tropical cycle peaks in the afternoon')
   call reset()
   rule%diurnal_bb = .true.
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 14, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert_close(chem(1, 1, 2), sentinel + expected, tol, 'without coordinates the cycle is not applied')
   ! A day of 360 s steps keeps the daily mean.
   expected = 0.0_c_double
   do k = 0, 239
      work(:, 1) = 1.0_c_double
      call catchem_emis_biomass_diurnal(ncol, work(:, 1), lon, lat, k / 10, 6 * mod(k, 10), 0, 360.0_c_double)
      expected = expected + work(1, 1)
   end do
   call assert_close(expected, 240.0_c_double, 1.0e-9_fp, 'the diurnal cycle keeps the daily mean')
   lat = 60.0_c_double

   ! --- Test 10: the biomass-burning limiter comes from the caller ----------------------------------------
   write(*,*) 'Test 10: biomass-burning limiter'
   expected = 1.0e-9_c_double * dt * g0 / layer * 1.0e9_c_double
   call reset()
   rule%use_oc_fbb = .true.
   targets(1) = aerosol(1, 1.0_c_double)
   targets(1)%mie_name = 'OC'
   targets(2) = aerosol(2, 1.0_c_double)
   targets(2)%mie_name = 'bc'
   call catchem_emis_apply_field(rule, 2, targets, ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg, rh=rh, bb_factor=half_factor)
   call assert(rc == CC_SUCCESS .and. len_trim(msg) == 0, 'the limiter succeeds: '//trim(msg))
   call assert_close(chem(1, 1, 1), sentinel + 0.5_c_double * expected, tol, 'the limiter scales an organic-carbon target')
   call assert_close(chem(1, 1, 2), sentinel + expected, tol, 'the limiter leaves black carbon alone')
   call reset()
   rule%use_oc_fbb = .true.
   call catchem_emis_apply_field(rule, 2, targets, ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg, rh=rh, bb_factor=failing_factor)
   call assert(rc == CC_SUCCESS, 'a failing limiter is a warning')
   call assert(index(msg, 'Mie fire limiter unavailable for target') > 0, 'the failing limiter is named: '//trim(msg))
   call assert_close(chem(1, 1, 1), sentinel + expected, tol, 'a failing limiter retains the emission')
   call reset()
   rule%use_oc_fbb = .true.
   call catchem_emis_apply_field(rule, 2, targets, ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert_close(chem(1, 1, 1), sentinel + expected, tol, 'without a limiter the emission is retained')

   ! --- Test 11: what is refused --------------------------------------------------------------------------
   write(*,*) 'Test 11: refused inputs'
   call reset()
   rule%category = 'anthro'
   rule%field = 'SO2'
   flux_bad = 1.0_c_double
   targets(1) = aerosol(2, 1.0_c_double)
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 2, flux_bad, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert(rc /= CC_SUCCESS, 'a field with 2 of 4 levels is refused')
   call assert(index(msg, 'anthro/SO2 has 2 levels, expected 1 or 4') > 0, 'the level count is named: '//trim(msg))
   call assert(all(chem == sentinel), 'a refused field changes nothing')
   targets(1) = aerosol(ntrac + 1, 1.0_c_double)
   targets(1)%name = 'so4'
   call catchem_emis_apply_field(rule, 1, targets(1:1), ncol, nz, 1, flux1, delp, airden, dt, 6, 0, 0, &
      ntrac, chem, work, rc, msg)
   call assert(rc /= CC_SUCCESS, 'a target outside the tracer array is refused')
   call assert(index(msg, 'target so4 of anthro/SO2 has tracer index 4, outside 1 to 3') > 0, &
      'the target is named: '//trim(msg))
   call assert(all(chem == sentinel), 'a refused target changes nothing')

   write(*,*) 'All shared emission step tests passed!'

contains

   !> Fresh tracers and a default rule (kg/m2/s, added, no distribution).
   subroutine reset()
      chem = sentinel
      chem_thin = sentinel
      work = -1.0_c_double
      rule = catchem_emis_rule_t()
   end subroutine reset

   function aerosol(tracer, scale) result(t)
      integer, intent(in) :: tracer
      real(c_double), intent(in) :: scale
      type(catchem_emis_target_t) :: t
      t%index = tracer
      t%scale = scale
      t%is_gas = .false.
   end function aerosol

   function gas(tracer, scale, mw) result(t)
      integer, intent(in) :: tracer
      real(c_double), intent(in) :: scale, mw
      type(catchem_emis_target_t) :: t
      t%index = tracer
      t%scale = scale
      t%is_gas = .true.
      t%mw = mw
   end function gas

end program test_emis_apply
