!> \file catchem_emis_driver.F90
!! \brief CCPP scheme for CATChem's external emissions.
!!
!! \details
!! The NUOPC cap applies the fields of the emission configuration (processes/extemis and the emission map)
!! to the tracers before the processes run. This scheme does the same under CCPP: the host hands its emission
!! fields over as one list (catchem_emis_list), the scheme walks the emission map, finds each field by name
!! and calls the drivers' shared emission step (catchem_emis_apply_mod) on the staged constituents. The
!! result leaves as a tendency, as every CATChem process scheme's does, for catchem_apply_tendency to apply.
!!
!! A field is read where the host keeps it; it may have one level or the model's. Level 1 is the surface.
module catchem_emis_driver
   use iso_c_binding, only: c_double, c_int, c_int64_t, c_associated
   use iso_fortran_env, only: output_unit
   use machine, only: kind_phys
   use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t, ccpp_constituent_prop_ptr_t
   use CATChem_API, only: CATChem_Model
   use catchem_ccpp_context, only: ccpp_context_handle, catchem_ccpp_context_species_count, &
                                   catchem_ccpp_context_set_mapping, catchem_ccpp_context_get_mapping, &
                                   catchem_ccpp_context_model
   use catchem_ccpp_adapter, only: catchem_ccpp_register_constituents, catchem_ccpp_build_mapping, &
                                   catchem_ccpp_gather, catchem_ccpp_stage_tendency
   use catchem_ccpp_conversion, only: catchem_gfs_density_state
   use catchem_settling_driver, only: settling_relative_humidity
   use catchem_emis_apply_mod, only: catchem_emis_rule_t, catchem_emis_target_t
   use catchem_emis_core_mod, only: catchem_emis_core_active, catchem_emis_core_category_count, &
                                    catchem_emis_core_category, catchem_emis_core_field_count, catchem_emis_core_field, &
                                    catchem_emis_core_category_rule, catchem_emis_core_targets, &
                                    catchem_emis_mie_init, catchem_emis_mie_factor, catchem_emis_mie_release, &
                                    CATCHEM_EMIS_NAME_LEN
   use catchem_emis_list, only: catchem_emis_list_t, catchem_emis_list_apply_field
   implicit none
   private
   public :: catchem_emis_driver_register, catchem_emis_driver_init, catchem_emis_driver_run, catchem_emis_driver_final

   !> Whether the limiter's optics tables have been asked for (once per process)
   logical, save :: mie_requested = .false.
   !> Warnings of the shared step written so far; the first few are enough to see a misconfiguration
   integer, save :: warnings_written = 0
   integer, parameter :: MAX_WARNINGS = 20

contains

   !> \brief Register the configured mechanism's complete constituent set with CCPP.
   !> \param context_id Host-owned context slot.
   !> \param context_generation Generation that protects against stale context reuse.
   !> \param constituent_props Unique emission registration output.
   !> \param errmsg Error detail on failure.
   !> \param errflg CCPP error code, zero on success.
   !> \section arg_table_catchem_emis_driver_register Argument Table
   !! \htmlinclude arg_table_catchem_emis_driver_register.hml
   !!
   subroutine catchem_emis_driver_register(context_id, context_generation, constituent_props, errmsg, errflg)
      integer(c_int), intent(in) :: context_id
      integer(c_int64_t), intent(in) :: context_generation
      type(ccpp_constituent_properties_t), allocatable, intent(out) :: constituent_props(:)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(ccpp_context_handle) :: handle
      integer(c_int) :: status
      integer :: species_count
      handle%id = context_id
      handle%generation = context_generation
      errmsg = ''
      errflg = 0
      call catchem_ccpp_context_species_count(handle, species_count, status)
      if (status /= 0_c_int .or. species_count <= 0) then
         errmsg = 'Emission registration requires a bound nonempty CATChem mechanism manifest.'
         errflg = max(1, int(status))
         return
      end if
      allocate (constituent_props(species_count), stat=errflg)
      if (errflg /= 0) then
         errmsg = 'Emissions could not allocate their constituent registration output.'
         return
      end if
      call catchem_ccpp_register_constituents(handle, constituent_props, errmsg, errflg)
   end subroutine catchem_emis_driver_register

   !> \brief Build and retain this host registry's constituent index mapping.
   !> \param context_id Host-owned context slot.
   !> \param context_generation Context generation.
   !> \param constituent_properties Full merged host property pointers.
   !> \param errmsg Error detail on failure.
   !> \param errflg CCPP error code, zero on success.
   !> \section arg_table_catchem_emis_driver_init Argument Table
   !! \htmlinclude arg_table_catchem_emis_driver_init.hml
   !!
   subroutine catchem_emis_driver_init(context_id, context_generation, constituent_properties, errmsg, errflg)
      integer(c_int), intent(in) :: context_id
      integer(c_int64_t), intent(in) :: context_generation
      type(ccpp_constituent_prop_ptr_t), intent(in) :: constituent_properties(:)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(ccpp_context_handle) :: handle
      integer, allocatable :: host_to_catchem(:)
      integer(c_int) :: status
      handle%id = context_id
      handle%generation = context_generation
      call catchem_ccpp_build_mapping(handle, constituent_properties, host_to_catchem, errmsg, errflg)
      if (errflg /= 0) return
      call catchem_ccpp_context_set_mapping(handle, host_to_catchem, status)
      if (status /= 0_c_int) then
         errmsg = 'Emissions could not install the verified context-local CCPP constituent map.'
         errflg = int(status)
      end if
   end subroutine catchem_emis_driver_init

   !> \brief Apply the host's emission fields to the constituents and stage the tendency.
   !> \param context_id Host-owned context slot.
   !> \param context_generation Context generation.
   !> \param interval_token Shared interval token.
   !> \param duration_seconds Duration represented by this invocation.
   !> \param constituents Full CCPP constituent array in host order.
   !> \param air_pressure Host layer pressure in Pa.
   !> \param air_temperature Host layer temperature in K.
   !> \param specific_humidity Host water-vapor mass fraction.
   !> \param pedge Host interface pressure in Pa.
   !> \param pblh Boundary layer height in m (the Ppbl vertical distribution).
   !> \param longitude Longitude in degrees east (the biomass-burning diurnal cycle).
   !> \param latitude Latitude in degrees north (the biomass-burning diurnal cycle).
   !> \param hour Hour of the day at the start of the interval.
   !> \param minute Minute of the hour at the start of the interval.
   !> \param second Second of the minute at the start of the interval.
   !> \param first_column The host's index of this call's first column: where the block starts in a list field.
   !> \param emis_list The host's emission fields, by name.
   !> \param errmsg Error detail on failure.
   !> \param errflg CCPP error code, zero on success.
   !> \section arg_table_catchem_emis_driver_run Argument Table
   !! \htmlinclude arg_table_catchem_emis_driver_run.hml
   !!
   subroutine catchem_emis_driver_run(context_id, context_generation, interval_token, duration_seconds, constituents, &
                                      air_pressure, air_temperature, specific_humidity, pedge, pblh, longitude, latitude, &
                                      hour, minute, second, first_column, emis_list, errmsg, errflg)
      integer(c_int), intent(in) :: context_id
      integer(c_int64_t), intent(in) :: context_generation, interval_token
      real(kind_phys), intent(in) :: duration_seconds
      real(kind_phys), intent(in) :: constituents(:, :, :)
      real(kind_phys), intent(in) :: air_pressure(:, :), air_temperature(:, :), specific_humidity(:, :)
      real(kind_phys), intent(in) :: pedge(:, :)
      real(kind_phys), intent(in) :: pblh(:), longitude(:), latitude(:)
      integer, intent(in) :: hour, minute, second
      integer, intent(in) :: first_column
      type(catchem_emis_list_t), intent(in) :: emis_list
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg

      type(ccpp_context_handle) :: handle
      type(CATChem_Model), pointer :: model
      type(catchem_emis_rule_t) :: rule
      type(catchem_emis_target_t), allocatable :: targets(:)
      integer, allocatable :: host_to_catchem(:)
      real(c_double), allocatable :: staging(:, :, :), work(:, :), delp(:, :), rh(:, :)
      real(c_double), allocatable :: pblh_c(:), lon_c(:), lat_c(:)
      real(kind_phys), allocatable :: host_density(:, :), dry_density(:, :), host_number_density(:, :), &
                                      dry_number_density(:, :), rh_host(:, :)
      real(c_double), allocatable :: pressure_c(:, :), temperature_c(:, :), humidity_c(:, :)
      real(c_double), allocatable :: host_density_c(:, :), dry_density_c(:, :), host_number_density_c(:, :), &
                                     dry_number_density_c(:, :)
      character(len=CATCHEM_EMIS_NAME_LEN) :: category, field, units
      character(len=512) :: warning, mie_msg
      integer(c_int) :: status, conversion_status, rh_status
      integer :: ncol, nz, nspec, icat, ifield, ntarget, mie_rc, fields_applied
      logical :: active

      handle%id = context_id
      handle%generation = context_generation
      errmsg = ''
      errflg = 0
      call catchem_ccpp_context_model(handle, model, status)
      if (status /= 0_c_int) then
         errmsg = 'Emissions require a valid initialized CATChem context.'
         errflg = int(status)
         return
      end if
      if (.not. c_associated(model%cpp_core_ptr)) return
      if (.not. catchem_emis_core_active(model%cpp_core_ptr)) return

      call catchem_ccpp_context_get_mapping(handle, host_to_catchem, status)
      if (status /= 0_c_int) then
         errmsg = 'Emission run requires the shared host CCPP constituent map from scheme initialization.'
         errflg = int(status)
         return
      end if
      ncol = size(constituents, 1)
      nz = size(constituents, 2)
      nspec = size(host_to_catchem)
      if (size(pedge, 1) /= ncol .or. size(pedge, 2) /= nz + 1) then
         errmsg = 'Emissions require interface pressure with one more level than the constituents.'
         errflg = 1
         return
      end if
      if (size(air_pressure, 1) /= ncol .or. size(air_pressure, 2) /= nz .or. size(pblh) /= ncol .or. &
          size(longitude) /= ncol .or. size(latitude) /= ncol) then
         errmsg = 'Emission host fields do not match the constituents'' columns and levels.'
         errflg = 1
         return
      end if

      ! The air densities the constituent conversions need, as every CATChem process scheme derives them.
      allocate (pressure_c(ncol, nz), temperature_c(ncol, nz), humidity_c(ncol, nz), host_density_c(ncol, nz), &
                dry_density_c(ncol, nz), host_number_density_c(ncol, nz), dry_number_density_c(ncol, nz), &
                host_density(ncol, nz), dry_density(ncol, nz), host_number_density(ncol, nz), &
                dry_number_density(ncol, nz), delp(ncol, nz), work(ncol, nz), pblh_c(ncol), lon_c(ncol), lat_c(ncol))
      pressure_c = real(air_pressure, c_double)
      temperature_c = real(air_temperature, c_double)
      humidity_c = real(specific_humidity, c_double)
      call catchem_gfs_density_state(pressure_c, temperature_c, humidity_c, host_density_c, dry_density_c, &
                                     host_number_density_c, dry_number_density_c, conversion_status)
      if (conversion_status /= 0_c_int) then
         errmsg = 'Emissions require physical pressure, temperature, and specific humidity at every active grid point.'
         errflg = int(conversion_status)
         return
      end if
      host_density = real(host_density_c, kind_phys)
      dry_density = real(dry_density_c, kind_phys)
      host_number_density = real(host_number_density_c, kind_phys)
      dry_number_density = real(dry_number_density_c, kind_phys)
      delp = real(abs(pedge(:, 2:) - pedge(:, :nz)), c_double)
      pblh_c = real(pblh, c_double)
      lon_c = real(longitude, c_double)
      lat_c = real(latitude, c_double)

      ! The mapped constituents in CATChem's units (gases ppmv, aerosols ug/kg, both of dry air): the array a
      ! process scheme hands the core, and the tracer array of the shared emission step.
      allocate (staging(ncol, nz, nspec))
      call catchem_ccpp_gather(handle, host_to_catchem, constituents, host_density, dry_density, &
                               host_number_density, dry_number_density, staging, errmsg, errflg)
      if (errflg /= 0) return

      fields_applied = 0
      do icat = 1, catchem_emis_core_category_count(model%cpp_core_ptr)
         call catchem_emis_core_category(model%cpp_core_ptr, icat, category, active)
         if (.not. active) cycle
         rule = catchem_emis_rule_t()
         call catchem_emis_core_category_rule(model%cpp_core_ptr, category, rule)

         if (rule%use_oc_fbb) then
            ! The limiter reads the core's optics tables and the relative humidity; both are made once.
            if (.not. mie_requested) then
               mie_requested = .true.
               call catchem_emis_mie_init(model%cpp_core_ptr, mie_rc, mie_msg)
               if (len_trim(mie_msg) > 0) write (output_unit, '(a,a)') 'CATCHEM_EMISSION ', trim(mie_msg)
               if (mie_rc /= 0) write (output_unit, '(a)') &
                  'CATCHEM_EMISSION Mie optics tables unavailable; biomass-burning AOT limiter disabled (factor=1)'
            end if
            if (.not. allocated(rh)) then
               allocate (rh_host(ncol, nz), rh(ncol, nz))
               call settling_relative_humidity(air_pressure, air_temperature, specific_humidity, rh_host, rh_status)
               if (rh_status /= 0_c_int) then
                  errmsg = 'Emissions could not derive relative humidity from the host state.'
                  errflg = 1
                  return
               end if
               rh = real(rh_host, c_double)
            end if
         end if

         do ifield = 1, catchem_emis_core_field_count(model%cpp_core_ptr, category)
            call catchem_emis_core_field(model%cpp_core_ptr, category, ifield, field, units)
            ! A field that maps to no tracer (a process input, bound by the process scheme) is not an emission.
            call catchem_emis_core_targets(model%cpp_core_ptr, model%state_mgr_ptr, category, field, targets, ntarget)
            if (ntarget == 0) cycle
            rule%field = field
            rule%units = units
            call catchem_emis_list_apply_field(emis_list, rule, ntarget, targets, first_column, ncol, nz, delp, &
                                               dry_density_c, real(duration_seconds, c_double), hour, minute, second, &
                                               nspec, staging, work, warning, errmsg, errflg, pblh=pblh_c, lon=lon_c, &
                                               lat=lat_c, rh=rh, bb_factor=catchem_emis_mie_factor)
            if (errflg /= 0) return
            if (len_trim(warning) > 0 .and. warnings_written < MAX_WARNINGS) then
               warnings_written = warnings_written + 1
               write (output_unit, '(a,a)') 'CATCHEM_EMISSION warning: ', trim(warning)
            end if
            fields_applied = fields_applied + 1
         end do
      end do
      if (fields_applied == 0) return

      ! Save the result as a tendency for the host update scheme to apply.
      call catchem_ccpp_stage_tendency(handle, interval_token, 'extemis', real(duration_seconds, c_double), &
                                       host_to_catchem, constituents, staging, host_density, dry_density, &
                                       host_number_density, dry_number_density, errmsg, errflg)
   end subroutine catchem_emis_driver_run

   !> \brief Release what the emission scheme holds for its host context.
   !> \param context_id Host-owned context slot.
   !> \param context_generation Context generation.
   !> \param errmsg Error detail on failure.
   !> \param errflg CCPP error code, zero on success.
   !> \section arg_table_catchem_emis_driver_final Argument Table
   !! \htmlinclude arg_table_catchem_emis_driver_final.hml
   !!
   subroutine catchem_emis_driver_final(context_id, context_generation, errmsg, errflg)
      integer(c_int), intent(in) :: context_id
      integer(c_int64_t), intent(in) :: context_generation
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      errmsg = ''
      errflg = 0
      if (context_id < 0_c_int .or. context_generation <= 0_c_int64_t) then
         errmsg = 'Emission finalization received an invalid context generation.'
         errflg = 1
         return
      end if
      call catchem_emis_mie_release()
      mie_requested = .false.
   end subroutine catchem_emis_driver_final
end module catchem_emis_driver
