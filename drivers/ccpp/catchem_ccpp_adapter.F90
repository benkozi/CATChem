! Per-scheme adapter between the CCPP unified constituent array and a
! context-owned CATChem model. CCPP indices remain one-based at this boundary.
module catchem_ccpp_adapter
   use iso_c_binding, only: c_char, c_double, c_int, c_int32_t, c_int64_t, c_ptr, c_loc, c_null_char
   use iso_fortran_env, only: output_unit
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use machine, only: kind_phys
   use ccpp_constituent_prop_mod, only: ccpp_constituent_properties_t, ccpp_constituent_prop_ptr_t
   use CATChem_API, only: CATChem_Model
   use CATChem_API, only: CATChem_Manifest_Species_v1
   use catchem_ccpp_conversion, only: catchem_gas_mass_ratio_to_dry_ppmv, &
                                      catchem_dry_ppmv_to_gas_mass_ratio, catchem_aerosol_mass_ratio_to_dry_ug_kg, &
                                      catchem_host_ppmv_to_dry, CATCHEM_AMOUNT_MOLE_FRACTION, CATCHEM_AMOUNT_MASS_RATIO, M_DRY_AIR_KG_MOL, &
                                      CATCHEM_AIR_DRY, CATCHEM_AIR_MOIST, CATCHEM_AIR_TOTAL_CONDENSATE, CATCHEM_CONVERSION_OK
   use catchem_ccpp_context, only: ccpp_context_handle, catchem_ccpp_context_species, &
                                   catchem_ccpp_context_model, catchem_ccpp_context_stage, catchem_ccpp_context_species_count, &
                           catchem_ccpp_context_set_mapping, catchem_ccpp_context_get_mapping, catchem_ccpp_context_clear_mapping, &
                                   catchem_ccpp_context_buffers, &
                                   catchem_ccpp_context_group_begin, catchem_ccpp_context_group_end, &
                                   catchem_ccpp_context_group_is_open, catchem_ccpp_context_group_buffers, &
                                   CATCHEM_CONTEXT_GROUP_DENSITIES, CATCHEM_CONTEXT_SUCCESS
   implicit none
   private
   integer, parameter :: amount_unspecified = 0, amount_mole_fraction = 1
   integer, parameter :: amount_mass_ratio = 2, amount_number = 3
   integer, parameter :: basis_dry = 1, basis_moist = 2, basis_total = 3
   !> Where each density sits in the buffer a group exchange keeps.
   integer, parameter :: group_host_density = 1, group_dry_density = 2
   integer, parameter :: group_host_number_density = 3, group_dry_number_density = 4
   !> CATCHEM_CCPP_DEBUG, read once: 0 not read yet, 1 off, 2 on.
   integer, save :: debug_switch = 0
   public :: catchem_ccpp_register_constituents, catchem_ccpp_build_mapping
   public :: catchem_ccpp_process_is_active
   public :: catchem_ccpp_gather, catchem_ccpp_run_selected, catchem_ccpp_convert_to_host
   public :: catchem_ccpp_group_state, catchem_ccpp_group_publish, catchem_ccpp_debug
   public :: catchem_ccpp_host_to_dry
   public :: catchem_ccpp_begin_import, catchem_ccpp_bind_met_2d, catchem_ccpp_bind_met_3d
   public :: catchem_ccpp_bind_met_vertical

   interface
      integer(c_int) function catchem_state_bind_met_2d_checked(state_ptr, name, values, ncol, nsingleton) &
         bind(C, name="catchem_state_bind_met_2d_checked")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: state_ptr, values
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int), value :: ncol, nsingleton
      end function
      integer(c_int) function catchem_state_bind_met_3d_checked(state_ptr, name, values, ncol, nlev, nsingleton) &
         bind(C, name="catchem_state_bind_met_3d_checked")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: state_ptr, values
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int), value :: ncol, nlev, nsingleton
      end function
      integer(c_int) function catchem_state_bind_met_3d_axis_checked(state_ptr, name, values, ncol, nvertical, &
                                                                     nsingleton, axis) &
         bind(C, name="catchem_state_bind_met_3d_axis_checked")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: state_ptr, values
         character(kind=c_char), intent(in) :: name(*)
         integer(c_int), value :: ncol, nvertical, nsingleton, axis
      end function
      integer(c_int) function catchem_state_begin_import_generation(state_ptr) &
         bind(C, name="catchem_state_begin_import_generation")
         import :: c_ptr, c_int
         type(c_ptr), value :: state_ptr
      end function
      integer(c_int) function catchem_state_bind_unified_chemistry_checked(state_ptr, values, ncol, nlev, nspec) &
         bind(C, name="catchem_state_bind_unified_chemistry_checked")
         import :: c_ptr, c_int
         type(c_ptr), value :: state_ptr, values
         integer(c_int), value :: ncol, nlev, nspec
      end function
   end interface

contains

   !> Check the runtime configuration before importing process-specific fields.
   !! A process listed in an SDF can remain disabled in the CATChem YAML.
   subroutine catchem_ccpp_process_is_active(handle, process, active, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      character(len=*), intent(in) :: process
      logical, intent(out) :: active
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(CATChem_Model), pointer :: model
      integer(c_int) :: status

      active = .false.
      errmsg = ''
      errflg = 0
      call catchem_ccpp_context_model(handle, model, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem process activation requires a valid initialized context.'
         errflg = int(status)
         return
      end if
      active = model%is_process_active(trim(process))
   end subroutine catchem_ccpp_process_is_active

   !> \brief Start one timestep input generation before binding this call's host fields.
   !> \param handle Host-owned context receiving the imports.
   !> \param errmsg Error detail when the context is absent or invalid.
   !> \param errflg CCPP error code, zero on success.
   !> \param process_name Selected process written to the optional meteorology ledger.
   subroutine catchem_ccpp_begin_import(handle, errmsg, errflg, process_name)
      type(ccpp_context_handle), intent(in) :: handle
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      character(len=*), intent(in), optional :: process_name
      type(CATChem_Model), pointer :: model
      integer(c_int) :: status
      integer :: trace_status
      character(len=8) :: trace_switch
      errmsg = ''
      errflg = 0
      call catchem_ccpp_context_model(handle, model, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem import requires a valid initialized context.'
         errflg = int(status)
         return
      end if
      status = catchem_state_begin_import_generation(model%state_mgr_ptr)
      if (status /= 0_c_int) then
         errmsg = 'CATChem could not start an input import generation.'
         errflg = int(status)
      else
         call get_environment_variable('CATCHEM_MET_LEDGER', trace_switch, status=trace_status)
         if (trace_status == 0 .and. trim(trace_switch) == '1') then
            if (present(process_name)) then
               write (output_unit, '(a,a)') 'CATCHEM_MET_BEGIN process=', trim(process_name)
            else
               write (output_unit, '(a)') 'CATCHEM_MET_BEGIN process=unknown'
            end if
         end if
      end if
   end subroutine catchem_ccpp_begin_import

   !> \brief Bind a column-by-singleton host field in the active import generation.
   !> \param handle Context owning the CATChem model.
   !> \param name Canonical meteorology field name.
   !> \param values Host field values.
   !> \param errmsg Error detail on failure.
   !> \param errflg CCPP error code, zero on success.
   subroutine catchem_ccpp_bind_met_2d(handle, name, values, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      character(len=*), intent(in) :: name
      real(kind_phys), intent(in), target, contiguous :: values(:)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(CATChem_Model), pointer :: model
      integer(c_int) :: status
      errmsg = ''
      errflg = 0
      if (size(values) == 0) then
         errmsg = 'CATChem cannot bind an empty host field '//trim(name)//'.'
         errflg = 1
         return
      end if
      ! One pass: a NaN fails the comparison as an infinity and a fill value do.
      if (any(.not. (abs(values) < 1.0e20_kind_phys))) then
         write (errmsg, '(a,a,a,es24.16)') 'CATChem cannot bind non-finite or fill-valued host field ', &
            trim(name), '; first value=', real(values(1), c_double)
         errflg = 1
         return
      end if
      if (storage_size(values(1)) /= storage_size(0.0_c_double)) then
         errmsg = 'CATChem host field '//trim(name)//' does not use the required double-precision storage.'
         errflg = 1
         return
      end if
      call catchem_ccpp_context_model(handle, model, status)
      if (status == CATCHEM_CONTEXT_SUCCESS) status = catchem_state_bind_met_2d_checked( &
                                  model%state_mgr_ptr, trim(name)//c_null_char, c_loc(values(1)), int(size(values), c_int), 1_c_int)
      if (status /= 0_c_int) then
         errmsg = 'CATChem failed to bind host field '//trim(name)//'.'
         errflg = int(status)
      else
         call write_met_field_1d(name, values)
      end if
   end subroutine catchem_ccpp_bind_met_2d

   !> \brief Bind a column-by-level host field in the active import generation.
   !> \param handle Context owning the CATChem model.
   !> \param name Canonical meteorology field name.
   !> \param values Host field values.
   !> \param errmsg Error detail on failure.
   !> \param errflg CCPP error code, zero on success.
   subroutine catchem_ccpp_bind_met_3d(handle, name, values, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      character(len=*), intent(in) :: name
      real(kind_phys), intent(in), target, contiguous :: values(:, :)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(CATChem_Model), pointer :: model
      integer(c_int) :: status
      errmsg = ''
      errflg = 0
      if (size(values, 1) == 0 .or. size(values, 2) == 0) then
         errmsg = 'CATChem cannot bind an empty host field '//trim(name)//'.'
         errflg = 1
         return
      end if
      ! One pass: a NaN fails the comparison as an infinity and a fill value do.
      if (any(.not. (abs(values) < 1.0e20_kind_phys))) then
         errmsg = 'CATChem cannot bind non-finite or fill-valued host field '//trim(name)//'.'
         errflg = 1
         return
      end if
      if (storage_size(values(1, 1)) /= storage_size(0.0_c_double)) then
         errmsg = 'CATChem host field '//trim(name)//' does not use the required double-precision storage.'
         errflg = 1
         return
      end if
      call catchem_ccpp_context_model(handle, model, status)
      if (status == CATCHEM_CONTEXT_SUCCESS) status = catchem_state_bind_met_3d_checked( &
                                                      model%state_mgr_ptr, trim(name)//c_null_char, c_loc(values(1, 1)), &
                                                      int(size(values, 1), c_int), int(size(values, 2), c_int), 1_c_int)
      if (status /= 0_c_int) then
         write(errmsg,'(a,a,a,i0,a,i0,a,i0,a)') 'CATChem failed to bind host field ', trim(name), &
            ' (status=', status, ', extents=', size(values,1), 'x', size(values,2), ')'
         errflg = int(status)
      else
         call write_met_field_2d(name, values, 1)
      end if
   end subroutine catchem_ccpp_bind_met_3d

   !> \brief Bind a host field with a nonstandard vertical axis such as soil layers.
   !> \param handle Context owning the CATChem model.
   !> \param name Canonical meteorology field name.
   !> \param values Host field values.
   !> \param axis SemanticAxis ordinal used by the checked state API.
   !> \param errmsg Error detail on failure.
   !> \param errflg CCPP error code, zero on success.
   subroutine catchem_ccpp_bind_met_vertical(handle, name, values, axis, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      character(len=*), intent(in) :: name
      real(kind_phys), intent(in), target, contiguous :: values(:, :)
      integer, intent(in) :: axis
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(CATChem_Model), pointer :: model
      integer(c_int) :: status
      errmsg = ''
      errflg = 0
      if (size(values, 1) == 0 .or. size(values, 2) == 0) then
         errmsg = 'CATChem cannot bind an empty host field '//trim(name)//'.'
         errflg = 1
         return
      end if
      ! One pass: a NaN fails the comparison as an infinity and a fill value do.
      if (any(.not. (abs(values) < 1.0e20_kind_phys))) then
         errmsg = 'CATChem cannot bind non-finite or fill-valued host field '//trim(name)//'.'
         errflg = 1
         return
      end if
      if (storage_size(values(1, 1)) /= storage_size(0.0_c_double)) then
         errmsg = 'CATChem host field '//trim(name)//' does not use the required double-precision storage.'
         errflg = 1
         return
      end if
      call catchem_ccpp_context_model(handle, model, status)
      if (status == CATCHEM_CONTEXT_SUCCESS) status = catchem_state_bind_met_3d_axis_checked( &
                                   model%state_mgr_ptr, trim(name)//c_null_char, c_loc(values(1, 1)), int(size(values, 1), c_int), &
                                                      int(size(values, 2), c_int), 1_c_int, int(axis, c_int))
      if (status /= 0_c_int) then
         errmsg = 'CATChem failed to bind host field '//trim(name)//' with its requested vertical axis.'
         errflg = int(status)
      else
         call write_met_field_2d(name, values, axis)
      end if
   end subroutine catchem_ccpp_bind_met_vertical

   !> \brief Write one successfully bound one-dimensional meteorology field when tracing is enabled.
   !> \param name Canonical CATChem meteorology field name.
   !> \param values Bound column values in the storage order consumed by CATChem.
   subroutine write_met_field_1d(name, values)
      character(len=*), intent(in) :: name
      real(kind_phys), intent(in) :: values(:)
      integer :: trace_status, index
      character(len=8) :: trace_switch
      call get_environment_variable('CATCHEM_MET_LEDGER', trace_switch, status=trace_status)
      if (trace_status /= 0 .or. trim(trace_switch) /= '1') return
      write (output_unit, '(a,a,a,i0,a)', advance='no') 'CATCHEM_MET_FIELD name=', trim(name), &
         ' rank=1 axis=0 columns=', size(values), ' levels=1 values='
      do index = 1, size(values)
         write (output_unit, '(es24.16,1x)', advance='no') real(values(index), c_double)
      end do
      write (output_unit, '(a)') ''
   end subroutine write_met_field_1d

   !> \brief Write one successfully bound two-dimensional meteorology field when tracing is enabled.
   !> \param name Canonical CATChem meteorology field name.
   !> \param values Bound column-by-level values in CATChem storage order.
   subroutine write_met_field_2d(name, values, axis)
      character(len=*), intent(in) :: name
      real(kind_phys), intent(in) :: values(:, :)
      integer, intent(in) :: axis
      integer :: trace_status, column, level
      character(len=8) :: trace_switch
      call get_environment_variable('CATCHEM_MET_LEDGER', trace_switch, status=trace_status)
      if (trace_status /= 0 .or. trim(trace_switch) /= '1') return
      write (output_unit, '(a,a,a,i0,a,i0,a,i0,a)', advance='no') 'CATCHEM_MET_FIELD name=', trim(name), &
         ' rank=2 axis=', axis, ' columns=', size(values, 1), ' levels=', size(values, 2), ' values='
      do column = 1, size(values, 1)
         do level = 1, size(values, 2)
            write (output_unit, '(es24.16,1x)', advance='no') real(values(column, level), c_double)
         end do
      end do
      write (output_unit, '(a)') ''
   end subroutine write_met_field_2d

   !> \brief Mark a successfully executed process boundary in the meteorology ledger.
   !> \param process Selected process name.
   !> \param interval_id Host interval identifier.
   !> \param subcycle One-based process subcycle.
   !> \param duration_seconds Duration consumed by this invocation.
   subroutine write_met_ledger_end(process, interval_id, subcycle, duration_seconds)
      character(len=*), intent(in) :: process
      integer(c_int64_t), intent(in) :: interval_id
      integer, intent(in) :: subcycle
      real(c_double), intent(in) :: duration_seconds
      integer :: trace_status
      character(len=8) :: trace_switch
      call get_environment_variable('CATCHEM_MET_LEDGER', trace_switch, status=trace_status)
      if (trace_status /= 0 .or. trim(trace_switch) /= '1') return
      write (output_unit, '(a,a,a,i0,a,i0,a,es24.16)') 'CATCHEM_MET_END process=', trim(process), &
         ' interval=', interval_id, ' subcycle=', subcycle, ' duration_seconds=', duration_seconds
   end subroutine write_met_ledger_end

   !> \brief Implements catchem ccpp register constituents for the CATChem CCPP boundary.
   !> \param handle Argument used by catchem_ccpp_register_constituents.
   !> \param props Argument used by catchem_ccpp_register_constituents.
   !> \param errmsg Argument used by catchem_ccpp_register_constituents.
   !> \param errflg Argument used by catchem_ccpp_register_constituents.
   subroutine catchem_ccpp_register_constituents(handle, props, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      type(ccpp_constituent_properties_t), intent(out) :: props(:)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(CATChem_Manifest_Species_v1) :: d
      character(len=512) :: name, standard_name, units, mixing_ratio_type
      integer(c_int) :: status
      integer :: i
      real(kind_phys) :: mw
      logical :: gas, aerosol, advected

      errmsg = ''
      errflg = 0
      if (size(props) <= 0) then
         errmsg = 'CATChem registration requires at least one configured species.'
         errflg = 1
         return
      end if
      do i = 1, size(props)
         call catchem_ccpp_context_species(handle, i, d, name, standard_name, units, status)
         if (status /= CATCHEM_CONTEXT_SUCCESS) then
            errmsg = 'CATChem registration could not read immutable manifest species metadata.'
            errflg = int(status)
            return
         end if
         gas = btest(d%flags, 0)
         aerosol = btest(d%flags, 1)
         advected = btest(d%flags, 2)
         if ((gas .and. aerosol) .or. (advected .and. .not. gas .and. .not. aerosol)) then
            errmsg = 'Advected CATChem species must have exactly one gas/aerosol classification: '//trim(name)
            errflg = 1
            return
         end if
         select case (d%air_basis)
         case (basis_dry)
            mixing_ratio_type = 'dry'
         case (basis_moist)
            mixing_ratio_type = 'moist'
         case (basis_total)
            mixing_ratio_type = 'wet'
         case default
            errmsg = 'CATChem species has no supported explicit CCPP air basis: '//trim(name)
            errflg = 1
            return
         end select
         mw = real(d%molecular_weight_kg_mol, kind_phys)
         if (gas) then
            if (.not. ieee_is_finite(mw)) then
               errmsg = 'CATChem gas species has nonfinite molar mass: '//trim(name)
               errflg = 1
               return
            end if
            if (mw <= 0.0_kind_phys) then
               errmsg = 'CATChem gas species has nonpositive molar mass: '//trim(name)
               errflg = 1
               return
            end if
         end if
         if (gas) then
            call props(i)%instantiate(std_name=trim(standard_name), long_name=trim(name), diag_name=trim(name), &
                                      units=trim(units), vertical_dim='vertical_layer_dimension', advected=advected, &
                                      default_value=0.0_kind_phys, min_value=0.0_kind_phys, molar_mass=mw, &
                                      mixing_ratio_type=trim(mixing_ratio_type), errcode=errflg, errmsg=errmsg)
         else
            call props(i)%instantiate(std_name=trim(standard_name), long_name=trim(name), diag_name=trim(name), &
                                      units=trim(units), vertical_dim='vertical_layer_dimension', advected=advected, &
                                      default_value=0.0_kind_phys, min_value=0.0_kind_phys, &
                                      mixing_ratio_type=trim(mixing_ratio_type), errcode=errflg, errmsg=errmsg)
         end if
         if (errflg /= 0) return
      end do
   end subroutine

   !> \brief Implements catchem ccpp build mapping for the CATChem CCPP boundary.
   !> \param handle Argument used by catchem_ccpp_build_mapping.
   !> \param props Argument used by catchem_ccpp_build_mapping.
   !> \param host_to_catchem Argument used by catchem_ccpp_build_mapping.
   !> \param errmsg Argument used by catchem_ccpp_build_mapping.
   !> \param errflg Argument used by catchem_ccpp_build_mapping.
   subroutine catchem_ccpp_build_mapping(handle, props, host_to_catchem, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      type(ccpp_constituent_prop_ptr_t), intent(in) :: props(:)
      integer, allocatable, intent(out) :: host_to_catchem(:)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(CATChem_Manifest_Species_v1) :: d
      character(len=512) :: name, expected_name, units, actual_name, actual_units, actual_long, actual_diag, &
                            actual_vertical
      integer(c_int) :: status
      integer :: i, j, index, property_rc, nspec
      logical :: found, advected, is_mass, is_volume, is_number, is_dry, is_moist, is_wet
      logical :: thermo_active, water_species
      real(kind_phys) :: mw, min_value, default_value

      errmsg = ''
      errflg = 0
      call catchem_ccpp_context_clear_mapping(handle, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem could not retire the previous constituent map before validation.'
         errflg = int(status)
         return
      end if
      call catchem_ccpp_context_species_count(handle, nspec, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS .or. nspec <= 0) then
         errmsg = 'CATChem mapping could not query the registered mechanism size.'
         errflg = max(1, int(status))
         return
      end if
      allocate (host_to_catchem(nspec))
      host_to_catchem = 0
      do i = 1, size(props)
         call props(i)%standard_name(actual_name, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%units(actual_units, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%long_name(actual_long, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%diagnostic_name(actual_diag, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%vertical_dimension(actual_vertical, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%is_advected(advected, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%is_mass_mixing_ratio(is_mass, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%is_volume_mixing_ratio(is_volume, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%is_number_concentration(is_number, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%is_dry(is_dry, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%is_moist(is_moist, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%is_wet(is_wet, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%is_thermo_active(thermo_active, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%is_water_species(water_species, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%minimum(min_value, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%default_value(default_value, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%molar_mass(mw, property_rc, errmsg)
         if (property_rc /= 0) then
            errflg = property_rc
            return
         end if
         call props(i)%const_index(index, property_rc, errmsg)
         if (property_rc /= 0 .or. index <= 0) then
            errmsg = 'CCPP constituent property has no positive registered 1-based index.'
            errflg = 1
            return
         end if

         do j = 1, nspec
            call catchem_ccpp_context_species(handle, j, d, name, expected_name, units, status)
            if (status /= CATCHEM_CONTEXT_SUCCESS) then
               errmsg = 'CATChem mapping could not read manifest metadata.'
               errflg = int(status)
               return
            end if
            if (trim(actual_name) /= trim(expected_name)) cycle
            if (host_to_catchem(j) /= 0) then
               errmsg = 'Two CCPP host slots share one CATChem standard name: '//trim(actual_name)
               errflg = 1
               return
            end if
            if (trim(actual_units) /= trim(units) .or. (advected .neqv. btest(d%flags, 2)) .or. &
                trim(actual_long) /= trim(name) .or. trim(actual_diag) /= trim(name) .or. &
                trim(actual_vertical) /= 'vertical_layer_dimension' .or. thermo_active .or. water_species .or. &
                abs(min_value) > tiny(1.0_kind_phys) .or. abs(default_value) > tiny(1.0_kind_phys)) then
               errmsg = 'CCPP full property signature conflicts with CATChem registration: '//trim(name)
               errflg = 1
               return
            end if
            select case (d%amount_type)
            case (amount_unspecified, amount_mass_ratio)
               found = is_mass
            case (amount_mole_fraction)
               found = is_volume
            case (amount_number)
               found = is_number
            case default
               found = .false.
            end select
            if (.not. found) then
               errmsg = 'CCPP amount type conflicts with CATChem manifest: '//trim(name)
               errflg = 1
               return
            end if
            select case (d%air_basis)
            case (basis_dry)
               found = is_dry
            case (basis_moist)
               found = is_moist
            case (basis_total)
               found = is_wet
            case default
               found = .false.
            end select
            if (.not. found) then
               errmsg = 'CCPP air basis conflicts with CATChem manifest: '//trim(name)
               errflg = 1
               return
            end if
            if (btest(d%flags, 0)) then
               if (.not. ieee_is_finite(mw)) then
                  errmsg = 'CCPP gas molar mass is nonfinite: '//trim(name)
                  errflg = 1
                  return
               end if
               if (abs(real(mw, c_double) - d%molecular_weight_kg_mol) > &
                   1.0e-10_c_double*max(1.0_c_double, abs(d%molecular_weight_kg_mol))) then
                  errmsg = 'CCPP molar mass conflicts with CATChem manifest: '//trim(name)
                  errflg = 1
                  return
               end if
            else if (mw < huge(1.0_kind_phys)) then
               errmsg = 'CCPP aerosol property unexpectedly carries a gas molar mass: '//trim(name)
               errflg = 1
               return
            end if
            host_to_catchem(j) = index
         end do
      end do
      do j = 1, nspec
         if (host_to_catchem(j) == 0) then
            call catchem_ccpp_context_species(handle, j, d, name, expected_name, units, status)
            errmsg = 'CCPP host registry is missing required CATChem constituent: '//trim(expected_name)
            errflg = max(1, int(status))
            return
         end if
      end do
      do i = 1, nspec
         if (any(host_to_catchem(1:i - 1) == host_to_catchem(i))) then
            errmsg = 'Two distinct CATChem species map to the same CCPP host slot.'
            errflg = 1
            return
         end if
      end do
      call catchem_ccpp_context_set_mapping(handle, host_to_catchem, status, size(props))
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem context rejected the instance-local constituent map.'
         errflg = int(status)
         return
      end if
   end subroutine

   !> \brief Convert the mapped CCPP constituent fields into CATChem's working units.
   !> \param handle Context that owns the CATChem species manifest.
   !> \param host_to_catchem One-based CCPP slot for each manifest species.
   !> \param host Full CCPP column, level, constituent array.
   !> \param host_density Moist-air density in kg m-3.
   !> \param dry_density Dry-air density in kg m-3.
   !> \param host_number_density Moist-air number density in molecules cm-3.
   !> \param dry_number_density Dry-air number density in molecules cm-3.
   !> \param staging Output in CATChem's column, level, species order and units.
   !> \param errmsg Error detail on failure.
   !> \param errflg Zero on success; nonzero on failure.
   subroutine catchem_ccpp_gather(handle, host_to_catchem, host, host_density, dry_density, &
                                  host_number_density, dry_number_density, staging, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      integer, intent(in) :: host_to_catchem(:)
      real(kind_phys), intent(in) :: host(:, :, :)
      real(kind_phys), intent(in) :: host_density(:, :), dry_density(:, :)
      real(kind_phys), intent(in) :: host_number_density(:, :), dry_number_density(:, :)
      real(c_double), intent(out) :: staging(:, :, :)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(CATChem_Manifest_Species_v1) :: d
      character(len=512) :: name, standard_name, units
      integer(c_int) :: cstatus, cvt_status, amount_type, air_basis
      integer :: i, slot, col, lev
      real(c_double) :: host_value, converted
      logical :: layer_converted
      errmsg = ''
      errflg = 0
      if (size(staging, 1) /= size(host, 1) .or. size(staging, 2) /= size(host, 2) .or. &
          size(staging, 3) /= size(host_to_catchem) .or. size(host_density, 1) /= size(host, 1) .or. &
          size(host_density, 2) /= size(host, 2) .or. size(dry_density, 1) /= size(host, 1) .or. &
          size(dry_density, 2) /= size(host, 2) .or. size(host_number_density, 1) /= size(host, 1) .or. &
          size(host_number_density, 2) /= size(host, 2) .or. size(dry_number_density, 1) /= size(host, 1) .or. &
          size(dry_number_density, 2) /= size(host, 2)) then
         errmsg = 'CATChem gather extents do not match host grid and manifest species.'
         errflg = 1
         return
      end if

      ! The host array is framework-owned and may contain many non-CATChem
      ! constituents.  Copy only the registered slots, in manifest order.
      do i = 1, size(host_to_catchem)
         slot = host_to_catchem(i)
         if (slot < 1 .or. slot > size(host, 3)) then
            errmsg = 'CATChem gather map contains an invalid CCPP 1-based slot.'
            errflg = 1
            return
         end if
         call catchem_ccpp_context_species(handle, i, d, name, standard_name, units, cstatus)
         if (cstatus /= CATCHEM_CONTEXT_SUCCESS) then
            errmsg = 'CATChem gather could not read species conversion metadata.'
            errflg = int(cstatus)
            return
         end if
         air_basis = int(d%air_basis, c_int)
         amount_type = int(d%amount_type, c_int)
         if (amount_type /= CATCHEM_AMOUNT_MOLE_FRACTION .and. amount_type /= CATCHEM_AMOUNT_MASS_RATIO) then
            errmsg = 'CATChem gather rejects unsupported constituent amount type: '//trim(name)
            errflg = 1
            return
         end if
         if (amount_type == CATCHEM_AMOUNT_MOLE_FRACTION .and. .not. btest(d%flags, 0)) then
            errmsg = 'Aerosol constituent cannot use a gas mole-fraction representation: '//trim(name)
            errflg = 1
            return
         end if
         ! The whole constituent in one loop, the species' branch taken once. It declines when any value does
         ! not convert; the loop below then converts one value at a time and names the one that fails.
         call catchem_ccpp_host_to_dry(btest(d%flags, 0), amount_type, air_basis, d%molecular_weight_kg_mol, &
                                       host(:, :, slot), host_density, dry_density, host_number_density, &
                                       dry_number_density, staging(:, :, i), layer_converted)
         if (layer_converted) cycle
         do lev = 1, size(host, 2)
            do col = 1, size(host, 1)
               ! FV3 tracer transport can leave small negative mixing ratios in
               ! the host state before the dycore filler. Mass/mole fractions are
               ! physically nonnegative, so clamp numerical-noise negatives to
               ! zero at the import boundary (consistent with the dycore filler).
               host_value = max(0.0_c_double, real(host(col, lev, slot), c_double))
               if (btest(d%flags, 0)) then
                  if (amount_type == CATCHEM_AMOUNT_MASS_RATIO) then
                     call catchem_gas_mass_ratio_to_dry_ppmv(host_value, amount_type, air_basis, &
                                                             d%molecular_weight_kg_mol, real(host_density(col, lev), c_double), &
                                                             real(dry_density(col, lev), c_double), converted, cvt_status)
                  else
                     call catchem_host_ppmv_to_dry(host_value, amount_type, air_basis, &
                                      real(host_number_density(col, lev), c_double), real(dry_number_density(col, lev), c_double), &
                                                   converted, cvt_status)
                  end if
               else
                  call catchem_aerosol_mass_ratio_to_dry_ug_kg(host_value, amount_type, air_basis, &
                               real(host_density(col, lev), c_double), real(dry_density(col, lev), c_double), converted, cvt_status)
               end if
               if (cvt_status /= CATCHEM_CONVERSION_OK .or. .not. ieee_is_finite(converted)) then
                  write(errmsg, '(a,a,a,es14.6)') &
                     'CATChem physical conversion failed for constituent ', trim(name), &
                     ' host_value=', host_value
                  errflg = 1
                  return
               end if
               staging(col, lev, i) = converted
            end do
         end do
      end do
   end subroutine

   !> \brief Implements catchem ccpp convert to host for the CATChem CCPP boundary.
   !> \param handle Argument used by catchem_ccpp_convert_to_host.
   !> \param host_to_catchem Argument used by catchem_ccpp_convert_to_host.
   !> \param canonical Argument used by catchem_ccpp_convert_to_host.
   !> \param host_density Argument used by catchem_ccpp_convert_to_host.
   !> \param dry_density Argument used by catchem_ccpp_convert_to_host.
   subroutine catchem_ccpp_convert_to_host(handle, host_to_catchem, canonical, host_density, dry_density, &
                                           host_number_density, dry_number_density, host_candidate, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      integer, intent(in) :: host_to_catchem(:)
      real(c_double), intent(in) :: canonical(:, :, :)
      real(kind_phys), intent(in) :: host_density(:, :), dry_density(:, :)
      real(kind_phys), intent(in) :: host_number_density(:, :), dry_number_density(:, :)
      real(kind_phys), intent(inout) :: host_candidate(:, :, :)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(CATChem_Manifest_Species_v1) :: d
      character(len=512) :: name, standard_name, units
      integer(c_int) :: cstatus, cvt_status, amount_type, air_basis
      integer :: i, slot, col, lev
      real(c_double) :: value, converted
      real(kind_phys), allocatable :: output_candidate(:, :, :)
      integer :: allocation_status

      errmsg = ''
      errflg = 0
      if (size(host_to_catchem) <= 0 .or. size(canonical, 3) <= 0) then
         errmsg = 'CATChem output conversion requires at least one mapped species.'
         errflg = 1
         return
      end if
      if (size(host_candidate, 1) /= size(canonical, 1) .or. size(host_candidate, 2) /= size(canonical, 2) .or. &
          size(host_to_catchem) /= size(canonical, 3) .or. &
          size(host_density, 1) /= size(canonical, 1) .or. size(host_density, 2) /= size(canonical, 2) .or. &
          size(dry_density, 1) /= size(canonical, 1) .or. size(dry_density, 2) /= size(canonical, 2) .or. &
          size(host_number_density, 1) /= size(canonical, 1) .or. size(host_number_density, 2) /= size(canonical, 2) .or. &
          size(dry_number_density, 1) /= size(canonical, 1) .or. size(dry_number_density, 2) /= size(canonical, 2)) then
         errmsg = 'CATChem output conversion extents do not match the mapped host and canonical arrays.'
         errflg = 1
         return
      end if
      if (any(host_to_catchem <= 0) .or. maxval(host_to_catchem) > size(host_candidate, 3)) then
         errmsg = 'CATChem output map contains an invalid CCPP 1-based slot.'
         errflg = 1
         return
      end if
      allocate (output_candidate, source=host_candidate, stat=allocation_status)
      if (allocation_status /= 0) then
         errmsg = 'CATChem output conversion could not allocate atomic candidate storage.'
         errflg = 1
         return
      end if
      do i = 1, size(host_to_catchem)
         slot = host_to_catchem(i)
         if (slot < 1 .or. slot > size(host_candidate, 3)) then
            errmsg = 'CATChem output map contains an invalid CCPP 1-based slot.'
            errflg = 1
            return
         end if
         call catchem_ccpp_context_species(handle, i, d, name, standard_name, units, cstatus)
         if (cstatus /= CATCHEM_CONTEXT_SUCCESS) then
            errmsg = 'CATChem output conversion could not read species metadata.'
            errflg = int(cstatus)
            return
         end if
         amount_type = int(d%amount_type, c_int)
         air_basis = int(d%air_basis, c_int)
         do lev = 1, size(canonical, 2)
            do col = 1, size(canonical, 1)
               value = canonical(col, lev, i)
               if (.not. ieee_is_finite(value)) then
                  errmsg = 'CATChem output contains a nonfinite value: '//trim(name)
                  errflg = 1
                  return
               end if
               if (value < 0.0_c_double) then
                  errmsg = 'CATChem output contains a negative or nonfinite value: '//trim(name)
                  errflg = 1
                  return
               end if
               call canonical_to_host_value(value, btest(d%flags, 0), amount_type, air_basis, d%molecular_weight_kg_mol, &
                                            host_density(col, lev), dry_density(col, lev), host_number_density(col, lev), &
                                            dry_number_density(col, lev), converted, cvt_status)
               if (cvt_status /= CATCHEM_CONVERSION_OK .or. .not. ieee_is_finite(converted)) then
                  errmsg = 'CATChem output conversion failed for constituent '//trim(name)
                  errflg = 1
                  return
               end if
               if (converted > real(huge(0.0_kind_phys), c_double)) then
                  errmsg = 'Converted host output exceeds the representable host kind: '//trim(name)
                  errflg = 1
                  return
               end if
               output_candidate(col, lev, slot) = real(converted, kind_phys)
               if (.not. ieee_is_finite(output_candidate(col, lev, slot))) then
                  errmsg = 'Converted host output is nonfinite for constituent '//trim(name)
                  errflg = 1
                  return
               end if
            end do
         end do
      end do
      host_candidate = output_candidate
   end subroutine

   !> \brief Convert one constituent from host units to CATChem's, every cell in one loop.
   !! The arithmetic is that of catchem_gas_mass_ratio_to_dry_ppmv, catchem_host_ppmv_to_dry and
   !! catchem_aerosol_mass_ratio_to_dry_ug_kg, in their order of operations, so a converted layer has their
   !! bits; negative host values are taken as zero, as catchem_ccpp_gather takes them. Nothing is reported
   !! about a value that does not convert: the caller converts the layer one value at a time to find it.
   !> \param gas True for a gas, false for an aerosol.
   !> \param amount_type The host's amount type for this constituent.
   !> \param air_basis The host's air basis for this constituent.
   !> \param molecular_weight_kg_mol Molecular weight, used for a gas held as a mass ratio.
   !> \param host The constituent in host units (column, level).
   !> \param host_density Moist-air mass density.
   !> \param dry_density Dry-air mass density.
   !> \param host_number_density Moist-air number density.
   !> \param dry_number_density Dry-air number density.
   !> \param converted The constituent in CATChem's units: dry ppmv for a gas, dry ug kg-1 for an aerosol.
   !> \param ok True when every value converted; false leaves converted undefined.
   subroutine catchem_ccpp_host_to_dry(gas, amount_type, air_basis, molecular_weight_kg_mol, host, host_density, &
                                       dry_density, host_number_density, dry_number_density, converted, ok)
      logical, intent(in) :: gas
      integer(c_int), intent(in) :: amount_type, air_basis
      real(c_double), intent(in) :: molecular_weight_kg_mol
      real(kind_phys), intent(in) :: host(:, :), host_density(:, :), dry_density(:, :)
      real(kind_phys), intent(in) :: host_number_density(:, :), dry_number_density(:, :)
      real(c_double), intent(out) :: converted(:, :)
      logical, intent(out) :: ok
      real(c_double), parameter :: largest = huge(1.0_c_double)
      real(c_double) :: host_value, dry_ratio, moist, dry, value
      logical :: dry_basis, bad
      integer :: col, lev

      ok = .false.
      dry_basis = air_basis == CATCHEM_AIR_DRY
      if (.not. dry_basis .and. air_basis /= CATCHEM_AIR_MOIST .and. air_basis /= CATCHEM_AIR_TOTAL_CONDENSATE) return
      bad = .false.
      if (amount_type == CATCHEM_AMOUNT_MASS_RATIO) then
         if (gas) then
            if (.not. ieee_is_finite(molecular_weight_kg_mol)) return
            if (molecular_weight_kg_mol <= 0.0_c_double) return
         end if
         do lev = 1, size(host, 2)
            do col = 1, size(host, 1)
               host_value = max(0.0_c_double, real(host(col, lev), c_double))
               if (dry_basis) then
                  dry_ratio = host_value
               else
                  moist = real(host_density(col, lev), c_double)
                  dry = real(dry_density(col, lev), c_double)
                  ! A comparison is false for a NaN, so this also refuses one.
                  if (.not. (moist > 0.0_c_double .and. moist <= largest .and. dry > 0.0_c_double .and. dry <= largest)) &
                     bad = .true.
                  dry_ratio = (host_value*moist)/dry
               end if
               if (gas) then
                  value = ((dry_ratio*M_DRY_AIR_KG_MOL)/molecular_weight_kg_mol)*1.0e6_c_double
               else
                  value = dry_ratio*1.0e9_c_double
               end if
               if (.not. (value <= largest)) bad = .true.
               converted(col, lev) = value
            end do
         end do
      else if (amount_type == CATCHEM_AMOUNT_MOLE_FRACTION) then
         if (.not. gas) return
         do lev = 1, size(host, 2)
            do col = 1, size(host, 1)
               host_value = max(0.0_c_double, real(host(col, lev), c_double))
               if (dry_basis) then
                  value = host_value
               else
                  moist = real(host_number_density(col, lev), c_double)
                  dry = real(dry_number_density(col, lev), c_double)
                  if (.not. (moist > 0.0_c_double .and. moist <= largest .and. dry > 0.0_c_double .and. dry <= largest)) &
                     bad = .true.
                  value = (host_value*moist)/dry
               end if
               if (.not. (value <= largest)) bad = .true.
               converted(col, lev) = value
            end do
         end do
      else
         return
      end if
      ok = .not. bad
   end subroutine catchem_ccpp_host_to_dry

   !> \brief Convert one value from CATChem's units to the host's.
   !> \param value Value in CATChem's units: dry ppmv for a gas, dry ug kg-1 for an aerosol.
   !> \param gas True for a gas.
   !> \param amount_type The host's amount type for this constituent.
   !> \param air_basis The host's air basis for this constituent.
   !> \param molecular_weight_kg_mol Molecular weight, used for a gas held as a mass ratio.
   !> \param host_density Moist-air mass density.
   !> \param dry_density Dry-air mass density.
   !> \param host_number_density Moist-air number density.
   !> \param dry_number_density Dry-air number density.
   !> \param converted The value in host units; zero on failure.
   !> \param status CATCHEM_CONVERSION_OK on success.
   subroutine canonical_to_host_value(value, gas, amount_type, air_basis, molecular_weight_kg_mol, host_density, &
                                      dry_density, host_number_density, dry_number_density, converted, status)
      real(c_double), intent(in) :: value, molecular_weight_kg_mol
      logical, intent(in) :: gas
      integer(c_int), intent(in) :: amount_type, air_basis
      real(kind_phys), intent(in) :: host_density, dry_density, host_number_density, dry_number_density
      real(c_double), intent(out) :: converted
      integer(c_int), intent(out) :: status
      real(c_double) :: dry_ratio
      converted = 0.0_c_double
      status = 1_c_int
      if (gas) then
         if (amount_type == CATCHEM_AMOUNT_MOLE_FRACTION) then
            select case (air_basis)
            case (CATCHEM_AIR_DRY)
               converted = value
               status = CATCHEM_CONVERSION_OK
            case (CATCHEM_AIR_MOIST, CATCHEM_AIR_TOTAL_CONDENSATE)
               if (.not. ieee_is_finite(real(host_number_density, c_double)) .or. &
                   .not. ieee_is_finite(real(dry_number_density, c_double))) return
               if (host_number_density <= 0.0_kind_phys .or. dry_number_density <= 0.0_kind_phys) return
               converted = value*real(dry_number_density, c_double)/real(host_number_density, c_double)
               if (ieee_is_finite(converted)) status = CATCHEM_CONVERSION_OK
            end select
         else if (amount_type == CATCHEM_AMOUNT_MASS_RATIO) then
            call catchem_dry_ppmv_to_gas_mass_ratio(value, amount_type, molecular_weight_kg_mol, dry_ratio, status)
            if (status == CATCHEM_CONVERSION_OK) then
               call convert_dry_mass_ratio_to_host(dry_ratio, air_basis, host_density, dry_density, converted, status)
            end if
         end if
      else if (amount_type == CATCHEM_AMOUNT_MASS_RATIO) then
         dry_ratio = value*1.0e-9_c_double
         call convert_dry_mass_ratio_to_host(dry_ratio, air_basis, host_density, dry_density, converted, status)
      end if
   end subroutine canonical_to_host_value

   !> \brief Report whether the drivers' debug checks are on (environment variable CATCHEM_CCPP_DEBUG=1).
   !! Off by default. On, every process's result is scanned for nonfinite values as it is produced, every
   !! scheme joining a group checks the host constituents are still the ones the group was gathered from,
   !! and the process drivers write their largest constituent change.
   !> \return True when the debug checks are on.
   logical function catchem_ccpp_debug()
      character(len=8) :: switch
      integer :: status
      if (debug_switch == 0) then
         call get_environment_variable('CATCHEM_CCPP_DEBUG', switch, status=status)
         debug_switch = merge(2, 1, status == 0 .and. trim(switch) == '1')
      end if
      catchem_ccpp_debug = debug_switch == 2
   end function catchem_ccpp_debug

   !> \brief Identify the mapped host constituents by their bits, to tell whether anything wrote them.
   !> \param host Full host constituent array.
   !> \param host_map One-based CCPP slot for each CATChem species.
   !> \return A 64-bit checksum over the mapped values in storage order.
   pure function host_checksum(host, host_map) result(checksum)
      real(kind_phys), intent(in) :: host(:, :, :)
      integer, intent(in) :: host_map(:)
      integer(c_int64_t) :: checksum
      integer :: i, col, lev, slot
      checksum = 0_c_int64_t
      do i = 1, size(host_map)
         slot = host_map(i)
         do lev = 1, size(host, 2)
            do col = 1, size(host, 1)
               checksum = ieor(ishftc(checksum, 7), transfer(real(host(col, lev, slot), c_double), 0_c_int64_t))
            end do
         end do
      end do
   end function host_checksum

   !> \brief Give a process scheme the constituents in CATChem's units, converting them once per suite group.
   !! The first scheme of a group to call this gathers the host's mapped constituents into the context
   !! (one conversion of every mapped value); every later scheme of the group gets the same storage, holding
   !! what the earlier processes left. catchem_ccpp_group_publish, called by the group's closing scheme,
   !! writes the result to the host. Nothing else may write the mapped host constituents in between: the
   !! closing call refuses a host that changed.
   !> \param handle Context owning the state.
   !> \param token Token of the open host interval.
   !> \param host_map One-based CCPP slot for each CATChem species.
   !> \param host Full host constituent array: every column of the context, in one call.
   !> \param host_density Moist-air mass density.
   !> \param dry_density Dry-air mass density.
   !> \param host_number_density Moist-air number density.
   !> \param dry_number_density Dry-air number density.
   !> \param state The group's constituents in CATChem's column, level, species order and units. Null on
   !!        failure, and when join_only is set and no group is open.
   !> \param errmsg Error detail on failure.
   !> \param errflg Zero on success; nonzero on failure.
   !> \param join_only When true, never open a group: only return the state of one already open. For a
   !!        scheme that does not change the constituents, such as photolysis.
   subroutine catchem_ccpp_group_state(handle, token, host_map, host, host_density, dry_density, host_number_density, &
                                       dry_number_density, state, errmsg, errflg, join_only)
      type(ccpp_context_handle), intent(in) :: handle
      integer(c_int64_t), intent(in) :: token
      integer, intent(in) :: host_map(:)
      real(kind_phys), intent(in) :: host(:, :, :)
      real(kind_phys), intent(in) :: host_density(:, :), dry_density(:, :)
      real(kind_phys), intent(in) :: host_number_density(:, :), dry_number_density(:, :)
      real(c_double), pointer, contiguous, intent(out) :: state(:, :, :)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      logical, optional, intent(in) :: join_only
      real(c_double), pointer, contiguous :: baseline(:, :, :), working(:, :, :), tendency(:, :, :), density(:, :, :)
      integer(c_int64_t), pointer :: checksum
      integer(c_int) :: status, ignored
      logical :: already_open, joining
      character(len=160) :: detail

      errmsg = ''
      errflg = 0
      nullify (state)
      joining = .false.
      if (present(join_only)) joining = join_only
      call catchem_ccpp_context_buffers(handle, baseline, working, tendency, status)
      if (status == CATCHEM_CONTEXT_SUCCESS) call catchem_ccpp_context_group_buffers(handle, density, checksum, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem group exchange received an absent or stale context.'
         errflg = int(status)
         return
      end if
      ! The context holds one state for all of its columns, so a host that hands the group a block of
      ! them cannot be served: refuse it before anything is opened.
      if (size(host, 1) /= size(working, 1) .or. size(host, 2) /= size(working, 2)) then
         ! Written to a buffer of its own: an internal write to a shorter errmsg would be a runtime error.
         write (detail, '(a,i0,a,i0,a,i0,a,i0,a)') 'the host passed ', size(host, 1), ' columns by ', size(host, 2), &
            ' levels and the context holds ', size(working, 1), ' by ', size(working, 2), '.'
         errmsg = 'CATChem''s group exchange needs all of the context''s columns in one call: '//trim(detail)
         errflg = 1
         return
      end if
      if (size(host_map) /= size(working, 3)) then
         errmsg = 'CATChem''s group exchange map does not match the context''s species.'
         errflg = 1
         return
      end if
      if (joining) then
         call catchem_ccpp_context_group_is_open(handle, token, already_open, status)
         if (status /= CATCHEM_CONTEXT_SUCCESS) then
            errmsg = 'CATChem group exchange could not inspect the context.'
            errflg = int(status)
            return
         end if
         if (.not. already_open) return
      else
         call catchem_ccpp_context_group_begin(handle, token, already_open, status)
         if (status /= CATCHEM_CONTEXT_SUCCESS) then
            errmsg = 'CATChem cannot open a group exchange: the host interval is not open with this token, or a '// &
                     'contribution or another interval''s group is pending.'
            errflg = int(status)
            return
         end if
      end if
      if (already_open) then
         if (catchem_ccpp_debug()) then
            if (host_checksum(host, host_map) /= checksum) then
               errmsg = 'CATChem''s host constituents changed between the group''s first scheme and this one; '// &
                        'only CATChem''s schemes may write them inside a CATChem group.'
               errflg = 1
               return
            end if
         end if
         state => working
         return
      end if

      ! The group's one conversion of the host constituents to CATChem's units.
      call catchem_ccpp_gather(handle, host_map, host, host_density, dry_density, host_number_density, &
                               dry_number_density, working, errmsg, errflg)
      if (errflg /= 0) then
         call catchem_ccpp_context_group_end(handle, token, ignored)
         return
      end if
      baseline = working
      density(:, :, group_host_density) = real(host_density, c_double)
      density(:, :, group_dry_density) = real(dry_density, c_double)
      density(:, :, group_host_number_density) = real(host_number_density, c_double)
      density(:, :, group_dry_number_density) = real(dry_number_density, c_double)
      checksum = host_checksum(host, host_map)
      state => working
   end subroutine catchem_ccpp_group_state

   !> \brief Write a group's result to the host: the closing call of a group exchange.
   !! Every cell a process of the group changed is converted to host units and written, and the change is
   !! added to the host's tendency array, so that array ends holding the group's whole increment. A cell no
   !! process changed is not written, so it keeps its bits (a round trip through CATChem's units would not).
   !! The publication is whole: a value that cannot be converted leaves the host untouched. With no group
   !! open the call does nothing.
   !> \param handle Context owning the state.
   !> \param token Token of the open host interval.
   !> \param host_map One-based CCPP slot for each CATChem species.
   !> \param host_constituents Full host constituent array, updated on success.
   !> \param host_tendency Host tendency array, which gains each written cell's increment.
   !> \param published True when a group was open and its result is now in the host.
   !> \param max_increment Largest absolute change written, in host units.
   !> \param errmsg Error detail on failure.
   !> \param errflg Zero on success; nonzero on failure.
   subroutine catchem_ccpp_group_publish(handle, token, host_map, host_constituents, host_tendency, published, &
                                         max_increment, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      integer(c_int64_t), intent(in) :: token
      integer, intent(in) :: host_map(:)
      real(kind_phys), intent(inout) :: host_constituents(:, :, :)
      real(kind_phys), intent(inout) :: host_tendency(:, :, :)
      logical, intent(out) :: published
      real(c_double), intent(out) :: max_increment
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      real(c_double), pointer, contiguous :: baseline(:, :, :), working(:, :, :), candidate(:, :, :), density(:, :, :)
      integer(c_int64_t), pointer :: checksum
      type(CATChem_Manifest_Species_v1) :: d
      character(len=512) :: name, standard_name, units
      integer(c_int) :: status, cvt_status, amount_type, air_basis, ignored
      integer :: i, col, lev, slot
      real(c_double) :: value, converted, added
      real(kind_phys) :: updated, increment
      logical :: open, gas

      errmsg = ''
      errflg = 0
      published = .false.
      max_increment = 0.0_c_double
      call catchem_ccpp_context_group_is_open(handle, token, open, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem''s closing scheme received an absent or stale context.'
         errflg = int(status)
         return
      end if
      if (.not. open) return
      call catchem_ccpp_context_buffers(handle, baseline, working, candidate, status)
      if (status == CATCHEM_CONTEXT_SUCCESS) call catchem_ccpp_context_group_buffers(handle, density, checksum, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem''s closing scheme could not access the group''s state.'
         errflg = int(status)
         return
      end if
      ! From here the group ends whatever happens: a refused publication must not be joined by a later scheme.
      call catchem_ccpp_context_group_end(handle, token, ignored)
      if (size(host_map) /= size(working, 3) .or. size(host_map) <= 0) then
         errmsg = 'CATChem''s closing scheme map does not match the context''s species.'
         errflg = 1
         return
      end if
      if (any(host_map < 1) .or. maxval(host_map) > size(host_constituents, 3) .or. &
          maxval(host_map) > size(host_tendency, 3)) then
         errmsg = 'CATChem''s closing scheme map contains an invalid CCPP 1-based slot.'
         errflg = 1
         return
      end if
      if (size(host_constituents, 1) /= size(working, 1) .or. size(host_constituents, 2) /= size(working, 2) .or. &
          size(host_tendency, 1) /= size(working, 1) .or. size(host_tendency, 2) /= size(working, 2)) then
         errmsg = 'CATChem''s closing scheme needs all of the context''s columns in one call: the host state or '// &
                  'tendency extents do not match the group''s state.'
         errflg = 1
         return
      end if
      if (host_checksum(host_constituents, host_map) /= checksum) then
         errmsg = 'CATChem''s host constituents changed between the group''s first scheme and its closing scheme; '// &
                  'only CATChem''s schemes may write them inside a CATChem group. Nothing was published.'
         errflg = 1
         return
      end if

      ! First pass: convert and check every changed cell into the context's spare buffer. Nothing of the
      ! host is written until every one has passed.
      do i = 1, size(host_map)
         slot = host_map(i)
         call catchem_ccpp_context_species(handle, i, d, name, standard_name, units, status)
         if (status /= CATCHEM_CONTEXT_SUCCESS) then
            errmsg = 'CATChem''s closing scheme could not read species metadata.'
            errflg = int(status)
            return
         end if
         amount_type = int(d%amount_type, c_int)
         air_basis = int(d%air_basis, c_int)
         gas = btest(d%flags, 0)
         do lev = 1, size(working, 2)
            do col = 1, size(working, 1)
               value = working(col, lev, i)
               if (value == baseline(col, lev, i)) cycle
               if (.not. ieee_is_finite(value)) then
                  errmsg = 'CATChem output contains a nonfinite value: '//trim(name)
                  errflg = 1
                  return
               end if
               if (value < 0.0_c_double) then
                  errmsg = 'CATChem output contains a negative value: '//trim(name)
                  errflg = 1
                  return
               end if
               call canonical_to_host_value(value, gas, amount_type, air_basis, d%molecular_weight_kg_mol, &
                                            real(density(col, lev, group_host_density), kind_phys), &
                                            real(density(col, lev, group_dry_density), kind_phys), &
                                            real(density(col, lev, group_host_number_density), kind_phys), &
                                            real(density(col, lev, group_dry_number_density), kind_phys), &
                                            converted, cvt_status)
               if (cvt_status /= CATCHEM_CONVERSION_OK .or. .not. ieee_is_finite(converted)) then
                  errmsg = 'CATChem output conversion failed for constituent '//trim(name)
                  errflg = 1
                  return
               end if
               if (converted > real(huge(0.0_kind_phys), c_double)) then
                  errmsg = 'Converted host output exceeds the representable host kind: '//trim(name)
                  errflg = 1
                  return
               end if
               added = real(host_tendency(col, lev, slot), c_double) + &
                       (converted - real(host_constituents(col, lev, slot), c_double))
               if (.not. ieee_is_finite(added) .or. abs(added) > real(huge(0.0_kind_phys), c_double)) then
                  errmsg = 'CATChem''s increment is not representable in the host tendency: '//trim(name)
                  errflg = 1
                  return
               end if
               candidate(col, lev, i) = converted
            end do
         end do
      end do

      ! Second pass: write the changed cells.
      do i = 1, size(host_map)
         slot = host_map(i)
         do lev = 1, size(working, 2)
            do col = 1, size(working, 1)
               if (working(col, lev, i) == baseline(col, lev, i)) cycle
               updated = real(candidate(col, lev, i), kind_phys)
               increment = updated - host_constituents(col, lev, slot)
               host_tendency(col, lev, slot) = host_tendency(col, lev, slot) + increment
               host_constituents(col, lev, slot) = updated
               max_increment = max(max_increment, abs(real(increment, c_double)))
            end do
         end do
      end do
      published = .true.
   end subroutine catchem_ccpp_group_publish

   !> \brief Implements convert dry mass ratio to host for the CATChem CCPP boundary.
   !> \param dry_ratio Argument used by convert_dry_mass_ratio_to_host.
   !> \param air_basis Argument used by convert_dry_mass_ratio_to_host.
   !> \param host_density Argument used by convert_dry_mass_ratio_to_host.
   !> \param dry_density Argument used by convert_dry_mass_ratio_to_host.
   !> \param host_ratio Argument used by convert_dry_mass_ratio_to_host.
   !> \param status Argument used by convert_dry_mass_ratio_to_host.
   subroutine convert_dry_mass_ratio_to_host(dry_ratio, air_basis, host_density, dry_density, host_ratio, status)
      real(c_double), intent(in) :: dry_ratio
      integer(c_int), intent(in) :: air_basis
      real(kind_phys), intent(in) :: host_density, dry_density
      real(c_double), intent(out) :: host_ratio
      integer(c_int), intent(out) :: status
      host_ratio = 0.0_c_double
      status = 1_c_int
      select case (air_basis)
      case (CATCHEM_AIR_DRY)
         host_ratio = dry_ratio
      case (CATCHEM_AIR_MOIST, CATCHEM_AIR_TOTAL_CONDENSATE)
         if (.not. ieee_is_finite(real(host_density, c_double))) return
         if (.not. ieee_is_finite(real(dry_density, c_double))) return
         if (host_density <= 0.0_kind_phys .or. dry_density <= 0.0_kind_phys) return
         host_ratio = dry_ratio*real(dry_density, c_double)/real(host_density, c_double)
      case default
         return
      end select
      if (.not. ieee_is_finite(host_ratio)) then
         host_ratio = 0.0_c_double
         return
      end if
      status = CATCHEM_CONVERSION_OK
   end subroutine

   !> \brief Run one selected process against the current imported host state.
   !> \param handle Context owning the model and CCPP mapping.
   !> \param host_map One-based CCPP slot for each CATChem species.
   !> \param staging In/out CATChem column, level, species array.
   !> \param interval_id Host physics interval identity.
   !> \param site SCM site or host location name.
   !> \param subcycle One-based process invocation within the interval.
   !> \param process Registered CATChem process name.
   !> \param duration_seconds Physical duration of this process invocation.
   !> \param operation_status Status returned by the CATChem operation.
   !> \param publication_eligible True when the result may be staged for publication.
   !> \param import_generation Identifier of the host input generation used.
   !> \param errmsg Error detail on failure.
   !> \param errflg Zero on success; nonzero on failure.
   !> \param in_group True when staging is the state of an open group exchange (catchem_ccpp_group_state).
   subroutine catchem_ccpp_run_selected(handle, host_map, staging, interval_id, site, subcycle, process, &
                                        duration_seconds, operation_status, publication_eligible, import_generation, &
                                        errmsg, errflg, in_group)
      type(ccpp_context_handle), intent(in) :: handle
      integer, intent(in) :: host_map(:), subcycle
      real(c_double), intent(inout), target, contiguous :: staging(:, :, :)
      logical, optional, intent(in) :: in_group
      integer(c_int64_t), intent(in) :: interval_id
      character(len=*), intent(in) :: site, process
      real(c_double), intent(in) :: duration_seconds
      integer(c_int), intent(out) :: operation_status
      logical, intent(out) :: publication_eligible
      integer(c_int64_t), intent(out) :: import_generation
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg
      type(CATChem_Model), pointer :: model
      integer(c_int) :: status
      integer, allocatable :: registered_map(:)
      integer :: i, j
      logical :: on_group_state

      errmsg = ''
      errflg = 0
      on_group_state = .false.
      if (present(in_group)) on_group_state = in_group
      operation_status = 0_c_int
      publication_eligible = .false.
      import_generation = 0_c_int64_t
      call catchem_ccpp_context_get_mapping(handle, registered_map, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem dispatch requires a valid context-owned constituent map.'
         errflg = int(status)
         return
      end if
      if (size(registered_map) /= size(host_map)) then
         errmsg = 'CATChem dispatch map differs from the context-owned registration map.'
         errflg = 1
         return
      end if
      if (any(registered_map /= host_map)) then
         errmsg = 'CATChem dispatch map differs from the context-owned registration map.'
         errflg = 1
         return
      end if

      ! Refuse an unregistered or aliased map before exposing the staging buffer
      ! to the core.  The map must be the one validated during scheme init.
      if (size(host_map) /= size(staging, 3)) then
         errmsg = 'CATChem dispatch map extent does not match the staged species extent.'
         errflg = 1
         return
      end if
      do i = 1, size(host_map)
         if (host_map(i) <= 0) then
            errmsg = 'CATChem dispatch map contains a nonpositive CCPP index.'
            errflg = 1
            return
         end if
         do j = 1, i - 1
            if (host_map(i) == host_map(j)) then
               errmsg = 'Two CATChem species map to one physical CCPP constituent slot.'
               errflg = 1
               return
            end if
         end do
      end do
      call catchem_ccpp_context_model(handle, model, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem dispatch received an absent or stale context.'
         errflg = int(status)
         return
      end if
      status = catchem_state_bind_unified_chemistry_checked(model%state_mgr_ptr, &
                  c_loc(staging(1, 1, 1)), int(size(staging, 1), c_int), int(size(staging, 2), c_int), int(size(staging, 3), c_int))
      if (status /= 0_c_int) then
         errmsg = 'CATChem failed to bind the checked unified constituent input.'
         errflg = int(status)
         return
      end if

      ! The core mutates only CATChem's staging array.  Publication remains a
      ! separate, validated host-update step after this routine succeeds.
      call model%run_selected_process(interval_id, site, int(subcycle, c_int32_t), process, duration_seconds, &
                                      operation_status, publication_eligible, import_generation, errflg)
      if (errflg /= 0) then
         errmsg = model%last_error
         return
      end if
      if (.not. publication_eligible) then
         errmsg = 'CATChem selected dispatch did not produce a publishable result.'
         errflg = 1
         return
      end if
      if (on_group_state) then
         ! The result is already in the group's state, and the group's closing scheme checks every value it
         ! converts. Scanning here as well is the debug option: it names the process that produced the value.
         if (catchem_ccpp_debug()) then
            if (any(.not. ieee_is_finite(staging))) then
               errmsg = 'CATChem process '//trim(process)//' left a nonfinite value in the group''s state.'
               errflg = 1
               return
            end if
         end if
         call write_met_ledger_end(process, interval_id, subcycle, duration_seconds)
         return
      end if
      if (any(.not. ieee_is_finite(staging))) then
         errmsg = 'CATChem output staging contains a nonfinite value; no output was published.'
         errflg = 1
         return
      end if
      call catchem_ccpp_context_stage(handle, staging, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem context rejected the validated output staging.'
         errflg = int(status)
      else
         call write_met_ledger_end(process, interval_id, subcycle, duration_seconds)
      end if
   end subroutine
end module catchem_ccpp_adapter
