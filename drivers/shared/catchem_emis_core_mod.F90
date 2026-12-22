!> \file catchem_emis_core_mod.F90
!! \brief What the emission step asks of the core, for every driver.
!!
!! \details
!! The emission step itself (catchem_emis_apply_mod) takes plain arrays and knows nothing of the core. A driver
!! still has to ask the core three things before it can call it: which categories and fields the emission
!! configuration holds, which tracers a field maps to, and the biomass-burning limiter, which reads the core's
!! optics tables. Those questions are the same for the NUOPC cap and the CCPP emission scheme, so they are
!! asked here once. No ESMF and no CCPP; the module calls the core's C interface and is built into the CATChem
!! API library, which links the core.
module catchem_emis_core_mod
   use iso_c_binding, only: c_ptr, c_char, c_int, c_double, c_null_char, c_associated
   use catchem_bridge_error, only: CC_SUCCESS, CC_FAILURE
   use catchem_emis_apply_mod, only: ek => catchem_emis_kind, catchem_emis_rule_t, catchem_emis_target_t
   implicit none
   private

   public :: catchem_emis_core_active
   public :: catchem_emis_core_category_count, catchem_emis_core_category
   public :: catchem_emis_core_field_count, catchem_emis_core_field
   public :: catchem_emis_core_category_rule
   public :: catchem_emis_core_targets, catchem_emis_core_met_target
   public :: catchem_emis_mie_init, catchem_emis_mie_factor, catchem_emis_mie_release

   !> Length of a category, field or species name
   integer, parameter, public :: CATCHEM_EMIS_NAME_LEN = 64

   !> The optics tables of the biomass-burning limiter: one handle per process, 0 while not loaded
   integer(c_int), save :: emis_mie_handle = 0_c_int

   interface
      integer(c_int) function catchem_config_has_emission_mapping(core_ptr) bind(C, name="catchem_config_has_emission_mapping")
         import :: c_ptr, c_int
         type(c_ptr), value :: core_ptr
      end function

      integer(c_int) function catchem_config_get_emission_category_count(core_ptr) &
         bind(C, name="catchem_config_get_emission_category_count")
         import :: c_ptr, c_int
         type(c_ptr), value :: core_ptr
      end function

      subroutine catchem_config_get_emission_category_name_at(core_ptr, index, name_out, max_len) &
         bind(C, name="catchem_config_get_emission_category_name_at")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         integer(c_int), value :: index
         character(kind=c_char), intent(out) :: name_out(*)
         integer(c_int), value :: max_len
      end subroutine

      integer(c_int) function catchem_config_is_emission_category_active(core_ptr, category_name) &
         bind(C, name="catchem_config_is_emission_category_active")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(in) :: category_name(*)
      end function

      integer(c_int) function catchem_config_get_emission_field_count(core_ptr, category_name) &
         bind(C, name="catchem_config_get_emission_field_count")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(in) :: category_name(*)
      end function

      subroutine catchem_config_get_emission_field_name_at(core_ptr, category_name, field_idx, name_out, max_len) &
         bind(C, name="catchem_config_get_emission_field_name_at")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(in) :: category_name(*)
         integer(c_int), value :: field_idx
         character(kind=c_char), intent(out) :: name_out(*)
         integer(c_int), value :: max_len
      end subroutine

      subroutine catchem_config_get_emission_field_units(core_ptr, category_name, field_name, units_out, max_len) &
         bind(C, name="catchem_config_get_emission_field_units")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(in) :: category_name(*)
         character(kind=c_char), intent(in) :: field_name(*)
         character(kind=c_char), intent(out) :: units_out(*)
         integer(c_int), value :: max_len
      end subroutine

      integer(c_int) function catchem_config_get_emission_species_map_count(core_ptr, category_name, field_name) &
         bind(C, name="catchem_config_get_emission_species_map_count")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(in) :: category_name(*)
         character(kind=c_char), intent(in) :: field_name(*)
      end function

      subroutine catchem_config_get_emission_species_map_at(core_ptr, category_name, field_name, map_idx, &
         target_species_out, max_len, scale_out, species_idx_out) &
         bind(C, name="catchem_config_get_emission_species_map_at")
         import :: c_ptr, c_char, c_int, c_double
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(in) :: category_name(*)
         character(kind=c_char), intent(in) :: field_name(*)
         integer(c_int), value :: map_idx
         character(kind=c_char), intent(out) :: target_species_out(*)
         integer(c_int), value :: max_len
         real(c_double), intent(out) :: scale_out
         integer(c_int), intent(out) :: species_idx_out
      end subroutine

      integer(c_int) function catchem_config_get_yaml_bool(core_ptr, yaml_path, default_val) &
         bind(C, name="catchem_config_get_yaml_bool")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(in) :: yaml_path(*)
         integer(c_int), value :: default_val
      end function

      real(c_double) function catchem_config_get_yaml_double(core_ptr, yaml_path, default_val) &
         bind(C, name="catchem_config_get_yaml_double")
         import :: c_ptr, c_char, c_double
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(in) :: yaml_path(*)
         real(c_double), value :: default_val
      end function

      subroutine catchem_config_get_yaml_string(core_ptr, yaml_path, val_out, max_len, default_val) &
         bind(C, name="catchem_config_get_yaml_string")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(in) :: yaml_path(*)
         character(kind=c_char), intent(out) :: val_out(*)
         integer(c_int), value :: max_len
         character(kind=c_char), intent(in) :: default_val(*)
      end subroutine

      integer(c_int) function catchem_config_get_mie_file_count(core_ptr) &
         bind(C, name="catchem_config_get_mie_file_count")
         import :: c_ptr, c_int
         type(c_ptr), value :: core_ptr
      end function

      subroutine catchem_config_get_mie_directory(core_ptr, val_out, max_len) &
         bind(C, name="catchem_config_get_mie_directory")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         character(kind=c_char), intent(out) :: val_out(*)
         integer(c_int), value :: max_len
      end subroutine

      subroutine catchem_config_get_mie_file_at(core_ptr, index, type_out, type_max_len, file_out, file_max_len) &
         bind(C, name="catchem_config_get_mie_file_at")
         import :: c_ptr, c_char, c_int
         type(c_ptr), value :: core_ptr
         integer(c_int), value :: index
         character(kind=c_char), intent(out) :: type_out(*)
         integer(c_int), value :: type_max_len
         character(kind=c_char), intent(out) :: file_out(*)
         integer(c_int), value :: file_max_len
      end subroutine

      subroutine run_settling_mie_init(n_files, type_names, file_paths, mie_handle, init_rc) &
         bind(C, name="run_settling_mie_init")
         import :: c_int, c_char
         integer(c_int), value :: n_files
         character(kind=c_char), intent(in) :: type_names(32, n_files)
         character(kind=c_char), intent(in) :: file_paths(512, n_files)
         integer(c_int), intent(out) :: mie_handle
         integer(c_int), intent(out) :: init_rc
      end subroutine

      subroutine run_settling_mie_release(mie_handle) bind(C, name="run_settling_mie_release")
         import :: c_int
         integer(c_int), value :: mie_handle
      end subroutine

      subroutine run_emission_mie_factor(mie_handle, n_columns, n_levels, mie_name_c, flux, rh, &
         scale_factor, dt, factor, limiter_rc) bind(C, name='run_emission_mie_factor')
         import :: c_int, c_double, c_char
         integer(c_int), value :: mie_handle
         integer(c_int), value :: n_columns, n_levels
         character(kind=c_char), intent(in) :: mie_name_c(64)
         real(c_double), intent(in) :: flux(n_columns, n_levels), rh(n_columns, n_levels)
         real(c_double), value :: scale_factor, dt
         real(c_double), intent(out) :: factor(n_columns)
         integer(c_int), intent(out) :: limiter_rc
      end subroutine run_emission_mie_factor

      integer(c_int) function catchem_state_is_species_gas(state_ptr, index) bind(C, name="catchem_state_is_species_gas")
         import :: c_ptr, c_int
         type(c_ptr), value :: state_ptr
         integer(c_int), value :: index
      end function

      real(c_double) function catchem_state_get_species_mw(state_ptr, index) bind(C, name="catchem_state_get_species_mw")
         import :: c_ptr, c_int, c_double
         type(c_ptr), value :: state_ptr
         integer(c_int), value :: index
      end function

      subroutine catchem_state_get_species_mie_name(state_ptr, index, name_out) &
         bind(C, name="catchem_state_get_species_mie_name")
         import :: c_ptr, c_int, c_char
         type(c_ptr), value :: state_ptr
         integer(c_int), value :: index
         character(kind=c_char), intent(out) :: name_out(*)
      end subroutine
   end interface

contains

   !> \brief Whether the configuration applies external emissions at all
   !!
   !! \param[in] core_ptr  The core
   !! \return .true. when processes/extemis/activate is not false and an emission map is loaded
   logical function catchem_emis_core_active(core_ptr) result(active)
      type(c_ptr), intent(in) :: core_ptr

      active = .false.
      if (.not. c_associated(core_ptr)) return
      if (catchem_config_get_yaml_bool(core_ptr, 'processes/extemis/activate'//c_null_char, 1_c_int) == 0_c_int) return
      active = (catchem_config_has_emission_mapping(core_ptr) /= 0_c_int)
   end function catchem_emis_core_active

   !> \brief Number of categories in the emission map
   !!
   !! \param[in] core_ptr  The core
   integer function catchem_emis_core_category_count(core_ptr) result(n)
      type(c_ptr), intent(in) :: core_ptr

      n = int(catchem_config_get_emission_category_count(core_ptr))
   end function catchem_emis_core_category_count

   !> \brief One category of the emission map
   !!
   !! \param[in]  core_ptr  The core
   !! \param[in]  icat      Category, 1 to catchem_emis_core_category_count
   !! \param[out] name      Its name
   !! \param[out] active    Whether the configuration applies it
   subroutine catchem_emis_core_category(core_ptr, icat, name, active)
      type(c_ptr), intent(in) :: core_ptr
      integer, intent(in) :: icat
      character(len=CATCHEM_EMIS_NAME_LEN), intent(out) :: name
      logical, intent(out) :: active

      name = ''
      call catchem_config_get_emission_category_name_at(core_ptr, int(icat - 1, c_int), name, &
         int(CATCHEM_EMIS_NAME_LEN, c_int))
      call clean_c_string(name)
      active = (catchem_config_is_emission_category_active(core_ptr, trim(name)//c_null_char) /= 0_c_int)
   end subroutine catchem_emis_core_category

   !> \brief Number of fields of a category
   !!
   !! \param[in] core_ptr  The core
   !! \param[in] category  Category name
   integer function catchem_emis_core_field_count(core_ptr, category) result(n)
      type(c_ptr), intent(in) :: core_ptr
      character(len=*), intent(in) :: category

      n = int(catchem_config_get_emission_field_count(core_ptr, trim(category)//c_null_char))
   end function catchem_emis_core_field_count

   !> \brief One field of a category
   !!
   !! \param[in]  core_ptr  The core
   !! \param[in]  category  Category name
   !! \param[in]  ifield    Field, 1 to catchem_emis_core_field_count
   !! \param[out] name      Its name
   !! \param[out] units     Its units
   subroutine catchem_emis_core_field(core_ptr, category, ifield, name, units)
      type(c_ptr), intent(in) :: core_ptr
      character(len=*), intent(in) :: category
      integer, intent(in) :: ifield
      character(len=CATCHEM_EMIS_NAME_LEN), intent(out) :: name
      character(len=*), intent(out) :: units

      character(len=CATCHEM_EMIS_NAME_LEN) :: c_units

      name = ''
      c_units = ''
      call catchem_config_get_emission_field_name_at(core_ptr, trim(category)//c_null_char, int(ifield - 1, c_int), &
         name, int(CATCHEM_EMIS_NAME_LEN, c_int))
      call clean_c_string(name)
      call catchem_config_get_emission_field_units(core_ptr, trim(category)//c_null_char, trim(name)//c_null_char, &
         c_units, int(CATCHEM_EMIS_NAME_LEN, c_int))
      call clean_c_string(c_units)
      units = c_units
   end subroutine catchem_emis_core_field

   !> \brief The category's part of a rule, from processes/extemis/<category>
   !!
   !! \details
   !! The keys and defaults are those the NUOPC cap reads into its category type: vertical_dist (none),
   !! apply_method (add), scale_factor (1), is_2d (true), reverse_vertical, diurnal_bb and use_oc_fbb (false).
   !! The field's name and units, and the global scale, are the caller's to set.
   !!
   !! \param[in]    core_ptr  The core
   !! \param[in]    category  Category name
   !! \param[inout] rule      The rule to fill
   subroutine catchem_emis_core_category_rule(core_ptr, category, rule)
      type(c_ptr), intent(in) :: core_ptr
      character(len=*), intent(in) :: category
      type(catchem_emis_rule_t), intent(inout) :: rule

      character(len=256) :: path, c_buf

      path = 'processes/extemis/'//trim(category)
      rule%category = category
      c_buf = ''
      call catchem_config_get_yaml_string(core_ptr, trim(path)//'/vertical_dist'//c_null_char, c_buf, 256_c_int, &
         'none'//c_null_char)
      call clean_c_string(c_buf)
      rule%vertical_dist = trim(c_buf)
      c_buf = ''
      call catchem_config_get_yaml_string(core_ptr, trim(path)//'/apply_method'//c_null_char, c_buf, 256_c_int, &
         'add'//c_null_char)
      call clean_c_string(c_buf)
      rule%apply_method = trim(c_buf)
      rule%category_scale = real(catchem_config_get_yaml_double(core_ptr, trim(path)//'/scale_factor'//c_null_char, &
         1.0_c_double), ek)
      rule%surface_only = (catchem_config_get_yaml_bool(core_ptr, trim(path)//'/is_2d'//c_null_char, 1_c_int) /= 0)
      rule%reverse_vertical = (catchem_config_get_yaml_bool(core_ptr, trim(path)//'/reverse_vertical'//c_null_char, &
         0_c_int) /= 0)
      rule%diurnal_bb = (catchem_config_get_yaml_bool(core_ptr, trim(path)//'/diurnal_bb'//c_null_char, 0_c_int) /= 0)
      rule%use_oc_fbb = (catchem_config_get_yaml_bool(core_ptr, trim(path)//'/use_oc_fbb'//c_null_char, 0_c_int) /= 0)
   end subroutine catchem_emis_core_category_rule

   !> \brief The tracers a field maps to
   !!
   !! \details
   !! A map entry that is not a species of the mechanism (a MET_ alias, which names a meteorological input of
   !! a process) is not a tracer and is left out; catchem_emis_core_met_target returns it.
   !!
   !! \param[in]    core_ptr   The core
   !! \param[in]    state_ptr  The core's state manager
   !! \param[in]    category   Category name
   !! \param[in]    field      Field name
   !! \param[inout] targets    The tracers; grown here when too small
   !! \param[out]   ntarget    How many of targets are set
   subroutine catchem_emis_core_targets(core_ptr, state_ptr, category, field, targets, ntarget)
      type(c_ptr), intent(in) :: core_ptr, state_ptr
      character(len=*), intent(in) :: category, field
      type(catchem_emis_target_t), allocatable, intent(inout) :: targets(:)
      integer, intent(out) :: ntarget

      integer :: imap, n_mapped
      integer(c_int) :: species_index
      real(c_double) :: scale_factor
      character(len=CATCHEM_EMIS_NAME_LEN) :: mapped_name, mie_name

      ntarget = 0
      n_mapped = int(catchem_config_get_emission_species_map_count(core_ptr, trim(category)//c_null_char, &
         trim(field)//c_null_char))
      if (.not. allocated(targets)) allocate(targets(max(1, n_mapped)))
      if (size(targets) < n_mapped) then
         deallocate(targets)
         allocate(targets(n_mapped))
      end if
      do imap = 1, n_mapped
         mapped_name = ''
         call catchem_config_get_emission_species_map_at(core_ptr, trim(category)//c_null_char, &
            trim(field)//c_null_char, int(imap - 1, c_int), mapped_name, int(CATCHEM_EMIS_NAME_LEN, c_int), &
            scale_factor, species_index)
         call clean_c_string(mapped_name)
         if (species_index <= 0) cycle

         ntarget = ntarget + 1
         targets(ntarget)%name = mapped_name
         targets(ntarget)%index = int(species_index)
         targets(ntarget)%scale = scale_factor
         targets(ntarget)%is_gas = (catchem_state_is_species_gas(state_ptr, species_index) /= 0)
         targets(ntarget)%mw = 0.0_ek
         if (targets(ntarget)%is_gas) targets(ntarget)%mw = catchem_state_get_species_mw(state_ptr, species_index)
         mie_name = ''
         call catchem_state_get_species_mie_name(state_ptr, species_index, mie_name)
         call clean_c_string(mie_name)
         targets(ntarget)%mie_name = mie_name
      end do
   end subroutine catchem_emis_core_targets

   !> \brief The meteorological input a field maps to, if it maps to one
   !!
   !! \param[in]  core_ptr  The core
   !! \param[in]  category  Category name
   !! \param[in]  field     Field name
   !! \param[out] met_name  The first map entry that starts with MET_ (MET_CLAYFRAC, ...), or blank
   subroutine catchem_emis_core_met_target(core_ptr, category, field, met_name)
      type(c_ptr), intent(in) :: core_ptr
      character(len=*), intent(in) :: category, field
      character(len=CATCHEM_EMIS_NAME_LEN), intent(out) :: met_name

      integer :: imap, n_mapped
      integer(c_int) :: species_index
      real(c_double) :: scale_factor
      character(len=CATCHEM_EMIS_NAME_LEN) :: mapped_name

      met_name = ''
      n_mapped = int(catchem_config_get_emission_species_map_count(core_ptr, trim(category)//c_null_char, &
         trim(field)//c_null_char))
      do imap = 1, n_mapped
         mapped_name = ''
         call catchem_config_get_emission_species_map_at(core_ptr, trim(category)//c_null_char, &
            trim(field)//c_null_char, int(imap - 1, c_int), mapped_name, int(CATCHEM_EMIS_NAME_LEN, c_int), &
            scale_factor, species_index)
         call clean_c_string(mapped_name)
         if (mapped_name(1:4) == 'MET_') then
            met_name = mapped_name
            return
         end if
      end do
   end subroutine catchem_emis_core_met_target

   !> \brief Load the optics tables the biomass-burning limiter reads
   !!
   !! \details
   !! Once per process: a second call returns success without loading again. A configuration without optics
   !! tables is a failure with a blank message; the limiter then reports "not available" and the shared step
   !! retains the emission.
   !!
   !! \param[in]  core_ptr  The core
   !! \param[out] rc        CC_SUCCESS when the tables are loaded
   !! \param[out] msg       What to log: the count loaded, or why the load failed
   subroutine catchem_emis_mie_init(core_ptr, rc, msg)
      type(c_ptr), intent(in) :: core_ptr
      integer, intent(out) :: rc
      character(len=*), intent(out) :: msg

      integer :: n_files, idx
      integer(c_int) :: init_rc
      character(len=256) :: mie_dir
      character(kind=c_char), allocatable :: type_names(:,:), file_paths(:,:)
      character(len=32) :: type_name
      character(len=512) :: file_name, joined
      character(len=*), parameter :: pName = 'catchem_emis_init_mie'

      rc = CC_FAILURE
      msg = ''
      if (.not. c_associated(core_ptr)) return
      if (emis_mie_handle /= 0_c_int) then
         rc = CC_SUCCESS   ! already initialized
         return
      end if

      n_files = catchem_config_get_mie_file_count(core_ptr)
      if (n_files <= 0) return

      mie_dir = ''
      call catchem_config_get_mie_directory(core_ptr, mie_dir, int(len(mie_dir), c_int))
      call clean_c_string(mie_dir)
      if (len_trim(mie_dir) == 0) mie_dir = './'

      allocate(type_names(32, n_files), file_paths(512, n_files))
      type_names = ' '
      file_paths = ' '
      do idx = 1, n_files
         type_name = ''
         file_name = ''
         call catchem_config_get_mie_file_at(core_ptr, int(idx - 1, c_int), type_name, 32_c_int, &
            file_name, 512_c_int)
         call clean_c_string(type_name)
         call clean_c_string(file_name)
         if (trim(mie_dir) == './') then
            joined = trim(file_name)
         else
            joined = trim(mie_dir)//'/'//trim(file_name)
         end if
         call f_string_to_c(trim(type_name), type_names(:, idx), 32)
         call f_string_to_c(trim(joined), file_paths(:, idx), 512)
      end do

      call run_settling_mie_init(int(n_files, c_int), type_names, file_paths, emis_mie_handle, init_rc)
      deallocate(type_names, file_paths)
      if (init_rc /= 0_c_int .or. emis_mie_handle <= 0_c_int) then
         write(msg, '(A,I0)') pName//': optics table load failed, file #', init_rc
         emis_mie_handle = 0_c_int
         return
      end if

      write(msg, '(A,I0,A)') pName//': loaded ', n_files, ' Mie optics tables for the BB emission limiter'
      rc = CC_SUCCESS
   end subroutine catchem_emis_mie_init

   !> \brief Release the optics tables
   subroutine catchem_emis_mie_release()
      if (emis_mie_handle /= 0_c_int) then
         call run_settling_mie_release(emis_mie_handle)
         emis_mie_handle = 0_c_int
      end if
   end subroutine catchem_emis_mie_release

   !> \brief The biomass-burning limiter: a factor per column for one optics class
   !!
   !! \details
   !! The implementation of catchem_emis_bb_factor_i that a driver passes to the shared emission step. The
   !! flux and the humidity are columns by levels, the layout the core reads.
   !!
   !! \param[in]  n_columns     Columns
   !! \param[in]  n_levels      Levels
   !! \param[in]  flux          Scaled, distributed flux [kg/m2/s]
   !! \param[in]  rh            Relative humidity, as a fraction
   !! \param[in]  mie_name      Optics class of the target tracer
   !! \param[in]  scale_factor  The target's scale
   !! \param[in]  dt            Time step [s]
   !! \param[out] factor        Factor per column; 1 on failure
   !! \param[out] rc            CC_SUCCESS, or CC_FAILURE when the tables are not loaded or the core refuses
   subroutine catchem_emis_mie_factor(n_columns, n_levels, flux, rh, mie_name, scale_factor, dt, factor, rc)
      integer, intent(in) :: n_columns, n_levels
      real(ek), intent(in) :: flux(n_columns, n_levels)
      real(ek), intent(in) :: rh(n_columns, n_levels)
      character(len=*), intent(in) :: mie_name
      real(ek), intent(in) :: scale_factor
      real(ek), intent(in) :: dt
      real(ek), intent(out) :: factor(n_columns)
      integer, intent(out) :: rc

      character(kind=c_char) :: mie_name_c(64)
      integer(c_int) :: limiter_rc
      integer :: i

      factor = 1.0_ek
      if (emis_mie_handle == 0_c_int) then
         ! No optics tables loaded (mie: section absent or init failed); the
         ! shared step retains the emissions and returns a warning.
         rc = CC_FAILURE
         return
      end if
      mie_name_c = c_null_char
      do i = 1, min(len_trim(mie_name), 63)
         mie_name_c(i) = mie_name(i:i)
      end do
      call run_emission_mie_factor(emis_mie_handle, int(n_columns, c_int), int(n_levels, c_int), mie_name_c, &
         flux, rh, scale_factor, dt, factor, limiter_rc)
      if (limiter_rc == 0_c_int) then
         rc = CC_SUCCESS
      else
         factor = 1.0_ek
         rc = CC_FAILURE
      end if
   end subroutine catchem_emis_mie_factor

   !> \brief Copy a Fortran string into a blank-padded C character array
   subroutine f_string_to_c(fstr, carr, arr_len)
      character(len=*), intent(in) :: fstr
      integer, intent(in) :: arr_len
      character(kind=c_char), intent(out) :: carr(arr_len)
      integer :: i, n

      carr = ' '
      n = min(len_trim(fstr), arr_len)
      do i = 1, n
         carr(i) = fstr(i:i)
      end do
   end subroutine f_string_to_c

   !> \brief Blank a string from its first null character on
   subroutine clean_c_string(str)
      character(len=*), intent(inout) :: str
      integer :: idx

      idx = index(str, c_null_char)
      if (idx > 0) str(idx:) = ' '
   end subroutine clean_c_string

end module catchem_emis_core_mod
