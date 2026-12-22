!> \file catchem_emis_list.F90
!! \brief The emission fields a CCPP host hands to CATChem: a list of names and pointers.
!!
!! \details
!! A host fills one catchem_emis_list_t at initialization: for each emission field its name, its own level
!! count and a pointer to the host's memory. CATChem's emission scheme and its dust scheme take the list as
!! one argument (standard name catchem_emission_field_list) and find their fields by name, so a host declares
!! one variable for however many fields its emission configuration has, and no field is copied on the way.
!!
!! A field is named extemis_<category>_<field>, the name the NUOPC cap imports it by. Its array is columns by
!! levels with level 1 at the surface; a surface field has one level. The columns are the host's own: a
!! scheme called on a block of them says where its block starts.
!!
!! The module needs kind_phys and the shared emission step, nothing of the CCPP framework or of ESMF.
module catchem_emis_list
   use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
   use machine, only: kind_phys
   use catchem_bridge_error, only: CC_SUCCESS
   use catchem_emis_apply_mod, only: ek => catchem_emis_kind, catchem_emis_rule_t, catchem_emis_target_t, &
      catchem_emis_bb_factor_i, catchem_emis_apply_field
   implicit none
   private

   public :: catchem_emis_field_t, catchem_emis_list_t
   public :: catchem_emis_list_add, catchem_emis_list_find, catchem_emis_list_field_name
   public :: catchem_emis_list_apply_field

   !> One emission field of the host
   type catchem_emis_field_t
      character(len=64) :: name = ''                         !< extemis_<category>_<field>
      integer :: nlev = 0                                    !< The field's own level count: 1, or the model's
      real(kind_phys), pointer :: data(:, :) => null()       !< The host's memory, columns by levels, level 1 the surface
   end type catchem_emis_field_t

   !> \section arg_table_catchem_emis_list_t Argument Table
   !! \htmlinclude arg_table_catchem_emis_list_t.html
   !!
   type catchem_emis_list_t
      integer :: nfields = 0                                 !< Fields in the list
      type(catchem_emis_field_t), allocatable :: fields(:)   !< The fields; the first nfields are set
   end type catchem_emis_list_t

contains

   !> \brief The name a field of the emission configuration has in the list
   !!
   !! \param[in] category  Category of the emission map
   !! \param[in] field     Field of the category
   !! \return extemis_<category>_<field>
   pure function catchem_emis_list_field_name(category, field) result(name)
      character(len=*), intent(in) :: category, field
      character(len=64) :: name

      name = 'extemis_'//trim(category)//'_'//trim(field)
   end function catchem_emis_list_field_name

   !> \brief Find a field by name
   !!
   !! \param[in] list  The list
   !! \param[in] name  Field name
   !! \return The field's index in list%fields, or 0 when the list does not have it
   pure integer function catchem_emis_list_find(list, name) result(idx)
      type(catchem_emis_list_t), intent(in) :: list
      character(len=*), intent(in) :: name

      integer :: i

      idx = 0
      if (.not. allocated(list%fields)) return
      do i = 1, list%nfields
         if (trim(list%fields(i)%name) == trim(name)) then
            idx = i
            return
         end if
      end do
   end function catchem_emis_list_find

   !> \brief Add a field: its name and a pointer to the host's memory
   !!
   !! \details
   !! The array is not copied. It must be contiguous in memory, so that a scheme can read it as columns by
   !! levels where it is; its second extent is the field's level count.
   !!
   !! \param[inout] list    The list
   !! \param[in]    name    Field name, extemis_<category>_<field>
   !! \param[in]    data    The host's array, columns by levels
   !! \param[out]   errmsg  Why the field was refused
   !! \param[out]   errflg  0, or 1 when the field was refused and the list is unchanged
   subroutine catchem_emis_list_add(list, name, data, errmsg, errflg)
      type(catchem_emis_list_t), intent(inout) :: list
      character(len=*), intent(in) :: name
      real(kind_phys), pointer, intent(in) :: data(:, :)
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg

      type(catchem_emis_field_t), allocatable :: grown(:)

      errmsg = ''
      errflg = 1
      if (len_trim(name) == 0) then
         errmsg = 'CATChem emission list: a field has no name'
         return
      end if
      if (len_trim(name) > len(list%fields(1)%name)) then
         errmsg = 'CATChem emission list: the name of field '//trim(name)//' is longer than 64 characters'
         return
      end if
      if (catchem_emis_list_find(list, name) /= 0) then
         errmsg = 'CATChem emission list: field '//trim(name)//' is already in the list'
         return
      end if
      if (.not. associated(data)) then
         errmsg = 'CATChem emission list: field '//trim(name)//' is not associated with host memory'
         return
      end if
      if (size(data, 1) < 1 .or. size(data, 2) < 1) then
         errmsg = 'CATChem emission list: field '//trim(name)//' is empty'
         return
      end if
      if (.not. is_contiguous(data)) then
         errmsg = 'CATChem emission list: field '//trim(name)//' is not contiguous in memory, so it cannot be read in place'
         return
      end if

      if (.not. allocated(list%fields)) allocate (list%fields(8))
      if (list%nfields == size(list%fields)) then
         allocate (grown(2*size(list%fields)))
         grown(1:list%nfields) = list%fields(1:list%nfields)
         call move_alloc(grown, list%fields)
      end if
      list%nfields = list%nfields + 1
      list%fields(list%nfields)%name = name
      list%fields(list%nfields)%nlev = size(data, 2)
      list%fields(list%nfields)%data => data
      errflg = 0
   end subroutine catchem_emis_list_add

   !> \brief Apply one field of the emission configuration from the list
   !!
   !! \details
   !! Finds the field the rule names (extemis_<category>_<field>) and hands it to the shared emission step,
   !! catchem_emis_apply_field, with the field's own level count. The field is read where the host keeps it
   !! when the call covers all of its columns, or when it has one level; a block of the columns of a field on
   !! several levels is not contiguous and is passed as a copy of that block, as is a field of a 4-byte
   !! kind_phys. Every argument after `first` is the shared step's.
   !!
   !! \param[in]    list      The host's emission fields
   !! \param[in]    rule      How the field is applied; its category and field name the list entry
   !! \param[in]    ntarget   Number of target tracers
   !! \param[in]    targets   The tracers the field maps to
   !! \param[in]    first     The host's index of this call's first column
   !! \param[in]    ncol      Columns in this call
   !! \param[in]    nz        Model levels
   !! \param[in]    delp      Layer pressure thickness [Pa]
   !! \param[in]    airden    Dry air density [kg/m3]
   !! \param[in]    dt        Time step [s]
   !! \param[in]    hour      Hour of the day
   !! \param[in]    minute    Minute of the hour
   !! \param[in]    second    Second of the minute
   !! \param[in]    ntrac     Number of tracers in chem
   !! \param[inout] chem      The tracers, columns by levels by tracers
   !! \param[inout] work      Scratch, columns by levels
   !! \param[out]   warning   A warning of the shared step to log, or blank
   !! \param[out]   errmsg    Why nothing was applied
   !! \param[out]   errflg    0, or 1 with nothing written
   !! \param[in]    pblh      Boundary layer height [m] (optional)
   !! \param[in]    lon       Longitude [degrees east] (optional)
   !! \param[in]    lat       Latitude [degrees north] (optional)
   !! \param[in]    rh        Relative humidity (optional)
   !! \param[in]    bb_factor The biomass-burning limiter (optional)
   subroutine catchem_emis_list_apply_field(list, rule, ntarget, targets, first, ncol, nz, delp, airden, dt, &
      hour, minute, second, ntrac, chem, work, warning, errmsg, errflg, pblh, lon, lat, rh, bb_factor)
      type(catchem_emis_list_t), intent(in) :: list
      type(catchem_emis_rule_t), intent(in) :: rule
      integer, intent(in) :: ntarget
      type(catchem_emis_target_t), intent(in) :: targets(ntarget)
      integer, intent(in) :: first, ncol, nz
      real(ek), intent(in) :: delp(ncol, nz), airden(ncol, nz)
      real(ek), intent(in) :: dt
      integer, intent(in) :: hour, minute, second
      integer, intent(in) :: ntrac
      real(ek), intent(inout) :: chem(ncol, nz, ntrac)
      real(ek), intent(inout) :: work(ncol, nz)
      character(len=*), intent(out) :: warning, errmsg
      integer, intent(out) :: errflg
      real(ek), intent(in), optional :: pblh(ncol), lon(ncol), lat(ncol), rh(ncol, nz)
      procedure(catchem_emis_bb_factor_i), optional :: bb_factor

      character(len=64) :: name
      character(len=512) :: msg
      real(ek), pointer :: in_place(:, :)
      integer :: idx, nlev, rc

      warning = ''
      errmsg = ''
      errflg = 1
      name = catchem_emis_list_field_name(rule%category, rule%field)
      idx = catchem_emis_list_find(list, name)
      if (idx == 0) then
         errmsg = 'CATChem emission list has no field '//trim(name)//', which the emission configuration applies'
         return
      end if
      associate (fld => list%fields(idx))
         if (.not. associated(fld%data)) then
            errmsg = 'CATChem emission list: field '//trim(name)//' is not associated with host memory'
            return
         end if
         nlev = size(fld%data, 2)
         if (first < 1 .or. ncol < 1 .or. first + ncol - 1 > size(fld%data, 1)) then
            write (errmsg, '(A,A,A,I0,A,I0,A,I0)') 'CATChem emission list: field ', trim(name), ' has ', &
               size(fld%data, 1), ' columns, the call is for columns ', first, ' to ', first + ncol - 1
            return
         end if

         if (storage_size(fld%data) == storage_size(1.0_ek) .and. (nlev == 1 .or. ncol == size(fld%data, 1))) then
            ! The host's memory, in place: all of the field's columns, or a block of its one level.
            call c_f_pointer(c_loc(fld%data(first, 1)), in_place, [ncol, nlev])
            call catchem_emis_apply_field(rule, ntarget, targets, ncol, nz, nlev, in_place, delp, airden, dt, &
               hour, minute, second, ntrac, chem, work, rc, msg, pblh=pblh, lon=lon, lat=lat, rh=rh, bb_factor=bb_factor)
         else
            ! A copy of the block: a block of a field on several levels is not contiguous.
            call catchem_emis_apply_field(rule, ntarget, targets, ncol, nz, nlev, &
               real(fld%data(first:first + ncol - 1, :), ek), delp, airden, dt, &
               hour, minute, second, ntrac, chem, work, rc, msg, pblh=pblh, lon=lon, lat=lat, rh=rh, bb_factor=bb_factor)
         end if
      end associate
      if (rc /= CC_SUCCESS) then
         errmsg = msg
         return
      end if
      warning = msg
      errflg = 0
   end subroutine catchem_emis_list_apply_field

end module catchem_emis_list
