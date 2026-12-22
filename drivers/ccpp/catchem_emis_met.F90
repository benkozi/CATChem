!> \file catchem_emis_met.F90
!! \brief Bind the meteorological inputs a process takes from the host's emission field list.
!!
!! \details
!! The emission map sends some fields to a process input instead of a tracer: the dust scheme's clay and sand
!! fractions, sediment supply, drag partition and threshold velocity are fields whose map entry is a MET_
!! alias. Under CCPP those fields are entries of the host's emission field list (catchem_emis_list), found
!! here by name and bound where the host keeps them, as the NUOPC cap binds its imports.
module catchem_emis_met
   use, intrinsic :: iso_c_binding, only: c_double, c_int, c_loc, c_f_pointer, c_associated
   use machine, only: kind_phys
   use CATChem_API, only: CATChem_Model
   use catchem_ccpp_context, only: ccpp_context_handle, catchem_ccpp_context_model, CATCHEM_CONTEXT_SUCCESS
   use catchem_emis_core_mod, only: catchem_emis_core_active, catchem_emis_core_category_count, &
      catchem_emis_core_category, catchem_emis_core_field_count, catchem_emis_core_field, &
      catchem_emis_core_met_target, CATCHEM_EMIS_NAME_LEN
   use catchem_emis_list, only: catchem_emis_list_t, catchem_emis_list_find, catchem_emis_list_field_name
   implicit none
   private

   public :: catchem_emis_bind_met_targets

contains

   !> \brief Bind every list field the emission map sends to a meteorological input
   !!
   !! \details
   !! The inputs are the five the NUOPC cap binds: MET_CLAYFRAC, MET_SANDFRAC, MET_SSM, MET_RDRAG and
   !! MET_USTAR_THRESHOLD. The field's surface level is bound in place, without a scale, for this call's block
   !! of columns; it must stay where it is until the process has run. A field of an active category that the
   !! list does not have is an error by name.
   !!
   !! \param[in]  handle  The host's CATChem context
   !! \param[in]  list    The host's emission fields
   !! \param[in]  first   The host's index of this call's first column
   !! \param[in]  ncol    Columns in this call
   !! \param[out] errmsg  Error detail on failure
   !! \param[out] errflg  CCPP error code, zero on success
   subroutine catchem_emis_bind_met_targets(handle, list, first, ncol, errmsg, errflg)
      type(ccpp_context_handle), intent(in) :: handle
      type(catchem_emis_list_t), intent(in) :: list
      integer, intent(in) :: first, ncol
      character(len=*), intent(out) :: errmsg
      integer, intent(out) :: errflg

      type(CATChem_Model), pointer :: model
      real(c_double), pointer, contiguous :: surface(:, :)
      character(len=CATCHEM_EMIS_NAME_LEN) :: category, field, units, met_target, met_name, list_name
      integer(c_int) :: status
      integer :: icat, ifield, idx
      logical :: active

      errmsg = ''
      errflg = 0
      call catchem_ccpp_context_model(handle, model, status)
      if (status /= CATCHEM_CONTEXT_SUCCESS) then
         errmsg = 'CATChem emission inputs require a valid initialized context.'
         errflg = int(status)
         return
      end if
      if (.not. c_associated(model%cpp_core_ptr)) return
      if (.not. catchem_emis_core_active(model%cpp_core_ptr)) return

      do icat = 1, catchem_emis_core_category_count(model%cpp_core_ptr)
         call catchem_emis_core_category(model%cpp_core_ptr, icat, category, active)
         if (.not. active) cycle
         do ifield = 1, catchem_emis_core_field_count(model%cpp_core_ptr, category)
            call catchem_emis_core_field(model%cpp_core_ptr, category, ifield, field, units)
            call catchem_emis_core_met_target(model%cpp_core_ptr, category, field, met_target)
            select case (trim(met_target))
            case ('MET_CLAYFRAC')
               met_name = 'CLAYFRAC'
            case ('MET_SANDFRAC')
               met_name = 'SNDFRC'
            case ('MET_SSM')
               met_name = 'SSM'
            case ('MET_RDRAG')
               met_name = 'RDRAG'
            case ('MET_USTAR_THRESHOLD')
               met_name = 'USTAR_THRESHOLD'
            case default
               cycle
            end select

            list_name = catchem_emis_list_field_name(category, field)
            idx = catchem_emis_list_find(list, list_name)
            if (idx == 0) then
               errmsg = 'CATChem emission list has no field '//trim(list_name)//', which the emission configuration maps to '// &
                        trim(met_target)
               errflg = 1
               return
            end if
            if (.not. associated(list%fields(idx)%data)) then
               errmsg = 'CATChem emission list: field '//trim(list_name)//' is not associated with host memory'
               errflg = 1
               return
            end if
            if (first < 1 .or. ncol < 1 .or. first + ncol - 1 > size(list%fields(idx)%data, 1)) then
               write (errmsg, '(A,A,A,I0,A,I0,A,I0)') 'CATChem emission list: field ', trim(list_name), ' has ', &
                  size(list%fields(idx)%data, 1), ' columns, the call is for columns ', first, ' to ', first + ncol - 1
               errflg = 1
               return
            end if
            if (storage_size(1.0_kind_phys) /= storage_size(1.0_c_double)) then
               errmsg = 'CATChem emission list: field '//trim(list_name)//' does not use the required double-precision storage.'
               errflg = 1
               return
            end if
            ! The surface level of this call's columns, where the host keeps it.
            call c_f_pointer(c_loc(list%fields(idx)%data(first, 1)), surface, [ncol, 1])
            call model%bind_met_2d(trim(met_name), surface)
         end do
      end do
   end subroutine catchem_emis_bind_met_targets

end module catchem_emis_met
