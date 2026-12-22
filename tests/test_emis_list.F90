!> \file test_emis_list.F90
!! \brief Unit tests for the emission field list of the CCPP drivers (catchem_emis_list).
!!
!! The list is how a CCPP host hands its emission fields to CATChem: a name, the field's own level count and a
!! pointer to the host's memory. The cases run on three columns and four levels (level 1 is the surface, every
!! layer is 50 m thick) with a one-level field and a field on every level, and compare each with the shared
!! emission step called directly on the same array.
program test_emis_list
   use, intrinsic :: iso_c_binding, only: c_double, c_loc, c_associated
   use machine, only: kind_phys
   use catchem_bridge_error, only: CC_SUCCESS
   use catchem_emis_apply_mod, only: catchem_emis_rule_t, catchem_emis_target_t, catchem_emis_apply_field
   use catchem_emis_list, only: catchem_emis_list_t, catchem_emis_list_add, catchem_emis_list_find, &
      catchem_emis_list_field_name, catchem_emis_list_apply_field
   implicit none

   integer, parameter :: ncol = 3, nz = 4, ntrac = 2
   real(c_double), parameter :: dt = 720.0_c_double

   type(catchem_emis_list_t) :: list
   type(catchem_emis_rule_t) :: rule
   type(catchem_emis_target_t) :: targets(1)
   real(kind_phys), pointer :: surface(:, :), deep(:, :), null_field(:, :), strided(:, :)
   real(kind_phys), allocatable, target :: wide(:, :)
   real(c_double) :: delp(ncol, nz), airden(ncol, nz), chem(ncol, nz, ntrac), expected(ncol, nz, ntrac)
   real(c_double) :: work(ncol, nz), surface_before(ncol, 1)
   character(len=512) :: errmsg, warning, msg
   integer :: errflg, rc, i, k

   delp = 600.0_c_double
   airden = 1.2_c_double
   allocate (surface(ncol, 1), deep(ncol, nz), wide(ncol, 2*nz))
   do i = 1, ncol
      surface(i, 1) = 1.0e-9_kind_phys*real(i, kind_phys)
      do k = 1, nz
         deep(i, k) = 1.0e-10_kind_phys*real(i + 10*k, kind_phys)
      end do
   end do
   wide = 0.0_kind_phys
   surface_before = surface

   targets(1)%name = 'bc1'
   targets(1)%index = 2
   targets(1)%scale = 0.8_c_double
   targets(1)%is_gas = .false.

   ! The name a driver looks a field up by.
   call check(catchem_emis_list_field_name('anthro', 'BC') == 'extemis_anthro_BC', 'the field name is extemis_<category>_<field>')

   ! Filling the list.
   call catchem_emis_list_add(list, 'extemis_anthro_BC', surface, errmsg, errflg)
   call check(errflg == 0, 'a one-level field is added: '//trim(errmsg))
   call catchem_emis_list_add(list, 'extemis_ship_BC', deep, errmsg, errflg)
   call check(errflg == 0, 'a field on every level is added: '//trim(errmsg))
   call check(list%nfields == 2, 'the list counts its fields')
   call check(catchem_emis_list_find(list, 'extemis_anthro_BC') == 1, 'the first field is found by name')
   call check(catchem_emis_list_find(list, 'extemis_ship_BC') == 2, 'the second field is found by name')
   call check(catchem_emis_list_find(list, 'extemis_ship_SO2') == 0, 'a name that is not in the list is not found')
   call check(list%fields(1)%nlev == 1 .and. list%fields(2)%nlev == nz, 'each field keeps its own level count')
   call check(c_associated(c_loc(list%fields(1)%data(1, 1)), c_loc(surface(1, 1))), 'the list points at the host memory')

   ! What the list refuses, each by name.
   call catchem_emis_list_add(list, 'extemis_anthro_BC', surface, errmsg, errflg)
   call check(errflg /= 0 .and. index(errmsg, 'extemis_anthro_BC is already in the list') > 0, 'a second field of one name is refused')
   nullify (null_field)
   call catchem_emis_list_add(list, 'extemis_anthro_OC', null_field, errmsg, errflg)
   call check(errflg /= 0 .and. index(errmsg, 'extemis_anthro_OC is not associated') > 0, 'a null pointer is refused')
   strided => wide(:, 1:2*nz:2)
   call catchem_emis_list_add(list, 'extemis_anthro_OC', strided, errmsg, errflg)
   call check(errflg /= 0 .and. index(errmsg, 'extemis_anthro_OC is not contiguous') > 0, 'memory that is not contiguous is refused')
   call catchem_emis_list_add(list, ' ', surface, errmsg, errflg)
   call check(errflg /= 0 .and. index(errmsg, 'has no name') > 0, 'a blank name is refused')
   call check(list%nfields == 2, 'a refused field is not added')

   ! A one-level field through the list is the shared step on the same array.
   rule%category = 'anthro'
   rule%field = 'BC'
   rule%surface_only = .true.
   chem = 1.0_c_double
   expected = chem
   call catchem_emis_apply_field(rule, 1, targets, ncol, nz, 1, surface, delp, airden, dt, 0, 0, 0, ntrac, expected, &
      work, rc, msg)
   call check(rc == CC_SUCCESS, 'the shared step takes the one-level field')
   call catchem_emis_list_apply_field(list, rule, 1, targets, 1, ncol, nz, delp, airden, dt, 0, 0, 0, ntrac, chem, &
      work, warning, errmsg, errflg)
   call check(errflg == 0, 'a one-level field is applied: '//trim(errmsg))
   call check(all(chem == expected), 'a one-level field gives the shared step''s tracers bit for bit')
   call check(any(chem(:, 1, 2) > 1.0_c_double) .and. all(chem(:, 2:, 2) == 1.0_c_double), 'a one-level field reaches level 1 only')
   call check(all(surface == surface_before), 'the host field is not written')

   ! A field on every level.
   rule%category = 'ship'
   rule%surface_only = .false.
   chem = 1.0_c_double
   expected = chem
   call catchem_emis_apply_field(rule, 1, targets, ncol, nz, nz, deep, delp, airden, dt, 0, 0, 0, ntrac, expected, &
      work, rc, msg)
   call catchem_emis_list_apply_field(list, rule, 1, targets, 1, ncol, nz, delp, airden, dt, 0, 0, 0, ntrac, chem, &
      work, warning, errmsg, errflg)
   call check(errflg == 0, 'a field on every level is applied: '//trim(errmsg))
   call check(all(chem == expected), 'a field on every level gives the shared step''s tracers bit for bit')
   call check(all(chem(:, :, 2) > 1.0_c_double), 'a field on every level reaches every level')

   ! A block of the host's columns: columns 2 and 3 of the list's fields, for both level counts.
   do k = 1, 2
      if (k == 1) then
         rule%category = 'anthro'
         rule%surface_only = .true.
      else
         rule%category = 'ship'
         rule%surface_only = .false.
      end if
      expected = 1.0_c_double
      call catchem_emis_list_apply_field(list, rule, 1, targets, 1, ncol, nz, delp, airden, dt, 0, 0, 0, ntrac, &
         expected, work, warning, errmsg, errflg)
      chem = 1.0_c_double
      call catchem_emis_list_apply_field(list, rule, 1, targets, 2, 2, nz, delp(2:3, :), airden(2:3, :), dt, 0, 0, 0, &
         ntrac, chem(2:3, :, :), work(2:3, :), warning, errmsg, errflg)
      call check(errflg == 0, 'a block of columns is applied: '//trim(errmsg))
      call check(all(chem(2:3, :, :) == expected(2:3, :, :)), 'a block gives its columns of the whole call')
      call check(all(chem(1, :, :) == 1.0_c_double), 'a block leaves the other columns alone')
   end do

   ! What the walk refuses.
   rule%category = 'ship'
   rule%field = 'SO2'
   chem = 1.0_c_double
   call catchem_emis_list_apply_field(list, rule, 1, targets, 1, ncol, nz, delp, airden, dt, 0, 0, 0, ntrac, chem, &
      work, warning, errmsg, errflg)
   call check(errflg /= 0 .and. index(errmsg, 'no field extemis_ship_SO2') > 0, 'a field the host did not list is refused by name')
   call check(all(chem == 1.0_c_double), 'a refused field writes nothing')
   rule%field = 'BC'
   call catchem_emis_list_apply_field(list, rule, 1, targets, 3, 2, nz, delp(1:2, :), airden(1:2, :), dt, 0, 0, 0, &
      ntrac, chem(1:2, :, :), work(1:2, :), warning, errmsg, errflg)
   call check(errflg /= 0 .and. index(errmsg, 'extemis_ship_BC has 3 columns') > 0, 'a block past the field''s columns is refused')
   targets(1)%index = ntrac + 1
   call catchem_emis_list_apply_field(list, rule, 1, targets, 1, ncol, nz, delp, airden, dt, 0, 0, 0, ntrac, chem, &
      work, warning, errmsg, errflg)
   call check(errflg /= 0 .and. index(errmsg, 'outside 1 to') > 0, 'an error of the shared step is returned')

   write (*, '(A)') 'All emission list tests passed!'

contains

   subroutine check(condition, label)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: label
      if (.not. condition) then
         write (*, '(A,A)') 'FAILED: ', trim(label)
         error stop 1
      end if
   end subroutine check

end program test_emis_list
