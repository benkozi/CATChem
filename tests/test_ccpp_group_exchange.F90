!> The CCPP drivers' group exchange: a group of schemes converts the host's constituents once, its
!! processes run on that state in the context, and one closing call writes the host.
program test_ccpp_group_exchange
   use iso_c_binding, only: c_double, c_int, c_int64_t, c_loc, c_associated
   use machine, only: kind_phys
   use catchem_ccpp_context, only: ccpp_context_handle, catchem_ccpp_context_create, catchem_ccpp_context_destroy, &
      catchem_ccpp_context_bind, catchem_ccpp_context_species_count, &
      catchem_ccpp_context_set_mapping, catchem_ccpp_context_open_interval, &
      catchem_ccpp_context_close_interval, catchem_ccpp_context_group_is_open, &
      CATCHEM_CONTEXT_SUCCESS, CATCHEM_CONTEXT_PENDING
   use catchem_ccpp_adapter, only: catchem_ccpp_gather, catchem_ccpp_convert_to_host, catchem_ccpp_group_state, &
      catchem_ccpp_group_publish, catchem_ccpp_host_to_dry
   use catchem_ccpp_conversion, only: catchem_gas_mass_ratio_to_dry_ppmv, catchem_aerosol_mass_ratio_to_dry_ug_kg, &
      catchem_host_ppmv_to_dry, CATCHEM_CONVERSION_OK, CATCHEM_AMOUNT_MOLE_FRACTION, &
      CATCHEM_AMOUNT_MASS_RATIO, CATCHEM_AIR_DRY, CATCHEM_AIR_MOIST, &
      CATCHEM_AIR_TOTAL_CONDENSATE
   implicit none
   integer, parameter :: ncol = 3, nlev = 4
   integer(c_int64_t), parameter :: token = 7_c_int64_t
   character(len=*), parameter :: config = 'CATChem_nuopc_lifecycle_config.yml'
   type(ccpp_context_handle) :: probe, handle
   integer(c_int) :: status
   integer :: nspec, failures, errflg, i, changed_slot, other_slot
   integer, allocatable :: map(:)
   integer(c_int), allocatable :: indices(:)
   real(kind_phys), allocatable, target :: host(:, :, :)
   real(kind_phys), allocatable :: tendency(:, :, :), host_before(:, :, :), tendency_before(:, :, :)
   real(kind_phys), allocatable :: expected(:, :, :), block(:, :, :)
   real(kind_phys), allocatable :: host_density(:, :), dry_density(:, :), host_number(:, :), dry_number(:, :)
   real(c_double), allocatable :: reference(:, :, :), after(:, :, :)
   real(c_double), pointer, contiguous :: state(:, :, :), again(:, :, :)
   real(c_double) :: max_increment
   logical :: published, open
   character(len=512) :: errmsg

   failures = 0
   call check_layer_conversion()
   call catchem_ccpp_context_create(1, 1, 1, probe, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS, 'create the probe context')
   call catchem_ccpp_context_bind(probe, config, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS, 'bind the probe context')
   call catchem_ccpp_context_species_count(probe, nspec, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS .and. nspec >= 2, 'the manifest has at least two species')
   call catchem_ccpp_context_destroy(probe, status)
   if (failures /= 0) stop 1

   call catchem_ccpp_context_create(ncol, nlev, nspec, handle, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS, 'create the context')
   call catchem_ccpp_context_bind(handle, config, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS, 'bind the context')
   ! The host holds one tracer CATChem does not map, and CATChem's species in reverse order.
   allocate (map(nspec), indices(nspec))
   map = [(nspec - i + 1, i=1, nspec)]
   indices = int(map, c_int)
   call catchem_ccpp_context_set_mapping(handle, indices, status, nspec + 1)
   call require(status == CATCHEM_CONTEXT_SUCCESS, 'set the constituent map')

   allocate (host(ncol, nlev, nspec + 1), tendency(ncol, nlev, nspec + 1), host_before(ncol, nlev, nspec + 1), &
      tendency_before(ncol, nlev, nspec + 1), expected(ncol, nlev, nspec + 1), block(ncol - 1, nlev, nspec + 1), &
      host_density(ncol, nlev), dry_density(ncol, nlev), host_number(ncol, nlev), dry_number(ncol, nlev), &
      reference(ncol, nlev, nspec), after(ncol, nlev, nspec))
   call fill_host()
   block = host(1:ncol - 1, :, :)

   ! Outside an interval there is no group to open.
   call catchem_ccpp_group_state(handle, token, map, host, host_density, dry_density, host_number, dry_number, state, &
      errmsg, errflg)
   call require(errflg /= 0 .and. .not. associated(state), 'a group does not open outside an interval')
   call catchem_ccpp_context_open_interval(handle, token, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS, 'open the interval')

   ! Closing with no group open does nothing.
   host_before = host
   tendency_before = tendency
   call catchem_ccpp_group_publish(handle, token, map, host, tendency, published, max_increment, errmsg, errflg)
   call require(errflg == 0 .and. .not. published, 'publishing without a group is a no-op')
   call require(same_bits(host, host_before) .and. same_bits(tendency, tendency_before), 'and leaves the host alone')

   ! A block of the context's columns is refused, and opens nothing.
   call catchem_ccpp_group_state(handle, token, map, block, host_density(1:ncol - 1, :), dry_density(1:ncol - 1, :), &
      host_number(1:ncol - 1, :), dry_number(1:ncol - 1, :), state, errmsg, errflg)
   call require(errflg /= 0 .and. index(errmsg, 'all of the context''s columns') > 0, &
      'a block of the columns is refused by name: '//trim(errmsg))
   call catchem_ccpp_context_group_is_open(handle, token, open, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS .and. .not. open, 'the refused block opened no group')

   ! The first call of a group gathers: the state is the gather of the host, in the context's storage.
   call catchem_ccpp_gather(handle, map, host, host_density, dry_density, host_number, dry_number, reference, errmsg, errflg)
   call require(errflg == 0, 'the reference gather: '//trim(errmsg))
   call catchem_ccpp_group_state(handle, token, map, host, host_density, dry_density, host_number, dry_number, state, &
      errmsg, errflg)
   call require(errflg == 0 .and. associated(state), 'the first scheme of a group opens it: '//trim(errmsg))
   if (failures /= 0) stop 1
   call require(all(shape(state) == [ncol, nlev, nspec]), 'the group state has the context''s shape')
   call require(same_bits_c(state, reference), 'the group state is the gather of the host')
   call catchem_ccpp_context_group_is_open(handle, token, open, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS .and. open, 'the group is open')

   ! A second scheme gets the same storage and no second gather: what the first one changed is still there.
   state(2, 3, 1) = state(2, 3, 1)*2.0_c_double + 1.0_c_double
   call catchem_ccpp_group_state(handle, token, map, host, host_density, dry_density, host_number, dry_number, again, &
      errmsg, errflg)
   call require(errflg == 0 .and. associated(again), 'the second scheme joins the group: '//trim(errmsg))
   if (failures /= 0) stop 1
   call require(c_associated(c_loc(again(1, 1, 1)), c_loc(state(1, 1, 1))), 'with the same storage')
   call require(again(2, 3, 1) /= reference(2, 3, 1), 'and without gathering again')
   again(1, 1, 2) = again(1, 1, 2) + 3.0_c_double

   ! The interval cannot close over an open group.
   call catchem_ccpp_context_close_interval(handle, token, status)
   call require(status == CATCHEM_CONTEXT_PENDING, 'the interval does not close over an open group')

   ! Closing writes the cells a process changed, converted to host units, and nothing else.
   after = state
   expected = host
   call catchem_ccpp_convert_to_host(handle, map, after, host_density, dry_density, host_number, dry_number, expected, &
      errmsg, errflg)
   call require(errflg == 0, 'the reference conversion: '//trim(errmsg))
   host_before = host
   tendency_before = tendency
   call catchem_ccpp_group_publish(handle, token, map, host, tendency, published, max_increment, errmsg, errflg)
   call require(errflg == 0 .and. published, 'the closing scheme publishes the group: '//trim(errmsg))
   changed_slot = map(1)
   other_slot = map(2)
   call require(bits(host(2, 3, changed_slot)) == bits(expected(2, 3, changed_slot)) .and. &
      bits(host(1, 1, other_slot)) == bits(expected(1, 1, other_slot)), &
      'a changed cell holds the converted value')
   call require(host(2, 3, changed_slot) /= host_before(2, 3, changed_slot), 'and it did change')
   call require(bits(tendency(2, 3, changed_slot)) == bits(tendency_before(2, 3, changed_slot) + &
      (host(2, 3, changed_slot) - host_before(2, 3, changed_slot))), &
      'the tendency gains the increment')
   call require(max_increment >= abs(real(host(2, 3, changed_slot) - host_before(2, 3, changed_slot), c_double)), &
      'the largest increment is reported')
   ! Put the two cells back: every other value, the negative one and the unmapped tracer among them, is untouched.
   host(2, 3, changed_slot) = host_before(2, 3, changed_slot)
   host(1, 1, other_slot) = host_before(1, 1, other_slot)
   tendency(2, 3, changed_slot) = tendency_before(2, 3, changed_slot)
   tendency(1, 1, other_slot) = tendency_before(1, 1, other_slot)
   call require(same_bits(host, host_before), 'cells no process changed keep their bits')
   call require(same_bits(tendency, tendency_before), 'and their tendency')
   call catchem_ccpp_context_group_is_open(handle, token, open, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS .and. .not. open, 'publishing closes the group')

   ! A host whose constituents changed while the group was open is refused, untouched.
   call catchem_ccpp_group_state(handle, token, map, host, host_density, dry_density, host_number, dry_number, state, &
      errmsg, errflg)
   call require(errflg == 0, 'a second group opens: '//trim(errmsg))
   if (failures /= 0) stop 1
   state(1, 2, 1) = state(1, 2, 1) + 1.0_c_double
   host(3, 4, map(nspec)) = host(3, 4, map(nspec))*1.5_kind_phys
   host_before = host
   tendency_before = tendency
   call catchem_ccpp_group_publish(handle, token, map, host, tendency, published, max_increment, errmsg, errflg)
   call require(errflg /= 0 .and. .not. published .and. index(errmsg, 'changed between') > 0, &
      'a host changed inside the group is refused: '//trim(errmsg))
   call require(same_bits(host, host_before) .and. same_bits(tendency, tendency_before), 'and is not written')
   call catchem_ccpp_context_group_is_open(handle, token, open, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS .and. .not. open, 'the refused group is discarded')

   ! A process result that cannot be converted fails the whole publication: no cell is written.
   call catchem_ccpp_group_state(handle, token, map, host, host_density, dry_density, host_number, dry_number, state, &
      errmsg, errflg)
   call require(errflg == 0, 'a third group opens: '//trim(errmsg))
   if (failures /= 0) stop 1
   state(1, 1, 1) = state(1, 1, 1) + 1.0_c_double
   state(ncol, nlev, nspec) = -1.0_c_double
   host_before = host
   tendency_before = tendency
   call catchem_ccpp_group_publish(handle, token, map, host, tendency, published, max_increment, errmsg, errflg)
   call require(errflg /= 0 .and. .not. published, 'a negative result fails the publication')
   call require(same_bits(host, host_before) .and. same_bits(tendency, tendency_before), 'and no cell of it is written')

   ! With every group closed the interval closes.
   call catchem_ccpp_context_close_interval(handle, token, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS, 'the interval closes once its groups are closed')
   call catchem_ccpp_context_destroy(handle, status)
   call require(status == CATCHEM_CONTEXT_SUCCESS, 'destroy the context')

   if (failures /= 0) then
      print '(a,i0,a)', 'test_ccpp_group_exchange: ', failures, ' check(s) failed'
      stop 1
   end if
   print '(a)', 'PASS test_ccpp_group_exchange'
contains
   !> Count a failed check and say which.
   !! @param condition True when the check holds.
   !! @param what The behaviour checked.
   subroutine require(condition, what)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: what
      if (condition) return
      failures = failures + 1
      print '(a,a)', 'FAIL: ', trim(what)
   end subroutine require

   !> The gather's conversion of one constituent, with the species' branch taken once and the arithmetic in
   !! the loop, against the checked conversion of one value at a time: the same bits wherever every value
   !! converts, and a refusal wherever one does not.
   subroutine check_layer_conversion()
      integer, parameter :: n1 = 5, n2 = 3
      integer(c_int), parameter :: bases(4) = [CATCHEM_AIR_DRY, CATCHEM_AIR_MOIST, CATCHEM_AIR_TOTAL_CONDENSATE, 9_c_int]
      integer(c_int), parameter :: amounts(3) = [CATCHEM_AMOUNT_MASS_RATIO, CATCHEM_AMOUNT_MOLE_FRACTION, 3_c_int]
      real(c_double), parameter :: weight = 0.06406_c_double
      real(kind_phys) :: values(n1, n2), moist(n1, n2), dry(n1, n2), moist_number(n1, n2), dry_number(n1, n2)
      real(kind_phys) :: spoiled(n1, n2), spoiled_dry(n1, n2), spoiled_dry_number(n1, n2)
      real(c_double) :: fast(n1, n2), reference(n1, n2), weights(2)
      logical :: fast_ok, reference_ok, gas
      integer :: ibasis, iamount, igas, iweight, icase, col, lev, cases_converted
      character(len=96) :: label

      do lev = 1, n2
         do col = 1, n1
            values(col, lev) = 3.7e-9_kind_phys*real(col*col + 7*lev, kind_phys)/3.0_kind_phys
            moist(col, lev) = 1.21_kind_phys - 0.07_kind_phys*real(lev, kind_phys) + 0.013_kind_phys*real(col, kind_phys)
            dry(col, lev) = moist(col, lev)*(1.0_kind_phys - 0.0031_kind_phys*real(col + 2*lev, kind_phys))
         end do
      end do
      values(2, 1) = 0.0_kind_phys
      values(3, 2) = -4.0e-13_kind_phys
      moist_number = moist*2.0786e19_kind_phys
      dry_number = dry*2.0786e19_kind_phys
      weights = [weight, 0.0_c_double]
      cases_converted = 0
      do igas = 1, 2
         gas = igas == 1
         do iamount = 1, size(amounts)
            do ibasis = 1, size(bases)
               do iweight = 1, 2
                  do icase = 1, 5
                     ! Case 1 is a layer that converts; 2 overflows one value; 3 has an infinite one; 4 a zero
                     ! density; 5 a negative density, which would give finite values.
                     spoiled = values
                     spoiled_dry = dry
                     spoiled_dry_number = dry_number
                     if (icase == 2) spoiled(4, 3) = huge(1.0_kind_phys)
                     if (icase == 3) spoiled(1, 2) = huge(1.0_kind_phys)
                     if (icase == 3) spoiled(1, 2) = spoiled(1, 2)*2.0_kind_phys
                     if (icase == 4) spoiled_dry(5, 1) = 0.0_kind_phys
                     if (icase == 4) spoiled_dry_number(5, 1) = 0.0_kind_phys
                     if (icase == 5) spoiled_dry(2, 2) = -dry(2, 2)
                     if (icase == 5) spoiled_dry_number(2, 2) = -dry_number(2, 2)
                     write (label, '(a,l1,a,i0,a,i0,a,i0,a,i0)') 'gas=', gas, ' amount=', amounts(iamount), ' basis=', &
                        bases(ibasis), ' weight=', iweight, ' case=', icase
                     call one_at_a_time(gas, amounts(iamount), bases(ibasis), weights(iweight), spoiled, moist, &
                        spoiled_dry, moist_number, spoiled_dry_number, reference, reference_ok)
                     call catchem_ccpp_host_to_dry(gas, amounts(iamount), bases(ibasis), weights(iweight), spoiled, moist, &
                        spoiled_dry, moist_number, spoiled_dry_number, fast, fast_ok)
                     ! The loop may refuse a layer the checked conversion accepts (the gather then converts it
                     ! one value at a time), never the reverse.
                     call require(reference_ok .or. .not. fast_ok, &
                        'a layer with a value that does not convert is refused: '//trim(label))
                     if (fast_ok) then
                        cases_converted = cases_converted + 1
                        call require(all(transfer(fast, [0_c_int64_t], size(fast)) == &
                           transfer(reference, [0_c_int64_t], size(reference))), &
                           'the loop gives the bits of the checked conversion: '//trim(label))
                     end if
                     if (icase == 1 .and. iweight == 1 .and. reference_ok) then
                        call require(fast_ok, 'a layer whose every value converts is converted in the loop: '//trim(label))
                     end if
                  end do
               end do
            end do
         end do
      end do
      call require(cases_converted >= 8, 'the loop converted the dry and the moist cases of gases and aerosols')
   end subroutine check_layer_conversion

   !> The gather's conversion as it was: every value through the checked procedure of its kind.
   !! @param gas True for a gas.
   !! @param amount_type The host's amount type.
   !! @param air_basis The host's air basis.
   !! @param molecular_weight Molecular weight in kg mol-1.
   !! @param host_values One constituent in host units.
   !! @param host_density Moist-air mass density.
   !! @param dry_density Dry-air mass density.
   !! @param host_number_density Moist-air number density.
   !! @param dry_number_density Dry-air number density.
   !! @param converted The constituent in CATChem's units.
   !! @param ok True when every value converted.
   subroutine one_at_a_time(gas, amount_type, air_basis, molecular_weight, host_values, host_density, dry_density, &
      host_number_density, dry_number_density, converted, ok)
      logical, intent(in) :: gas
      integer(c_int), intent(in) :: amount_type, air_basis
      real(c_double), intent(in) :: molecular_weight
      real(kind_phys), intent(in) :: host_values(:, :), host_density(:, :), dry_density(:, :)
      real(kind_phys), intent(in) :: host_number_density(:, :), dry_number_density(:, :)
      real(c_double), intent(out) :: converted(:, :)
      logical, intent(out) :: ok
      integer :: col, lev
      integer(c_int) :: cvt_status
      real(c_double) :: host_value
      ok = .true.
      converted = 0.0_c_double
      if (amount_type /= CATCHEM_AMOUNT_MOLE_FRACTION .and. amount_type /= CATCHEM_AMOUNT_MASS_RATIO) ok = .false.
      if (amount_type == CATCHEM_AMOUNT_MOLE_FRACTION .and. .not. gas) ok = .false.
      if (.not. ok) return
      do lev = 1, size(host_values, 2)
         do col = 1, size(host_values, 1)
            host_value = max(0.0_c_double, real(host_values(col, lev), c_double))
            if (gas) then
               if (amount_type == CATCHEM_AMOUNT_MASS_RATIO) then
                  call catchem_gas_mass_ratio_to_dry_ppmv(host_value, amount_type, air_basis, molecular_weight, &
                     real(host_density(col, lev), c_double), real(dry_density(col, lev), c_double), &
                     converted(col, lev), cvt_status)
               else
                  call catchem_host_ppmv_to_dry(host_value, amount_type, air_basis, &
                     real(host_number_density(col, lev), c_double), real(dry_number_density(col, lev), c_double), &
                     converted(col, lev), cvt_status)
               end if
            else
               call catchem_aerosol_mass_ratio_to_dry_ug_kg(host_value, amount_type, air_basis, &
                  real(host_density(col, lev), c_double), real(dry_density(col, lev), c_double), &
                  converted(col, lev), cvt_status)
            end if
            if (cvt_status /= CATCHEM_CONVERSION_OK) ok = .false.
         end do
      end do
   end subroutine one_at_a_time

   !> Fill the host arrays with distinct positive values, one negative mapped value and moist densities.
   subroutine fill_host()
      integer :: col, lev, slot
      do slot = 1, nspec + 1
         do lev = 1, nlev
            do col = 1, ncol
               host(col, lev, slot) = 1.0e-9_kind_phys*real(col + 10*lev + 100*slot, kind_phys)
               tendency(col, lev, slot) = 1.0e-12_kind_phys*real(col + lev + slot, kind_phys)
            end do
         end do
      end do
      host(1, nlev, map(nspec)) = -1.0e-12_kind_phys
      do lev = 1, nlev
         do col = 1, ncol
            host_density(col, lev) = 1.2_kind_phys - 0.1_kind_phys*real(lev, kind_phys) + 0.01_kind_phys*real(col, kind_phys)
            dry_density(col, lev) = host_density(col, lev)*(1.0_kind_phys - 0.003_kind_phys*real(col + lev, kind_phys))
         end do
      end do
      host_number = host_density*2.08e25_kind_phys
      dry_number = dry_density*2.08e25_kind_phys
   end subroutine fill_host

   !> The bits of a host value.
   !! @param value The value.
   !! @return Its binary64 pattern.
   pure integer(c_int64_t) function bits(value)
      real(kind_phys), intent(in) :: value
      bits = transfer(real(value, c_double), 0_c_int64_t)
   end function bits

   !> Compare two host arrays bit for bit.
   !! @param left First array.
   !! @param right Second array.
   !! @return True when every element has the same bits.
   pure logical function same_bits(left, right)
      real(kind_phys), intent(in) :: left(:, :, :), right(:, :, :)
      same_bits = all(transfer(real(left, c_double), [0_c_int64_t], size(left)) == &
         transfer(real(right, c_double), [0_c_int64_t], size(right)))
   end function same_bits

   !> Compare two arrays in CATChem's units bit for bit.
   !! @param left First array.
   !! @param right Second array.
   !! @return True when every element has the same bits.
   pure logical function same_bits_c(left, right)
      real(c_double), intent(in) :: left(:, :, :), right(:, :, :)
      same_bits_c = all(transfer(left, [0_c_int64_t], size(left)) == transfer(right, [0_c_int64_t], size(right)))
   end function same_bits_c
end program test_ccpp_group_exchange
