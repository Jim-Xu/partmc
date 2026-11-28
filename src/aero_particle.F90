! Copyright (C) 2005-2012, 2016 Nicole Riemer and Matthew West
! Licensed under the GNU General Public License version 2 or (at your
! option) any later version. See the file COPYING for details.

!> \file
!> The pmc_aero_particle module.

!> The aero_particle_t structure and associated subroutines.
module pmc_aero_particle

  use pmc_util
  use pmc_aero_component
  use pmc_aero_data
  use pmc_spec_file
  use pmc_env_state
  use pmc_constants
  use pmc_mpi
#ifdef PMC_USE_MPI
  use mpi
#endif

  !> Maximum size of aero_components for a single particle.
  integer, parameter :: MAX_AERO_COMPONENT_SIZE = 20

  !> Single aerosol particle data structure.
  !!
  !! The \c vol array stores the total volumes of the different
  !! species that make up the particle. This array must have length
  !! equal to aero_data%%n_spec, so that \c vol(i) is the volume (in
  !! m^3) of the i'th aerosol species.
  type aero_particle_t
     !> Constituent species volumes [length aero_data_n_spec()] (m^3).
     real(kind=dp), allocatable :: vol(:)
     !> Weighting function group number (see \c aero_weight_array_t).
     integer :: weight_group
     !> Weighting function class number (see \c aero_weight_array_t).
     integer :: weight_class
     !> Absorption cross-section (m^2).
     real(kind=dp), allocatable :: absorb_cross_sect(:)
     !> Scattering cross-section (m^2).
     real(kind=dp), allocatable :: scatter_cross_sect(:)
     !> Asymmetry parameter (1).
     real(kind=dp), allocatable :: asymmetry(:)
     !> Refractive index of the shell (1).
     complex(kind=dc), allocatable :: refract_shell(:)
     !> Refractive index of the core (1).
     complex(kind=dc), allocatable :: refract_core(:)
     !> Volume of the core (m^3).
     real(kind=dp) :: core_vol
     !> Water hysteresis curve section (0 = lower, 1 = upper)
     integer :: water_hyst_leg
     !> Unique ID number.
     integer(kind=8) :: id
     !> Array of aerosol components.
     type(aero_component_t), allocatable :: component(:)
     !> First time a constituent was created (s).
     real(kind=dp) :: least_create_time
     !> Last time a constituent was created (s).
     real(kind=dp) :: greatest_create_time
     !> Ice-phase flag.
     logical :: frozen
     !> Immersion freezing temperature (K).
     real(kind=dp) :: imf_temperature
     !> Ice density (kg m^{-3}).
     real(kind=dp) :: den_ice
     !> Ice shape.
     real(kind=dp) :: ice_shape_phi
     !> True number of primary particles contributing to particle.
     integer :: n_primary_parts
  end type aero_particle_t

  !> Next unique ID number to use for a particle.
  integer(kind=8), save :: next_id = 1

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Shift data from one aero_particle_t to another and free the first
  !> one.
  subroutine aero_particle_shift(aero_particle_from, aero_particle_to)

    !> Reference particle (will be deallocated on return).
    type(aero_particle_t), intent(inout) :: aero_particle_from
    !> Destination particle (not allocated on entry).
    type(aero_particle_t), intent(inout) :: aero_particle_to

    call move_alloc(aero_particle_from%vol, aero_particle_to%vol)
    aero_particle_to%weight_group = aero_particle_from%weight_group
    aero_particle_to%weight_class = aero_particle_from%weight_class
    call move_alloc(aero_particle_from%absorb_cross_sect, &
         aero_particle_to%absorb_cross_sect)
    call move_alloc(aero_particle_from%scatter_cross_sect, &
         aero_particle_to%scatter_cross_sect)
    call move_alloc(aero_particle_from%asymmetry, &
         aero_particle_to%asymmetry)
    call move_alloc(aero_particle_from%refract_shell, &
         aero_particle_to%refract_shell)
    call move_alloc(aero_particle_from%refract_core, &
         aero_particle_to%refract_core)
    aero_particle_to%core_vol = aero_particle_from%core_vol
    aero_particle_to%water_hyst_leg = aero_particle_from%water_hyst_leg
    aero_particle_to%id = aero_particle_from%id
    call move_alloc(aero_particle_from%component, aero_particle_to%component)
    aero_particle_to%least_create_time = aero_particle_from%least_create_time
    aero_particle_to%greatest_create_time = &
         aero_particle_from%greatest_create_time
    aero_particle_to%frozen = aero_particle_from%frozen
    aero_particle_to%imf_temperature = aero_particle_from%imf_temperature
    aero_particle_to%den_ice = aero_particle_from%den_ice
    aero_particle_to%ice_shape_phi = aero_particle_from%ice_shape_phi
    aero_particle_to%n_primary_parts = aero_particle_from%n_primary_parts

  end subroutine aero_particle_shift

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Resets an aero_particle to be zero.
  subroutine aero_particle_zero(aero_particle, aero_data)

    !> Particle to zero.
    type(aero_particle_t), intent(inout) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    call ensure_real_array_size(aero_particle%vol, aero_data_n_spec(aero_data))
    aero_particle%vol = 0d0
    aero_particle%weight_group = 0
    aero_particle%weight_class = 0
    call ensure_real_array_size(aero_particle%absorb_cross_sect, n_swbands)
    aero_particle%absorb_cross_sect = 0d0
    call ensure_real_array_size(aero_particle%scatter_cross_sect, n_swbands)
    aero_particle%scatter_cross_sect = 0d0
    call ensure_real_array_size(aero_particle%asymmetry, n_swbands)
    aero_particle%asymmetry = 0d0
    call ensure_complex_array_size(aero_particle%refract_shell, n_swbands)
    aero_particle%refract_shell = (0d0, 0d0)
    call ensure_complex_array_size(aero_particle%refract_core, n_swbands)
    aero_particle%refract_core = (0d0, 0d0)
    aero_particle%core_vol = 0d0
    aero_particle%water_hyst_leg = 0
    aero_particle%id = 0
    if (allocated(aero_particle%component)) deallocate(aero_particle%component)
    allocate(aero_particle%component(0))
    aero_particle%least_create_time = 0d0
    aero_particle%greatest_create_time = 0d0
    aero_particle%frozen = .false.
    aero_particle%imf_temperature = 0d0
    aero_particle%den_ice = const%nan
    aero_particle%ice_shape_phi = const%nan
    aero_particle%n_primary_parts = 0

  end subroutine aero_particle_zero

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Assigns a globally-unique new ID number to the particle.
  subroutine aero_particle_new_id(aero_particle)

    !> Particle to set ID for.
    type(aero_particle_t), intent(inout) :: aero_particle

    aero_particle%id = (next_id - 1) * pmc_mpi_size() + pmc_mpi_rank() + 1
    next_id = next_id + 1

  end subroutine aero_particle_new_id

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Sets the creation times for the particle.
  subroutine aero_particle_set_create_time(aero_particle, create_time)

    !> Particle to set time for.
    type(aero_particle_t), intent(inout) :: aero_particle
    !> Creation time.
    real(kind=dp), intent(in) :: create_time

    aero_particle%component(1)%create_time = create_time
    aero_particle%least_create_time = create_time
    aero_particle%greatest_create_time = create_time

  end subroutine aero_particle_set_create_time

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Set the initial aero_component for a particle.
  subroutine aero_particle_set_component(aero_particle, i_source, create_time)

    !> Particle to set time for.
    type(aero_particle_t), intent(inout) :: aero_particle
    !> Source number for the particle.
    integer, intent(in) :: i_source
    !> Creation time.
    real(kind=dp), intent(in) :: create_time

    if (allocated(aero_particle%component)) deallocate(aero_particle%component)
    allocate(aero_particle%component(1))
    call aero_particle_set_source(aero_particle, i_source)
    call aero_particle_set_create_time(aero_particle, create_time)

  end subroutine aero_particle_set_component

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Gets the list of sources that a particle consists of.
  subroutine aero_particle_get_component_sources(aero_particle, source_list)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> List of sources.
    integer, intent(inout) :: source_list(:)

    integer :: i_comp, i_source

    do i_comp = 1,aero_particle_n_components(aero_particle)
       i_source = aero_particle%component(i_comp)%source_id
       source_list(i_source) = source_list(i_source) + 1
    end do

  end subroutine aero_particle_get_component_sources

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Sets the aerosol particle volumes.
  subroutine aero_particle_set_vols(aero_particle, vols)

    !> Particle.
    type(aero_particle_t), intent(inout) :: aero_particle
    !> New volumes.
    real(kind=dp), intent(in) :: vols(:)

    aero_particle%vol = vols

  end subroutine aero_particle_set_vols

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Sets the aerosol particle source.
  subroutine aero_particle_set_source(aero_particle, i_source)

    !> Particle.
    type(aero_particle_t), intent(inout) :: aero_particle
    !> Source number for the particle.
    integer, intent(in) :: i_source

    aero_particle%component(1)%source_id = i_source

  end subroutine aero_particle_set_source

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Sets the aerosol particle weight group.
  subroutine aero_particle_set_weight(aero_particle, i_group, i_class)

    !> Particle.
    type(aero_particle_t), intent(inout) :: aero_particle
    !> Weight group number for the particle.
    integer, intent(in), optional :: i_group
    !> Weight class number for the particle.
    integer, intent(in), optional :: i_class

    if (present(i_group)) aero_particle%weight_group = i_group
    if (present(i_class)) aero_particle%weight_class = i_class

  end subroutine aero_particle_set_weight

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total mass of the particle (kg).
  elemental real(kind=dp) function aero_particle_mass(aero_particle, aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_mass = sum(aero_particle%vol * aero_data%density)

  end function aero_particle_mass

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Mass of a single species in the particle (kg).
  elemental real(kind=dp) function aero_particle_species_mass(aero_particle, &
       i_spec, aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Species number to find mass of.
    integer, intent(in) :: i_spec
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_species_mass = aero_particle%vol(i_spec) &
         * aero_data%density(i_spec)

  end function aero_particle_species_mass

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Mass of all species in the particle (kg).
  function aero_particle_species_masses(aero_particle, aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Return value.
    real(kind=dp) :: aero_particle_species_masses(aero_data_n_spec(aero_data))

    aero_particle_species_masses = aero_particle%vol * aero_data%density

  end function aero_particle_species_masses

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total moles in the particle (1).
  elemental real(kind=dp) function aero_particle_moles(aero_particle, &
       aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_moles = sum(aero_particle%vol * aero_data%density &
         / aero_data%molec_weight)

  end function aero_particle_moles

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total volume of the particle (m^3).
  elemental real(kind=dp) function aero_particle_volume(aero_particle)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle

    aero_particle_volume = sum(aero_particle%vol)

  end function aero_particle_volume

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Volume of a single species in the particle (m^3).
  elemental real(kind=dp) function aero_particle_species_volume( &
       aero_particle, i_spec)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Species number to find volume of.
    integer, intent(in) :: i_spec

    aero_particle_species_volume = aero_particle%vol(i_spec)

  end function aero_particle_species_volume

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total dry volume of the particle (m^3).
  elemental real(kind=dp) function aero_particle_dry_volume(aero_particle, &
       aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    integer :: i_spec

    aero_particle_dry_volume = 0d0
    do i_spec = 1,aero_data_n_spec(aero_data)
       if (i_spec /= aero_data%i_water) then
          aero_particle_dry_volume = aero_particle_dry_volume &
               + aero_particle%vol(i_spec)
       end if
    end do

  end function aero_particle_dry_volume

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total volume (dry or wet) of the particle (m^3).
  elemental real(kind=dp) function aero_particle_volume_maybe_dry( &
       aero_particle, aero_data, dry_volume)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Whether the desired volume is dry (otherwise wet).
    logical, intent(in) :: dry_volume

    if (dry_volume) then
       aero_particle_volume_maybe_dry &
            = aero_particle_dry_volume(aero_particle, aero_data)
    else
       aero_particle_volume_maybe_dry = aero_particle_volume(aero_particle)
    end if

  end function aero_particle_volume_maybe_dry

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total radius of the particle (m).
  elemental real(kind=dp) function aero_particle_radius(aero_particle, &
       aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_radius = aero_data_vol2rad(aero_data, &
         aero_particle_volume(aero_particle))

  end function aero_particle_radius

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total dry radius of the particle (m).
  elemental real(kind=dp) function aero_particle_dry_radius(aero_particle, &
       aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_dry_radius = aero_data_vol2rad(aero_data, &
         aero_particle_dry_volume(aero_particle, aero_data))

  end function aero_particle_dry_radius

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total diameter of the particle (m).
  elemental real(kind=dp) function aero_particle_diameter(aero_particle, &
       aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_diameter = 2d0 * aero_particle_radius(aero_particle, &
         aero_data)

  end function aero_particle_diameter

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total dry diameter of the particle (m).
  elemental real(kind=dp) function aero_particle_dry_diameter(aero_particle, &
       aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_dry_diameter &
         = 2d0 * aero_particle_dry_radius(aero_particle, aero_data)

  end function aero_particle_dry_diameter

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Mobility diameter of the particle (m).
  real(kind=dp) function aero_particle_mobility_diameter(aero_particle, &
       aero_data, env_state)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Environment state.
    type(env_state_t), intent(in) :: env_state

    real(kind=dp) :: volume, mobility_radius

    volume = aero_particle_volume(aero_particle)
    mobility_radius = fractal_vol_to_mobility_rad(aero_data%fractal, &
         volume, env_state%temp, env_state%pressure)
    aero_particle_mobility_diameter = rad2diam(mobility_radius)

  end function aero_particle_mobility_diameter

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Average density of the particle (kg/m^3).
  real(kind=dp) function aero_particle_density(aero_particle, aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_density = aero_particle_mass(aero_particle, aero_data) &
         / aero_particle_volume(aero_particle)

  end function aero_particle_density

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the volume-average of the non-water elements of quantity.
  real(kind=dp) function aero_particle_average_solute_quantity( &
       aero_particle, aero_data, quantity)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Quantity to average.
    real(kind=dp), intent(in) :: quantity(:)

    real(kind=dp) :: ones(aero_data_n_spec(aero_data))

    ones = 1d0
    aero_particle_average_solute_quantity = &
         aero_particle_total_solute_quantity(aero_particle, &
         aero_data, quantity) &
         / aero_particle_total_solute_quantity(aero_particle, aero_data, ones)

  end function aero_particle_average_solute_quantity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the volume-total of the non-water elements of quantity.
  real(kind=dp) function aero_particle_total_solute_quantity(aero_particle, &
       aero_data, quantity)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Quantity to total.
    real(kind=dp), intent(in) :: quantity(:)

    real(kind=dp) total
    integer i

    total = 0d0
    do i = 1,aero_data_n_spec(aero_data)
       if (i /= aero_data%i_water) then
          total = total + aero_particle%vol(i) * quantity(i)
       end if
    end do
    aero_particle_total_solute_quantity = total

  end function aero_particle_total_solute_quantity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the water element of quantity.
  real(kind=dp) function aero_particle_average_water_quantity(aero_particle, &
       aero_data, quantity)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Quantity to average.
    real(kind=dp), intent(in) :: quantity(:)

    call assert(420016623, aero_data%i_water > 0)
    aero_particle_average_water_quantity = quantity(aero_data%i_water)

  end function aero_particle_average_water_quantity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the volume-total of the water element of quantity.
  real(kind=dp) function aero_particle_total_water_quantity(aero_particle, &
       aero_data, quantity)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Quantity to total.
    real(kind=dp), intent(in) :: quantity(:)

    call assert(223343210, aero_data%i_water > 0)
    aero_particle_total_water_quantity &
         = aero_particle%vol(aero_data%i_water) &
         * quantity(aero_data%i_water)

  end function aero_particle_total_water_quantity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the water molecular weight.
  !> (kg/mole)
  real(kind=dp) function aero_particle_water_molec_weight(aero_data)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    call assert(772012490, aero_data%i_water > 0)
    aero_particle_water_molec_weight &
         = aero_data%molec_weight(aero_data%i_water)

  end function aero_particle_water_molec_weight

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the average of the solute molecular weight (kg/mole).
  real(kind=dp) function aero_particle_solute_molec_weight(aero_particle, &
       aero_data)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_solute_molec_weight &
         = aero_particle_average_solute_quantity(aero_particle, &
         aero_data, aero_data%molec_weight)

  end function aero_particle_solute_molec_weight

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the average of the solute ion number (1).
  real(kind=dp) function aero_particle_solute_num_ions(aero_particle, &
       aero_data)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle

    aero_particle_solute_num_ions &
         = aero_particle_average_solute_quantity(aero_particle, &
         aero_data, real(aero_data%num_ions, kind=dp))

  end function aero_particle_solute_num_ions

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the water density (kg/m^3).
  real(kind=dp) function aero_particle_water_density(aero_data)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    call assert(235482108, aero_data%i_water > 0)
    aero_particle_water_density = aero_data%density(aero_data%i_water)

  end function aero_particle_water_density

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the average of the solute densities (kg/m^3).
  real(kind=dp) function aero_particle_solute_density(aero_particle, &
       aero_data)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle

    aero_particle_solute_density &
         = aero_particle_average_solute_quantity(aero_particle, &
         aero_data, aero_data%density)

  end function aero_particle_solute_density

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the water mass (kg).
  real(kind=dp) function aero_particle_water_mass(aero_particle, aero_data)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle

    call assert(888636139, aero_data%i_water > 0)
    aero_particle_water_mass = aero_particle%vol(aero_data%i_water) &
         * aero_data%density(aero_data%i_water)

  end function aero_particle_water_mass

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the total solute mass (kg).
  real(kind=dp) function aero_particle_solute_mass(aero_particle, aero_data)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle

    aero_particle_solute_mass &
         = aero_particle_total_solute_quantity(aero_particle, &
         aero_data, aero_data%density)

  end function aero_particle_solute_mass

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the total solute volume (m^3).
  real(kind=dp) function aero_particle_solute_volume(aero_particle, &
       aero_data)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle

    real(kind=dp) :: ones(aero_data_n_spec(aero_data))

    ones = 1d0
    aero_particle_solute_volume &
         = aero_particle_total_solute_quantity(aero_particle, &
         aero_data, ones)

  end function aero_particle_solute_volume

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the total solute radius (m).
  real(kind=dp) function aero_particle_solute_radius(aero_particle, &
       aero_data)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_solute_radius &
         = aero_data_vol2rad(aero_data, &
         aero_particle_solute_volume(aero_particle, aero_data))

  end function aero_particle_solute_radius

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the average of the solute kappas (1).
  real(kind=dp) function aero_particle_solute_kappa(aero_particle, aero_data)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle

    real(kind=dp) :: kappa(aero_data_n_spec(aero_data))

    kappa = aero_particle_spec_kappas(aero_data)
    aero_particle_solute_kappa &
         = aero_particle_average_solute_quantity(aero_particle, &
         aero_data, kappa)

  end function aero_particle_solute_kappa

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the kappa of every species (1): from the number of ions for
  !> the species that dissociate, the kappa of the aerosol data for the
  !> others, and 0 for water.
  function aero_particle_spec_kappas(aero_data)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    !> Return value.
    real(kind=dp) :: aero_particle_spec_kappas(aero_data_n_spec(aero_data))

    real(kind=dp) :: M_w, rho_w, M_a, rho_a
    integer :: i_spec

    M_w = aero_particle_water_molec_weight(aero_data)
    rho_w = aero_particle_water_density(aero_data)
    do i_spec = 1,aero_data_n_spec(aero_data)
       if (i_spec == aero_data%i_water) then
          aero_particle_spec_kappas(i_spec) = 0d0
       elseif (aero_data%num_ions(i_spec) > 0) then
          call assert_msg(123681459, aero_data%kappa(i_spec) == 0d0, &
               "species has nonzero num_ions and kappa: " &
               // trim(aero_data%name(i_spec)))
          M_a = aero_data%molec_weight(i_spec)
          rho_a = aero_data%density(i_spec)
          aero_particle_spec_kappas(i_spec) = M_w * rho_a / (M_a * rho_w) &
               * real(aero_data%num_ions(i_spec), kind=dp)
       else
          aero_particle_spec_kappas(i_spec) = aero_data%kappa(i_spec)
       end if
    end do

  end function aero_particle_spec_kappas

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the approximate critical relative humidity (1).
  real(kind=dp) function aero_particle_approx_crit_rel_humid(aero_particle, &
       aero_data, env_state)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Environment state.
    type(env_state_t), intent(in) :: env_state

    real(kind=dp) :: kappa, diam, C, A

    kappa = aero_particle_solute_kappa(aero_particle, aero_data)
    C = sqrt(4d0 * env_state_A(env_state)**3 / 27d0)
    diam = aero_particle_diameter(aero_particle, aero_data)
    aero_particle_approx_crit_rel_humid = C / sqrt(kappa * diam**3) + 1d0

  end function aero_particle_approx_crit_rel_humid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the critical relative humidity (1) using a constant water
  !> surface tension. For the effective surface tension (EST) treatment
  !> that accounts for organic surface films, use
  !> aero_particle_crit_rel_humid_est instead.
  real(kind=dp) function aero_particle_crit_rel_humid(aero_particle, &
       aero_data, env_state)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Environment state.
    type(env_state_t), intent(in) :: env_state

    real(kind=dp) :: kappa, crit_diam, dry_diam, A

    A = env_state_A(env_state)
    dry_diam = aero_particle_dry_diameter(aero_particle, aero_data)
    crit_diam = aero_particle_crit_diameter(aero_particle, aero_data, &
         env_state)
    kappa = aero_particle_solute_kappa(aero_particle, aero_data)
    if (kappa < 1d-30) then
       aero_particle_crit_rel_humid = exp(A / crit_diam)
    else
       aero_particle_crit_rel_humid = (crit_diam**3 - dry_diam**3) &
            / (crit_diam**3 - dry_diam**3 * (1 - kappa)) * exp(A / crit_diam)
    end if

  end function aero_particle_crit_rel_humid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the critical relative humidity (1) using the effective
  !> surface tension (EST), accounting for organic surface films via the
  !> per-species sigma in aero_data. For the standard constant surface
  !> tension treatment, use aero_particle_crit_rel_humid.
  real(kind=dp) function aero_particle_crit_rel_humid_est(aero_particle, &
       aero_data, env_state)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Environment state.
    type(env_state_t), intent(in) :: env_state

    real(kind=dp) :: A, dry_diam, kappa, d, eff_surf_eng

    ! Kelvin A parameter without surface tension; the effective surface
    ! tension (eff_surf_eng) is applied explicitly below.
    A = 4d0 * const%water_molec_weight &
         / (const%univ_gas_const * env_state%temp * const%water_density)
    dry_diam = aero_particle_dry_diameter(aero_particle, aero_data)
    kappa = aero_particle_solute_kappa(aero_particle, aero_data)
    if (kappa < 1d-30) then
       ! no soluble material: the film model does not apply (see
       ! aero_particle_crit_diameter_est()), use the standard treatment
       aero_particle_crit_rel_humid_est = aero_particle_crit_rel_humid( &
            aero_particle, aero_data, env_state)
       return
    end if
    if (aero_data%est_solubility_factor > 0d0) then
       ! the film-forming organics dissolve in the growing droplet
       call aero_particle_crit_est_solubility(aero_particle, aero_data, &
            env_state, d, aero_particle_crit_rel_humid_est, eff_surf_eng)
       return
    end if
    d = aero_particle_crit_diameter_est(aero_particle, aero_data, env_state, &
         eff_surf_eng)

    if (d == dry_diam) then
       aero_particle_crit_rel_humid_est = exp(A * eff_surf_eng / dry_diam)
    else
       aero_particle_crit_rel_humid_est = (d**3 - dry_diam**3) &
            / (d**3 - dry_diam**3 * (1d0 - kappa)) * exp(A * eff_surf_eng / d)
    end if

  end function aero_particle_crit_rel_humid_est
  
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !> Returns the critical diameter (m).
  !!
  !! The method is as follows. We need to solve the polynomial
  !! equation \f$f(D)\f$ given in Eq. (7) of
  !!
  !! N. Riemer, M. West, R. Zaveri, D. Easter, "Estimating black
  !! carbon aging time-scales with a particle-resolved aerosol
  !! model", Aerosol Science 41, 143-158, 2010.
  !!
  !! This is the equation:
  !! \f[
  !!     f(D) = D^6 + c_4 D^4 + c_3 D^3 + c_0,
  !! \f]
  !! where \f$c_4 < 0\f$, \f$c_3 < 0\f$, and \f$c_0 > 0\f$. There is
  !! unique solution for \f$D > D_{\rm dry}\f$, as shown in the above
  !! paper.
  !!
  !! The polynomial has first derivative which factors like
  !! \f[
  !!     f'(D) = 6 D^5 + 4 c_4 D^3 + 3 c_3 D^2
  !!           = (3 D^2 + 4 c_4) D^3 + (D^3 + c_3) 3 D^2.
  !! \f]
  !! The first term is positive for \f$D > (-4 c_4 / 3)^{1/2}\f$ and
  !! the second is positive for \f$D > (-c_3)^{1/3}\f$. If we take
  !! \f[
  !!     D_0 = max((-4 c_4 / 3)^{1/2}, (-c_3)^{1/3})
  !! \f]
  !! then we have that \f$f'(D) > 0\f$ for \f$D > D_0\f$. Similarly,
  !! \f[
  !!     f''(D) = 30 D^4 + 12 c_4 D^2 + 6 c_3 D
  !!            = (5 D^2 + 4 c_4) 3 D^2 + (5 D^3 + 2 c_3) 3 D,
  !! \f]
  !! so \f$f''(D) > 0\f$ for \f$D > D_0\f$ (as this ensures that \f$D
  !! > (-4 c_4 / 5)^{1/2}\f$ and \f$D > (-2 c_3 / 5)^{1/3}\f$).
  !!
  !! Thus for $D > D_0$ we have that the first and second derivatives
  !! of $f(D)$ are positive, so Newton's method starting from
  !! \f$D_0\f$ will converge quadratically. This is the scheme used
  !! here.
  real(kind=dp) function aero_particle_crit_diameter(aero_particle, &
       aero_data, env_state)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Environment state.
    type(env_state_t), intent(in) :: env_state

    integer, parameter :: CRIT_DIAM_MAX_ITER = 100

    real(kind=dp) :: kappa, dry_diam, A, c4, c3, c0, d, f, df, dd
    integer :: i_newton

    A = env_state_A(env_state)
    dry_diam = aero_particle_dry_diameter(aero_particle, aero_data)
    kappa = aero_particle_solute_kappa(aero_particle, aero_data)
    if (kappa < 1d-30) then
       ! bail out early for hydrophobic particles
       aero_particle_crit_diameter = dry_diam
       return
    end if

    c4 = - 3d0 * dry_diam**3 * kappa / A
    c3 = - dry_diam**3 * (2d0 - kappa)
    c0 = dry_diam**6 * (1d0 - kappa)

    ! Newton's method for f(d) = d^6 + c4 d^4 + c3 d^3 + c0
    d = max(sqrt(-4d0 / 3d0 * c4), (-c3)**(1d0/3d0))
    do i_newton = 1,CRIT_DIAM_MAX_ITER
       f = d**6 + c4 * d**4 + c3 * d**3 + c0
       df = 6 * d**5 + 4 * c4 * d**3 + 3 * c3 * d**2
       dd = f / df
       d = d - dd
       if (abs(dd / d) < 1d-14) then
          exit
       end if
    end do
    call warn_assert_msg(408545686, i_newton < CRIT_DIAM_MAX_ITER, &
         "critical diameter Newton loop failed to converge")
    call warn_assert_msg(353290871, d >= dry_diam, &
         "critical diameter Newton loop converged to invalid solution")
    aero_particle_crit_diameter = d

  end function aero_particle_crit_diameter
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns the critical diameter (m) using the effective surface
  !> tension (EST). Also returns the effective surface tension at the
  !> critical diameter through eff_surf_eng.
  !!
  !! With an organic surface film the effective surface tension varies
  !! with wet diameter (it transitions from the organic value on a thick
  !! film to the soluble-core value once the film is diluted). This can
  !! give the equilibrium (Kohler) saturation curve S(D) two local
  !! maxima. The critical supersaturation is the largest barrier the
  !! droplet must cross, i.e. the *global* maximum of S(D) for D >
  !! D_dry, and the critical diameter is the D at which it occurs.
  !!
  !! We locate the global maximum with a coarse logarithmic scan of S(D)
  !! and then refine the corresponding stationary point (a root of the
  !! equilibrium condition f(D) = 0, where f = 0 at every extremum of
  !! S(D)) with a bracketed Newton iteration (rtsafe). Unlike an
  !! unbracketed Newton started far from D_dry, this cannot run away to a
  !! negative diameter or converge onto the wrong (outer) root, so it is
  !! robust across the whole particle population.
  real(kind=dp) function aero_particle_crit_diameter_est(&
       aero_particle, aero_data, env_state, eff_surf_eng)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Effective surface tension at the critical diameter (J m^-2).
    real(kind=dp), intent(out) :: eff_surf_eng

    integer, parameter :: CRIT_DIAM_MAX_ITER = 100
    integer, parameter :: CRIT_DIAM_N_SCAN = 300
    real(kind=dp), parameter :: CRIT_DIAM_SCAN_MAX_FACTOR = 1d4
    integer :: i, i_newton, i_best
    real(kind=dp) :: kappa, dry_diam, A, surf_eng_organic, v_solid, v_org
    real(kind=dp) :: soluble_volume, sum_sol_sigma, delta_min
    real(kind=dp) :: r_solid, v_delta_solid, c_1, c_2, c_3, c_4
    real(kind=dp) :: d, f, df, eff, s, s_best, d_best, log_fac
    real(kind=dp) :: x_lo, x_hi, f_lo, f_hi, dd, dxold
    logical :: valid

    kappa = aero_particle_solute_kappa(aero_particle, aero_data)
    if ((aero_data%est_solubility_factor > 0d0) .and. (kappa >= 1d-30)) then
       ! the film-forming organics dissolve in the growing droplet
       call aero_particle_crit_est_solubility(aero_particle, aero_data, &
            env_state, aero_particle_crit_diameter_est, s, eff_surf_eng)
       return
    end if

    ! Kelvin A parameter without surface tension; the effective surface
    ! tension is applied explicitly through the eff_surf_eng terms below.
    A = 4d0 * const%water_molec_weight &
         / (const%univ_gas_const * env_state%temp * const%water_density)
    dry_diam = aero_particle_dry_diameter(aero_particle, aero_data)
    ! minimum thickness of the organic film (m)
    delta_min = aero_data%est_delta_min
    surf_eng_organic = aero_particle_surf_eng_organic(aero_particle, aero_data)
    v_solid = aero_particle_solid_volume(aero_particle, aero_data)
    v_org = aero_particle_film_volume(aero_particle, aero_data)
    ! These soluble sums are constant for the particle, so resolve them (and the
    ! species-name lookups they need) once here rather than on every scan point.
    call aero_particle_soluble_sums(aero_particle, aero_data, soluble_volume, &
         sum_sol_sigma)

    c_1 = 3d0 * dry_diam**3 * kappa / A
    c_2 = (2d0 - kappa) * dry_diam**3
    c_3 = (1d0 - kappa) * dry_diam**6
    c_4 = 2d0 * const%pi * delta_min ! d_2_v_delta_d
    if (v_solid > 0d0) then
       r_solid = sphere_vol2rad(v_solid)
       v_delta_solid = sphere_rad2vol(r_solid + delta_min) &
            - sphere_rad2vol(r_solid)
    end if

    if (kappa < 1d-30) then
       ! Hydrophobic particle: no soluble material, so there is no Köhler
       ! activation barrier. Return the dry diameter. The film model needs
       ! an aqueous core (it divides by a soluble volume that is zero at
       ! D_dry), so the particle is treated as in the standard routine
       ! aero_particle_crit_diameter(), with the surface tension of water.
       aero_particle_crit_diameter_est = dry_diam
       eff_surf_eng = const%water_surf_eng
       return
    end if

    ! Coarse logarithmic scan for the global maximum of the Kohler curve.
    log_fac = log(CRIT_DIAM_SCAN_MAX_FACTOR) &
         / real(CRIT_DIAM_N_SCAN - 1, kind=dp)
    d_best = dry_diam
    s_best = - huge(1d0)
    i_best = 0
    do i = 1, CRIT_DIAM_N_SCAN
       d = dry_diam * exp(log_fac * real(i - 1, kind=dp))
       call est_residual(d, f, df, eff, valid)
       if (.not. valid) cycle
       s = (d**3 - dry_diam**3) / (d**3 - dry_diam**3 * (1d0 - kappa)) &
            * exp(A * eff / d)
       if (s > s_best) then
          s_best = s
          d_best = d
          i_best = i
       end if
    end do

    if (i_best <= 1) then
       ! no activation barrier resolved above D_dry: treat as non-activating
       aero_particle_crit_diameter_est = dry_diam
       call est_residual(dry_diam, f, df, eff_surf_eng, valid)
       return
    end if

    ! The one remaining failure mode: the global maximum lies beyond the top
    ! of the scan range (i_best at the last node). The bracket expansion below
    ! still tries to recover it, but flag it so it is not silently trusted.
    call warn_assert_msg(408545686, i_best < CRIT_DIAM_N_SCAN, &
         "critical diameter scan reached its upper bound; " &
         // "the Köhler maximum may lie above CRIT_DIAM_SCAN_MAX_FACTOR * D_dry")

    ! Bracket the stationary point around the coarse maximum: f < 0 while
    ! S is still rising and f > 0 once S is falling.
    x_lo = dry_diam * exp(log_fac * real(i_best - 2, kind=dp))
    x_hi = dry_diam * exp(log_fac &
         * real(min(i_best + 1, CRIT_DIAM_N_SCAN) - 1, kind=dp))
    call est_residual(x_lo, f_lo, df, eff, valid)
    call est_residual(x_hi, f_hi, df, eff, valid)
    do i = 1, CRIT_DIAM_MAX_ITER
       if (f_lo <= 0d0) exit
       x_lo = x_lo / 1.1d0
       call est_residual(x_lo, f_lo, df, eff, valid)
    end do
    do i = 1, CRIT_DIAM_MAX_ITER
       if (f_hi >= 0d0) exit
       x_hi = x_hi * 1.1d0
       call est_residual(x_hi, f_hi, df, eff, valid)
    end do

    ! Safeguarded Newton (rtsafe) on f(D) = 0 within [x_lo, x_hi].
    d = d_best
    dxold = x_hi - x_lo
    dd = dxold
    do i_newton = 1, CRIT_DIAM_MAX_ITER
       call est_residual(d, f, df, eff, valid)
       if (f < 0d0) then
          x_lo = d
       else
          x_hi = d
       end if
       if ((df == 0d0) &
            .or. (((d - x_hi) * df - f) * ((d - x_lo) * df - f) > 0d0) &
            .or. (abs(2d0 * f) > abs(dxold * df))) then
          dxold = dd
          dd = 0.5d0 * (x_hi - x_lo)
          d = x_lo + dd
       else
          dxold = dd
          dd = f / df
          d = d - dd
       end if
       if (abs(dd) < 1d-13 * d) exit
    end do

    ! No convergence assert is needed here: the bracketed solver cannot leave
    ! [x_lo, x_hi], and d >= dry_diam holds by construction (the scan starts at
    ! D_dry). The only genuine failure mode is caught by the scan-range warning
    ! above. (Warning 353290871 is retired for that reason.)

    ! Report the effective surface tension at the critical diameter.
    call est_residual(d, f, df, eff_surf_eng, valid)
    aero_particle_crit_diameter_est = d

  contains

    !> Evaluates the equilibrium residual f(d) and its derivative df(d)
    !> together with the effective surface tension eff(d) at wet diameter
    !> d, for the host particle. valid is .false. in the degenerate
    !> regime where an organic film cannot even coat the insoluble core,
    !> in which case the particle is treated as non-activating.
    subroutine est_residual(d, f, df, eff, valid)

      !> Wet diameter (m).
      real(kind=dp), intent(in) :: d
      !> Equilibrium residual (zero at every extremum of S(d)).
      real(kind=dp), intent(out) :: f
      !> Derivative of the residual with respect to d.
      real(kind=dp), intent(out) :: df
      !> Effective surface tension at d (J m^-2).
      real(kind=dp), intent(out) :: eff
      !> Whether d is in the activating regime.
      logical, intent(out) :: valid

      real(kind=dp) :: surf_eng_soluble, c_5, v_sol, v_water, r_core, v_delta

      v_sol = sphere_diam2vol(d) - v_solid - v_org
      if (v_sol <= 0d0) then
         ! Diameter below the dry soluble volume: not a physical wet state, and
         ! below the activation barrier. Flag invalid (f < 0 so the bracketed
         ! solver moves the search up out of it).
         eff = const%water_surf_eng
         f = -1d0
         df = 0d0
         valid = .false.
         return
      end if
      valid = .true.
      ! Volume-weighted surface tension of the soluble core, evaluated from the
      ! per-particle sums precomputed in the caller (no per-call species lookup).
      v_water = v_sol - soluble_volume
      surf_eng_soluble = (sum_sol_sigma + v_water * const%water_surf_eng) / v_sol
      c_5 = v_org * (surf_eng_organic - surf_eng_soluble)
      if (v_solid == 0d0) then
         r_core = sphere_vol2rad(v_sol)
         v_delta = sphere_rad2vol(r_core + delta_min) - sphere_rad2vol(r_core)
         call est_poly(d, surf_eng_soluble, c_5, v_delta, f, df, eff)
      else
         if (v_sol + v_org > v_delta_solid) then
            r_core = sphere_vol2rad(v_sol + v_solid)
            v_delta = sphere_rad2vol(r_core + delta_min) &
                 - sphere_rad2vol(r_core)
            call est_poly(d, surf_eng_soluble, c_5, v_delta, f, df, eff)
         else
            ! Film cannot form a delta-shell around the solid core: this
            ! non-activating regime lies below the activation barrier, so
            ! we return f < 0 (df = 0 forces the safeguarded solver to take
            ! a bisection step that moves the search up out of it).
            eff = (v_org * surf_eng_organic + v_sol * surf_eng_soluble) &
                 / v_delta_solid
            f = -1d0
            df = 0d0
            valid = .false.
         end if
      end if

    end subroutine est_residual

    !> Evaluates the equilibrium residual, its derivative and the
    !> effective surface tension in the shell-forming regime, given the
    !> soluble surface tension and delta-shell volume at diameter d.
    subroutine est_poly(d, surf_eng_soluble, c_5, v_delta, f, df, eff)

      real(kind=dp), intent(in) :: d, surf_eng_soluble, c_5, v_delta
      real(kind=dp), intent(out) :: f, df, eff

      real(kind=dp) :: d_v_delta, d_eff_surf_eng, d_2_eff_surf_eng, R, d_R

      if (v_org > v_delta) then
         eff = surf_eng_organic
         f = d**6 - c_1 * d**4 / eff - c_2 * d**3 + c_3
         df = 6d0 * d**5 - 4d0 * c_1 * d**3 / eff - 3d0 * c_2 * d**2
      else if (v_org == 0d0) then
         eff = surf_eng_soluble
         f = d**6 - c_1 * d**4 / eff - c_2 * d**3 + c_3
         df = 6d0 * d**5 - 4d0 * c_1 * d**3 / eff - 3d0 * c_2 * d**2
      else
         eff = surf_eng_soluble + c_5 / v_delta
         d_v_delta = 2d0 * const%pi * delta_min * (d - delta_min)
         d_eff_surf_eng = - c_5 * d_v_delta / v_delta**2
         R = eff - d * d_eff_surf_eng
         d_2_eff_surf_eng = (c_5 / v_delta**3) &
              * (2d0 * d_v_delta**2 - v_delta * c_4)
         d_R = - d * d_2_eff_surf_eng
         f = R * (d**6 - c_2 * d**3 + c_3) - c_1 * d**4
         df = d_R * (d**6 - c_2 * d**3 + c_3) &
              + R * (6d0 * d**5 - 3d0 * c_2 * d**2) - 4d0 * c_1 * d**3
      end if

    end subroutine est_poly

  end function aero_particle_crit_diameter_est
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Critical diameter (m), critical relative humidity (1) and effective
  !> surface tension at the critical diameter (J m^-2) with the effective
  !> surface tension (EST) of an organic film that dissolves in the
  !> growing droplet.
  !!
  !! The EST without solubility keeps all film-forming organic matter in
  !! the film whatever the amount of water. That is the simplified
  !! organic film model of Ovadnevaite et al. (2017, Nature 546, 637-641,
  !! Supplementary Information 3.5), which they give as the upper limit
  !! of the surface tension reduction; in their equilibrium model with
  !! liquid-liquid phase separation, the lower limit, the organic
  !! compounds dissolve as the droplet grows, the more oxygenated ones
  !! and those of larger particles before the droplet activates. Here
  !! the film-forming organic species dissolve as in the kappa-Koehler
  !! theory with solubility of Petters and Kreidenweis (2008, Atmos.
  !! Chem. Phys. 8, 6273-6279, Eqs. 5-10): of species \f$i\f$ with the
  !! solubility \f$C_i\f$ (volume of the species per unit volume of
  !! water, aero_data_spec_solubility()) and the dry volume \f$V_i\f$,
  !! the fraction \f$x_i = \min(1, C_i V_{\rm w} / V_i)\f$ is dissolved
  !! at the water volume \f$V_{\rm w}\f$, every species on its own. The
  !! dissolved part is in the aqueous core and contributes \f$\kappa_i
  !! x_i V_i\f$ to the water uptake; the undissolved part \f$(1 - x_i)
  !! V_i\f$ takes up no water and forms the film, whose coverage of the
  !! core and effective surface tension follow as in
  !! aero_particle_crit_diameter_est(). The film-forming species without
  !! organic carbon (\c aero_data%%om_oc is 0) have no O:C and therefore
  !! no solubility: they stay in the film and count in kappa as they do
  !! without solubility.
  !!
  !! The saturation ratio \f$S(D)\f$ has kinks where a species is
  !! dissolved completely and where the film stops covering the core, so
  !! its global maximum for \f$D > D_{\rm dry}\f$ is located without
  !! derivatives: a logarithmic scan as in
  !! aero_particle_crit_diameter_est(), then two finer scans, each
  !! between the neighbours of the largest value of the scan before.
  subroutine aero_particle_crit_est_solubility(aero_particle, aero_data, &
       env_state, crit_diam, crit_rel_humid, eff_surf_eng)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Critical diameter (m).
    real(kind=dp), intent(out) :: crit_diam
    !> Critical relative humidity (1).
    real(kind=dp), intent(out) :: crit_rel_humid
    !> Effective surface tension at the critical diameter (J m^-2).
    real(kind=dp), intent(out) :: eff_surf_eng

    !> Number of diameters of the first scan and largest diameter of
    !> that scan relative to the dry diameter.
    integer, parameter :: N_SCAN = 300
    real(kind=dp), parameter :: SCAN_MAX_FACTOR = 1d4
    !> Number of diameters of each of the two finer scans.
    integer, parameter :: N_FINE = 200
    !> Number of finer scans.
    integer, parameter :: N_REFINE = 2

    integer :: n_film
    real(kind=dp) :: film_vol(size(AERO_ORGANIC_SPEC_NAME)), &
         film_sol(size(AERO_ORGANIC_SPEC_NAME)), &
         film_kappa(size(AERO_ORGANIC_SPEC_NAME)), &
         film_sigma(size(AERO_ORGANIC_SPEC_NAME))
    logical :: film_dissolves(size(AERO_ORGANIC_SPEC_NAME))
    real(kind=dp) :: spec_kappa(aero_data_n_spec(aero_data))
    integer :: i, i_spec, i_best, i_refine
    real(kind=dp) :: A, dry_diam, v_dry, kappa_vol_all, v_solid, &
         soluble_volume, sum_sol_sigma, delta_min, r_solid, v_delta_solid
    real(kind=dp) :: d, s, eff, s_best, d_best, eff_best, d_lo, d_hi, &
         log_fac, d_prev, d_next
    logical :: valid

    A = 4d0 * const%water_molec_weight &
         / (const%univ_gas_const * env_state%temp * const%water_density)
    dry_diam = aero_particle_dry_diameter(aero_particle, aero_data)
    spec_kappa = aero_particle_spec_kappas(aero_data)
    v_dry = 0d0
    kappa_vol_all = 0d0
    do i_spec = 1,aero_data_n_spec(aero_data)
       if (i_spec == aero_data%i_water) cycle
       v_dry = v_dry + aero_particle%vol(i_spec)
       kappa_vol_all = kappa_vol_all &
            + aero_particle%vol(i_spec) * spec_kappa(i_spec)
    end do
    delta_min = aero_data%est_delta_min
    v_solid = aero_particle_solid_volume(aero_particle, aero_data)
    call aero_particle_soluble_sums(aero_particle, aero_data, soluble_volume, &
         sum_sol_sigma)
    v_delta_solid = 0d0
    if (v_solid > 0d0) then
       r_solid = sphere_vol2rad(v_solid)
       v_delta_solid = sphere_rad2vol(r_solid + delta_min) &
            - sphere_rad2vol(r_solid)
    end if

    ! the film-forming species of the particle
    call aero_particle_est_film_species(aero_particle, aero_data, n_film, &
         film_vol, film_sol, film_kappa, film_sigma, film_dissolves)

    ! first scan
    log_fac = log(SCAN_MAX_FACTOR) / real(N_SCAN - 1, kind=dp)
    d_best = dry_diam
    s_best = - huge(1d0)
    eff_best = const%water_surf_eng
    i_best = 0
    do i = 1,N_SCAN
       d = dry_diam * exp(log_fac * real(i - 1, kind=dp))
       call saturation(d, s, eff, valid)
       if (.not. valid) cycle
       if (s > s_best) then
          s_best = s
          d_best = d
          eff_best = eff
          i_best = i
       end if
    end do

    if (i_best <= 1) then
       ! no activation barrier above the dry diameter: as in
       ! aero_particle_crit_rel_humid_est() without solubility
       crit_diam = dry_diam
       call saturation(dry_diam, s, eff_surf_eng, valid)
       crit_rel_humid = exp(A * eff_surf_eng / dry_diam)
       return
    end if
    call warn_assert_msg(721850493, i_best < N_SCAN, &
         "critical diameter scan with solubility reached its upper bound")

    ! finer scans between the neighbours of the largest value
    d_lo = dry_diam * exp(log_fac * real(i_best - 2, kind=dp))
    d_hi = dry_diam * exp(log_fac * real(min(i_best + 1, N_SCAN) - 1, kind=dp))
    do i_refine = 1,N_REFINE
       log_fac = log(d_hi / d_lo) / real(N_FINE - 1, kind=dp)
       i_best = 0
       do i = 1,N_FINE
          d = d_lo * exp(log_fac * real(i - 1, kind=dp))
          call saturation(d, s, eff, valid)
          if (.not. valid) cycle
          if (s > s_best) then
             s_best = s
             d_best = d
             eff_best = eff
             i_best = i
          end if
       end do
       ! no larger value in this scan: the largest so far stays
       if (i_best == 0) exit
       d_prev = d_lo * exp(log_fac * real(max(i_best - 1, 1) - 1, kind=dp))
       d_next = d_lo * exp(log_fac * real(min(i_best + 1, N_FINE) - 1, kind=dp))
       d_lo = d_prev
       d_hi = d_next
    end do

    crit_diam = d_best
    crit_rel_humid = s_best
    eff_surf_eng = eff_best

  contains

    !> Saturation ratio and effective surface tension at wet diameter d.
    !> valid is .false. where d is no physical wet state or the film
    !> cannot coat the insoluble core (as in est_residual of
    !> aero_particle_crit_diameter_est()).
    subroutine saturation(d, s, eff, valid)

      !> Wet diameter (m).
      real(kind=dp), intent(in) :: d
      !> Saturation ratio in equilibrium with the droplet (1).
      real(kind=dp), intent(out) :: s
      !> Effective surface tension (J m^-2).
      real(kind=dp), intent(out) :: eff
      !> Whether d is in the activating regime.
      logical, intent(out) :: valid

      integer :: i_film
      real(kind=dp) :: v_water, undissolved, v_film, sum_film_sigma, &
           kappa_vol, kappa, v_sol, surf_eng_soluble, surf_eng_film, &
           r_core, v_delta

      ! dissolution of the film-forming species
      v_water = max(sphere_diam2vol(d) - v_dry, 0d0)
      v_film = 0d0
      sum_film_sigma = 0d0
      kappa_vol = kappa_vol_all
      do i_film = 1,n_film
         if (film_dissolves(i_film)) then
            undissolved = film_vol(i_film) * (1d0 - min(1d0, &
                 film_sol(i_film) * v_water / film_vol(i_film)))
            kappa_vol = kappa_vol - film_kappa(i_film) * undissolved
         else
            undissolved = film_vol(i_film)
         end if
         v_film = v_film + undissolved
         sum_film_sigma = sum_film_sigma + undissolved * film_sigma(i_film)
      end do
      kappa = kappa_vol / v_dry

      s = 0d0
      v_sol = sphere_diam2vol(d) - v_solid - v_film
      if (v_sol <= 0d0) then
         eff = const%water_surf_eng
         valid = .false.
         return
      end if
      valid = .true.
      surf_eng_soluble = (sum_sol_sigma &
           + (v_sol - soluble_volume) * const%water_surf_eng) / v_sol
      surf_eng_film = 0d0
      if (v_film > 0d0) surf_eng_film = sum_film_sigma / v_film
      if ((v_solid == 0d0) .or. (v_sol + v_film > v_delta_solid)) then
         r_core = sphere_vol2rad(v_sol + v_solid)
         v_delta = sphere_rad2vol(r_core + delta_min) - sphere_rad2vol(r_core)
         if (v_film > v_delta) then
            eff = surf_eng_film
         else if (v_film == 0d0) then
            eff = surf_eng_soluble
         else
            eff = surf_eng_soluble &
                 + v_film * (surf_eng_film - surf_eng_soluble) / v_delta
         end if
      else
         eff = (v_film * surf_eng_film + v_sol * surf_eng_soluble) &
              / v_delta_solid
         valid = .false.
         return
      end if
      if (kappa < 1d-30) then
         s = exp(A * eff / d)
      else
         s = (d**3 - dry_diam**3) / (d**3 - dry_diam**3 * (1d0 - kappa)) &
              * exp(A * eff / d)
      end if

    end subroutine saturation

  end subroutine aero_particle_crit_est_solubility

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> The film-forming organic species of a particle for the effective
  !> surface tension (EST) treatment with solubility: the organic
  !> species with a surface tension below that of water
  !> (aero_data_spec_in_film()) that the particle contains.
  subroutine aero_particle_est_film_species(aero_particle, aero_data, &
       n_film, film_vol, film_sol, film_kappa, film_sigma, film_dissolves)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Number of film-forming species of the particle.
    integer, intent(out) :: n_film
    !> Volume of each of them in the particle (m^3).
    real(kind=dp), intent(out) :: film_vol(size(AERO_ORGANIC_SPEC_NAME))
    !> Solubility (volume per unit volume of water, see
    !> aero_data_spec_solubility()).
    real(kind=dp), intent(out) :: film_sol(size(AERO_ORGANIC_SPEC_NAME))
    !> Kappa (1).
    real(kind=dp), intent(out) :: film_kappa(size(AERO_ORGANIC_SPEC_NAME))
    !> Surface tension (J m^-2).
    real(kind=dp), intent(out) :: film_sigma(size(AERO_ORGANIC_SPEC_NAME))
    !> Whether the species dissolves: those without organic carbon have
    !> no O:C and therefore no solubility; they stay in the film and
    !> count in kappa.
    logical, intent(out) :: film_dissolves(size(AERO_ORGANIC_SPEC_NAME))

    real(kind=dp) :: spec_kappa(aero_data_n_spec(aero_data))
    integer :: i_org_spec, i_spec

    spec_kappa = aero_particle_spec_kappas(aero_data)
    n_film = 0
    do i_org_spec = 1,size(AERO_ORGANIC_SPEC_NAME)
       i_spec = aero_data_spec_by_name(aero_data, &
            AERO_ORGANIC_SPEC_NAME(i_org_spec))
       if (i_spec == 0) cycle
       if (.not. aero_data_spec_in_film(aero_data, i_spec)) cycle
       if (aero_particle%vol(i_spec) <= 0d0) cycle
       n_film = n_film + 1
       film_vol(n_film) = aero_particle%vol(i_spec)
       film_sigma(n_film) = aero_data%sigma(i_spec)
       film_kappa(n_film) = spec_kappa(i_spec)
       film_dissolves(n_film) = (aero_data%om_oc(i_spec) > 0d0)
       film_sol(n_film) = aero_data_spec_solubility(aero_data, i_spec)
    end do

  end subroutine aero_particle_est_film_species

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total organic volume in the particle (m^3).
  real(kind=dp) function aero_particle_organic_volume(aero_particle, aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    integer :: i_org_spec, i_spec

    aero_particle_organic_volume = 0d0

    do i_org_spec = 1, size(AERO_ORGANIC_SPEC_NAME)
       i_spec = aero_data_spec_by_name(aero_data, &
            AERO_ORGANIC_SPEC_NAME(i_org_spec))
       ! aero_data_spec_by_name returns 0 for a name absent from aero_data;
       ! skip it rather than indexing vol(0) out of bounds.
       if (i_spec > 0) then
          aero_particle_organic_volume = aero_particle_organic_volume &
               + aero_particle%vol(i_spec)
       end if
    end do

  end function aero_particle_organic_volume

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Volume of the organic matter of the particle that forms the surface
  !> film of the effective surface tension (EST) treatment (m^3): the
  !> organic species with a surface tension below that of water (see
  !> aero_data_spec_in_film()). The other organic species are part of
  !> the aqueous core (see aero_particle_soluble_sums()).
  real(kind=dp) function aero_particle_film_volume(aero_particle, aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    integer :: i_org_spec, i_spec

    aero_particle_film_volume = 0d0

    do i_org_spec = 1, size(AERO_ORGANIC_SPEC_NAME)
       i_spec = aero_data_spec_by_name(aero_data, &
            AERO_ORGANIC_SPEC_NAME(i_org_spec))
       ! skip names absent from aero_data (spec_by_name returns 0)
       if (i_spec > 0) then
          if (aero_data_spec_in_film(aero_data, i_spec)) then
             aero_particle_film_volume = aero_particle_film_volume &
                  + aero_particle%vol(i_spec)
          end if
       end if
    end do

  end function aero_particle_film_volume

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Mass of the organic matter of the particle (kg), which is the
  !> total mass of the species with a positive \c aero_data%om_oc.
  elemental real(kind=dp) function aero_particle_organic_mass( &
       aero_particle, aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_organic_mass = sum(aero_particle%vol * aero_data%density, &
         mask=(aero_data%om_oc > 0d0))

  end function aero_particle_organic_mass

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Mass of the organic carbon of the particle (kg). Every species
  !> with a positive \c aero_data%om_oc contributes its mass divided by
  !> its OM:OC.
  elemental real(kind=dp) function aero_particle_organic_carbon_mass( &
       aero_particle, aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    aero_particle_organic_carbon_mass = sum(aero_particle%vol &
         * aero_data%density / aero_data%om_oc, mask=(aero_data%om_oc > 0d0))

  end function aero_particle_organic_carbon_mass

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Average atomic oxygen-to-carbon ratio O:C of the organic matter of
  !> the particle (1), or 0 for a particle without organic carbon.
  !!
  !! The species are averaged with their moles of carbon as weights. As
  !! the carbon mass of a species is its mass divided by its OM:OC,
  !! \f[ \mbox{O:C} = \frac{\sum_i (m_i / \mbox{OM:OC}_i) \,
  !!      \mbox{O:C}_i}{\sum_i m_i / \mbox{OM:OC}_i} \f]
  !! where the sums are over the species with a positive
  !! \c aero_data%om_oc and \f$m_i\f$ is the mass of species \f$i\f$.
  elemental real(kind=dp) function aero_particle_o_c(aero_particle, &
       aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    real(kind=dp) :: carbon_mass

    carbon_mass = aero_particle_organic_carbon_mass(aero_particle, aero_data)
    if (carbon_mass > 0d0) then
       aero_particle_o_c = sum(aero_particle%vol * aero_data%density &
            / aero_data%om_oc * aero_data%o_c, &
            mask=(aero_data%om_oc > 0d0)) / carbon_mass
    else
       aero_particle_o_c = 0d0
    end if

  end function aero_particle_o_c

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Ratio of organic mass to organic carbon mass OM:OC of the organic
  !> matter of the particle (1), or 0 for a particle without organic
  !> carbon.
  elemental real(kind=dp) function aero_particle_om_oc(aero_particle, &
       aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    real(kind=dp) :: carbon_mass

    carbon_mass = aero_particle_organic_carbon_mass(aero_particle, aero_data)
    if (carbon_mass > 0d0) then
       aero_particle_om_oc = aero_particle_organic_mass(aero_particle, &
            aero_data) / carbon_mass
    else
       aero_particle_om_oc = 0d0
    end if

  end function aero_particle_om_oc
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Total solid (insoluble) volume in the particle (m^3).
  real(kind=dp) function aero_particle_solid_volume(aero_particle, aero_data)

    !> Particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    integer :: i_solid_spec, i_spec
    character(len=AERO_NAME_LEN), parameter, dimension(2) :: &
    solid_spec = ["OIN   ", "BC    "]

    aero_particle_solid_volume = 0d0

    do i_solid_spec = 1, size(solid_spec)
       i_spec = aero_data_spec_by_name(aero_data, solid_spec(i_solid_spec))
       ! skip names absent from aero_data (spec_by_name returns 0)
       if (i_spec > 0) then
          aero_particle_solid_volume = aero_particle_solid_volume &
               + aero_particle%vol(i_spec)
       end if
    end do

  end function aero_particle_solid_volume
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Returns two diameter-independent per-particle sums over the soluble
  !> species of the aqueous core: the total soluble volume and the
  !> volume-weighted surface-tension sum \f$\sum_i V_i \sigma_i\f$. The
  !> soluble species are the soluble inorganic species and the organic
  !> species that do not form the surface film (those with the surface
  !> tension of water, see aero_data_spec_in_film()). The caller resolves these
  !> once and then forms the soluble-core surface tension at any wet diameter
  !> by cheap arithmetic, avoiding per-diameter species-name lookups.
  subroutine aero_particle_soluble_sums(aero_particle, aero_data, &
       soluble_volume, sum_sol_sigma)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Total soluble volume (m^3).
    real(kind=dp), intent(out) :: soluble_volume
    !> Volume-weighted surface-tension sum \f$\sum_i V_i \sigma_i\f$ (m J m^-2).
    real(kind=dp), intent(out) :: sum_sol_sigma

    integer :: i_sol_spec, i_org_spec, i_spec
    character(len=AERO_NAME_LEN), parameter, dimension(7) :: &
    sol_spec = ["SO4   ", "NO3   ", "Cl    ", "NH4   ", "CO3   ", &
                "Na    ", "Ca    "]

    soluble_volume = 0d0
    sum_sol_sigma = 0d0
    do i_sol_spec = 1, size(sol_spec)
       i_spec = aero_data_spec_by_name(aero_data, sol_spec(i_sol_spec))
       ! skip names absent from aero_data (spec_by_name returns 0)
       if (i_spec > 0) then
          soluble_volume = soluble_volume + aero_particle%vol(i_spec)
          sum_sol_sigma = sum_sol_sigma &
               + aero_particle%vol(i_spec) * aero_data%sigma(i_spec)
       end if
    end do
    ! organic species that do not form the film are dissolved in the core
    do i_org_spec = 1, size(AERO_ORGANIC_SPEC_NAME)
       i_spec = aero_data_spec_by_name(aero_data, &
            AERO_ORGANIC_SPEC_NAME(i_org_spec))
       if (i_spec > 0) then
          if (.not. aero_data_spec_in_film(aero_data, i_spec)) then
             soluble_volume = soluble_volume + aero_particle%vol(i_spec)
             sum_sol_sigma = sum_sol_sigma &
                  + aero_particle%vol(i_spec) * aero_data%sigma(i_spec)
          end if
       end if
    end do

  end subroutine aero_particle_soluble_sums

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
  !> Returns the volume-weighted surface tension of the organic film
  !> (J m^-2).
  real(kind=dp) function aero_particle_surf_eng_organic(aero_particle, aero_data)

    !> Aerosol particle.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data

    real(kind=dp) :: org_volume
    integer :: i_org_spec, i_spec

    org_volume = aero_particle_film_volume(aero_particle, aero_data)
    aero_particle_surf_eng_organic = 0d0

    if (org_volume <= 0d0) then
       ! No organic material in the film: the film surface tension is
       ! undefined. Return zero to avoid a 0/0; the caller only uses this
       ! through c_5 = v_org * (sigma_org - sigma_sol), which is zero when
       ! v_org = 0.
       return
    end if

    ! average over the organic species that form the film
    do i_org_spec = 1, size(AERO_ORGANIC_SPEC_NAME)
      i_spec = aero_data_spec_by_name(aero_data, &
           AERO_ORGANIC_SPEC_NAME(i_org_spec))
      if (i_spec > 0) then
        if (aero_data_spec_in_film(aero_data, i_spec)) then
          aero_particle_surf_eng_organic = aero_particle_surf_eng_organic &
               + aero_particle%vol(i_spec) * &
               aero_data%sigma(i_spec) / org_volume
        end if
      end if
    end do

  end function aero_particle_surf_eng_organic
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Coagulate two particles together to make a new one. The new
  !> particle will not have its ID set.
  subroutine aero_particle_coagulate(aero_particle_1, &
       aero_particle_2, aero_particle_new, aero_data)

    !> First particle.
    type(aero_particle_t), intent(in) :: aero_particle_1
    !> Second particle.
    type(aero_particle_t), intent(in) :: aero_particle_2
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Result particle.
    type(aero_particle_t), intent(inout) :: aero_particle_new


    real(kind=dp) :: ice_vol_1, ice_vol_2
    integer :: n_comp_1, n_comp_2, n_comp_1_new, n_comp_2_new, i
    type(aero_component_t), allocatable :: new_aero_component(:)
    integer :: n_swbands
    integer, allocatable :: sample(:)

    call assert(203741686, size(aero_particle_1%vol) &
         == size(aero_particle_2%vol))
    aero_particle_new%vol = aero_particle_1%vol + aero_particle_2%vol
    aero_particle_new%weight_group = 0
    aero_particle_new%weight_class = 0
    n_swbands = size(aero_particle_1%absorb_cross_sect)
    call ensure_real_array_size(aero_particle_new%absorb_cross_sect, n_swbands)
    call ensure_real_array_size(aero_particle_new%scatter_cross_sect, &
         n_swbands)
    call ensure_real_array_size(aero_particle_new%asymmetry, n_swbands)
    call ensure_complex_array_size(aero_particle_new%refract_shell, n_swbands)
    call ensure_complex_array_size(aero_particle_new%refract_core, n_swbands)
    aero_particle_new%absorb_cross_sect = 0d0
    aero_particle_new%scatter_cross_sect = 0d0
    aero_particle_new%asymmetry = 0d0
    aero_particle_new%refract_shell = (0d0, 0d0)
    aero_particle_new%refract_core = (0d0, 0d0)
    aero_particle_new%core_vol = 0d0
    if ((aero_particle_1%water_hyst_leg == 1) &
         .and. (aero_particle_2%water_hyst_leg == 1)) then
       aero_particle_new%water_hyst_leg = 1
    else
       aero_particle_new%water_hyst_leg = 0
    end if
    aero_particle_new%id = 0
    n_comp_1 = aero_particle_n_components(aero_particle_1)
    call assert_msg(465791384, aero_particle_1%n_primary_parts >= &
         n_comp_1, 'n_primary_parts = ' &
         // trim(integer_to_string(aero_particle_1%n_primary_parts)) &
         // ' is less than n_components = '  &
         // trim(integer_to_string(n_comp_1)))
    n_comp_2 = aero_particle_n_components(aero_particle_2)
    call assert_msg(465791385, aero_particle_2%n_primary_parts >= &
         n_comp_2, 'n_primary_parts = ' &
         // trim(integer_to_string(aero_particle_2%n_primary_parts)) &
         // ' is less than n_components = ' &
         // trim(integer_to_string(n_comp_2)))
    if (n_comp_1 + n_comp_2 >  MAX_AERO_COMPONENT_SIZE) then
       n_comp_1_new = prob_round(real(aero_particle_1%n_primary_parts, &
            kind=dp) / (aero_particle_1%n_primary_parts &
            + aero_particle_2%n_primary_parts) * MAX_AERO_COMPONENT_SIZE)
       n_comp_2_new = MAX_AERO_COMPONENT_SIZE - n_comp_1_new
       allocate(new_aero_component(MAX_AERO_COMPONENT_SIZE))
       call sample_without_replacement(n_comp_1_new, n_comp_1, sample)
       do i = 1,n_comp_1_new
          new_aero_component(i) = aero_particle_1%component(sample(i))
       end do
       call sample_without_replacement(n_comp_2_new, n_comp_2, sample)
       do i = 1,n_comp_2_new
          new_aero_component(i+n_comp_1_new) = aero_particle_2%component( &
               sample(i))
       end do
       aero_particle_new%component = new_aero_component
    else
       new_aero_component = [aero_particle_1%component, &
            aero_particle_2%component]
       call move_alloc(new_aero_component, aero_particle_new%component)
    end if
    aero_particle_new%least_create_time = &
         min(aero_particle_1%least_create_time, &
         aero_particle_2%least_create_time)
    aero_particle_new%greatest_create_time = &
         max(aero_particle_1%greatest_create_time, &
         aero_particle_2%greatest_create_time)
    aero_particle_new%frozen = aero_particle_1%frozen .OR. &
            aero_particle_2%frozen

    ! Assumption: If two particles coagulate, the overall freezing temperature
    ! is determined by the particle with higher freezing temperature.
    aero_particle_new%imf_temperature = max(aero_particle_1%imf_temperature, &
            aero_particle_2%imf_temperature)

    if (aero_particle_new%frozen) then
       ice_vol_1 = aero_particle_1%vol(aero_data%i_water)
       ice_vol_2 = aero_particle_2%vol(aero_data%i_water)

       if (aero_particle_1%frozen .and. aero_particle_2%frozen) then
          ice_vol_1 = aero_particle_1%vol(aero_data%i_water) * &
               const%water_density / aero_particle_1%den_ice
          ice_vol_2 = aero_particle_2%vol(aero_data%i_water) * &
               const%water_density / aero_particle_2%den_ice
          aero_particle_new%den_ice = (aero_particle_1%den_ice * ice_vol_1 + &
               aero_particle_2%den_ice * ice_vol_2) / (ice_vol_1 + ice_vol_2)
       else if(aero_particle_1%frozen) then
          aero_particle_new%den_ice = aero_particle_1%den_ice
       else
          aero_particle_new%den_ice = aero_particle_2%den_ice
       end if
       aero_particle_new%ice_shape_phi = 1d0
    else
       aero_particle_new%den_ice = const%nan
    end if


    aero_particle_new%n_primary_parts = aero_particle_1%n_primary_parts &
         + aero_particle_2%n_primary_parts

  end subroutine aero_particle_coagulate

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Return the number of aerosol components, or -1 if uninitialized.
  elemental integer function aero_particle_n_components(particle)

    !> Particle.
    type(aero_particle_t), intent(in) :: particle

    if (allocated(particle%component)) then
       aero_particle_n_components = size(particle%component)
    else
       aero_particle_n_components = -1
    end if

  end function aero_particle_n_components

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Determines the number of bytes required to pack the given value.
  integer function pmc_mpi_pack_size_aero_particle(val)

    !> Value to pack.
    type(aero_particle_t), intent(in) :: val

    integer :: i

    pmc_mpi_pack_size_aero_particle = &
         pmc_mpi_pack_size_real_array(val%vol) &
         + pmc_mpi_pack_size_integer(val%weight_group) &
         + pmc_mpi_pack_size_integer(val%weight_class) &
         + pmc_mpi_pack_size_real_array(val%absorb_cross_sect) &
         + pmc_mpi_pack_size_real_array(val%scatter_cross_sect) &
         + pmc_mpi_pack_size_real_array(val%asymmetry) &
         + pmc_mpi_pack_size_complex_array(val%refract_shell) &
         + pmc_mpi_pack_size_complex_array(val%refract_core) &
         + pmc_mpi_pack_size_real(val%core_vol) &
         + pmc_mpi_pack_size_integer(val%water_hyst_leg) &
         + pmc_mpi_pack_size_integer64(val%id) &
         + pmc_mpi_pack_size_integer(aero_particle_n_components(val)) &
         + pmc_mpi_pack_size_real(val%least_create_time) &
         + pmc_mpi_pack_size_real(val%greatest_create_time) &
         + pmc_mpi_pack_size_logical(val%frozen) &
         + pmc_mpi_pack_size_real(val%imf_temperature) &
         + pmc_mpi_pack_size_real(val%den_ice) &
         + pmc_mpi_pack_size_real(val%ice_shape_phi) &
         + pmc_mpi_pack_size_integer(val%n_primary_parts)

    do i = 1,aero_particle_n_components(val)
       pmc_mpi_pack_size_aero_particle = pmc_mpi_pack_size_aero_particle &
            + pmc_mpi_pack_size_aero_component(val%component(i))
    end do

  end function pmc_mpi_pack_size_aero_particle

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Packs the given value into the buffer, advancing position.
  subroutine pmc_mpi_pack_aero_particle(buffer, position, val)

    !> Memory buffer.
    character, intent(inout) :: buffer(:)
    !> Current buffer position.
    integer, intent(inout) :: position
    !> Value to pack.
    type(aero_particle_t), intent(in) :: val

#ifdef PMC_USE_MPI
    integer :: prev_position, i

    prev_position = position
    call pmc_mpi_pack_real_array(buffer, position, val%vol)
    call pmc_mpi_pack_integer(buffer, position, val%weight_group)
    call pmc_mpi_pack_integer(buffer, position, val%weight_class)
    call pmc_mpi_pack_real_array(buffer, position, val%absorb_cross_sect)
    call pmc_mpi_pack_real_array(buffer, position, val%scatter_cross_sect)
    call pmc_mpi_pack_real_array(buffer, position, val%asymmetry)
    call pmc_mpi_pack_complex_array(buffer, position, val%refract_shell)
    call pmc_mpi_pack_complex_array(buffer, position, val%refract_core)
    call pmc_mpi_pack_real(buffer, position, val%core_vol)
    call pmc_mpi_pack_integer(buffer, position, val%water_hyst_leg)
    call pmc_mpi_pack_integer64(buffer, position, val%id)
    call pmc_mpi_pack_integer(buffer, position, &
         aero_particle_n_components(val))
    do i = 1,aero_particle_n_components(val)
       call pmc_mpi_pack_aero_component(buffer, position, val%component(i))
    end do
    call pmc_mpi_pack_real(buffer, position, val%least_create_time)
    call pmc_mpi_pack_real(buffer, position, val%greatest_create_time)
    call pmc_mpi_pack_logical(buffer, position, val%frozen)
    call pmc_mpi_pack_real(buffer, position, val%imf_temperature)
    call pmc_mpi_pack_real(buffer, position, val%den_ice)
    call pmc_mpi_pack_real(buffer, position, val%ice_shape_phi)
    call pmc_mpi_pack_integer(buffer, position, val%n_primary_parts)
    call assert(810223998, position - prev_position &
         <= pmc_mpi_pack_size_aero_particle(val))
#endif

  end subroutine pmc_mpi_pack_aero_particle

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Unpacks the given value from the buffer, advancing position.
  subroutine pmc_mpi_unpack_aero_particle(buffer, position, val)

    !> Memory buffer.
    character, intent(inout) :: buffer(:)
    !> Current buffer position.
    integer, intent(inout) :: position
    !> Value to pack.
    type(aero_particle_t), intent(inout) :: val

#ifdef PMC_USE_MPI
    integer :: prev_position, n_components, i

    prev_position = position
    call pmc_mpi_unpack_real_array(buffer, position, val%vol)
    call pmc_mpi_unpack_integer(buffer, position, val%weight_group)
    call pmc_mpi_unpack_integer(buffer, position, val%weight_class)
    call pmc_mpi_unpack_real_array(buffer, position, val%absorb_cross_sect)
    call pmc_mpi_unpack_real_array(buffer, position, val%scatter_cross_sect)
    call pmc_mpi_unpack_real_array(buffer, position, val%asymmetry)
    call pmc_mpi_unpack_complex_array(buffer, position, val%refract_shell)
    call pmc_mpi_unpack_complex_array(buffer, position, val%refract_core)
    call pmc_mpi_unpack_real(buffer, position, val%core_vol)
    call pmc_mpi_unpack_integer(buffer, position, val%water_hyst_leg)
    call pmc_mpi_unpack_integer64(buffer, position, val%id)
    call pmc_mpi_unpack_integer(buffer, position, n_components)
    if (allocated(val%component)) deallocate(val%component)
    if (n_components > -1) then
       allocate(val%component(n_components))
    end if
    do i = 1,n_components
       call pmc_mpi_unpack_aero_component(buffer, position, val%component(i))
    end do
    call pmc_mpi_unpack_real(buffer, position, val%least_create_time)
    call pmc_mpi_unpack_real(buffer, position, val%greatest_create_time)
    call pmc_mpi_unpack_logical(buffer, position, val%frozen)
    call pmc_mpi_unpack_real(buffer, position, val%imf_temperature)
    call pmc_mpi_unpack_real(buffer, position, val%den_ice)
    call pmc_mpi_unpack_real(buffer, position, val%ice_shape_phi)
    call pmc_mpi_unpack_integer(buffer, position, val%n_primary_parts)
    call assert(287447241, position - prev_position &
         <= pmc_mpi_pack_size_aero_particle(val))
#endif

  end subroutine pmc_mpi_unpack_aero_particle

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Check that the particle data is consistent.
  subroutine aero_particle_check(aero_particle, aero_data, &
       continue_on_error)

    !> Aerosol particle to check.
    type(aero_particle_t), intent(in) :: aero_particle
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Whether to continue despite error.
    logical, intent(in) :: continue_on_error

    if (allocated(aero_particle%vol)) then
       if (size(aero_particle%vol) /= aero_data_n_spec(aero_data)) then
          write(0, *) 'ERROR aero_particle A:'
          write(0, *) 'size(aero_particle%vol)', size(aero_particle%vol)
          write(0, *) 'aero_data_n_spec(aero_data)', &
               aero_data_n_spec(aero_data)
          call assert(185878626, continue_on_error)
       end if
    end if

  end subroutine aero_particle_check

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module pmc_aero_particle
