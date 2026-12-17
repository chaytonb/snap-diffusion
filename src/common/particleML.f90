! SNAP: Servere Nuclear Accident Programme
! Copyright (C) 1992-2026   Norwegian Meteorological Institute
! License: GNU General Public License v3.0 or later

module particleML
    USE iso_fortran_env, only: real64, int16
    implicit none
    private

    !> numerical limit for particle-rad contents so that common computations
    !> like decay or deposition don't become subnormal
    !> (smallest possible normal float: ~1e-38)
    real, parameter :: numeric_limit_rad = 1e-35

!> a simple particle to be stored
    type, public :: particle
        !> x position in grid
        !> grid-cells start from 0.5 and the position is in grid-cells, so 1 means center of
        !> cell 1
        real(real64)   :: x
        !> y position in grid
        !> grid-cells start from 0.5 and the position is in grid-cells, so 1 means center of
        !> cell 1
        real(real64)   :: y
        !> sigma/eta position (vertical)
        real(real64)   :: z
        !> turbulent u velocity
        real(real64)   :: turbvelu
        !> turbulent v velocity
        real(real64)   :: turbvelv
        !> turbulent w velocity
        real(real64)   :: turbvelw
        !> vertical gradient of sigw
        real(real64)   :: dsigwdz
        !> vertical gradient of k (for rdm)
        real(real64)   :: dkdz
        !> local diffusivity (for rdm)
        real(real64)   :: k
        !> Standard deviation of turbulent vertical velocity
        real         :: sigw
        !> Lagrangian timescale
        real         :: tlw = 50
        !> Particle timestep
        real         :: ptstep = 5
        !> height of particle in metres
        real         :: zmetres
        !> forbidden state flag
        integer      :: icbt=1
        !> Whether the stored turbulent velocity is valid for an in-layer Langevin step
        logical      :: langevin_initialized = .false.
        !> sigma/eta at top of boundary layer
        real           :: tbl
        !> top of domain in hybrid coords (only used for non-reflecting well mixed tests)
        real           :: domain_top
        !> radioactive content (Bq)
        real, private  :: rad_
        !> height of boundary layer
        real           :: hbl
        !> gravity in m/s (fixed or computed)
        real           :: grv = 0.
        !> index to the defined component
        integer(int16) :: icomp
        contains
          procedure :: scale_rad, set_rad, rad => get_rad, add_rad, get_set_rad
          procedure :: is_active, inactivate
          procedure, private :: flush_away_denormal
    end type particle

!> storage for extra particle data
    type, public :: extraParticle
        !> u-speed
        real         :: u = 0.
        !> v-speed
        real         :: v = 0.
        !> w-speed
        real         :: w = 0.
        !> map ratio in x direction
        real(real64) :: rmx
        !> map ration in y direction
        real(real64) :: rmy
        !> precipition intensity (mm/hour)
        real         :: prc = 0.
        !> Obukhov Length at particle position
        real         :: ol
        !> Friction velocity at particle position
        real         :: ust
        !> Convective velocity scale at particle position
        real         :: wst
        !> Air density at particle position
        real         :: rho
        !> Gradient of air density at particle position
        real         :: rhograd
        !> vertical index
        integer      :: k
    end type extraParticle

!> the actual particle storage
!>
!> will be allocated in allocatefieldsml::allocatefields
    type(particle), allocatable, public, save :: pdata(:)

    contains
      !> Scale activity of the particle,
      !>
      !> Activity remaining in the particle is
      !> factor * original
      !> The "lost" activity is returned
      real function scale_rad(p, factor) result(removed)
        class(particle), intent(inout) :: p
        real, value :: factor
        real :: previous

        if (.not.p%is_active()) then
          removed = 0.0
          return
        endif

        factor = min(factor, 1.0)
        factor = max(factor, 0.0)

        previous = p%rad_
        p%rad_ = factor * previous
        call p%flush_away_denormal()

        removed = previous - p%rad_
      end function

      !> Set activity of particle
      real function set_rad(p, rad)
        class(particle), intent(inout) :: p
        real, intent(in) :: rad
        p%rad_ = rad
        set_rad = p%rad_
      end function

      !> Get activity of particle
      real pure function get_rad(p)
        class(particle), intent(in) :: p
        get_rad = p%rad_
      end function

      !> Get current activity and set activity
      real function get_set_rad(p, rad) result(previous)
        class(particle), intent(inout) :: p
        real, intent(in) :: rad
        previous = p%rad_
        p%rad_ = rad
      end function

      !> Add activity to the particle
      real function add_rad(p, rad)
        class(particle), intent(inout) :: p
        real, intent(in) :: rad
        p%rad_ = p%rad_ + rad
        add_rad = p%rad_
      end function

      !> Deactivate a particle
      !>
      !> Lost activity is stored as negative
      logical function inactivate(p)
        class(particle), intent(inout) :: p
        if (.not.p%is_active()) then
          inactivate = .false.
          return
        endif
        p%rad_ = -p%rad_
        inactivate = .true.
      end function

      !> Get status of particle
      logical pure function is_active(p)
        class(particle), intent(in) :: p
        is_active = p%rad_ > 0
      end function

      !> Ensure there is a sensible lower limit
      !> for the activity (machine precision)
      subroutine flush_away_denormal(p)
        class(particle), intent(inout) :: p

        if (.not. p%is_active()) return

        if (p%rad_ < numeric_limit_rad) p%rad_ = 0.0
      end subroutine

end module particleML
