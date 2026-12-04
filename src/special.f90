module special
   !
   ! This module contains all variables for the case of an imposed IC dipole,
   ! an imposed external magnetic field and a special boundary forcing to excite
   ! inertial modes
   !

   use precision_mod
   use constants, only: zero, pi, half, ci, two
   use useful, only: logWrite
   use truncation, only: l_axi

   implicit none

   private

   !-- Magnetic field potentials of imposed inner core field:
   !   This is calculated only once and is constant in time.
   logical, public :: lGrenoble
   real(cp), public :: BIC

   !-- Control parameters for the external magnetic field:
   integer, public :: n_imp       ! Controls external field model
   integer, public :: l_imp       ! Mode of external field (dipole,quadrupole etc.)
   real(cp), public :: rrMP       ! Magnetopause radius
   real(cp), public :: amp_imp    ! Amplitude of the time varying osc
   real(cp), public :: expo_imp   ! Exponent for decay
   real(cp), public :: bmax_imp   ! Location of maximum in g_ext/g_int

   logical, public :: l_curr      ! Switch for current loop at the equator
   real(cp), public :: Le         ! Lehnert number defined by the magnetic field at the centre
   real(cp), public :: amp_curr   ! Amplitude of magnetic field of current loop to be scaled by Lehnert
   real(cp), public :: loopRadRatio   ! Radius ratio of outer boundary/current loop
   real(cp), public, allocatable :: fac_loop(:)  ! Array of factors for computing magnetic field for loop

   !-- Parameters for a toroidal boundary forcing of symmetry (m,m) or (m+1,m)
   !-- to excite inertial modes of desired symmetry
   !-- Can be applied to inner or outer boundary
   integer, public :: m_mode_ic, m_mode_ma          ! Order of forcing
   real(cp), public :: amp_mode_ic, amp_mode_ma     ! Amplitude of forcing
   real(cp), public :: omega_mode_ic, omega_mode_ma ! Frequency of forcing
   integer, public :: mode_symm_ic, mode_symm_ma    ! Symmetry of forcing: 1 : eq symm, 0 : eq antisymm

   !-- Parameters for libration with ellipticity of the CMB and ICB
   real(cp), public :: ellipticity_cmb    ! Ellipticity of CMB, used for libration
   real(cp), public :: ellipticity_icb    ! Ellipticity of ICB, used for libration
   real(cp), public :: ellip_fac_cmb      ! d/d\phi (Y22) * d/dt exp(i\omega t) at CMB
   real(cp), public :: ellip_fac_icb      ! d/d\phi (Y22) * d/dt exp(i\omega t) at ICB

   !-- Eccentricity tides at the outer boundary
   real(cp), public :: h_tide             ! Peak total tidal wall displacement
   real(cp), public :: ecc_tide           ! Orbital eccentricity
   real(cp), public :: omega_orb          ! Orbital mean motion
   integer, parameter, public :: n_tide=4 ! Number of tidal components
   integer, public :: tide_comp(n_tide)   ! (l,m,n) codes of the components to include (0 = unused)
   integer, parameter, public :: tide_n(n_tide)=[1, 1, 2, 3] ! Orbital harmonic n of each component
   integer, parameter, public :: tide_m(n_tide)=[0, 2, 2, 2] ! Azimuthal wavenumber m of each component
   real(cp), public :: tide_coeff(n_tide) ! Spectral coefficient of each component's displacement disp_2m
   real(cp), public :: tide_omega(n_tide) ! Fluid-frame frequency of each component
   real(cp), public :: l2_h2_ratio        ! Ratio of tidal Love numbers l2/h2 for lateral motion of the outer boundary (see Beuthe 2015)
   real(cp), public :: tide_disp20=0.0_cp    ! Radial displacement, (2,0)
   complex(cp), public :: tide_disp22=zero  ! Radial displacement, (2,2)
   real(cp), public :: tide_ddisp20=0.0_cp   ! Radial velocity, (2,0)
   complex(cp), public :: tide_ddisp22=zero ! Radial velocity, (2,2)

   logical, public  :: l_vr_cmb    ! Radial flow BCs at CMB
   logical, public  :: l_vr_icb    ! Radial flow BCs at ICB
   real(cp), public :: ampForce           ! Amplitude of external body force

   public :: get_tide, get_tidal_components

contains

   subroutine get_tidal_components(oek)
      !
      ! Tidal components (l=2,m,n) of the eccentricity tide (Ogilvie 2014),
      ! fluid-frame frequency omega_tide = n*omega_orb - m*Omega and peak wall
      ! displacement, scaled such that the peak total displacement is h_tide
      !

      !-- Input variable:
      real(cp), intent(in) :: oek  ! Rotation rate Omega = 1/E

      !-- Local variables:
      real(cp), parameter :: y20_norm=sqrt(5.0_cp/(4.0_cp*pi)) ! Peak of Y_20 (poles)
      real(cp), parameter :: y22_norm=half*sqrt(7.5_cp/pi)     ! Peak of 2|Y_22| (equator)
      integer, parameter :: n_samp=500 ! Samples of the orbital phase
      character(len=80) :: message
      real(cp) :: disp(n_tide) ! Signed peak wall displacement of each component
      real(cp) :: alpha, a, b, peak
      integer :: k

      tide_omega(:)=real(tide_n(:),cp)*omega_orb-real(tide_m(:),cp)*oek
      tide_coeff(:)=0.0_cp
      disp(:)=0.0_cp

      do k=1,n_tide
         select case (tide_comp(k))
            case (201) ! O(e): radial tide
               disp(1)=-1.5_cp*ecc_tide
            case (221) ! O(e)
               disp(2)=-0.375_cp*ecc_tide
            case (222) ! O(1): main bulge, most important for asynchronous tides
               disp(3)=0.75_cp
            case (223) ! O(e)
               disp(4)=2.625_cp*ecc_tide
         end select
      end do

      !-- Zero out static components
      where ( abs(tide_omega(:)) <= 1.0e-10_cp*max(abs(omega_orb), oek) ) disp(:)=0.0_cp

      if ( l_axi ) where ( tide_m(:) /= 0 ) disp(:)=0.0_cp

      if ( maxval(abs(disp)) == 0.0_cp ) return

      !-- Calculate peak total displacement over 2*pi orbital phase, to
      !-- scale the components to h_tide
      peak=0.0_cp
      do k=0,n_samp-1
         alpha=two*pi*real(k,cp)/real(n_samp,cp)
         a=sum(disp(:)*cos(tide_n(:)*alpha), mask=tide_m(:) == 0)
         b=abs(sum(disp(:)*exp(-ci*tide_n(:)*alpha), mask=tide_m(:) == 2))
         peak=max(peak, abs(a), half*abs(a)+b)
      end do
      disp(:)=disp(:)*h_tide/peak

      if ( h_tide /= 0.0_cp ) then
         do k=1,n_tide
            if ( disp(k) == 0.0_cp ) cycle
            write(message,'(''! Tide (2,'',i1,'','',i1,''): peak disp='',ES10.3, &
            &     '', omega_tide='',ES10.3,'', peak u_r='',ES10.3)') tide_m(k),  &
            &     tide_n(k), abs(disp(k)), tide_omega(k), abs(disp(k)*tide_omega(k))
            call logWrite(message)
         end do
      end if

      !-- Cancel out spherical harmonic normalization
      where ( tide_m(:) == 0 )
         tide_coeff(:)=disp(:)/y20_norm
      elsewhere
         tide_coeff(:)=disp(:)/y22_norm
      end where

   end subroutine get_tidal_components
!------------------------------------------------------------------------------
   subroutine get_tide(time)
      !
      ! Tidal radial displacement of the outer boundary, disp_20 and disp_22, and
      ! its time derivative, at a given time: sets tide_disp20, tide_disp22,
      ! tide_ddisp20 and tide_ddisp22. Called once per stage, before the
      ! boundary values are updated.

      !-- Input variable:
      real(cp), intent(in) :: time

      !-- Local variables:
      complex(cp) :: eiwt
      integer :: k

      tide_disp22 =zero
      tide_ddisp22=zero

      do k=1,n_tide
         if ( tide_coeff(k) == 0.0_cp ) cycle
         if ( tide_m(k) == 0 ) then
            tide_disp20 =tide_coeff(k)*cos(tide_omega(k)*time)
            tide_ddisp20=-tide_coeff(k)*tide_omega(k)*sin(tide_omega(k)*time)
         else
            eiwt=cmplx(cos(tide_omega(k)*time),-sin(tide_omega(k)*time), cp)
            tide_disp22 =tide_disp22+tide_coeff(k)*eiwt
            tide_ddisp22=tide_ddisp22-cmplx(0.0_cp,tide_omega(k),cp)* &
            &            tide_coeff(k)*eiwt
         end if
      end do

   end subroutine get_tide
!------------------------------------------------------------------------------
end module special
