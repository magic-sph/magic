Mantle and Inner Core Namelists
===============================

.. _secMantle:


Mantle Namelist
---------------

This namelist defines mantle properties

* **conductance_ma** (default :f:var:`conductance_ma=0.0 <conductance_ma>`) is a real that defines the conductance (dimensionless) of the mantle in the limit of a thin conductinglayer.

.. _varnRotMa:

* **nRotMa** (default :f:var:`nRotMa=0 <nrotma>`) is an integer that defines the rotation of the mantle:

 +-----------+----------------------------------------------------------------------------------+
 | nRotMa=-1 | Mantle rotates with prescribed rate (see ``omega_ma1``  and ``omega_ma2`` below) |
 +-----------+----------------------------------------------------------------------------------+
 | nRotMa=0  | Fixed, non-rotating mantle                                                       |
 +-----------+----------------------------------------------------------------------------------+
 | nRotMa=1  | Mantle rotates according to torques                                              |
 +-----------+----------------------------------------------------------------------------------+

* **rho_ratio_ma** (default :f:var:`rho_ratio_ma=1 <rho_ratio_ma>`) is a real which gives the density of the mantle in terms of that of the outer core.

* **omega_ma1** (default :f:var:`omega_ma1=0.0 <omega_ma1>`) is a real which defines a mantle rotation rate (used when ``nRotMa=-1``).

* **omegaOsz_ma1** (default :f:var:`omegaOsz_ma1=0.0 <omegaosz_ma1>`) is a real which prescribes the oscillation frequency of the mantle rotation rate. In this case, ``omega_ma1`` is the amplitude of the oscillation.

* **tShift_ma1** (default :f:var:`tShift_ma1=0.0 <tshift_ma1>`) is a real which defines the time shift of the mantle rotation rate ``omega_ma1``.

* **omega_ma2** (default :f:var:`omega_ma2=0.0 <omega_ma2>`) is a real which defines a second mantle rotation rate.

* **omegaOsz_ma2** (default :f:var:`omegaOsz_ma2=0.0 <omegaosz_ma2>`) is a real which defines the oscillation frequency of the second mantle rotation rate ``omega_ma2``.

* **tShift_ma2** (default :f:var:`tShift_ma2=0.0 <tshift_ma2>`) is a real which defines the time shift for ``omega_ma2``.

The resultant prescribed mantle rotation rate is computed as:

.. code-block:: fortran

  omega_ma = omega_ma1*cos(omegaOsz_ma1*(time+tShift_ma1)) + &
             omega_ma2*cos(omegaOsz_ma2*(time+tShift_ma2))

* **ellipticity_cmb** (default :f:var:`ellipticity_cmb=0.0 <ellipticity_cmb>`) is a real which defines the ellipticity of the outer boundary. This is used together with ``omega_ma1`` and ``omegaOsz_ma1`` to represent the effect of a librating ellipsoidal boundary using a radial flow boundary condition.

.. _secTides:

**Eccentricity tides**

The following parameters prescribe the tidal deformation of the outer boundary
due to an eccentric orbit, following the decomposition of the tidal potential
of `Ogilvie (2014) <https://doi.org/10.1146/annurev-astro-081913-035941>`_.
The time-dependent displacement of the boundary enters through a radial flow boundary
condition on the :math:`\ell=2` modes. Each component :math:`(\ell,m,n)=(2,m,n)`
oscillates at the frequency

.. math::
   \hat{\omega} = n\,\omega_{orb} - m\,\Omega

in the rotating frame, with :math:`\Omega` the rotation rate.

* **h_tide** (default :f:var:`h_tide=0.0 <h_tide>`) is a real which defines the maximum radial displacement of the outer boundary, each component is scaled accordingly. Tides are switched on when ``h_tide`` is non zero.

* **ecc_tide** (default :f:var:`ecc_tide=0.0 <ecc_tide>`) is a real which defines the orbital eccentricity. It sets the relative amplitudes of the components.

* **omega_orb** (default :f:var:`omega_orb=0.0 <omega_orb>`) is a real which defines the orbital mean motion :math:`\omega_{orb}`.

* **tide_comp** (default: all components) is an array of up to four integers which selects the tidal components with their :math:`(\ell,m,n)` codes:

 +------+--------------------+--------------------------------+
 | Code | :math:`(\ell,m,n)` | Frequency :math:`\hat{\omega}` |
 +======+====================+================================+
 | 201  | (2,0,1)            | :math:`\omega_{orb}`           |
 +------+--------------------+--------------------------------+
 | 221  | (2,2,1)            | :math:`\omega_{orb}-2\Omega`   |
 +------+--------------------+--------------------------------+
 | 222  | (2,2,2)            | :math:`2(\omega_{orb}-\Omega)` |
 +------+--------------------+--------------------------------+
 | 223  | (2,2,3)            | :math:`3\omega_{orb}-2\Omega`  |
 +------+--------------------+--------------------------------+

 Components with :math:`\hat{\omega}=0` are static and are not included.

* **l2_h2_ratio** (default :f:var:`l2_h2_ratio=0.0 <l2_h2_ratio>`) is a real which defines the ratio of the Love numbers :math:`l_2/h_2`, thus prescribing the lateral motion of the outer boundary relative to its radial motion. It requires a no-slip outer boundary (``ktopv=2``).

The following defines the parameters when one wants to excite inertial modes in
the system artificially using a method similar to `Rieutord et. al 2012
<http://dx.doi.org/10.1103/PhysRevE.86.026304>`_ .

* **amp_mode_ma** (default :f:var:`amp_mode_ma=0.0 <amp_mode_ma>`) is a real which defines the amplitude of forcing on the outer boundary.

* **omega_mode_ma** (default :f:var:`omega_mode_ma=0.0 <omega_mode_ma>`) is a real which defines the frequency of forcing on the outer boundary.

* **m_mode_ma** (default :f:var:`m_mode_ma=0 <m_mode_ma>`) is an integer which defines the wavenumber of the forced mode.

* **mode_symm_ma** (default :f:var:`mode_symm_ma=0 <mode_symm_ma>`) is an integer which defines the symmetry of the forced mode. ``0`` is for an equatorially anti-symmetric mode while ``1`` is for an equatorially symmetric mode.


.. _secInnerCore:

Inner Core Namelist
-------------------

This namelist defines properties of the inner core

* **sigma_ratio** (default :f:var:`sigma_ratio=0.0 <sigma_ratio>`) is a real that defines the conductivity of the inner core with respect to the value of the outer core. ``sigma_ratio=0`` thus corresponds to a non-conducting inner core.

.. _varnRotIc:

* **nRotIc** (default :f:var:`nRotIc=0 <nrotic>`) is an integer that defines the rotation of the inner core. Behaves the same way as :f:var:`nRotMa <nrotma>` (above).

* **rho_ratio_ic** (default :f:var:`rho_ratio_ic=1.0 <rho_ratio_ic>`) is a real which defines the density of the inner core in terms of that of the outer core.

* **gammatau_gravi** (default :f:var:`gammatau_gravi=0.0 <gammatau_gravi>`) is a real. It defines the amplitude of the gravitational torque between the mantle and the inner core following :math:`\Gamma_g = -\Gamma\tau(\omega_{ic}-\omega_{ma})`. When this is non zero the torque with the opposite sign is exerted on the mantle side.

* **BIC** (default :f:var:`BIC=0.0 <bic>`) is a real which gives the imposed dipole field strength at the Inner Core Boundary. Having ``BIC > 0`` implies that the inner core acts as a dipole magnet - as implemented in the DTS experiment at Grenoble, France.

* **Variables prescribing rotation rate of inner core** The following variables are used to prescribe rotation rate of the inner core. They behave in the same way as the corresponding variables for the mantle. They are usd only when ``nRotIC=0``.

  - **omega_ic1** (default :f:var:`omega_ic1=0.0 <omega_ic>`)
  - **omegaOsz_ic1** (default :f:var:`omegaOsz_ic1=0.0 <omegaosz_ic1>`)
  - **tShift_ic1** (default :f:var:`tShift_ic1=0.0 <tshift_ic1>`)
  - **omega_ic2** (default :f:var:`omega_ic2=0.0 <omega_ic2>`)
  - **omegaOsz_ic2** (default :f:var:`omegaOsz_ic2=0.0 <omegaosz_ic2>`)
  - **tShift_ic2** (default :f:var:`tShift_ic2=0.0 <tshift_ic2>`)

As with the mantle, the resultant prescribed rotation rate for the inner core is computed as:

.. code-block:: fortran

  omega_ic = omega_ic1*cos(omegaOsz_ic1*(time+tShift_ic1)) + &
             omega_ic2*cos(omegaOsz_ic2*(time+tShift_ic2))

* **ellipticity_icb** (default :f:var:`ellipticity_cmb=0.0 <ellipticity_cmb>`) is a real which defines the ellipticity of the inner boundary. This is used together with ``omega_ic1`` and ``omegaOsz_ic1`` to represent the effect of a librating ellipsoidal boundary using a radial flow boundary condition.

The following, as for the mantle namelist, is for artificially exciting inertial modes in the spherical shell, but for the inner boundary.

* **amp_mode_ic** (default :f:var:`amp_mode_ic=0.0 <amp_mode_ic>`) is a real which defines the amplitude of forcing on the inner boundary.

* **omega_mode_ic** (default :f:var:`omega_mode_ic=0.0 <omega_mode_ic>`) is a real which defines the frequency of forcing.

* **m_mode_ic** (default :f:var:`m_mode_ic=0 <m_mode_ic>`) is an integer which defines the wavenumber of the forced mode.

* **mode_symm_ic** (default :f:var:`mode_symm_ic=0 <mode_symm_ic>`) is an integer which defines the symmetry of the forced mode. ``0`` is for an equatorially anti-symmetric mode while ``1`` is for an equatorially symmetric mode.
