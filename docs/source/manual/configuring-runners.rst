=======================
Configuring the runners
=======================

The :doc:`quickstart` uses sensible defaults. This guide covers the parameters
you are most likely to change on the Elegant and FBPIC stages.

Elegant runner
==============

.. code:: python

    e = pySSE.Simulation.TrackerElegant.Elegant_runner(inputdir, 'FEBE1', run_dir)

    # input auto-detects its type: an h5py.File or a .sdds path
    e.set_input(h5py.File('input.h5', 'r'))   # from FBPIC output
    e.set_input('path/to/input.sdds')          # from an existing SDDS file

By default the runner uses the Docker paths, so ``e.run()`` works with no
changes. On HPC or a local machine, override ``e.cmd`` to set the core count
and Pelegant path (find them with ``which Pelegant`` and ``which mpirun``):

.. code:: python

    e.cmd = [
        'mpirun',
        '-np', '32',    # number of cores
        'Pelegant',
        f'{e.name}.ele',
    ]
    e.run()

BDSIM runner
============

BDSIM tracks the beam with Geant4, so losses and secondaries are included.
It needs BDSIM and ``pybdsim``.

Build the BDSIM model from the Elegant lattice and split it at the plasma:

.. code:: python

    import pySSE   # import before pybdsim

    pySSE.Converters.elegant2bdsim_gmad('FEBE.lte', elegant_twi='FEBE.twi',
                                        start_element='CLA-FEA-SIM-DIP-04-END',
                                        end_element='CLA-FEC1-SIM-END-01')
    full = pySSE.Converters.bdsim_gmad('FEBE.gmad')
    before, after = full.splitter('CLA_FEC1_SIM_FOCUS_01')
    before.writer('FEBE_1_components.gmad', 'FEBE_1_sequence.gmad', 'FEBE_1_beam.gmad')
    after.writer('FEBE_2_components.gmad', 'FEBE_2_sequence.gmad')

Chain BDSIM and FBPIC. BDSIM writes into the current folder, so work in ``run_dir``:

.. code:: python

    import os

    os.chdir(run_dir)
    bdsim1 = pySSE.Simulation.TrackerBdsim.Bdsim_runner(run_dir, 'FEBE_1', run_dir)
    fbpic  = pySSE.Simulation.TrackerFBPIC.Fbpic_runner(run_dir, inject="driver")
    bdsim2 = pySSE.Simulation.TrackerBdsim.Bdsim_runner(run_dir, 'FEBE_2', run_dir)

    s = pySSE.Simulation.TrackerBeamline.TrackerBeamline(trackers=[])
    s.set_input_particles('bunch.sdds')   # Elegant bunch at the start element
    for tracker in (bdsim1, fbpic, bdsim2):
        s.add_tracker(tracker)
    s.track(save_step=True)

Plot the results:

.. code:: python

    from pySSE.Plotting import Bdsim

    po = Bdsim.LoadOptics('FEBE_1.root')
    Bdsim.Beta(po)     # also: Sigma, Energy, Emittance, AllPS

FBPIC runner
============

Defaults are set for the CLARA-FEBE plasma stage. Override them before running:

.. code:: python

    f = pySSE.Simulation.TrackerFBPIC.Fbpic_runner(run_dir, inject="driver")

    f.set_Sim_control(
        use_cuda = False,   # False = CPU, True = GPU
        n_order  = -1,      # -1 = infinite order (most accurate; single GPU/CPU)
                            # 32 = finite order (faster; multi-GPU MPI)
        Nm       = 2,       # 1 = cylindrically symmetric (fastest, ideal beam)
                            # 2 = dipole asymmetry (recommended, realistic beams)
                            # 3 = quadrupole asymmetry (strongly misaligned beams)
    )

    f.set_plasma_density(n0=1e22)   # background plasma density [m^-3]
    f.get_lambda_p()                # check the plasma wavelength

    # the window position is set automatically when the bunch is given
    f.set_Moving_Window(
        zmax = 1,     # window length is 2*zmax*lambda_p
        rmax = 1,     # radial extent in units of lambda_p
        Nz   = 341,   # longitudinal grid cells
        Nr   = 96,    # radial grid cells (more cells = finer, slower)
    )

    f.set_sim_length(total_propagation = 2e-3)  # propagation distance [m]

    f.set_plasma_size(
        p_zmin = 0,   # plasma start [lambda_p], z = 0 is the plasma entrance
        p_nz   = 2,   # macro-particles per cell, longitudinal
        p_nr   = 2,   # macro-particles per cell, radial
        p_nt   = 4,   # macro-particles per cell, azimuthal (more = less noise)
    )

    f.set_beam_charge(beam_charge = 250)  # optional; default: the charge of the input bunch

Then inject a beam. Either an analytic Gaussian bunch:

.. code:: python

    f.set_input_Gaussian(
        sigma_z          = 1.4e-5,      # longitudinal RMS [m]
        sigma_r          = 1.85e-5,     # transverse RMS [m]
        n_emit           = 4.426719e-6, # normalised emittance [m.rad]
        n_macroparticles = 262144,
        injection_plane  = 0,           # in units of lambda_p (default: the plasma entrance)
    )

or a real beam from an upstream tracking code:

.. code:: python

    f.set_input_h5(elegant_output_h5)

Finally, run with diagnostics:

.. code:: python

    f.run(
        diag_period   = 0,            # steps between saves; 0 = final step only
        fieldtype     = ['E', 'rho'], # any of 'E', 'B', 'rho', 'J'
        extra_species = None,         # e.g. {'witness': witness_beam}
    )

Laser-driven external injection and betatron radiation
------------------------------------------------------

``inject`` tells the runner what the input bunch is: ``"driver"`` (it drives the
wake itself) or ``"witness"`` (it is accelerated behind a driving laser).
``"both"`` and ``"none"`` (the default) are not implemented yet.

.. code:: python

    f = pySSE.Simulation.TrackerFBPIC.Fbpic_runner(run_dir, inject="witness", betatron=True)

    # call the set_ functions before giving the bunch
    f.set_plasma_density(1e23)
    f.set_sim_length(22e-3)          # total plasma length [m], ramps included
    f.set_plasma_ramp(1e-3, 1e-3)    # up ramp, down ramp [m]
    f.set_driver_laser()             # a0, w0, ctau, lambda0, zf
    f.set_bunch_separation(0.5)      # distance from laser to bunch [lambda_p]

    f.set_input_sdds('/path/to/bunch.sdds')
    f.run()                          # hundreds of thousands of steps: use a GPU

With ``betatron=True`` the radiation of the bunch (10 eV - 20 keV, +-40 mrad) is
saved in ``run_dir/radiation``. With a laser the grid (``rmax``, ``Nz``, ``Nr``)
is chosen automatically.

    output = f.get_output_h5()
