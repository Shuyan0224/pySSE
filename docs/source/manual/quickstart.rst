==========
Quickstart
==========

This page walks through a complete Start-to-End run: preparing the lattice
files, building and running the pipeline, and reading the output. For the
CLARA-FEBE example it tracks a beam through a first Elegant section, an FBPIC
plasma stage, and a second Elegant section.

For finer control over each stage, see :doc:`configuring-runners` and
:doc:`converters`.

Prepare the lattice files
=========================

Run this once before your first simulation. It splits the lattice at the
plasma-stage location and writes the two Elegant sections:

.. code:: python

    import pySSE

    inputdir = '/path/to/elegant'

    # split the .lte lattice at the focus element
    lte = pySSE.Converters.elegant_lte(filename=f'{inputdir}/FEBE.lte')
    lte.load()
    lte1, lte2 = lte.splitter('CLA-FEC1-SIM-FOCUS-01')
    lte1.writer(f'{inputdir}/FEBE1.lte')
    lte2.writer(f'{inputdir}/FEBE2.lte')

    # write the matching .ele run files
    ele = pySSE.Converters.elegant_ele()
    ele.load(f'{inputdir}/FEBE.ele')
    ele.write(f'{inputdir}/FEBE1.ele')
    ele.write(f'{inputdir}/FEBE2.ele')

Build and run the pipeline
==========================

Chain the three trackers together and track the input beam through all of them:

.. code:: python

    import pySSE

    inputdir = '/path/to/elegant'
    run_dir  = '/path/to/output'

    # one tracker per stage
    elegant1 = pySSE.Simulation.TrackerElegant.Elegant_runner(inputdir, 'FEBE1', run_dir)
    fbpic    = pySSE.Simulation.TrackerFBPIC.Fbpic_runner(run_dir, inject="driver")
    elegant2 = pySSE.Simulation.TrackerElegant.Elegant_runner(inputdir, 'FEBE2', run_dir)

    # assemble the beamline and track
    s = pySSE.Simulation.TrackerBeamline.TrackerBeamline()
    s.set_input_particles(f'{inputdir}/FEBE_input.sdds')
    s.add_tracker(elegant1)
    s.add_tracker(fbpic)
    s.add_tracker(elegant2)

    final_particles = s.track(save_step=True)

``save_step=True`` writes the beam at each stage boundary, so you can inspect
the distribution before and after the plasma.

.. tip::

    The FBPIC stage ships with defaults tuned for the CLARA-FEBE plasma cell,
    and the Elegant stages default to the bundled Docker paths. To change the
    plasma density, grid resolution, core count, or Pelegant path, see
    :doc:`configuring-runners`.

Read the output
===============

Elegant output files can be read with the ``sdds`` package
(``pip install sdds``). The PostInjector optics files (for example
``FEBE.twi``) are in ``Machines/CLARA/PostInjector``:

.. code:: python

    import sdds

    d = sdds.load('FEBE.twi')

    # standard optics plot
    subplot(2, 1, 1)
    plot(d.getColumnValueList('s'), d.getColumnValueList('betax'))
    plot(d.getColumnValueList('s'), d.getColumnValueList('betay'))
    subplot(2, 1, 2)
    plot(d.getColumnValueList('s'), d.getColumnValueList('etax'))
    plot(d.getColumnValueList('s'), d.getColumnValueList('etay'))

To pull a Twiss value at a named element:

.. code:: python

    from numpy import array

    names = array(d.getColumnValueList('ElementName'))
    betax = array(d.getColumnValueList('betax'))
    value = betax[names == 'CLA-FED-DIA-BPM-01-DRIFT-02']
    print(value)
