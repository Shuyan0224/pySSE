=====================================
Converters and coordinate conventions
=====================================

The ``pySSE.Converters`` module moves data between Elegant (SDDS) and FBPIC
(HDF5/openPMD), and handles the coordinate transforms between them.

Lattice files
=============

Split a lattice at a named element and write the pieces:

.. code:: python

    lte = pySSE.Converters.elegant_lte(filename='FEBE.lte')
    lte.load()
    lte1, lte2 = lte.splitter('ELEMENT_NAME')
    lte1.writer('FEBE1.lte')

Load an ``.ele`` run file, point it to another lattice and write it:

.. code:: python

    ele = pySSE.Converters.elegant_ele()
    ele.load('FEBE.ele')
    ele.run_setup['lattice'] = 'FEBE1.lte'
    ele.write('FEBE1.ele')

Converting optics
=================

Optics can be converted to other codes, for example from a YAML lattice
description to ImpactX. Move to the PostInjector directory
(``Machines/CLARA/PostInjector``) and run:

.. code:: python

    import pySSE
    import yaml

    with open('lattice.yaml') as f:
        d = yaml.safe_load(f)
    lattice = pySSE.Converters.yaml2impactx(d)

Particle distributions
======================

Convert an FBPIC output file to an Elegant input file:

.. code:: python

    sdds_obj = pySSE.Converters.fbpic2sdds(h5py.File('output.h5', 'r'))
    sdds_obj.save('beam_input.sdds')

Convert an Elegant output file to a particle dictionary:

.. code:: python

    d = pySSE.Converters.sdds2fbpic('FEBE_output.sdds')
    # keys: x, y, z, xp, yp, p, px, py, dt

Compute Twiss parameters directly from FBPIC output:

.. code:: python

    d = pySSE.Converters.fbpic2twiss(h5py.File('output.h5', 'r'))
    # keys: p_central, s_start, beta_x, beta_y, alpha_x, alpha_y,
    #       eta_x, eta_y, etap_x, etap_y

Coordinate conventions
======================

.. list-table::
    :header-rows: 1

    * -
      - Elegant
      - FBPIC
    * - Longitudinal
      - ``t`` [s]
      - ``z`` [m]
    * - Divergence
      - ``xp``, ``yp`` = px/p
      - ``ux``, ``uy`` = px/(m_e c)
    * - Momentum
      - ``p`` = beta*gamma
      - beta*gamma

All conversions are handled automatically by ``fbpic2sdds`` and ``sdds2fbpic``.
