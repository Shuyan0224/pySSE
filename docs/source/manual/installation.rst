============
Installation
============

Requirements
============

* Python 3.11 or newer
* **Elegant / Pelegant**, installed separately (see :ref:`docker` for a
  pre-built environment that already includes it)
* **FBPIC** for the plasma-wakefield stage; a CUDA-capable GPU is recommended,
  though CPU works for small tests
* An MPI implementation (e.g. ``mpirun``) for parallel Pelegant/FBPIC runs

From source
===========

.. code:: console

    git clone https://github.com/stewartboogert/pySSE.git
    cd pySSE
    pip install -e .

The ``-e`` (editable) flag links the installed package back to your working
copy, so changes to the source take effect without reinstalling.

.. note::

    Elegant and Pelegant are not installed by ``pip``. Install them yourself,
    or use the Docker image below, which bundles Elegant, Pelegant and FBPIC.

.. _docker:

Docker
======

A pre-built image with Elegant, Pelegant and FBPIC is available. Build it and
start a container, mounting your working files into ``/S2E``:

.. code:: console

    docker build -t shuyan/alma9-elegant --platform linux/amd64 -f alma9-elegant.txt .
    docker run -v /path/to/your/files:/S2E -p 8888:8889 -ti shuyan/alma9-elegant:latest

Inside the container, install pySSE and optionally launch Jupyter Lab:

.. code:: console

    pip install -e /S2E/path/to/pySSE
    jupyter lab --allow-root --no-browser --ip=0.0.0.0 --port=8889 --IdentityProvider.token=''

Then open ``http://127.0.0.1:8888/lab`` in your browser.
