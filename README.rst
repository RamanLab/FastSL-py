FastSL-py
=========

.. image:: https://travis-ci.org/RamanLab/FastSL-py.svg?branch=master
    :target: https://travis-ci.org/RamanLab/FastSL-py
    :alt: Travis CI Status

.. image::  https://ci.appveyor.com/api/projects/status/d97plfb60bcic5ar?svg=true
    :target: https://ci.appveyor.com/project/synchon/fastsl-py
    :alt: AppVeyor CI Status

.. image:: https://readthedocs.org/projects/fastsl-py/badge/?version=latest
    :target: http://fastsl-py.readthedocs.io/?badge=latest
    :alt: Documentation Status


This is the Python implementation of FastSL, an efficient algorithm to
identify synthetic lethal gene/reaction sets in genome-scale metabolic
models.

This package is based on
`cobrapy <https://github.com/opencobra/cobrapy>`__ and provides a simple
command-line tool.

For documentation, please visit: `http://fastsl-py.readthedocs.io`

Basic requirement(s):
---------------------

::

    - Python 3.6 for Gurobi 8
    - Python 3.5 for IBM CPLEX and Gurobi 7

Installation:
-------------

Use pip to install from PyPI (recommended inside a virtual environment):

::

    pip install fastsl

Citation:
---------

If you use FastSL-py in your work, please cite the Fast-SL paper:

    Aditya Pratapa, Shankar Balachandran, Karthik Raman (2015). Fast-SL: An efficient
    algorithm to identify synthetic lethal sets in metabolic networks. *Bioinformatics*
    **31**:3299–3305. https://doi.org/10.1093/bioinformatics/btv352

.. code-block:: bibtex

    @article{Pratapa2015FastSL,
      author  = {Aditya Pratapa and Shankar Balachandran and Karthik Raman},
      title   = {Fast-SL: An efficient algorithm to identify synthetic lethal sets in metabolic networks},
      journal = {Bioinformatics},
      year    = {2015},
      volume  = {31},
      pages   = {3299--3305},
      doi     = {10.1093/bioinformatics/btv352}
    }

A step-by-step protocol for Fast-SL is published in *Methods in Molecular Biology*
(https://doi.org/10.1007/978-1-4939-7528-0_14).

Learn more:
-----------

- Project page: https://ramanlab.github.io/software/fastsl/ (overview, how others use Fast-SL,
  related publications)
- MATLAB implementation: https://github.com/RamanLab/FastSL
- Lab: `Computational Systems Biology Lab, IIT Madras <https://ramanlab.github.io/>`__

Contribute:
-----------

- Issue Tracker: `<https://github.com/RamanLab/FastSL-py/issues>`

Support:
--------

If you are having issues, please let us know.
Contact us at: <fast-sl@ramanlab.groups.io>

License:
--------

The project is licensed under GPL v3 license.

Note:
-----

CPLEX and Gurobi are not included. Both are available for free (for
academic purposes). All solvers are supported whose interfaces are
provided by `optlang <https://github.com/biosustain/optlang>`__.
