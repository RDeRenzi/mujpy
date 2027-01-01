.. _CheatSheet:

===========
Cheat Sheet
===========
.. _cheatsheet-contents:

.. contents:: On this page
   :local:
   :depth: 2

Launch local Jupyter Lab
~~~~~~~~~~~~~~~~~~~~~~~~

#. Activate venv, ``source ~/.mujpy-venv/bin/activate``
#. Move to your project directory (or create it) and make sure it contains ``Mujpy.ipynb`` (copy one)
#. Launch ``jupyter lab`` and navigate from there

Launch PSI Jupyter Lab inside PSI
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#. As in `Launch local Jupyter Lab`_, from a box that has jupyter and mujpy installed


Launch PSI Jupyter Lab outside PSI
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#. Get access to the linux box of `Launch PSI Jupyter Lab inside PSI``
#. Launch ``jupyter lab --no-browser--ip=127.0.0.1 --port=8888``
#. Copy ``http://127.0.0.1:8888/lab?token= `` (including token) in the terminal output
#. Paste it in a local browser, but change  ``:8888`` to your forwarded port 


Simple fit
~~~~~~~~~~

#. Launch Mudashed.ipynb
#. ``LG`` - Load groups
#. Check (correct) offset in ``OF``
#. ``DL`` - Load a prototype datafile. 
  a. Navigate if necessary.
  #. Tick ``Also plot ...`` to preview data
5. Insert run number + Enter in ``run list``, e.g. ``2123``
#. Insert ``model acronym``, e.g. ``almg``
#. ``LM`` to load editor
#. Fill guess values
#. ``Fit``

:ref:`Back to contents <cheatsheet-contents>`

Add/remove a model component
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#. Change ``model acronym`` (one syllable at a time!)
#. ``LM``

:ref:`Back to contents <cheatsheet-contents>`

More runs
~~~~~~~~~

#. Update ``run list``, e.g. ``2123:2124`` + Enter (or ``RL``)
#. Choose ``csv order``
#. ``Fit``

:ref:`Back to contents <cheatsheet-contents>`

Global groups fit
~~~~~~~~~~~~~~~~~
Plan carefully all parameters

#. ``global fit`` toggle
#. Insert ``global parameters`` number
#. Check ``model acronym``, following `Add/remove a model component`_ to change it.
#. ``LM``

   a. Choose (short) parameter names, e.g. ``0``  ``α34`` and ``1`` ``α21`` 
   #. Fill guess values
   #. Optionally, tick ``par>0`` if model is even function of par 

4. Fill model parameters function, e.g. ``al`` ``p[0];p[1]``

:ref:`Back to contents <cheatsheet-contents>`

Add/remove global parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#. Use the ``+/-`` dropdown ``del`` option of the parameter to be deleted
#. Use the ``+/-`` dropdown ``add`` option to add a parameter below

:ref:`Back to contents <cheatsheet-contents>`

Global runs fit
~~~~~~~~~~~~~~~
Same as `Global groups fit`_, plus

#. Select the ``#`` flag for a parameter to become local, i.e. autogenerating a distict replica for each run.

:ref:`Back to contents <cheatsheet-contents>`
