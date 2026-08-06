.. index:: fix rdf/deriv

fix rdf/deriv command
=====================

Syntax
""""""

.. code-block:: LAMMPS

   fix ID group-ID rdf/deriv Nevery Nfreq compute-ID keyword/value ...

* ID, group-ID are documented in :doc:`fix <fix>` command
* rdf/deriv = style name of this fix command
* Nevery = sample the RDF every this many timesteps
* Nfreq = write output every this many timesteps
* compute-ID = ID of a :doc:`compute rdf/deriv <compute_rdf_deriv>` command
* zero or more keyword/value pairs may be appended
* keyword = *file*

  .. parsed-literal::

       *file* value = filename
         filename = name of file to write results to

Examples
""""""""

.. code-block:: LAMMPS

   variable etot equal etotal
   compute  rdfd all rdf/deriv 100 1 1 energy v_etot
   fix      1 all rdf/deriv 100 50000 rdfd file rdf.dat

Description
"""""""""""

.. versionadded:: TBD

Accumulate the radial distribution function :math:`g(r)` and its derivative
with respect to inverse temperature, both calculated from a single simulation,
and write them to a file laid out like the time-averaged output of
:doc:`compute rdf <compute_rdf>` with one additional column per pairing.

The quantity added is

.. math::

   g_H(r) = \langle g(r) E \rangle - \langle g(r) \rangle \langle E \rangle
          = - \frac{\partial g(r)}{\partial \beta}

where :math:`\beta = 1/k_B T` and :math:`E` is the energy named by the
*energy* keyword of the associated :doc:`compute rdf/deriv
<compute_rdf_deriv>`.  Equivalently, writing :math:`\delta E = E - \langle E
\rangle` for the fluctuation of the energy about its mean, :math:`g_H(r)` is
the radial distribution function weighted by that fluctuation.  This is the
estimator of :ref:`(Piskulich) <Piskulich1>`; see the
:doc:`compute rdf/deriv <compute_rdf_deriv>` page for the derivation and for
the choice of :math:`E` appropriate to each ensemble.

The temperature derivative follows from :math:`d\beta/dT = -1/k_B T^2`:

.. math::

   \frac{\partial g(r)}{\partial T} = \frac{g_H(r)}{k_B T^2}

This fix exists because :math:`g_H(r)` is a covariance, and therefore *not
linear* in the time averages that a simulation accumulates.
:doc:`fix ave/time <fix_ave_time>` averages each column it is given
independently and so cannot form the product of two averages; the subtraction
has to be done by something that holds :math:`\langle g \rangle`,
:math:`\langle E \rangle`, and :math:`\langle g E \rangle` together.  That is
the whole of what this fix adds.  The histogramming itself is done by
:doc:`compute rdf/deriv <compute_rdf_deriv>`, which remains stateless.

The RDF is sampled every *Nevery* timesteps.  *Nfreq* must be a multiple of
*Nevery*.

.. note::

   The averages accumulate from the start of the run and are never reset, so
   each block written is a *running* average over every frame sampled so far,
   not an average over the preceding *Nfreq* window.  This differs from
   :doc:`fix ave/time <fix_ave_time>`, which by default averages over a window.
   The last block in the file is therefore the result for the whole run, and
   the earlier blocks show how it converged.

Output info
"""""""""""

If the *file* keyword is used, a file is written containing one block of
output every *Nfreq* timesteps.  Each block begins with a line giving the
timestep and the number of rows, followed by one line per bin:

.. parsed-literal::

   Row  r  g(r)  coord(r)  g_H(r)  ...

with the last three repeated for each *itypeN*/*jtypeN* pairing of the
associated compute, in the same order.  Values are written with ten
significant digits rather than the six used by :doc:`fix ave/time
<fix_ave_time>`, because :math:`g_H(r)` is a difference between two large and
nearly equal numbers.

This fix also calculates a global array with *Nbin* rows and
:math:`1 + 3 N_\text{pairs}` columns, holding the same values, accessible by
any command that takes fix array output as input.  The array is updated on
every sampling step, and always holds the running average.  The values are
all "intensive".

The first column is in distance :doc:`units <units>`.  The :math:`g(r)` and
:math:`\mathrm{coord}(r)` columns are numbers :math:`\ge 0.0`.  The
:math:`g_H(r)` columns are in the energy :doc:`units <units>` of the *energy*
reference of the associated compute, and may be of either sign; note that
:math:`\partial g(r) / \partial \beta` carries units of energy, not of
inverse temperature.

No parameter of this fix can be used with the *start/stop* keywords of the
:doc:`run <run>` command.  This fix is not invoked during
:doc:`energy minimization <minimize>`.

.. note::

   The covariance converges considerably more slowly than :math:`g(r)` itself.
   :ref:`(Piskulich) <Piskulich1>` report that for the O--O RDF of liquid
   water the derivative is well determined for trajectories of 2 ns and
   longer.  No uncertainty is reported by this fix; an error estimate requires
   either several independent runs, or reading the spread across the running
   blocks written during a single one.

Restrictions
""""""""""""

This fix is part of the EXTRA-FIX package.  It is only enabled if LAMMPS was
built with that package.  See the :doc:`Build package <Build_package>` page
for more info.

The *compute-ID* must be a :doc:`compute rdf/deriv <compute_rdf_deriv>`
command, and it must be defined before this fix.

Related commands
""""""""""""""""

:doc:`compute rdf/deriv <compute_rdf_deriv>`, :doc:`compute rdf <compute_rdf>`,
:doc:`fix ave/time <fix_ave_time>`

Default
"""""""

No output file is written.

----------

.. _Piskulich1:

**(Piskulich)** Piskulich and Thompson, J Chem Phys, 152, 011102 (2020).
