.. index:: compute rdf/deriv

compute rdf/deriv command
=========================

Syntax
""""""

.. code-block:: LAMMPS

   compute ID group-ID rdf/deriv Nbin itype1 jtype1 itype2 jtype2 ... keyword/value ...

* ID, group-ID are documented in :doc:`compute <compute>` command
* rdf/deriv = style name of this compute command
* Nbin = number of RDF bins
* itypeN = central atom type for Nth RDF histogram (integer, type label, or asterisk form)
* jtypeN = distribution atom type for Nth RDF histogram (integer, type label, or asterisk form)
* one or more keyword/value pairs may be appended
* keyword = *energy* or *cutoff*

  .. parsed-literal::

       *energy* value = c_ID, f_ID, or v_name
         c_ID = global scalar calculated by a compute with ID
         f_ID = global scalar calculated by a fix with ID
         v_name = equal-style variable with name
       *cutoff* value = Rcut
         Rcut = cutoff distance for RDF computation (distance units)

The *energy* keyword is required.

Examples
""""""""

.. code-block:: LAMMPS

   variable etot equal etotal
   compute  1 all rdf/deriv 100 1 1 energy v_etot

   compute  myPE all pe
   compute  1 all rdf/deriv 100 energy c_myPE

   variable h equal enthalpy
   compute  1 fluid rdf/deriv 500 1 1 1 2 energy v_h cutoff 5.0

Description
"""""""""""

.. versionadded:: TBD

Define a computation that calculates the radial distribution function
:math:`g(r)` and the coordination number :math:`\mathrm{coord}(r)`, exactly as
:doc:`compute rdf <compute_rdf>` does, and in addition the product of each of
those quantities with an energy supplied by the user.  Time-averaging the
resulting columns yields the temperature derivative of the liquid structure
from a single simulation, without running a second simulation at a second
temperature.

For an observable :math:`A` sampled in the canonical ensemble, the derivative
with respect to :math:`\beta = 1/k_B T` is a covariance with the energy,

.. math::

   \frac{d \langle A \rangle}{d \beta} =
   \langle A \rangle \langle E \rangle - \langle A E \rangle

so that, taking :math:`A = g(r)` bin by bin,

.. math::

   \frac{d g(r)}{d \beta} =
   \langle g(r) \rangle \langle E \rangle - \langle g(r) E \rangle
   \qquad
   \frac{d g(r)}{d T} = - \frac{1}{k_B T^2} \frac{d g(r)}{d \beta}

Every average on the right-hand side is measurable in one run.  The reason a
separate compute is needed, rather than post-processing the output of
:doc:`compute rdf <compute_rdf>`, is the term :math:`\langle g(r) E \rangle`:
the product must be formed on each frame, *before* time-averaging, and
:doc:`fix ave/time <fix_ave_time>` averages each column it is given
independently.  Forming that one product is all this compute adds.  It
accumulates nothing over time, so that the averaging, the choice of sampling
interval, and the final subtraction all remain under the control of the input
script.

Because :math:`\langle E \rangle` is not known until sampling is complete, and
because the estimator is not linear in the averages, the subtraction above
cannot be performed frame by frame.  :doc:`fix rdf/deriv <fix_rdf_deriv>`
accumulates the columns of this compute and performs it, writing

.. math::

   g_H(r) = \langle g(r) E \rangle - \langle g(r) \rangle \langle E \rangle
          = - \frac{\partial g(r)}{\partial \beta}

directly, so that a run needs no post-processing.  That is the intended way to
use this compute.  The columns may equally be handed to :doc:`fix ave/time
<fix_ave_time>` and combined afterwards, but see the warning below about
output precision.

The estimator is that of :ref:`(Piskulich) <Piskulich2>`, whose Eq. (3) defines
:math:`g_H(r)` as the radial distribution function weighted by the fluctuation
:math:`\delta E = E - \langle E \rangle` of the energy.

The *Nbin*, *itypeN*, *jtypeN*, and *cutoff* arguments have exactly the same
meaning as for :doc:`compute rdf <compute_rdf>`, including the treatment of
type labels and wild-card asterisks, the criteria for including a pairwise
distance in a histogram, and the normalization of :math:`g(r)` and
:math:`\mathrm{coord}(r)`.  See that page for the details, and for the
important note about :doc:`special_bonds <special_bonds>` settings removing
intramolecular pairs from the neighbor list, and hence from the RDF.

----------

The *energy* keyword specifies the energy :math:`E` that the structure is
correlated against.  It may name a compute or fix that calculates a global
scalar, or an equal-style :doc:`variable <variable>`.

The keyword is required and has no default, because the appropriate choice
depends on the ensemble being sampled and on how the derivation treats the
momentum integral.  In the canonical ensemble the total energy is the usual
choice, and because LAMMPS has no compute that returns it directly, it is
supplied as an equal-style variable:

.. code-block:: LAMMPS

   variable etot equal etotal
   compute  1 all rdf/deriv 100 1 1 energy v_etot

Since :math:`g(r)` is a configurational quantity, the momentum integral
factorizes and the kinetic contribution to the covariance vanishes in
principle; it does not vanish in a finite sample, however, so including it
adds statistical noise without adding signal.  Using :doc:`compute pe
<compute_pe>` instead isolates the configurational part.  In the isothermal
isobaric ensemble the enthalpy is the relevant energy, available as
``variable h equal enthalpy``.  Any of these can be applied to the same
trajectory and the results compared directly.

.. note::

   If the *energy* value refers to a compute that requires the potential
   energy to have been tallied, such as :doc:`compute pe <compute_pe>`, that
   tallying only happens on timesteps where some command has asked for it.
   Invoking this compute from :doc:`fix ave/time <fix_ave_time>` arranges it
   automatically.  Invoking it in other ways may produce the error
   *Energy was not tallied on needed timestep*.

The energy is evaluated at most once per timestep, and the same value is used
for the array columns and for the global scalar described below.

Output info
"""""""""""

This compute calculates a global array in which the number of rows is *Nbin*
and the number of columns is :math:`1 + 4 N_\text{pairs}`, where
:math:`N_\text{pairs}` is the number of :math:`I,J` pairings specified.

The first column has the bin coordinate (center of the bin).  Each successive
set of two columns, through column :math:`1 + 2 N_\text{pairs}`, has the
:math:`g(r)` and :math:`\mathrm{coord}(r)` values for one *itypeN* versus
*jtypeN* pairing.  These leading columns are laid out exactly as
:doc:`compute rdf <compute_rdf>` lays out its own output, and are identical to
it for the same settings.  The remaining columns hold, in the same order, the
products :math:`E \, g(r)` and :math:`E \, \mathrm{coord}(r)` for each pairing,
where :math:`E` is the value of the *energy* reference on that frame.

This compute also calculates a global scalar, namely the value of the *energy*
reference on the current frame.  It is provided so that
:math:`\langle E \rangle` can be accumulated on precisely the same sampling
schedule as the array columns.

.. warning::

   The three averages must be taken over the same set of frames.
   :math:`d g(r) / d \beta` is a small difference between two large and nearly
   equal quantities, so averaging :math:`\langle E \rangle` over a different
   set of timesteps than :math:`\langle g(r) \rangle` and
   :math:`\langle g(r) E \rangle` leaves a residual that can be far larger than
   the derivative being measured.  Using the global scalar of this compute,
   with the same *Nevery*, *Nrepeat*, and *Nfreq* settings as are used for the
   array, guarantees the frames coincide.

A complete example, letting :doc:`fix rdf/deriv <fix_rdf_deriv>` assemble the
derivative:

.. code-block:: LAMMPS

   variable etot equal etotal
   compute  rdfd all rdf/deriv 100 1 1 energy v_etot

   fix 1 all rdf/deriv 100 50000 rdfd file rdf.dat

The same averages can instead be written separately and combined afterwards:

.. code-block:: LAMMPS

   fix 1 all ave/time 100 500 50000 c_rdfd[*] file rdf.dat    format " %.15g" mode vector
   fix 2 all ave/time 100 500 50000 c_rdfd    file energy.dat format " %.15g"

.. warning::

   The *format* keywords above are not optional in practice.  The default
   format of :doc:`fix ave/time <fix_ave_time>` is ``%g``, which writes six
   significant digits.  :math:`\langle g(r) E \rangle` is of order
   :math:`|E|`, while the covariance is smaller than that by many orders of
   magnitude, so six digits can quantize away the entire signal -- the
   subtraction then returns rounding noise rather than the derivative.
   :doc:`fix rdf/deriv <fix_rdf_deriv>` does the subtraction in full double
   precision before writing anything and is not exposed to this.

Choosing *Nfreq* to be a fraction of the run length rather than the whole run
produces several blocks, from whose spread an uncertainty on the derivative
can be estimated.  This is worth doing; the covariance converges considerably
more slowly than :math:`g(r)` itself.

The array values calculated by this compute are all "intensive", which is
correct for the :math:`g(r)` and :math:`\mathrm{coord}(r)` columns.  The
energy-weighted columns and the scalar carry whatever units and extensivity
the supplied *energy* reference has, and are reported unchanged.

The first column of array values will be in distance :doc:`units <units>`.
The :math:`g(r)` and :math:`\mathrm{coord}(r)` columns are numbers
:math:`\ge 0.0`.  The energy-weighted columns are in the energy
:doc:`units <units>` of the *energy* reference and may be of either sign.

Restrictions
""""""""""""

This compute is part of the EXTRA-COMPUTE package.  It is only enabled if
LAMMPS was built with that package.  See the :doc:`Build package
<Build_package>` page for more info.

All of the restrictions of :doc:`compute rdf <compute_rdf>` apply to this
compute as well, in particular that the RDF is not computed beyond the largest
force cutoff unless the *cutoff* keyword is used, and that the *cutoff* keyword
requires :doc:`neighbor styles 'bin' and 'nsq' <neighbor>`.

The relation between the covariance and the temperature derivative assumes the
sampled ensemble is the one in which the supplied energy is the fluctuating
conjugate variable.  Choosing an energy inconsistent with the ensemble being
simulated produces a well-defined covariance that is not a temperature
derivative.

Related commands
""""""""""""""""

:doc:`fix rdf/deriv <fix_rdf_deriv>`, :doc:`compute rdf <compute_rdf>`,
:doc:`fix ave/time <fix_ave_time>`, :doc:`compute pe <compute_pe>`,
:doc:`compute_modify <compute_modify>`

Default
"""""""

The keyword default is cutoff = 0.0 (use the pairwise force cutoff).  The
*energy* keyword has no default and must be specified.

----------

.. _Piskulich2:

**(Piskulich)** Piskulich and Thompson, J Chem Phys, 152, 011102 (2020).
