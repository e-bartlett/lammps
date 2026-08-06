/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   Contributing author: Elle Bartlett (U Kansas)

   Accumulates the radial distribution function together with its
   correlation with the total system energy, and reports

     g_H(r) = <g(r) E> - <g(r)><E> = -dg(r)/dbeta

   following Z. A. Piskulich and W. H. Thompson, J. Chem. Phys. 152,
   011102 (2020).  The per-frame quantities come from compute rdf/deriv;
   this fix holds the running sums and forms the covariance at output
   time.  The combination is non-linear in the time averages, which is
   why fix ave/time cannot assemble it.
------------------------------------------------------------------------- */

#include "fix_rdf_deriv.h"

#include "comm.h"
#include "compute.h"
#include "error.h"
#include "memory.h"
#include "modify.h"
#include "update.h"

#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;

/* ---------------------------------------------------------------------- */

FixRDFDeriv::FixRDFDeriv(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), id_rdf(nullptr), rdf(nullptr), fp(nullptr), sum_array(nullptr),
    sum_energy(0.0), outarray(nullptr)
{
  if (narg < 6) utils::missing_cmd_args(FLERR, "fix rdf/deriv", error);

  nevery = utils::inumeric(FLERR, arg[3], false, lmp);
  nfreq = utils::inumeric(FLERR, arg[4], false, lmp);

  if (nevery <= 0) error->all(FLERR, "Illegal fix rdf/deriv Nevery value {}", nevery);
  if (nfreq <= 0) error->all(FLERR, "Illegal fix rdf/deriv Nfreq value {}", nfreq);
  if (nfreq % nevery)
    error->all(FLERR, "Fix rdf/deriv Nfreq {} must be a multiple of Nevery {}", nfreq, nevery);

  id_rdf = utils::strdup(arg[5]);

  // the compute must already exist so its array dimensions can be read here

  rdf = modify->get_compute_by_id(id_rdf);
  if (!rdf) error->all(FLERR, "Compute ID {} for fix rdf/deriv does not exist", id_rdf);
  if (strcmp(rdf->style, "rdf/deriv") != 0)
    error->all(FLERR, "Fix rdf/deriv compute {} is style {}, not rdf/deriv", id_rdf, rdf->style);

  nbin = rdf->size_array_rows;
  npairs = (rdf->size_array_cols - 1) / 4;

  int iarg = 6;
  while (iarg < narg) {
    if (strcmp(arg[iarg], "file") == 0) {
      if (iarg + 2 > narg) utils::missing_cmd_args(FLERR, "fix rdf/deriv file", error);
      if (comm->me == 0) {
        fp = fopen(arg[iarg + 1], "w");
        if (!fp)
          error->one(FLERR, "Cannot open fix rdf/deriv file {}: {}", arg[iarg + 1],
                     utils::getsyserror());
      }
      iarg += 2;
    } else {
      error->all(FLERR, "Unknown fix rdf/deriv keyword {}", arg[iarg]);
    }
  }

  // output is also available as a global array:
  // column 0 is r, then (g, coord, g_H) for each pair

  array_flag = 1;
  size_array_rows = nbin;
  size_array_cols = 1 + 3 * npairs;
  extarray = 0;

  // the array is reassembled on every sampling step, not only when the file is
  // written, so it is available at Nevery -- not Nfreq

  global_freq = nevery;

  memory->create(sum_array, nbin, 1 + 4 * npairs, "rdf/deriv:sum_array");
  memory->create(outarray, nbin, 1 + 3 * npairs, "rdf/deriv:outarray");

  for (int i = 0; i < nbin; i++) {
    for (int j = 0; j < 1 + 4 * npairs; j++) sum_array[i][j] = 0.0;
    for (int j = 0; j < 1 + 3 * npairs; j++) outarray[i][j] = 0.0;
  }

  sum_energy = 0.0;
  nsample = 0;

  if (fp && comm->me == 0) {
    clearerr(fp);
    utils::print(fp, "# Radial distribution function and its inverse-temperature derivative\n");
    utils::print(fp, "# g_H(r) = <g(r) E> - <g(r)><E> = -dg(r)/dbeta, in energy units\n");
    utils::print(fp, "# running averages over all frames sampled so far\n");
    utils::print(fp, "# TimeStep Number-of-rows\n");
    utils::print(fp, "# Row r");
    for (int m = 0; m < npairs; m++)
      utils::print(fp, " g[{}] coord[{}] g_H[{}]", m + 1, m + 1, m + 1);
    utils::print(fp, "\n");
    if (ferror(fp)) error->one(FLERR, "Error writing fix rdf/deriv file header");
  }
}

/* ---------------------------------------------------------------------- */

FixRDFDeriv::~FixRDFDeriv()
{
  delete[] id_rdf;
  memory->destroy(sum_array);
  memory->destroy(outarray);
  if (fp && comm->me == 0) fclose(fp);
}

/* ---------------------------------------------------------------------- */

int FixRDFDeriv::setmask()
{
  int mask = 0;
  mask |= END_OF_STEP;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixRDFDeriv::init()
{
  // the compute may have been replaced between runs

  rdf = modify->get_compute_by_id(id_rdf);
  if (!rdf) error->all(FLERR, "Compute ID {} for fix rdf/deriv does not exist", id_rdf);

  if (rdf->size_array_rows != nbin || (rdf->size_array_cols - 1) / 4 != npairs)
    error->all(FLERR, "Compute {} dimensions changed after fix rdf/deriv was defined", id_rdf);
}

/* ---------------------------------------------------------------------- */

void FixRDFDeriv::setup(int /*vflag*/)
{
  // make sure the compute is told about the first step we will sample on

  bigint ntimestep = update->ntimestep;
  modify->addstep_compute_all((ntimestep / nevery) * nevery + nevery);
}

/* ---------------------------------------------------------------------- */

void FixRDFDeriv::end_of_step()
{
  bigint ntimestep = update->ntimestep;

  // pull this frame's g(r), coord(r), E*g(r), E*coord(r) and E

  if (!(rdf->invoked_flag & Compute::INVOKED_ARRAY)) {
    rdf->compute_array();
    rdf->invoked_flag |= Compute::INVOKED_ARRAY;
  }
  if (!(rdf->invoked_flag & Compute::INVOKED_SCALAR)) {
    rdf->compute_scalar();
    rdf->invoked_flag |= Compute::INVOKED_SCALAR;
  }

  double **carray = rdf->array;
  const int ncol = 1 + 4 * npairs;

  for (int i = 0; i < nbin; i++) {

    // r is a bin coordinate, not an average -- copy it rather than summing

    sum_array[i][0] = carray[i][0];
    for (int j = 1; j < ncol; j++) sum_array[i][j] += carray[i][j];
  }

  sum_energy += rdf->scalar;
  nsample++;

  assemble();

  modify->addstep_compute(ntimestep + nevery);

  if (ntimestep % nfreq == 0) write_output();
}

/* ----------------------------------------------------------------------
   form the covariance from the running sums
------------------------------------------------------------------------- */

void FixRDFDeriv::assemble()
{
  if (nsample == 0) return;

  const double ninv = 1.0 / static_cast<double>(nsample);
  const double eavg = sum_energy * ninv;

  for (int i = 0; i < nbin; i++) {
    outarray[i][0] = sum_array[i][0];
    for (int m = 0; m < npairs; m++) {
      const double gavg = sum_array[i][1 + 2 * m] * ninv;
      const double cavg = sum_array[i][2 + 2 * m] * ninv;
      const double egavg = sum_array[i][1 + 2 * npairs + 2 * m] * ninv;

      outarray[i][1 + 3 * m] = gavg;
      outarray[i][2 + 3 * m] = cavg;
      outarray[i][3 + 3 * m] = egavg - gavg * eavg;
    }
  }
}

/* ---------------------------------------------------------------------- */

void FixRDFDeriv::write_output()
{
  if (!fp || comm->me != 0) return;

  clearerr(fp);
  utils::print(fp, "{} {}\n", update->ntimestep, nbin);
  for (int i = 0; i < nbin; i++) {
    fprintf(fp, "%d", i + 1);

    // %.10g rather than the %g used by fix ave/time: g_H is a difference
    // between two large, nearly equal numbers, so 6 significant digits can
    // lose the signal entirely

    for (int j = 0; j < 1 + 3 * npairs; j++) fprintf(fp, " %.10g", outarray[i][j]);
    fprintf(fp, "\n");
  }
  if (ferror(fp)) error->one(FLERR, "Error writing fix rdf/deriv output");
  fflush(fp);
}

/* ---------------------------------------------------------------------- */

double FixRDFDeriv::compute_array(int i, int j)
{
  return outarray[i][j];
}

/* ---------------------------------------------------------------------- */

double FixRDFDeriv::memory_usage()
{
  double bytes = (double) nbin * (1 + 4 * npairs) * sizeof(double);
  bytes += (double) nbin * (1 + 3 * npairs) * sizeof(double);
  return bytes;
}
