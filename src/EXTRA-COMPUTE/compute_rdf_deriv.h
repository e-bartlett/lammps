/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifdef COMPUTE_CLASS
// clang-format off
ComputeStyle(rdf/deriv,ComputeRDFDeriv);
// clang-format on
#else

#ifndef LMP_COMPUTE_RDF_DERIV_H
#define LMP_COMPUTE_RDF_DERIV_H

#include "compute.h"

namespace LAMMPS_NS {

class ComputeRDFDeriv : public Compute {
 public:
  ComputeRDFDeriv(class LAMMPS *, int, char **);
  ~ComputeRDFDeriv() override;
  void init() override;
  void init_list(int, class NeighList *) override;
  double compute_scalar() override;
  void compute_array() override;
  double memory_usage() override;

 protected:
  int nbin;                // # of rdf bins
  int cutflag;             // user cutoff flag
  int npairs;              // # of rdf pairs
  double delr, delrinv;    // bin width and its inverse
  double cutoff_user;      // user-specified cutoff
  double mycutneigh;       // user-specified cutoff + neighbor skin
  int ***rdfpair;          // map 2 type pair to rdf pair for each histo
  int **nrdfpair;          // # of histograms for each type pair
  int *ilo, *ihi, *jlo, *jhi, *rev;
  double **hist;       // histogram bins
  double **histall;    // summed histogram bins across all procs

  int *typecount;
  int *icount, *jcount;
  int *duplicates;

  // reference to the energy the structure is correlated against
  // which = ArgInfo::COMPUTE, ArgInfo::FIX or ArgInfo::VARIABLE

  int energy_which;
  int energy_index;    // variable index, if a variable
  char *energy_id;
  class Compute *energy_compute;
  class Fix *energy_fix;

  // the energy is evaluated at most once per timestep and cached, so that
  // compute_scalar() and compute_array() can never report values drawn from
  // different evaluations on the same step

  double energy_value;
  bigint energy_step;

  double reference_energy();

  class NeighList *list;    // half neighbor list
  void init_norm();
  bigint natoms_old;
};

}    // namespace LAMMPS_NS

#endif
#endif
