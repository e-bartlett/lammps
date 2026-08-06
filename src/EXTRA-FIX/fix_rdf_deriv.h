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

#ifdef FIX_CLASS
// clang-format off
FixStyle(rdf/deriv,FixRDFDeriv);
// clang-format on
#else

#ifndef LMP_FIX_RDF_DERIV_H
#define LMP_FIX_RDF_DERIV_H

#include "fix.h"

namespace LAMMPS_NS {

class FixRDFDeriv : public Fix {
 public:
  FixRDFDeriv(class LAMMPS *, int, char **);
  ~FixRDFDeriv() override;
  int setmask() override;
  void init() override;
  void setup(int) override;
  void end_of_step() override;
  double compute_array(int, int) override;
  double memory_usage() override;

 protected:
  int nfreq;         // write output every this many steps
  int nbin;          // # of rdf bins, from the compute
  int npairs;        // # of rdf pairs, from the compute
  bigint nsample;    // # of frames accumulated so far

  char *id_rdf;          // ID of the compute rdf/deriv
  class Compute *rdf;    // pointer to it
  FILE *fp;              // output file, nullptr if none

  // running sums over sampled frames.  sum_array mirrors the compute's own
  // array layout (1 + 4*npairs columns) so the two can be indexed alike;
  // column 0 holds r and is copied, not summed.

  double **sum_array;
  double sum_energy;

  // assembled output: column 0 is r, then (g, coord, g_H) for each pair

  double **outarray;

  void assemble();
  void write_output();
};

}    // namespace LAMMPS_NS

#endif
#endif
