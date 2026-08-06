// clang-format off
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
   Contributing author: Elle Bartlett (University of Kansas)

   Derived from compute_rdf.cpp by Paul Crozier (SNL) and Jeff Greathouse
   (SNL).  The neighbor list tally and the normalization block are kept
   deliberately identical to that file so the two can be diffed easily and
   so the g(r) columns reproduce compute rdf exactly.
------------------------------------------------------------------------- */

#include "compute_rdf_deriv.h"

#include "arg_info.h"
#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "fix.h"
#include "force.h"
#include "group.h"
#include "input.h"
#include "math_const.h"
#include "memory.h"
#include "modify.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "neighbor.h"
#include "pair.h"
#include "update.h"
#include "variable.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
using namespace MathConst;

/* ---------------------------------------------------------------------- */

ComputeRDFDeriv::ComputeRDFDeriv(LAMMPS *lmp, int narg, char **arg) :
  Compute(lmp, narg, arg),
  rdfpair(nullptr), nrdfpair(nullptr), ilo(nullptr), ihi(nullptr), jlo(nullptr), jhi(nullptr),
  rev(nullptr), hist(nullptr), histall(nullptr), typecount(nullptr),
  icount(nullptr), jcount(nullptr), duplicates(nullptr),
  energy_id(nullptr), energy_compute(nullptr), energy_fix(nullptr)
{
  if (narg < 4) utils::missing_cmd_args(FLERR,"compute rdf/deriv", error);

  scalar_flag = 1;
  extscalar = 0;
  array_flag = 1;
  extarray = 0;

  energy_which = ArgInfo::NONE;
  energy_index = -1;
  energy_value = 0.0;
  energy_step = -1;

  nbin = utils::inumeric(FLERR,arg[3],false,lmp);
  if (nbin < 1) error->all(FLERR, 3, "Number of bins for compute rdf/deriv must be > 0");

  // optional args
  // nargpair = # of pairwise args, starting at iarg = 4

  cutflag = 0;

  int iarg;
  for (iarg = 4; iarg < narg; iarg++)
    if ((strcmp(arg[iarg],"cutoff") == 0) || (strcmp(arg[iarg],"energy") == 0)) break;

  int nargpair = iarg - 4;

  while (iarg < narg) {
    if (strcmp(arg[iarg],"cutoff") == 0) {
      if (iarg+2 > narg) utils::missing_cmd_args(FLERR,"compute rdf/deriv cutoff", error);
      if (neighbor->style == Neighbor::MULTI)
        error->all(FLERR, iarg, "Compute rdf/deriv with custom cutoff requires neighbor style 'bin' or 'nsq'");
      cutoff_user = utils::numeric(FLERR,arg[iarg+1],false,lmp);
      if (cutoff_user <= 0.0) cutflag = 0;
      else cutflag = 1;
      iarg += 2;
    } else if (strcmp(arg[iarg],"energy") == 0) {
      if (iarg+2 > narg) utils::missing_cmd_args(FLERR,"compute rdf/deriv energy", error);
      ArgInfo argi(arg[iarg+1], ArgInfo::COMPUTE|ArgInfo::FIX|ArgInfo::VARIABLE);
      if ((argi.get_type() == ArgInfo::NONE) || (argi.get_type() == ArgInfo::UNKNOWN)
          || (argi.get_dim() != 0))
        error->all(FLERR, iarg+1, "Compute rdf/deriv energy value {} must be a scalar "
                   "compute, fix, or equal-style variable reference", arg[iarg+1]);
      energy_which = argi.get_type();
      delete[] energy_id;
      energy_id = argi.copy_name();
      iarg += 2;
    } else error->all(FLERR, iarg, "Unknown compute rdf/deriv keyword {}", arg[iarg]);
  }

  // the energy reference is required
  // the correct choice of energy depends on the ensemble being sampled,
  // so there is deliberately no default

  if (energy_which == ArgInfo::NONE)
    error->all(FLERR, Error::NOLASTLINE, "Compute rdf/deriv requires an energy keyword");

  // pairwise args

  if (nargpair == 0) {
    npairs = 1;
  } else {
    if (nargpair % 2) error->all(FLERR, 4, "Must provide atom types in pairs for compute rdf/deriv command");
    npairs = nargpair/2;
  }

  // output array layout, nbin rows by 1 + 4*npairs columns
  //   column 0                              = bin center r
  //   columns 1 .. 2*npairs                 = g(r), coord(r) per pair
  //   columns 1+2*npairs .. 4*npairs        = E*g(r), E*coord(r) per pair
  // the leading 1 + 2*npairs columns match compute rdf exactly, on purpose

  size_array_rows = nbin;
  size_array_cols = 1 + 4*npairs;

  int ntypes = atom->ntypes;
  memory->create(rdfpair,npairs,ntypes+1,ntypes+1,"rdf/deriv:rdfpair");
  memory->create(nrdfpair,ntypes+1,ntypes+1,"rdf/deriv:nrdfpair");
  ilo = new int[npairs];
  ihi = new int[npairs];
  jlo = new int[npairs];
  jhi = new int[npairs];
  rev = new int[npairs];

  if (!nargpair) {
    ilo[0] = 1; ihi[0] = ntypes;
    jlo[0] = 1; jhi[0] = ntypes;
    rev[0] = 0;
  } else {
    iarg = 4;
    for (int ipair = 0; ipair < npairs; ipair++) {
      utils::bounds_typelabel(FLERR, arg[iarg], 1, atom->ntypes, ilo[ipair], ihi[ipair], lmp, Atom::ATOM);
      utils::bounds_typelabel(FLERR, arg[iarg+1], 1, atom->ntypes, jlo[ipair], jhi[ipair], lmp, Atom::ATOM);

      // switch i,j if i > j, if wildcards were not used

      if ( (ilo[ipair] == ihi[ipair]) &&
           (jlo[ipair] == jhi[ipair]) &&
           (ilo[ipair] > jlo[ipair]) ) {
        rev[ipair] = 1;
        jlo[ipair] = ihi[ipair];
        ilo[ipair] = jhi[ipair];
        ihi[ipair] = ilo[ipair];
        jhi[ipair] = jlo[ipair];
      } else rev[ipair] = 0;

      iarg += 2;
    }
  }

  int i,j;
  for (i = 1; i <= ntypes; i++)
    for (j = 1; j <= ntypes; j++)
      nrdfpair[i][j] = 0;

  int ihisto;
  for (int m = 0; m < npairs; m++)
    for (i = ilo[m]; i <= ihi[m]; i++)
      for (j = jlo[m]; j <= jhi[m]; j++) {
        ihisto = nrdfpair[i][j]++;
        rdfpair[ihisto][i][j] = m;
      }

  memory->create(hist,npairs,nbin,"rdf/deriv:hist");
  memory->create(histall,npairs,nbin,"rdf/deriv:histall");
  memory->create(array,nbin,1+4*npairs,"rdf/deriv:array");
  typecount = new int[ntypes+1];
  icount = new int[npairs];
  jcount = new int[npairs];
  duplicates = new int[npairs];

  dynamic = 0;
  natoms_old = 0;
}

/* ---------------------------------------------------------------------- */

ComputeRDFDeriv::~ComputeRDFDeriv()
{
  memory->destroy(rdfpair);
  memory->destroy(nrdfpair);
  delete[] ilo;
  delete[] ihi;
  delete[] jlo;
  delete[] jhi;
  delete[] rev;
  memory->destroy(hist);
  memory->destroy(histall);
  memory->destroy(array);
  delete[] typecount;
  delete[] icount;
  delete[] jcount;
  delete[] duplicates;
  delete[] energy_id;
}

/* ---------------------------------------------------------------------- */

void ComputeRDFDeriv::init()
{
  const double skin = neighbor->skin;

  if (!force->pair && !cutflag)
    error->all(FLERR, Error::NOLASTLINE, "Compute rdf/deriv requires a pair style or an explicit cutoff");

  // resolve the energy reference

  if (energy_which == ArgInfo::COMPUTE) {
    energy_compute = modify->get_compute_by_id(energy_id);
    if (!energy_compute)
      error->all(FLERR, Error::NOLASTLINE,
                 "Could not find compute rdf/deriv energy compute ID {}", energy_id);
    if (energy_compute->scalar_flag == 0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Compute rdf/deriv energy compute {} does not compute a scalar", energy_id);
  } else if (energy_which == ArgInfo::FIX) {
    energy_fix = modify->get_fix_by_id(energy_id);
    if (!energy_fix)
      error->all(FLERR, Error::NOLASTLINE,
                 "Could not find compute rdf/deriv energy fix ID {}", energy_id);
    if (energy_fix->scalar_flag == 0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Compute rdf/deriv energy fix {} does not compute a scalar", energy_id);
  } else if (energy_which == ArgInfo::VARIABLE) {
    energy_index = input->variable->find(energy_id);
    if (energy_index < 0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Could not find compute rdf/deriv energy variable name {}", energy_id);
    if (input->variable->equalstyle(energy_index) == 0)
      error->all(FLERR, Error::NOLASTLINE,
                 "Compute rdf/deriv energy variable {} is not an equal-style variable", energy_id);
  }

  // a cached energy from a previous run must not leak into this one

  energy_step = -1;

  if (cutflag) {
    mycutneigh = cutoff_user + skin;

    double cutghost;            // as computed by Neighbor and Comm
    if (force->pair) cutghost = MAX(force->pair->cutforce+skin,comm->cutghostuser);
    else cutghost = comm->cutghostuser;

    if (mycutneigh > cutghost)
      error->all(FLERR, Error::NOLASTLINE, "Compute rdf/deriv cutoff plus skin {} exceeds ghost atom "
                 "range {} - use comm_modify cutoff command to increase it", mycutneigh, cutghost);

    delr = cutoff_user / nbin;
  } else delr = force->pair->cutforce / nbin;

  delrinv = 1.0/delr;

  // set 1st column of output array to bin coords

  for (int i = 0; i < nbin; i++)
    array[i][0] = (i+0.5) * delr;

  // initialize normalization, finite size correction, and changing atom counts

  natoms_old = atom->natoms;
  dynamic = group->dynamic[igroup];
  if (dynamic_user) dynamic = 1;
  init_norm();

  // need an occasional half neighbor list
  // if user specified, request a cutoff = cutoff_user + skin
  // skin is included b/c Neighbor uses this value similar
  //   to its cutneighmax = force cutoff + skin
  // also, this NeighList may be used by this compute for multiple steps
  //   (until next reneighbor), so it needs to contain atoms further
  //   than cutoff_user apart, just like a normal neighbor list does

  auto *req = neighbor->add_request(this, NeighConst::REQ_OCCASIONAL);
  if (cutflag) {
    if (neighbor->style == Neighbor::MULTI)
      error->all(FLERR, Error::NOLASTLINE,
                 "Compute rdf/deriv with custom cutoff requires neighbor style 'bin' or 'nsq'");
    req->set_cutoff(mycutneigh);
  }
}

/* ---------------------------------------------------------------------- */

void ComputeRDFDeriv::init_list(int /*id*/, NeighList *ptr)
{
  list = ptr;
}

/* ----------------------------------------------------------------------
   evaluate the user-supplied energy reference, at most once per timestep
   caching guarantees compute_scalar() and compute_array() cannot report
   values from different evaluations on the same step, which would leave a
   spurious residual in the <g><E> - <gE> cancellation
------------------------------------------------------------------------- */

double ComputeRDFDeriv::reference_energy()
{
  if (energy_step == update->ntimestep) return energy_value;

  double etmp = 0.0;

  if (energy_which == ArgInfo::COMPUTE) {
    if (!(energy_compute->invoked_flag & Compute::INVOKED_SCALAR)) {
      energy_compute->compute_scalar();
      energy_compute->invoked_flag |= Compute::INVOKED_SCALAR;
    }
    etmp = energy_compute->scalar;
  } else if (energy_which == ArgInfo::FIX) {
    if (update->ntimestep % energy_fix->global_freq)
      error->all(FLERR, Error::NOLASTLINE, "Fix {} used by compute rdf/deriv is not computed "
                 "on the timesteps this compute is invoked on", energy_id);
    etmp = energy_fix->compute_scalar();
  } else if (energy_which == ArgInfo::VARIABLE) {
    etmp = input->variable->compute_equal(energy_index);
  }

  energy_value = etmp;
  energy_step = update->ntimestep;

  return etmp;
}

/* ---------------------------------------------------------------------- */

double ComputeRDFDeriv::compute_scalar()
{
  invoked_scalar = update->ntimestep;
  scalar = reference_energy();
  return scalar;
}

/* ---------------------------------------------------------------------- */

void ComputeRDFDeriv::compute_array()
{
  int i,j,m,ii,jj,inum,jnum,itype,jtype,ipair,jpair,ibin,ihisto;
  double xtmp,ytmp,ztmp,delx,dely,delz,r;
  int *ilist,*jlist,*numneigh,**firstneigh;
  double factor_lj,factor_coul;

  if (natoms_old != atom->natoms) {
    dynamic = 1;
    natoms_old = atom->natoms;
  }

  // if the number of atoms has changed or we have a dynamic group
  // or dynamic updates are requested (e.g. when changing atom types)
  // we need to recompute some normalization parameters

  if (dynamic) init_norm();

  invoked_array = update->ntimestep;

  // energy this frame is correlated against
  // evaluated before the histogram so a failure to obtain it is reported
  // before any of the more expensive work is done

  const double ecurrent = reference_energy();

  // invoke half neighbor list (will copy or build if necessary)

  neighbor->build_one(list);

  inum = list->inum;
  ilist = list->ilist;
  numneigh = list->numneigh;
  firstneigh = list->firstneigh;

  // zero the histogram counts

  for (i = 0; i < npairs; i++)
    for (j = 0; j < nbin; j++)
      hist[i][j] = 0;

  // tally the RDF
  // both atom i and j must be in fix group
  // itype,jtype must have been specified by user
  // consider I,J as one interaction even if neighbor pair is stored on 2 procs
  // tally I,J pair each time I is central atom, and each time J is central

  double **x = atom->x;
  int *type = atom->type;
  int *mask = atom->mask;
  int nlocal = atom->nlocal;

  double *special_coul = force->special_coul;
  double *special_lj = force->special_lj;
  int newton_pair = force->newton_pair;

  for (ii = 0; ii < inum; ii++) {
    i = ilist[ii];
    if (!(mask[i] & groupbit)) continue;
    xtmp = x[i][0];
    ytmp = x[i][1];
    ztmp = x[i][2];
    itype = type[i];
    jlist = firstneigh[i];
    jnum = numneigh[i];

    for (jj = 0; jj < jnum; jj++) {
      j = jlist[jj];
      factor_lj = special_lj[sbmask(j)];
      factor_coul = special_coul[sbmask(j)];
      j &= NEIGHMASK;

      // if both weighting factors are 0, skip this pair
      // could be 0 and still be in neigh list for long-range Coulombics
      // want consistency with non-charged pairs which wouldn't be in list

      if (factor_lj == 0.0 && factor_coul == 0.0) continue;

      if (!(mask[j] & groupbit)) continue;
      jtype = type[j];
      ipair = nrdfpair[itype][jtype];
      jpair = nrdfpair[jtype][itype];
      if (!ipair && !jpair) continue;

      delx = xtmp - x[j][0];
      dely = ytmp - x[j][1];
      delz = ztmp - x[j][2];
      r = sqrt(delx*delx + dely*dely + delz*delz);
      ibin = static_cast<int> (r*delrinv);
      if (ibin >= nbin) continue;

      for (ihisto = 0; ihisto < ipair; ihisto++) {
        m = rdfpair[ihisto][itype][jtype];
        hist[m][ibin] += 1.0;
      }
      if (newton_pair || j < nlocal) {
        for (ihisto = 0; ihisto < jpair; ihisto++) {
          m = rdfpair[ihisto][jtype][itype];
          hist[m][ibin] += 1.0;
        }
      }
    }
  }

  // sum histograms across procs

  MPI_Allreduce(hist[0],histall[0],npairs*nbin,MPI_DOUBLE,MPI_SUM,world);

  // convert counts to g(r) and coord(r) and copy into output array
  // vfrac = fraction of volume in shell m
  // npairs = number of pairs, corrected for duplicates
  // duplicates = pairs in which both atoms are the same
  // the energy-weighted columns are the same quantities scaled by this
  // frame's energy - normalization is linear in the counts, so E*g(r) is
  // just g(r) times E and no separate accumulation is needed

  double constant,vfrac,gr,ncoord,rlower,rupper,normfac;

  if (domain->dimension == 3) {
    constant = 4.0*MY_PI / (3.0*domain->xprd*domain->yprd*domain->zprd);

    for (m = 0; m < npairs; m++) {
      if (rev[m]) { // swap i and j because they were entered in different order
        normfac = (jcount[m] > 0) ? static_cast<double>(icount[m])
          - static_cast<double>(duplicates[m])/jcount[m] : 0.0;
      } else {
        normfac = (icount[m] > 0) ? static_cast<double>(jcount[m])
          - static_cast<double>(duplicates[m])/icount[m] : 0.0;
      }
      ncoord = 0.0;
      for (ibin = 0; ibin < nbin; ibin++) {
        rlower = ibin*delr;
        rupper = (ibin+1)*delr;
        vfrac = constant * (rupper*rupper*rupper - rlower*rlower*rlower);
        gr = 0.0;
        if (vfrac * normfac != 0.0) {
          if (rev[m]) { // swap i and j because they were entered in different order
            gr = histall[m][ibin] / (vfrac * normfac * jcount[m]);
            if (jcount[m] != 0) ncoord += gr * vfrac * normfac;
          } else {
            gr = histall[m][ibin] / (vfrac * normfac * icount[m]);
            if (icount[m] != 0) ncoord += gr * vfrac * normfac;
          }
        }
        array[ibin][1+2*m] = gr;
        array[ibin][2+2*m] = ncoord;
        array[ibin][1+2*npairs+2*m] = ecurrent * gr;
        array[ibin][2+2*npairs+2*m] = ecurrent * ncoord;
      }
    }

  } else {
    constant = MY_PI / (domain->xprd*domain->yprd);

    for (m = 0; m < npairs; m++) {
      ncoord = 0.0;
      normfac = (icount[m] > 0) ? static_cast<double>(jcount[m])
                - static_cast<double>(duplicates[m])/icount[m] : 0.0;
      for (ibin = 0; ibin < nbin; ibin++) {
        rlower = ibin*delr;
        rupper = (ibin+1)*delr;
        vfrac = constant * (rupper*rupper - rlower*rlower);
        if (vfrac * normfac != 0.0)
          gr = histall[m][ibin] / (vfrac * normfac * icount[m]);
        else gr = 0.0;
        if (icount[m] != 0)
          ncoord += gr * vfrac * normfac;
        array[ibin][1+2*m] = gr;
        array[ibin][2+2*m] = ncoord;
        array[ibin][1+2*npairs+2*m] = ecurrent * gr;
        array[ibin][2+2*npairs+2*m] = ecurrent * ncoord;
      }
    }
  }
}

/* ---------------------------------------------------------------------- */

void ComputeRDFDeriv::init_norm()
{
  int i,j,m;

  // count atoms of each type that are also in group

  const int nlocal = atom->nlocal;
  const int ntypes = atom->ntypes;
  const int * const mask = atom->mask;
  const int * const type = atom->type;

  for (i = 1; i <= ntypes; i++) typecount[i] = 0;
  for (i = 0; i < nlocal; i++)
    if (mask[i] & groupbit) typecount[type[i]]++;

  // icount = # of I atoms participating in I,J pairs for each histogram
  // jcount = # of J atoms participating in I,J pairs for each histogram
  // duplicates = # of atoms in both groups I and J for each histogram

  for (m = 0; m < npairs; m++) {
    icount[m] = 0;
    for (i = ilo[m]; i <= ihi[m]; i++) icount[m] += typecount[i];
    jcount[m] = 0;
    for (i = jlo[m]; i <= jhi[m]; i++) jcount[m] += typecount[i];
    duplicates[m] = 0;
    for (i = ilo[m]; i <= ihi[m]; i++)
      for (j = jlo[m]; j <= jhi[m]; j++)
        if (i == j) duplicates[m] += typecount[i];
  }

  int *scratch = new int[npairs];
  MPI_Allreduce(icount,scratch,npairs,MPI_INT,MPI_SUM,world);
  for (i = 0; i < npairs; i++) icount[i] = scratch[i];
  MPI_Allreduce(jcount,scratch,npairs,MPI_INT,MPI_SUM,world);
  for (i = 0; i < npairs; i++) jcount[i] = scratch[i];
  MPI_Allreduce(duplicates,scratch,npairs,MPI_INT,MPI_SUM,world);
  for (i = 0; i < npairs; i++) duplicates[i] = scratch[i];
  delete[] scratch;
}

/* ---------------------------------------------------------------------- */

double ComputeRDFDeriv::memory_usage()
{
  double bytes = 0.0;
  bytes += (double) npairs * nbin * 2 * sizeof(double);    // hist + histall
  bytes += (double) nbin * (1 + 4*npairs) * sizeof(double);    // array
  return bytes;
}
