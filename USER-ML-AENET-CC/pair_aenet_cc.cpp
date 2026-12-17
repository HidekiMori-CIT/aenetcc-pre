#include "pair_aenet_cc.h"
#include "atom.h"
#include "force.h"
#include "comm.h"
#include "neighbor.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "memory.h"
#include "error.h"

#include <cstring>
#include <cstdlib>
#include <fstream>

using namespace LAMMPS_NS;

/* ---------------------------------------------------------------------- */

Pair_AENET_CC::Pair_AENET_CC(LAMMPS *lmp) : Pair(lmp)
{

  single_enable = 0;
  restartinfo = 0;
  one_coeff = 1;
  manybody_flag = 1;
  centroidstressflag = CENTROID_NOTAVAIL;

  Eshifted_on = false;
  Alchemic_on = false;
  Econnect_on = false;

}

/* ----------------------------------------------------------------------
   free all arrays
   check if allocated, since class can be destructed when incomplete
------------------------------------------------------------------------- */

Pair_AENET_CC::~Pair_AENET_CC()
{
  if(copymode) return;

  delete[] pot;
  delete[] skip;
  delete EW_Function;

  if (allocated) {
    memory->destroy(setflag);
    memory->destroy(cutsq);
  }
}

/* ---------------------------------------------------------------------- */

void Pair_AENET_CC::compute(int eflag, int vflag)
{

  ev_init(eflag,vflag);

  double **x = atom->x;
  double **f = atom->f;
  int  *type = atom->type;

  int nlocal      = atom->nlocal;
  int newton_pair = force->newton_pair;

  int   inum = list->inum;
  int *ilist = list->ilist;

  int    *numneigh = list->numneigh;
  int **firstneigh = list->firstneigh;

  for (int ii = 0; ii < inum; ii++) {

    int i      = ilist[ii];
    int itype  = map[type[i]];

    if(itype < 0 || skip[itype])continue;

    const double Rc_max = pot[itype].get_Rc_max();
    const double Rc_max_sq = Rc_max*Rc_max;

    int   jnum = numneigh[i];
    int *jlist = firstneigh[i];

    if ((int)indx_j.size() < jnum || indx_j.empty()) {
      const size_t n = (jnum > 0) ? jnum : 1;
      indx_j.resize(n);
      type_j.resize(n);
      rsq_j.resize(n);
      x_j.resize(3*n);
      f_j.resize(3*n);
    }

    const double xi = x[i][0];
    const double yi = x[i][1];
    const double zi = x[i][2];

    int num_j=0;

    for (int jj = 0; jj < jnum; jj++) {

      int j = jlist[jj];
      j &= NEIGHMASK;

      const double dx = x[j][0] - xi;
      const double dy = x[j][1] - yi;
      const double dz = x[j][2] - zi;
      const double rr = dx*dx + dy*dy + dz*dz;

      if(rr > Rc_max_sq)continue;

      indx_j[num_j] = j;
      type_j[num_j] = map[type[j]];

      double *xj = &x_j[3*num_j];
      xj[0] = dx;
      xj[1] = dy;
      xj[2] = dz;

      rsq_j[num_j]  = rr;

      num_j++;

    }

    double *fjall = &f_j[0];
    double *xjall = &x_j[0];
    for (int k = 0; k < 3*num_j; k++) fjall[k] = 0.0;

    double E0 = 0.0;
    pot[itype].compute(num_j, xjall, &rsq_j[0], &type_j[0], E0, fjall);

    if(Econnect_on)
      EW_Function->select_auto_min(num_j, xjall, &rsq_j[0], fjall, E0, pot[itype].get_Einf());

    if (eflag) {
      double E_i;
      if(Eshifted_on){
        E_i = E0 - pot[itype].get_Einf() + Eshifted;
      }else{
        E_i = E0 + pot[itype].get_Eoffset();
      }
      if (eflag_global) eng_vdwl += E_i;
      if (eflag_atom  ) eatom[i] += E_i;
    }

    double fix = 0.0, fiy = 0.0, fiz = 0.0;

    for (int jj = 0; jj < num_j; jj++){

      int j  = indx_j[jj];

      const double *xj = &xjall[jj*3];
      const double *fj = &fjall[jj*3];

      fix += fj[0];
      fiy += fj[1];
      fiz += fj[2];
      f[j][0] += fj[0];
      f[j][1] += fj[1];
      f[j][2] += fj[2];

      if(evflag) ev_tally_xyz(i,j,nlocal,newton_pair,0.0,0.0,
                              fj[0],fj[1],fj[2],
                              xj[0],xj[1],xj[2]);

    }

    f[i][0] -= fix;
    f[i][1] -= fiy;
    f[i][2] -= fiz;

  }

  if (vflag_fdotr) virial_fdotr_compute();

}

/* ---------------------------------------------------------------------- */

void Pair_AENET_CC::allocate()
{
  allocated = 1;
  int n = atom->ntypes;

  memory->create(setflag,n+1,n+1,"pair:setflag");
  memory->create(cutsq,n+1,n+1,"pair:cutsq");
  map = new int[n+1];

}

/* ----------------------------------------------------------------------
   global settings

   pair_style aenet/cc [Eshifted [value]] [Alchemic] [Econnect R0 R1]
                       [Invalpha value] [Format fmt] [FileSet]

   fmt = auto (default) | binary | ascii | pytorch | aenet
     auto    : "binary"/"ascii" in the file name, else detected from contents
     ascii   : text file; aenet-PyTorch or aenet standard layout detected
     pytorch : text file written by aenet-PyTorch tools/nnASCII2bin.f90
     aenet   : text file in the aenet standard ASCII layout

   FileSet: the file_mask argument of pair_coeff is a text file listing
     file masks (one per line, '#' starts a comment).  For every element
     all listed parameter files are loaded and the energies and forces of
     all models are summed (descriptors shared between models with the
     same descriptor setup).

   Eshifted without a value is equivalent to "Eshifted 0.0"
   (backward compatible with the previous syntax).
------------------------------------------------------------------------- */

void Pair_AENET_CC::settings(int narg, char **arg)
{
  double R0 = 0.5;
  double R1 = 1.5;
  double ia = 10.0;

  Eshifted_on = false;
  Eshifted    = 0.0;
  Alchemic_on = false;
  Econnect_on = false;
  file_format = AENETCC::FMT_AUTO;
  fileset_on = false;

  int iarg = 0;
  while (iarg < narg) {
    if (strcmp(arg[iarg],"Eshifted") == 0){
      Eshifted_on  = true;
      Eshifted     = 0.0;
      if ((iarg+1 < narg) && utils::is_double(arg[iarg+1])) {
        Eshifted = utils::numeric(FLERR, arg[iarg+1], false, lmp);
        iarg += 2;
      } else {
        iarg += 1;
      }
    } else if (strcmp(arg[iarg],"Alchemic") == 0){
      Alchemic_on  = true;
      iarg += 1;
    } else if (strcmp(arg[iarg],"Econnect") == 0) {
      if (iarg+2 >= narg) error->all(FLERR,"Illegal pair_style aenet/cc command: Econnect needs R0 R1");
      Econnect_on = true;
      R0 = utils::numeric(FLERR, arg[iarg+1], false, lmp);
      R1 = utils::numeric(FLERR, arg[iarg+2], false, lmp);
      iarg += 3;
    } else if (strcmp(arg[iarg],"Invalpha") == 0) {
      if (iarg+1 >= narg) error->all(FLERR,"Illegal pair_style aenet/cc command: Invalpha needs a value");
      ia = utils::numeric(FLERR, arg[iarg+1], false, lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg],"Format") == 0) {
      if (iarg+1 >= narg) error->all(FLERR,"Illegal pair_style aenet/cc command: Format needs a value");
      std::string v = arg[iarg+1];
      if (v == "auto")                              file_format = AENETCC::FMT_AUTO;
      else if (v == "binary")                       file_format = AENETCC::FMT_BINARY;
      else if (v == "ascii")                        file_format = AENETCC::FMT_ASCII;
      else if (v == "pytorch" || v == "ascii/pytorch") file_format = AENETCC::FMT_ASCII_PYTORCH;
      else if (v == "aenet"   || v == "ascii/aenet")   file_format = AENETCC::FMT_ASCII_AENET;
      else error->all(FLERR,"Illegal pair_style aenet/cc Format: {} (auto, binary, ascii, pytorch or aenet)", v);
      iarg += 2;
    } else if (strcmp(arg[iarg],"FileSet") == 0) {
      fileset_on = true;
      iarg += 1;
    } else error->all(FLERR,"Illegal pair_style aenet/cc command");
  }

  delete EW_Function;
  EW_Function = nullptr;
  if(Econnect_on) EW_Function = new Weight_Functions(R0,R1,ia);

}


/* ----------------------------------------------------------------------
   set coeffs for one or more type pairs
------------------------------------------------------------------------- */

void Pair_AENET_CC::coeff(int narg, char **arg)
{

  if (narg < 5) error->all(FLERR,"Incorrect args for pair coefficients");
  if (!allocated) allocate();

  // insure I,J args are * *

  if (strcmp(arg[0],"*") != 0 || strcmp(arg[1],"*") != 0)
    error->all(FLERR,"Incorrect args for pair coefficients");

  int version = atoi(std::string(arg[2]).substr(1,2).c_str());

  if (nelements) {
    for (int i = 0; i < nelements; i++) delete [] elements[i];
    delete [] elements;
    elements = nullptr;
    nelements = 0;
  }

  int nelem_arg = narg - 4 - atom->ntypes;
  if (nelem_arg < 0) error->all(FLERR,"Incorrect args for pair coefficients");

  std::string file_mask = std::string(arg[3+nelem_arg]);

  if (nelem_arg == 0) {

    map_element2type(narg-4,arg+4);

  } else {

    nelements = nelem_arg;
    const int ntypes  = atom->ntypes;
    elements = new char*[nelements];
    for (int i = 0; i < nelements; i++) elements[i] = utils::strdup(arg[i+3]);

    // map[i] = which element the Ith atom type is, -1 if not mapped
    for (int i = 4 + nelements; i < narg; i++) {
      int m = i - (4+nelements) + 1;
      int j;
      for (j = 0; j < nelements; j++)
        if (strcmp(arg[i],elements[j]) == 0) break;
      if (j < nelements) map[m] = j;
      else if (strcmp(arg[i],"NULL") == 0) map[m] = -1;
      else error->all(FLERR,"Incorrect args for pair coefficients");
    }

    // clear setflag since coeff() called once with I,J = * *
    // set setflag i,j for type pairs where both are mapped to elements
    int count = 0;
    for (int i = 1; i <= ntypes; i++) {
      for (int j = i; j <= ntypes; j++) {
        setflag[i][j] = 0;
        if ((map[i] >= 0) && (map[j] >= 0)) {
          setflag[i][j] = 1;
          count++;
        }
      }
    }

    if (count == 0) error->all(FLERR,"Incorrect args for pair coefficients");

  }

  delete[] pot;
  delete[] skip;
  pot = new AENETCC[nelements];
  skip = new bool[nelements];

  std::vector<std::string> element_set;
  for (int i = 0; i < nelements; i++)element_set.push_back(std::string(elements[i]));

  std::vector<std::string> masks;
  if (fileset_on) {
    masks = read_fileset(file_mask);
    if (masks.empty()) error->all(FLERR,"aenet/cc: FileSet file {} lists no file masks", file_mask);
  } else {
    masks.push_back(file_mask);
  }

  int pot_num = 0;
  for (int i = 0; i < nelements; i++){
    int stat = pot[i].load_files(version, masks, element_set[i], element_set, comm->me, world, file_format);
    if (stat < 0) error->all(FLERR, "aenet/cc: {}", pot[i].get_message());
    skip[i] = (stat == 0);
    if(skip[i]){
      if(!Alchemic_on)error->all(FLERR,"aenet/cc: parameter file {} does not exist", pot[i].get_file_name());
      if (comm->me == 0) utils::logmesg(lmp, "aenet/cc: {}: {} not found, skipped (Alchemic)\n",
                                        element_set[i], pot[i].get_file_name());
    } else {
      pot_num += 1;
      if (comm->me == 0) {
        for (int m = 0; m < pot[i].get_nmodels(); m++)
          utils::logmesg(lmp, "aenet/cc: {}: read {} [{}] (descriptor group {})\n",
                         element_set[i], pot[i].get_file_name(m), pot[i].get_format_name(m),
                         pot[i].get_model_group(m));
        if (pot[i].get_nmodels() > 1)
          utils::logmesg(lmp, "aenet/cc: {}: {} models, {} descriptor group(s); energies and forces are summed\n",
                         element_set[i], pot[i].get_nmodels(), pot[i].get_ngroups());
      }
    }
  }
  if (pot_num == 0) error->all(FLERR,"aenet/cc: parameter file does not exist");

}

/* ----------------------------------------------------------------------
   read the FileSet list on rank 0 and broadcast it
------------------------------------------------------------------------- */

std::vector<std::string> Pair_AENET_CC::read_fileset(const std::string &name)
{
  std::vector<std::string> masks;
  std::string all;
  int ok = 1;

  if (comm->me == 0) {
    std::ifstream fin(name.c_str());
    if (!fin) {
      ok = 0;
    } else {
      std::string line;
      while (std::getline(fin, line)) {
        std::size_t c = line.find('#');
        if (c != std::string::npos) line.erase(c);
        std::vector<std::string> w = utils::split_words(line);
        if (w.empty()) continue;
        all += w[0] + "\n";
      }
    }
  }

  MPI_Bcast(&ok, 1, MPI_INT, 0, world);
  if (!ok) error->all(FLERR,"aenet/cc: cannot open FileSet file {}", name);

  int n = (int)all.size();
  MPI_Bcast(&n, 1, MPI_INT, 0, world);
  std::vector<char> buf(n+1, 0);
  if (comm->me == 0 && n > 0) std::memcpy(&buf[0], all.data(), n);
  if (n > 0) MPI_Bcast(&buf[0], n, MPI_CHAR, 0, world);
  std::string s(&buf[0], n);

  std::size_t p = 0;
  while (p < s.size()) {
    std::size_t q = s.find('\n', p);
    if (q == std::string::npos) q = s.size();
    if (q > p) masks.push_back(s.substr(p, q-p));
    p = q + 1;
  }
  return masks;
}

/* ----------------------------------------------------------------------
   init specific to this pair style
------------------------------------------------------------------------- */

void Pair_AENET_CC::init_style()
{
  if (atom->tag_enable == 0)
    error->all(FLERR,"Pair style AENET/CC requires atom IDs");
  if (force->newton_pair == 0)
    error->all(FLERR,"Pair style AENET/CC requires newton pair on");

  // request a full neighbor list
  neighbor->add_request(this, NeighConst::REQ_FULL);

}


/* ----------------------------------------------------------------------
   init for one type pair i,j and corresponding j,i
------------------------------------------------------------------------- */

double Pair_AENET_CC::init_one(int /*i*/, int /*j*/)
{
  double Rc_max = 0.0;
  for (int i = 0; i < nelements; i++){
    if (skip[i]) continue;
    if (Rc_max < pot[i].get_Rc_max()) Rc_max = pot[i].get_Rc_max();
  }

  return Rc_max;
}

/* ---------------------------------------------------------------------- */
