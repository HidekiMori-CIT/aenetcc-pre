#ifndef AENETCC_H
#define AENETCC_H

#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <cstring>
#include <cmath>
#include <memory>
#include <sys/types.h>
#include <sys/stat.h>

#include <mpi.h>

#include "ann.h"
#include "aenet_sfb.h"
#include "aenet_ascii.h"

// Single source for C++11 and later (no <filesystem>, no std::make_unique).

template <typename T>
std::vector<T> read_Fbinary(std::ifstream &fin){
    int size = 0;
    if (!fin.read( ( char * ) &size, sizeof(int))) return std::vector<T>();
    // guard against a corrupt record length (e.g. a text file read as binary)
    std::streampos cur = fin.tellg();
    fin.seekg(0, std::ios::end);
    std::streampos end = fin.tellg();
    fin.seekg(cur);
    if (size < 0 || (std::streamoff)size > (std::streamoff)(end - cur)) {
      fin.setstate(std::ios::failbit);
      return std::vector<T>();
    }
    std::vector<T> data(size/sizeof(T));
    if (size > 0) fin.read( ( char * ) &data[0], size );
    fin.read( ( char * ) &size, sizeof(int));
    return data;
}

// broadcast a std::vector from rank 0
template <typename T>
inline void bcast_vector(std::vector<T> &v, MPI_Datatype type, MPI_Comm world){
    int v_size = (int)v.size();
    MPI_Bcast(&v_size, 1, MPI_INT, 0, world);
    v.resize(v_size);
    if (v_size > 0) MPI_Bcast(&v[0], v_size, type, 0, world);
}

class AENETCC {

  // ---------------------------------------------------------------------
  // One AENETCC object holds the potential(s) of one element.
  //
  // Several parameter files (models) can be loaded (load_files()).  Models
  // whose descriptor setups are identical share one SFB object ("descriptor
  // group"): the descriptor is computed once per group.
  //
  // Energy convention (per model m):
  //   network energy  E_net,m = Escale_m * ANN_m(G)
  //   atomic energy   E_m     = E_net,m + Eoffset_m   (Eoffset = Eshift + Eatom)
  //   isolated atom   Einf_m  = E_net,m(G = 0)
  // The "sum" functions return sum_m E_net,m; get_Einf() / get_Eoffset()
  // return the corresponding sums.
  // ---------------------------------------------------------------------

  struct Model {
    std::unique_ptr<ANN> ann;
    int    group  = 0;
    double Escale = 1.0;
    double Eshift = 0.0;
    double Eatom  = 0.0;
    double Einf   = 0.0;
  };

  std::vector<Model> models;
  std::vector<std::unique_ptr<SFB> > sfbs;          // one per descriptor group
  std::vector<std::vector<int> > group_models;      // models of each group

  double Rc_max_all  = 0.0;
  double Einf_sum    = 0.0;
  double Eoffset_sum = 0.0;

  // file information (rank 0)
  std::string message;
  std::vector<std::string> file_names;
  std::vector<int> formats_used;

  // work buffers
  std::vector<std::vector<double> > Gbuf;          // per group
  std::vector<double> dEdGbuf, dEdGacc;            // max nG

  static bool IsFileExist(const std::string& name) {
    struct stat buffer;
    if (stat(name.c_str(), &buffer) != 0) return false;
    return (buffer.st_mode & S_IFMT) == S_IFREG;
  }

  // binary (Fortran unformatted) or text file?
  static bool is_binary_file(const std::string& filename, std::size_t size = 1024){

    std::ifstream fin(filename.c_str(), std::ios::binary);

    std::vector<unsigned char> buf(size);
    fin.read(reinterpret_cast<char*>(buf.data()), size);
    std::size_t n = fin.gcount();

    // check UTF-8 BOM
    if (n >= 3 && buf[0] == 0xEF && buf[1] == 0xBB && buf[2] == 0xBF) return false;

    for (std::size_t i = 0; i < n; ++i) {
        unsigned char c = buf[i];
        // check (TAB, LF, CR)
        if (c == 0x09 || c == 0x0A || c == 0x0D) continue;
        // check NULL
        if (c == 0x00) return true;
        // check non printable
        if (!(0x20 <= c && c <= 0x7E)) return true;
    }

    return false;
  }

  static std::string vc2s(const std::vector<char> &ctmp, int i, int j){
    std::string stmp;
    if(i == 0){
      stmp = std::string(ctmp.begin(),ctmp.end());
    }else {
      stmp = std::string(ctmp.begin()+i*j,ctmp.begin()+i*(j+1));
    }
    stmp = stmp.erase(stmp.find_last_not_of(" ") + 1);
    stmp = stmp.erase(0,stmp.find_first_not_of(" "));
    return stmp;
  }

  static std::string make_file_name(const std::string &file_mask, const std::string &my_element){
    std::string file_name = file_mask;
    const std::string wc = "**";
    if (file_name.find(wc) != std::string::npos) {
      file_name.replace(file_name.find(wc), wc.length(), my_element);
    } else {
      file_name = my_element + "." + file_name;
    }
    return file_name;
  }

  // read one parameter file (rank 0); fmt in: requested, out: used
  static bool read_file(const std::string &file_name, int &fmt, AENET_ASCII::NNData &d, std::string &msg){

    if (fmt == AENET_ASCII::FMT_AUTO){
      if (file_name.find("ascii") != std::string::npos)       fmt = AENET_ASCII::FMT_ASCII;
      else if (file_name.find("binary") != std::string::npos) fmt = AENET_ASCII::FMT_BINARY;
      else fmt = is_binary_file(file_name) ? AENET_ASCII::FMT_BINARY : AENET_ASCII::FMT_ASCII;
    }

    if (fmt != AENET_ASCII::FMT_BINARY) return AENET_ASCII::read_nn_ascii(file_name, fmt, d, msg);

    std::ifstream fin(file_name.c_str(), std::ios::in | std::ios::binary);

    d.nlayers     = read_Fbinary<int>(fin);
    d.nnodes_max  = read_Fbinary<int>(fin);
    d.Wsize       = read_Fbinary<int>(fin);
    d.nvalues     = read_Fbinary<int>(fin);
    d.nnodes      = read_Fbinary<int>(fin);
    d.f_a         = read_Fbinary<int>(fin);
    d.iw          = read_Fbinary<int>(fin);
    d.iv          = read_Fbinary<int>(fin);
    d.W           = read_Fbinary<double>(fin);

    d.description = read_Fbinary<char>(fin);
    d.atomtype    = read_Fbinary<char>(fin);
    d.nenv        = read_Fbinary<int>(fin);
    d.envtypes    = read_Fbinary<char>(fin);
    d.Rc_min      = read_Fbinary<double>(fin);
    d.Rc_max      = read_Fbinary<double>(fin);
    d.sftype      = read_Fbinary<char>(fin);
    d.nsf         = read_Fbinary<int>(fin);
    d.nsfparam    = read_Fbinary<int>(fin);
    d.sf          = read_Fbinary<int>(fin);
    d.sfparam     = read_Fbinary<double>(fin);

    d.sfenv       = read_Fbinary<int>(fin);
    d.neval       = read_Fbinary<int>(fin);
    d.sfval_min   = read_Fbinary<double>(fin);
    d.sfval_max   = read_Fbinary<double>(fin);
    d.sfval_avg   = read_Fbinary<double>(fin);
    d.sfval_cov   = read_Fbinary<double>(fin);

    d.file        = read_Fbinary<char>(fin);
    d.normalized  = read_Fbinary<int>(fin);
    d.E_scale     = read_Fbinary<double>(fin);
    d.E_shift     = read_Fbinary<double>(fin);
    d.nTypes      = read_Fbinary<int>(fin);
    d.typeName    = read_Fbinary<char>(fin);
    d.E_atom      = read_Fbinary<double>(fin);
    d.nAtomsTot   = read_Fbinary<int>(fin);
    d.nStrucs     = read_Fbinary<int>(fin);
    d.E_info      = read_Fbinary<double>(fin);

    if (!fin || d.nnodes.empty() || d.W.empty() || d.nenv.empty() || d.sfparam.size() < 4
        || d.E_scale.empty() || d.E_shift.empty() || d.nTypes.empty()) {
      msg = "error reading binary potential file " + file_name
            + " (if it is an ASCII file, use Format ascii)";
      return false;
    }
    return true;
  }

  static void bcast_data(AENET_ASCII::NNData &d, MPI_Comm world){
    bcast_vector(d.sftype,    MPI_CHAR,   world);
    bcast_vector(d.nlayers,   MPI_INT,    world);
    bcast_vector(d.nnodes,    MPI_INT,    world);
    bcast_vector(d.f_a,       MPI_INT,    world);
    bcast_vector(d.Wsize,     MPI_INT,    world);
    bcast_vector(d.W,         MPI_DOUBLE, world);
    bcast_vector(d.Rc_max,    MPI_DOUBLE, world);
    bcast_vector(d.nenv,      MPI_INT,    world);
    bcast_vector(d.envtypes,  MPI_CHAR,   world);
    bcast_vector(d.nsf,       MPI_INT,    world);
    bcast_vector(d.sfparam,   MPI_DOUBLE, world);
    bcast_vector(d.sfval_avg, MPI_DOUBLE, world);
    bcast_vector(d.sfval_cov, MPI_DOUBLE, world);
    bcast_vector(d.E_scale,   MPI_DOUBLE, world);
    bcast_vector(d.E_shift,   MPI_DOUBLE, world);
    bcast_vector(d.atomtype,  MPI_CHAR,   world);
    bcast_vector(d.E_atom,    MPI_DOUBLE, world);
    bcast_vector(d.nTypes,    MPI_INT,    world);
    bcast_vector(d.typeName,  MPI_CHAR,   world);
  }

  void clear(){
    models.clear();
    sfbs.clear();
    group_models.clear();
    Gbuf.clear();
    Rc_max_all = 0.0;
    Einf_sum = 0.0;
    Eoffset_sum = 0.0;
  }

  // empty potential (skipped element): one default SFB so that the getters work
  void set_empty(){
    clear();
    sfbs.push_back(std::unique_ptr<SFB>(new SFB()));
    group_models.push_back(std::vector<int>());
    Gbuf.push_back(std::vector<double>(1, 0.0));
    dEdGbuf.assign(1, 0.0);
    dEdGacc.assign(1, 0.0);
  }

  // add one model built from the file contents d
  void add_model(int version, const AENET_ASCII::NNData &d, const std::vector<std::string> &elements){

    const std::vector<int>    &nnodes   = d.nnodes;
    const std::vector<double> &W        = d.W;
    const std::vector<double> &sfparam  = d.sfparam;
    const std::vector<char>   &envtypes = d.envtypes;
    const int nenv = d.nenv[0];

    int nGr   = sfparam[1]+1;
    int nGa   = sfparam[3]+1;
    int nGtot = nGr + nGa;
    if (nenv > 1) {nGtot = nGtot + (nGr + nGa);}

    // Fortran (column major, bias last) -> [n*(nin+1)]: bias, w_1 ... w_nin
    std::vector<double> Wb(W.size());

    int eshift = 0;
    for (int l = 0; l < (int)nnodes.size()-1; l++){
      for (int i = 0; i < nnodes[l+1]; i++){
        for (int j = 0; j < nnodes[l]; j++){
          Wb[i*(nnodes[l]+1) + 1 + j + eshift] = W[j*nnodes[l+1] + i + eshift];
        }
        Wb[i*(nnodes[l]+1) + eshift] = W[nnodes[l]*nnodes[l+1] + i + eshift];
      }
      eshift += nnodes[l]*nnodes[l+1] + nnodes[l+1];
    }

    std::vector<double> Gscale(nGtot), Gshift(nGtot);
    for (int i = 0; i < nGtot; i++){
      Gshift[i] = d.sfval_avg[i];
      Gscale[i] = 1.0/sqrt(d.sfval_cov[i] - Gshift[i]*Gshift[i]);
    }

    Model m;
    m.ann.reset(new ANN(nnodes, d.f_a, Wb, nGtot, &Gscale[0], &Gshift[0]));

    int elen = envtypes.size()/nenv;
    std::vector<int> lmap(elements.size());
    for (int i = 0; i < (int)elements.size(); i++) {
      lmap[i] = -1;
      for (int j = 0; j < nenv; j++){
        if (elements[i] == vc2s(envtypes,elen,j)){lmap[i] = j;break;}
      }
    }

    double Rc_r  = sfparam[0];
    double Rc_a  = sfparam[2];
    double Rc_max = (Rc_r > Rc_a) ? Rc_r : Rc_a;

    std::unique_ptr<SFB> sfb(new SFB(nenv, elements.size(), lmap,
                                     Rc_max,Rc_r,Rc_a,
                                     nGtot, nGr, nGa,
                                     version));

    // share the descriptor with an existing group if identical
    int g = -1;
    for (int k = 0; k < (int)sfbs.size(); k++)
      if (sfbs[k]->same_descriptor(*sfb)) { g = k; break; }
    if (g < 0) {
      g = (int)sfbs.size();
      sfbs.push_back(std::move(sfb));
      group_models.push_back(std::vector<int>());
      Gbuf.push_back(std::vector<double>(nGtot, 0.0));
      if (Rc_max > Rc_max_all) Rc_max_all = Rc_max;
    }
    m.group = g;
    group_models[g].push_back((int)models.size());

    m.Escale = 1.0/d.E_scale[0];
    m.Eshift = d.E_shift[0];

    m.Eatom = 0.0;
    std::string my_type = vc2s(d.atomtype,0,0);
    int nTypes = d.nTypes[0];
    int tlen = d.typeName.size()/nTypes;
    for (int i = 0; i < nTypes; i++){
      if (my_type == vc2s(d.typeName,tlen,i)){m.Eatom = d.E_atom[i];break;}
    }

    std::vector<double> G0(nGtot, 0.0);
    double E;
    m.ann->compute(&G0[0], E);
    m.Einf = m.Escale*E;

    Einf_sum    += m.Einf;
    Eoffset_sum += m.Eshift + m.Eatom;

    if ((int)dEdGbuf.size() < nGtot) { dEdGbuf.assign(nGtot, 0.0); dEdGacc.assign(nGtot, 0.0); }

    models.push_back(std::move(m));
  }

  public:

  AENETCC(){ set_empty(); }
  ~AENETCC(){}

  // file format of the potential parameter file
  enum { FMT_AUTO          = AENET_ASCII::FMT_AUTO,
         FMT_BINARY        = AENET_ASCII::FMT_BINARY,
         FMT_ASCII         = AENET_ASCII::FMT_ASCII,          // ascii, layout detected
         FMT_ASCII_PYTORCH = AENET_ASCII::FMT_ASCII_PYTORCH,  // aenet-PyTorch nnASCII2bin.f90
         FMT_ASCII_AENET   = AENET_ASCII::FMT_ASCII_AENET };  // aenet standard ASCII

  // Load the potentials of my_element from the files given by file_masks
  // (one model per mask; file name rule as for a single file_mask).
  //   file_format: FMT_AUTO      -> "binary"/"ascii" in the file name, else
  //                                 detected from the file contents
  //                FMT_BINARY / FMT_ASCII / FMT_ASCII_PYTORCH / FMT_ASCII_AENET
  //                              -> forced
  //   return  1: loaded,  0: none of the files exists,
  //          -1: read error or only a part of the files exists
  //   (file names, formats used and error message: get_file_name(m),
  //    get_format_name(m), get_message(); valid on rank 0)
  int load_files(int version, const std::vector<std::string> &file_masks, const std::string &my_element,
                 const std::vector<std::string> &elements, int me, MPI_Comm world, int file_format = FMT_AUTO){

    const int nm = (int)file_masks.size();
    std::vector<AENET_ASCII::NNData> data(nm > 0 ? nm : 1);

    int flag = 1;
    message.clear();
    file_names.assign(nm, std::string());
    formats_used.assign(nm, file_format);

    if (me == 0) {
      int nexist = 0;
      std::string missing;
      for (int m = 0; m < nm; m++) {
        file_names[m] = make_file_name(file_masks[m], my_element);
        if (IsFileExist(file_names[m])) nexist++;
        else missing += (missing.empty() ? "" : ", ") + file_names[m];
      }
      if (nm == 0 || nexist == 0) {
        flag = 0;
      } else if (nexist < nm) {
        flag = -1;
        message = "parameter file(s) not found: " + missing;
      } else {
        for (int m = 0; m < nm && flag == 1; m++) {
          int fmt = file_format;
          if (!read_file(file_names[m], fmt, data[m], message)) flag = -1;
          formats_used[m] = fmt;
        }
      }
    }

    MPI_Bcast(&flag, 1, MPI_INT, 0, world);
    if (flag != 1) {
      set_empty();
      return flag;
    }

    clear();
    for (int m = 0; m < nm; m++) {
      bcast_data(data[m], world);
      add_model(version, data[m], elements);
    }

    return 1;
  }

  // single parameter file (backward compatible)
  int load_file(int version, std::string file_mask, std::string my_element, std::vector<std::string> elements,
                int me, MPI_Comm world, int file_format = FMT_AUTO){
    return load_files(version, std::vector<std::string>(1, file_mask), my_element, elements, me, world, file_format);
  }

  const std::string &get_message() const {return message;}
  const std::string &get_file_name(int m = 0) const {
    static const std::string none;
    return (m >= 0 && m < (int)file_names.size()) ? file_names[m] : none;
  }
  const char *get_format_name(int m = 0) const {
    return AENET_ASCII::format_name((m >= 0 && m < (int)formats_used.size()) ? formats_used[m] : 0);
  }

  int    get_nmodels() const {return (int)models.size();}
  int    get_ngroups() const {return (int)group_models.size();}
  int    get_model_group(int m) const {return models[m].group;}
  const std::vector<int> &get_group_models(int g) const {return group_models[g];}

  // largest cutoff of all models
  double get_Rc_max(){return Rc_max_all > 0.0 ? Rc_max_all : sfbs[0]->get_Rc_max();}
  double get_Rc_r(int g = 0){return sfbs[g]->get_Rc_r();}
  double get_Rc_a(int g = 0){return sfbs[g]->get_Rc_a();}
  int    get_nG(int g = 0){return sfbs[g]->get_nG();}
  int    get_nGr(int g = 0){return sfbs[g]->get_nGr();}
  int    get_nGa(int g = 0){return sfbs[g]->get_nGa();}

  // sums over the models
  double get_Einf(){return Einf_sum;}
  double get_Eoffset(){return Eoffset_sum;}
  // individual models
  double get_Einf(int m){return models[m].Einf;}
  double get_Eoffset(int m){return models[m].Eshift + models[m].Eatom;}
  double get_Eshift(int m = 0){return models[m].Eshift;}
  double get_Eatom(int m = 0){return models[m].Eatom;}
  double get_Escale(int m = 0){return models[m].Escale;}

  SFB   *get_sfb(int g = 0){return sfbs[g].get();}
  const ANN *get_ann(int m = 0) const {return models[m].ann.get();}

  // ---------------------------------------------------------------------
  // sum of all models (used by pair_style aenet/cc):
  //   E += sum_m E_net,m,   f[3*j+i] -= sum_m dE_m/dx_j,i
  //   (f must be zeroed by the caller; no Jacobian is formed)
  // The descriptor is computed once per group and, as the force is linear
  // in dE/dG, the dE/dG of the models of a group are summed first so that
  // the force contraction runs once per group.
  // ---------------------------------------------------------------------
  void compute(int jnum, double *x, double *rsq, int *type, double &E, double *f){

    double *dEdG = &dEdGbuf[0];
    double *acc  = &dEdGacc[0];

    for (int g = 0; g < (int)sfbs.size(); g++) {
      const std::vector<int> &gm = group_models[g];
      if (gm.empty()) continue;
      SFB *sfb = sfbs[g].get();
      const int nG = sfb->get_nG();
      double *G = &Gbuf[g][0];

      sfb->prepare(jnum, x, rsq, type);
      sfb->descriptor(G);

      if (gm.size() == 1) {
        Model &md = models[gm[0]];
        double E0;
        md.ann->compute(G, E0, dEdG);
        E += md.Escale*E0;
        for (int n = 0; n < nG; n++) dEdG[n] *= md.Escale;
        sfb->force(dEdG, f);
      } else {
        for (int n = 0; n < nG; n++) acc[n] = 0.0;
        for (std::size_t k = 0; k < gm.size(); k++) {
          Model &md = models[gm[k]];
          double E0;
          md.ann->compute(G, E0, dEdG);
          E += md.Escale*E0;
          for (int n = 0; n < nG; n++) acc[n] += md.Escale*dEdG[n];
        }
        sfb->force(acc, f);
      }
    }

  }

  // sum of all models, energy only
  void compute(int jnum, double *x, double *rsq, int *type, double &E){

    for (int g = 0; g < (int)sfbs.size(); g++) {
      const std::vector<int> &gm = group_models[g];
      if (gm.empty()) continue;
      SFB *sfb = sfbs[g].get();
      double *G = &Gbuf[g][0];
      for (int n = 0; n < sfb->get_nG(); n++) G[n] = 0.0;
      sfb->compute(jnum, x, rsq, type, G);
      for (std::size_t k = 0; k < gm.size(); k++) {
        double E0;
        models[gm[k]].ann->compute(G, E0);
        E += models[gm[k]].Escale*E0;
      }
    }

  }

  // ---------------------------------------------------------------------
  // each model separately:
  //   E_each[m]            = E_net,m                    (overwritten)
  //   f_each[m*3*jnum + 3*j+i] = -dE_m/dx_j,i           (overwritten)
  // optionally also the sums (accumulated, as in compute()):
  //   *E_sum += sum_m E_net,m,   f_sum[3*j+i] += sum_m f_each[m][3*j+i]
  // The descriptor is still computed once per group.
  // ---------------------------------------------------------------------
  void compute_each(int jnum, double *x, double *rsq, int *type, double *E_each, double *f_each,
                    double *E_sum = nullptr, double *f_sum = nullptr){

    const int nm = (int)models.size();
    const std::size_t nf = 3*(std::size_t)(jnum > 0 ? jnum : 0);
    double *dEdG = &dEdGbuf[0];

    for (std::size_t k = 0; k < nf*nm; k++) f_each[k] = 0.0;

    for (int g = 0; g < (int)sfbs.size(); g++) {
      const std::vector<int> &gm = group_models[g];
      if (gm.empty()) continue;
      SFB *sfb = sfbs[g].get();
      const int nG = sfb->get_nG();
      double *G = &Gbuf[g][0];

      sfb->prepare(jnum, x, rsq, type);
      sfb->descriptor(G);

      for (std::size_t k = 0; k < gm.size(); k++) {
        const int m = gm[k];
        Model &md = models[m];
        double E0;
        md.ann->compute(G, E0, dEdG);
        E_each[m] = md.Escale*E0;
        for (int n = 0; n < nG; n++) dEdG[n] *= md.Escale;
        sfb->force(dEdG, &f_each[m*nf]);
      }
    }

    if (E_sum) for (int m = 0; m < nm; m++) *E_sum += E_each[m];
    if (f_sum) for (int m = 0; m < nm; m++) {
      const double *fm = &f_each[m*nf];
      for (std::size_t k = 0; k < nf; k++) f_sum[k] += fm[k];
    }

  }

  // each model separately, energy only: E_each[m] = E_net,m (overwritten)
  void compute_each_energy(int jnum, double *x, double *rsq, int *type, double *E_each, double *E_sum = nullptr){

    for (int g = 0; g < (int)sfbs.size(); g++) {
      const std::vector<int> &gm = group_models[g];
      if (gm.empty()) continue;
      SFB *sfb = sfbs[g].get();
      double *G = &Gbuf[g][0];
      for (int n = 0; n < sfb->get_nG(); n++) G[n] = 0.0;
      sfb->compute(jnum, x, rsq, type, G);
      for (std::size_t k = 0; k < gm.size(); k++) {
        const int m = gm[k];
        double E0;
        models[m].ann->compute(G, E0);
        E_each[m] = models[m].Escale*E0;
      }
    }
    if (E_sum) for (int m = 0; m < (int)models.size(); m++) *E_sum += E_each[m];

  }

  // ---------------------------------------------------------------------
  // backward compatible interfaces with the descriptor Gall and its
  // Jacobian dGdx of descriptor group 0 (accumulated; zero them before the
  // call).  E and f are summed over the models of group 0.  Meaningful when
  // all models share one descriptor (get_ngroups() == 1).
  // ---------------------------------------------------------------------
  void compute(int jnum, double *x, double *rsq, int *type, double &E, double *f, double *Gall, double *dGdx){

    //compute descriptor
    sfbs[0]->compute(jnum, x, rsq, type, Gall, dGdx);
    compute(jnum, E, f, Gall, dGdx);

  }

  void compute(int jnum, double &E, double *f, double *Gall, double *dGdx){

    const int nGtot = sfbs[0]->get_nG();
    double *dEdG = &dEdGbuf[0];
    double *acc  = &dEdGacc[0];
    for (int n = 0; n < nGtot; n++) acc[n] = 0.0;

    //ANN feedfoward & feedback
    const std::vector<int> &gm = group_models[0];
    for (std::size_t k = 0; k < gm.size(); k++) {
      Model &md = models[gm[k]];
      double E0;
      md.ann->compute(Gall, E0, dEdG);
      E += md.Escale*E0;
      for (int n = 0; n < nGtot; n++) acc[n] += md.Escale*dEdG[n];
    }

    for (int j = 0; j < jnum; j++){

      double *fj = &f[j*3];
      const double *dGdxj = &dGdx[(std::size_t)j*nGtot*3];

      for (int n = 0; n < nGtot; n++){
        const double d = acc[n];
        fj[0] -= d*dGdxj[n*3  ];
        fj[1] -= d*dGdxj[n*3+1];
        fj[2] -= d*dGdxj[n*3+2];
      }
    }

  }

};

#endif
