/* ----------------------------------------------------------------------
   KOKKOS (GPU / OpenMP) version of pair_style aenet/cc

   Algorithm (per chunk of local atoms):
     Neigh      : team per atom.  Compact neighbour list (angular neighbours
                  first), distances, unit vectors, cutoff functions, spins.
     Descriptor : team per atom.  Chebyshev radial + angular descriptor.
                  Angular part by the direct pair loop (balanced split of the
                  z(z-1)/2 pairs over the team) or by Cartesian moments
                  (shared-memory blocks of neighbours).
     Network    : thread per atom.  ANN forward and backward -> dE/dG,
                  Escale, Econnect, Eshifted.
     Force      : team per atom.  dE/dG contracted directly with the
                  descriptor derivatives (adjoint form, no Jacobian),
                  per-neighbour forces accumulated in team scratch memory.
     Tally      : thread per atom.  Forces to atoms, energy, virial.
------------------------------------------------------------------------- */

#include "pair_aenet_cc_kokkos.h"

#include "atom_kokkos.h"
#include "atom_masks.h"
#include "comm.h"
#include "error.h"
#include "force.h"
#include "kokkos.h"
#include "memory_kokkos.h"
#include "neigh_list_kokkos.h"
#include "neigh_request.h"
#include "neighbor.h"
#include "neighbor_kokkos.h"

#include <cmath>
#include <cstring>
#include <string>
#include <vector>

using namespace LAMMPS_NS;

namespace {

constexpr double AENETKK_PI = 3.14159265358979323846;

KOKKOS_INLINE_FUNCTION
void aenetkk_fc(int fctype, double r, double rc, double h, double &fc, double &dfc)
{
  if (r > rc) { fc = 0.0; dfc = 0.0; return; }
  if (fctype == 1) {
    const double x = r/rc;
    const double xh1 = pow(x, h-1.0);
    const double xh = xh1*x;
    fc  = 1.0 + h*xh*x - (h+1.0)*xh;
    dfc = h*(h+1.0)*(xh - xh1)/rc;
  } else if (fctype == 2) {
    const double x  = (r - rc)/h;
    const double x2 = x*x;
    const double ix = 1.0/(1.0 + x2);
    fc  = x2*ix;
    dfc = (2.0*x)*ix*ix/h;
  } else {
    const double x = AENETKK_PI*r/rc;
    fc  =  0.5*(cos(x) + 1.0);
    dfc = -0.5*sin(x)*(AENETKK_PI/rc);
  }
}

KOKKOS_INLINE_FUNCTION
void aenetkk_activation(int f_a, double x, double &y, double &dy)
{
  switch (f_a) {
  case 0: y = x; dy = 1.0; break;
  case 1: y = tanh(x); dy = 1.0 - y*y; break;
  case 2: y = 1.0/(1.0 + exp(-x)); dy = y*(1.0 - y); break;
  case 3: {
    const double a = 1.7159, b = 0.666666666666667;
    const double t = tanh(b*x);
    y = a*t; dy = a*(1.0 - t*t)*b; break;
  }
  case 4: {
    const double a = 1.7159, b = 0.666666666666667, c = 0.1;
    const double t = tanh(b*x);
    y = a*t + c*x; dy = a*(1.0 - t*t)*b + c; break;
  }
  case 5: {
    const double s = 1.0/(1.0 + exp(-x));
    y = x*s; dy = y + s*(1.0 - y); break;
  }
  case 6: {
    const double ex = exp(x), e2x = ex*ex;
    y = x*tanh(log(1.0 + ex));
    const double omega = 4.0*(x + 1.0) + 4.0*e2x + e2x*ex + ex*(4.0*x + 6.0);
    const double dl = 2.0*ex + e2x + 2.0;
    dy = ex*omega/(dl*dl); break;
  }
  case 7: {
    const double eps = 0.25/4.0;
    y = 0.5*(x + sqrt(x*x + 4.0*eps));
    const double ysq = y*y;
    dy = ysq/(ysq + eps); break;
  }
  default: y = 0.0; dy = 0.0;
  }
}

// S = sum c_n T_n(X), D = sum c_n dT_n/dX
KOKKOS_INLINE_FUNCTION
void aenetkk_cheb_dot(double X, int n, const double *c, double &S, double &D)
{
  S = c[0]; D = 0.0;
  if (n > 1) {
    double Tm2 = 1.0, Tm1 = X, U0 = 1.0, U1 = 2.0*X;
    S += c[1]*X; D += c[1];
    for (int k = 2; k < n; k++) {
      const double T = 2.0*X*Tm1 - Tm2;
      S += c[k]*T; D += c[k]*(k*U1);
      Tm2 = Tm1; Tm1 = T;
      const double Un = 2.0*X*U1 - U0; U0 = U1; U1 = Un;
    }
  }
}

KOKKOS_INLINE_FUNCTION
void aenetkk_cheb_dot2(double X, int n, const double *c, const double *d,
                       double &Sc, double &Dc, double &Sd, double &Dd)
{
  Sc = c[0]; Dc = 0.0; Sd = d[0]; Dd = 0.0;
  if (n > 1) {
    double Tm2 = 1.0, Tm1 = X, U0 = 1.0, U1 = 2.0*X;
    Sc += c[1]*X; Dc += c[1]; Sd += d[1]*X; Dd += d[1];
    for (int k = 2; k < n; k++) {
      const double T = 2.0*X*Tm1 - Tm2, dT = k*U1;
      Sc += c[k]*T; Dc += c[k]*dT;
      Sd += d[k]*T; Dd += d[k]*dT;
      Tm2 = Tm1; Tm1 = T;
      const double Un = 2.0*X*U1 - U0; U0 = U1; U1 = Un;
    }
  }
}

// number of multi-indices of degree < p (degree-major ordering)
KOKKOS_INLINE_FUNCTION int aenetkk_deg_first(int p) { return p*(p+1)*(p+2)/6; }

// partner k of j for the d-th pair of the balanced split of m(m-1)/2 pairs
//   every j has (m-1)/2 partners, plus one more if m is even and j < m/2
KOKKOS_INLINE_FUNCTION int aenetkk_npartner(int j, int m)
{
  return (m-1)/2 + ((m%2 == 0 && j < m/2) ? 1 : 0);
}

template<class DeviceType>
struct AENETKKFindMaxNeigh {
  typedef DeviceType device_type;
  NeighListKokkos<DeviceType> k_list;
  AENETKKFindMaxNeigh(NeighListKokkos<DeviceType>* nl): k_list(*nl) {}
  ~AENETKKFindMaxNeigh() {k_list.copymode = 1;}
  KOKKOS_INLINE_FUNCTION
  void operator() (const int& ii, int& maxneigh) const {
    const int i = k_list.d_ilist[ii];
    const int num_neighs = k_list.d_numneigh[i];
    if (maxneigh < num_neighs) maxneigh = num_neighs;
  }
};

// per-team scratch above this size goes to level 1 (global memory) scratch
#ifndef AENETKK_SCRATCH_L0_MAX
#define AENETKK_SCRATCH_L0_MAX (32*1024)
#endif

}  // namespace

/* ---------------------------------------------------------------------- */

template<class DeviceType>
PairAENETCCKokkos<DeviceType>::PairAENETCCKokkos(LAMMPS *lmp) : Pair_AENET_CC(lmp)
{
  respa_enable = 0;

  kokkosable = 1;
  atomKK = (AtomKokkos *) atom;
  execution_space = ExecutionSpaceFromDevice<DeviceType>::space;
  datamask_read = EMPTY_MASK;
  datamask_modify = EMPTY_MASK;

  // Fall back to the CPU implementation only for aenet/cc/kk/host in a GPU
  // build.  In a host-only KOKKOS build (OpenMP / Serial) the Kokkos kernels
  // are used.
  host_flag = (std::is_same<DeviceType,LMPHostType>::value &&
               !std::is_same<DeviceType,LMPDeviceType>::value) ? 1 : 0;
}

template<class DeviceType>
PairAENETCCKokkos<DeviceType>::~PairAENETCCKokkos()
{
  if (copymode) return;
  // with the CPU fallback (aenet/cc/kk/host in a GPU build) eatom/vatom are
  // plain arrays of Pair::ev_setup(), freed in ~Pair()
  if (!host_flag) {
    memoryKK->destroy_kokkos(k_eatom,eatom);
    memoryKK->destroy_kokkos(k_vatom,vatom);
  }
}

/* ----------------------------------------------------------------------
   KOKKOS specific keywords are removed, the rest goes to aenet/cc
------------------------------------------------------------------------- */

template<class DeviceType>
void PairAENETCCKokkos<DeviceType>::settings(int narg, char **arg)
{
  std::vector<char *> rest;
  chunksize_user = 4096;
  team_size_user = -1;
  angular_mode = 0;

  int iarg = 0;
  while (iarg < narg) {
    if (strcmp(arg[iarg],"chunksize") == 0) {
      if (iarg+1 >= narg) error->all(FLERR,"Illegal pair_style aenet/cc/kk command: chunksize");
      chunksize_user = utils::inumeric(FLERR,arg[iarg+1],false,lmp);
      if (chunksize_user <= 0) error->all(FLERR,"Illegal pair_style aenet/cc/kk chunksize");
      iarg += 2;
    } else if (strcmp(arg[iarg],"TeamSize") == 0) {
      if (iarg+1 >= narg) error->all(FLERR,"Illegal pair_style aenet/cc/kk command: TeamSize");
      team_size_user = utils::inumeric(FLERR,arg[iarg+1],false,lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg],"Angular") == 0) {
      if (iarg+1 >= narg) error->all(FLERR,"Illegal pair_style aenet/cc/kk command: Angular");
      std::string v = arg[iarg+1];
      if (v == "auto") angular_mode = 0;
      else if (v == "direct") angular_mode = 1;
      else if (v == "moment") angular_mode = 2;
      else error->all(FLERR,"Illegal pair_style aenet/cc/kk Angular: {} (auto, direct or moment)", v);
      iarg += 2;
    } else {
      rest.push_back(arg[iarg]);
      iarg += 1;
    }
  }

  Pair_AENET_CC::settings((int)rest.size(), rest.empty() ? nullptr : rest.data());

  // the CPU fallback (/kk/host) uses the same angular selection
  // (handled in copy_model for the device version)
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairAENETCCKokkos<DeviceType>::allocate()
{
  Pair_AENET_CC::allocate();
  int n = atom->ntypes + 1;
  MemKK::realloc_kokkos(d_map, "aenetcc:map", n);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairAENETCCKokkos<DeviceType>::coeff(int narg, char **arg)
{
  Pair_AENET_CC::coeff(narg,arg);

  auto h_map = Kokkos::create_mirror_view(d_map);
  for (int i = 1; i <= atom->ntypes; i++) h_map(i) = map[i];
  Kokkos::deep_copy(d_map,h_map);

  // CPU fallback: same angular evaluator as requested
  for (int e = 0; e < nelements; e++) {
    if (skip[e]) continue;
    if (angular_mode == 1) pot[e].get_sfb()->set_angular_eval_mode(SFB::ANG_DIRECT);
    else if (angular_mode == 2) pot[e].get_sfb()->set_angular_eval_mode(SFB::ANG_MOMENT);
    else pot[e].get_sfb()->set_angular_eval_mode(SFB::ANG_AUTO);
  }

  copy_model();
}

/* ----------------------------------------------------------------------
   copy the potential parameters to the device
------------------------------------------------------------------------- */

template<class DeviceType>
void PairAENETCCKokkos<DeviceType>::copy_model()
{
  nelem_kk = nelements;
  const int ne = (nelem_kk > 0) ? nelem_kk : 1;

  nGmax = nGrmax = nGamax = 1;
  Nmommax = 1; Wmax = 1;
  nodemax = 1; lmax_kk = 1; wbmax = 1; twmax = 1;
  any_moment = 0;

  nmodmax = 1;
  for (int e = 0; e < nelem_kk; e++) {
    if (skip[e]) continue;
    if (pot[e].get_ngroups() > 1)
      error->all(FLERR,"aenet/cc/kk: the parameter files of element {} use {} different descriptor setups; "
                 "aenet/cc/kk supports FileSet only if all models of an element share one descriptor "
                 "(use aenet/cc)", elements[e], pot[e].get_ngroups());
    nmodmax = MAX(nmodmax, pot[e].get_nmodels());
  }

  for (int e = 0; e < nelem_kk; e++) {
    if (skip[e]) continue;
    SFB *sfb = pot[e].get_sfb();
    nGmax  = MAX(nGmax,  sfb->get_nG());
    nGrmax = MAX(nGrmax, sfb->get_nGr());
    nGamax = MAX(nGamax, sfb->get_nGa());
    if (sfb->get_moment_ready()) {
      Nmommax = MAX(Nmommax, sfb->get_Nmom());
      Wmax = MAX(Wmax, sfb->get_Pmax()+1);
    }
    for (int m = 0; m < pot[e].get_nmodels(); m++) {
      const ANN *ann = pot[e].get_ann(m);
      const int L = ann->get_nlayers();
      lmax_kk = MAX(lmax_kk, L+1);
      int nodes = sfb->get_nG();
      for (int l = 0; l < L; l++) nodes += ann->get_nnodes()[l];
      nodemax = MAX(nodemax, nodes);
      wbmax = MAX(wbmax, (int)ann->get_Wb().size());
      twmax = MAX(twmax, (int)ann->get_TW().size());
    }

    if (sfb->get_nGr() > AENETKK_MAXCHEB || sfb->get_nGa() > AENETKK_MAXCHEB)
      error->all(FLERR,"aenet/cc/kk: number of Chebyshev terms {} / {} exceeds AENETKK_MAXCHEB = {}; "
                 "recompile with -DAENETKK_MAXCHEB=<n>", sfb->get_nGr(), sfb->get_nGa(), AENETKK_MAXCHEB);
  }

  MemKK::realloc_kokkos(d_elem,   "aenetcc:elem", ne);
  MemKK::realloc_kokkos(d_spin,   "aenetcc:spin", ne, ne);
  const int ns = ne*nmodmax;      // model slots
  MemKK::realloc_kokkos(d_mnlayers,"aenetcc:mnlayers", ns);
  MemKK::realloc_kokkos(d_mEscale, "aenetcc:mEscale", ns);
  MemKK::realloc_kokkos(d_nnodes, "aenetcc:nnodes", ns, lmax_kk);
  MemKK::realloc_kokkos(d_fa,     "aenetcc:fa", ns, lmax_kk);
  MemKK::realloc_kokkos(d_nodeoff,"aenetcc:nodeoff", ns, lmax_kk);
  MemKK::realloc_kokkos(d_woff,   "aenetcc:woff", ns, lmax_kk);
  MemKK::realloc_kokkos(d_twoff,  "aenetcc:twoff", ns, lmax_kk);
  MemKK::realloc_kokkos(d_Wb,     "aenetcc:Wb", ns, wbmax);
  MemKK::realloc_kokkos(d_TW,     "aenetcc:TW", ns, twmax);
  MemKK::realloc_kokkos(d_Gscale, "aenetcc:Gscale", ns, nGmax);
  MemKK::realloc_kokkos(d_Gshift, "aenetcc:Gshift", ns, nGmax);
  MemKK::realloc_kokkos(d_mx,     "aenetcc:mx", ne, Nmommax);
  MemKK::realloc_kokkos(d_my,     "aenetcc:my", ne, Nmommax);
  MemKK::realloc_kokkos(d_mz,     "aenetcc:mz", ne, Nmommax);
  MemKK::realloc_kokkos(d_mdeg,   "aenetcc:mdeg", ne, Nmommax);
  MemKK::realloc_kokkos(d_mcoeff, "aenetcc:mcoeff", ne, Nmommax);
  MemKK::realloc_kokkos(d_apc,    "aenetcc:apc", ne, Wmax*Wmax);
  MemKK::realloc_kokkos(d_Pn1,    "aenetcc:Pn1", ne, Wmax);

  auto h_elem = Kokkos::create_mirror_view(d_elem);
  auto h_spin = Kokkos::create_mirror_view(d_spin);
  auto h_mnlayers = Kokkos::create_mirror_view(d_mnlayers);
  auto h_mEscale = Kokkos::create_mirror_view(d_mEscale);
  auto h_nnodes = Kokkos::create_mirror_view(d_nnodes);
  auto h_fa = Kokkos::create_mirror_view(d_fa);
  auto h_nodeoff = Kokkos::create_mirror_view(d_nodeoff);
  auto h_woff = Kokkos::create_mirror_view(d_woff);
  auto h_twoff = Kokkos::create_mirror_view(d_twoff);
  auto h_Wb = Kokkos::create_mirror_view(d_Wb);
  auto h_TW = Kokkos::create_mirror_view(d_TW);
  auto h_Gscale = Kokkos::create_mirror_view(d_Gscale);
  auto h_Gshift = Kokkos::create_mirror_view(d_Gshift);
  auto h_mx = Kokkos::create_mirror_view(d_mx);
  auto h_my = Kokkos::create_mirror_view(d_my);
  auto h_mz = Kokkos::create_mirror_view(d_mz);
  auto h_mdeg = Kokkos::create_mirror_view(d_mdeg);
  auto h_mcoeff = Kokkos::create_mirror_view(d_mcoeff);
  auto h_apc = Kokkos::create_mirror_view(d_apc);
  auto h_Pn1 = Kokkos::create_mirror_view(d_Pn1);

  for (int e = 0; e < ne; e++) {
    AENETKK_Elem P;
    std::memset(&P, 0, sizeof(P));
    for (int t = 0; t < ne; t++) h_spin(e,t) = 0;

    if (e < nelem_kk && !skip[e]) {
      SFB *sfb = pot[e].get_sfb();

      P.active = 1;
      P.nGr = sfb->get_nGr();
      P.nGa = sfb->get_nGa();
      P.nG  = sfb->get_nG();
      P.multi = sfb->get_multi() ? 1 : 0;
      P.fct_r = sfb->get_fctype_r();
      P.fct_a = sfb->get_fctype_a();
      P.h_r = sfb->get_h_r();
      P.h_a = sfb->get_h_a();
      P.Rc_r = sfb->get_Rc_r();
      P.Rc_a = sfb->get_Rc_a();
      P.Rc_max_sq = sfb->get_Rc_max()*sfb->get_Rc_max();
      P.ang_a = sfb->get_ang_a();
      P.ang_b = sfb->get_ang_b();
      if (sfb->get_moment_ready()) {
        P.Pmax = sfb->get_Pmax();
        P.Nmom = sfb->get_Nmom();
        P.mom_threshold = sfb->get_moment_threshold();
      } else {
        P.Pmax = 0; P.Nmom = 0; P.mom_threshold = 1 << 30;
      }
      P.nmodels = pot[e].get_nmodels();
      P.mslot = e*nmodmax;
      P.Eoffset = pot[e].get_Eoffset();
      P.Einf = pot[e].get_Einf();

      for (int t = 0; t < nelem_kk; t++) h_spin(e,t) = sfb->get_spin_of(t);

      // networks (one slot per model)
      for (int m = 0; m < P.nmodels; m++) {
        const ANN *ann = pot[e].get_ann(m);
        const int k0 = P.mslot + m;
        const int L = ann->get_nlayers();
        h_mnlayers(k0) = L;
        h_mEscale(k0) = pot[e].get_Escale(m);
        h_nnodes(k0,0) = P.nG;
        h_nodeoff(k0,0) = 0;
        h_woff(k0,0) = 0; h_twoff(k0,0) = 0; h_fa(k0,0) = 0;
        int noff = P.nG, woff = 0, twoff = 0;
        for (int l = 1; l <= L; l++) {
          const int nin = h_nnodes(k0,l-1);
          const int nout = ann->get_nnodes()[l-1];
          h_nnodes(k0,l) = nout;
          h_fa(k0,l) = ann->get_activation()[l-1];
          h_nodeoff(k0,l) = noff;
          h_woff(k0,l) = woff;
          h_twoff(k0,l) = twoff;
          noff += nout;
          woff += (nin+1)*nout;
          twoff += nin*nout;
        }
        const std::vector<double> &Wb = ann->get_Wb();
        const std::vector<double> &TW = ann->get_TW();
        for (int k = 0; k < (int)Wb.size(); k++) h_Wb(k0,k) = Wb[k];
        for (int k = 0; k < (int)TW.size(); k++) h_TW(k0,k) = TW[k];
        for (int n = 0; n < P.nG; n++) {
          h_Gscale(k0,n) = ann->get_Gscale()[n];
          h_Gshift(k0,n) = ann->get_Gshift()[n];
        }
      }

      // moment basis
      if (P.Nmom > 0) {
        const int W = P.Pmax + 1;
        for (int m = 0; m < P.Nmom; m++) {
          h_mx(e,m) = sfb->get_mx()[m];
          h_my(e,m) = sfb->get_my()[m];
          h_mz(e,m) = sfb->get_mz()[m];
          h_mdeg(e,m) = sfb->get_mdeg()[m];
          h_mcoeff(e,m) = sfb->get_mcoeff()[m];
        }
        for (int k = 0; k < W*W; k++) h_apc(e,k) = sfb->get_apc()[k];
        for (int n = 0; n < W; n++) h_Pn1(e,n) = sfb->get_Pn1()[n];
        if (angular_mode != 1) any_moment = 1;
      }
    }
    h_elem(e) = P;
  }

  Kokkos::deep_copy(d_elem, h_elem);
  Kokkos::deep_copy(d_spin, h_spin);
  Kokkos::deep_copy(d_mnlayers, h_mnlayers);
  Kokkos::deep_copy(d_mEscale, h_mEscale);
  Kokkos::deep_copy(d_nnodes, h_nnodes);
  Kokkos::deep_copy(d_fa, h_fa);
  Kokkos::deep_copy(d_nodeoff, h_nodeoff);
  Kokkos::deep_copy(d_woff, h_woff);
  Kokkos::deep_copy(d_twoff, h_twoff);
  Kokkos::deep_copy(d_Wb, h_Wb);
  Kokkos::deep_copy(d_TW, h_TW);
  Kokkos::deep_copy(d_Gscale, h_Gscale);
  Kokkos::deep_copy(d_Gshift, h_Gshift);
  Kokkos::deep_copy(d_mx, h_mx);
  Kokkos::deep_copy(d_my, h_my);
  Kokkos::deep_copy(d_mz, h_mz);
  Kokkos::deep_copy(d_mdeg, h_mdeg);
  Kokkos::deep_copy(d_mcoeff, h_mcoeff);
  Kokkos::deep_copy(d_apc, h_apc);
  Kokkos::deep_copy(d_Pn1, h_Pn1);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairAENETCCKokkos<DeviceType>::init_style()
{
  if (host_flag) {
    if (lmp->kokkos->nthreads > 1)
      error->all(FLERR,"Pair style aenet/cc/kk/host can only run on a single CPU thread");
    Pair_AENET_CC::init_style();
    return;
  }

  if (atom->tag_enable == 0) error->all(FLERR,"Pair style aenet/cc/kk requires atom IDs");
  if (force->newton_pair == 0) error->all(FLERR,"Pair style aenet/cc/kk requires newton pair on");

  neighflag = lmp->kokkos->neighflag;

  auto request = neighbor->add_request(this, NeighConst::REQ_FULL);
  request->set_kokkos_host(std::is_same<DeviceType,LMPHostType>::value &&
                           !std::is_same<DeviceType,LMPDeviceType>::value);
  request->set_kokkos_device(std::is_same<DeviceType,LMPDeviceType>::value);
  if (neighflag == FULL)
    error->all(FLERR,"Must use half neighbor list style (package kokkos neigh half) with pair aenet/cc/kk");

  // Econnect / Eshifted
  eshifted_kk = Eshifted_on ? 1 : 0;
  eshifted_val = Eshifted;
  econnect_kk = Econnect_on ? 1 : 0;
  if (econnect_kk) {
    ec_ialpha = EW_Function->get_ialpha();
    ec_Rin = EW_Function->get_Rinner();
    ec_Rout = EW_Function->get_Router();
  }
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
double PairAENETCCKokkos<DeviceType>::init_one(int i, int j)
{
  return Pair_AENET_CC::init_one(i,j);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairAENETCCKokkos<DeviceType>::grow(int natom, int mneigh)
{
  if ((int)d_ncount.extent(0) < natom) {
    MemKK::realloc_kokkos(d_ncount, "aenetcc:ncount", natom);
    MemKK::realloc_kokkos(d_nang,   "aenetcc:nang", natom);
    MemKK::realloc_kokkos(d_usemom, "aenetcc:usemom", natom);
    MemKK::realloc_kokkos(d_G,      "aenetcc:G", natom, nGmax);
    MemKK::realloc_kokkos(d_dEdG,   "aenetcc:dEdG", natom, nGmax);
    MemKK::realloc_kokkos(d_act,    "aenetcc:act", natom, nodemax);
    MemKK::realloc_kokkos(d_sig,    "aenetcc:sig", natom, nodemax);
    MemKK::realloc_kokkos(d_E,      "aenetcc:E", natom);
    MemKK::realloc_kokkos(d_ec,     "aenetcc:ec", natom, 2);
    if (any_moment) {
      MemKK::realloc_kokkos(d_M0, "aenetcc:M0", natom, Nmommax);
      MemKK::realloc_kokkos(d_M1, "aenetcc:M1", natom, Nmommax);
    } else {
      MemKK::realloc_kokkos(d_M0, "aenetcc:M0", 1, 1);
      MemKK::realloc_kokkos(d_M1, "aenetcc:M1", 1, 1);
    }
  }

  if (((int)d_nbr.extent(0) < natom) || ((int)d_nbr.extent(1) < mneigh)) {
    MemKK::realloc_kokkos(d_nbr,  "aenetcc:nbr", natom, mneigh);
    MemKK::realloc_kokkos(d_s,    "aenetcc:s", natom, mneigh);
    MemKK::realloc_kokkos(d_r,    "aenetcc:r", natom, mneigh);
    MemKK::realloc_kokkos(d_rinv, "aenetcc:rinv", natom, mneigh);
    MemKK::realloc_kokkos(d_fcr,  "aenetcc:fcr", natom, mneigh);
    MemKK::realloc_kokkos(d_dfcr, "aenetcc:dfcr", natom, mneigh);
    MemKK::realloc_kokkos(d_fca,  "aenetcc:fca", natom, mneigh);
    MemKK::realloc_kokkos(d_dfca, "aenetcc:dfca", natom, mneigh);
    MemKK::realloc_kokkos(d_del,  "aenetcc:del", natom, mneigh);
    MemKK::realloc_kokkos(d_u,    "aenetcc:u", natom, mneigh);
    MemKK::realloc_kokkos(d_fij,  "aenetcc:fij", natom, mneigh);
  }
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
int PairAENETCCKokkos<DeviceType>::scratch_desc_bytes() const
{
  int nd = nGmax;
  if (any_moment) nd += 2*Nmommax + AENETKK_MOMBLOCK*3*Wmax + 2*AENETKK_MOMBLOCK + 2*Wmax + 2;
  return nd*(int)sizeof(double) + 64;
}

template<class DeviceType>
int PairAENETCCKokkos<DeviceType>::scratch_force_bytes() const
{
  int nd = nGmax + 3*maxneigh;
  if (any_moment) nd += 2*Nmommax + 2*Wmax;
  return nd*(int)sizeof(double) + 64;
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
void PairAENETCCKokkos<DeviceType>::compute(int eflag_in, int vflag_in)
{
  if (host_flag) {
    atomKK->sync(Host,X_MASK|TYPE_MASK);
    Pair_AENET_CC::compute(eflag_in,vflag_in);
    atomKK->modified(Host,F_MASK);
    return;
  }

  eflag = eflag_in;
  vflag = vflag_in;

  if (neighflag == FULL) no_virial_fdotr_compute = 1;

  ev_init(eflag,vflag,0);

  if (eflag_atom) {
    memoryKK->destroy_kokkos(k_eatom,eatom);
    memoryKK->create_kokkos(k_eatom,eatom,maxeatom,"pair:eatom");
    d_eatom = k_eatom.view<DeviceType>();
  }
  if (vflag_atom) {
    memoryKK->destroy_kokkos(k_vatom,vatom);
    memoryKK->create_kokkos(k_vatom,vatom,maxvatom,"pair:vatom");
    d_vatom = k_vatom.view<DeviceType>();
  }

  copymode = 1;

  atomKK->sync(execution_space,X_MASK|F_MASK|TYPE_MASK);
  x = atomKK->k_x.view<DeviceType>();
  f = atomKK->k_f.view<DeviceType>();
  type = atomKK->k_type.view<DeviceType>();

  NeighListKokkos<DeviceType>* k_list = static_cast<NeighListKokkos<DeviceType>*>(list);
  d_numneigh = k_list->d_numneigh;
  d_neighbors = k_list->d_neighbors;
  d_ilist = k_list->d_ilist;
  inum = list->inum;

  need_dup = lmp->kokkos->need_dup<DeviceType>();
  if (need_dup) {
    dup_f     = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterDuplicated>(f);
    dup_vatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterDuplicated>(d_vatom);
  } else {
    ndup_f     = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterNonDuplicated>(f);
    ndup_vatom = Kokkos::Experimental::create_scatter_view<Kokkos::Experimental::ScatterSum, Kokkos::Experimental::ScatterNonDuplicated>(d_vatom);
  }

  maxneigh = 0;
  if (inum > 0)
    Kokkos::parallel_reduce("aenetcc::find_maxneigh", inum, AENETKKFindMaxNeigh<DeviceType>(k_list), Kokkos::Max<int>(maxneigh));
  if (maxneigh < 1) maxneigh = 1;

  // team size: 1 thread per team on the host, a warp-multiple on GPUs
  int team_size = 1;
  if (ExecutionSpaceFromDevice<DeviceType>::space == Device)
    team_size = (team_size_user > 0) ? team_size_user : 64;

  chunk_size = MIN(chunksize_user, inum);
  if (chunk_size < 1) chunk_size = 1;
  chunk_offset = 0;

  grow(chunk_size, maxneigh);

  const int neigh_bytes = maxneigh*(int)sizeof(int) + 64;
  const int desc_bytes  = scratch_desc_bytes();
  const int force_bytes = scratch_force_bytes();
  const int lvl_neigh = (neigh_bytes <= AENETKK_SCRATCH_L0_MAX) ? 0 : 1;
  const int lvl_desc  = (desc_bytes  <= AENETKK_SCRATCH_L0_MAX) ? 0 : 1;
  const int lvl_force = (force_bytes <= AENETKK_SCRATCH_L0_MAX) ? 0 : 1;
  scratch_level_neigh = lvl_neigh;
  scratch_level_desc  = lvl_desc;
  scratch_level_force = lvl_force;
  scratch_desc_bytes_dev  = desc_bytes;
  scratch_force_bytes_dev = force_bytes;

  EV_FLOAT ev;

  while (chunk_offset < inum) {

    if (chunk_size > inum - chunk_offset) chunk_size = inum - chunk_offset;

    EV_FLOAT ev_tmp;

    {
      typename Kokkos::TeamPolicy<DeviceType, TagAENETNeigh> policy(chunk_size, team_size, 1);
      policy = policy.set_scratch_size(lvl_neigh, Kokkos::PerTeam(neigh_bytes));
      Kokkos::parallel_for("aenetcc::Neigh", policy, *this);
    }
    {
      typename Kokkos::TeamPolicy<DeviceType, TagAENETDescriptor> policy(chunk_size, team_size, 1);
      policy = policy.set_scratch_size(lvl_desc, Kokkos::PerTeam(desc_bytes));
      Kokkos::parallel_for("aenetcc::Descriptor", policy, *this);
    }
    {
      typename Kokkos::RangePolicy<DeviceType, TagAENETNetwork> policy(0, chunk_size);
      Kokkos::parallel_for("aenetcc::Network", policy, *this);
    }
    {
      typename Kokkos::TeamPolicy<DeviceType, TagAENETForce> policy(chunk_size, team_size, 1);
      policy = policy.set_scratch_size(lvl_force, Kokkos::PerTeam(force_bytes));
      Kokkos::parallel_for("aenetcc::Force", policy, *this);
    }
    {
      if (evflag) {
        if (neighflag == HALF) {
          typename Kokkos::RangePolicy<DeviceType,TagAENETTally<HALF,1> > policy(0,chunk_size);
          Kokkos::parallel_reduce("aenetcc::Tally", policy, *this, ev_tmp);
        } else {
          typename Kokkos::RangePolicy<DeviceType,TagAENETTally<HALFTHREAD,1> > policy(0,chunk_size);
          Kokkos::parallel_reduce("aenetcc::Tally", policy, *this, ev_tmp);
        }
      } else {
        if (neighflag == HALF) {
          typename Kokkos::RangePolicy<DeviceType,TagAENETTally<HALF,0> > policy(0,chunk_size);
          Kokkos::parallel_for("aenetcc::Tally", policy, *this);
        } else {
          typename Kokkos::RangePolicy<DeviceType,TagAENETTally<HALFTHREAD,0> > policy(0,chunk_size);
          Kokkos::parallel_for("aenetcc::Tally", policy, *this);
        }
      }
    }

    ev += ev_tmp;
    chunk_offset += chunk_size;
  }

  if (need_dup)
    Kokkos::Experimental::contribute(f, dup_f);

  if (eflag_global) eng_vdwl += ev.evdwl;
  if (vflag_global) {
    virial[0] += ev.v[0];
    virial[1] += ev.v[1];
    virial[2] += ev.v[2];
    virial[3] += ev.v[3];
    virial[4] += ev.v[4];
    virial[5] += ev.v[5];
  }

  if (vflag_fdotr) pair_virial_fdotr_compute(this);

  if (eflag_atom) {
    k_eatom.template modify<DeviceType>();
    k_eatom.sync_host();
  }

  if (vflag_atom) {
    if (need_dup)
      Kokkos::Experimental::contribute(d_vatom, dup_vatom);
    k_vatom.template modify<DeviceType>();
    k_vatom.sync_host();
  }

  atomKK->modified(execution_space,F_MASK);

  copymode = 0;

  if (need_dup) {
    dup_f     = decltype(dup_f)();
    dup_vatom = decltype(dup_vatom)();
  }
}

/* ----------------------------------------------------------------------
   Neigh: compact neighbour list, angular neighbours first
------------------------------------------------------------------------- */

template<class DeviceType>
KOKKOS_INLINE_FUNCTION
void PairAENETCCKokkos<DeviceType>::operator() (TagAENETNeigh, const team_neigh &team) const
{
  const int ii = team.league_rank();
  const int i = d_ilist[ii + chunk_offset];
  const int e = d_map(type(i));

  int *inside = (int *) team.team_scratch(scratch_level_neigh).get_shmem(maxneigh*sizeof(int));

  if (e < 0 || !d_elem(e).active) {
    Kokkos::single(Kokkos::PerTeam(team), [&]() {
      d_ncount(ii) = 0; d_nang(ii) = 0; d_usemom(ii) = 0;
    });
    return;
  }

  const AENETKK_Elem P = d_elem(e);
  const double xtmp = x(i,0);
  const double ytmp = x(i,1);
  const double ztmp = x(i,2);
  const int jnum = d_numneigh[i];

  int nang = 0, nrad = 0;
  Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team,jnum), [&] (const int jj, int &ca) {
    int j = d_neighbors(i,jj);
    j &= NEIGHMASK;
    const double dx = x(j,0) - xtmp;
    const double dy = x(j,1) - ytmp;
    const double dz = x(j,2) - ztmp;
    const double rsq = dx*dx + dy*dy + dz*dz;
    int flag = 0;
    if (rsq <= P.Rc_max_sq) flag = (sqrt(rsq) <= P.Rc_a) ? 1 : 2;
    inside[jj] = flag;
    if (flag == 1) ca++;
  }, nang);
  team.team_barrier();
  Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team,jnum), [&] (const int jj, int &cr) {
    if (inside[jj] == 2) cr++;
  }, nrad);

  for (int pass = 1; pass <= 2; pass++) {
    const int base = (pass == 1) ? 0 : nang;
    Kokkos::parallel_scan(Kokkos::TeamThreadRange(team,jnum), [&] (const int jj, int &offset, bool final) {
      if (inside[jj] != pass) return;
      if (final) {
        const int idx = base + offset;
        int j = d_neighbors(i,jj);
        j &= NEIGHMASK;
        const double dx = x(j,0) - xtmp;
        const double dy = x(j,1) - ytmp;
        const double dz = x(j,2) - ztmp;
        const double r = sqrt(dx*dx + dy*dy + dz*dz);
        const double rinv = 1.0/r;
        d_nbr(ii,idx) = j;
        d_del(ii,idx,0) = dx; d_del(ii,idx,1) = dy; d_del(ii,idx,2) = dz;
        d_u(ii,idx,0) = dx*rinv; d_u(ii,idx,1) = dy*rinv; d_u(ii,idx,2) = dz*rinv;
        d_r(ii,idx) = r;
        d_rinv(ii,idx) = rinv;
        double fc, dfc;
        if (r <= P.Rc_r) { aenetkk_fc(P.fct_r, r, P.Rc_r, P.h_r, fc, dfc); }
        else { fc = 0.0; dfc = 0.0; }
        d_fcr(ii,idx) = fc; d_dfcr(ii,idx) = dfc;
        if (pass == 1) { aenetkk_fc(P.fct_a, r, P.Rc_a, P.h_a, fc, dfc); }
        else { fc = 0.0; dfc = 0.0; }
        d_fca(ii,idx) = fc; d_dfca(ii,idx) = dfc;
        const int ej = d_map(type(j));
        d_s(ii,idx) = (P.multi && ej >= 0) ? d_spin(e,ej) : 0;
      }
      offset++;
    });
  }

  Kokkos::single(Kokkos::PerTeam(team), [&]() {
    d_ncount(ii) = nang + nrad;
    d_nang(ii) = nang;
    int um = 0;
    if (P.Nmom > 0) {
      if (angular_mode == 2) um = 1;
      else if (angular_mode == 0) um = (nang >= P.mom_threshold) ? 1 : 0;
    }
    d_usemom(ii) = um;
  });
}

/* ----------------------------------------------------------------------
   Descriptor
------------------------------------------------------------------------- */

template<class DeviceType>
KOKKOS_INLINE_FUNCTION
void PairAENETCCKokkos<DeviceType>::operator() (TagAENETDescriptor, const team_desc &team) const
{
  const int ii = team.league_rank();
  const int i = d_ilist[ii + chunk_offset];
  const int e = d_map(type(i));

  double *buf = (double *) team.team_scratch(scratch_level_desc).get_shmem(scratch_desc_bytes_dev);

  if (e < 0) return;
  const AENETKK_Elem P = d_elem(e);
  if (!P.active) return;

  const int ncount = d_ncount(ii);
  const int nang = d_nang(ii);
  const int usemom = d_usemom(ii);
  const int nGr = P.nGr, nGa = P.nGa, nG = P.nG;
  const int multi = P.multi;
  const int tr = team.team_rank(), ts = team.team_size();

  double *G = buf;

  for (int n = tr; n < nG; n += ts) G[n] = 0.0;
  team.team_barrier();

  // ---- radial ----
  {
    double g[AENETKK_MAXCHEB], gs[AENETKK_MAXCHEB];
    for (int n = 0; n < nGr; n++) { g[n] = 0.0; gs[n] = 0.0; }
    int mine = 0, mines = 0;
    const double DX = 2.0/P.Rc_r;
    for (int jj = tr; jj < ncount; jj += ts) {
      const double r = d_r(ii,jj);
      if (r > P.Rc_r) continue;
      const double fc = d_fcr(ii,jj);
      const int s = d_s(ii,jj);
      const double X = DX*r - 1.0;
      double Tm2 = 1.0, Tm1 = X;
      g[0] += fc;
      if (nGr > 1) g[1] += fc*X;
      if (s != 0) {
        const double sfc = s*fc;
        gs[0] += sfc;
        if (nGr > 1) gs[1] += sfc*X;
        for (int n = 2; n < nGr; n++) {
          const double T = 2.0*X*Tm1 - Tm2;
          g[n] += fc*T; gs[n] += sfc*T;
          Tm2 = Tm1; Tm1 = T;
        }
        mines = 1;
      } else {
        for (int n = 2; n < nGr; n++) {
          const double T = 2.0*X*Tm1 - Tm2;
          g[n] += fc*T;
          Tm2 = Tm1; Tm1 = T;
        }
      }
      mine = 1;
    }
    if (mine) for (int n = 0; n < nGr; n++) Kokkos::atomic_add(&G[n], g[n]);
    if (multi && mines) for (int n = 0; n < nGr; n++) Kokkos::atomic_add(&G[nGr+nGa+n], gs[n]);
  }

  // ---- angular ----
  if (!usemom) {

    double g[AENETKK_MAXCHEB], gs[AENETKK_MAXCHEB];
    for (int n = 0; n < nGa; n++) { g[n] = 0.0; gs[n] = 0.0; }
    int mine = 0, mines = 0;
    const int m = nang;
    for (int jj = tr; jj < m; jj += ts) {
      const double ujx = d_u(ii,jj,0), ujy = d_u(ii,jj,1), ujz = d_u(ii,jj,2);
      const double fcj = d_fca(ii,jj);
      const int sj = d_s(ii,jj);
      const int np = aenetkk_npartner(jj, m);
      for (int d = 1; d <= np; d++) {
        int k = jj + d; if (k >= m) k -= m;
        const double cosjk = ujx*d_u(ii,k,0) + ujy*d_u(ii,k,1) + ujz*d_u(ii,k,2);
        const double X = P.ang_a*cosjk + P.ang_b;
        const double fcjk = fcj*d_fca(ii,k);
        const int sjk = sj*d_s(ii,k);
        double Tm2 = 1.0, Tm1 = X;
        g[0] += fcjk;
        if (nGa > 1) g[1] += fcjk*X;
        if (sjk != 0) {
          const double sf = sjk*fcjk;
          gs[0] += sf;
          if (nGa > 1) gs[1] += sf*X;
          for (int n = 2; n < nGa; n++) {
            const double T = 2.0*X*Tm1 - Tm2;
            g[n] += fcjk*T; gs[n] += sf*T;
            Tm2 = Tm1; Tm1 = T;
          }
          mines = 1;
        } else {
          for (int n = 2; n < nGa; n++) {
            const double T = 2.0*X*Tm1 - Tm2;
            g[n] += fcjk*T;
            Tm2 = Tm1; Tm1 = T;
          }
        }
        mine = 1;
      }
    }
    if (mine) for (int n = 0; n < nGa; n++) Kokkos::atomic_add(&G[nGr+n], g[n]);
    if (multi && mines) for (int n = 0; n < nGa; n++) Kokkos::atomic_add(&G[2*nGr+nGa+n], gs[n]);

  } else {

    const int W = P.Pmax + 1;
    const int Nmom = P.Nmom;
    double *M0 = buf + nGmax;
    double *M1 = M0 + Nmommax;
    double *pw = M1 + Nmommax;                     // [AENETKK_MOMBLOCK][3][Wmax]
    double *hb = pw + AENETKK_MOMBLOCK*3*Wmax;
    double *sb = hb + AENETKK_MOMBLOCK;
    double *B0 = sb + AENETKK_MOMBLOCK;
    double *B1 = B0 + Wmax;

    for (int q = tr; q < Nmom; q += ts) { M0[q] = 0.0; M1[q] = 0.0; }
    team.team_barrier();

    for (int jb = 0; jb < nang; jb += AENETKK_MOMBLOCK) {
      const int nb = (nang - jb < AENETKK_MOMBLOCK) ? nang - jb : AENETKK_MOMBLOCK;
      for (int t = tr; t < nb; t += ts) {
        const int jj = jb + t;
        double *p = pw + t*3*Wmax;
        for (int c = 0; c < 3; c++) {
          const double uc = d_u(ii,jj,c);
          double *pc = p + c*Wmax;
          pc[0] = 1.0;
          for (int q = 1; q < W; q++) pc[q] = pc[q-1]*uc;
        }
        hb[t] = d_fca(ii,jj);
        sb[t] = (double) d_s(ii,jj);
      }
      team.team_barrier();
      for (int q = tr; q < Nmom; q += ts) {
        const int a = d_mx(e,q), b = d_my(e,q), c = d_mz(e,q);
        double a0 = 0.0, a1 = 0.0;
        for (int t = 0; t < nb; t++) {
          const double *p = pw + t*3*Wmax;
          const double hm = hb[t]*p[a]*p[Wmax+b]*p[2*Wmax+c];
          a0 += hm;
          a1 += sb[t]*hm;
        }
        M0[q] += a0;
        M1[q] += a1;
      }
      team.team_barrier();
    }

    double D0 = 0.0, D1 = 0.0;
    Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team,nang), [&] (const int jj, double &s0) {
      const double h = d_fca(ii,jj);
      s0 += h*h;
    }, D0);
    if (multi) {
      Kokkos::parallel_reduce(Kokkos::TeamThreadRange(team,nang), [&] (const int jj, double &s1) {
        const double h = d_s(ii,jj)*d_fca(ii,jj);
        s1 += h*h;
      }, D1);
    }

    for (int p = tr; p < W; p += ts) {
      double b0 = 0.0, b1 = 0.0;
      const int q0 = aenetkk_deg_first(p), q1 = aenetkk_deg_first(p+1);
      for (int q = q0; q < q1; q++) {
        const double c = d_mcoeff(e,q);
        b0 += c*M0[q]*M0[q];
        b1 += c*M1[q]*M1[q];
      }
      B0[p] = b0; B1[p] = b1;
    }
    for (int q = tr; q < Nmom; q += ts) { d_M0(ii,q) = M0[q]; d_M1(ii,q) = M1[q]; }
    team.team_barrier();

    for (int n = tr; n < W; n += ts) {
      double s0 = 0.0, s1 = 0.0;
      for (int p = 0; p <= n; p++) { const double a = d_apc(e,n*W+p); s0 += a*B0[p]; s1 += a*B1[p]; }
      G[nGr+n] += 0.5*(s0 - d_Pn1(e,n)*D0);
      if (multi) G[2*nGr+nGa+n] += 0.5*(s1 - d_Pn1(e,n)*D1);
    }
  }

  team.team_barrier();
  for (int n = tr; n < nG; n += ts) d_G(ii,n) = G[n];
}

/* ----------------------------------------------------------------------
   Network: ANN forward / backward, one thread per atom
------------------------------------------------------------------------- */

template<class DeviceType>
KOKKOS_INLINE_FUNCTION
void PairAENETCCKokkos<DeviceType>::operator() (TagAENETNetwork, const int &ii) const
{
  const int i = d_ilist[ii + chunk_offset];
  const int e = d_map(type(i));
  if (e < 0 || !d_elem(e).active) { d_E(ii) = 0.0; return; }
  const AENETKK_Elem P = d_elem(e);
  const int nG = P.nG;

  for (int n = 0; n < nG; n++) d_dEdG(ii,n) = 0.0;
  double E = 0.0;

  // sum over the models of this element (all share the descriptor d_G)
  for (int m = 0; m < P.nmodels; m++) {
    const int s = P.mslot + m;
    const int L = d_mnlayers(s);
    const double Esc = d_mEscale(s);

    // scaled input
    for (int n = 0; n < nG; n++) d_act(ii,n) = d_Gscale(s,n)*(d_G(ii,n) - d_Gshift(s,n));

    // forward
    for (int l = 1; l <= L; l++) {
      const int nin = d_nnodes(s,l-1), nout = d_nnodes(s,l);
      const int oin = d_nodeoff(s,l-1), oout = d_nodeoff(s,l);
      const int w0 = d_woff(s,l), fa = d_fa(s,l);
      for (int o = 0; o < nout; o++) {
        const int w = w0 + o*(nin+1);
        double z = d_Wb(s,w);
        for (int k = 0; k < nin; k++) z += d_Wb(s,w+1+k)*d_act(ii,oin+k);
        double y, dy;
        aenetkk_activation(fa, z, y, dy);
        d_act(ii,oout+o) = y;
        d_sig(ii,oout+o) = dy;
      }
    }

    const int oL = d_nodeoff(s,L);
    E += Esc*d_act(ii,oL);

    // backward: delta stored in d_act
    for (int o = 0; o < d_nnodes(s,L); o++) d_act(ii,oL+o) = d_sig(ii,oL+o);
    for (int l = L; l >= 2; l--) {
      const int nin = d_nnodes(s,l-1), nout = d_nnodes(s,l);
      const int oin = d_nodeoff(s,l-1), oout = d_nodeoff(s,l);
      const int tw0 = d_twoff(s,l);
      for (int k = 0; k < nin; k++) {
        double sum = 0.0;
        for (int o = 0; o < nout; o++) sum += d_TW(s,tw0 + k*nout + o)*d_act(ii,oout+o);
        d_act(ii,oin+k) = sum*d_sig(ii,oin+k);
      }
    }

    // dE/dG of this model
    const int n1 = d_nnodes(s,1), o1 = d_nodeoff(s,1), tw1 = d_twoff(s,1);
    for (int n = 0; n < nG; n++) {
      double sum = 0.0;
      for (int o = 0; o < n1; o++) sum += d_TW(s,tw1 + n*n1 + o)*d_act(ii,o1+o);
      d_dEdG(ii,n) += Esc*d_Gscale(s,n)*sum;
    }
  }

  // Econnect (on the sum)
  d_ec(ii,0) = 0.0; d_ec(ii,1) = 0.0;
  const int ncount = d_ncount(ii);
  if (econnect_kk && ncount > 0) {
    double sRn = 0.0, sRd = 0.0;
    for (int jj = 0; jj < ncount; jj++) {
      const double r = d_r(ii,jj);
      const double Rn = exp(-r*ec_ialpha);
      sRn += Rn; sRd += r*Rn;
    }
    const double U = sRd/sRn;
    double W, dW;
    if (U > ec_Rout) { W = 1.0; dW = 0.0; }
    else if (U < ec_Rin) { W = 0.0; dW = 0.0; }
    else {
      const double rr = ec_Rout - ec_Rin;
      const double u = (U - ec_Rin)/rr, u2 = u*u, u3 = u2*u;
      W  = u3*(6.0*u2 - 15.0*u + 10.0);
      dW = u2*(u2 - 2.0*u + 1.0)*30.0/rr;
    }
    const double Ea = E - P.Einf;
    E = W*Ea + P.Einf;
    for (int n = 0; n < nG; n++) d_dEdG(ii,n) *= W;
    d_ec(ii,0) = dW*(1.0/sRn)*Ea;
    d_ec(ii,1) = dW*sRd*(-1.0/(sRn*sRn))*Ea;
  }

  d_E(ii) = eshifted_kk ? (E - P.Einf + eshifted_val) : (E + P.Eoffset);
}

/* ----------------------------------------------------------------------
   Force: f_ij = -dE_i/dx_j by contraction with dE/dG
------------------------------------------------------------------------- */

template<class DeviceType>
KOKKOS_INLINE_FUNCTION
void PairAENETCCKokkos<DeviceType>::operator() (TagAENETForce, const team_force &team) const
{
  const int ii = team.league_rank();
  const int i = d_ilist[ii + chunk_offset];
  const int e = d_map(type(i));

  double *buf = (double *) team.team_scratch(scratch_level_force).get_shmem(scratch_force_bytes_dev);

  if (e < 0) return;
  const AENETKK_Elem P = d_elem(e);
  if (!P.active) return;

  const int ncount = d_ncount(ii);
  if (ncount == 0) return;
  const int nang = d_nang(ii);
  const int usemom = d_usemom(ii);
  const int nGr = P.nGr, nGa = P.nGa, nG = P.nG;
  const int multi = P.multi;
  const int tr = team.team_rank(), ts = team.team_size();

  double *c  = buf;               // dE/dG
  double *fl = buf + nGmax;       // [3*maxneigh]

  for (int n = tr; n < nG; n += ts) c[n] = d_dEdG(ii,n);
  team.team_barrier();

  const double *cR  = c;
  const double *cA  = c + nGr;
  const double *cRS = c + nGr + nGa;
  const double *cAS = c + 2*nGr + nGa;

  // ---- radial + Econnect (each neighbour owned by one thread) ----
  {
    const double DX = 2.0/P.Rc_r;
    const double ec0 = d_ec(ii,0), ec1 = d_ec(ii,1);
    for (int jj = tr; jj < ncount; jj += ts) {
      double fx = 0.0, fy = 0.0, fz = 0.0;
      const double r = d_r(ii,jj);
      if (r <= P.Rc_r) {
        const double X = DX*r - 1.0;
        double S, D;
        const int s = d_s(ii,jj);
        if (s != 0) {
          double S1, D1;
          aenetkk_cheb_dot2(X, nGr, cR, cRS, S, D, S1, D1);
          S += s*S1; D += s*D1;
        } else {
          aenetkk_cheb_dot(X, nGr, cR, S, D);
        }
        const double dEdr = d_dfcr(ii,jj)*S + d_fcr(ii,jj)*D*DX;
        fx -= dEdr*d_u(ii,jj,0);
        fy -= dEdr*d_u(ii,jj,1);
        fz -= dEdr*d_u(ii,jj,2);
      }
      if (econnect_kk) {
        const double Rn = exp(-r*ec_ialpha);
        const double rinv = d_rinv(ii,jj);
        const double fcut = ec0*(1.0 - r*ec_ialpha)*Rn*rinv + ec1*(-ec_ialpha*Rn*rinv);
        fx -= fcut*d_del(ii,jj,0);
        fy -= fcut*d_del(ii,jj,1);
        fz -= fcut*d_del(ii,jj,2);
      }
      fl[3*jj] = fx; fl[3*jj+1] = fy; fl[3*jj+2] = fz;
    }
  }
  team.team_barrier();

  // ---- angular ----
  if (!usemom) {

    const int m = nang;
    for (int jj = tr; jj < m; jj += ts) {
      const double ujx = d_u(ii,jj,0), ujy = d_u(ii,jj,1), ujz = d_u(ii,jj,2);
      const double fcj = d_fca(ii,jj), dfcj = d_dfca(ii,jj), rinvj = d_rinv(ii,jj);
      const int sj = d_s(ii,jj);
      double fjx = 0.0, fjy = 0.0, fjz = 0.0;
      const int np = aenetkk_npartner(jj, m);
      for (int d = 1; d <= np; d++) {
        int k = jj + d; if (k >= m) k -= m;
        const double ukx = d_u(ii,k,0), uky = d_u(ii,k,1), ukz = d_u(ii,k,2);
        const double cosjk = ujx*ukx + ujy*uky + ujz*ukz;
        const double X = P.ang_a*cosjk + P.ang_b;
        double S, D;
        const int sjk = sj*d_s(ii,k);
        if (sjk != 0) {
          double S1, D1;
          aenetkk_cheb_dot2(X, nGa, cA, cAS, S, D, S1, D1);
          S += sjk*S1; D += sjk*D1;
        } else {
          aenetkk_cheb_dot(X, nGa, cA, S, D);
        }
        const double fck = d_fca(ii,k);
        const double dEdcos = fcj*fck*D*P.ang_a;
        const double gj = dfcj*fck*S;
        const double gk = fcj*d_dfca(ii,k)*S;
        const double aj = dEdcos*rinvj;
        const double ak = dEdcos*d_rinv(ii,k);
        const double cj = gj - aj*cosjk;
        const double ck = gk - ak*cosjk;
        fjx += aj*ukx + cj*ujx;
        fjy += aj*uky + cj*ujy;
        fjz += aj*ukz + cj*ujz;
        Kokkos::atomic_add(&fl[3*k  ], -(ak*ujx + ck*ukx));
        Kokkos::atomic_add(&fl[3*k+1], -(ak*ujy + ck*uky));
        Kokkos::atomic_add(&fl[3*k+2], -(ak*ujz + ck*ukz));
      }
      Kokkos::atomic_add(&fl[3*jj  ], -fjx);
      Kokkos::atomic_add(&fl[3*jj+1], -fjy);
      Kokkos::atomic_add(&fl[3*jj+2], -fjz);
    }

  } else {

    const int W = P.Pmax + 1;
    const int Nmom = P.Nmom;
    double *Q0 = fl + 3*maxneigh;
    double *Q1 = Q0 + Nmommax;
    double *beta0 = Q1 + Nmommax;
    double *beta1 = beta0 + Wmax;

    for (int p = tr; p < W; p += ts) {
      double b0 = 0.0, b1 = 0.0;
      for (int n = p; n < W; n++) {
        const double a = d_apc(e,n*W+p);
        b0 += cA[n]*a;
        if (multi) b1 += cAS[n]*a;
      }
      beta0[p] = b0; beta1[p] = b1;
    }
    double gamma0 = 0.0, gamma1 = 0.0;
    for (int n = 0; n < W; n++) {
      gamma0 += cA[n]*d_Pn1(e,n);
      if (multi) gamma1 += cAS[n]*d_Pn1(e,n);
    }
    team.team_barrier();
    for (int q = tr; q < Nmom; q += ts) {
      const int p = d_mdeg(e,q);
      const double bc = d_mcoeff(e,q);
      Q0[q] = beta0[p]*bc*d_M0(ii,q);
      Q1[q] = multi ? beta1[p]*bc*d_M1(ii,q) : 0.0;
    }
    team.team_barrier();

    for (int jj = tr; jj < nang; jj += ts) {
      const double ux = d_u(ii,jj,0), uy = d_u(ii,jj,1), uz = d_u(ii,jj,2);
      double px[AENETKK_MAXCHEB], py[AENETKK_MAXCHEB], pz[AENETKK_MAXCHEB];
      px[0] = py[0] = pz[0] = 1.0;
      for (int q = 1; q < W; q++) { px[q] = px[q-1]*ux; py[q] = py[q-1]*uy; pz[q] = pz[q-1]*uz; }
      const int s = d_s(ii,jj);
      double A = 0.0, gux = 0.0, guy = 0.0, guz = 0.0;
      for (int q = 0; q < Nmom; q++) {
        const double qq = (s != 0) ? Q0[q] + s*Q1[q] : Q0[q];
        const int a = d_mx(e,q), b = d_my(e,q), cc = d_mz(e,q);
        const double pyz = py[b]*pz[cc];
        A += qq*px[a]*pyz;
        if (a > 0) gux += qq*a*px[a-1]*pyz;
        if (b > 0) guy += qq*b*px[a]*py[b-1]*pz[cc];
        if (cc > 0) guz += qq*cc*px[a]*py[b]*pz[cc-1];
      }
      const double fc = d_fca(ii,jj), dfc = d_dfca(ii,jj), rinv = d_rinv(ii,jj);
      const double udg = ux*gux + uy*guy + uz*guz;
      const double gsum = gamma0 + gamma1*s*s;
      const double radial = dfc*A - gsum*fc*dfc - fc*rinv*udg;
      const double tang = fc*rinv;
      fl[3*jj  ] -= radial*ux + tang*gux;
      fl[3*jj+1] -= radial*uy + tang*guy;
      fl[3*jj+2] -= radial*uz + tang*guz;
    }
  }

  team.team_barrier();
  for (int jj = tr; jj < ncount; jj += ts) {
    d_fij(ii,jj,0) = fl[3*jj];
    d_fij(ii,jj,1) = fl[3*jj+1];
    d_fij(ii,jj,2) = fl[3*jj+2];
  }
}

/* ----------------------------------------------------------------------
   Tally: forces to atoms, energy, virial
------------------------------------------------------------------------- */

template<class DeviceType>
template<int NEIGHFLAG, int EVFLAG>
KOKKOS_INLINE_FUNCTION
void PairAENETCCKokkos<DeviceType>::operator() (TagAENETTally<NEIGHFLAG,EVFLAG>, const int &ii, EV_FLOAT &ev) const
{
  const auto v_f = ScatterViewHelper<typename NeedDup<NEIGHFLAG,DeviceType>::value,decltype(dup_f),decltype(ndup_f)>::get(dup_f,ndup_f);
  const auto a_f = v_f.template access<typename AtomicDup<NEIGHFLAG,DeviceType>::value>();

  const int i = d_ilist[ii + chunk_offset];
  const int ncount = d_ncount(ii);

  double fi[3] = {0.0, 0.0, 0.0};
  for (int jj = 0; jj < ncount; jj++) {
    const int j = d_nbr(ii,jj);
    const double fx = d_fij(ii,jj,0);
    const double fy = d_fij(ii,jj,1);
    const double fz = d_fij(ii,jj,2);
    fi[0] -= fx; fi[1] -= fy; fi[2] -= fz;
    a_f(j,0) += fx;
    a_f(j,1) += fy;
    a_f(j,2) += fz;
    if (EVFLAG && vflag_either)
      v_tally_xyz<NEIGHFLAG>(ev, i, j, fx, fy, fz, d_del(ii,jj,0), d_del(ii,jj,1), d_del(ii,jj,2));
  }
  a_f(i,0) += fi[0];
  a_f(i,1) += fi[1];
  a_f(i,2) += fi[2];

  if (EVFLAG && eflag_either) {
    const int e = d_map(type(i));
    if (e >= 0 && d_elem(e).active) {
      const double ei = d_E(ii);
      if (eflag_global) ev.evdwl += ei;
      if (eflag_atom) d_eatom[i] += ei;
    }
  }
}

template<class DeviceType>
template<int NEIGHFLAG, int EVFLAG>
KOKKOS_INLINE_FUNCTION
void PairAENETCCKokkos<DeviceType>::operator() (TagAENETTally<NEIGHFLAG,EVFLAG>, const int &ii) const
{
  EV_FLOAT ev;
  this->template operator()<NEIGHFLAG,EVFLAG>(TagAENETTally<NEIGHFLAG,EVFLAG>(), ii, ev);
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
template<int NEIGHFLAG>
KOKKOS_INLINE_FUNCTION
void PairAENETCCKokkos<DeviceType>::v_tally_xyz(EV_FLOAT &ev, const int &i, const int &j,
      const double &fx, const double &fy, const double &fz,
      const double &delx, const double &dely, const double &delz) const
{
  auto v_vatom = ScatterViewHelper<NeedDup_v<NEIGHFLAG,DeviceType>,decltype(dup_vatom),decltype(ndup_vatom)>::get(dup_vatom,ndup_vatom);
  auto a_vatom = v_vatom.template access<AtomicDup_v<NEIGHFLAG,DeviceType>>();

  const double v0 = delx*fx;
  const double v1 = dely*fy;
  const double v2 = delz*fz;
  const double v3 = delx*fy;
  const double v4 = delx*fz;
  const double v5 = dely*fz;

  if (vflag_global) {
    ev.v[0] += v0; ev.v[1] += v1; ev.v[2] += v2;
    ev.v[3] += v3; ev.v[4] += v4; ev.v[5] += v5;
  }

  if (vflag_atom) {
    a_vatom(i,0) += 0.5*v0; a_vatom(i,1) += 0.5*v1; a_vatom(i,2) += 0.5*v2;
    a_vatom(i,3) += 0.5*v3; a_vatom(i,4) += 0.5*v4; a_vatom(i,5) += 0.5*v5;
    a_vatom(j,0) += 0.5*v0; a_vatom(j,1) += 0.5*v1; a_vatom(j,2) += 0.5*v2;
    a_vatom(j,3) += 0.5*v3; a_vatom(j,4) += 0.5*v4; a_vatom(j,5) += 0.5*v5;
  }
}

/* ---------------------------------------------------------------------- */

template<class DeviceType>
double PairAENETCCKokkos<DeviceType>::memory_usage()
{
  double bytes = Pair::memory_usage();
  bytes += MemKK::memory_usage(d_ncount) + MemKK::memory_usage(d_nang) + MemKK::memory_usage(d_usemom);
  bytes += MemKK::memory_usage(d_nbr) + MemKK::memory_usage(d_s);
  bytes += MemKK::memory_usage(d_r) + MemKK::memory_usage(d_rinv);
  bytes += MemKK::memory_usage(d_fcr) + MemKK::memory_usage(d_dfcr);
  bytes += MemKK::memory_usage(d_fca) + MemKK::memory_usage(d_dfca);
  bytes += MemKK::memory_usage(d_del) + MemKK::memory_usage(d_u) + MemKK::memory_usage(d_fij);
  bytes += MemKK::memory_usage(d_G) + MemKK::memory_usage(d_dEdG);
  bytes += MemKK::memory_usage(d_M0) + MemKK::memory_usage(d_M1);
  bytes += MemKK::memory_usage(d_act) + MemKK::memory_usage(d_sig);
  bytes += MemKK::memory_usage(d_E) + MemKK::memory_usage(d_ec);
  return bytes;
}

/* ---------------------------------------------------------------------- */

namespace LAMMPS_NS {
template class PairAENETCCKokkos<LMPDeviceType>;
#ifdef LMP_KOKKOS_GPU
template class PairAENETCCKokkos<LMPHostType>;
#endif
}
