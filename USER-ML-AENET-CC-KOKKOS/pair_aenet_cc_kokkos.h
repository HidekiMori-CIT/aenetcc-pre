/* -*- c++ -*- ----------------------------------------------------------
   KOKKOS (GPU / OpenMP) version of pair_style aenet/cc

   pair_style aenet/cc/kk  [aenet/cc options] [chunksize N] [Angular auto|direct|moment]
                           [TeamSize N]

   Requires the KOKKOS package and the USER-ML-AENET-CC package.

   Supported LAMMPS versions: 22Jul2025 (stable) and 30Sep2026 (stable)
   and versions in between (KOKKOS API with or without KOKKOS_PREC).
------------------------------------------------------------------------- */

#ifdef PAIR_CLASS
// clang-format off
PairStyle(aenet/cc/kk,PairAENETCCKokkos<LMPDeviceType>);
PairStyle(aenet/cc/kk/device,PairAENETCCKokkos<LMPDeviceType>);
#ifdef LMP_KOKKOS_GPU
PairStyle(aenet/cc/kk/host,PairAENETCCKokkos<LMPHostType>);
#else
PairStyle(aenet/cc/kk/host,PairAENETCCKokkos<LMPDeviceType>);
#endif
// clang-format on
#else

#ifndef LMP_PAIR_AENET_CC_KOKKOS_H
#define LMP_PAIR_AENET_CC_KOKKOS_H

#include "pair_aenet_cc.h"
#include "kokkos_type.h"
#include "pair_kokkos.h"

// ---- LAMMPS KOKKOS API compatibility ----
// LAMMPS versions with the KOKKOS_PREC option (10Sep2025 and later, e.g.
// 30Sep2026) define one of the LMP_KOKKOS_*_* precision macros in
// kokkos_type.h and use KK_FLOAT / KK_ACC_FLOAT and TransformView types.
// Older versions (e.g. 22Jul2025) use X_FLOAT / F_FLOAT / E_FLOAT.
#if defined(LMP_KOKKOS_DOUBLE_DOUBLE) || defined(LMP_KOKKOS_SINGLE_DOUBLE) || \
    defined(LMP_KOKKOS_SINGLE_SINGLE)
#define AENETKK_NEW_KOKKOS_API 1
#if !defined(LMP_KOKKOS_DOUBLE_DOUBLE)
#error "pair_style aenet/cc/kk requires double precision KOKKOS (cmake -D KOKKOS_PREC=double)"
#endif
#endif
// compile-time upper bounds (checked at run time in init_style)
#ifndef AENETKK_MAXCHEB
#define AENETKK_MAXCHEB 32     // max. number of radial or angular Chebyshev terms
#endif
#ifndef AENETKK_MOMBLOCK
#define AENETKK_MOMBLOCK 32    // neighbours per shared-memory block (moment path)
#endif

namespace LAMMPS_NS {

// per-element constants on the device
struct AENETKK_Elem {
  int active;               // 1: potential loaded
  int nGr, nGa, nG;
  int multi;
  int fct_r, fct_a;
  double h_r, h_a;
  double Rc_r, Rc_a, Rc_max_sq;
  double ang_a, ang_b;
  int Pmax, Nmom, mom_threshold;
  int nmodels;              // number of ANN models (FileSet), all sharing this descriptor
  int mslot;                // first model slot of this element
  double Eoffset, Einf;     // sums over the models
};

template<class DeviceType>
class PairAENETCCKokkos : public Pair_AENET_CC {
 public:
  struct TagAENETNeigh{};
  struct TagAENETDescriptor{};
  struct TagAENETNetwork{};
  struct TagAENETForce{};
  template<int NEIGHFLAG, int EVFLAG>
  struct TagAENETTally{};

  typedef DeviceType device_type;
  typedef ArrayTypes<DeviceType> AT;
  typedef EV_FLOAT value_type;

  typedef typename Kokkos::TeamPolicy<DeviceType, TagAENETNeigh>::member_type      team_neigh;
  typedef typename Kokkos::TeamPolicy<DeviceType, TagAENETDescriptor>::member_type team_desc;
  typedef typename Kokkos::TeamPolicy<DeviceType, TagAENETForce>::member_type      team_force;

  PairAENETCCKokkos(class LAMMPS *);
  ~PairAENETCCKokkos() override;

  void compute(int, int) override;
  void settings(int, char **) override;
  void coeff(int, char **) override;
  void init_style() override;
  double init_one(int, int) override;
  double memory_usage() override;

  KOKKOS_INLINE_FUNCTION
  void operator() (TagAENETNeigh, const team_neigh &team) const;

  KOKKOS_INLINE_FUNCTION
  void operator() (TagAENETDescriptor, const team_desc &team) const;

  KOKKOS_INLINE_FUNCTION
  void operator() (TagAENETNetwork, const int &ii) const;

  KOKKOS_INLINE_FUNCTION
  void operator() (TagAENETForce, const team_force &team) const;

  template<int NEIGHFLAG, int EVFLAG>
  KOKKOS_INLINE_FUNCTION
  void operator() (TagAENETTally<NEIGHFLAG,EVFLAG>, const int &ii, EV_FLOAT &) const;

  template<int NEIGHFLAG, int EVFLAG>
  KOKKOS_INLINE_FUNCTION
  void operator() (TagAENETTally<NEIGHFLAG,EVFLAG>, const int &ii) const;

 protected:
  int inum, maxneigh, chunk_size, chunk_offset;
  int host_flag, neighflag;
  int eflag, vflag;

  int scratch_level_neigh = 0, scratch_level_desc = 0, scratch_level_force = 0;
  int scratch_desc_bytes_dev = 0, scratch_force_bytes_dev = 0;

  int chunksize_user = 4096;
  int team_size_user = -1;
  int angular_mode = 0;           // 0 auto, 1 direct, 2 moment

  // global maxima over elements
  int nelem_kk = 0;
  int nGmax = 0, nGrmax = 0, nGamax = 0;
  int Nmommax = 0, Wmax = 0;
  int nodemax = 0;                // total nodes incl. input layer
  int lmax_kk = 0;                // max. layers incl. input
  int wbmax = 0, twmax = 0;
  int nmodmax = 1;                // max. models per element
  int any_moment = 0;

  // Econnect / Eshifted on the device
  int econnect_kk = 0;
  double ec_ialpha = 10.0, ec_Rin = 0.0, ec_Rout = 0.0;
  int eshifted_kk = 0;
  double eshifted_val = 0.0;

  // neighbor list
  typename AT::t_neighbors_2d d_neighbors;
  typename AT::t_int_1d_randomread d_ilist;
  typename AT::t_int_1d_randomread d_numneigh;

#ifdef AENETKK_NEW_KOKKOS_API
  typedef KK_ACC_FLOAT acc_float;
  typedef DAT::ttransform_kkacc_1d   tdual_eatom_kk;
  typedef DAT::ttransform_kkacc_1d_6 tdual_vatom_kk;
  typedef typename AT::t_kkacc_1d    t_eatom_kk;
  typedef typename AT::t_kkacc_1d_6  t_vatom_kk;
  typedef typename AT::t_kkfloat_1d_3_lr_randomread t_x_kk;
  typedef typename AT::t_kkacc_1d_3  t_f_kk;
  typedef typename DAT::t_kkacc_1d_3::array_layout f_layout_kk;
  typedef typename DAT::t_kkacc_1d_6::array_layout v_layout_kk;
#else
  typedef F_FLOAT acc_float;
  typedef DAT::tdual_efloat_1d       tdual_eatom_kk;
  typedef DAT::tdual_virial_array    tdual_vatom_kk;
  typedef typename AT::t_efloat_1d   t_eatom_kk;
  typedef typename AT::t_virial_array t_vatom_kk;
  typedef typename AT::t_x_array_randomread t_x_kk;
  typedef typename AT::t_f_array     t_f_kk;
  typedef typename DAT::t_f_array::array_layout f_layout_kk;
  typedef typename DAT::t_virial_array::array_layout v_layout_kk;
#endif

  tdual_eatom_kk k_eatom;
  tdual_vatom_kk k_vatom;
  t_eatom_kk d_eatom;
  t_vatom_kk d_vatom;

  t_x_kk x;
  t_f_kk f;
  typename AT::t_int_1d_randomread type;

  typename AT::t_int_1d d_map;

  // ---- model parameters ----
  Kokkos::View<AENETKK_Elem*, DeviceType> d_elem;
  Kokkos::View<int**, DeviceType>    d_spin;      // (central elem, neighbour elem)
  // network arrays are indexed by the model slot k = mslot + m
  Kokkos::View<int*, DeviceType>     d_mnlayers;  // (slot) layers without input
  Kokkos::View<double*, DeviceType>  d_mEscale;   // (slot)
  Kokkos::View<int**, DeviceType>    d_nnodes;    // (slot, layer incl. input)
  Kokkos::View<int**, DeviceType>    d_fa;        // (slot, layer 1..)
  Kokkos::View<int**, DeviceType>    d_nodeoff;   // node offset of layer
  Kokkos::View<int**, DeviceType>    d_woff;      // Wb offset of layer
  Kokkos::View<int**, DeviceType>    d_twoff;     // TW offset of layer
  Kokkos::View<double**, DeviceType> d_Wb, d_TW, d_Gscale, d_Gshift;
  Kokkos::View<int**, DeviceType>    d_mx, d_my, d_mz, d_mdeg;
  Kokkos::View<double**, DeviceType> d_mcoeff, d_apc, d_Pn1;

  // ---- work arrays (chunk) ----
  Kokkos::View<int*, DeviceType>       d_ncount, d_nang, d_usemom;
  Kokkos::View<int**, DeviceType>      d_nbr, d_s;
  Kokkos::View<double**, DeviceType>   d_r, d_rinv, d_fcr, d_dfcr, d_fca, d_dfca;
  Kokkos::View<double**[3], DeviceType> d_del, d_u, d_fij;
  Kokkos::View<double**, DeviceType>   d_G, d_dEdG, d_M0, d_M1;
  Kokkos::View<double**, DeviceType>   d_act, d_sig;
  Kokkos::View<double*, DeviceType>    d_E;
  Kokkos::View<double**, DeviceType>   d_ec;      // Econnect force coefficients

  using KKDeviceType = typename KKDevice<DeviceType>::value;

  template<typename DataType, typename Layout>
  using DupScatterView = KKScatterView<DataType, Layout, KKDeviceType, KKScatterSum, KKScatterDuplicated>;

  template<typename DataType, typename Layout>
  using NonDupScatterView = KKScatterView<DataType, Layout, KKDeviceType, KKScatterSum, KKScatterNonDuplicated>;

  DupScatterView<acc_float*[3], f_layout_kk> dup_f;
  DupScatterView<acc_float*[6], v_layout_kk> dup_vatom;
  NonDupScatterView<acc_float*[3], f_layout_kk> ndup_f;
  NonDupScatterView<acc_float*[6], v_layout_kk> ndup_vatom;

  int need_dup;

  friend void pair_virial_fdotr_compute<PairAENETCCKokkos>(PairAENETCCKokkos*);

  void allocate() override;
  void copy_model();
  void grow(int, int);

  int scratch_desc_bytes() const;
  int scratch_force_bytes() const;

  template<int NEIGHFLAG>
  KOKKOS_INLINE_FUNCTION
  void v_tally_xyz(EV_FLOAT &ev, const int &i, const int &j,
      const double &fx, const double &fy, const double &fz,
      const double &delx, const double &dely, const double &delz) const;
};

}

#endif
#endif
