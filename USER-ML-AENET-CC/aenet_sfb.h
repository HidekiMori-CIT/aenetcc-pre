#ifndef AENET_SFB_H
#define AENET_SFB_H

#include <vector>
#include <cmath>
#include <cstddef>

// Chebyshev structural fingerprint basis (SFB) of aenet.
//
// Three ways of evaluating the descriptor are provided:
//
//  (1) compute(..., Gall, dGdx)  : descriptor + full Jacobian dG/dx_j
//                                  (kept for backward compatibility)
//  (2) compute(..., Gall)        : descriptor only
//  (3) prepare() -> descriptor() -> force()
//                                : descriptor, then forces by direct
//                                  contraction with dE/dG (adjoint form).
//                                  No Jacobian is stored.  This is the fast
//                                  path used by pair_style aenet/cc.
//
// The angular part can be evaluated either by the direct O(z^2) pair loop or
// by the O(z) Cartesian-moment factorization of the Chebyshev polynomials.
// Both give the same descriptor up to floating-point roundoff.
//   Moment algorithm reference (method, not code): AccelNet, "Exact
//   backward-compatible acceleration of polynomial angular descriptors
//   through Cartesian moment factorization" (arXiv:2608.03280); reference
//   implementation by Y. Nagai et al., MIT licensed.  Re-derived and
//   re-implemented here in this package's data structures.
//
// Works with C++11 and later.

class SFB{

  public:

  static const int ANG_AUTO   = 0;
  static const int ANG_DIRECT = 1;
  static const int ANG_MOMENT = 2;

  private:

  // Lower bound of the neighbour count above which AUTO switches to the moment
  // path.  Performance knob only (both paths are exact).
  static const int MOMENT_MIN_ANGULAR_NEIGHBORS = 16;

  int aenet_ver = 0;
  int fctype_r=0;
  int fctype_a=0;
  double h_r = 3.0;
  double h_a = 1.25;

  double Rc_max = 0.0;
  double Rc_r = 0.0;
  double Rc_a = 0.0;
  double Rc_r_sq = 0.0;
  double Rc_a_sq = 0.0;

  int nGtot=0;
  int nGr=0;
  int nGa=0;

  bool multi=false;

  int nenv=0;
  int nelements=0;
  std::vector<int> env_map;
  std::vector<int> spin;

  // angular argument: T_n(ang_a*cos + ang_b)
  double ang_a = 1.0;
  double ang_b = 0.0;

  // ---- Cartesian moment basis (configuration independent) ----
  int ang_eval_mode = ANG_AUTO;
  int moment_threshold = MOMENT_MIN_ANGULAR_NEIGHBORS;
  int Pmax = 0;               // maximum angular order = nGa - 1
  int Nmom = 0;               // number of Cartesian moments = C(Pmax+3,3)
  std::vector<int>    mx, my, mz, mdeg;  // multi-index (lx,ly,lz) and degree
  std::vector<double> mcoeff;            // multinomial coefficient p!/(lx!ly!lz!)
  std::vector<int>    deg_first, deg_last;
  std::vector<double> apc;    // apc[n*(Pmax+1)+p]: T_n(arg(c)) = sum_p apc c^p
  std::vector<double> Pn1;    // P_n(1) = sum_p apc[n][p] (self-term coefficient)
  bool moment_ready = false;

  // ---- per-central-atom work buffers (grown on demand, never shrunk) ----
  int jnum_cur = 0;
  int nang = 0;
  bool use_moment = false;
  std::vector<double> rbuf, rinvbuf, ubuf;
  std::vector<double> fcrbuf, dfcrbuf, fcabuf, dfcabuf;
  std::vector<int>    sbuf;      // spin of neighbour (0: none / not multi)
  std::vector<int>    angidx;    // neighbours inside Rc_a
  std::vector<double> Tbuf, dTbuf;
  std::vector<double> Gr, dGdr, Ga, dGdcos, dGrdxj, dGadxj, dGadxk;
  std::vector<double> px, py, pz;
  std::vector<double> M0, M1, B0, B1, Q0, Q1, beta0, beta1, WM0, WM1, acc0, acc1;

  template <typename T>
  static inline void grow(std::vector<T> &v, std::size_t n){ if (v.size() < n) v.resize(n); }

  static inline int ispin_of(const SFB *s, int t){
    if (!s->multi || t < 0 || t >= s->nelements) return 0;
    int e = s->env_map[t];
    return (e >= 0) ? s->spin[e] : 0;
  }

  // T_n(X) and dT_n/dX for n < nG
  static inline void chebyshev(double XX, int n, double *T, double *dT){
    T[0] = 1.0; dT[0] = 0.0;
    if (n > 1){
      T[1] = XX; dT[1] = 1.0;
      double U0 = 1.0;
      double U1 = 2.0*XX;
      for (int i = 2; i < n; i++){
        T[i]  = 2.0*XX*T[i-1] - T[i-2];
        dT[i] = i*U1;
        double Unext = 2.0*XX*U1 - U0;
        U0 = U1;
        U1 = Unext;
      }
    }
  }

  static inline void chebyshev(double XX, int n, double *T){
    T[0] = 1.0;
    if (n > 1){
      T[1] = XX;
      for (int i = 2; i < n; i++) T[i] = 2.0*XX*T[i-1] - T[i-2];
    }
  }

  // S = sum_n c_n T_n(X), D = sum_n c_n dT_n/dX  (no temporary arrays)
  static inline void chebyshev_dot(double XX, int n, const double *c, double &S, double &D){
    S = c[0]; D = 0.0;
    if (n > 1){
      double Tm2 = 1.0, Tm1 = XX;
      double U0 = 1.0, U1 = 2.0*XX;
      S += c[1]*XX; D += c[1];
      for (int i = 2; i < n; i++){
        double T = 2.0*XX*Tm1 - Tm2;
        S += c[i]*T;
        D += c[i]*(i*U1);
        Tm2 = Tm1; Tm1 = T;
        double Unext = 2.0*XX*U1 - U0;
        U0 = U1; U1 = Unext;
      }
    }
  }

  // two coefficient sets at once (base and spin channel)
  static inline void chebyshev_dot2(double XX, int n, const double *c, const double *d,
                                    double &Sc, double &Dc, double &Sd, double &Dd){
    Sc = c[0]; Dc = 0.0; Sd = d[0]; Dd = 0.0;
    if (n > 1){
      double Tm2 = 1.0, Tm1 = XX;
      double U0 = 1.0, U1 = 2.0*XX;
      Sc += c[1]*XX; Dc += c[1];
      Sd += d[1]*XX; Dd += d[1];
      for (int i = 2; i < n; i++){
        double T = 2.0*XX*Tm1 - Tm2;
        double dT = i*U1;
        Sc += c[i]*T; Dc += c[i]*dT;
        Sd += d[i]*T; Dd += d[i]*dT;
        Tm2 = Tm1; Tm1 = T;
        double Unext = 2.0*XX*U1 - U0;
        U0 = U1; U1 = Unext;
      }
    }
  }

  static inline void f_c(int fctype, double r, const double rc, double h, double &fc, double &dfc){

    static const double PI = 3.14159265358979323846;

    if (r > rc){
      fc  = 0.0;
      dfc = 0.0;
    }else{
      if (fctype == 1){
        double x   = r/rc;
        double xh1 = pow(x, h-1.0);
        double xh  = xh1*x;
        fc  = 1.0 + h*xh*x - (h+1.0)*xh;
        dfc = h*(h+1.0)*(xh - xh1)/rc;
      } else if (fctype == 2){
        double x  = (r - rc)/h;
        double x2 = x*x;
        double ix = 1.0/(1.0 + x2);
        fc  = x2*ix;
        dfc = (2.0*x)*ix*ix/h;
      } else {
        double x = PI*r/rc;
        fc  =  0.5*(cos(x) + 1.0);
        dfc = -0.5*sin(x)*(PI/rc);
      }
    }

  }

  void set_version(int version){

    if(version == -1) {
       aenet_ver = -1;
       fctype_r  = 0;
       fctype_a  = 0;
    }else if (version == 0){
       aenet_ver = 0;
       fctype_r  = 0;
       fctype_a  = 0;
    }else if (version == 1){
       aenet_ver = 1;
       fctype_r  = 0;
       fctype_a  = 0;
    }else if (version == 2){
       aenet_ver = 1;
       fctype_r  = 1;
       fctype_a  = 1;
       h_r = 3.0;
       h_a = 5.0;
    }else if (version == 3){
       aenet_ver = 1;
       fctype_r  = 1;
       fctype_a  = 2;
       h_r = 3.0;
       h_a = 1.25;
    }else if (version == 4){
       aenet_ver = 1;
       fctype_r  = 1;
       fctype_a  = 2;
       h_r = 3.0;
       h_a = 1.25*(Rc_a/4.5);
    }else {
       aenet_ver = 0;
       fctype_r  = 0;
       fctype_a  = 0;
    }

    // angular argument of the Chebyshev polynomials
    //   ver  0 : T_n(cos)
    //   ver  1 : T_n(0.5*cos + 0.5)
    //   ver -1 : T_n((2/PI)*cos - 1)
    static const double PI = 3.14159265358979323846;
    ang_a = 1.0; ang_b = 0.0;
    if (aenet_ver == 1)       { ang_a = 0.5;      ang_b =  0.5; }
    else if (aenet_ver == -1) { ang_a = 2.0/PI;   ang_b = -1.0; }

    init_moment_basis();

  }

  void set_nG(int nt, int nr, int na){nGtot=nt;nGr=nr;nGa=na;}

  void set_Rc(double Rmax, double Rr, double Ra){

    Rc_max = Rmax;
    Rc_r = Rr;
    Rc_a = Ra;
    Rc_r_sq = Rc_r*Rc_r;
    Rc_a_sq = Rc_a*Rc_a;

  }

  void set_envtype(int nenv_in, int nelements_in, const std::vector<int> &lmap){

    nenv = nenv_in;
    nelements = nelements_in;
    spin.assign(nenv > 0 ? nenv : 1, 0);
    env_map.assign(nelements > 0 ? nelements : 1, -1);

    for (int i = 0; i < nelements; i++) {env_map[i] = lmap[i];}

    if(nenv > 1){
      multi = true;
      int s = -nenv/2;
      for (int i = 0; i < nenv; i++){
        if (s == 0 && nenv%2 == 0){s++;}
        spin[i] = s;
        s++;
      }
    }

  }

  // Build, once at model load, the degree-major multi-index table with its
  // multinomial coefficients and the power-basis coefficients apc[n][p] of
  // T_n(ang_a*cos + ang_b).  P_n(1) = sum_p apc[n][p] is the self-term
  // coefficient (NOT necessarily 1: e.g. ver -1 gives T_n(2/PI-1)).
  void init_moment_basis(){

    moment_ready = false;
    if (nGa <= 0) return;

    Pmax = nGa - 1;
    int W = Pmax + 1;

    mx.clear(); my.clear(); mz.clear(); mdeg.clear(); mcoeff.clear();
    deg_first.assign(W, 0);
    deg_last.assign(W, 0);

    std::vector<double> fact(W, 1.0);
    for (int i = 1; i < W; i++) fact[i] = fact[i-1]*i;

    int entry = 0;
    for (int p = 0; p <= Pmax; p++){
      deg_first[p] = entry;
      for (int lx = 0; lx <= p; lx++){
        for (int ly = 0; ly <= p - lx; ly++){
          int lz = p - lx - ly;
          mx.push_back(lx); my.push_back(ly); mz.push_back(lz); mdeg.push_back(p);
          mcoeff.push_back(fact[p]/(fact[lx]*fact[ly]*fact[lz]));
          entry++;
        }
      }
      deg_last[p] = entry;
    }
    Nmom = entry;

    // T_{n+1} = 2*(a*c+b)*T_n - T_{n-1}
    apc.assign((std::size_t)W*W, 0.0);
    apc[0] = 1.0;
    if (Pmax >= 1){
      apc[1*W + 0] = ang_b;
      apc[1*W + 1] = ang_a;
    }
    for (int n = 2; n <= Pmax; n++){
      for (int q = 0; q <= n-1; q++){
        apc[n*W + q]   += 2.0*ang_b*apc[(n-1)*W + q];
        apc[n*W + q+1] += 2.0*ang_a*apc[(n-1)*W + q];
      }
      for (int q = 0; q <= n-2; q++){
        apc[n*W + q]   -= apc[(n-2)*W + q];
      }
    }

    Pn1.assign(W, 0.0);
    for (int n = 0; n <= Pmax; n++){
      double s = 0.0;
      for (int p = 0; p <= n; p++) s += apc[n*W + p];
      Pn1[n] = s;
    }

    // AUTO crossover (performance only).  Cost per neighbour: moment ~ Nmom,
    // direct ~ z*nGa/2, i.e. break-even near z ~ 2*Nmom/nGa.
    moment_threshold = 2*Nmom/(nGa > 0 ? nGa : 1);
    if (moment_threshold < MOMENT_MIN_ANGULAR_NEIGHBORS) moment_threshold = MOMENT_MIN_ANGULAR_NEIGHBORS;

    moment_ready = true;
  }

  // ---------------------------------------------------------------------
  //  per-neighbour geometry, cutoff functions and path selection
  // ---------------------------------------------------------------------

  void prepare_geometry(int jnum, const double *x, const double *rsq, const int *type){

    jnum_cur = jnum;
    std::size_t n = (jnum > 0) ? jnum : 1;
    grow(rbuf, n); grow(rinvbuf, n); grow(ubuf, 3*n);
    grow(fcrbuf, n); grow(dfcrbuf, n); grow(fcabuf, n); grow(dfcabuf, n);
    grow(sbuf, n); grow(angidx, n);

    nang = 0;
    for (int j = 0; j < jnum; j++){
      double r = sqrt(rsq[j]);
      double rinv = 1.0/r;
      rbuf[j] = r;
      rinvbuf[j] = rinv;
      ubuf[3*j  ] = x[3*j  ]*rinv;
      ubuf[3*j+1] = x[3*j+1]*rinv;
      ubuf[3*j+2] = x[3*j+2]*rinv;
      sbuf[j] = ispin_of(this, type[j]);
      if (r <= Rc_r) f_c(fctype_r, r, Rc_r, h_r, fcrbuf[j], dfcrbuf[j]);
      else { fcrbuf[j] = 0.0; dfcrbuf[j] = 0.0; }
      if (r <= Rc_a) {
        f_c(fctype_a, r, Rc_a, h_a, fcabuf[j], dfcabuf[j]);
        angidx[nang++] = j;
      } else { fcabuf[j] = 0.0; dfcabuf[j] = 0.0; }
    }

    if (ang_eval_mode == ANG_MOMENT)      use_moment = moment_ready;
    else if (ang_eval_mode == ANG_DIRECT) use_moment = false;
    else use_moment = moment_ready && (nang >= moment_threshold);

    grow(Tbuf,  nGr > nGa ? nGr : nGa);
    grow(dTbuf, nGr > nGa ? nGr : nGa);
  }

  // ---------------------------------------------------------------------
  //  descriptor only (requires prepare_geometry)
  // ---------------------------------------------------------------------

  void descriptor_rad(double *Gall){
    double *T = &Tbuf[0];
    const double DX = 2.0/Rc_r;
    for (int j = 0; j < jnum_cur; j++){
      if (rbuf[j] > Rc_r) continue;
      chebyshev(DX*rbuf[j] - 1.0, nGr, T);
      double fcj = fcrbuf[j];
      double *G = &Gall[0];
      for (int n = 0; n < nGr; n++) G[n] += fcj*T[n];
      int s = sbuf[j];
      if (s != 0){
        double sfcj = s*fcj;
        double *Gs = &Gall[nGr+nGa];
        for (int n = 0; n < nGr; n++) Gs[n] += sfcj*T[n];
      }
    }
  }

  void descriptor_ang_direct(double *Gall){
    double *T = &Tbuf[0];
    double *G  = &Gall[nGr];
    double *Gs = &Gall[nGr+nGa+nGr];
    for (int jj = 0; jj < nang; jj++){
      int j = angidx[jj];
      const double *uj = &ubuf[3*j];
      double fcj = fcabuf[j];
      int sj = sbuf[j];
      for (int kk = jj+1; kk < nang; kk++){
        int k = angidx[kk];
        const double *uk = &ubuf[3*k];
        double cos_jk = uj[0]*uk[0] + uj[1]*uk[1] + uj[2]*uk[2];
        chebyshev(ang_a*cos_jk + ang_b, nGa, T);
        double fcjk = fcj*fcabuf[k];
        for (int n = 0; n < nGa; n++) G[n] += fcjk*T[n];
        int sjk = sj*sbuf[k];
        if (sjk != 0){
          double sfcjk = sjk*fcjk;
          for (int n = 0; n < nGa; n++) Gs[n] += sfcjk*T[n];
        }
      }
    }
  }

  // moments M0 (base) and M1 (spin), self terms D0, D1
  void accumulate_moments(double &D0, double &D1){
    const int W = Pmax + 1;
    grow(px, W); grow(py, W); grow(pz, W);
    grow(M0, Nmom); grow(M1, Nmom);
    for (int e = 0; e < Nmom; e++) M0[e] = 0.0;
    if (multi) for (int e = 0; e < Nmom; e++) M1[e] = 0.0;
    D0 = 0.0; D1 = 0.0;
    for (int jj = 0; jj < nang; jj++){
      int j = angidx[jj];
      const double *u = &ubuf[3*j];
      px[0] = py[0] = pz[0] = 1.0;
      for (int q = 1; q < W; q++){ px[q]=px[q-1]*u[0]; py[q]=py[q-1]*u[1]; pz[q]=pz[q-1]*u[2]; }
      double h0 = fcabuf[j];
      D0 += h0*h0;
      int s = sbuf[j];
      if (s != 0){
        double h1 = s*h0;
        D1 += h1*h1;
        for (int e = 0; e < Nmom; e++){
          double mono = px[mx[e]]*py[my[e]]*pz[mz[e]];
          M0[e] += h0*mono;
          M1[e] += h1*mono;
        }
      } else {
        for (int e = 0; e < Nmom; e++) M0[e] += h0*px[mx[e]]*py[my[e]]*pz[mz[e]];
      }
    }
  }

  // G[n] = 0.5*(sum_p apc[n][p] B_p - P_n(1) D),  B_p = sum_{deg e=p} C_e M_e^2
  void descriptor_ang_moment(double *Gall){
    const int W = Pmax + 1;
    double D0, D1;
    accumulate_moments(D0, D1);
    grow(B0, W); grow(B1, W);
    for (int p = 0; p <= Pmax; p++){
      double b0 = 0.0, b1 = 0.0;
      for (int e = deg_first[p]; e < deg_last[p]; e++){
        double c = mcoeff[e];
        b0 += c*M0[e]*M0[e];
        if (multi) b1 += c*M1[e]*M1[e];
      }
      B0[p] = b0; B1[p] = b1;
    }
    double *G  = &Gall[nGr];
    double *Gs = &Gall[nGr+nGa+nGr];
    for (int n = 0; n <= Pmax; n++){
      double s0 = 0.0, s1 = 0.0;
      for (int p = 0; p <= n; p++){ double a = apc[n*W+p]; s0 += a*B0[p]; s1 += a*B1[p]; }
      G[n] += 0.5*(s0 - Pn1[n]*D0);
      if (multi) Gs[n] += 0.5*(s1 - Pn1[n]*D1);
    }
  }

  // ---------------------------------------------------------------------
  //  forces by contraction with dE/dG (requires prepare_geometry and, for
  //  the moment path, descriptor() of the same configuration)
  //  f[3*j+i] -= dE/dx_j,i
  // ---------------------------------------------------------------------

  void force_rad(const double *dEdG, double *f){
    const double *cR  = &dEdG[0];
    const double *cRS = &dEdG[nGr+nGa];
    const double DX = 2.0/Rc_r;
    for (int j = 0; j < jnum_cur; j++){
      if (rbuf[j] > Rc_r) continue;
      double XX = DX*rbuf[j] - 1.0;
      double S, D;
      int s = sbuf[j];
      if (s != 0){
        double S1, D1;
        chebyshev_dot2(XX, nGr, cR, cRS, S, D, S1, D1);
        S += s*S1; D += s*D1;
      } else {
        chebyshev_dot(XX, nGr, cR, S, D);
      }
      double dEdr = dfcrbuf[j]*S + fcrbuf[j]*D*DX;
      const double *u = &ubuf[3*j];
      double *fj = &f[3*j];
      fj[0] -= dEdr*u[0];
      fj[1] -= dEdr*u[1];
      fj[2] -= dEdr*u[2];
    }
  }

  void force_ang_direct(const double *dEdG, double *f){
    const double *cA = &dEdG[nGr];
    const double *cS = &dEdG[nGr+nGa+nGr];
    for (int jj = 0; jj < nang; jj++){
      int j = angidx[jj];
      const double *uj = &ubuf[3*j];
      double fcj = fcabuf[j], dfcj = dfcabuf[j], rinvj = rinvbuf[j];
      int sj = sbuf[j];
      double fjx = 0.0, fjy = 0.0, fjz = 0.0;
      for (int kk = jj+1; kk < nang; kk++){
        int k = angidx[kk];
        const double *uk = &ubuf[3*k];
        double cos_jk = uj[0]*uk[0] + uj[1]*uk[1] + uj[2]*uk[2];
        double S, D;
        int sjk = sj*sbuf[k];
        if (sjk != 0){
          double S1, D1;
          chebyshev_dot2(ang_a*cos_jk + ang_b, nGa, cA, cS, S, D, S1, D1);
          S += sjk*S1; D += sjk*D1;
        } else {
          chebyshev_dot(ang_a*cos_jk + ang_b, nGa, cA, S, D);
        }
        double fck = fcabuf[k];
        double dEdcos = fcj*fck*D*ang_a;
        double gj = dfcj*fck*S;            // dE/dr_j
        double gk = fcj*dfcabuf[k]*S;      // dE/dr_k
        double aj = dEdcos*rinvj;
        double ak = dEdcos*rinvbuf[k];
        // dcos/dx_j = (u_k - cos u_j)/r_j
        double cj = gj - aj*cos_jk;
        double ck = gk - ak*cos_jk;
        fjx += aj*uk[0] + cj*uj[0];
        fjy += aj*uk[1] + cj*uj[1];
        fjz += aj*uk[2] + cj*uj[2];
        double *fk = &f[3*k];
        fk[0] -= ak*uj[0] + ck*uk[0];
        fk[1] -= ak*uj[1] + ck*uk[1];
        fk[2] -= ak*uj[2] + ck*uk[2];
      }
      double *fj = &f[3*j];
      fj[0] -= fjx; fj[1] -= fjy; fj[2] -= fjz;
    }
  }

  // adjoint of the moment evaluation:
  //   dE/dM_e = beta_{deg e} C_e M_e,  beta_p = sum_n c_n apc[n][p]
  //   dE/dD   = -0.5 gamma,            gamma  = sum_n c_n P_n(1)
  void force_ang_moment(const double *dEdG, double *f){
    const int W = Pmax + 1;
    const double *cA = &dEdG[nGr];
    const double *cS = &dEdG[nGr+nGa+nGr];
    grow(beta0, W); grow(beta1, W); grow(Q0, Nmom); grow(Q1, Nmom);
    double gamma0 = 0.0, gamma1 = 0.0;
    for (int p = 0; p <= Pmax; p++){
      double b0 = 0.0, b1 = 0.0;
      for (int n = p; n <= Pmax; n++){
        double a = apc[n*W+p];
        b0 += cA[n]*a;
        if (multi) b1 += cS[n]*a;
      }
      beta0[p] = b0; beta1[p] = b1;
    }
    for (int n = 0; n <= Pmax; n++){
      gamma0 += cA[n]*Pn1[n];
      if (multi) gamma1 += cS[n]*Pn1[n];
    }
    for (int e = 0; e < Nmom; e++){
      double bc = mcoeff[e];
      Q0[e] = beta0[mdeg[e]]*bc*M0[e];
      Q1[e] = multi ? beta1[mdeg[e]]*bc*M1[e] : 0.0;
    }

    for (int jj = 0; jj < nang; jj++){
      int j = angidx[jj];
      const double *u = &ubuf[3*j];
      const double ux = u[0], uy = u[1], uz = u[2];
      px[0] = py[0] = pz[0] = 1.0;
      for (int q = 1; q < W; q++){ px[q]=px[q-1]*ux; py[q]=py[q-1]*uy; pz[q]=pz[q-1]*uz; }

      int s = sbuf[j];
      double A = 0.0, gux = 0.0, guy = 0.0, guz = 0.0;
      for (int e = 0; e < Nmom; e++){
        double q = (s != 0) ? Q0[e] + s*Q1[e] : Q0[e];
        int a = mx[e], b = my[e], c = mz[e];
        double pyz = py[b]*pz[c];
        A += q*px[a]*pyz;
        if (a > 0) gux += q*a*px[a-1]*pyz;
        if (b > 0) guy += q*b*px[a]*py[b-1]*pz[c];
        if (c > 0) guz += q*c*px[a]*py[b]*pz[c-1];
      }
      double fc = fcabuf[j], dfc = dfcabuf[j], rinv = rinvbuf[j];
      double udg = ux*gux + uy*guy + uz*guz;
      double gs = gamma0 + gamma1*s*s;
      double radial = dfc*A - gs*fc*dfc - fc*rinv*udg;
      double tang = fc*rinv;
      double *fj = &f[3*j];
      fj[0] -= radial*ux + tang*gux;
      fj[1] -= radial*uy + tang*guy;
      fj[2] -= radial*uz + tang*guz;
    }
  }

  // ---------------------------------------------------------------------
  //  full Jacobian (backward compatible path)
  // ---------------------------------------------------------------------

  void jacobian_rad(double *Gall, double *dGdx){
    grow(Gr, nGr); grow(dGdr, nGr); grow(dGrdxj, 3*nGr);
    const double DX = 2.0/Rc_r;
    for (int j = 0; j < jnum_cur; j++){
      if (rbuf[j] > Rc_r) continue;
      chebyshev(DX*rbuf[j] - 1.0, nGr, &Gr[0], &dGdr[0]);
      double fcj = fcrbuf[j], dfcj = dfcrbuf[j];
      const double *u = &ubuf[3*j];
      for (int n = 0; n < nGr; n++){
        double dGdfc = fcj*dGdr[n]*DX + dfcj*Gr[n];
        for (int i = 0; i < 3; i++) dGrdxj[n*3+i] = dGdfc*u[i];
      }
      for (int n = 0; n < nGr; n++) Gall[n] += fcj*Gr[n];
      double *dGdxj = &dGdx[(std::size_t)j*nGtot*3];
      for (int ni = 0; ni < nGr*3; ni++) dGdxj[ni] += dGrdxj[ni];
      int s = sbuf[j];
      if (s != 0){
        int nstart = nGr+nGa;
        double sfcj = s*fcj;
        for (int n = 0; n < nGr; n++) Gall[nstart+n] += sfcj*Gr[n];
        double *dGs = &dGdx[((std::size_t)j*nGtot + nstart)*3];
        for (int ni = 0; ni < nGr*3; ni++) dGs[ni] += s*dGrdxj[ni];
      }
    }
  }

  void jacobian_ang_direct(double *Gall, double *dGdx){
    grow(Ga, nGa); grow(dGdcos, nGa); grow(dGadxj, 3*nGa); grow(dGadxk, 3*nGa);
    for (int jj = 0; jj < nang; jj++){
      int j = angidx[jj];
      const double *uj = &ubuf[3*j];
      double fcj = fcabuf[j], dfcj = dfcabuf[j], rinvj = rinvbuf[j];
      for (int kk = jj+1; kk < nang; kk++){
        int k = angidx[kk];
        const double *uk = &ubuf[3*k];
        double fck = fcabuf[k], dfck = dfcabuf[k], rinvk = rinvbuf[k];
        double cos_jk = uj[0]*uk[0] + uj[1]*uk[1] + uj[2]*uk[2];
        chebyshev(ang_a*cos_jk + ang_b, nGa, &Ga[0], &dGdcos[0]);
        double fcjk = fcj*fck;
        for (int n = 0; n < nGa; n++) Gall[nGr+n] += fcjk*Ga[n];

        double dcos_dxj[3], dcos_dxk[3];
        for (int i = 0; i < 3; i++) dcos_dxj[i] = (uk[i] - cos_jk*uj[i])*rinvj;
        for (int i = 0; i < 3; i++) dcos_dxk[i] = (uj[i] - cos_jk*uk[i])*rinvk;

        for (int n = 0; n < nGa; n++){
          double dG_fc  = fcjk*dGdcos[n]*ang_a;
          double G_dfcj = dfcj*fck*Ga[n];
          double G_dfck = fcj*dfck*Ga[n];
          for (int i = 0; i < 3; i++) dGadxj[n*3+i] = dG_fc*dcos_dxj[i] + G_dfcj*uj[i];
          for (int i = 0; i < 3; i++) dGadxk[n*3+i] = dG_fc*dcos_dxk[i] + G_dfck*uk[i];
        }

        double *dGdxj = &dGdx[((std::size_t)j*nGtot + nGr)*3];
        for (int ni = 0; ni < nGa*3; ni++) dGdxj[ni] += dGadxj[ni];
        double *dGdxk = &dGdx[((std::size_t)k*nGtot + nGr)*3];
        for (int ni = 0; ni < nGa*3; ni++) dGdxk[ni] += dGadxk[ni];

        int sjk = sbuf[j]*sbuf[k];
        if (sjk != 0){
          int nstart = nGr+nGa+nGr;
          double sfcjk = sjk*fcjk;
          for (int n = 0; n < nGa; n++) Gall[nstart+n] += sfcjk*Ga[n];
          double *dGsj = &dGdx[((std::size_t)j*nGtot + nstart)*3];
          for (int ni = 0; ni < nGa*3; ni++) dGsj[ni] += sjk*dGadxj[ni];
          double *dGsk = &dGdx[((std::size_t)k*nGtot + nstart)*3];
          for (int ni = 0; ni < nGa*3; ni++) dGsk[ni] += sjk*dGadxk[ni];
        }
      }
    }
  }

  // moment evaluation of the angular block including the full Jacobian
  void jacobian_ang_moment(double *Gall, double *dGdx){

    const int W = Pmax + 1;
    const int ang0_off = nGr;
    const int ang1_off = nGr + nGa + nGr;

    descriptor_ang_moment(Gall);   // also leaves M0, M1 in place

    grow(WM0, (std::size_t)W*Nmom); grow(WM1, (std::size_t)W*Nmom);
    for (std::size_t t = 0; t < (std::size_t)W*Nmom; t++){ WM0[t] = 0.0; WM1[t] = 0.0; }
    for (int n = 0; n <= Pmax; n++){
      for (int p = 0; p <= n; p++){
        double a = apc[n*W+p];
        if (a == 0.0) continue;
        for (int e = deg_first[p]; e < deg_last[p]; e++){
          double aC = a*mcoeff[e];
          WM0[(std::size_t)n*Nmom + e] = aC*M0[e];
          if (multi) WM1[(std::size_t)n*Nmom + e] = aC*M1[e];
        }
      }
    }

    grow(acc0, 3*W); grow(acc1, 3*W);
    for (int jj = 0; jj < nang; jj++){
      int j = angidx[jj];
      const double *u = &ubuf[3*j];
      double ux = u[0], uy = u[1], uz = u[2];
      double rinv = rinvbuf[j];
      double fc = fcabuf[j], dfc = dfcabuf[j];

      px[0] = py[0] = pz[0] = 1.0;
      for (int q = 1; q < W; q++){ px[q]=px[q-1]*ux; py[q]=py[q-1]*uy; pz[q]=pz[q-1]*uz; }

      int jspin = sbuf[j];
      bool sp = (jspin != 0);

      for (int t = 0; t < W*3; t++) acc0[t] = 0.0;
      if (sp) for (int t = 0; t < W*3; t++) acc1[t] = 0.0;

      for (int e = 0; e < Nmom; e++){
        int a = mx[e], b = my[e], c = mz[e];
        double mono = px[a]*py[b]*pz[c];
        double gux = (a>0) ? a*px[a-1]*py[b]*pz[c] : 0.0;
        double guy = (b>0) ? b*px[a]*py[b-1]*pz[c] : 0.0;
        double guz = (c>0) ? c*px[a]*py[b]*pz[c-1] : 0.0;
        double udotgu = ux*gux + uy*guy + uz*guz;
        double grx = (gux - ux*udotgu)*rinv;
        double gry = (guy - uy*udotgu)*rinv;
        double grz = (guz - uz*udotgu)*rinv;
        double GHx = dfc*mono*ux + fc*grx;
        double GHy = dfc*mono*uy + fc*gry;
        double GHz = dfc*mono*uz + fc*grz;
        for (int n = mdeg[e]; n <= Pmax; n++){
          double w0 = WM0[(std::size_t)n*Nmom + e];
          acc0[n*3+0] += w0*GHx; acc0[n*3+1] += w0*GHy; acc0[n*3+2] += w0*GHz;
          if (sp){
            double w1 = WM1[(std::size_t)n*Nmom + e]*jspin;
            acc1[n*3+0] += w1*GHx; acc1[n*3+1] += w1*GHy; acc1[n*3+2] += w1*GHz;
          }
        }
      }

      double *dg0 = &dGdx[((std::size_t)j*nGtot + ang0_off)*3];
      double sfd = fc*dfc;
      for (int n = 0; n <= Pmax; n++){
        double s = Pn1[n]*sfd;
        dg0[n*3+0] += acc0[n*3+0] - s*ux;
        dg0[n*3+1] += acc0[n*3+1] - s*uy;
        dg0[n*3+2] += acc0[n*3+2] - s*uz;
      }
      if (sp){
        double *dg1 = &dGdx[((std::size_t)j*nGtot + ang1_off)*3];
        double sfd1 = (double)jspin*jspin*fc*dfc;
        for (int n = 0; n <= Pmax; n++){
          double s = Pn1[n]*sfd1;
          dg1[n*3+0] += acc1[n*3+0] - s*ux;
          dg1[n*3+1] += acc1[n*3+1] - s*uy;
          dg1[n*3+2] += acc1[n*3+2] - s*uz;
        }
      }
    }
  }

  public:

  SFB(){}
  SFB(int nenv, int nelements, const std::vector<int> &lmap,
      double Rc_max,double Rc_r,double Rc_a,
      int nGtot, int nGr, int nGa,
      int version){

    set_envtype(nenv, nelements, lmap);
    set_Rc(Rc_max, Rc_r, Rc_a);
    set_nG(nGtot, nGr, nGa);
    set_version(version);

  }

  ~SFB(){}

  int get_nG(){return nGtot;}
  int get_nGr(){return nGr;}
  int get_nGa(){return nGa;}
  double get_Rc_max(){return Rc_max;}
  double get_Rc_r(){return Rc_r;}
  double get_Rc_a(){return Rc_a;}

  // DIRECT / MOMENT / AUTO selection of the angular evaluator.  Not exposed
  // to the LAMMPS input syntax; public for tests and benchmarks.
  void set_angular_eval_mode(int mode){ ang_eval_mode = mode; }
  int  get_moment_threshold() const { return moment_threshold; }
  int  get_Nmom() const { return Nmom; }

  // true if o gives exactly the same descriptor for every configuration
  // (used to share the descriptor between several ANN models)
  bool same_descriptor(const SFB &o) const {
    return aenet_ver == o.aenet_ver && fctype_r == o.fctype_r && fctype_a == o.fctype_a
        && h_r == o.h_r && h_a == o.h_a
        && Rc_r == o.Rc_r && Rc_a == o.Rc_a && Rc_max == o.Rc_max
        && nGtot == o.nGtot && nGr == o.nGr && nGa == o.nGa
        && multi == o.multi && nenv == o.nenv && nelements == o.nelements
        && env_map == o.env_map && spin == o.spin
        && ang_a == o.ang_a && ang_b == o.ang_b;
  }

  // read-only access to the parameters (used by the KOKKOS/GPU version)
  int    get_fctype_r() const { return fctype_r; }
  int    get_fctype_a() const { return fctype_a; }
  double get_h_r() const { return h_r; }
  double get_h_a() const { return h_a; }
  double get_ang_a() const { return ang_a; }
  double get_ang_b() const { return ang_b; }
  bool   get_multi() const { return multi; }
  int    get_Pmax() const { return Pmax; }
  bool   get_moment_ready() const { return moment_ready; }
  // spin of a neighbour of LAMMPS element t (0: none / not multi)
  int    get_spin_of(int t) const { return ispin_of(this, t); }
  const std::vector<int>    &get_mx() const { return mx; }
  const std::vector<int>    &get_my() const { return my; }
  const std::vector<int>    &get_mz() const { return mz; }
  const std::vector<int>    &get_mdeg() const { return mdeg; }
  const std::vector<double> &get_mcoeff() const { return mcoeff; }
  const std::vector<double> &get_apc() const { return apc; }
  const std::vector<double> &get_Pn1() const { return Pn1; }

  // ---- fast path: prepare -> descriptor -> (ANN) -> force ----

  void prepare(int jnum, const double *x, const double *rsq, const int *type){
    prepare_geometry(jnum, x, rsq, type);
  }

  // Gall is overwritten
  void descriptor(double *Gall){
    for (int n = 0; n < nGtot; n++) Gall[n] = 0.0;
    descriptor_rad(Gall);
    if (use_moment) descriptor_ang_moment(Gall);
    else            descriptor_ang_direct(Gall);
  }

  // f[3*j+i] -= sum_n dEdG[n] dG_n/dx_j,i  for the configuration given to
  // the last prepare() / descriptor() call
  void force(const double *dEdG, double *f){
    force_rad(dEdG, f);
    if (use_moment) force_ang_moment(dEdG, f);
    else            force_ang_direct(dEdG, f);
  }

  // ---- backward compatible interfaces (results are accumulated) ----

  void compute(int jnum, double *x, double *rsq, int *type, double *Gall, double *dGdx){
    prepare_geometry(jnum, x, rsq, type);
    jacobian_rad(Gall, dGdx);
    if (use_moment){
      jacobian_ang_moment(Gall, dGdx);
    } else {
      jacobian_ang_direct(Gall, dGdx);
    }
  }

  void compute(int jnum, double *x, double *rsq, int *type, double *Gall){
    prepare_geometry(jnum, x, rsq, type);
    descriptor_rad(Gall);
    if (use_moment) descriptor_ang_moment(Gall);
    else            descriptor_ang_direct(Gall);
  }

};

#endif
