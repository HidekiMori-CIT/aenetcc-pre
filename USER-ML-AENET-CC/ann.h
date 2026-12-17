#ifndef ANN_H
#define ANN_H

#include <vector>
#include <cmath>
#include <cstdlib>
#include <iostream>

// Feed-forward artificial neural network (aenet layout).
//
// All weights and work arrays are stored as flat std::vector buffers that are
// allocated once in the constructor, so compute() does not allocate memory.
// Works with C++11 and later.

class ANN {

  int nlayers  = 0;
  int nn_input = 0;

  std::vector<int> nnodes;            // nodes of layer l (l = 0 .. nlayers-1)
  std::vector<int> activation_ftype;  // activation of layer l
  std::vector<int> node_offset;       // offset of layer l in alpha/sigma/delta

  std::vector<double> Wb;             // [n*(nin+1)]: bias, w_1 ... w_nin
  std::vector<double> TW;             // transposed weights without bias
  int TW_size = 0;

  std::vector<double> Gscale;
  std::vector<double> Gshift;

  // work buffers
  std::vector<double> G;              // scaled input
  std::vector<double> alpha;          // node values
  std::vector<double> sigma;          // node derivatives
  std::vector<double> delta;          // back-propagated values

  static inline void activation(int f_a, double x, double &value, double &deriv)
  {

    const double a = 1.7159;
    const double b = 0.666666666666667;
    const double c = 0.1;
    const double beta = 1.0;
    const double eps = 0.25/4.0;

    double y, dy;

    switch (f_a) {
    case 0:
      y  = x;
      dy = 1.0;
      break;
    case 1:
      y  = tanh(x);
      dy = 1.00 - y*y;
      break;
    case 2:
      y  = 1.00/(1.00 + exp(-x));
      dy = y*(1.00 - y);
      break;
    case 3: {
      double tanhbx = tanh(b*x);
      y  = a*tanhbx;
      dy = a*(1.0 - tanhbx*tanhbx)*b;
      break;
    }
    case 4: {
      double tanhbx = tanh(b*x);
      y  = a*tanhbx + c*x;
      dy = a*(1.0 - tanhbx*tanhbx)*b + c;
      break;
    }
    case 5: {
      double sigmoid_bx = 1.0/(1.0 + exp(-beta*x));
      y  = x*sigmoid_bx;
      dy = beta*y + sigmoid_bx*(1.0 - beta*y);
      break;
    }
    case 6: {
      double ex  = exp(x);
      double e2x = ex*ex;
      double softplus_x = log(1.0 + ex);
      y  = x*tanh(softplus_x);
      double omega = 4.0*(x + 1.0) + 4.0*e2x + e2x*ex + ex*(4.0*x + 6.0);
      double dlt   = 2.0*ex + e2x + 2.0;
      dy = ex*omega/(dlt*dlt);
      break;
    }
    case 7: {
      y  = 0.5*(x + sqrt(x*x + 4.0*eps));
      double ysq = y*y;
      dy = ysq/(ysq + eps);
      break;
    }
    default:
      y  = 0.0;
      dy = 0.0;
    }

    value = y;
    deriv = dy;
  }

  // feed forward with the scaled input already stored in G
  void feedforward()
  {
    const int nG = nn_input;

    // input G (layer0) to hidden layer1
    {
      double *a = &alpha[node_offset[0]];
      double *s = &sigma[node_offset[0]];
      const int ft = activation_ftype[0];
      for (int n = 0; n < nnodes[0]; n++) {
        const double *w = &Wb[n*(nG+1)];
        double zeta = w[0];
        for (int i = 0; i < nG; i++) zeta += w[1+i]*G[i];
        activation(ft, zeta, a[n], s[n]);
      }
    }

    // hidden layers ~ output layer
    int k = (nG+1)*nnodes[0];
    for (int l = 1; l < nlayers; l++) {
      const int nin = nnodes[l-1];
      const double *ain = &alpha[node_offset[l-1]];
      double *a = &alpha[node_offset[l]];
      double *s = &sigma[node_offset[l]];
      const int ft = activation_ftype[l];
      for (int n = 0; n < nnodes[l]; n++) {
        const double *w = &Wb[k + n*(nin+1)];
        double zeta = w[0];
        for (int j = 0; j < nin; j++) zeta += w[1+j]*ain[j];
        activation(ft, zeta, a[n], s[n]);
      }
      k += (nin+1)*nnodes[l];
    }
  }

  void set_ann(const std::vector<int> &nn, const std::vector<int> &f_a, const std::vector<double> &Wb_0){

    nlayers  = (int)nn.size() - 1;
    nn_input = nn[0];

    nnodes.assign(nlayers, 0);
    activation_ftype.assign(nlayers, 0);
    node_offset.assign(nlayers, 0);
    int ntot = 0;
    for (int l = 0; l < nlayers; l++){
      nnodes[l] = nn[l+1];
      activation_ftype[l] = f_a[l];
      node_offset[l] = ntot;
      ntot += nnodes[l];
    }

    alpha.assign(ntot, 0.0);
    sigma.assign(ntot, 0.0);
    delta.assign(ntot, 0.0);
    G.assign(nn_input, 0.0);

    int Wb_size = 0;
    TW_size = 0;
    for (int l = 0; l < nlayers; l++){
      Wb_size += (nn[l]+1)*nnodes[l];
      TW_size += nn[l]*nnodes[l];
    }

    if(Wb_size != (int)Wb_0.size()){
      std::cout<<"# of elements of Wb is different from input Wb"<<std::endl;
      std::exit(1);
    }

    Wb = Wb_0;
    TW.assign(TW_size, 0.0);

    int shift = 0;
    int TW_shift = 0;
    for (int l = 0; l < nlayers; l++){
      for (int i = 0; i < nn[l]; i++){
        for (int j = 0; j < nnodes[l]; j++){
          TW[i*(nnodes[l]) + j + TW_shift] = Wb[j*(1+nn[l]) + 1 + i + shift];
        }
      }
      shift += nn[l]*nnodes[l] + nnodes[l];
      TW_shift += nn[l]*nnodes[l];
    }

  }

  void set_scale(int nG, const double *scale, const double *shift){

    //# of array elements check
    if(nG != nn_input){
      std::cout<<"# of elements of G is different from # of elements of input layer"<<std::endl;
      std::exit(1);
    }

    Gscale.assign(scale, scale + nG);
    Gshift.assign(shift, shift + nG);

  }

  public:

  ANN(){}

  ANN(const std::vector<int> &nnodes, const std::vector<int> &f_a, const std::vector<double> &Wb,
      int nGtot, const double *Gscale, const double *Gshift){
    set_ann(nnodes, f_a, Wb);
    set_scale(nGtot, Gscale, Gshift);
  }

  ~ANN(){}

  int get_n_input() const {return nn_input;}

  // read-only access to the parameters (used by the KOKKOS/GPU version)
  int get_nlayers() const {return nlayers;}                              // without input layer
  const std::vector<int>    &get_nnodes() const {return nnodes;}         // nodes of layer 0..nlayers-1
  const std::vector<int>    &get_activation() const {return activation_ftype;}
  const std::vector<double> &get_Wb() const {return Wb;}
  const std::vector<double> &get_TW() const {return TW;}
  const std::vector<double> &get_Gscale() const {return Gscale;}
  const std::vector<double> &get_Gshift() const {return Gshift;}

  // energy E and dE/dG0 (dEdG is overwritten)
  void compute(const double *G0, double &E, double *dEdG)
  {

    const int nG = nn_input;

    //scaling
    for (int i = 0; i < nG; i++) G[i] = Gscale[i]*(G0[i] - Gshift[i]);

    feedforward();

    //set atomic energy
    const int lo = nlayers - 1;
    E = alpha[node_offset[lo]];

    // feedback
    for (int n = 0; n < nnodes[lo]; n++) delta[node_offset[lo] + n] = sigma[node_offset[lo] + n];

    int k = TW_size;
    for (int l = nlayers-1; l > 0; l--) {
      const int nout = nnodes[l];
      k -= nnodes[l-1]*nout;
      const double *dout = &delta[node_offset[l]];
      double *din = &delta[node_offset[l-1]];
      const double *sg = &sigma[node_offset[l-1]];
      for (int n = 0; n < nnodes[l-1]; n++) {
        const double *tw = &TW[k + n*nout];
        double sum = 0.0;
        for (int j = 0; j < nout; j++) sum += tw[j]*dout[j];
        din[n] = sum*sg[n];
      }
    }

    //set dEdG (with input scaling)
    const int n0 = nnodes[0];
    const double *d0 = &delta[node_offset[0]];
    for (int i = 0; i < nG; i++){
      const double *tw = &TW[i*n0];
      double sum = 0.0;
      for (int j = 0; j < n0; j++) sum += tw[j]*d0[j];
      dEdG[i] = Gscale[i]*sum;
    }

  }

  // energy only
  void compute(const double *G0, double &E)
  {

    const int nG = nn_input;

    //scaling
    for (int i = 0; i < nG; i++) G[i] = Gscale[i]*(G0[i] - Gshift[i]);

    feedforward();

    //set atomic energy
    E = alpha[node_offset[nlayers - 1]];

  }

};

#endif
