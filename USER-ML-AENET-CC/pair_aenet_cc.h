#ifdef PAIR_CLASS
// clang-format off
PairStyle(aenet/cc,Pair_AENET_CC);
// clang-format on
#else

#ifndef PAIR_AENET_CC_H
#define PAIR_AENET_CC_H

#include "pair.h"

#include <memory>
#include <vector>

#include "aenet_cc.h"
#include "weight_functions.h"

namespace LAMMPS_NS {

class Pair_AENET_CC : public Pair {
 protected:

   virtual void allocate();

   // raw pointers (freed in the destructor unless copymode): the class is
   // copied by value as a Kokkos functor in the KOKKOS version
   AENETCC *pot = nullptr;
   bool Eshifted_on = false;
   double Eshifted = 0.0;

   bool *skip = nullptr;
   bool Alchemic_on = false;

   Weight_Functions *EW_Function = nullptr;
   bool Econnect_on = false;

   int file_format = AENETCC::FMT_AUTO;

   // FileSet: file_mask of pair_coeff is a list of file masks
   bool fileset_on = false;
   std::vector<std::string> read_fileset(const std::string &);

   // per-atom work buffers (grown on demand)
   std::vector<int>    indx_j;
   std::vector<int>    type_j;
   std::vector<double> x_j;
   std::vector<double> rsq_j;
   std::vector<double> f_j;

 public:
  Pair_AENET_CC(class LAMMPS *);
  ~Pair_AENET_CC() override;
  void compute(int, int) override;
  void settings(int, char **) override;
  void coeff(int, char **) override;
  void init_style() override;
  double init_one(int, int) override;


};

}

#endif
#endif

/* ERROR/WARNING messages:


*/
