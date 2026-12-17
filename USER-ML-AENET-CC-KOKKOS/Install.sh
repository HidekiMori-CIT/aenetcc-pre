# Install/unInstall package files in LAMMPS
# mode = 0/1/2 for uninstall/install/update
#
# Requires the KOKKOS package and the USER-ML-AENET-CC package:
#   make yes-kokkos
#   make yes-user-ml-aenet-cc
#   make yes-user-ml-aenet-cc-kokkos

mode=$1

if (test $mode = 1) then
  if (test ! -e ../kokkos.h) then
    echo "USER-ML-AENET-CC-KOKKOS requires the KOKKOS package (make yes-kokkos)"
    exit 1
  fi
  if (test ! -e ../pair_aenet_cc.h) then
    echo "USER-ML-AENET-CC-KOKKOS requires the USER-ML-AENET-CC package (make yes-user-ml-aenet-cc)"
    exit 1
  fi
fi

action () {
  if (test $mode = 0) then
    rm -f ../$1
  elif (! cmp -s $1 ../$1) then
    cp $1 ..
    if (test $mode = 2) then
      echo "  updating src/$1"
    fi
  fi
}

action pair_aenet_cc_kokkos.cpp
action pair_aenet_cc_kokkos.h
