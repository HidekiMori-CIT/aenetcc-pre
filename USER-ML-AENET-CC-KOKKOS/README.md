# USER-ML-AENET-CC-KOKKOS

KOKKOS (GPU) version of `pair_style aenet/cc`: `pair_style aenet/cc/kk`.

All steps of the potential (neighbour selection, Chebyshev descriptor, ANN,
forces, virial) run on the device; atoms, neighbour lists and forces stay on
the GPU for the whole run.

Requires the **KOKKOS** package and the **USER-ML-AENET-CC** package (the
parameter files are read by USER-ML-AENET-CC).

## Supported LAMMPS versions
- stable 22Jul2025 (update6), make or CMake, Kokkos 4.x
- stable 30Sep2026 (update2), CMake only, Kokkos 5.x (C++20)

The source detects the LAMMPS KOKKOS API at compile time (old `X_FLOAT/F_FLOAT`
types, or `KK_FLOAT/KK_ACC_FLOAT` types of LAMMPS with the `KOKKOS_PREC` option).
Only double precision is supported (`KOKKOS_PREC=double`, the default).

## Install (make, LAMMPS 22Jul2025)
```
cp -r ./aenetcc-pre/USER-ML-AENET-CC        ./lammps-22Jul2025/src/
cp -r ./aenetcc-pre/USER-ML-AENET-CC-KOKKOS ./lammps-22Jul2025/src/
cd ./lammps-22Jul2025/src/
make yes-kokkos
make yes-user-ml-aenet-cc
make yes-user-ml-aenet-cc-kokkos
make kokkos_cuda_mpi            # set KOKKOS_ARCH in MAKE/OPTIONS/Makefile.kokkos_cuda_mpi
```
Set `KOKKOS_ARCH` for your GPU (e.g. `Volta70`, `Ampere80`, `Ampere86`, `Hopper90`).
To remove KOKKOS later, run `make no-user-ml-aenet-cc-kokkos` first.

## Install (CMake, LAMMPS 30Sep2026 and 22Jul2025)
KOKKOS can no longer be built with make in LAMMPS 30Sep2026. With CMake, copy
the source files (not the package directories) into the LAMMPS tree; CMake
then registers `aenet/cc` (all `src/*.cpp`) and `aenet/cc/kk` (KOKKOS styles
whose base style `pair_aenet_cc.h` exists in `src/`) automatically.
```
cd ./lammps-30Sep2026
cp ../aenetcc-pre/USER-ML-AENET-CC/*.h ../aenetcc-pre/USER-ML-AENET-CC/*.cpp src/
cp ../aenetcc-pre/USER-ML-AENET-CC-KOKKOS/pair_aenet_cc_kokkos.* src/KOKKOS/
mkdir build && cd build
cmake ../cmake -D PKG_KOKKOS=on -D Kokkos_ENABLE_CUDA=on -D Kokkos_ARCH_AMPERE80=on \
      -D CMAKE_CXX_STANDARD=20 -D BUILD_MPI=on -D CMAKE_BUILD_TYPE=Release
cmake --build . -j 8
```
- 30Sep2026 (Kokkos 5) needs C++20 (`-D CMAKE_CXX_STANDARD=20`), and for CUDA
  a CUDA toolkit supported by Kokkos 5. For 22Jul2025, C++17 is sufficient.
- CMake refuses a `src/` directory that was used for a make build: run
  `make -C src purge` (or use a fresh copy) first.
- For a CPU (OpenMP) KOKKOS build use `-D Kokkos_ENABLE_OPENMP=on` instead of the CUDA options.

## Run
```
mpirun -np 1 lmp -k on g 1 -sf kk -pk kokkos newton on neigh half -in in.lammps
```
With `-sf kk`, `pair_style aenet/cc` in the input becomes `aenet/cc/kk`.
`newton on` and `neigh half` are required (as for `pace/kk`).

## Syntax
```
pair_style aenet/cc/kk [aenet/cc options] [chunksize N] [TeamSize N] [Angular auto|direct|moment]
pair_coeff * * vXX elem1 elem2 ... file_mask type1 type2 ...
```
All options of `aenet/cc` (`Eshifted`, `Alchemic`, `Econnect`, `Invalpha`, `Format`, `FileSet`)
are supported. With `FileSet`, all files of an element must share one descriptor
setup (the descriptor and force kernels run once, the networks are summed);
otherwise use `aenet/cc`.

| option | default | meaning |
|---|---|---|
| `chunksize N` | 4096 | atoms processed per kernel launch. Larger is faster but needs more GPU memory (about 130 B x neighbours per atom, e.g. 4096 x 300 neighbours = 160 MB). |
| `TeamSize N` | 64 | GPU threads per atom (team). Try 32, 64, 128. |
| `Angular` | auto | angular descriptor: `direct` pair loop O(z^2), `moment` Cartesian-moment factorization O(z), `auto` chooses by neighbour count. The best switching point on a GPU depends on the GPU; compare `direct` and `moment` for your system. |

Compile-time limits (`-D` in `CCFLAGS`, or `-D CMAKE_CXX_FLAGS=-DAENETKK_MAXCHEB=48` with CMake):
`AENETKK_MAXCHEB` (default 32) maximum number of radial / angular Chebyshev terms,
`AENETKK_MOMBLOCK` (default 32) neighbours per shared-memory block of the moment path,
`AENETKK_SCRATCH_L0_MAX` (default 32768) per-team scratch bytes above which global (level 1) scratch is used.

## Notes
- Double precision only (with `KOKKOS_PREC=single` or `mixed` the build stops with an error).
- `aenet/cc/kk/host` in a GPU build runs the CPU implementation (`aenet/cc`).
  In a host-only KOKKOS build (OpenMP) the Kokkos kernels run on the CPU; for
  CPU runs `aenet/cc` with MPI is usually as fast or faster.
- Results agree with `aenet/cc` to floating point roundoff (energy, forces,
  per-atom energy and virial).
