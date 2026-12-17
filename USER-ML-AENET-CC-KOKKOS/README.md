# USER-ML-AENET-CC-KOKKOS

KOKKOS (GPU) version of `pair_style aenet/cc`: `pair_style aenet/cc/kk`.

All steps of the potential (neighbour selection, Chebyshev descriptor, ANN,
forces, virial) run on the device; atoms, neighbour lists and forces stay on
the GPU for the whole run.

Requires the **KOKKOS** package and the **USER-ML-AENET-CC** package (the
parameter files are read by USER-ML-AENET-CC).

## Install (make)
```
cp -r ./aenetcc-pre/USER-ML-AENET-CC        ./lammps-stable_2Aug2023/src/
cp -r ./aenetcc-pre/USER-ML-AENET-CC-KOKKOS ./lammps-stable_2Aug2023/src/
cd ./lammps-stable_2Aug2023/src/
make yes-kokkos
make yes-user-ml-aenet-cc
make yes-user-ml-aenet-cc-kokkos
make kokkos_cuda_mpi            # set KOKKOS_ARCH in MAKE/OPTIONS/Makefile.kokkos_cuda_mpi
```
Set `KOKKOS_ARCH` for your GPU (e.g. `Volta70`, `Ampere80`, `Ampere86`, `Hopper90`).
To remove KOKKOS later, run `make no-user-ml-aenet-cc-kokkos` first.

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

Compile-time limits (`-D` in `CCFLAGS`):
`AENETKK_MAXCHEB` (default 32) maximum number of radial / angular Chebyshev terms,
`AENETKK_MOMBLOCK` (default 32) neighbours per shared-memory block of the moment path,
`AENETKK_SCRATCH_L0_MAX` (default 32768) per-team scratch bytes above which global (level 1) scratch is used.

## Notes
- Double precision only.
- `aenet/cc/kk/host` in a GPU build runs the CPU implementation (`aenet/cc`).
  In a host-only KOKKOS build (OpenMP) the Kokkos kernels run on the CPU; for
  CPU runs `aenet/cc` with MPI is usually as fast or faster.
- Results agree with `aenet/cc` to floating point roundoff (energy, forces,
  per-atom energy and virial).
