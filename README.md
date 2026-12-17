# Update
2026/12/18: USER-ML-AENET-CC-KOKKOS builds with LAMMPS stable 22Jul2025 and 30Sep2026 (CMake procedure in USER-ML-AENET-CC-KOKKOS/README.md).

2026/12/17: Add `FileSet` option: several parameter files per element (energies and forces summed; descriptors shared between files with the same descriptor setup). AENETCC provides per-file and summed energies/forces (`compute_each`, `compute`).

2026/12/17: Add USER-ML-AENET-CC-KOKKOS (pair_style aenet/cc/kk, GPU version by KOKKOS). See USER-ML-AENET-CC-KOKKOS/README.md.

2026/12/16: Integrate improved USER-ML-AENET-CC (C++11/C++17 single source).
- Replace aenet_pot.h by aenet_cc.h (class AENETCC). Potential files are read in binary or ASCII form (aenet_ascii.h). Two ASCII layouts are distinguished: the one written by `tools/nnASCII2bin.f90` of [aenet-PyTorch](https://github.com/atomisticnet/aenet-PyTorch) and the aenet standard ASCII layout (`save_Network_ASCII`/`save_Setup_ASCII`/`save_TrnSet_info_ASCII` of aenet). The format is detected automatically or chosen by the `Format` option.
- Forces are evaluated by direct contraction of dE/dG with the descriptor derivatives (no Jacobian is stored), and no memory is allocated inside the force loop.
- The angular Chebyshev descriptor is evaluated by Cartesian moment factorization (O(z)) instead of the pair loop (O(z^2)) when the number of neighbors is large. Both paths give the same descriptor to roundoff; the switch is automatic.
- New pair_style options: `Eshifted [value]` (value is optional, default 0.0), `Invalpha value` (inverse decay length used by Econnect, default 10.0).
- Fix MPI broadcast of envtypes (MPI_CHAR) and atom types mapped to NULL.

2024/07/23: Add Fe05_zbl.   
2024/07/23: Rename pair_aenetcc.* pair_aenet_cc.* and add weight_functions.h.  
2024/03/16: Update pair_aenetcc.* and aenet_sfb.h.  

# Installation
0. This manual explains only clean install case using gnu g++, gfortran, and openmpi under linux OS.

2. Clone this package to your appropriate directory.
``` 
git clone https://github.com/HidekiMori-CIT/aenetcc-pre.git
```

2. Download and unpack LAMMPS package (currently stable_2Aug2023.tar.gz) from Github to same directory of aenetcc-pre:  
``` 
wget https://github.com/lammps/lammps/archive/refs/tags/stable_2Aug2023.tar.gz
tar -xvzf stable_2Aug2023.tar.gz
``` 

3. Copy USER-ML-AENET-CC/ in aenetcc-pre/ to lammps-stable_2Aug2023/src/ and complie LAMMPS with aenet-cc module.
```
cp -r ./aenetcc-pre/USER-ML-AENET-CC/ ./lammps-stable_2Aug2023/src/  
cd ./lammps-stable_2Aug2023/src/  
make yes-user-ml-aenet-cc
make mpi
```
_note_: If you use intel compiler, replace mpi to icc_openmpi. Other compile option of LAMMPS, please see LAMMPS manual.

# Usage
```
pair_style aenet/cc [Eshifted [value]] [Alchemic] [Econnect R0 R1] [Invalpha value] [Format fmt] [FileSet]
pair_coeff * * vXX elem1 elem2 ... file_mask type1 type2 ...
```
- `vXX`: descriptor version (`v-1`, `v00` ... `v04`).
- `file_mask`: potential file of element X is `X.file_mask`, or `file_mask` with `**` replaced by X.
- `Eshifted [value]`: atomic energy is shifted so that an isolated atom has energy `value`.
- `Alchemic`: atoms of elements without a potential file are skipped as central atoms.
- `Format fmt`: format of the potential files. `auto` (default): `binary`/`ascii` in the file name, otherwise detected from the file contents. `binary`: Fortran unformatted (aenet `.nn`). `ascii`: text file, layout detected. `pytorch`: text file written by aenet-PyTorch `nnASCII2bin.f90 --to-ascii` (or by aenet-PyTorch). `aenet`: aenet standard ASCII layout. The file and format used are written to the log.
- `FileSet`: `file_mask` of `pair_coeff` is a text file listing file masks (one per line, `#` comment). All listed parameter files are loaded for every element and the energies and forces are summed. Models with the same descriptor setup share the descriptor computation. `Eshifted` and `Econnect` act on the sum. Files missing for some, but not all, masks of an element is an error.
- `Econnect R0 R1`: smooth switching of the ANN energy between R0 and R1 (to be combined with e.g. zbl by `hybrid/overlay`).

The package compiles with C++11 or later.

# Citing of this package and ANN potential
[1] H. Mori and T. Ozaki, Phys. Rev. Mater., **4**, 040601 (2020).  
[2] H. Mori, _et. al._, Phys. Rev. Matter., **7**, 063605 (2023).  
[3] AccelNet: Y. Nagai, “AccelNet: Exact backward-compatible acceleration of polynomial angular descriptors through Cartesian moment factorization,” arXiv:2608.03280 [cond-mat.mtrl-sci] (2026), doi:10.48550/arXiv.2608.03280.
