## Yambo 5.3 with exchange-correlation kernels from the BSE

This version of [Yambo](https://www.yambo-code.eu/) builds, from a Bethe-Salpeter (BSE) calculation, the
TDDFT exchange-correlation kernel f<sub>xc</sub>(q; G, G') that makes TDDFT (Casida) reproduce that BSE:
either the exact, frequency-dependent kernel f<sub>xc</sub> = &chi;<sub>0</sub><sup>-1</sup> &minus; P<sup>-1</sup>,
or the static Nanoquanta kernel. The kernel is written to `ndb.Chi`; a TDDFT run of Yambo can use it, and it
can be converted for other codes. It was developed for excitons, and later trions, in monolayer
transition-metal dichalcogenides (WS<sub>2</sub>, WSe<sub>2</sub>).

It is Yambo 5.3 (upstream branch `5.3`, commit `b10d8db85`) plus the additions below. Without the new
inputs, optical (q = 0) results are those of Yambo 5.3.

### Documentation

- **[Input reference](doc/yambo_input_reference.html)** (`doc/yambo_input_reference.html`): every input used
  for GW, BSE and TDDFT, a cheat sheet of calculation types, the kernel inputs of this version, which kernel
  does what, and an example workflow GW &rarr; BSE &rarr; TDDFT kernel. GitHub shows HTML files as source:
  download the file and open it in a browser.
- Unit tests: `tests/chi_dynamic/README.md`, `tests/chi_fxc_fourier/README.md`.
- Everything else (installation, GW and BSE in general): the Yambo [wiki](https://www.yambo-code.eu/wiki/).

### Quick start: a kernel from a BSE, then TDDFT with it

1. **BSE with the export.** A normal BSE input (`optics`, `bse`, `bss`, `BSKmod= "SEX"`, `BSSmod= "d"`) plus:
   ```
   BSEChiOut= "nqs-res"        # static Nanoquanta kernel (TDA); "exc"/"full"/"nqs" need BSEmod= "coupling"
   BSENGexx= 1200 RL
   BSENGfxc= 1200 RL           # G vectors of the kernel (here the same as the exchange)
   ```
   `yambo -F bse_export.in -J kx` writes `kx/ndb.Chi` (and one `ndb.Chi_fragment_<q>` per q). The report gives
   the rank of the pair functions and the residual of the kernel.
2. **TDDFT (Casida) with the kernel.** Copy `kx/ndb.Chi*` into a new folder (e.g. `kchi/`: the TDDFT run must
   not find the BSE kernel of the export job), and run the same input with `BSKmod= "CHI"` instead of `"SEX"`
   and without `BSEChiOut`:
   `yambo -F casida.in -J cas,kchi`.

Both runs use one MPI task: give them OpenMP threads (e.g. `K_Threads= 48`).

### New inputs

| Input | Run | What it does |
|---|---|---|
| `BSEChiOut` | BSE (`BSKmod= "SEX"` or `"Hartree"`) | Writes `ndb.Chi`: `"exc"` exact kernel (QP reference bubble), `"full"` exact kernel (KS reference bubble), `"nqs"`/`"nqs-res"` static Nanoquanta kernel (coupled or TDA). Default `"none"`. |
| `BSEChiSolver` | BSE with `BSEChiOut` | BSE response by one solve per frequency (`"solve"`, default) or one diagonalization (`"diago"`). |
| `ChiRcondMin` | BSE with `BSEChiOut` | Smallest reciprocal condition number accepted for the inverted responses. |
| `BSKmod= "CHI"` | TDDFT (Casida) | Uses the static kernel of `ndb.Chi`, projected on the BSE transitions. |
| `BSEChiDyn` | with `BSKmod= "CHI"` | Frequency-dependent f<sub>xc</sub>(&omega;) from a real-axis `ndb.Chi`, one solve per BSE frequency. |
| `BSEGinplane` | both | Exchange and f<sub>xc</sub> on the in-plane G (G<sub>z</sub> = 0) only, for layers in the xy plane. |
| `BSENGfxc` | both | Number of G vectors of f<sub>xc</sub> (upstream input, used here). |
| `BSEWWind` | BSE | Window model of W: W is computed only for the transitions within this energy of the lowest one, between them and the rest, and on the diagonal. A cheaper, approximate BSE. |

Checked at the start of the run: the export needs the exchange (`Lkind= "bar"` or `"full"`) and
`BSSmod= "d"`; `"full"` stops with QP corrections on partly filled bands (use `"exc"`); the export,
`BSKmod= "CHI"` and `BSEChiDyn` run on CPU with one MPI task. The static Nanoquanta kernel reproduces the W
part of the BSE exactly only when the rank of the pair functions equals the number of transitions; the report
gives the rank and the residual and warns when the residual is large.

### Fixes to Yambo 5.3

- BSE crash or NaN with gfortran 13 at -O3 (SEX kernel): an `intent(out)` that should be `intent(in)` in
  `fill_indexes` (as upstream 81d6a687d).
- `Lkind` per q as on the upstream development line; with coupling at finite q the anti-resonant block is
  built explicitly (deriving it from the resonant one is exact only at q = 0). Optical results are unchanged.
- MPI barriers around the `ndb.cutoff` write; RIM-W arrays freed between a GW and a BSE in the same job.
- The BSE report lists the lowest excitations, their strengths, the gap of the BSE window and the binding
  energies. ypp takes `RandQpts`/`RandGvec`, so it reads a BSE built with RIM, and its amplitude run also
  writes the sorted energies and strengths.

### Tests

Standalone Fortran with LAPACK/BLAS (no Yambo build needed): `tests/chi_dynamic`
(`python run_tests.py --fc gfortran`, add `--openmp` for the threaded loop) and `tests/chi_fxc_fourier`
(`python run_tests.py --fc gfortran`).

### Authors and contact

Adolfo Partida (University of Central Florida), with AI assistance (Claude Code). <!-- group, advisor, contact, how to cite: to be filled in -->

---

## Yambo
This is the distribution of the Yambo code.
Yambo doesn't stand for anything like "Yet Another Many-Body cOde", for instance.  Unless you really want it to. 

## yambo-fxc: what this version adds to Yambo 5.3
This is Yambo 5.3 (upstream tip b10d8db85) with the additions below. Without the new inputs,
optical (q=0) results are those of stock 5.3, and the BSE report (r- file) gets a few more lines.
BSE results at finite q change: the Lkind default and, with coupling, the anti-resonant block
(both below).

### Fixes to the BSE and RIM
- **BSE crash/NaN with gfortran 13 at -O3** (SEX kernel): `fill_indexes` declared an input as
  `intent(out)`. Same fix as upstream 81d6a687d.
- **Lkind per q** (as on the upstream development line): `"default"` is `bar` at q=1 and `full`
  at q/=1, and `"tilde"` runs.
- **Finite q with coupling:** the anti-resonant block is built explicitly. Deriving it from the
  resonant one is exact only at q=0 (3-7% off for monolayer hBN at q=(0,1/6,0)). At the optical q
  nothing changes.
- **Coulomb cutoff with MPI:** barriers around the `ndb.cutoff` write, so no task reads the file
  while it is being written.
- **RIM-W:** a GW and a BSE in the same job no longer fail on the second allocation.

### BSE report and ypp
- **BSE report:** the r- file lists the lowest excitation energies and their relative optical
  strengths, the lowest bright excitation (strength > 1%), the gap of the BSE window, and the
  binding energies. With partly filled bands it adds the interband gap and excitations.
- **ypp with a RIM BSE:** `RandQpts`/`RandGvec` are ypp inputs (use the values of the BSE report),
  so ypp can read an `ndb.BS_diago` built with RIM. The exciton amplitude run also writes the
  energies and strengths sorted (`o-*.exc_qpt1_E_sorted`, `_I_sorted`).

### Exchange-correlation kernel from the BSE
A BSE run can export the kernel fxc(G,G') that reproduces its response in TDDFT, and a TDDFT
(Casida) run can use it. New inputs, in the BSE input file:

| Input | Run | What it does |
|---|---|---|
| `BSEChiOut` | BSE (`BSKmod= "SEX"` or `"Hartree"`) | Writes `ndb.Chi`: `"exc"` exact kernel (QP reference bubble), `"full"` exact kernel (KS reference bubble), `"nqs"`/`"nqs-res"` static Nanoquanta kernel (coupled or TDA). Default `"none"`. |
| `BSEChiSolver` | BSE with `BSEChiOut` | BSE response by one solve per frequency (`"solve"`, default) or one diagonalization (`"diago"`). |
| `ChiRcondMin` | BSE with `BSEChiOut` | Smallest reciprocal condition number accepted for the inverted responses. |
| `BSKmod= "CHI"` | TDDFT/Casida | Projects the static kernel of `ndb.Chi` on the BSE transitions. Reads only a kernel exported with `BSEChiOut`. |
| `BSEChiDyn` | with `BSKmod= "CHI"` | Frequency-dependent fxc(w) from a real-axis `ndb.Chi`, one solve per BSE frequency. |
| `BSEGinplane` | both | Exchange and fxc on the in-plane G (G_z=0) only, for layers in the xy plane. |
| `BSENGfxc` | both | Number of G vectors of fxc (upstream input, used here). |

Requirements, checked at the start of the run:
- the export needs a coupled BSE (`BSEmod= "coupling"`; `"nqs-res"` also works in TDA), the
  exchange (`Lkind= "bar"` or `"full"`, not `"tilde"`) and `BSSmod= "d"`;
- `"full"` stops with QP corrections on partly filled bands (use `"exc"`);
- export, `BSKmod= "CHI"` and `BSEChiDyn` run on CPU only, with one MPI task: use OpenMP threads.

The static Nanoquanta kernel reproduces the W part of the BSE exactly only if `BSENGfxc` has at
least as many G vectors as there are transitions. The r- file reports the rank and the residual,
and gives a warning when the residual is large.

Unit tests of the numerics, standalone Fortran with LAPACK/BLAS (no Yambo build needed):
`tests/chi_dynamic` (`python run_tests.py --fc gfortran`, add `--openmp` for the threaded loop)
and `tests/chi_fxc_fourier` (`python run_tests.py --fc gfortran`). Each folder has a README.

## Installation
Quick installation instructions for the impatient:
`./configure [options]`
` make all`
"make" alone prints a list of acceptable targets. Binaries go in bin/.

## Want to know more?
For more information, see the Yambo [main web-site](https://www.yambo-code.eu/)
Yambo is also a flagship code of the MaX Centre of Excellence [MaX web-site](https://www.max-centre.eu)

For specific documentation visit the [educational web-site](https://www.yambo-code.eu/wiki/) and related subsections
* [Getting started](https://www.yambo-code.eu/wiki/index.php?title=Tutorials)
* [Download](https://www.yambo-code.eu/wiki/index.php?title=Download)
* [Install](https://www.yambo-code.eu/wiki/index.php?title=Installation)

For support please refer to the Yambo [forum web-site](https://www.yambo-code.eu/forum) 

## License
All the material included in this distribution is free software; you can redistribute it and/or modify it under the terms of the GNU General Public License as
published by the Free Software Foundation; either version 2 of the License, or (at your option) any later version.

These programs are distributed in the hope that they will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License  for more details (see COPYING file).

## AUTHORS
Please refer to the AUTHORS file

## Known Issues
Please refer to the ISSUES file

