# HOPE: High Order Program for Kinetic Equations

Numerical codes for kinetic equations in plasma physics, written in C++ by Francis Filbet, with contributions by Violaine Louvet (WENO and Hermite WENO interpolation, semi-Lagrangian scheme).

This repository contains the **public version**: the one-dimensional code and the two-dimensional codes in rectangular domains.

## Public version and research version

| Code | Model | Public version (this repository) | Research version, in addition |
|---|---|---|---|
| `1D-DG-VP` | 1D Vlasov–Poisson, discontinuous Galerkin / Hermite spectral | complete code: Landau damping, two-stream and bump-on-tail instabilities | – |
| `1D-MM-PIC` | 1D Vlasov–Poisson in the quasineutral limit, micro-macro scheme (fluid / delta-f particles) | – | complete code |
| `2D-FD-GC` | 2D guiding center, finite differences or semi-Lagrangian | square and rectangle periodic in *x*: diocotron and Kelvin–Helmholtz instabilities | disk and D-shaped section |
| `2D-PIC` | 2D Vlasov–Poisson with a strong magnetic field, particle-in-cell | square: diocotron instability | disk and D-shaped section |
| `3D-PIC` | 3D Vlasov–Poisson in a torus with a strong magnetic field, particle-in-cell | – | complete code: torus with circular or D-shaped section |

Everything related to **complex geometries, including the 3D code, and the micro-macro code `1D-MM-PIC` are restricted to research use** and are not distributed here. Requests should be sent to the author.

In this repository, the classes `Disk` and `DShape` only keep their interface. In `physics.dat`, use geometry 3 (square) or, in `2D-FD-GC`, geometry 4 (periodic rectangle); geometries 1 and 2 are not available.

## Dependencies

- `1D-DG-VP`: a C++ compiler with OpenMP (GCC) and FFTW3
- `2D-FD-GC`, `2D-PIC`: MPI (`mpicxx`), MUMPS, FFTW3, BLAS/LAPACK, OpenMP
- figures: gnuplot, and Python 3 with NumPy for `2D-PIC`

The Makefiles are written for macOS with MacPorts (libraries in `/opt/local`). On another system, adapt `CC`, `MPI_DIR` and the OpenMP flags.

## Compile and run

Each test case has its own folder `runs/test*`, with its input files and a gnuplot script. For instance, Landau damping:

```bash
cd 1D-DG-VP
make
cd runs/test0
cp ../../main .
./main
gnuplot landau.gp
```

| Folder | Test case | Script |
|---|---|---|
| `1D-DG-VP/runs/test0` | Landau damping | `landau.gp` |
| `1D-DG-VP/runs/test1` | two-stream instability | `twostream.gp` |
| `1D-DG-VP/runs/test2` | bump-on-tail instability | `bot.gp` |
| `2D-FD-GC/runs/test0` | Kelvin–Helmholtz instability | `kh.gp` |
| `2D-FD-GC/runs/test1` | diocotron instability in a square | `square.gp` |
| `2D-PIC/runs/test0` | diocotron instability in a square | `figures.gp`, after `vtk2gp.py` |

The `2D-PIC` test writes about 14 GB of particle files `p.*`, which can be deleted after the run.

## Documentation

The models, the numerical methods, the input and output files and the results of the test cases are described in [HOPE_public_documentation.pdf](_Documentation/HOPE_public_documentation.pdf).

## License

The public version of HOPE is distributed under the [CeCILL license, version 2.1](LICENSE), compatible with the GNU GPL. The research version is not covered by this license.
