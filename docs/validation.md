# Validation Report

This report contains only numbers measured from code in this repository, with
the command that reproduces each table. Platform for the reported runs:
macOS ARM64 (Apple M3 Max, 14 cores, 36 GB), Apple Clang, Release build,
default solver (BiCGSTAB with ILUT, falling back to a sparse LU).

Scope: validation currently covers hollow-waveguide S-parameters, the port
ABC scaling factor, cavity eigenmodes, and lossy-dielectric attenuation, over
roughly 5-26 GHz. See "What is NOT validated" below.

## WR-90 Rectangular Waveguide (7-12 GHz)

Analytical reference: TE10 with |S11| = 0, |S21| = 1, phase(S21) = -βL
(Pozar). Mesh: `examples/rect_waveguide.msh` from `examples/rect_waveguide.geo`
(characteristic length 3 mm, which is λ0/10 at 10 GHz), 4,227 tets, length
50 mm. This is a different mesh from the convergence study below; see the
note there.
Port formulation: assembled surface-mass-matrix ABC with 2D discrete port
modes (July 2026); see "Port Formulation" below.

Reproduce: `./build/tests/benchmark_wr90`

| Freq (GHz) | \|S11\| | \|S21\| | Phase(S21) | Expected | Phase error |
|-----------|-------|-------|------------|----------|-------------|
| 7.0 | 0.019 | 0.9996 | -150.6° | -147.1° | 3.4° |
| 8.0 | 0.003 | 0.9997 | 80.8° | 84.8° | 4.0° |
| 9.0 | 0.010 | 0.9994 | -15.6° | -10.1° | 5.4° |
| 10.0 | 0.013 | 0.9992 | -100.7° | -93.3° | 7.4° |
| 11.0 | 0.041 | 0.9982 | 179.9° | -170.3° | 9.8°* |
| 12.0 | 0.053 | 0.9973 | 103.9° | 116.6° | 12.7° |

*Phase wrapping near ±180°.

Test pass criteria (`tests/benchmark_wr90.cpp`): |S11| < 0.08,
|S21| > 0.99, phase error < 15°, passivity ≤ 1.01. Honest summary at this
mesh density: **|S21| within 0.3%, |S11| below 0.06, phase error growing
to ~13° at the band edge** (phase error is discretization dispersion and
shrinks ~O(h²) with refinement — see Mesh Convergence).

A WR-42 benchmark (20-26 GHz) runs the same checks: `./build/tests/test_wr42_waveguide`.

## Port Formulation and the ABC Scale Factor

The wave-port boundary is a first-order modal ABC assembled as
`A += jβ·M_s`, where M_s is the port surface mass matrix
∫(n̂×N_i)·(n̂×N_j)dS, with the port mode taken from a 2D generalized
eigensolve (K_s, M_s) on the port face and β computed from the discrete
cutoff. The theoretical scale of the operator is exactly 1.0, and the
sweep confirms it — the former empirical `port_abc_scale = 0.5` belonged
to a diagonal-lumped approximation and is gone.

Reproduce: `./build/tests/test_abc_scaling_sweep` (writes `abc_scaling_sweep.csv`)

| α | \|S11\| | \|S21\| |
|-----|-------|-------|
| 0.80 | 0.207 | 0.978 |
| 0.90 | 0.094 | 0.995 |
| **1.00** | **0.013** | **0.999** |
| 1.20 | 0.187 | 0.982 |
| 1.50 | 0.387 | 0.922 |

Measured optimum: α = 1.00 (test asserts α_opt ∈ [0.9, 1.1] and
|S11| < 0.05 at α = 1.0). Remaining limitations: single-mode first-order
ABC (higher-order/evanescent content at the port is absorbed with the
dominant-mode impedance, not mode-matched), TE modes of hollow guides only.

## Mesh Convergence (WR-90 at 10 GHz)

Reproduce: `PYTHONPATH=build/python:python python3 scripts/run_convergence_study.py`

Elements/λ sets the Gmsh size h = λ0/N, with λ0 the free-space wavelength at
1.5 f_c (9.84 GHz, 30.5 mm), as in `RectWaveguideDesign.generate_mesh`.

Measured with 1.1.0 (December 2026, platform above). The accuracy columns
are identical to the July 2026 run, which took 11.6 s at 18 elements/λ.
Between the two runs the eigenmode path changed to one assembled system for
both ports, solved on the non-PEC edges (commits 5ce00c3 and 9c7bbb1).

| Elements/λ | Tets | \|S21\| | \|S21\| error | \|S11\| | Phase error | Runtime |
|-----------|------|-------|-------------|-------|-----------|---------|
| 5 | 452 | 0.9868 | 1.32% | 0.150 | 19.1° | <0.1 s |
| 8 | 1,323 | 0.9978 | 0.22% | 0.037 | 8.3° | <0.1 s |
| 10 | 2,462 | 0.9995 | 0.05% | 0.007 | 4.1° | 0.1 s |
| 14 | 5,740 | 0.9996 | 0.04% | 0.006 | 2.2° | 0.3 s |
| 18 | 12,233 | 0.9999 | 0.01% | 0.0005 | 0.9° | 1.4 s |

All quantities now converge monotonically with refinement: phase error at
the expected ~O(h²) dispersion rate (19.1° → 0.9°), |S11| from 0.15 to
5×10⁻⁴, and |S21| error from 1.3% to 0.01% (fitted order ≈ 3.5 over this
range). Before the assembled-M_s port formulation, S-parameter magnitudes
plateaued at a 1-2% floor set by the diagonal-lumped ABC regardless of
mesh density; that plateau is eliminated.

Runtime is dominated by the sparse solve. Before July 2026 the port mode
came from a dense 3D eigensolve, and the 18 elements/λ point took 1,014 s in
total; the 2D eigensolve on the port face now takes under 0.1 s.

The two WR-90 tables use different meshes. The benchmark mesh
(`examples/rect_waveguide.geo`, 3 mm, 4,227 tets) gives 7.4° phase error at
10 GHz; the convergence-study mesh at 10 elements/λ (h = 3.05 mm, 2,462 tets)
gives 4.1°. Phase error depends on the mesh as well as its nominal size, so
compare errors within one table.

## Cavity Eigenmodes

Rectangular cavity resonances vs. analytical f_mnp.

Reproduce: `./build/tests/test_cavity_eigenmodes`

Pass criterion: at least 6 of the first 8 analytical modes matched within
10%. This is a loose tolerance; lowest-order edge elements on the coarse
test mesh dominate the error.

## Lossy Dielectric Attenuation

Waveguide section filled with lossy dielectric, |S21| compared against the
analytical attenuation exp(-αL).

Reproduce: `PYTHONPATH=build/python:python python3 -m pytest python/tests/test_validation_suite.py -k lossy -v`

Pass criteria: measured attenuation within 35% of analytical, and lossy
|S21| strictly below lossless |S21|. Tolerance is wide because the lumped
port ABC interacts with the complex propagation constant.

## Dielectric Slab, normal incidence (FEM against the analytic slab)

`tests/test_dielectric_slab_fresnel.cpp` solves `examples/dielectric_slab.msh`
(10 x 10 x 30 mm, eps_r = 4 slab 3 mm thick, 2 mm mesh). PEC on the x
faces and natural (PMC) y faces make the x-polarized TEM plane wave an exact
mode of the box, so `build_tem_port` with the eigenmode port operator gives
the plane-wave S-parameters. Against the
analytic slab referred to the port planes:

| f (GHz) | \|S11 - ref\| | \|S21 - ref\| | arg S21 error |
|---------|---------------|---------------|---------------|
| 8  | 0.005 | 0.007 | 0.4 deg |
| 10 | 0.021 | 0.018 | 1.0 deg |
| 12 | 0.046 | 0.044 | 2.6 deg |

Pass criteria: 0.06 and 4 deg, lossless (|S11|^2 + |S21|^2 within 0.02 of 1)
and S21 = S12. Reproduce: `./build/tests/test_dielectric_slab_fresnel`.
(The mesh's side-face names were swapped: tags 3/4 are the y faces and 5/6
the x faces; the names are now correct.)

## Unit-cell ports (FEM against closed forms, 10 GHz)

`python/tests/test_cell_ports.py`. The slab is 3 mm thick in a 4 x 4 x 15 mm
box. Errors are the larger of |S11 - ref| and |S21 - ref| at the port planes.

TEM port, normal incidence, by element size, on unstructured meshes made on
macOS (Gmsh places the nodes differently on other platforms):

| eps_r | mu_r | 2 mm | 1 mm | 0.5 mm |
|-------|------|------|------|--------|
| 4 | 1 | 0.0189 | 0.0055 | 0.0015 |
| 4 - 0.4j | 1 | 0.0171 | 0.0052 | 0.0014 |
| 1 | 4 | 0.0161 | 0.0061 | 0.0015 |
| 2 | 2 | 0.0251 | 0.0084 | 0.0022 |
| 3 - 0.3j | 1.5 - 0.15j | 0.0244 | 0.0080 | 0.0021 |
| -2 - 0.1j | 1 | 0.0183 | 0.0051 | 0.0015 |
| -2 - 0.1j | -1.5 - 0.1j | 0.0112 | 0.0031 | 0.0008 |

Pass criterion: 0.01 at 1 mm.

Convergence is tested on structured meshes, where halving the spacing halves
every element. From 1 to 0.5 mm the error falls 3.8 to 4.5 times, depending on
the material (pass criterion: 3 times), and for eps_r = 4 it follows the square
of the spacing down to 0.25 mm. Two unstructured meshes do not measure this:
over 23 sizes from 0.45 to 2 mm the fitted order is 1.8 to 2.1, but single
meshes are 7 to 34% off the fit (standard deviation, by material), and on the
Linux runner one material improved only 2.5 times.

Floquet port, eps_r = 4 - 0.1j, 1 mm elements, periodic in x and y, incidence
planes at 0 and 35 deg from the x axis (the larger of the two is shown):

| Polarization | 0 deg | 30 deg | 45 deg | 60 deg |
|--------------|-------|--------|--------|--------|
| TE | 0.0052 | 0.0052 | 0.0046 | 0.0040 |
| TM | 0.0054 | 0.0069 | 0.0076 | 0.0060 |

Pass criterion: 0.02. Reciprocity, S(k_t) = S(-k_t) transposed, holds to
1e-9.

A zero-thickness strip 2 mm wide in a 4 mm period, against Marcuvitz's grid
reactance (Waveguide Handbook, sec. 5.18 and 5.19). The field is singular at
the metal edge, so the error falls about in proportion to the element size
there rather than with its square:

| Element size at the edge | 25 um | 12 um | 6 um |
|--------------------------|-------|-------|------|
| E along the strip | 2.4% | 1.4% | 0.9% |
| E across the strip | 3.6% | 2.2% | 1.4% |

Pass criterion: 3%, at 25 um along and 12 um across.

`UnitCellDesign` on the grounded slab of `test_grounded_slab_reflection_phase`
(eps_r 3.5, 1 mm, 466 tets), 8 to 12 GHz, TE and TM, 0 to 60 deg: phase error
at most 1.9 deg, |R| within 4e-4 of 1. Pass criteria: 3 deg and 1e-3 up to 45
deg.

## Probe-fed patch (2.45 GHz FR-4)

Mesh convergence and an openEMS cross-check of the patch in the
known-answer test: [validation/patch_2p45ghz.md](validation/patch_2p45ghz.md).
At density 12 EdgeFEM puts f_res at 2.3768 GHz, openEMS at 2.389 GHz
(-0.51%), the cavity model at 2.4669 GHz.

## What is NOT validated

- Radiation patterns of a solved FEM antenna against a reference (the
  stacked patch against openEMS NF2FF). The kernels are checked on closed
  forms: the Hertzian dipole (magnitude, phase, D = 1.5) and a phase-tilted
  aperture in `test_ntf`, and the aperture model in
  `python/tests/test_farfield_conventions.py`.
- TEM ports from the 2D port eigensolver (it is scalar and filters kc ~ 0).
  A hand-built TEM port works: `test_coax_waveguide` (air coax, port weights
  ln(r1/r0)) gives |S11| <= 0.028, |S21| >= 0.9995 and phase(S21) within
  0.7 / 1.8 / 3.9 deg of -k0 L at 2 / 5 / 10 GHz. Until 2026-11 the coax
  mesh tagged only half of the conductor walls as PEC.
- Unit cells with a patterned element against measurement or another solver;
  incidence beyond 60 deg; periods above the grating-lobe limit (the Floquet
  port absorbs the specular mode only).
- Floquet S-parameters from `build_wave_port` with
  `calculate_sparams_periodic`, which keep the 1.0.0 modal port terms: 30 to
  106 deg of phase error on the grounded slab above. Use `build_floquet_port`
  with `calculate_sparams_floquet`.
- Modal-port S-parameters from `calculate_sparams`, `frequency_sweep` and
  `calculate_sparams_periodic` (any port not built by `build_lumped_port`).
  They use the 1.0.0 port terms and are not passive in general: WR-90 with
  analytic TE10 weights gives |S11| = 2.41 at 8 GHz. Modal ports are
  validated only through `calculate_sparams_eigenmode` (tables above).
- Dispersive materials inside an FEM solve (the material models themselves
  are unit-tested at the constitutive level).
- Lossy conductors, surface impedance, roughness.
- Behavior near or below waveguide cutoff.
- Any frequency outside roughly 5-26 GHz, apart from the 1.8-3.0 GHz patch
  cross-check above.

No comparison against commercial solvers (HFSS/CST) or measurement exists.

## Test Files

| Test | File | What it asserts |
|------|------|-----------------|
| WR-90 benchmark | `tests/benchmark_wr90.cpp` | S-params vs analytical, 7-12 GHz |
| WR-42 benchmark | `tests/test_wr42_waveguide.cpp` | S-params vs analytical, 20-26 GHz |
| ABC scaling | `tests/test_abc_scaling_sweep.cpp` | Optimal α in [0.9, 1.1]; |S11| < 0.05 at α=1 |
| Cavity modes | `tests/test_cavity_eigenmodes.cpp` | Eigenfrequencies vs f_mnp (10%) |
| Eigenmode S-params | `tests/test_eigenmode_sparams.cpp` | Transmission via eigenvector ports |
| Triangle edge mass | `tests/test_triangle_mass_matrix.cpp` | Closed form vs quadrature (1e-12) |
| Python suite | `python/tests/test_validation_suite.py` | Passivity, lossy attenuation |

## References

1. Pozar, D.M., *Microwave Engineering*, 4th Ed., Wiley, 2011.
2. Jin, J.-M., *The Finite Element Method in Electromagnetics*, 3rd Ed., Wiley-IEEE, 2014.

## Continuous Validation

CI (`.github/workflows/ci.yml`) runs on every push and pull request:

- Linux, Release, UMFPACK, library warnings as errors: the full registered
  CTest suite (benchmarks included; the `known_issue` tests carry
  `WILL_FAIL` and fail CI once their defect is fixed), `pytest
  python/tests/`, clang-format and clang-tidy on `src/`.
- Linux and macOS, Eigen SparseLU (the wheel configuration): every test but
  the long benchmarks.
- Linux Debug with AddressSanitizer and UndefinedBehaviorSanitizer: the
  smoke tests. (Locally the other tests also run clean under both
  sanitizers, except `test_sparam_accuracy` and the benchmarks, which were
  not run, and `test_ntf`, which did not finish within 900 s in the Debug
  sanitizer build.)

`wheels.yml` builds the wheels and the sdist, installs each and runs
`tools/wheel_smoke.py`, on tags and on pull requests that touch the
packaging.
