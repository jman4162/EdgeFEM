# Unit Cell Simulation Workflow

> **Status.** `UnitCellDesign` solves layered substrates under a Floquet port, checked against the exact slab for TE and TM up to 60 deg. It does not mesh patches, slots or vias: `add_patch` and friends raise, so the steps below that add a patch do not run yet. Results from 1.1.1 and earlier used an unvalidated port. The Floquet phase convention is exp(-j k_t·L) (time convention exp(+jωt)). See [validation](../docs/validation.md).

This guide explains how to simulate phased array unit cells using periodic boundary conditions (Floquet analysis) in EdgeFEM.

## Overview

Periodic boundary conditions enable efficient simulation of infinite arrays by modeling a single unit cell with phase-shifted boundary conditions. This approach:

- Reduces computational cost from O(N²) elements to O(1)
- Captures mutual coupling effects through Floquet modes
- Enables scan angle analysis via phase shift variation

## Prerequisites

- EdgeFEM built with `EDGEFEM_BUILD_VECTOR=ON`
- Gmsh for mesh generation
- Python bindings (recommended): `EDGEFEM_PYTHON=ON`

## Step 1: Create Unit Cell Geometry

Design your unit cell in Gmsh with clearly defined periodic surface pairs.

```geo
// unit_cell.geo
cell_size = 0.015;  // 15mm (~λ/2 at 10 GHz)

// Define unit cell boundaries
// ... geometry definition ...

// Physical groups for periodic BC
Physical Surface("MasterX", 4) = {left_face};   // x = 0
Physical Surface("SlaveX", 5) = {right_face};   // x = cell_size
Physical Surface("MasterY", 6) = {front_face};  // y = 0
Physical Surface("SlaveY", 7) = {back_face};    // y = cell_size

// Floquet port (radiation boundary)
Physical Surface("FloquetPort", 3) = {top_face};

// PEC boundaries
Physical Surface("Ground", 1) = {bottom_face};
Physical Surface("Patch", 2) = {patch_surface};

// Same mesh on opposite faces, needed to pair their edges
Periodic Surface {right_face} = {left_face} Translate {cell_size, 0, 0};
Periodic Surface {back_face} = {front_face} Translate {0, cell_size, 0};
```

`examples/unit_cell.geo` is a complete cell with these tags.

Generate the mesh:
```bash
gmsh unit_cell.geo -3 -format msh2 -o unit_cell.msh
```

## Step 2: Set Up Periodic Boundary Conditions

### C++ API

```cpp
#include "edgefem/periodic.hpp"
#include "edgefem/maxwell.hpp"

using namespace edgefem;

// Load mesh
Mesh mesh = load_gmsh_v2("unit_cell.msh");

// Define period vectors
Eigen::Vector3d period_x(cell_size, 0, 0);
Eigen::Vector3d period_y(0, cell_size, 0);

// Build periodic pairs
PeriodicBC pbc_x = build_periodic_pairs(mesh, 4, 5, period_x);
PeriodicBC pbc_y = build_periodic_pairs(mesh, 6, 7, period_y);

// Validate
assert(validate_periodic_bc(mesh, pbc_x));
assert(validate_periodic_bc(mesh, pbc_y));
```

### Python API

```python
import pyedgefem as em
import numpy as np

mesh = em.load_gmsh("unit_cell.msh")

cell_size = 0.015  # 15mm
period_x = np.array([cell_size, 0, 0])
period_y = np.array([0, cell_size, 0])

pbc_x = em.build_periodic_pairs(mesh, 4, 5, period_x)
pbc_y = em.build_periodic_pairs(mesh, 6, 7, period_y)
```

## Step 3: Configure Floquet Phase Shift

The phase shift determines the scan angle of the array:

```
phase_x = exp(-j * kx * Lx)
phase_y = exp(-j * ky * Ly)

where:
  kx = k0 * sin(θ) * cos(φ)
  ky = k0 * sin(θ) * sin(φ)
  k0 = 2π/λ (free-space wavenumber)
  θ = scan angle from broadside
  φ = azimuth angle
```

### C++ API

```cpp
double freq = 10e9;
double k0 = 2 * M_PI * freq / 299792458.0;
double theta = 30.0 * M_PI / 180.0;  // 30° scan
double phi = 0.0;

Eigen::Vector2d k_t(k0 * sin(theta) * cos(phi), k0 * sin(theta) * sin(phi));
set_floquet_phase(pbc_x, k_t);
set_floquet_phase(pbc_y, k_t);
```

### Python API

```python
c0 = 299792458.0
freq = 10e9
k0 = 2 * np.pi * freq / c0
theta = np.radians(30)  # 30° scan
phi = 0.0

k_t = k0 * np.sin(theta) * np.array([np.cos(phi), np.sin(phi)])
em.set_floquet_phase(pbc_x, k_t)
em.set_floquet_phase(pbc_y, k_t)
```

## Step 4: Solve with a Floquet Port

The port carries the specular mode at the same angle as the periodic faces. Its
weights depend on k0, so build it again at every frequency.

### C++ API

```cpp
BC bc = build_edge_pec(mesh, 1);  // Ground plane
// Also apply PEC to the patch: merge into bc.dirichlet_edges

MaxwellParams params;
params.omega = 2 * M_PI * freq;
params.eps_r_regions[100] = 4.4;  // substrate volume

std::vector<WavePort> ports = {
    build_floquet_port(mesh, 3, k0, theta, phi, ModePolarization::TE)};
auto S = calculate_sparams_floquet(mesh, params, bc, {pbc_x, pbc_y}, ports);
```

### Python API

```python
bc = em.build_edge_pec(mesh, 1)       # ground plane
bc.merge(em.build_edge_pec(mesh, 2))  # patch

params = em.MaxwellParams()
params.omega = 2 * np.pi * freq
params.eps_r_regions = {100: 4.4}  # substrate volume

opts = em.SolveOptions()
opts.use_direct = True

ports = [em.build_floquet_port(mesh, 3, k0, theta, phi, em.ModePolarization.TE)]
S = em.calculate_sparams_floquet(mesh, params, bc, [pbc_x, pbc_y], ports, opts)
print(f"R = {S[0,0]:.4f} ({20*np.log10(abs(S[0,0])):.2f} dB)")
```

S is the ratio of the tangential electric fields at the port plane. A metal
plane at the port gives -1 for TE and TM.

## Step 5: Scan Angle Sweep

```python
scan_angles = np.linspace(0, 60, 31)  # 0° to 60° in 2° steps
r_vs_theta = []

for theta in np.radians(scan_angles):
    k_t = np.array([k0 * np.sin(theta), 0.0])
    em.set_floquet_phase(pbc_x, k_t)
    em.set_floquet_phase(pbc_y, k_t)
    ports = [em.build_floquet_port(mesh, 3, k0, theta, 0.0, em.ModePolarization.TE)]
    S = em.calculate_sparams_floquet(mesh, params, bc, [pbc_x, pbc_y], ports, opts)
    r_vs_theta.append(S[0, 0])
```

## Step 6: Surface Impedance

At normal incidence the reflection gives the impedance seen by a plane wave:

```python
eta0 = 376.730313
R = r_vs_theta[0]                               # at the port plane, theta = 0
R_surface = R * np.exp(2j * k0 * d)             # d = 0.010 m: port height above the patch
Z_surface = eta0 * (1 + R_surface) / (1 - R_surface)
```

This is not the active impedance of an antenna element, which needs a feed port
inside the cell.

## Step 7: Export Results

```python
# Export S-parameters vs. frequency at multiple scan angles
coupling_data = []
for theta_deg in [0, 15, 30, 45, 60]:
    # ... compute S-matrix at this angle ...
    cm = em.compute_coupling(S, freq)
    coupling_data.append(cm)

em.write_coupling_json("unit_cell_coupling.json", coupling_data)

# Export Touchstone
S_matrices = [...]  # Collect S-matrices at all frequencies
em.write_touchstone_nport("unit_cell.s1p", list(freqs), S_matrices)
```

## Physical Interpretation

### Active Element Pattern

The embedded element pattern accounts for mutual coupling:
- At broadside (θ=0), elements see nominal impedance
- As scan angle increases, active impedance changes
- Scan blindness can occur when active VSWR → ∞

### Grating Lobes

Grating lobes appear when:
```
d/λ > 1/(1 + sin(θ_max))
```

For λ/2 spacing (d = λ/2):
- First grating lobe at θ = 90° (horizon)
- Safe to scan to ~60° without grating lobes

### Surface Waves

On dielectric substrates, surface waves can cause:
- Scan blindness at specific angles
- Reduced gain at wide angles
- Increased mutual coupling

## Troubleshooting

### No Edge Pairs Found

```
Error: No edges found on master surface with tag 4
```

- Verify physical group tags in Gmsh geometry
- Check that surface triangles have correct physical tags
- Ensure mesh was generated with `-3` (3D) option

### Phase Shift Issues

If S-parameters don't vary smoothly with scan angle:
- Check period vector direction matches surface normals
- Verify edge orientations are consistent
- Ensure phase is applied to correct periodic pair

### Solver Convergence

For unit cells with high-Q resonances:
```python
opts = em.SolveOptions()
opts.tolerance = 1e-12
opts.max_iterations = 20000
opts.use_bicgstab = True
```

## Example Files

- `examples/unit_cell.geo` - Patch element unit cell geometry
- `examples/unit_cell_demo.py` - Complete Python workflow
- `examples/waveport_demo.py` - Wave port reference

## References

1. Munk, B. A., "Frequency Selective Surfaces: Theory and Design"
2. Pozar, D. M., "Microwave Engineering" (Chapter 10)
3. Balanis, C. A., "Antenna Theory: Analysis and Design" (Chapter 6)
