#!/usr/bin/env python3
"""
Example 03: Phased Array Unit Cell Concepts (no FEM solve)

This is a conceptual walkthrough: it prints Floquet phase-shift tables,
active-impedance formulas, and the EdgeFEM periodic-BC API workflow. It does
NOT run a simulation. For a runnable periodic solve, see
examples/unit_cell_demo.py (UnitCellDesign.reflection_transmission).

Key concepts:
- Periodic boundary conditions pair master/slave edges with phase shift
- Floquet phase shift depends on scan angle and element spacing
- Active S-parameters vary with scan angle

Current solver limitation (see README "Current Limitations"): the Floquet
port absorbs the specular mode only, so keep the period below the
grating-lobe limit.
"""

import numpy as np
from pathlib import Path

try:
    import pyedgefem as em
except ImportError:
    print("Error: pyedgefem not found. Build EdgeFEM with -DEDGEFEM_PYTHON=ON")
    raise


def compute_floquet_phase(dx, dy, theta_deg, phi_deg, freq):
    """
    Compute Floquet phase shift for given scan angle.

    Parameters:
        dx: Element spacing in x (meters)
        dy: Element spacing in y (meters)
        theta_deg: Scan angle from broadside (degrees)
        phi_deg: Azimuth angle (degrees)
        freq: Frequency (Hz)

    Returns:
        (phase_x, phase_y): Phase shifts in radians
    """
    c0 = 299792458
    k0 = 2 * np.pi * freq / c0

    theta = np.radians(theta_deg)
    phi = np.radians(phi_deg)

    # Transverse wave vector components
    kx = k0 * np.sin(theta) * np.cos(phi)
    ky = k0 * np.sin(theta) * np.sin(phi)

    phase_x = kx * dx
    phase_y = ky * dy

    return phase_x, phase_y


def main():
    """Demonstrate Floquet/periodic BC concepts."""

    print("=" * 60)
    print("EdgeFEM Example 03: Phased Array Unit Cell Concepts")
    print("(conceptual walkthrough - no FEM solve is run)")
    print("=" * 60)

    # ========================================================================
    # Part 1: Floquet Phase Calculation
    # ========================================================================
    print("\n1. Floquet Phase Shift Calculation")
    print("   " + "-" * 50)

    # Example: half-wavelength spacing at 10 GHz
    freq = 10e9
    c0 = 299792458
    wavelength = c0 / freq
    dx = wavelength / 2  # ~15 mm at 10 GHz
    dy = wavelength / 2

    print(f"   Frequency: {freq/1e9:.1f} GHz")
    print(f"   Wavelength: {wavelength*1000:.1f} mm")
    print(f"   Element spacing: dx = dy = {dx*1000:.1f} mm (lambda/2)")

    # Compute phase shift for various scan angles
    print(f"\n   Scan angle vs Floquet phase:")
    print(f"   {'Theta(deg)':<12} {'Phi(deg)':<10} {'Phase_x(deg)':<14} {'Phase_y(deg)':<14}")
    print("   " + "-" * 50)

    scan_angles = [
        (0, 0),     # Broadside
        (15, 0),    # 15 deg in E-plane
        (30, 0),    # 30 deg in E-plane
        (45, 0),    # 45 deg in E-plane
        (30, 45),   # D-plane
        (30, 90),   # H-plane
    ]

    for theta, phi in scan_angles:
        px, py = compute_floquet_phase(dx, dy, theta, phi, freq)
        print(f"   {theta:<12} {phi:<10} {np.degrees(px):<14.1f} {np.degrees(py):<14.1f}")

    # ========================================================================
    # Part 2: Active Impedance Concepts
    # ========================================================================
    print("\n2. Active Impedance Concepts")
    print("   " + "-" * 50)

    print("""
   For a phased array, the active impedance at element n is:

       Z_active,n = Z0 * (1 + Gamma_active,n) / (1 - Gamma_active,n)

   where the active reflection coefficient is:

       Gamma_active,n = sum_m S_nm * a_m / a_n

   For uniform excitation with progressive phase:
       a_m = exp(j * m * psi)

   where psi is the inter-element phase shift.

   EdgeFEM provides these functions:
   - compute_active_impedance(coupling, excitation)
   - active_impedance_scan(coupling, positions, theta, phi, k0)
   - active_vswr(Gamma_active)
   """)

    # ========================================================================
    # Part 3: Using Periodic BCs in EdgeFEM
    # ========================================================================
    print("\n3. Using Periodic BCs in EdgeFEM")
    print("   " + "-" * 50)

    print("""
   For actual unit cell simulations, the workflow is:

   1. Create mesh with periodic surfaces (master/slave pairs)

   2. Build periodic boundary conditions:
      pbc = em.build_periodic_pairs(mesh, master_tag, slave_tag,
                                     period_vector, tolerance)

   3. Set Floquet phase shift:
      k_transverse = [kx, ky]  # From scan angle
      em.set_floquet_phase(pbc, k_transverse)

   4. Build a Floquet port for the same angle, at every frequency:
      port = em.build_floquet_port(mesh, port_tag, k0, theta, phi,
                                   em.ModePolarization.TE)

   5. Solve for the S-parameters:
      S = em.calculate_sparams_floquet(mesh, params, bc, [pbc_x, pbc_y],
                                       ports)

   Example code:

   ```python
   # Build periodic pairs
   pbc_x = em.build_periodic_pairs(mesh, x_minus_tag, x_plus_tag,
                                   np.array([dx, 0, 0]), 1e-9)
   pbc_y = em.build_periodic_pairs(mesh, y_minus_tag, y_plus_tag,
                                   np.array([0, dy, 0]), 1e-9)

   # Set phase for 30 degree scan in E-plane
   k0 = 2 * np.pi * freq / c0
   theta = np.radians(30)
   k_trans = np.array([k0 * np.sin(theta), 0])
   em.set_floquet_phase(pbc_x, k_trans)
   em.set_floquet_phase(pbc_y, k_trans)

   # Calculate S-parameters
   ports = [em.build_floquet_port(mesh, port_tag, k0, theta, 0.0,
                                  em.ModePolarization.TE)]
   S = em.calculate_sparams_floquet(mesh, params, bc, [pbc_x, pbc_y], ports)
   ```
   """)

    # ========================================================================
    # Part 4: Scan Loss Estimation
    # ========================================================================
    print("\n4. Scan Loss vs Scan Angle")
    print("   " + "-" * 50)

    # Theoretical cos(theta) pattern
    print("   Ideal cos(theta) scan loss:")
    print(f"   {'Theta(deg)':<12} {'Scan Loss (dB)':<15}")
    print("   " + "-" * 30)

    for theta in [0, 15, 30, 45, 60]:
        if theta == 0:
            scan_loss = 0
        else:
            scan_loss = -20 * np.log10(np.cos(np.radians(theta)))
        print(f"   {theta:<12} {scan_loss:<15.2f}")

    print("\n   Note: Actual scan loss includes:")
    print("   - Element pattern (gain reduction at angle)")
    print("   - Scan impedance mismatch")
    print("   - Grating lobe onset (if spacing > lambda)")
    print("   - Scan blindness (surface wave coupling)")

    # ========================================================================
    # Summary
    # ========================================================================
    print("\n" + "=" * 60)
    print("Summary")
    print("=" * 60)
    print("""
This example demonstrated:
1. Floquet phase shift calculation for phased arrays
2. Active impedance concepts for embedded element analysis
3. EdgeFEM periodic BC workflow for unit cell simulations
4. Scan loss estimation for phased array design

For a runnable periodic solve, see examples/unit_cell_demo.py.

Current limitation: the Floquet port absorbs the specular mode only.
""")

    print("Demo complete.")


if __name__ == "__main__":
    main()
