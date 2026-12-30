#!/usr/bin/env python3
"""Periodic unit cell demo: reflection coefficient of a bare grounded cell.

The exact phase of the same slab is printed next to the FEM result. Patches
are not meshed by UnitCellDesign.
"""

import numpy as np

from edgefem.designs import UnitCellDesign


def main():
    # 5 mm square cell, thin grounded substrate (no patch: not meshed yet)
    cell = UnitCellDesign(
        period_x=5e-3,
        period_y=5e-3,
        substrate_height=0.5e-3,
        substrate_eps_r=3.5,
    )

    print("Generating mesh (coarse)...")
    cell.generate_mesh(density=8)

    print("\nReflection vs frequency at normal incidence:")
    print("  Freq (GHz) |   |R|    | phase(R) (deg) | exact (deg)")
    print("  " + "-" * 54)
    for freq in np.linspace(8e9, 12e9, 5):
        R, T = cell.reflection_transmission(freq, theta=0.0, phi=0.0)
        k0 = 2 * np.pi * freq / 299792458.0
        z = 1j * np.tan(k0 * np.sqrt(3.5) * 0.5e-3) / np.sqrt(3.5)
        exact = (z - 1) / (z + 1) * np.exp(-2j * k0 * cell.air_height_above)
        print(f"  {freq/1e9:9.2f} | {abs(R):7.4f} | {np.degrees(np.angle(R)):+14.1f}"
              f" | {np.degrees(np.angle(exact)):+11.1f}")

    Zs = cell.surface_impedance(10e9)
    print(f"\nSurface impedance at 10 GHz: {Zs:.1f} ohm")


if __name__ == "__main__":
    main()
