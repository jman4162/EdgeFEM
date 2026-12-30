"""
Integration tests for UnitCellDesign.

Tests periodic unit cell simulation workflow. Uses coarse meshes for speed.
Validates that reflection/transmission coefficients are physical.
"""

from pathlib import Path

import numpy as np
import pytest

pyedgefem = pytest.importorskip("pyedgefem", reason="pyedgefem not built")
from edgefem.designs.unit_cell import UnitCellDesign


@pytest.fixture
def bare_cell():
    """Bare grounded substrate (no patch)."""
    cell = UnitCellDesign(
        period_x=5e-3,
        period_y=5e-3,
        substrate_height=1.0e-3,
        substrate_eps_r=3.5,
    )
    cell.generate_mesh(density=8)
    return cell


class TestUnitCellBasic:
    def test_mesh_generated(self, bare_cell):
        assert bare_cell.mesh is not None

    def test_not_fss(self, bare_cell):
        """Default config has ground plane — not an FSS."""
        assert not bare_cell.is_fss

    def test_repr(self, bare_cell):
        r = repr(bare_cell)
        assert "UnitCellDesign" in r
        assert "period" in r


class TestUnmeshedGeometry:
    """Geometry that generate_mesh() ignores is refused."""

    @pytest.mark.parametrize("method,args", [
        ("add_patch", (4e-3, 4e-3)),
        ("add_slot", (1e-3, 4e-3)),
        ("add_via", (0.2e-3,)),
    ])
    def test_unmeshed_geometry_is_refused(self, method, args):
        cell = UnitCellDesign(period_x=5e-3, period_y=5e-3)
        with pytest.raises(NotImplementedError, match="not meshed"):
            getattr(cell, method)(*args)


class TestNRW:
    """effective_parameters' extraction on analytic slab S-parameters
    (exp(+j omega t)): Gamma = (z - 1) / (z + 1), P = exp(-j k0 n d),
    S11 = Gamma (1 - P^2) / (1 - Gamma^2 P^2),
    S21 = P (1 - Gamma^2) / (1 - Gamma^2 P^2)."""

    @staticmethod
    def _slab(eps, mu, k0, d):
        n = np.sqrt(complex(eps * mu))
        if n.imag > 0:  # passive under exp(+j omega t): Im(n) <= 0
            n = -n
        z = np.sqrt(mu / eps)
        g = (z - 1) / (z + 1)
        P = np.exp(-1j * k0 * n * d)
        den = 1 - g**2 * P**2
        return g * (1 - P**2) / den, P * (1 - g**2) / den

    @pytest.mark.parametrize("eps,mu", [
        (4.0, 1.0),
        (3.5 - 0.07j, 1.0),
        (2.2, 1.5 - 0.05j),
    ])
    def test_recovers_slab(self, eps, mu):
        k0 = 2 * np.pi * 10e9 / 299792458.0
        d = 1e-3
        S11, S21 = self._slab(eps, mu, k0, d)
        e, m = UnitCellDesign._nrw(S11, S21, k0, d)
        assert abs(e - eps) < 1e-9 * abs(eps)
        assert abs(m - mu) < 1e-9 * abs(mu)

    def test_deembeds_reference_planes(self):
        """S at port planes d_top above and d_bottom below the slab faces:
        S11_port = S11 exp(-2 j k0 d_top), S21_port = S21 exp(-j k0
        (d_top + d_bottom)); _nrw_at_ports undoes that."""
        k0 = 2 * np.pi * 10e9 / 299792458.0
        d, dt, db = 1e-3, 7e-3, 5e-3
        S11, S21 = self._slab(4.0, 1.0, k0, d)
        S11p = S11 * np.exp(-2j * k0 * dt)
        S21p = S21 * np.exp(-1j * k0 * (dt + db))
        e, m = UnitCellDesign._nrw(S11p, S21p, k0, d, d_top=dt, d_bottom=db)
        assert abs(e - 4.0) < 1e-9 * 4.0
        assert abs(m - 1.0) < 1e-9


class TestUnitCellFSS:
    def test_fss_creation(self):
        """FSS has air below and no ground plane."""
        cell = UnitCellDesign(
            period_x=5e-3,
            period_y=5e-3,
            substrate_height=0.5e-3,
            substrate_eps_r=3.5,
            air_height_below=15e-3,
            has_ground_plane=False,
        )
        assert cell.is_fss

    @pytest.mark.parametrize("pol", ["TE", "TM"])
    def test_effective_parameters_of_a_bare_slab(self, pol):
        """A bare substrate has its own eps and mu = 1. On this mesh eps is
        3.489 - 0.071j and mu 1.009."""
        cell = UnitCellDesign(
            period_x=4e-3,
            period_y=4e-3,
            substrate_height=2e-3,
            substrate_eps_r=3.5,
            substrate_tan_d=0.02,
            air_height_above=6e-3,
            air_height_below=5e-3,
            has_ground_plane=False,
        )
        cell.generate_mesh(density=20)
        eps, mu = cell.effective_parameters(10e9, pol=pol)
        assert abs(eps - 3.5 * (1 - 0.02j)) < 0.03
        assert abs(mu - 1) < 0.02

    def test_ground_plane_is_kept_with_air_below(self):
        cell = UnitCellDesign(period_x=4e-3, period_y=4e-3,
                              air_height_above=5e-3, air_height_below=5e-3)
        cell.generate_mesh(density=8)
        ground = [t for t in cell.mesh.tris if t.phys == cell._TAG_GROUND_PLANE]
        assert ground
        R, T = cell.reflection_transmission(10e9)
        assert abs(abs(R) - 1) < 1e-3
        assert T == 0

    def test_normal_incidence_formulas_refuse_an_angle(self, bare_cell):
        with pytest.raises(ValueError, match="normal incidence"):
            bare_cell.surface_impedance(10e9, theta=30.0)

    def test_effective_parameters_requires_fss(self, bare_cell):
        """effective_parameters should raise for non-FSS cell."""
        with pytest.raises(ValueError, match="FSS"):
            bare_cell.effective_parameters(10e9)


# ---------------------------------------------------------------------------
# data/unit_cell_bare_d8.msh: UnitCellDesign(period_x=5e-3, period_y=5e-3,
# substrate_height=1e-3, substrate_eps_r=3.5) without a patch,
# generate_mesh(density=8), gmsh 4.15.0, 466 tets. The air above the slab is
# the default lambda/2 at 10 GHz, 14.990 mm, so the port plane is at
# z = 15.990 mm.
_BARE_MESH = str(Path(__file__).parent / "data" / "unit_cell_bare_d8.msh")

def _bare_cell_from_mesh():
    cell = UnitCellDesign(
        period_x=5e-3,
        period_y=5e-3,
        substrate_height=1.0e-3,
        substrate_eps_r=3.5,
    )
    cell.load_mesh(_BARE_MESH)
    return cell


def grounded_slab_reflection(freq, eps_r, h, d, theta=0.0, pol="TE"):
    """Reflection of a PEC-backed dielectric slab, exp(+j omega t).

    With kz = sqrt(eps_r k0^2 - kx^2) in the slab and kz0 in air, the slab
    has input impedance j Z tan(kz h), where Z / Z_air = kz0 / kz for TE and
    kz / (eps_r kz0) for TM. The tangential field at a port plane d above it
    is reflected by (Zs - 1) / (Zs + 1) exp(-2 j kz0 d).
    """
    k0 = 2 * np.pi * freq / 299792458.0
    kx = k0 * np.sin(np.radians(theta))
    kz0, kz = np.sqrt(k0**2 - kx**2), np.sqrt(eps_r * k0**2 - kx**2)
    z = kz0 / kz if pol == "TE" else kz / (eps_r * kz0)
    zs = 1j * z * np.tan(kz * h)
    return complex((zs - 1) / (zs + 1) * np.exp(-2j * kz0 * d))


@pytest.mark.parametrize("pol", ["TE", "TM"])
@pytest.mark.parametrize("theta,phi", [(0, 0), (30, 0), (30, 90), (45, 25)])
def test_grounded_slab_reflection_phase(theta, phi, pol):
    """Known answer on the coarse mesh above (466 tets).

    Until 1.1.1 the port gave -170.6, -174.1 and -176.0 deg at 8, 10 and
    12 GHz at normal incidence, where the exact phases are -127.7, +155.1
    and +77.6 deg.
    """
    cell = _bare_cell_from_mesh()
    for f in (8e9, 10e9, 12e9):
        R, _ = cell.reflection_transmission(f, theta=theta, phi=phi, pol=pol)
        ref = grounded_slab_reflection(
            f, 3.5, 1.0e-3, cell.air_height_above, theta, pol)
        assert abs(abs(R) - 1.0) < 1e-3
        assert abs(np.degrees(np.angle(R / ref))) < 3.0
