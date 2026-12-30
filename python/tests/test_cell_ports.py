"""Known answers for the plane-wave ports of a unit cell.

build_tem_port with calculate_sparams_eigenmode covers normal incidence on a
mirror-symmetric cell between PEC and PMC walls; build_floquet_port with
calculate_sparams_floquet covers any angle on a cell with periodic faces.
References are closed forms, exp(+j omega t). Meshes are made here with gmsh.
"""

import numpy as np
import pytest

pyedgefem = pytest.importorskip("pyedgefem", reason="pyedgefem not built")
gmsh = pytest.importorskip("gmsh")
import pyedgefem as em

C0 = 299792458.0
F = 10e9
K0 = 2 * np.pi * F / C0
Z1, D, LZ, W = 6e-3, 3e-3, 15e-3, 4e-3  # slab from Z1 to Z1 + D in a W x W x LZ box


def _write(path):
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.model.mesh.generate(3)
    gmsh.write(str(path))
    return em.load_gmsh(str(path))


@pytest.fixture
def occ():
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    yield gmsh.model.occ
    gmsh.finalize()


def slab_mesh(occ, path, h, structured=False):
    """Air, slab (region 101), air; ports 1 and 2, x faces 5 and 6, y faces 7 and 8.

    A structured mesh splits a regular grid of spacing h, so halving h halves every element.
    """
    zs = [0, Z1, Z1 + D, LZ]
    boxes = [occ.addBox(0, 0, a, W, W, b - a) for a, b in zip(zs, zs[1:])]
    occ.fragment([(3, boxes[0])], [(3, b) for b in boxes[1:]])
    occ.synchronize()
    model = gmsh.model
    volumes = sorted(model.getEntities(3), key=lambda e: occ.getCenterOfMass(*e)[2])
    for i, (_, tag) in enumerate(volumes):
        model.addPhysicalGroup(3, [tag], 100 + i)
    walls = {1: (2, 0), 2: (2, LZ), 5: (0, 0), 6: (0, W), 7: (1, 0), 8: (1, W)}
    faces = {tag: [] for tag in walls}
    for _, face in model.getEntities(2):
        centre = occ.getCenterOfMass(2, face)
        for tag, (axis, value) in walls.items():
            if abs(centre[axis] - value) < 1e-9:
                faces[tag].append(face)
    for tag, members in faces.items():
        members.sort(key=lambda s: occ.getCenterOfMass(2, s)[2])
        model.addPhysicalGroup(2, members, tag)
    for low, high, (dx, dy) in ((5, 6, (W, 0)), (7, 8, (0, W))):
        shift = [1, 0, 0, dx, 0, 1, 0, dy, 0, 0, 1, 0, 0, 0, 0, 1]
        model.mesh.setPeriodic(2, faces[high], faces[low], shift)
    gmsh.option.setNumber("Mesh.MeshSizeMin", h)
    gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    if structured:
        for _, line in model.getEntities(1):
            model.mesh.setTransfiniteCurve(line, round(occ.getMass(1, line) / h) + 1)
        for _, face in model.getEntities(2):
            model.mesh.setTransfiniteSurface(face)
        for _, volume in model.getEntities(3):
            model.mesh.setTransfiniteVolume(volume)
    return _write(path)


def slab(eps, mu, theta=0.0, pol="TE"):
    """Tangential-field S11 and S21 of the slab at the port planes."""
    kx = K0 * np.sin(theta)
    g0 = 1j * np.sqrt(K0**2 - kx**2)
    g = np.sqrt(kx**2 - eps * mu * K0**2 + 0j)
    g = -g if g.real < 0 or (g.real == 0 and g.imag < 0) else g
    z = g / (eps * g0) if pol == "TM" else mu * g0 / g
    r, p = (z - 1) / (z + 1), np.exp(-g * D)
    den = 1 - r**2 * p**2
    s11 = r * (1 - p**2) / den * np.exp(-2 * g0 * Z1)
    return s11, p * (1 - r**2) / den * np.exp(-g0 * (LZ - D))


def params(eps=1.0, mu=1.0, f=F):
    p = em.MaxwellParams()
    p.omega = 2 * np.pi * f
    p.eps_r_regions = {101: complex(eps)}
    p.mu_r_regions = {101: complex(mu)}
    return p


def direct():
    opts = em.SolveOptions()
    opts.use_direct = True
    return opts


def pec(mesh, *tags):
    bc = em.build_edge_pec(mesh, tags[0])
    for tag in tags[1:]:
        for edge in em.build_edge_pec(mesh, tag).dirichlet_edges:
            bc.add_pec_edge(edge)
    return bc


def tem_solve(mesh, bc, p):
    ports = [em.build_tem_port(mesh, t, np.array([1.0, 0, 0])) for t in (1, 2)]
    return np.array(em.calculate_sparams_eigenmode(mesh, p, bc, ports, direct()))


MATERIALS = [
    (4, 1),
    (4 - 0.4j, 1),
    (1, 4),
    (2, 2),
    (3 - 0.3j, 1.5 - 0.15j),
    (-2 - 0.1j, 1),
    (-2 - 0.1j, -1.5 - 0.1j),
]


def tem_errors(mesh):
    """Larger of |dS11| and |dS21| for each of MATERIALS."""
    bc = pec(mesh, 5, 6)
    errors = []
    for eps, mu in MATERIALS:
        S = tem_solve(mesh, bc, params(eps, mu))
        s11, s21 = slab(eps, mu)
        errors.append(max(abs(S[0, 0] - s11), abs(S[1, 0] - s21)))
    return np.array(errors)


def test_tem_slab_any_material(occ, tmp_path):
    """Lossy, magnetic and negative slabs at 1 mm. Measured max |dS| 0.0084."""
    assert max(tem_errors(slab_mesh(occ, tmp_path / "slab.msh", 1e-3))) < 0.01


def test_tem_slab_converges_at_second_order(occ, tmp_path):
    """Measured 3.8 to 4.5 times smaller from 1 to 0.5 mm.

    On structured meshes: the errors of unstructured ones scatter by up to 34% about the trend
    (docs/validation.md), and Gmsh makes different ones on Linux and macOS. The ratio of two of
    them was 3.5 to 3.9 on macOS, and 2.5 for one material on Linux.
    """
    coarse = tem_errors(slab_mesh(occ, tmp_path / "coarse.msh", 1e-3, structured=True))
    gmsh.clear()
    fine = tem_errors(slab_mesh(occ, tmp_path / "fine.msh", 0.5e-3, structured=True))
    assert min(coarse / fine) > 3


@pytest.mark.parametrize("pol", ["TE", "TM"])
def test_floquet_slab_at_oblique_incidence(occ, tmp_path, pol):
    """0 to 60 deg in two planes, periodic in x and y. Measured max |dS| 0.008."""
    mesh = slab_mesh(occ, tmp_path / "slab.msh", 1e-3)
    pairs = [
        em.build_periodic_pairs(mesh, 5, 6, np.array([W, 0, 0])),
        em.build_periodic_pairs(mesh, 7, 8, np.array([0, W, 0])),
    ]
    eps = 4 - 0.1j

    def solve(theta, phi):
        for pair in pairs:
            em.set_floquet_phase(
                pair, K0 * np.sin(theta) * np.array([np.cos(phi), np.sin(phi)]))
        ports = [
            em.build_floquet_port(
                mesh, t, K0, theta, phi, getattr(em.ModePolarization, pol))
            for t in (1, 2)
        ]
        return np.array(em.calculate_sparams_floquet(
            mesh, params(eps), em.BC(), pairs, ports, direct()))

    for phi in (0.0, np.radians(35)):
        for theta in np.radians([0, 30, 45, 60]):
            S = solve(theta, phi)
            s11, s21 = slab(eps, 1, theta, pol)
            assert abs(S[0, 0] - s11) < 0.02
            assert abs(S[1, 0] - s21) < 0.02
            # Reciprocity swaps the ports and reverses k_t. It holds on any mesh.
            np.testing.assert_allclose(solve(theta, phi + np.pi), S.T, atol=1e-9)


def test_floquet_port_at_normal_incidence_is_the_tem_port(occ, tmp_path):
    mesh = slab_mesh(occ, tmp_path / "slab.msh", 2e-3)
    tem = em.build_tem_port(mesh, 1, np.array([2.0, 0, 0]))
    floquet = em.build_floquet_port(mesh, 1, K0, 0.0, 0.0, em.ModePolarization.TM)
    assert tem.edges == floquet.edges
    np.testing.assert_allclose(np.array(tem.weights), np.array(floquet.weights))


def test_ports_refuse_bad_input(occ, tmp_path):
    mesh = slab_mesh(occ, tmp_path / "slab.msh", 2e-3)
    with pytest.raises(ValueError, match="99"):
        em.build_tem_port(mesh, 99, np.array([1.0, 0, 0]))
    with pytest.raises(ValueError, match="zero"):
        em.build_tem_port(mesh, 1, np.zeros(3))
    with pytest.raises(ValueError, match="theta"):
        em.build_floquet_port(mesh, 1, K0, np.pi / 2, 0.0, em.ModePolarization.TE)


# --- thin metal inside the cell -------------------------------------------


def strip_mesh(occ, path, period, width, length, edge, along):
    """Zero-thickness strip (tag 9) across the middle of the box, refined to `edge` at its rims.

    The box is one period wide and `edge`-scaled thin along the strip.
    """
    thin = 0.2e-3
    lx, ly = (thin, period) if along == "x" else (period, thin)
    boxes = [occ.addBox(0, 0, z, lx, ly, length / 2) for z in (0, length / 2)]
    low = (period - width) / 2
    strip = (
        occ.addRectangle(0, low, length / 2, lx, width)
        if along == "x"
        else occ.addRectangle(low, 0, length / 2, width, ly)
    )
    occ.fragment([(3, b) for b in boxes], [(2, strip)])
    occ.synchronize()
    model = gmsh.model
    model.addPhysicalGroup(3, [e[1] for e in model.getEntities(3)], 100)
    across = 1 if along == "x" else 0
    faces = {1: [], 2: [], 5: [], 9: []}
    for _, face in model.getEntities(2):
        c = occ.getCenterOfMass(2, face)
        if abs(c[2]) < 1e-9:
            faces[1].append(face)
        elif abs(c[2] - length) < 1e-9:
            faces[2].append(face)
        elif min(abs(c[0]), abs(c[0] - lx)) < 1e-9:
            faces[5].append(face)
        elif abs(c[2] - length / 2) < 1e-9 and abs(c[across] - period / 2) < 1e-6:
            faces[9].append(face)
    for tag, members in faces.items():
        model.addPhysicalGroup(2, members, tag)
    rims = []
    for _, line in model.getEntities(1):
        c = occ.getCenterOfMass(1, line)
        if abs(c[2] - length / 2) < 1e-9 and min(
                abs(c[across] - low), abs(c[across] - low - width)) < 1e-9:
            rims.append(line)
    field = model.mesh.field
    distance, size = field.add("Distance"), field.add("MathEval")
    field.setNumbers(distance, "CurvesList", rims)
    field.setNumber(distance, "Sampling", 60)
    field.setString(size, "F", f"{edge}+0.15*F{distance}")
    field.setAsBackgroundMesh(size)
    for name in ("ExtendFromBoundary", "FromPoints", "FromCurvature"):
        gmsh.option.setNumber(f"Mesh.MeshSize{name}", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.8e-3)
    return _write(path)


def grid_factor(period, opening, wavelength):
    """Marcuvitz, Waveguide Handbook, sec. 5.18 and 5.19, at normal incidence."""
    b = np.sin(np.pi * opening / (2 * period))
    a = 1 / np.sqrt(1 - (period / wavelength) ** 2) - 1
    top = (1 - b**2 / 4) * 2 * a + 4 * b**2 * a**2
    bottom = 1 - b**2 / 4 + b**2 * (1 + b**2 / 2 - b**4 / 8) * 2 * a + 2 * b**6 * a**2
    return period / wavelength * (np.log(1 / b) + 0.5 * (1 - b**2) ** 2 * top / bottom)


@pytest.mark.parametrize("along,edge,bar", [("x", 25e-6, 0.03), ("y", 12e-6, 0.03)])
def test_thin_strip_grid(occ, tmp_path, along, edge, bar):
    """A 2 mm strip in a 4 mm period, E along ("x") and across ("y") it.

    Metal edges converge at first order in the element size there: E along
    the strip is off by 2.4 / 1.4 / 0.9 % at 25 / 12 / 6 um, E across it by
    3.6 / 2.2 / 1.4 %.
    """
    period, width, length = 4e-3, 2e-3, 16e-3
    mesh = strip_mesh(occ, tmp_path / "strip.msh", period, width, length, edge, along)
    S = tem_solve(mesh, pec(mesh, 5, 9), params())
    sheet = 2 / (S[1, 0] * np.exp(1j * K0 * length)) - 2  # shunt admittance times eta0
    lam = C0 / F
    if along == "x":
        exact = -1 / grid_factor(period, width, lam)
    else:
        exact = 4 * grid_factor(period, period - width, lam)
    assert sheet.imag == pytest.approx(exact, rel=bar)
    assert abs(sheet.real) < 0.005 * max(1, abs(sheet.imag))
