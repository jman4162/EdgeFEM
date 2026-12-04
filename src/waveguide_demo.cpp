#include <iostream>
#include <vector>

#include "edgefem/io/touchstone.hpp"
#include "edgefem/maxwell.hpp"
#include "edgefem/mesh.hpp"
#include "edgefem/ports/wave_port.hpp"

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"

using namespace edgefem;

int main() {
  // WR-90 section from examples/rect_waveguide.msh: PEC walls tag 1, ports
  // tags 2 and 3. Uses the validated wave-port path (2D port modes and
  // calculate_sparams_eigenmode), as in tests/benchmark_wr90.cpp.
  Mesh mesh = load_gmsh_v2("examples/rect_waveguide.msh");
  BC bc = build_edge_pec(mesh, 1);
  const RectWaveguidePort dims{0.02286, 0.01016};
  const double kc_sq = (M_PI / dims.a) * (M_PI / dims.a);

  double f0 = 8e9;  // Hz
  double f1 = 12e9; // Hz
  int N = 11;

  std::vector<double> freqs;
  std::vector<SParams2> s_params;

  std::cout << "Running frequency sweep...\n";
  for (int i = 0; i < N; ++i) {
    double f = f0 + (f1 - f0) * i / (N - 1);
    freqs.push_back(f);

    MaxwellParams p;
    p.omega = 2 * M_PI * f;

    const PortMode mode = solve_te10_mode(dims, f);
    std::vector<WavePort> ports;
    ports.push_back(
        build_wave_port_2d(mesh, 2, mode, bc.dirichlet_edges, kc_sq));
    ports.push_back(
        build_wave_port_2d(mesh, 3, mode, bc.dirichlet_edges, kc_sq));

    auto S = calculate_sparams_eigenmode(mesh, p, bc, ports);

    SParams2 s2;
    s2.s11 = S(0, 0);
    s2.s21 = S(1, 0);
    s2.s12 = S(0, 1);
    s2.s22 = S(1, 1);
    s_params.push_back(s2);

    std::cout << "f=" << f / 1e9 << " GHz, |S11|=" << std::abs(s2.s11)
              << ", |S21|=" << std::abs(s2.s21) << "\n";
  }

  write_touchstone("waveguide_sparams.s2p", freqs, s_params);
  std::cout << "Wrote waveguide_sparams.s2p\n";

  return 0;
}

#pragma GCC diagnostic pop
