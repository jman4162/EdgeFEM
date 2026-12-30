#pragma once

#include <Eigen/Core>
#include <Eigen/Sparse>
#include <complex>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "edgefem/bc.hpp"
#include "edgefem/materials/dispersive.hpp"
#include "edgefem/mesh.hpp"
#include "edgefem/periodic.hpp"
#include "edgefem/ports/port_eigensolve.hpp"
#include "edgefem/ports/wave_port.hpp"
#include "edgefem/solver.hpp"

namespace edgefem {

using VecC = Eigen::VectorXcd;
using SpMatC = Eigen::SparseMatrix<std::complex<double>>;

struct PMLRegionSpec {
  Eigen::Vector3d sigma_max = Eigen::Vector3d::Zero();
  Eigen::Vector3d thickness = Eigen::Vector3d::Zero();
  double grading_order = 3.0;
};

struct PMLDiagnostic {
  int region_tag = 0;
  Eigen::Vector3d sigma_max = Eigen::Vector3d::Zero();
  Eigen::Vector3d thickness = Eigen::Vector3d::Zero();
  Eigen::Vector3d reflection_est = Eigen::Vector3d::Ones();
};

/// ABC formulation variants for port boundary treatment
enum class PortABCType {
  None,           ///< No port ABC (default)
  Beta,           ///< j*beta (propagation constant)
  BetaNorm,       ///< j*beta/k0 (dimensionless form)
  ImpedanceMatch, ///< j*beta*sqrt(Z0/eta0) (impedance matched)
  ModalAdmittance ///< j*omega*eps0/Z0 (modal admittance based)
};

struct MaxwellParams {
  double omega = 0.0;
  std::complex<double> eps_r = 1.0;
  std::complex<double> mu_r = 1.0;

  // Region-based material assignment (takes precedence over global eps_r/mu_r)
  // Maps physical group tag to complex relative permittivity/permeability.
  // Elements with unassigned tags use the global eps_r/mu_r values above.
  std::unordered_map<int, std::complex<double>> eps_r_regions;
  std::unordered_map<int, std::complex<double>> mu_r_regions;

  // Dispersive material models per region (takes precedence over eps_r_regions)
  // When a region has a dispersive model, eps is evaluated at the current
  // omega. Maps physical group tag to dispersive material model.
  std::unordered_map<int, std::shared_ptr<materials::DispersiveMaterial>>
      eps_models;
  std::unordered_map<int, std::shared_ptr<materials::DispersiveMaterial>>
      mu_models;

  // Absorbing layer (experimental). Elements in a PML region get the
  // isotropic factor s = 1 - j sigma / omega (exp(+j omega t); sigma in
  // 1/s) as eps = mu = s: reflectionless only for a normally incident plane
  // wave, not a uniaxial PML. Uniform sigma on every pml_regions element:
  double pml_sigma = 0.0;
  // Physical region tags that should be treated as PML
  std::unordered_set<int> pml_regions;
  // Graded spec per region: sigma_axis = sigma_max (xi)^grading_order, with
  // xi rising from 0 at the inner interface to 1 at the region's face on the
  // mesh boundary over `thickness`. The per-axis losses are summed into one
  // isotropic s. Takes precedence over pml_regions for the same tag.
  std::unordered_map<int, PMLRegionSpec> pml_tensor_regions;
  bool enforce_pml_heuristics = true;
  // First-order absorbing boundary condition n x curl E + j k0 n x n x E = 0
  // on outer faces: adds j k0 times the boundary surface mass matrix
  // (abc_surface_matrix). The coefficient is that of free space (mu_r = 1,
  // eps_r = 1) on every ABC face.
  bool use_abc = false;
  // Surface tags to apply ABC to. When non-empty, ABC is only applied to
  // triangles matching these physical tags. When empty, ABC applies to ALL
  // boundary triangles (backward-compatible default).
  std::unordered_set<int> abc_surface_tags;
  // Enable ABC damping at port edges (j*beta added to diagonal)
  // This improves wave absorption at ports for better S-parameter accuracy
  bool use_port_abc = false;
  // Port ABC formulation type (only used if use_port_abc = true)
  PortABCType port_abc_type = PortABCType::Beta;
  // Unused: no code path reads it (gap ports need no weight scaling). Kept
  // so existing callers that set it still compile.
  double port_weight_scale = 1.0;
  // Scaling of the port ABC operator jβ·M_s in calculate_sparams_eigenmode.
  // The correct value for the assembled surface mass matrix is 1.0; the
  // knob remains only as a diagnostic. (Before the assembled operator, a
  // diagonal-lumped approximation required an empirical 0.5 here.)
  double port_abc_scale = 1.0;
  // Unused: no code path reads it (calculate_sparams_eigenmode is the
  // eigenmode path). Kept so existing callers that set it still compile.
  bool use_eigenmode_excitation = false;
  // Modal and Floquet ports (any port not built by build_lumped_port) get
  // the 1.0.0 port terms in calculate_sparams(_with_fields),
  // frequency_sweep and calculate_sparams_periodic, and their S-parameters
  // are not validated (WR-90 gives |S11| = 2.41 at 8 GHz). Those functions
  // throw std::invalid_argument on a Modal port unless this is true.
  // calculate_sparams_eigenmode and calculate_sparams_floquet are the
  // validated modal paths and ignore it.
  bool allow_unvalidated_ports = false;

  /// Get effective permittivity for a given physical region tag
  /// (non-dispersive). Returns region-specific value if defined, otherwise
  /// global eps_r. Note: For dispersive materials, use get_eps_r(phys_tag,
  /// omega) instead.
  std::complex<double> get_eps_r(int phys_tag) const {
    auto it = eps_r_regions.find(phys_tag);
    return (it != eps_r_regions.end()) ? it->second : eps_r;
  }

  /// Get effective permittivity for a given physical region tag with frequency.
  /// Priority: dispersive model > static region value > global eps_r.
  /// @param phys_tag Physical group tag
  /// @param omega Angular frequency (rad/s) for dispersive evaluation
  std::complex<double> get_eps_r(int phys_tag, double omega) const {
    // First check for dispersive model
    auto model_it = eps_models.find(phys_tag);
    if (model_it != eps_models.end() && model_it->second) {
      return model_it->second->eval_eps(omega);
    }
    // Fall back to static region value or global
    auto it = eps_r_regions.find(phys_tag);
    return (it != eps_r_regions.end()) ? it->second : eps_r;
  }

  /// Get effective permeability for a given physical region tag
  /// (non-dispersive). Returns region-specific value if defined, otherwise
  /// global mu_r. Note: For dispersive materials, use get_mu_r(phys_tag, omega)
  /// instead.
  std::complex<double> get_mu_r(int phys_tag) const {
    auto it = mu_r_regions.find(phys_tag);
    return (it != mu_r_regions.end()) ? it->second : mu_r;
  }

  /// Get effective permeability for a given physical region tag with frequency.
  /// Priority: dispersive model > static region value > global mu_r.
  /// @param phys_tag Physical group tag
  /// @param omega Angular frequency (rad/s) for dispersive evaluation
  std::complex<double> get_mu_r(int phys_tag, double omega) const {
    // First check for dispersive model
    auto model_it = mu_models.find(phys_tag);
    if (model_it != mu_models.end() && model_it->second) {
      return model_it->second->eval_mu(omega);
    }
    // Fall back to static region value or global
    auto it = mu_r_regions.find(phys_tag);
    return (it != mu_r_regions.end()) ? it->second : mu_r;
  }
};

struct MaxwellAssembly {
  SpMatC A;
  VecC b;
  std::vector<PMLDiagnostic> diagnostics;
};

MaxwellAssembly
assemble_maxwell(const Mesh &mesh, const MaxwellParams &p, const BC &bc,
                 const std::vector<WavePort> &ports,
                 int active_port_idx = -1); // -1 for no active port

/// Assemble Maxwell system with periodic boundary conditions:
/// assemble_maxwell followed by eliminate_periodic.
///
/// @param mesh Volume mesh with periodic surfaces
/// @param p Maxwell parameters (frequency, materials, PML)
/// @param bc PEC boundary conditions
/// @param pbc Periodic boundary conditions with edge pairs and phase shift
/// @param ports Wave port definitions
/// @param active_port_idx Index of active port (-1 for no excitation)
/// @return Assembled system with periodic constraints applied
MaxwellAssembly assemble_maxwell_periodic(const Mesh &mesh,
                                          const MaxwellParams &p, const BC &bc,
                                          const PeriodicBC &pbc,
                                          const std::vector<WavePort> &ports,
                                          int active_port_idx = -1);

/// Eliminate the slave edges of `pbc` from A x = b in place (sparse):
/// with x = P y, x(slave) = c x(master), c = phase_shift * orient (0 when
/// the master is PEC), A becomes P^H A P and b becomes P^H b; slave rows
/// get a unit diagonal and zero RHS. PEC slaves are left as they are.
/// Throws std::invalid_argument on a slave listed twice or an edge that is
/// both master and slave.
void eliminate_periodic(SpMatC &A, VecC &b, const PeriodicBC &pbc,
                        const BC &bc);

/// Full solution from the solution of an eliminated system: every slave
/// edge gets c times its master's value.
VecC expand_periodic(const VecC &x_reduced, const PeriodicBC &pbc,
                     const BC &bc);

// ---------------------------------------------------------------------------
// Port network terms used by assemble_maxwell, calculate_sparams,
// frequency_sweep and calculate_sparams_periodic. The derivation is in
// src/assemble_maxwell.cpp. The terms depend on WavePort::kind:
//   Lumped (build_lumped_port): gap port. `weights` are the voltage
//     functional, V = sum_k conj(weights_k) x(edges_k) in volts
//     (build_lumped_port sets weights = w / W, with w the surface-integral
//     weights and W the strip width).
//   Modal (every other builder): the 1.0.0 terms, kept unchanged and not
//     validated. calculate_sparams_eigenmode is the validated modal path.
// Dirichlet (PEC) edges are skipped in all of these functions.
// ---------------------------------------------------------------------------

/// Frequency-independent gap-port load L = sum_p (eta0 / Z0_p) v_p v_p^H
/// over the Lumped ports with a nonzero Z0 and one weight per edge. The
/// system matrix gets j k0 L, the load of a resistor Z0_p across each port
/// gap. Modal ports are left out (see modal_port_load_matrix).
SpMatC port_load_matrix(const std::vector<WavePort> &ports, const BC &bc,
                        int num_edges);

/// The 1.0.0 modal port load Y = sum_p w_p w_p^H / Z0_p over the Modal
/// ports with a nonzero Z0 and one weight per edge. Added to the system
/// matrix as is (no j k0 factor).
SpMatC modal_port_load_matrix(const std::vector<WavePort> &ports, const BC &bc,
                              int num_edges);

/// Frequency-independent part of the first-order ABC: the surface mass
/// matrix int_S N_i . N_j dS over the ABC triangles (p.abc_surface_tags, or
/// every triangle in mesh.tris when that set is empty), PEC edges left out.
/// The system matrix gets j k0 times it. All zero when p.use_abc is false.
SpMatC abc_surface_matrix(const Mesh &mesh, const MaxwellParams &p,
                          const BC &bc);

/// Right-hand side for an excitation of `port`. Lumped: a unit incident
/// power wave (a = 1), a Norton source of current 2 / sqrt(Z0) across the
/// gap, b = j k0 eta0 (2 / sqrt(Z0)) v. Modal: the 1.0.0 source
/// b = 2 w / sqrt(Z0) (k0 unused).
VecC port_excitation(const WavePort &port, const BC &bc, int num_edges,
                     double k0);

/// Port voltage V = v^H x.
std::complex<double> port_voltage(const WavePort &port, const BC &bc,
                                  const VecC &x);

/// S-parameter column for an excitation of port `active`. Lumped active
/// port (a = 1): S(j, active) = V_j / sqrt(Z0_j) - delta(j, active), NaN for
/// a port without a load. Modal active port (1.0.0):
/// S(j, active) = V_j / sqrt(Z0_active) - delta(j, active).
void fill_sparam_column(Eigen::MatrixXcd &S, int active,
                        const std::vector<WavePort> &ports, const BC &bc,
                        const VecC &x);

/// True when any port has kind PortKind::Modal.
bool has_modal_ports(const std::vector<WavePort> &ports);

/// Prints a warning to stderr, once per process, when `ports` holds a Modal
/// port: the 1.0.0 terms it gets there are not validated.
/// assemble_maxwell (so also assemble_maxwell_periodic) calls it, as do the
/// S-parameter functions when p.allow_unvalidated_ports lets a Modal port
/// through; calculate_sparams_eigenmode and calculate_sparams_floquet do not.
void warn_modal_sparams(const std::vector<WavePort> &ports);

/// Throws std::invalid_argument when `ports` holds a Modal port and
/// p.allow_unvalidated_ports is false. calculate_sparams(_with_fields),
/// frequency_sweep and calculate_sparams_periodic call it; the message
/// names `caller` and points to calculate_sparams_eigenmode and
/// calculate_sparams_floquet.
void check_modal_ports_allowed(const std::vector<WavePort> &ports,
                               const MaxwellParams &p, const char *caller);

/// Throws std::invalid_argument when `ports` holds both Lumped and Modal
/// ports: their S definitions differ, so calculate_sparams(_with_fields),
/// frequency_sweep and calculate_sparams_periodic refuse a mix.
void check_port_kinds(const std::vector<WavePort> &ports);

/// N-port S-matrix: the loaded system is assembled and factored once
/// (direct solver) and solved for one right-hand side per port. The
/// factored system holds only the non-Dirichlet edges (FreeDofs); a failed
/// solve gives a NaN column. Lumped ports get the gap-port terms. Modal
/// ports get the 1.0.0 terms, whose S-parameters are not validated: a Modal
/// port throws std::invalid_argument unless p.allow_unvalidated_ports is
/// set. Modal ports are verified only through calculate_sparams_eigenmode
/// and calculate_sparams_floquet.
Eigen::MatrixXcd calculate_sparams(const Mesh &mesh, const MaxwellParams &p,
                                   const BC &bc,
                                   const std::vector<WavePort> &ports,
                                   const SolveOptions &opts = SolveOptions());

/// S-matrix and the field solutions it was computed from.
struct SParamSolution {
  Eigen::MatrixXcd S;
  std::vector<VecC> x; // x[k]: solution with port k excited (a_k = 1), one
                       // entry per mesh edge, zero on Dirichlet edges;
                       // empty if that solve failed
};

/// calculate_sparams() that also returns the field solutions, so a caller
/// that needs both the S-matrix and the fields factors the system once.
SParamSolution
calculate_sparams_with_fields(const Mesh &mesh, const MaxwellParams &p,
                              const BC &bc, const std::vector<WavePort> &ports,
                              const SolveOptions &opts = SolveOptions());

/// Deprecated: returns the ports unchanged, Lumped and Modal alike, and
/// prints a one-time warning to stderr. The gap-port formulation needs no
/// weight normalization; the former scaling (w^H A^-1 w = Z0) is what made a
/// lossless port look matched. In 1.0.0 it rescaled the weights of any port
/// in place. Kept for one release so callers do not break.
void normalize_port_weights(const Mesh &mesh, const MaxwellParams &p,
                            const BC &bc, std::vector<WavePort> &ports,
                            const SolveOptions &opts = SolveOptions());

/// Calculate S-parameters with periodic boundary conditions, for unit cell
/// simulations under Floquet excitation. Port terms as in
/// calculate_sparams. Floquet ports are Modal: here their S-parameters use
/// the 1.0.0 terms and are not validated, so the call throws
/// std::invalid_argument unless p.allow_unvalidated_ports is set. Use
/// calculate_sparams_floquet instead.
Eigen::MatrixXcd calculate_sparams_periodic(const Mesh &mesh,
                                            const MaxwellParams &p,
                                            const BC &bc, const PeriodicBC &pbc,
                                            const std::vector<WavePort> &ports);

/// Calculate S-parameters using direct eigenmode excitation.
/// Uses 3D FEM eigenvectors as port weights, and a first-order modal ABC
/// with the ASSEMBLED port surface mass matrix: A += jβ·M_s per port,
/// RHS = 2jβ·M_s·e_inc, with e^H M_s e = 1 normalization and M_s-weighted
/// modal extraction. Still a single-mode first-order ABC: higher-order and
/// evanescent content at the port is not absorbed.
///
/// The ports must have been built with build_wave_port_from_eigenvector()
/// to contain the eigenvector-based weights and mode parameters (beta, kc,
/// etc).
///
/// The matrix is assembled once and solved on the non-PEC edges for one
/// right-hand side per port (with opts.use_direct, one factorization).
/// Each port mode's sign/phase is fixed (largest component of its
/// face-integrated field real and positive), so S(j, i) does not depend
/// on the eigensolver's sign. A port below cutoff gives an all-NaN S; a
/// failed solve gives a NaN column.
///
/// @param mesh Volume mesh
/// @param p Maxwell parameters (omega required; leave port_abc_scale = 1.0)
/// @param bc PEC boundary conditions
/// @param ports Wave ports from build_wave_port_2d (preferred) or
///              build_wave_port_from_eigenvector
/// @param opts Linear solver options
/// @return N×N S-parameter matrix
Eigen::MatrixXcd
calculate_sparams_eigenmode(const Mesh &mesh, const MaxwellParams &p,
                            const BC &bc, const std::vector<WavePort> &ports,
                            const SolveOptions &opts = SolveOptions());

/// calculate_sparams_eigenmode() that also returns the field solution for
/// each excited port (x[k], one entry per mesh edge, zero on PEC edges;
/// empty when that solve failed or a port is below cutoff).
SParamSolution calculate_sparams_eigenmode_with_fields(
    const Mesh &mesh, const MaxwellParams &p, const BC &bc,
    const std::vector<WavePort> &ports,
    const SolveOptions &opts = SolveOptions());

/// S-parameters of a periodic cell between ports from build_floquet_port:
/// the port operator of calculate_sparams_eigenmode on the system reduced by
/// the periodic constraints. Reflection and transmission are those of the
/// tangential electric field of the specular mode, referred to the port
/// planes.
///
/// @param pbcs Periodic faces, one entry per direction, each with the phase
///             of the ports' k_t (set_floquet_phase). A direction left out
///             ends in PMC (natural) or PEC (in bc) walls, which is exact
///             when the cell and the incident field are symmetric in it.
Eigen::MatrixXcd
calculate_sparams_floquet(const Mesh &mesh, const MaxwellParams &p,
                          const BC &bc, const std::vector<PeriodicBC> &pbcs,
                          const std::vector<WavePort> &ports,
                          const SolveOptions &opts = SolveOptions());

/// calculate_sparams_floquet() that also returns the field solutions.
SParamSolution calculate_sparams_floquet_with_fields(
    const Mesh &mesh, const MaxwellParams &p, const BC &bc,
    const std::vector<PeriodicBC> &pbcs, const std::vector<WavePort> &ports,
    const SolveOptions &opts = SolveOptions());

} // namespace edgefem
