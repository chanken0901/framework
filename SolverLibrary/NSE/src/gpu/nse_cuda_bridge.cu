#include <cuda_runtime.h>
#include <cub/device/device_reduce.cuh>
#if defined(NSE_CUDA_AWARE_MPI)
#include <mpi.h>
#if defined(OPEN_MPI)
#include <mpi-ext.h>
#endif
#endif
#if defined(NSE_FORCING_CUFFTMP) || defined(NSE_INIT_CUFFTMP)
#include <cufftMp.h>
#include <mpi.h>
#elif defined(NSE_FORCING_CUFFT) || defined(NSE_INIT_CUFFT)
#include <cufft.h>
#endif

#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdio>
#include <cstring>
#include <limits>
#include <new>
#include <string>

#if defined(_WIN32)
#define NSE_CUDA_EXPORT extern "C" __declspec(dllexport)
#else
#define NSE_CUDA_EXPORT extern "C"
#endif

namespace {

constexpr int convective_keep2 = 1;
constexpr int convective_keep6 = 2;
constexpr int convective_weno5z_roe = 3;
constexpr int convective_hybrid = 4;
constexpr int sensor_ducros_pressure = 1;
constexpr int halo_direction_y = 1;
constexpr int halo_direction_z = 2;
constexpr int halo_side_low = -1;
constexpr int halo_side_high = 1;
constexpr int boundary_periodic = 0;
constexpr int boundary_non_reflecting = 1;
constexpr int boundary_reflective = 2;
constexpr int boundary_dirichlet = 3;
constexpr int boundary_face_count = 6;
constexpr int boundary_face_x_min = 0;
constexpr int boundary_face_x_max = 1;
constexpr int boundary_face_y_min = 2;
constexpr int boundary_face_y_max = 3;
constexpr int boundary_face_z_min = 4;
constexpr int boundary_face_z_max = 5;

thread_local std::string last_error;

struct GridView {
  bool variable_viscosity = true;
  double viscosity_temperature_ref = 1.0;
  double sutherland_ratio = 110.4/273.15;
  double transport_gamma = 1.4;
  const double* axis_center[3]{};
  const double* axis_width[3]{};
  const double* axis_keep6_metric[3]{};
  double axis_domain_length[3]{};
  const double* axis_weno[3]{};
  int nx;
  int ny;
  int nz;
  int nghost;
  int nx_total;
  int ny_total;
  int nz_total;
  std::size_t cell_count;
};

__device__ inline double viscosity_ratio(const GridView& g, double temperature) {
  if(!g.variable_viscosity) return 1.0;
  const double r=temperature/g.viscosity_temperature_ref;
  return sqrt(r)*(r/(r+g.sutherland_ratio))*(1+g.sutherland_ratio);
}

struct BoundaryView {
  int type[boundary_face_count]{};
  double reference[boundary_face_count][5]{};
  double relaxation_strength = 0.1;
  double length_scale = -1.0;
  bool delgado_dejoan_y = false;
  double nrbc_y_rate[2]{};
  double nrbc_y_distance[2]{};
};

struct NseCudaContext {
  double* axis_storage[3]{};
  double* jet_sponge = nullptr;
  GridView grid{};
  int nvar = 0;
  int device = 0;
  bool distributed_y = false;
  bool distributed_z = false;
  int global_ny = 0;
  int global_nz = 0;
  int global_y_start = 0;
  int global_z_start = 0;
  BoundaryView boundary{};
  double nrbc_dt_limit = std::numeric_limits<double>::infinity();
  int convective_scheme = convective_keep6;
  int hybrid_smooth_scheme = convective_keep6;
  int hybrid_shock_scheme = convective_weno5z_roe;
  int hybrid_sensor = sensor_ducros_pressure;
  double hybrid_sensor_onset = 0.01;
  double hybrid_sensor_full = 0.10;
  double gamma = 0.0;
  double cfl = 0.0;
  double small_rho = 0.0;
  double small_p = 0.0;
  double reynolds = 0.0;
  double prandtl = 0.0;
  double dx = 0.0;
  double dy = 0.0;
  double dz = 0.0;
  bool viscous_enabled = false;
  bool viscous_fv2 = false;
  bool fh_enabled = false;
  double fh_beta = 0.0;
  int fh_seed = 0, fh_step = 0, fh_begin_step = 0;
  int fh_boundary_model[6]{};
  double* fh_flux = nullptr;
  double* fh_noise = nullptr;
  bool forcing_enabled = false;
  bool forcing_watanabe = false;
  double forcing_target_variance = 0.0;
  double forcing_exponent = 4.0;
  int forcing_spectrum = 0;
  int forcing_report_interval = 0;
  int forcing_evaluations = 0;
  double forcing_k_cutoff = 0.0;
  double forcing_target_dissipation = 0.0;
  double forcing_dilatational_ratio = 0.0;
  double forcing_denominator_floor = 0.0;
  double forcing_max_coefficient = 0.0;
  std::size_t physical_count = 0;
  std::size_t state_bytes = 0;
  double* q = nullptr;
  double* q0 = nullptr;
  double* rhs = nullptr;
  double* primitive = nullptr;
  double* mapped_viscous_flux = nullptr;
  double* speed = nullptr;
  double* max_speed = nullptr;
  double* halo_buffer = nullptr;
  double* halo_device_recv = nullptr;
  std::size_t halo_buffer_count = 0;
  void* reduce_storage = nullptr;
  std::size_t reduce_storage_bytes = 0;
#if defined(NSE_FORCING_CUFFT)
  cufftHandle forcing_plan = 0;
  cufftDoubleComplex* forcing_spectral = nullptr;
  cufftDoubleComplex* forcing_phi = nullptr;
  double* forcing_energy_d = nullptr;
  double* forcing_sum = nullptr;
#endif
#if defined(NSE_FORCING_CUFFTMP)
  MPI_Comm forcing_comm = MPI_COMM_NULL;
  int forcing_rank = 0;
  cufftHandle forcing_plan = 0;
  cudaLibXtDesc* forcing_physical[3] = {nullptr, nullptr, nullptr};
  cudaLibXtDesc* forcing_spectral[3] = {nullptr, nullptr, nullptr};
  cufftDoubleComplex* forcing_phi = nullptr;
  double* forcing_energy_d = nullptr;
  double* forcing_sum = nullptr;
  bool forcing_distributed_ready = false;
#endif
};

#if defined(NSE_INIT_CUFFTMP)
struct HitCufftMpContext {
  MPI_Comm comm = MPI_COMM_NULL;
  cufftHandle plan = 0;
  cudaLibXtDesc* physical = nullptr;
  cudaLibXtDesc* spectral = nullptr;
  std::size_t local_count = 0;
};

HitCufftMpContext hit_cufftmp;
#endif

void set_error(const std::string& operation, cudaError_t status) {
  last_error = operation + ": " + cudaGetErrorString(status);
}

void set_error(const std::string& message) {
  last_error = message;
}

bool check_cuda(cudaError_t status, const char* operation) {
  if (status == cudaSuccess) {
    return true;
  }
  set_error(operation, status);
  return false;
}

#if defined(NSE_FORCING_CUFFT) || defined(NSE_INIT_CUFFT) || \
    defined(NSE_FORCING_CUFFTMP) || defined(NSE_INIT_CUFFTMP)
bool check_cufft(cufftResult status, const char* operation) {
  if (status == CUFFT_SUCCESS) {
    return true;
  }
  last_error = std::string(operation) + ": cuFFT status "
      + std::to_string(static_cast<int>(status));
  return false;
}
#endif

#if defined(NSE_FORCING_CUFFTMP) || defined(NSE_INIT_CUFFTMP)
cufftDoubleComplex* descriptor_data(cudaLibXtDesc* descriptor) {
  if (descriptor == nullptr || descriptor->descriptor == nullptr
      || descriptor->descriptor->data[0] == nullptr) {
    set_error("cuFFTMp descriptor has no local device allocation");
    return nullptr;
  }
  return static_cast<cufftDoubleComplex*>(descriptor->descriptor->data[0]);
}
#endif

void release_context(NseCudaContext* context) {
  if (context == nullptr) {
    return;
  }
  cudaSetDevice(context->device);
  for (int d=0;d<3;++d) cudaFree(context->axis_storage[d]);
#if defined(NSE_FORCING_CUFFT)
  if (context->forcing_plan != 0) {
    cufftDestroy(context->forcing_plan);
  }
  cudaFree(context->forcing_sum);
  cudaFree(context->forcing_energy_d);
  cudaFree(context->forcing_phi);
  cudaFree(context->forcing_spectral);
#endif
#if defined(NSE_FORCING_CUFFTMP)
  for (int component = 0; component < 3; ++component) {
    if (context->forcing_spectral[component] != nullptr) {
      cufftXtFree(context->forcing_spectral[component]);
    }
    if (context->forcing_physical[component] != nullptr) {
      cufftXtFree(context->forcing_physical[component]);
    }
  }
  if (context->forcing_plan != 0) cufftDestroy(context->forcing_plan);
  cudaFree(context->forcing_sum);
  cudaFree(context->forcing_energy_d);
  cudaFree(context->forcing_phi);
  if (context->forcing_comm != MPI_COMM_NULL) {
    MPI_Comm_free(&context->forcing_comm);
  }
#endif
  cudaFree(context->reduce_storage);
  cudaFree(context->halo_buffer);
  cudaFree(context->halo_device_recv);
  cudaFree(context->max_speed);
  cudaFree(context->speed);
  cudaFree(context->primitive);
  cudaFree(context->mapped_viscous_flux);
  cudaFree(context->fh_flux);
  cudaFree(context->fh_noise);
  cudaFree(context->jet_sponge);
  cudaFree(context->rhs);
  cudaFree(context->q0);
  cudaFree(context->q);
  delete context;
}

__host__ __device__ inline std::size_t cell_index(
    const GridView& grid, int x, int y, int z) {
  return static_cast<std::size_t>(x)
      + static_cast<std::size_t>(grid.nx_total)
          * (static_cast<std::size_t>(y)
              + static_cast<std::size_t>(grid.ny_total)
                  * static_cast<std::size_t>(z));
}

__host__ __device__ inline std::size_t state_index(
    const GridView& grid, int x, int y, int z, int variable) {
  return cell_index(grid, x, y, z)
      + grid.cell_count * static_cast<std::size_t>(variable);
}

__device__ inline int positive_mod(int value, int modulus) {
  const int result = value % modulus;
  return result < 0 ? result + modulus : result;
}

__device__ inline double outgoing_or_relaxed(
    double interior, double reference, double eigenvalue, double alpha) {
  return eigenvalue >= 0.0
      ? interior : (1.0 - alpha) * interior + alpha * reference;
}

__device__ inline void apply_dirichlet_state(
    double state[5],
    const BoundaryView& boundary,
    int face,
    double gamma) {
  const double rho = boundary.reference[face][0];
  const double u = boundary.reference[face][1];
  const double v = boundary.reference[face][2];
  const double w = boundary.reference[face][3];
  const double pressure = boundary.reference[face][4];
  state[0] = rho;
  state[1] = rho * u;
  state[2] = rho * v;
  state[3] = rho * w;
  state[4] = pressure / (gamma - 1.0)
      + 0.5 * rho * (u * u + v * v + w * w);
}

__device__ inline void apply_non_reflecting_state(
    double state[5],
    const BoundaryView& boundary,
    int face,
    int normal_axis,
    double outward_sign,
    int ghost_layer,
    double spacing,
    double automatic_length_scale,
    double gamma,
    double small_rho,
    double small_p) {
  const double rho_i = state[0];
  if (!isfinite(rho_i) || rho_i <= small_rho) {
    for (int variable = 0; variable < 5; ++variable) state[variable] = nan("");
    return;
  }
  double velocity_i[3] = {
      state[1] / rho_i, state[2] / rho_i, state[3] / rho_i};
  const double kinetic_i = 0.5 * rho_i * (
      velocity_i[0] * velocity_i[0]
      + velocity_i[1] * velocity_i[1]
      + velocity_i[2] * velocity_i[2]);
  const double pressure_i = (gamma - 1.0) * (state[4] - kinetic_i);
  if (!isfinite(velocity_i[0]) || !isfinite(velocity_i[1])
      || !isfinite(velocity_i[2]) || !isfinite(pressure_i)
      || pressure_i <= small_p) {
    for (int variable = 0; variable < 5; ++variable) state[variable] = nan("");
    return;
  }
  const double rho_r = boundary.reference[face][0];
  const double velocity_r[3] = {
      boundary.reference[face][1],
      boundary.reference[face][2],
      boundary.reference[face][3]};
  const double pressure_r = boundary.reference[face][4];
  const double sound_i = sqrt(gamma * pressure_i / rho_i);
  const double sound_r = sqrt(gamma * pressure_r / rho_r);
  const double normal_i = outward_sign * velocity_i[normal_axis];
  const double normal_r = outward_sign * velocity_r[normal_axis];
  const double jminus_i = normal_i - 2.0 * sound_i / (gamma - 1.0);
  const double jplus_i = normal_i + 2.0 * sound_i / (gamma - 1.0);
  const double jminus_r = normal_r - 2.0 * sound_r / (gamma - 1.0);
  const double jplus_r = normal_r + 2.0 * sound_r / (gamma - 1.0);
  const double entropy_i = pressure_i / pow(rho_i, gamma);
  const double entropy_r = pressure_r / pow(rho_r, gamma);
  const double length_scale = boundary.length_scale > 0.0
      ? boundary.length_scale : automatic_length_scale;
  double alpha = 1.0 - exp(
      -boundary.relaxation_strength * static_cast<double>(ghost_layer)
      * spacing / length_scale);
  alpha = fmax(0.0, fmin(1.0, alpha));
  if (normal_i + sound_i < 0.0) alpha = 1.0;

  const double jminus_b = outgoing_or_relaxed(
      jminus_i, jminus_r, normal_i - sound_i, alpha);
  const double jplus_b = outgoing_or_relaxed(
      jplus_i, jplus_r, normal_i + sound_i, alpha);
  const double entropy_b = outgoing_or_relaxed(
      entropy_i, entropy_r, normal_i, alpha);
  double velocity_b[3] = {velocity_i[0], velocity_i[1], velocity_i[2]};
  for (int component = 0; component < 3; ++component) {
    if (component != normal_axis) {
      velocity_b[component] = outgoing_or_relaxed(
          velocity_i[component], velocity_r[component], normal_i, alpha);
    }
  }
  const double normal_b = 0.5 * (jplus_b + jminus_b);
  const double sound_b = 0.25 * (gamma - 1.0) * (jplus_b - jminus_b);
  if (!isfinite(sound_b) || sound_b <= 0.0
      || !isfinite(entropy_b) || entropy_b <= 0.0) {
    for (int variable = 0; variable < 5; ++variable) state[variable] = nan("");
    return;
  }
  const double rho_b = pow(
      sound_b * sound_b / (gamma * entropy_b), 1.0 / (gamma - 1.0));
  const double pressure_b = entropy_b * pow(rho_b, gamma);
  velocity_b[normal_axis] = outward_sign * normal_b;
  if (!isfinite(rho_b) || rho_b <= small_rho
      || !isfinite(pressure_b) || pressure_b <= small_p) {
    for (int variable = 0; variable < 5; ++variable) state[variable] = nan("");
    return;
  }
  state[0] = rho_b;
  state[1] = rho_b * velocity_b[0];
  state[2] = rho_b * velocity_b[1];
  state[3] = rho_b * velocity_b[2];
  state[4] = pressure_b / (gamma - 1.0) + 0.5 * rho_b * (
      velocity_b[0] * velocity_b[0]
      + velocity_b[1] * velocity_b[1]
      + velocity_b[2] * velocity_b[2]);
}

__global__ void boundary_halo_kernel(
    double* q,
    GridView grid,
    int nvar,
    BoundaryView boundary,
    int distributed_y,
    int distributed_z,
    int global_ny,
    int global_nz,
    int global_y_start,
    int global_z_start,
    double gamma,
    double small_rho,
    double small_p,
    double dx,
    double dy,
    double dz) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= grid.cell_count) {
    return;
  }

  const int x = static_cast<int>(linear % grid.nx_total);
  const std::size_t yz = linear / grid.nx_total;
  const int y = static_cast<int>(yz % grid.ny_total);
  const int z = static_cast<int>(yz / grid.ny_total);
  const bool x_halo = x < grid.nghost || x >= grid.nghost + grid.nx;
  const bool y_halo = y < grid.nghost || y >= grid.nghost + grid.ny;
  const bool z_halo = z < grid.nghost || z >= grid.nghost + grid.nz;
  const bool interior = !x_halo && !y_halo && !z_halo;
  if (interior) {
    return;
  }

  const bool x_low = x < grid.nghost;
  const bool y_low = y < grid.nghost;
  const bool z_low = z < grid.nghost;
  const int x_face = x_low ? boundary_face_x_min : boundary_face_x_max;
  const int y_face = y_low ? boundary_face_y_min : boundary_face_y_max;
  const int z_face = z_low ? boundary_face_z_min : boundary_face_z_max;

  if (y_halo && distributed_y != 0) {
    const bool physical_y = y_low
        ? global_y_start == 0 : global_y_start + grid.ny == global_ny;
    if (!physical_y || boundary.type[y_face] == boundary_periodic) return;
  }
  if (z_halo && distributed_z != 0) {
    const bool physical_z = z_low
        ? global_z_start == 0 : global_z_start + grid.nz == global_nz;
    if (!physical_z || boundary.type[z_face] == boundary_periodic) return;
  }

  int source_x = x;
  int source_y = y;
  int source_z = z;
  if (x_halo) {
    if (boundary.type[x_face] == boundary_periodic) {
      source_x = grid.nghost + positive_mod(x - grid.nghost, grid.nx);
    } else if (boundary.type[x_face] == boundary_reflective) {
      source_x = x_low
          ? 2 * grid.nghost - 1 - x
          : 2 * (grid.nghost + grid.nx) - 1 - x;
    } else {
      source_x = x_low ? grid.nghost : grid.nghost + grid.nx - 1;
    }
  }
  if (y_halo) {
    if (boundary.type[y_face] == boundary_periodic) {
      source_y = grid.nghost + positive_mod(y - grid.nghost, grid.ny);
    } else if (boundary.type[y_face] == boundary_reflective) {
      source_y = y_low
          ? 2 * grid.nghost - 1 - y
          : 2 * (grid.nghost + grid.ny) - 1 - y;
    } else {
      source_y = y_low ? grid.nghost : grid.nghost + grid.ny - 1;
    }
  }
  if (z_halo) {
    if (boundary.type[z_face] == boundary_periodic) {
      source_z = grid.nghost + positive_mod(z - grid.nghost, grid.nz);
    } else if (boundary.type[z_face] == boundary_reflective) {
      source_z = z_low
          ? 2 * grid.nghost - 1 - z
          : 2 * (grid.nghost + grid.nz) - 1 - z;
    } else {
      source_z = z_low ? grid.nghost : grid.nghost + grid.nz - 1;
    }
  }

  double state[5];
  for (int variable = 0; variable < nvar; ++variable) {
    state[variable] = q[
        state_index(grid, source_x, source_y, source_z, variable)];
  }
  if (x_halo) {
    if (boundary.type[x_face] == boundary_reflective) {
      state[1] = -state[1];
    } else if (boundary.type[x_face] == boundary_dirichlet) {
      apply_dirichlet_state(state, boundary, x_face, gamma);
    } else if (boundary.type[x_face] == boundary_non_reflecting) {
      const int layer = x_low
          ? grid.nghost - x : x - (grid.nghost + grid.nx) + 1;
      apply_non_reflecting_state(
          state, boundary, x_face, 0, x_low ? -1.0 : 1.0, layer,
          grid.axis_center[0]?fabs(grid.axis_center[0][x]-grid.axis_center[0][x_low?grid.nghost:grid.nghost+grid.nx-1])/layer:dx,
          grid.axis_center[0]?grid.axis_domain_length[0]:dx*grid.nx,gamma,small_rho,small_p);
    }
  }
  if (y_halo) {
    if (boundary.type[y_face] == boundary_reflective) {
      state[2] = -state[2];
    } else if (boundary.type[y_face] == boundary_dirichlet) {
      apply_dirichlet_state(state, boundary, y_face, gamma);
    } else if (boundary.type[y_face] == boundary_non_reflecting && !boundary.delgado_dejoan_y) {
      const int layer = y_low
          ? grid.nghost - y : y - (grid.nghost + grid.ny) + 1;
      apply_non_reflecting_state(
          state, boundary, y_face, 1, y_low ? -1.0 : 1.0, layer,
          grid.axis_center[1]?fabs(grid.axis_center[1][y]-grid.axis_center[1][y_low?grid.nghost:grid.nghost+grid.ny-1])/layer:dy,
          grid.axis_center[1]?grid.axis_domain_length[1]:dy*global_ny,gamma,small_rho,small_p);
    }
  }
  if (z_halo) {
    if (boundary.type[z_face] == boundary_reflective) {
      state[3] = -state[3];
    } else if (boundary.type[z_face] == boundary_dirichlet) {
      apply_dirichlet_state(state, boundary, z_face, gamma);
    } else if (boundary.type[z_face] == boundary_non_reflecting) {
      const int layer = z_low
          ? grid.nghost - z : z - (grid.nghost + grid.nz) + 1;
      apply_non_reflecting_state(
          state, boundary, z_face, 2, z_low ? -1.0 : 1.0, layer,
          grid.axis_center[2]?fabs(grid.axis_center[2][z]-grid.axis_center[2][z_low?grid.nghost:grid.nghost+grid.nz-1])/layer:dz,
          grid.axis_center[2]?grid.axis_domain_length[2]:dz*global_nz,gamma,small_rho,small_p);
    }
  }
  for (int variable = 0; variable < nvar; ++variable) {
    q[state_index(grid, x, y, z, variable)] = state[variable];
  }
}

__global__ void pack_y_halo_kernel(
    const double* q, double* buffer, GridView grid, int nvar, int side,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) return;

  std::size_t value = linear;
  const int x = static_cast<int>(value % grid.nx_total);
  value /= grid.nx_total;
  const int layer = static_cast<int>(value % grid.nghost);
  value /= grid.nghost;
  const int z = static_cast<int>(value % grid.nz_total);
  const int variable = static_cast<int>(value / grid.nz_total);
  const int y = side == halo_side_low
      ? grid.nghost + layer
      : grid.nghost + grid.ny - grid.nghost + layer;
  buffer[linear] = q[state_index(grid, x, y, z, variable)];
}

__global__ void unpack_y_halo_kernel(
    double* q, const double* buffer, GridView grid, int nvar, int side,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) return;

  std::size_t value = linear;
  const int x = static_cast<int>(value % grid.nx_total);
  value /= grid.nx_total;
  const int layer = static_cast<int>(value % grid.nghost);
  value /= grid.nghost;
  const int z = static_cast<int>(value % grid.nz_total);
  const int variable = static_cast<int>(value / grid.nz_total);
  const int y = side == halo_side_low
      ? layer : grid.nghost + grid.ny + layer;
  q[state_index(grid, x, y, z, variable)] = buffer[linear];
}

__global__ void pack_z_halo_kernel(
    const double* q, double* buffer, GridView grid, int nvar, int side,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) return;

  std::size_t value = linear;
  const int x = static_cast<int>(value % grid.nx_total);
  value /= grid.nx_total;
  const int y = static_cast<int>(value % grid.ny_total);
  value /= grid.ny_total;
  const int layer = static_cast<int>(value % grid.nghost);
  const int variable = static_cast<int>(value / grid.nghost);
  const int z = side == halo_side_low
      ? grid.nghost + layer
      : grid.nghost + grid.nz - grid.nghost + layer;
  buffer[linear] = q[state_index(grid, x, y, z, variable)];
}

__global__ void unpack_z_halo_kernel(
    double* q, const double* buffer, GridView grid, int nvar, int side,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) return;

  std::size_t value = linear;
  const int x = static_cast<int>(value % grid.nx_total);
  value /= grid.nx_total;
  const int y = static_cast<int>(value % grid.ny_total);
  value /= grid.ny_total;
  const int layer = static_cast<int>(value % grid.nghost);
  const int variable = static_cast<int>(value / grid.nghost);
  const int z = side == halo_side_low
      ? layer : grid.nghost + grid.nz + layer;
  q[state_index(grid, x, y, z, variable)] = buffer[linear];
}

__device__ inline void primitive_state(
    const double* q,
    const GridView& grid,
    std::size_t cell,
    double gamma,
    double small_rho,
    double small_p,
    double& rho,
    double& u,
    double& v,
    double& w,
    double& pressure) {
  rho = fmax(q[cell], small_rho);
  u = q[cell + grid.cell_count] / rho;
  v = q[cell + 2 * grid.cell_count] / rho;
  w = q[cell + 3 * grid.cell_count] / rho;
  const double energy = q[cell + 4 * grid.cell_count];
  pressure = fmax(
      (gamma - 1.0)
          * (energy - 0.5 * rho * (u * u + v * v + w * w)),
      small_p);
}

__global__ void primitive_kernel(
    const double* q,
    double* primitive,
    GridView grid,
    double gamma,
    double small_rho,
    double small_p) {
  const std::size_t cell =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (cell >= grid.cell_count) {
    return;
  }

  double rho;
  double u;
  double v;
  double w;
  double pressure;
  primitive_state(
      q, grid, cell, gamma, small_rho, small_p,
      rho, u, v, w, pressure);
  primitive[cell] = u;
  primitive[cell + grid.cell_count] = v;
  primitive[cell + 2 * grid.cell_count] = w;
  primitive[cell + 3 * grid.cell_count] = pressure / rho;
}

__device__ inline double scalar_value(
    const double* field, const GridView& grid, int i, int j, int k) {
  return field[cell_index(grid, i, j, k)];
}

__device__ inline double first_derivative(
    const double* field,
    const GridView& grid,
    int i,
    int j,
    int k,
    int direction,
    double inverse_spacing) {
  const int di = direction == 0 ? 1 : 0;
  const int dj = direction == 1 ? 1 : 0;
  const int dk = direction == 2 ? 1 : 0;
  return inverse_spacing / 60.0 * (
      -scalar_value(field, grid, i - 3 * di, j - 3 * dj, k - 3 * dk)
      + 9.0 * scalar_value(
          field, grid, i - 2 * di, j - 2 * dj, k - 2 * dk)
      - 45.0 * scalar_value(
          field, grid, i - di, j - dj, k - dk)
      + 45.0 * scalar_value(
          field, grid, i + di, j + dj, k + dk)
      - 9.0 * scalar_value(
          field, grid, i + 2 * di, j + 2 * dj, k + 2 * dk)
      + scalar_value(
          field, grid, i + 3 * di, j + 3 * dj, k + 3 * dk));
}

__device__ inline double second_derivative(
    const double* field,
    const GridView& grid,
    int i,
    int j,
    int k,
    int direction,
    double inverse_spacing_square) {
  const int di = direction == 0 ? 1 : 0;
  const int dj = direction == 1 ? 1 : 0;
  const int dk = direction == 2 ? 1 : 0;
  return inverse_spacing_square / 180.0 * (
      2.0 * scalar_value(
          field, grid, i - 3 * di, j - 3 * dj, k - 3 * dk)
      - 27.0 * scalar_value(
          field, grid, i - 2 * di, j - 2 * dj, k - 2 * dk)
      + 270.0 * scalar_value(
          field, grid, i - di, j - dj, k - dk)
      - 490.0 * scalar_value(field, grid, i, j, k)
      + 270.0 * scalar_value(
          field, grid, i + di, j + dj, k + dk)
      - 27.0 * scalar_value(
          field, grid, i + 2 * di, j + 2 * dj, k + 2 * dk)
      + 2.0 * scalar_value(
          field, grid, i + 3 * di, j + 3 * dj, k + 3 * dk));
}

__device__ inline double mixed_derivative(
    const double* field,
    const GridView& grid,
    int i,
    int j,
    int k,
    int first_direction,
    int second_direction,
    double inverse_spacing_product) {
  constexpr double coefficient[3] = {
      3.0 / 4.0, -3.0 / 20.0, 1.0 / 60.0};
  double value = 0.0;
  for (int b = 1; b <= 3; ++b) {
    const int bi = second_direction == 0 ? b : 0;
    const int bj = second_direction == 1 ? b : 0;
    const int bk = second_direction == 2 ? b : 0;
    for (int a = 1; a <= 3; ++a) {
      const int ai = first_direction == 0 ? a : 0;
      const int aj = first_direction == 1 ? a : 0;
      const int ak = first_direction == 2 ? a : 0;
      value += coefficient[a - 1] * coefficient[b - 1] * (
          scalar_value(field, grid, i + ai + bi, j + aj + bj, k + ak + bk)
          - scalar_value(
              field, grid, i + ai - bi, j + aj - bj, k + ak - bk)
          - scalar_value(
              field, grid, i - ai + bi, j - aj + bj, k - ak + bk)
          + scalar_value(
              field, grid, i - ai - bi, j - aj - bj, k - ak - bk));
    }
  }
  return value * inverse_spacing_product;
}

__device__ inline void keep_flux(
    const double* q,
    const GridView& grid,
    std::size_t minus_cell,
    std::size_t plus_cell,
    int direction,
    double gamma,
    double small_rho,
    double small_p,
    double flux[5]) {
  double rm;
  double um;
  double vm;
  double wm;
  double pm;
  double rp;
  double up;
  double vp;
  double wp;
  double pp;
  primitive_state(
      q, grid, minus_cell, gamma, small_rho, small_p, rm, um, vm, wm, pm);
  primitive_state(
      q, grid, plus_cell, gamma, small_rho, small_p, rp, up, vp, wp, pp);

  const double rmp = 0.5 * (rm + rp);
  const double ump = 0.5 * (um + up);
  const double vmp = 0.5 * (vm + vp);
  const double wmp = 0.5 * (wm + wp);
  const double lmp =
      0.5 * (pm / rm + pp / rp) / (gamma - 1.0);
  const double normal_velocity =
      direction == 0 ? ump : (direction == 1 ? vmp : wmp);
  const double ck = rmp * normal_velocity;
  const double mxk = ck * ump;
  const double myk = ck * vmp;
  const double mzk = ck * wmp;
  const double kk = ck * 0.5 * (um * up + vm * vp + wm * wp);
  const double lk = ck * lmp;
  const double gk = 0.5 * (pm + pp);
  const double minus_normal =
      direction == 0 ? um : (direction == 1 ? vm : wm);
  const double plus_normal =
      direction == 0 ? up : (direction == 1 ? vp : wp);
  const double pk = 0.5 * (plus_normal * pm + minus_normal * pp);

  flux[0] = ck;
  flux[1] = mxk + (direction == 0 ? gk : 0.0);
  flux[2] = myk + (direction == 1 ? gk : 0.0);
  flux[3] = mzk + (direction == 2 ? gk : 0.0);
  flux[4] = kk + lk + pk;
}

__device__ inline void keep_face_flux_cuda(
    const double* q,
    const GridView& grid,
    int i,
    int j,
    int k,
    int direction,
    int keep_order,
    double gamma,
    double small_rho,
    double small_p,
    double flux[5]) {
  constexpr double central6_coefficient[3] = {
      3.0 / 4.0, -3.0 / 20.0, 1.0 / 60.0};
  const int maximum_separation = keep_order == 2 ? 1 : 3;
  for (int variable = 0; variable < 5; ++variable) {
    flux[variable] = 0.0;
  }
  for (int separation = 1; separation <= maximum_separation; ++separation) {
    const double derivative_coefficient =
        keep_order == 2 ? 0.5 : central6_coefficient[separation - 1];
    const double weight = 2.0 * derivative_coefficient;
    for (int offset = 0; offset < separation; ++offset) {
      const int im = i - (direction == 0 ? offset : 0);
      const int jm = j - (direction == 1 ? offset : 0);
      const int km = k - (direction == 2 ? offset : 0);
      const int ip = i + (direction == 0 ? separation - offset : 0);
      const int jp = j + (direction == 1 ? separation - offset : 0);
      const int kp = k + (direction == 2 ? separation - offset : 0);
      double pair_flux[5];
      keep_flux(
          q, grid, cell_index(grid, im, jm, km),
          cell_index(grid, ip, jp, kp), direction,
          gamma, small_rho, small_p, pair_flux);
      for (int variable = 0; variable < 5; ++variable) {
        flux[variable] += weight * pair_flux[variable];
      }
    }
  }
}

struct FhCflView {
  bool enabled = false;
  bool nonperiodic_low_face[3]{};
  double low_reservoir_temperature[3]{};
};

__global__ void wave_speed_kernel(
    const double* q,
    double* speed,
    GridView grid,
    double gamma,
    double cfl,
    double small_rho,
    double small_p,
    double reynolds,
    double prandtl,
    double inverse_dx,
    double inverse_dy,
    double inverse_dz,
    bool viscous_enabled,
    FhCflView fh,
    std::size_t physical_count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= physical_count) {
    return;
  }

  const int i = static_cast<int>(linear % grid.nx);
  const std::size_t jk = linear / grid.nx;
  const int j = static_cast<int>(jk % grid.ny);
  const int k = static_cast<int>(jk / grid.ny);
  const std::size_t cell = cell_index(
      grid, i + grid.nghost, j + grid.nghost, k + grid.nghost);
  double rho;
  double u;
  double v;
  double w;
  double pressure;
  primitive_state(
      q, grid, cell, gamma, small_rho, small_p,
      rho, u, v, w, pressure);
  const double sound_speed = sqrt(gamma * pressure / rho);
  const double inverse_minimum_spacing =
      grid.axis_width[0] != nullptr ? inverse_dx + inverse_dy + inverse_dz
                                    : fmax(inverse_dx, fmax(inverse_dy, inverse_dz));
  const double convective_rate = inverse_minimum_spacing * fmax(
      fabs(u) + sound_speed,
      fmax(fabs(v) + sound_speed, fabs(w) + sound_speed));
  double rate = convective_rate;
  if (viscous_enabled) {
    const double d2_spectral_radius = grid.variable_viscosity ? 299.0/45.0 : 272.0/45.0;
    constexpr double diffusion_stability_radius = 2.0;
    double maximum_mu_ratio=viscosity_ratio(grid,pressure/rho);
    if(grid.variable_viscosity) {
      // LLNS divergence uses the current and preceding flux anchors.
      const int first_offset=fh.enabled ? -1 : -3;
      const int last_offset=fh.enabled ? -1 : 3;
      const int cell_coordinates[3]={i,j,k};
      for(int d=0;d<3;++d) {
        if(cell_coordinates[d]==0 && fh.nonperiodic_low_face[d]) {
          if(fh.low_reservoir_temperature[d]>0.0)
            maximum_mu_ratio=fmax(maximum_mu_ratio,viscosity_ratio(grid,fh.low_reservoir_temperature[d]));
          continue;
        }
        for(int r=first_offset;r<=last_offset;++r) {
          int p[3]={i+grid.nghost,j+grid.nghost,k+grid.nghost};p[d]+=r;
          double nr,nu,nv,nw,np;
          primitive_state(q,grid,cell_index(grid,p[0],p[1],p[2]),gamma,small_rho,small_p,nr,nu,nv,nw,np);
          maximum_mu_ratio=fmax(maximum_mu_ratio,viscosity_ratio(grid,np/nr));
        }
      }
    }
    const double maximum_diffusivity =
        fmax(grid.variable_viscosity ? 4.0 : 4.0/3.0, gamma/prandtl)
        * maximum_mu_ratio / (reynolds*rho);
    const double diffusion_rate =
        d2_spectral_radius * maximum_diffusivity
        * (inverse_dx * inverse_dx
           + inverse_dy * inverse_dy
           + inverse_dz * inverse_dz)
        / diffusion_stability_radius;
    rate = fmax(rate, cfl * diffusion_rate);
  }
  speed[linear] = rate;
}

__global__ void rhs_keep_kernel(
    const double* q,
    double* rhs,
    GridView grid,
    int keep_order,
    double gamma,
    double small_rho,
    double small_p,
    double inverse_dx,
    double inverse_dy,
    double inverse_dz,
    std::size_t physical_count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= physical_count) {
    return;
  }

  const int i = static_cast<int>(linear % grid.nx) + grid.nghost;
  const std::size_t jk = linear / grid.nx;
  const int j = static_cast<int>(jk % grid.ny) + grid.nghost;
  const int k = static_cast<int>(jk / grid.ny) + grid.nghost;
  const std::size_t center = cell_index(grid, i, j, k);

  constexpr double central6_coefficient[3] = {
      3.0 / 4.0, -3.0 / 20.0, 1.0 / 60.0};
  const int maximum_separation = keep_order == 2 ? 1 : 3;
  const double inverse_spacing[3] = {inverse_dx, inverse_dy, inverse_dz};
  double minus_flux[5];
  double plus_flux[5];
  double result[5] = {0.0, 0.0, 0.0, 0.0, 0.0};

  for (int direction = 0; direction < 3; ++direction) {
    for (int separation = 1; separation <= maximum_separation; ++separation) {
      const int di = direction == 0 ? separation : 0;
      const int dj = direction == 1 ? separation : 0;
      const int dk = direction == 2 ? separation : 0;
      keep_flux(
          q, grid, cell_index(grid, i - di, j - dj, k - dk), center,
          direction, gamma, small_rho, small_p, minus_flux);
      keep_flux(
          q, grid, center, cell_index(grid, i + di, j + dj, k + dk),
          direction, gamma, small_rho, small_p, plus_flux);
      const double derivative_coefficient =
          keep_order == 2 ? 0.5
                          : central6_coefficient[separation - 1];
      const int coordinate=direction==0?i:(direction==1?j:k);
      const double* metric=keep_order==6?grid.axis_keep6_metric[direction]:grid.axis_width[direction];
      const double inverse_width=metric?1.0/metric[coordinate]:inverse_spacing[direction];
      const double weight =
          2.0 * derivative_coefficient * inverse_width;
      for (int variable = 0; variable < 5; ++variable) {
        result[variable] -=
            weight * (plus_flux[variable] - minus_flux[variable]);
      }
    }
  }

  for (int variable = 0; variable < 5; ++variable) {
    rhs[center + grid.cell_count * static_cast<std::size_t>(variable)] =
        result[variable];
  }
}

#include "nse_cuda_weno5z_roe.cuh"
#include "nse_cuda_hybrid.cuh"

// Impose the normal LODI acoustic rates after deterministic transport.
// The ghost cells already contain constant extrapolations from this plane.
__global__ void delgado_dejoan_y_kernel(
    const double* q, double* rhs, GridView grid, BoundaryView boundary,
    int first_side, double gamma, double small_rho, double small_p,
    const double* flux, double dx, double dy, double dz, int scheme, int smooth, int shock,
    int sensor, double onset, double full) {
  const auto linear = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= static_cast<std::size_t>(grid.nx) * grid.nz) return;
  const int side = first_side + static_cast<int>(blockIdx.y);
  const int sign = side == 0 ? -1 : 1;
  const int i = static_cast<int>(linear % grid.nx) + grid.nghost;
  const int j = side == 0 ? grid.nghost : grid.nghost + grid.ny - 1;
  const int k = static_cast<int>(linear / grid.nx) + grid.nghost;
  const auto cell = cell_index(grid, i, j, k);
  const auto& ref = boundary.reference[boundary_face_y_min + side];
  const double sound = sqrt(gamma * ref[4] / ref[0]);
  const double impedance = ref[0] * sound;
  double rho, u, v, w, p;
  primitive_state(q, grid, cell, gamma, small_rho, small_p, rho, u, v, w, p);
  const double vn = sign * v;
  if (fabs(vn) >= sound) return;

  const auto stride = grid.cell_count;
  const double* interior = q + cell_index(grid, i, j - sign, k);
  const double mx = interior[stride], my = interior[2 * stride], mz = interior[3 * stride];
  const double v2 = my / interior[0];
  const double p2 = (gamma - 1.0) * (interior[4 * stride]
      - 0.5 * (mx * mx + my * my + mz * mz) / interior[0]);
  const double outgoing = (vn + sound) * ((p - p2) + impedance * sign * (v - v2))
      / boundary.nrbc_y_distance[side];
  const double incoming = 0.5 * boundary.nrbc_y_rate[side]
      * ((p - ref[4]) - impedance * sign * (v - ref[2]));

  double* r = rhs + cell;
  const double kinetic = 0.5 * (u * u + v * v + w * w);
  // Only these two planes need a directional RHS. Reconstruct their y
  // fluxes on device without keeping another volume-sized array.
  const bool keep6 = scheme == convective_keep6 || (scheme == convective_hybrid && smooth == convective_keep6);
  const double* metric = keep6 ? grid.axis_keep6_metric[1] : grid.axis_width[1];
  const double h = metric ? metric[j] : dy;
  double face[2][5], normal[5];
  for (int f=0; f<2; ++f) {
    if (scheme == convective_hybrid) {
      hybrid_face_flux_cuda(q, grid, i, j-1+f, k, 1, smooth, shock, sensor, onset, full,
                            gamma, small_rho, small_p, 1.0/dx, 1.0/dy, 1.0/dz, face[f]);
    } else {
      leaf_face_flux_cuda(scheme, q, grid, i, j-1+f, k, 1, gamma, small_rho, small_p, face[f]);
    }
  }
  for (int m=0; m<5; ++m) normal[m] = (face[0][m] - face[1][m]) / h;
  if (flux) {
    const auto back = cell_index(grid, i, j-1, k);
    for (int m=0; m<4; ++m) {
      const auto offset = (4 + m)*stride;
      normal[1+m] += (flux[cell+offset] - flux[back+offset]) / h;
    }
  }
  const double pressure_rate = (gamma - 1.0) * (normal[4] -
      (u*normal[1] + v*normal[2] + w*normal[3]) + kinetic*normal[0]);
  const double dp = -0.5 * (outgoing + incoming) - pressure_rate;
  const double dv = -0.5 * sign * (outgoing - incoming) / impedance - (normal[2] - v*normal[0]) / rho;
  const double drho = dp / (sound * sound);
  r[0] += drho;
  r[stride] += u * drho;
  r[2 * stride] += v * drho;
  r[3 * stride] += w * drho;
  r[2 * stride] += rho * dv;
  r[4 * stride] = r[4 * stride] + dp / (gamma - 1.0) + kinetic * drho + rho * v * dv;
}

__device__ inline double energy_quadratic(
    const double* primitive, const GridView& grid,
    int i, int j, int k, int axis) {
  const auto cell = cell_index(grid, i, j, k);
  double value = 0.0;
  for (int c = 0; c < 3; ++c) {
    const double u = primitive[cell + c * grid.cell_count];
    value += (0.5 + (c == axis ? 1.0 / 6.0 : 0.0)) * u * u;
  }
  return value;
}

#include "nse_cuda_variable_viscosity.cuh"

__device__ inline double viscous_energy_work_cuda(
    const double* primitive, const GridView& grid,
    int i, int j, int k, double idx, double idy, double idz) {
  // Conservative divergence of viscous work; cross derivatives only use
  // distinct axes, so the existing three-cell (including corner) halo suffices.
  constexpr double c1[3] = {0.75, -0.15, 1.0 / 60.0};
  constexpr double c2[3] = {1.5, -0.15, 1.0 / 90.0};
  const double inverse[3] = {idx, idy, idz};
  const int center[3] = {i, j, k};
  double value = 0.0;
  for (int axis = 0; axis < 3; ++axis) {
    const double base = energy_quadratic(primitive, grid, i, j, k, axis);
    for (int r = 1; r <= 3; ++r) {
      int p[3] = {i, j, k};
      p[axis] += r;
      const double plus = energy_quadratic(primitive, grid, p[0], p[1], p[2], axis);
      p[axis] = center[axis] - r;
      const double minus = energy_quadratic(primitive, grid, p[0], p[1], p[2], axis);
      value += c2[r-1] * (plus + minus - 2.0 * base) * inverse[axis] * inverse[axis];
      for (int other = 0; other < 3; ++other) {
        if (other == axis) continue;
        for (int sign = -1; sign <= 1; sign += 2) {
          p[axis] = center[axis] + sign * r;
          const auto cell = cell_index(grid, p[0], p[1], p[2]);
          const double da = first_derivative(primitive + axis * grid.cell_count,
              grid, p[0], p[1], p[2], other, inverse[other]);
          const double db = first_derivative(primitive + other * grid.cell_count,
              grid, p[0], p[1], p[2], other, inverse[other]);
          const double flux = primitive[cell + other * grid.cell_count] * da
              - (2.0 / 3.0) * primitive[cell + axis * grid.cell_count] * db;
          value += sign * c1[r-1] * inverse[axis] * flux;
        }
      }
    }
  }
  return value;
}

// Mapped conservative D6/h stress and heat flux. Six state halo layers supply
// three stress halo layers, also across MPI partitions; all work stays on GPU.
__global__ void mapped_stress_kernel(const double* primitive,double* flux,GridView g,
    double mu,double heat) {
  const std::size_t linear=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if(linear>=g.cell_count) return;
  const int sx=g.nx+2*g.nghost, sy=g.ny+2*g.nghost, sz=g.nz+2*g.nghost;
  const int i=linear%sx,j=(linear/sx)%sy,k=linear/(static_cast<std::size_t>(sx)*sy);
  if(i<3||j<3||k<3||i>=sx-3||j>=sy-3||k>=sz-3) return;
  const double c[3]={.75,-.15,1.0/60};
  const int xyz[3]={i,j,k};
  double grad[4][3]{};
  for(int d=0;d<3;++d) for(int r=1;r<=3;++r) {
    int p[3]={i,j,k},m[3]={i,j,k};p[d]+=r;m[d]-=r;
    const auto ip=cell_index(g,p[0],p[1],p[2]),im=cell_index(g,m[0],m[1],m[2]);
    for(int v=0;v<4;++v) grad[v][d]+=c[r-1]*(primitive[ip+v*g.cell_count]-primitive[im+v*g.cell_count])
        /g.axis_keep6_metric[d][xyz[d]];
  }
  mu*=viscosity_ratio(g,primitive[linear+3*g.cell_count]);
  const double trace=grad[0][0]+grad[1][1]+grad[2][2];
  for(int d=0;d<3;++d) {
    double energy=mu*heat*grad[3][d];
    for(int v=0;v<3;++v) {
      const double stress=mu*(grad[v][d]+grad[d][v]-(v==d?2.0*trace/3:0));
      flux[linear+(v+4*d)*g.cell_count]=stress;
      energy+=primitive[linear+v*g.cell_count]*stress;
    }
    flux[linear+(3+4*d)*g.cell_count]=energy;
  }
}

__global__ void mapped_viscous_rhs_kernel(const double* flux,double* rhs,GridView g,std::size_t count) {
  const std::size_t linear=static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if(linear>=count) return;
  const int i=linear%g.nx+g.nghost,j=(linear/g.nx)%g.ny+g.nghost,k=linear/(g.nx*g.ny)+g.nghost;
  const int xyz[3]={i,j,k};const auto cell=cell_index(g,i,j,k);
  const double c[3]={.75,-.15,1.0/60};
  for(int d=0;d<3;++d) for(int r=1;r<=3;++r) {
    int p[3]={i,j,k},m[3]={i,j,k};p[d]+=r;m[d]-=r;
    const auto ip=cell_index(g,p[0],p[1],p[2]),im=cell_index(g,m[0],m[1],m[2]);
    for(int v=0;v<4;++v) rhs[cell+(v+1)*g.cell_count]+=c[r-1]*
        (flux[ip+(v+4*d)*g.cell_count]-flux[im+(v+4*d)*g.cell_count])/g.axis_keep6_metric[d][xyz[d]];
  }
}

__global__ void viscous_central6_kernel(
    const double* primitive,
    double* rhs,
    GridView grid,
    double gamma,
    double inverse_reynolds,
    double inverse_prandtl,
    double inverse_dx,
    double inverse_dy,
    double inverse_dz,
    std::size_t physical_count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= physical_count) {
    return;
  }

  const int i = static_cast<int>(linear % grid.nx) + grid.nghost;
  const std::size_t jk = linear / grid.nx;
  const int j = static_cast<int>(jk % grid.ny) + grid.nghost;
  const int k = static_cast<int>(jk / grid.ny) + grid.nghost;
  const std::size_t center = cell_index(grid, i, j, k);
  if(grid.variable_viscosity) {
    variable_viscous_rhs(primitive,rhs,grid,i,j,k,inverse_reynolds,
        gamma*inverse_prandtl/(gamma-1),inverse_dx,inverse_dy,inverse_dz);
    return;
  }
  const double* u_field = primitive;
  const double* v_field = primitive + grid.cell_count;
  const double* w_field = primitive + 2 * grid.cell_count;
  const double* temperature_field = primitive + 3 * grid.cell_count;
  const double inverse_dx2 = inverse_dx * inverse_dx;
  const double inverse_dy2 = inverse_dy * inverse_dy;
  const double inverse_dz2 = inverse_dz * inverse_dz;

  const double uxx =
      second_derivative(u_field, grid, i, j, k, 0, inverse_dx2);
  const double uyy =
      second_derivative(u_field, grid, i, j, k, 1, inverse_dy2);
  const double uzz =
      second_derivative(u_field, grid, i, j, k, 2, inverse_dz2);
  const double vxx =
      second_derivative(v_field, grid, i, j, k, 0, inverse_dx2);
  const double vyy =
      second_derivative(v_field, grid, i, j, k, 1, inverse_dy2);
  const double vzz =
      second_derivative(v_field, grid, i, j, k, 2, inverse_dz2);
  const double wxx =
      second_derivative(w_field, grid, i, j, k, 0, inverse_dx2);
  const double wyy =
      second_derivative(w_field, grid, i, j, k, 1, inverse_dy2);
  const double wzz =
      second_derivative(w_field, grid, i, j, k, 2, inverse_dz2);

  const double uxy = mixed_derivative(
      u_field, grid, i, j, k, 0, 1, inverse_dx * inverse_dy);
  const double uxz = mixed_derivative(
      u_field, grid, i, j, k, 0, 2, inverse_dx * inverse_dz);
  const double vxy = mixed_derivative(
      v_field, grid, i, j, k, 0, 1, inverse_dx * inverse_dy);
  const double vyz = mixed_derivative(
      v_field, grid, i, j, k, 1, 2, inverse_dy * inverse_dz);
  const double wxz = mixed_derivative(
      w_field, grid, i, j, k, 0, 2, inverse_dx * inverse_dz);
  const double wyz = mixed_derivative(
      w_field, grid, i, j, k, 1, 2, inverse_dy * inverse_dz);

  const double momentum_x =
      (4.0 / 3.0) * uxx + uyy + uzz + (vxy + wxz) / 3.0;
  const double momentum_y =
      vxx + (4.0 / 3.0) * vyy + vzz + (uxy + wyz) / 3.0;
  const double momentum_z =
      wxx + wyy + (4.0 / 3.0) * wzz + (uxz + vyz) / 3.0;

  const double lap_temperature =
      second_derivative(
          temperature_field, grid, i, j, k, 0, inverse_dx2)
      + second_derivative(
          temperature_field, grid, i, j, k, 1, inverse_dy2)
      + second_derivative(
          temperature_field, grid, i, j, k, 2, inverse_dz2);
  const double heat_coefficient =
      gamma * inverse_prandtl / (gamma - 1.0);

  rhs[center + grid.cell_count] += inverse_reynolds * momentum_x;
  rhs[center + 2 * grid.cell_count] += inverse_reynolds * momentum_y;
  rhs[center + 3 * grid.cell_count] += inverse_reynolds * momentum_z;
  rhs[center + 4 * grid.cell_count] += inverse_reynolds * (
      viscous_energy_work_cuda(primitive, grid, i, j, k,
          inverse_dx, inverse_dy, inverse_dz)
      + heat_coefficient * lap_temperature);
}

#if defined(NSE_FORCING_CUFFT) || defined(NSE_FORCING_CUFFTMP)
__device__ inline double complex_norm_squared(cufftDoubleComplex value) {
  return value.x * value.x + value.y * value.y;
}

__device__ inline double conservative_velocity(
    const double* q,
    const GridView& grid,
    int i,
    int j,
    int k,
    int variable,
    double small_rho) {
  const std::size_t cell = cell_index(grid, i, j, k);
  return q[cell + grid.cell_count * static_cast<std::size_t>(variable)]
      / fmax(q[cell], small_rho);
}

__device__ inline double velocity_derivative(
    const double* q,
    const GridView& grid,
    int i,
    int j,
    int k,
    int variable,
    int direction,
    double inverse_spacing,
    double small_rho) {
  const int di = direction == 0 ? 1 : 0;
  const int dj = direction == 1 ? 1 : 0;
  const int dk = direction == 2 ? 1 : 0;
  return inverse_spacing / 60.0 * (
      -conservative_velocity(
          q, grid, i - 3 * di, j - 3 * dj, k - 3 * dk,
          variable, small_rho)
      + 9.0 * conservative_velocity(
          q, grid, i - 2 * di, j - 2 * dj, k - 2 * dk,
          variable, small_rho)
      - 45.0 * conservative_velocity(
          q, grid, i - di, j - dj, k - dk, variable, small_rho)
      + 45.0 * conservative_velocity(
          q, grid, i + di, j + dj, k + dk, variable, small_rho)
      - 9.0 * conservative_velocity(
          q, grid, i + 2 * di, j + 2 * dj, k + 2 * dk,
          variable, small_rho)
      + conservative_velocity(
          q, grid, i + 3 * di, j + 3 * dj, k + 3 * dk,
          variable, small_rho));
}

__global__ void forcing_weighted_velocity_kernel(
    const double* q,
    cufftDoubleComplex* spectral,
    GridView grid,
    double small_rho,
    std::size_t physical_count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= physical_count) {
    return;
  }
  const int x = static_cast<int>(linear % grid.nx) + grid.nghost;
  const std::size_t yz = linear / grid.nx;
  const int y = static_cast<int>(yz % grid.ny) + grid.nghost;
  const int z = static_cast<int>(yz / grid.ny) + grid.nghost;
  const std::size_t cell = cell_index(grid, x, y, z);
  const double inverse_sqrt_rho = 1.0 / sqrt(fmax(q[cell], small_rho));
  for (int component = 0; component < 3; ++component) {
    cufftDoubleComplex value;
    value.x = q[cell + grid.cell_count * (component + 1)]
        * inverse_sqrt_rho;
    value.y = 0.0;
    spectral[linear + physical_count * component] = value;
  }
}

__global__ void forcing_helmholtz_kernel(
    cufftDoubleComplex* spectral,
    cufftDoubleComplex* phi,
    double* energy_s,
    double* energy_d,
    int nx,
    int ny,
    int nz,
    double lx,
    double ly,
    double lz,
    int spectrum,
    double k_cutoff,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) {
    return;
  }
  const int ix = static_cast<int>(linear % nx);
  const std::size_t yz = linear / nx;
  const int iy = static_cast<int>(yz % ny);
  const int iz = static_cast<int>(yz / ny);
  const int mx = ix <= nx / 2 ? ix : ix - nx;
  const int my = iy <= ny / 2 ? iy : iy - ny;
  const int mz = iz <= nz / 2 ? iz : iz - nz;
  constexpr double two_pi = 6.283185307179586476925286766559;
  const double kx = two_pi * static_cast<double>(mx) / lx;
  const double ky = two_pi * static_cast<double>(my) / ly;
  const double kz = two_pi * static_cast<double>(mz) / lz;
  const double k2 = kx * kx + ky * ky + kz * kz;
  const bool retained = k2 > 0.0
      && (spectrum == 1 || sqrt(k2) < k_cutoff);

  const cufftDoubleComplex wx = spectral[linear];
  const cufftDoubleComplex wy = spectral[linear + count];
  const cufftDoubleComplex wz = spectral[linear + 2 * count];
  cufftDoubleComplex projection{0.0, 0.0};
  cufftDoubleComplex sx{0.0, 0.0};
  cufftDoubleComplex sy{0.0, 0.0};
  cufftDoubleComplex sz{0.0, 0.0};
  if (retained) {
    projection.x = (kx * wx.x + ky * wy.x + kz * wz.x) / k2;
    projection.y = (kx * wx.y + ky * wy.y + kz * wz.y) / k2;
    sx = {wx.x - kx * projection.x, wx.y - kx * projection.y};
    sy = {wy.x - ky * projection.x, wy.y - ky * projection.y};
    sz = {wz.x - kz * projection.x, wz.y - kz * projection.y};
  }
  phi[linear] = projection;
  spectral[linear] = sx;
  spectral[linear + count] = sy;
  spectral[linear + 2 * count] = sz;
  energy_s[linear] = complex_norm_squared(sx)
      + complex_norm_squared(sy) + complex_norm_squared(sz);
  energy_d[linear] = retained ? k2 * complex_norm_squared(projection) : 0.0;
}

__global__ void forcing_pressure_dilatation_kernel(
    const double* q,
    double* values,
    GridView grid,
    double gamma,
    double small_rho,
    double small_p,
    double inverse_dx,
    double inverse_dy,
    double inverse_dz,
    std::size_t physical_count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= physical_count) {
    return;
  }
  const int i = static_cast<int>(linear % grid.nx) + grid.nghost;
  const std::size_t jk = linear / grid.nx;
  const int j = static_cast<int>(jk % grid.ny) + grid.nghost;
  const int k = static_cast<int>(jk / grid.ny) + grid.nghost;
  const std::size_t cell = cell_index(grid, i, j, k);
  double rho;
  double u;
  double v;
  double w;
  double pressure;
  primitive_state(
      q, grid, cell, gamma, small_rho, small_p,
      rho, u, v, w, pressure);
  const double divergence =
      velocity_derivative(
          q, grid, i, j, k, 1, 0, inverse_dx, small_rho)
      + velocity_derivative(
          q, grid, i, j, k, 2, 1, inverse_dy, small_rho)
      + velocity_derivative(
          q, grid, i, j, k, 3, 2, inverse_dz, small_rho);
  values[linear] = pressure * divergence;
}

__global__ void forcing_add_kernel(
    const cufftDoubleComplex* physical,
    const double* q,
    double* rhs,
    GridView grid,
    double coefficient,
    double normalization,
    double small_rho,
    bool energy_work,
    std::size_t physical_count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= physical_count) {
    return;
  }
  const int i = static_cast<int>(linear % grid.nx) + grid.nghost;
  const std::size_t jk = linear / grid.nx;
  const int j = static_cast<int>(jk % grid.ny) + grid.nghost;
  const int k = static_cast<int>(jk / grid.ny) + grid.nghost;
  const std::size_t cell = cell_index(grid, i, j, k);
  const double scale = coefficient * normalization
      * sqrt(fmax(q[cell], small_rho));
  for (int component = 0; component < 3; ++component) {
    const double force = scale * physical[linear + physical_count * component].x;
    rhs[cell + grid.cell_count * (component + 1)] += force;
    if (energy_work) rhs[cell + 4*grid.cell_count] +=
        force*q[cell + grid.cell_count*(component+1)]/q[cell];
  }
}

__global__ void forcing_build_dilatational_kernel(
    cufftDoubleComplex* spectral,
    const cufftDoubleComplex* phi,
    int nx,
    int ny,
    int nz,
    double lx,
    double ly,
    double lz,
    int spectrum,
    double k_cutoff,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) {
    return;
  }
  const int ix = static_cast<int>(linear % nx);
  const std::size_t yz = linear / nx;
  const int iy = static_cast<int>(yz % ny);
  const int iz = static_cast<int>(yz / ny);
  const int mx = ix <= nx / 2 ? ix : ix - nx;
  const int my = iy <= ny / 2 ? iy : iy - ny;
  const int mz = iz <= nz / 2 ? iz : iz - nz;
  constexpr double two_pi = 6.283185307179586476925286766559;
  const double kx = two_pi * static_cast<double>(mx) / lx;
  const double ky = two_pi * static_cast<double>(my) / ly;
  const double kz = two_pi * static_cast<double>(mz) / lz;
  const double k2 = kx * kx + ky * ky + kz * kz;
  const bool retained = k2 > 0.0
      && (spectrum == 1 || sqrt(k2) < k_cutoff);
  const cufftDoubleComplex projection = retained
      ? phi[linear] : cufftDoubleComplex{0.0, 0.0};
  spectral[linear] = {kx * projection.x, kx * projection.y};
  spectral[linear + count] = {ky * projection.x, ky * projection.y};
  spectral[linear + 2 * count] = {kz * projection.x, kz * projection.y};
}

#if defined(NSE_FORCING_CUFFTMP)
__global__ void forcing_weighted_velocity_component_kernel(
    const double* q,
    cufftDoubleComplex* physical,
    GridView grid,
    int component,
    double small_rho,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) return;
  const int x = static_cast<int>(linear % grid.nx) + grid.nghost;
  const std::size_t yz = linear / grid.nx;
  const int y = static_cast<int>(yz % grid.ny) + grid.nghost;
  const int z = static_cast<int>(yz / grid.ny) + grid.nghost;
  const std::size_t cell = cell_index(grid, x, y, z);
  const double inverse_sqrt_rho = 1.0 / sqrt(fmax(q[cell], small_rho));
  physical[linear] = {
      q[cell + grid.cell_count * static_cast<std::size_t>(component + 1)]
          * inverse_sqrt_rho,
      0.0};
}

__global__ void forcing_helmholtz_distributed_kernel(
    cufftDoubleComplex* spectral_x,
    cufftDoubleComplex* spectral_y,
    cufftDoubleComplex* spectral_z,
    cufftDoubleComplex* phi,
    double* energy_s,
    double* energy_d,
    int nx,
    int local_ny,
    int global_ny,
    int global_nz,
    int y_start,
    int z_start,
    double lx,
    double ly,
    double lz,
    int spectrum,
    double k_cutoff,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) return;
  const int ix = static_cast<int>(linear % nx);
  const std::size_t yz = linear / nx;
  const int iy = static_cast<int>(yz % local_ny) + y_start;
  const int iz = static_cast<int>(yz / local_ny) + z_start;
  const int mx = ix <= nx / 2 ? ix : ix - nx;
  const int my = iy <= global_ny / 2 ? iy : iy - global_ny;
  const int mz = iz <= global_nz / 2 ? iz : iz - global_nz;
  constexpr double two_pi = 6.283185307179586476925286766559;
  const double kx = two_pi * static_cast<double>(mx) / lx;
  const double ky = two_pi * static_cast<double>(my) / ly;
  const double kz = two_pi * static_cast<double>(mz) / lz;
  const double k2 = kx * kx + ky * ky + kz * kz;
  const bool retained = k2 > 0.0
      && (spectrum == 1 || sqrt(k2) < k_cutoff);
  const cufftDoubleComplex wx = spectral_x[linear];
  const cufftDoubleComplex wy = spectral_y[linear];
  const cufftDoubleComplex wz = spectral_z[linear];
  cufftDoubleComplex projection{0.0, 0.0};
  cufftDoubleComplex sx{0.0, 0.0};
  cufftDoubleComplex sy{0.0, 0.0};
  cufftDoubleComplex sz{0.0, 0.0};
  if (retained) {
    projection.x = (kx * wx.x + ky * wy.x + kz * wz.x) / k2;
    projection.y = (kx * wx.y + ky * wy.y + kz * wz.y) / k2;
    sx = {wx.x - kx * projection.x, wx.y - kx * projection.y};
    sy = {wy.x - ky * projection.x, wy.y - ky * projection.y};
    sz = {wz.x - kz * projection.x, wz.y - kz * projection.y};
  }
  phi[linear] = projection;
  spectral_x[linear] = sx;
  spectral_y[linear] = sy;
  spectral_z[linear] = sz;
  energy_s[linear] = complex_norm_squared(sx)
      + complex_norm_squared(sy) + complex_norm_squared(sz);
  energy_d[linear] = retained ? k2 * complex_norm_squared(projection) : 0.0;
}

__global__ void forcing_build_dilatational_distributed_kernel(
    cufftDoubleComplex* spectral_x,
    cufftDoubleComplex* spectral_y,
    cufftDoubleComplex* spectral_z,
    const cufftDoubleComplex* phi,
    int nx,
    int local_ny,
    int global_ny,
    int global_nz,
    int y_start,
    int z_start,
    double lx,
    double ly,
    double lz,
    int spectrum,
    double k_cutoff,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) return;
  const int ix = static_cast<int>(linear % nx);
  const std::size_t yz = linear / nx;
  const int iy = static_cast<int>(yz % local_ny) + y_start;
  const int iz = static_cast<int>(yz / local_ny) + z_start;
  const int mx = ix <= nx / 2 ? ix : ix - nx;
  const int my = iy <= global_ny / 2 ? iy : iy - global_ny;
  const int mz = iz <= global_nz / 2 ? iz : iz - global_nz;
  constexpr double two_pi = 6.283185307179586476925286766559;
  const double kx = two_pi * static_cast<double>(mx) / lx;
  const double ky = two_pi * static_cast<double>(my) / ly;
  const double kz = two_pi * static_cast<double>(mz) / lz;
  const double k2 = kx * kx + ky * ky + kz * kz;
  const bool retained = k2 > 0.0
      && (spectrum == 1 || sqrt(k2) < k_cutoff);
  const cufftDoubleComplex projection = retained
      ? phi[linear] : cufftDoubleComplex{0.0, 0.0};
  spectral_x[linear] = {kx * projection.x, kx * projection.y};
  spectral_y[linear] = {ky * projection.x, ky * projection.y};
  spectral_z[linear] = {kz * projection.x, kz * projection.y};
}

__global__ void forcing_add_component_kernel(
    const cufftDoubleComplex* physical,
    const double* q,
    double* rhs,
    GridView grid,
    int component,
    double coefficient,
    double normalization,
    double small_rho,
    bool energy_work,
    std::size_t count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) return;
  const int i = static_cast<int>(linear % grid.nx) + grid.nghost;
  const std::size_t yz = linear / grid.nx;
  const int j = static_cast<int>(yz % grid.ny) + grid.nghost;
  const int k = static_cast<int>(yz / grid.ny) + grid.nghost;
  const std::size_t cell = cell_index(grid, i, j, k);
  const double force = coefficient * normalization * sqrt(fmax(q[cell], small_rho)) * physical[linear].x;
  rhs[cell + grid.cell_count * static_cast<std::size_t>(component + 1)] += force;
  if (energy_work) rhs[cell + 4*grid.cell_count] +=
      force*q[cell + grid.cell_count*(component+1)]/q[cell];
}
#endif
#endif

#if defined(NSE_FORCING_CUFFT) || defined(NSE_FORCING_CUFFTMP)
__global__ void watanabe_statistics_kernel(const double* q, double* values, GridView grid,
    int statistic, double mean_x, double mean_y, double mean_z,
    double idx, double idy, double idz, double reynolds, double small_rho, std::size_t count) {
  const std::size_t n = static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if (n >= count) return;
  const int i = n%grid.nx+grid.nghost;
  const int j = (n/grid.nx)%grid.ny+grid.nghost;
  const int k = n/(static_cast<std::size_t>(grid.nx)*grid.ny)+grid.nghost;
  const auto cell = cell_index(grid,i,j,k);
  const double rho = q[cell];
  if (!(rho > 0.0) || !isfinite(rho)) { values[n] = nan(""); return; }
  if (statistic < 3) {
    values[n] = q[cell+(statistic+1)*grid.cell_count]/rho;
  } else if (statistic == 3) {
    const double u = q[cell+grid.cell_count]/rho-mean_x;
    const double v = q[cell+2*grid.cell_count]/rho-mean_y;
    const double w = q[cell+3*grid.cell_count]/rho-mean_z;
    values[n] = u*u+v*v+w*w;
  } else {
    const double spacing[3] = {idx,idy,idz};
    double gradient[3][3];
    for (int a=0;a<3;++a) for (int b=0;b<3;++b)
      gradient[a][b] = velocity_derivative(q,grid,i,j,k,a+1,b,spacing[b],small_rho);
    const double div = gradient[0][0]+gradient[1][1]+gradient[2][2];
    const double kinetic=.5*(q[cell+grid.cell_count]*q[cell+grid.cell_count]+
        q[cell+2*grid.cell_count]*q[cell+2*grid.cell_count]+
        q[cell+3*grid.cell_count]*q[cell+3*grid.cell_count])/rho;
    const double temperature=(grid.transport_gamma-1)*(q[cell+4*grid.cell_count]-kinetic)/rho;
    const double mu=viscosity_ratio(grid,temperature)/reynolds;
    double dissipation = 0.0;
    for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
      const double strain = 0.5*(gradient[a][b]+gradient[b][a])-(a==b ? div/3.0 : 0.0);
      dissipation += 2.0*mu*strain*strain;
    }
    values[n] = dissipation;
  }
}

__global__ void watanabe_heat_kernel(double* rhs, GridView grid, double heat, std::size_t count) {
  const std::size_t n = static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if (n >= count) return;
  const auto cell = cell_index(grid, n%grid.nx+grid.nghost,
      (n/grid.nx)%grid.ny+grid.nghost,
      n/(static_cast<std::size_t>(grid.nx)*grid.ny)+grid.nghost);
  rhs[cell+4*grid.cell_count] += heat;
}
#endif

// The same face transfers as add_jet_sponge. No extra halo exchange or staging.
__global__ void jet_sponge_kernel(const double* q, double* rhs, GridView grid,
                                  const double* weights, double dt, std::size_t count) {
  const auto linear = static_cast<std::size_t>(blockIdx.x)*blockDim.x + threadIdx.x;
  if (linear >= count) return;
  const auto jk = linear / grid.nx;
  const int j = static_cast<int>(jk % grid.ny);
  const double wm = weights[2*j], wp = weights[2*j+1];
  if (wm == 0.0 && wp == 0.0) return;
  const auto cell = cell_index(grid, linear % grid.nx + grid.nghost, j + grid.nghost,
                               jk / grid.ny + grid.nghost);
  for (int v=0; v<5; ++v) {
    const auto m = cell + v*grid.cell_count;
    rhs[m] += (wm*(q[m-grid.nx_total]-q[m]) + wp*(q[m+grid.nx_total]-q[m])) / dt;
  }
}

__global__ void ssprk_stage_kernel(
    double* q,
    const double* q0,
    const double* rhs,
    GridView grid,
    double dt,
    int stage,
    std::size_t physical_count) {
  const std::size_t linear =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= physical_count) {
    return;
  }

  const int i = static_cast<int>(linear % grid.nx) + grid.nghost;
  const std::size_t jk = linear / grid.nx;
  const int j = static_cast<int>(jk % grid.ny) + grid.nghost;
  const int k = static_cast<int>(jk / grid.ny) + grid.nghost;
  const std::size_t cell = cell_index(grid, i, j, k);
  for (int variable = 0; variable < 5; ++variable) {
    const std::size_t index =
        cell + grid.cell_count * static_cast<std::size_t>(variable);
    const double euler = q[index] + dt * rhs[index];
    if (stage == 1) {
      q[index] = q0[index] + dt * rhs[index];
    } else if (stage == 2) {
      q[index] = 0.75 * q0[index] + 0.25 * euler;
    } else {
      q[index] = (1.0 / 3.0) * q0[index] + (2.0 / 3.0) * euler;
    }
  }
}

dim3 block_count(std::size_t count) {
  constexpr unsigned int threads = 256;
  return dim3(static_cast<unsigned int>((count + threads - 1) / threads));
}

#if defined(NSE_FORCING_CUFFT) || defined(NSE_FORCING_CUFFTMP)
#if defined(NSE_FORCING_CUFFTMP)
bool reduce_forcing_sum_distributed(NseCudaContext*, const double*, double*, const char*);
#else
bool reduce_forcing_sum(NseCudaContext*, const double*, double*, const char*);
#endif

bool evaluate_watanabe(NseCudaContext* context, double point_count, double denominator,
    double pressure_dilatation, double& coefficient) {
  double statistics[5] = {};
  for (int s=0;s<5;++s) {
    watanabe_statistics_kernel<<<block_count(context->physical_count),256>>>(
        context->q,context->speed,context->grid,s,statistics[0],statistics[1],statistics[2],
        1.0/context->dx,1.0/context->dy,1.0/context->dz,context->reynolds,
        context->small_rho,context->physical_count);
    if (!check_cuda(cudaGetLastError(),"Watanabe statistics")) return false;
#if defined(NSE_FORCING_CUFFTMP)
    if (!reduce_forcing_sum_distributed(context,context->speed,&statistics[s],"Watanabe global sum")) return false;
#else
    if (!reduce_forcing_sum(context,context->speed,&statistics[s],"Watanabe sum")) return false;
#endif
    statistics[s] /= point_count;
    if (!std::isfinite(statistics[s])) { set_error("non-finite Watanabe statistic"); return false; }
  }
  if (!(statistics[3]>0.0)) { set_error("zero Watanabe velocity variance"); return false; }
  coefficient = std::pow(statistics[3]/context->forcing_target_variance,-context->forcing_exponent)
      *(context->forcing_target_dissipation-pressure_dilatation)/denominator;
  if (!std::isfinite(coefficient)) { set_error("non-finite Watanabe coefficient"); return false; }
  const double heat = pressure_dilatation-statistics[4];
  watanabe_heat_kernel<<<block_count(context->physical_count),256>>>(
      context->rhs,context->grid,heat,context->physical_count);
  if (context->forcing_report_interval>0 && (context->forcing_evaluations==0 ||
      (context->forcing_evaluations+1)%context->forcing_report_interval==0)
#if defined(NSE_FORCING_CUFFTMP)
      && context->forcing_rank==0
#endif
      ) std::printf("# forcing variance dissipation thermal_source %.8e %.8e %.8e\n",
          statistics[3],statistics[4],heat);
  return check_cuda(cudaGetLastError(),"Watanabe heat source");
}
#endif

#if defined(NSE_FORCING_CUFFT)
bool reduce_forcing_sum(
    NseCudaContext* context,
    const double* values,
    double* result,
    const char* operation) {
  if (!check_cuda(
          cub::DeviceReduce::Sum(
              context->reduce_storage,
              context->reduce_storage_bytes,
              values,
              context->forcing_sum,
              static_cast<int>(context->physical_count)),
          operation)) {
    return false;
  }
  return check_cuda(
      cudaMemcpy(
          result,
          context->forcing_sum,
          sizeof(double),
          cudaMemcpyDeviceToHost),
      "copy forcing reduction to host");
}

bool launch_forcing(NseCudaContext* context) {
  if (!context->forcing_enabled) {
    return true;
  }
  const double point_count = static_cast<double>(context->physical_count);
  const double normalization = 1.0 / point_count;
  const double lx = context->grid.nx * context->dx;
  const double ly = context->grid.ny * context->dy;
  const double lz = context->grid.nz * context->dz;

  forcing_weighted_velocity_kernel<<<
      block_count(context->physical_count), 256>>>(
      context->q,
      context->forcing_spectral,
      context->grid,
      context->small_rho,
      context->physical_count);
  if (!check_cuda(cudaGetLastError(), "prepare weighted forcing velocity")
      || !check_cufft(
          cufftExecZ2Z(
              context->forcing_plan,
              context->forcing_spectral,
              context->forcing_spectral,
              CUFFT_FORWARD),
          "forward forcing FFT")) {
    return false;
  }

  forcing_helmholtz_kernel<<<
      block_count(context->physical_count), 256>>>(
      context->forcing_spectral,
      context->forcing_phi,
      context->speed,
      context->forcing_energy_d,
      context->grid.nx,
      context->grid.ny,
      context->grid.nz,
      lx,
      ly,
      lz,
      context->forcing_spectrum,
      context->forcing_k_cutoff,
      context->physical_count);
  if (!check_cuda(cudaGetLastError(), "forcing Helmholtz projection")) {
    return false;
  }

  double denominator_s = 0.0;
  double denominator_d = 0.0;
  if (!reduce_forcing_sum(
          context, context->speed, &denominator_s,
          "reduce solenoidal forcing energy")
      || !reduce_forcing_sum(
          context, context->forcing_energy_d, &denominator_d,
          "reduce dilatational forcing energy")) {
    return false;
  }
  denominator_s /= point_count * point_count;
  denominator_d /= point_count * point_count;

  forcing_pressure_dilatation_kernel<<<
      block_count(context->physical_count), 256>>>(
      context->q,
      context->speed,
      context->grid,
      context->gamma,
      context->small_rho,
      context->small_p,
      1.0 / context->dx,
      1.0 / context->dy,
      1.0 / context->dz,
      context->physical_count);
  if (!check_cuda(cudaGetLastError(), "forcing pressure dilatation")) {
    return false;
  }
  double pressure_dilatation = 0.0;
  if (!reduce_forcing_sum(
          context, context->speed, &pressure_dilatation,
          "reduce pressure dilatation")) {
    return false;
  }
  pressure_dilatation /= point_count;

  if (!std::isfinite(denominator_s) || !std::isfinite(denominator_d)
      || !std::isfinite(pressure_dilatation)) {
    set_error("non-finite forcing denominator or pressure dilatation");
    return false;
  }
  const double ratio = context->forcing_dilatational_ratio;
  const double target_s =
      context->forcing_target_dissipation / (1.0 + ratio);
  const double target_d = context->forcing_target_dissipation - target_s;
  if (denominator_s <= context->forcing_denominator_floor) {
    set_error("solenoidal forcing denominator is too small");
    return false;
  }
  double coefficient_s = target_s / denominator_s;
  const double numerator_d = target_d - pressure_dilatation;
  if (context->forcing_watanabe && !evaluate_watanabe(context,point_count,denominator_s,
      pressure_dilatation,coefficient_s)) return false;
  double coefficient_d = 0.0;
  if (context->forcing_watanabe) {
    coefficient_d = 0.0;
  } else if (denominator_d <= context->forcing_denominator_floor) {
    if (target_d > context->forcing_denominator_floor) {
      set_error("dilatational forcing denominator is too small");
      return false;
    }
  } else {
    coefficient_d = numerator_d / denominator_d;
  }
  if (!std::isfinite(coefficient_s) || !std::isfinite(coefficient_d)) {
    set_error("non-finite forcing coefficient");
    return false;
  }
  if (context->forcing_max_coefficient > 0.0) {
    coefficient_s = std::clamp(
        coefficient_s,
        -context->forcing_max_coefficient,
        context->forcing_max_coefficient);
    coefficient_d = std::clamp(
        coefficient_d,
        -context->forcing_max_coefficient,
        context->forcing_max_coefficient);
  }

  if (!check_cufft(
          cufftExecZ2Z(
              context->forcing_plan,
              context->forcing_spectral,
              context->forcing_spectral,
              CUFFT_INVERSE),
          "inverse solenoidal forcing FFT")) {
    return false;
  }
  forcing_add_kernel<<<block_count(context->physical_count), 256>>>(
      context->forcing_spectral,
      context->q,
      context->rhs,
      context->grid,
      coefficient_s,
      normalization,
      context->small_rho,
      context->forcing_watanabe,
      context->physical_count);
  if (!check_cuda(cudaGetLastError(), "add solenoidal forcing")) {
    return false;
  }

  if (!context->forcing_watanabe) {
  forcing_build_dilatational_kernel<<<
      block_count(context->physical_count), 256>>>(
      context->forcing_spectral,
      context->forcing_phi,
      context->grid.nx,
      context->grid.ny,
      context->grid.nz,
      lx,
      ly,
      lz,
      context->forcing_spectrum,
      context->forcing_k_cutoff,
      context->physical_count);
  if (!check_cuda(cudaGetLastError(), "build dilatational forcing spectrum")
      || !check_cufft(
          cufftExecZ2Z(
              context->forcing_plan,
              context->forcing_spectral,
              context->forcing_spectral,
              CUFFT_INVERSE),
          "inverse dilatational forcing FFT")) {
    return false;
  }
  forcing_add_kernel<<<block_count(context->physical_count), 256>>>(
      context->forcing_spectral,
      context->q,
      context->rhs,
      context->grid,
      coefficient_d,
      normalization,
      context->small_rho,
      false,
      context->physical_count);
  if (!check_cuda(cudaGetLastError(), "add dilatational forcing")) {
    return false;
  }
  }

  ++context->forcing_evaluations;
  if (context->forcing_report_interval > 0
      && (context->forcing_evaluations == 1
          || context->forcing_evaluations
                  % context->forcing_report_interval == 0)) {
    std::printf(
        "# forcing %d %.8e %.8e %.8e %.8e %.8e %.8e %.8e\n",
        context->forcing_evaluations,
        coefficient_s,
        coefficient_d,
        denominator_s,
        denominator_d,
        pressure_dilatation,
        target_s,
        target_d);
  }
  return true;
}
#endif

#if defined(NSE_FORCING_CUFFTMP)
bool reduce_forcing_sum_distributed(
    NseCudaContext* context,
    const double* values,
    double* result,
    const char* operation) {
  double local = 0.0;
  if (!check_cuda(
          cub::DeviceReduce::Sum(
              context->reduce_storage,
              context->reduce_storage_bytes,
              values,
              context->forcing_sum,
              static_cast<int>(context->physical_count)),
          operation)
      || !check_cuda(
          cudaMemcpy(
              &local,
              context->forcing_sum,
              sizeof(double),
              cudaMemcpyDeviceToHost),
          "copy local distributed forcing reduction")) {
    return false;
  }
  if (MPI_Allreduce(
          &local, result, 1, MPI_DOUBLE, MPI_SUM,
          context->forcing_comm) != MPI_SUCCESS) {
    set_error(std::string("MPI_Allreduce failed during ") + operation);
    return false;
  }
  return true;
}

bool launch_forcing_distributed(NseCudaContext* context) {
  if (!context->forcing_enabled) return true;
  if (!context->forcing_distributed_ready) {
    set_error("cuFFTMp forcing was not configured before time advancement");
    return false;
  }
  const double point_count = static_cast<double>(context->grid.nx)
      * static_cast<double>(context->global_ny)
      * static_cast<double>(context->global_nz);
  const double normalization = 1.0 / point_count;
  const double lx = context->grid.nx * context->dx;
  const double ly = context->global_ny * context->dy;
  const double lz = context->global_nz * context->dz;
  cufftDoubleComplex* physical[3] = {};
  cufftDoubleComplex* spectral[3] = {};

  for (int component = 0; component < 3; ++component) {
    physical[component] = descriptor_data(
        context->forcing_physical[component]);
    spectral[component] = descriptor_data(
        context->forcing_spectral[component]);
    if (physical[component] == nullptr || spectral[component] == nullptr) {
      return false;
    }
    forcing_weighted_velocity_component_kernel<<<
        block_count(context->physical_count), 256>>>(
        context->q,
        physical[component],
        context->grid,
        component,
        context->small_rho,
        context->physical_count);
    if (!check_cuda(
            cudaGetLastError(),
            "prepare distributed weighted forcing velocity")
        || !check_cufft(
            cufftXtExecDescriptor(
                context->forcing_plan,
                context->forcing_physical[component],
                context->forcing_spectral[component],
                CUFFT_FORWARD),
            "forward distributed forcing FFT")) {
      return false;
    }
  }

  forcing_helmholtz_distributed_kernel<<<
      block_count(context->physical_count), 256>>>(
      spectral[0], spectral[1], spectral[2],
      context->forcing_phi,
      context->speed,
      context->forcing_energy_d,
      context->grid.nx,
      context->grid.ny,
      context->global_ny,
      context->global_nz,
      context->global_y_start,
      context->global_z_start,
      lx, ly, lz,
      context->forcing_spectrum,
      context->forcing_k_cutoff,
      context->physical_count);
  if (!check_cuda(
          cudaGetLastError(), "distributed forcing Helmholtz projection")) {
    return false;
  }

  double denominator_s = 0.0;
  double denominator_d = 0.0;
  if (!reduce_forcing_sum_distributed(
          context, context->speed, &denominator_s,
          "reduce distributed solenoidal forcing energy")
      || !reduce_forcing_sum_distributed(
          context, context->forcing_energy_d, &denominator_d,
          "reduce distributed dilatational forcing energy")) {
    return false;
  }
  denominator_s /= point_count * point_count;
  denominator_d /= point_count * point_count;

  forcing_pressure_dilatation_kernel<<<
      block_count(context->physical_count), 256>>>(
      context->q,
      context->speed,
      context->grid,
      context->gamma,
      context->small_rho,
      context->small_p,
      1.0 / context->dx,
      1.0 / context->dy,
      1.0 / context->dz,
      context->physical_count);
  if (!check_cuda(
          cudaGetLastError(), "distributed forcing pressure dilatation")) {
    return false;
  }
  double pressure_dilatation = 0.0;
  if (!reduce_forcing_sum_distributed(
          context, context->speed, &pressure_dilatation,
          "reduce distributed pressure dilatation")) {
    return false;
  }
  pressure_dilatation /= point_count;

  if (!std::isfinite(denominator_s) || !std::isfinite(denominator_d)
      || !std::isfinite(pressure_dilatation)) {
    set_error("non-finite forcing denominator or pressure dilatation");
    return false;
  }
  const double ratio = context->forcing_dilatational_ratio;
  const double target_s =
      context->forcing_target_dissipation / (1.0 + ratio);
  const double target_d = context->forcing_target_dissipation - target_s;
  if (denominator_s <= context->forcing_denominator_floor) {
    set_error("distributed solenoidal forcing denominator is too small");
    return false;
  }
  double coefficient_s = target_s / denominator_s;
  double coefficient_d = 0.0;
  if (context->forcing_watanabe) {
    if (!evaluate_watanabe(context,point_count,denominator_s,pressure_dilatation,coefficient_s)) return false;
  } else if (denominator_d <= context->forcing_denominator_floor) {
    if (target_d > context->forcing_denominator_floor) {
      set_error("distributed dilatational forcing denominator is too small");
      return false;
    }
  } else {
    coefficient_d = (target_d - pressure_dilatation) / denominator_d;
  }
  if (!std::isfinite(coefficient_s) || !std::isfinite(coefficient_d)) {
    set_error("non-finite forcing coefficient");
    return false;
  }
  if (context->forcing_max_coefficient > 0.0) {
    coefficient_s = std::clamp(
        coefficient_s,
        -context->forcing_max_coefficient,
        context->forcing_max_coefficient);
    coefficient_d = std::clamp(
        coefficient_d,
        -context->forcing_max_coefficient,
        context->forcing_max_coefficient);
  }

  for (int component = 0; component < 3; ++component) {
    if (!check_cufft(
            cufftXtExecDescriptor(
                context->forcing_plan,
                context->forcing_spectral[component],
                context->forcing_physical[component],
                CUFFT_INVERSE),
            "inverse distributed solenoidal forcing FFT")) {
      return false;
    }
    forcing_add_component_kernel<<<
        block_count(context->physical_count), 256>>>(
        physical[component], context->q, context->rhs, context->grid,
        component, coefficient_s, normalization, context->small_rho,
        context->forcing_watanabe,
        context->physical_count);
    if (!check_cuda(
            cudaGetLastError(), "add distributed solenoidal forcing")) {
      return false;
    }
  }

  if (!context->forcing_watanabe) {
  forcing_build_dilatational_distributed_kernel<<<
      block_count(context->physical_count), 256>>>(
      spectral[0], spectral[1], spectral[2], context->forcing_phi,
      context->grid.nx, context->grid.ny,
      context->global_ny, context->global_nz,
      context->global_y_start, context->global_z_start,
      lx, ly, lz,
      context->forcing_spectrum, context->forcing_k_cutoff,
      context->physical_count);
  if (!check_cuda(
          cudaGetLastError(),
          "build distributed dilatational forcing spectrum")) {
    return false;
  }
  for (int component = 0; component < 3; ++component) {
    if (!check_cufft(
            cufftXtExecDescriptor(
                context->forcing_plan,
                context->forcing_spectral[component],
                context->forcing_physical[component],
                CUFFT_INVERSE),
            "inverse distributed dilatational forcing FFT")) {
      return false;
    }
    forcing_add_component_kernel<<<
        block_count(context->physical_count), 256>>>(
        physical[component], context->q, context->rhs, context->grid,
        component, coefficient_d, normalization, context->small_rho,
        false,
        context->physical_count);
    if (!check_cuda(
            cudaGetLastError(), "add distributed dilatational forcing")) {
      return false;
    }
  }
  }

  ++context->forcing_evaluations;
  if (context->forcing_rank == 0 && context->forcing_report_interval > 0
      && (context->forcing_evaluations == 1
          || context->forcing_evaluations
                  % context->forcing_report_interval == 0)) {
    std::printf(
        "# forcing %d %.8e %.8e %.8e %.8e %.8e %.8e %.8e\n",
        context->forcing_evaluations,
        coefficient_s, coefficient_d,
        denominator_s, denominator_d,
        pressure_dilatation, target_s, target_d);
  }
  return true;
}
#endif

std::size_t halo_value_count(
    const NseCudaContext* context, int direction) {
  if (direction == halo_direction_y) {
    return static_cast<std::size_t>(context->grid.nx_total)
        * static_cast<std::size_t>(context->grid.nghost)
        * static_cast<std::size_t>(context->grid.nz_total)
        * static_cast<std::size_t>(context->nvar);
  }
  if (direction == halo_direction_z) {
    return static_cast<std::size_t>(context->grid.nx_total)
        * static_cast<std::size_t>(context->grid.ny_total)
        * static_cast<std::size_t>(context->grid.nghost)
        * static_cast<std::size_t>(context->nvar);
  }
  return 0;
}

bool valid_halo_request(
    const NseCudaContext* context, int direction, int side) {
  if (context == nullptr
      || (direction != halo_direction_y && direction != halo_direction_z)
      || (side != halo_side_low && side != halo_side_high)) {
    set_error("invalid CUDA halo-exchange request");
    return false;
  }
  if ((direction == halo_direction_y && !context->distributed_y)
      || (direction == halo_direction_z && !context->distributed_z)) {
    set_error("CUDA halo exchange requested for a local periodic direction");
    return false;
  }
  return true;
}

bool launch_boundary(NseCudaContext* context) {
  boundary_halo_kernel<<<block_count(context->grid.cell_count), 256>>>(
      context->q,
      context->grid,
      context->nvar,
      context->boundary,
      context->distributed_y ? 1 : 0,
      context->distributed_z ? 1 : 0,
      context->global_ny,
      context->global_nz,
      context->global_y_start,
      context->global_z_start,
      context->gamma,
      context->small_rho,
      context->small_p,
      context->dx,
      context->dy,
      context->dz);
  return check_cuda(cudaGetLastError(), "boundary halo kernel");
}

#include "nse_cuda_fluctuating.cuh"
#include "nse_cuda_fv2.cuh"

bool launch_rhs(NseCudaContext* context) {
  if (context->convective_scheme == convective_hybrid) {
    rhs_hybrid_kernel<<<block_count(context->physical_count), 256>>>(
        context->q,
        context->rhs,
        context->grid,
        context->hybrid_smooth_scheme,
        context->hybrid_shock_scheme,
        context->hybrid_sensor,
        context->hybrid_sensor_onset,
        context->hybrid_sensor_full,
        context->gamma,
        context->small_rho,
        context->small_p,
        1.0 / context->dx,
        1.0 / context->dy,
        1.0 / context->dz,
        context->physical_count);
  } else if (context->convective_scheme == convective_weno5z_roe) {
    rhs_weno5z_roe_kernel<<<block_count(context->physical_count), 256>>>(
        context->q,
        context->rhs,
        context->grid,
        context->gamma,
        context->small_rho,
        context->small_p,
        1.0 / context->dx,
        1.0 / context->dy,
        1.0 / context->dz,
        context->physical_count);
  } else {
    const int keep_order =
        context->convective_scheme == convective_keep2 ? 2 : 6;
    rhs_keep_kernel<<<block_count(context->physical_count), 256>>>(
        context->q,
        context->rhs,
        context->grid,
        keep_order,
        context->gamma,
        context->small_rho,
        context->small_p,
        1.0 / context->dx,
        1.0 / context->dy,
        1.0 / context->dz,
        context->physical_count);
  }
  if (!check_cuda(cudaGetLastError(), "convective right-hand-side kernel")) {
    return false;
  }
  if (context->fh_enabled) {
    if (!launch_fh(context,false,1.0)) return false;
  } else if (context->viscous_enabled) {
    primitive_kernel<<<block_count(context->grid.cell_count), 256>>>(
        context->q,
        context->primitive,
        context->grid,
        context->gamma,
        context->small_rho,
        context->small_p);
    if (!check_cuda(cudaGetLastError(), "primitive-state kernel")) {
      return false;
    }
    if(context->viscous_fv2) {
      for(int d=0;d<3;++d) if(!context->grid.axis_width[d]) {
        set_error("fv2 requires resident axis geometry");return false;
      }
      viscous_fv2_kernel<<<block_count(context->physical_count),256>>>(context->primitive,context->rhs,
          context->grid,1.0/context->reynolds,context->gamma/((context->gamma-1)*context->prandtl),
          context->physical_count,context->convective_scheme==convective_keep6 ||
          (context->convective_scheme==convective_hybrid && context->hybrid_smooth_scheme==convective_keep6));
    } else if(context->mapped_viscous_flux) {
      mapped_stress_kernel<<<block_count(context->grid.cell_count),256>>>(context->primitive,
          context->mapped_viscous_flux,context->grid,1.0/context->reynolds,
          context->gamma/((context->gamma-1)*context->prandtl));
      if(!check_cuda(cudaGetLastError(),"mapped stress kernel")) return false;
      mapped_viscous_rhs_kernel<<<block_count(context->physical_count),256>>>(context->mapped_viscous_flux,
          context->rhs,context->grid,context->physical_count);
    } else {
    viscous_central6_kernel<<<block_count(context->physical_count), 256>>>(
        context->primitive,
        context->rhs,
        context->grid,
        context->gamma,
        1.0 / context->reynolds,
        1.0 / context->prandtl,
        1.0 / context->dx,
        1.0 / context->dy,
        1.0 / context->dz,
        context->physical_count);
    }
    if (!check_cuda(cudaGetLastError(), "viscous kernel")) {
      return false;
    }
  }
  if (context->boundary.delgado_dejoan_y) {
    const auto& grid = context->grid;
    const bool low = context->global_y_start == 0;
    const bool high = context->global_y_start + grid.ny == context->global_ny;
    if (low || high) {
      auto blocks = block_count(static_cast<std::size_t>(grid.nx) * grid.nz);
      blocks.y = low && high ? 2 : 1;
      delgado_dejoan_y_kernel<<<blocks, 256>>>(
          context->q, context->rhs, grid, context->boundary, low ? 0 : 1,
          context->gamma, context->small_rho, context->small_p,
          context->fh_enabled ? context->fh_flux : nullptr, context->dx, context->dy, context->dz,
          context->convective_scheme, context->hybrid_smooth_scheme, context->hybrid_shock_scheme,
          context->hybrid_sensor, context->hybrid_sensor_onset, context->hybrid_sensor_full);
      if (!check_cuda(cudaGetLastError(), "Delgado-Dejoan y boundary kernel")) return false;
    }
  }
#if defined(NSE_FORCING_CUFFT)
  return launch_forcing(context);
#elif defined(NSE_FORCING_CUFFTMP)
  return launch_forcing_distributed(context);
#else
  if (context->forcing_enabled) {
    set_error("forcing requested, but this CUDA build has no FFT backend");
    return false;
  }
  return true;
#endif
}


__global__ void invalid_state_kernel(const double* q, double* invalid,
    GridView grid, double gamma, double small_rho, double small_p,
    std::size_t count) {
  const auto linear = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (linear >= count) return;
  const int i = linear % grid.nx;
  const int j = (linear / grid.nx) % grid.ny;
  const int k = linear / (static_cast<std::size_t>(grid.nx) * grid.ny);
  const auto cell = cell_index(grid, i + grid.nghost, j + grid.nghost, k + grid.nghost);
  const double rho = q[cell];
  bool valid = isfinite(rho) && rho >= small_rho;
  double kinetic = 0.0;
  for (int c = 1; c <= 3; ++c) {
    const double m = q[cell + c * grid.cell_count];
    valid = valid && isfinite(m);
    kinetic += m * m / (2.0 * rho);
  }
  const double energy = q[cell + 4 * grid.cell_count];
  const double pressure = (gamma - 1.0) * (energy - kinetic);
  valid = valid && isfinite(energy) && isfinite(pressure) && pressure >= small_p;
  invalid[linear] = valid ? 0.0 : static_cast<double>(linear + 1);
}

bool validate_state(NseCudaContext* context, int stage) {
  invalid_state_kernel<<<block_count(context->physical_count), 256>>>(
      context->q, context->speed, context->grid, context->gamma,
      context->small_rho, context->small_p, context->physical_count);
  if (!check_cuda(cudaGetLastError(), "validate conserved state")
      || !check_cuda(cub::DeviceReduce::Max(context->reduce_storage,
          context->reduce_storage_bytes, context->speed, context->max_speed,
          static_cast<int>(context->physical_count)), "reduce invalid state")) return false;
  double invalid = 0.0;
  if (!check_cuda(cudaMemcpy(&invalid, context->max_speed, sizeof(double),
          cudaMemcpyDeviceToHost), "read invalid state")) return false;
  if (invalid == 0.0) return true;
  const auto linear = static_cast<std::size_t>(invalid) - 1;
  const int i = linear % context->grid.nx;
  const int j = (linear / context->grid.nx) % context->grid.ny;
  const int k = linear / (static_cast<std::size_t>(context->grid.nx) * context->grid.ny);
  // Compute the flat address on the host (cell_index is device-only).
  const auto cell = static_cast<std::size_t>(i + context->grid.nghost)
      + static_cast<std::size_t>(context->grid.nx_total) *
      (j + context->grid.nghost + static_cast<std::size_t>(context->grid.ny_total)
          * (k + context->grid.nghost));
  double state[5];
  for (int c = 0; c < 5; ++c) {
    if (!check_cuda(cudaMemcpy(&state[c], context->q + cell + c * context->grid.cell_count,
        sizeof(double), cudaMemcpyDeviceToHost), "read invalid cell")) return false;
  }
  const double p = (context->gamma - 1.0) * (state[4]
      - (state[1]*state[1] + state[2]*state[2] + state[3]*state[3]) / (2.0*state[0]));
  char message[384];
  std::snprintf(message, sizeof(message),
      "invalid conserved state: RK stage=%d local cell=(%d,%d,%d) rho=%.17g p=%.17g E=%.17g; "
      "check resolution, CFL and forcing (state was not clipped)",
      stage, i+1, j+1, k+1, state[0], p, state[4]);
  set_error(message);
  return false;
}

// SSPRK3 is a convex combination of forward Euler states. Check the full
// Euler increment (including forcing and viscous work) BEFORE modifying Q.
__global__ void euler_budget_kernel(const double* q, const double* rhs,
    double* rejected, GridView grid, double dt, double gamma,
    double small_rho, double small_p, std::size_t count) {
  const auto linear = static_cast<std::size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
  if (linear >= count) return;
  const auto cell = cell_index(grid, linear%grid.nx+grid.nghost,
      (linear/grid.nx)%grid.ny+grid.nghost,
      linear/(static_cast<std::size_t>(grid.nx)*grid.ny)+grid.nghost);
  double old[5], trial[5];
  for (int v = 0; v < 5; ++v) {
    old[v] = q[cell+v*grid.cell_count];
    const double rate = rhs[cell+v*grid.cell_count];
    if (!isfinite(rate)) { rejected[linear] = 2.0; return; }
    trial[v] = old[v]+dt*rate;
  }
  const double old_p = (gamma-1.0)*(old[4]
      -0.5*(old[1]*old[1]+old[2]*old[2]+old[3]*old[3])/old[0]);
  // Retain a 10% reserve, rather than accepting a step onto the pressure floor.
  rejected[linear] = admissible_roe_state_cuda(trial, gamma,
      fmax(small_rho, 0.1*old[0]), fmax(small_p, 0.1*old_p)) ? 0.0 : 1.0;
}

int check_euler_budget(NseCudaContext* context, double dt) {
  euler_budget_kernel<<<block_count(context->physical_count), 256>>>(
      context->q, context->rhs, context->speed, context->grid, dt,
      context->gamma, context->small_rho, context->small_p, context->physical_count);
  if (!check_cuda(cudaGetLastError(), "Euler positivity budget")
      || !check_cuda(cub::DeviceReduce::Max(context->reduce_storage,
          context->reduce_storage_bytes, context->speed, context->max_speed,
          static_cast<int>(context->physical_count)), "reduce positivity budget")) return 1;
  double rejected = 0.0;
  if (!check_cuda(cudaMemcpy(&rejected, context->max_speed, sizeof(double),
          cudaMemcpyDeviceToHost), "read positivity budget")) return 1;
  if (rejected == 0.0) return 0;
  if (rejected > 1.0) { set_error("non-finite RHS; time-step retry is not applicable"); return 1; }
  set_error("time step exceeds density/internal-energy budget (including forcing); state not clipped");
  return 2; // Recoverable: retry the WHOLE step, not just this RK stage.
}

bool launch_stage(NseCudaContext* context, double dt, int stage) {
  ssprk_stage_kernel<<<block_count(context->physical_count), 256>>>(
      context->q,
      context->q0,
      context->rhs,
      context->grid,
      dt,
      stage,
      context->physical_count);
  return check_cuda(cudaGetLastError(), "SSPRK3 stage kernel")
      && validate_state(context, stage);
}

}  // namespace

#if defined(NSE_INIT_CUFFT)
int transform_cuda_hit_complex_3d(
    int nx,
    int ny,
    int nz,
    int device,
    cufftDoubleComplex* host_field,
    int direction) {
  last_error.clear();
  if (nx <= 0 || ny <= 0 || nz <= 0 || host_field == nullptr
      || (direction != CUFFT_FORWARD && direction != CUFFT_INVERSE)) {
    set_error("invalid cuFFT HIT initialization argument");
    return 1;
  }

  const bool inverse = direction == CUFFT_INVERSE;
  const char* plan_error = inverse
      ? "create CUDA HIT inverse FFT plan"
      : "create CUDA HIT forward FFT plan";
  const char* execution_error = inverse
      ? "execute CUDA HIT inverse FFT"
      : "execute CUDA HIT forward FFT";

  const std::size_t nx_size = static_cast<std::size_t>(nx);
  const std::size_t ny_size = static_cast<std::size_t>(ny);
  const std::size_t nz_size = static_cast<std::size_t>(nz);
  if (nx_size > std::numeric_limits<std::size_t>::max() / ny_size
      || nx_size * ny_size
          > std::numeric_limits<std::size_t>::max() / nz_size) {
    set_error("cuFFT HIT grid size overflows size_t");
    return 1;
  }
  const std::size_t count = nx_size * ny_size * nz_size;
  if (count > std::numeric_limits<std::size_t>::max()
          / sizeof(cufftDoubleComplex)) {
    set_error("cuFFT HIT buffer size overflows size_t");
    return 1;
  }
  const std::size_t bytes = count * sizeof(cufftDoubleComplex);

  cufftDoubleComplex* device_field = nullptr;
  cufftHandle plan = 0;
  const auto cleanup = [&]() {
    if (plan != 0) {
      cufftDestroy(plan);
    }
    cudaFree(device_field);
  };

  if (!check_cuda(cudaSetDevice(device), "select CUDA HIT device")
      || !check_cuda(
          cudaMalloc(reinterpret_cast<void**>(&device_field), bytes),
          "allocate CUDA HIT Fourier field")
      || !check_cuda(
          cudaMemcpy(
              device_field, host_field, bytes, cudaMemcpyHostToDevice),
          "upload CUDA HIT Fourier field")
      || !check_cufft(
          cufftPlan3d(&plan, nz, ny, nx, CUFFT_Z2Z),
          plan_error)
      || !check_cufft(
          cufftExecZ2Z(
              plan, device_field, device_field, direction),
          execution_error)
      || !check_cuda(
          cudaMemcpy(
              host_field, device_field, bytes, cudaMemcpyDeviceToHost),
          "download CUDA HIT velocity field")) {
    cleanup();
    return 1;
  }

  cleanup();
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_inverse_complex_3d(
    int nx,
    int ny,
    int nz,
    int device,
    cufftDoubleComplex* host_field) {
  return transform_cuda_hit_complex_3d(
      nx, ny, nz, device, host_field, CUFFT_INVERSE);
}

NSE_CUDA_EXPORT int nse_cuda_forward_complex_3d(
    int nx,
    int ny,
    int nz,
    int device,
    cufftDoubleComplex* host_field) {
  return transform_cuda_hit_complex_3d(
      nx, ny, nz, device, host_field, CUFFT_FORWARD);
}
#endif

#if defined(NSE_FORCING_CUFFTMP) || defined(NSE_INIT_CUFFTMP)
bool make_cufftmp_pencil_plan(
    cufftHandle* plan,
    cudaLibXtDesc** physical,
    cudaLibXtDesc** spectral,
    int nx,
    int ny,
    int nz,
    int y_start,
    int y_count,
    int z_start,
    int z_count,
    MPI_Comm* comm) {
  int shape[3] = {nz, ny, nx};
  const long long lower[3] = {z_start, y_start, 0};
  const long long upper[3] = {
      z_start + z_count, y_start + y_count, nx};
  const long long strides[3] = {
      static_cast<long long>(y_count) * nx,
      static_cast<long long>(nx),
      1};
  std::size_t workspace = 0;
  return check_cufft(cufftCreate(plan), "create cuFFTMp plan")
      && check_cufft(
          cufftMpMakePlanDecomposition(
              *plan, 3, shape,
              lower, upper, strides,
              lower, upper, strides,
              CUFFT_Z2Z, comm, CUFFT_COMM_MPI, &workspace),
          "create cuFFTMp custom Y-Z pencil plan")
      && check_cufft(
          cufftXtMalloc(
              *plan, physical, CUFFT_XT_FORMAT_DISTRIBUTED_INPUT),
          "allocate cuFFTMp physical descriptor")
      && check_cufft(
          cufftXtMalloc(
              *plan, spectral, CUFFT_XT_FORMAT_DISTRIBUTED_OUTPUT),
          "allocate cuFFTMp spectral descriptor");
}
#endif

NSE_CUDA_EXPORT int nse_cuda_configure_watanabe(void* handle, double variance, double exponent) {
  auto* context = static_cast<NseCudaContext*>(handle);
  if (!context || !context->forcing_enabled || context->forcing_spectrum!=1 ||
      !(variance>0.0) || !std::isfinite(variance) || !(exponent>=0.0) || !std::isfinite(exponent) ||
      !(context->reynolds>0.0) || context->forcing_dilatational_ratio!=0.0 ||
      context->forcing_max_coefficient!=0.0) {
    set_error("invalid Watanabe CUDA configuration"); return 1;
  }
  context->forcing_watanabe = true;
  context->forcing_target_variance = variance;
  context->forcing_exponent = exponent;
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_set_device(int device) {
  last_error.clear();
  if (device < 0) {
    set_error("CUDA device index must be non-negative");
    return 1;
  }
  return check_cuda(cudaSetDevice(device), "select CUDA device") ? 0 : 1;
}

#if defined(NSE_INIT_CUFFTMP)
NSE_CUDA_EXPORT void nse_cufftmp_fft_finalize() {
  if (hit_cufftmp.spectral != nullptr) {
    cufftXtFree(hit_cufftmp.spectral);
  }
  if (hit_cufftmp.physical != nullptr) {
    cufftXtFree(hit_cufftmp.physical);
  }
  if (hit_cufftmp.plan != 0) cufftDestroy(hit_cufftmp.plan);
  if (hit_cufftmp.comm != MPI_COMM_NULL) {
    MPI_Comm_free(&hit_cufftmp.comm);
  }
  hit_cufftmp = HitCufftMpContext{};
}

NSE_CUDA_EXPORT int nse_cufftmp_fft_initialize(
    int nx,
    int ny,
    int nz,
    int ylo,
    int yhi,
    int zlo,
    int zhi,
    int communicator) {
  last_error.clear();
  if (hit_cufftmp.plan != 0) {
    set_error("cuFFTMp HIT plan is already initialized");
    return 1;
  }
  if (nx <= 0 || ny <= 0 || nz <= 0
      || ylo < 1 || yhi < ylo || yhi > ny
      || zlo < 1 || zhi < zlo || zhi > nz) {
    set_error("invalid cuFFTMp HIT pencil bounds");
    return 1;
  }
  MPI_Comm source = MPI_Comm_f2c(static_cast<MPI_Fint>(communicator));
  if (source == MPI_COMM_NULL
      || MPI_Comm_dup(source, &hit_cufftmp.comm) != MPI_SUCCESS) {
    set_error("duplicate MPI communicator for cuFFTMp HIT initialization");
    nse_cufftmp_fft_finalize();
    return 1;
  }
  hit_cufftmp.local_count = static_cast<std::size_t>(nx)
      * static_cast<std::size_t>(yhi - ylo + 1)
      * static_cast<std::size_t>(zhi - zlo + 1);
  if (!make_cufftmp_pencil_plan(
          &hit_cufftmp.plan,
          &hit_cufftmp.physical,
          &hit_cufftmp.spectral,
          nx, ny, nz,
          ylo - 1, yhi - ylo + 1,
          zlo - 1, zhi - zlo + 1,
          &hit_cufftmp.comm)) {
    nse_cufftmp_fft_finalize();
    return 1;
  }
  return 0;
}

NSE_CUDA_EXPORT int nse_cufftmp_fft_execute(
    const cufftDoubleComplex* input,
    cufftDoubleComplex* output,
    int direction) {
  last_error.clear();
  if (hit_cufftmp.plan == 0 || input == nullptr || output == nullptr
      || (direction != CUFFT_FORWARD && direction != CUFFT_INVERSE)) {
    set_error("invalid cuFFTMp HIT transform request");
    return 1;
  }
  cudaLibXtDesc* input_descriptor = direction == CUFFT_FORWARD
      ? hit_cufftmp.physical : hit_cufftmp.spectral;
  cudaLibXtDesc* output_descriptor = direction == CUFFT_FORWARD
      ? hit_cufftmp.spectral : hit_cufftmp.physical;
  if (!check_cufft(
          cufftXtMemcpy(
              hit_cufftmp.plan,
              input_descriptor,
              const_cast<cufftDoubleComplex*>(input),
              CUFFT_COPY_HOST_TO_DEVICE),
          "upload local cuFFTMp HIT pencil")
      || !check_cufft(
          cufftXtExecDescriptor(
              hit_cufftmp.plan,
              input_descriptor,
              output_descriptor,
              direction),
          "execute cuFFTMp HIT transform")
      || !check_cufft(
          cufftXtMemcpy(
              hit_cufftmp.plan,
              output,
              output_descriptor,
              CUFFT_COPY_DEVICE_TO_HOST),
          "download local cuFFTMp HIT pencil")) {
    return 1;
  }
  return 0;
}
#endif

NSE_CUDA_EXPORT int nse_cuda_create(
    void** handle,
    int nx,
    int ny,
    int nz,
    int nghost,
    int nvar,
    int device,
    int distributed_y,
    int distributed_z,
    int global_ny,
    int global_nz,
    int global_y_start,
    int global_z_start,
    const int* boundary_type,
    const double* boundary_reference,
    double boundary_relaxation_strength,
    double boundary_length_scale,
    int convective_scheme,
    int hybrid_smooth_scheme,
    int hybrid_shock_scheme,
    int hybrid_sensor,
    int viscous_enabled,
    int forcing_enabled,
    int forcing_spectrum,
    int forcing_report_interval,
    double gamma,
    double cfl,
    double small_rho,
    double small_p,
    double reynolds,
    double prandtl,
    double dx,
    double dy,
    double dz,
    double forcing_k_cutoff,
    double forcing_target_dissipation,
    double forcing_dilatational_ratio,
    double forcing_denominator_floor,
    double forcing_max_coefficient,
    double hybrid_sensor_onset,
    double hybrid_sensor_full) {
  last_error.clear();
  if (handle == nullptr) {
    set_error("CUDA context output pointer is null");
    return 1;
  }
  if (boundary_type == nullptr || boundary_reference == nullptr) {
    set_error("CUDA boundary configuration pointer is null");
    return 1;
  }
  *handle = nullptr;
  if (nx <= 0 || ny <= 0 || nz <= 0 || nghost < 3 || nvar != 5) {
    set_error("CUDA convective schemes require three ghosts and five variables");
    return 1;
  }
  if (convective_scheme != convective_keep2
      && convective_scheme != convective_keep6
      && convective_scheme != convective_weno5z_roe
      && convective_scheme != convective_hybrid) {
    set_error(
        "CUDA convective scheme must be KEEP2, KEEP6, WENO5Z_ROE, or HYBRID");
    return 1;
  }
  const bool valid_smooth_scheme =
      hybrid_smooth_scheme == convective_keep2
      || hybrid_smooth_scheme == convective_keep6
      || hybrid_smooth_scheme == convective_weno5z_roe;
  const bool valid_shock_scheme =
      hybrid_shock_scheme == convective_keep2
      || hybrid_shock_scheme == convective_keep6
      || hybrid_shock_scheme == convective_weno5z_roe;
  if (convective_scheme == convective_hybrid
      && (!valid_smooth_scheme || !valid_shock_scheme
          || hybrid_sensor != sensor_ducros_pressure
          || hybrid_sensor_onset < 0.0
          || hybrid_sensor_full <= hybrid_sensor_onset)) {
    set_error("invalid CUDA hybrid convective configuration");
    return 1;
  }
  if (gamma <= 1.0 || cfl <= 0.0 || dx <= 0.0 || dy <= 0.0 || dz <= 0.0) {
    set_error("invalid NSE physical or grid parameter");
    return 1;
  }
  if (viscous_enabled != 0
      && (nghost < 3 || reynolds <= 0.0 || prandtl <= 0.0)) {
    set_error("central6 viscosity requires three ghosts and positive Re/Pr");
    return 1;
  }
  if (global_ny <= 0 || global_nz <= 0
      || global_y_start < 0 || global_z_start < 0
      || global_y_start + ny > global_ny
      || global_z_start + nz > global_nz
      || (distributed_y == 0 && (global_y_start != 0 || ny != global_ny))
      || (distributed_z == 0 && (global_z_start != 0 || nz != global_nz))) {
    set_error("invalid local/global CUDA Y-Z domain bounds");
    return 1;
  }
  if (!std::isfinite(boundary_relaxation_strength)
      || boundary_relaxation_strength < 0.0
      || !std::isfinite(boundary_length_scale)
      || boundary_length_scale == 0.0
      || (boundary_length_scale < 0.0
          && std::abs(boundary_length_scale + 1.0)
              > 10.0 * std::numeric_limits<double>::epsilon())) {
    set_error("invalid CUDA non-reflecting boundary relaxation parameter");
    return 1;
  }
  bool any_non_periodic = false;
  for (int face = 0; face < boundary_face_count; ++face) {
    if (boundary_type[face] != boundary_periodic
        && boundary_type[face] != boundary_non_reflecting
        && boundary_type[face] != boundary_reflective
        && boundary_type[face] != boundary_dirichlet) {
      set_error("unsupported CUDA boundary face type");
      return 1;
    }
    if (boundary_type[face] != boundary_periodic) any_non_periodic = true;
    if (boundary_type[face] == boundary_non_reflecting
        || boundary_type[face] == boundary_dirichlet) {
      const double rho = boundary_reference[5 * face];
      const double pressure = boundary_reference[5 * face + 4];
      if (!std::isfinite(rho) || rho <= small_rho
          || !std::isfinite(pressure) || pressure <= small_p) {
        set_error("CUDA boundary reference density/pressure is invalid");
        return 1;
      }
      for (int component = 1; component <= 3; ++component) {
        if (!std::isfinite(boundary_reference[5 * face + component])) {
          set_error("CUDA boundary reference velocity is invalid");
          return 1;
        }
      }
    }
  }
  if ((boundary_type[boundary_face_x_min] == boundary_periodic)
          != (boundary_type[boundary_face_x_max] == boundary_periodic)
      || (boundary_type[boundary_face_y_min] == boundary_periodic)
          != (boundary_type[boundary_face_y_max] == boundary_periodic)
      || (boundary_type[boundary_face_z_min] == boundary_periodic)
          != (boundary_type[boundary_face_z_max] == boundary_periodic)) {
    set_error("CUDA periodic boundaries must be paired by direction");
    return 1;
  }
  if (forcing_enabled != 0) {
    if (any_non_periodic) {
      set_error("Petersen-Livescu forcing requires six periodic boundaries");
      return 1;
    }
#if !defined(NSE_FORCING_CUFFTMP)
    if (distributed_y != 0 || distributed_z != 0) {
      set_error(
          "MPI+CUDA forcing requires a distributed FFT backend; "
          "the cuFFT backend is single-GPU only");
      return 1;
    }
#endif
#if !defined(NSE_FORCING_CUFFT) && !defined(NSE_FORCING_CUFFTMP)
    set_error("forcing requested, but this CUDA build has no FFT backend");
    return 1;
#else
    if ((forcing_spectrum != 1 && forcing_spectrum != 2)
        || forcing_target_dissipation <= 0.0
        || forcing_dilatational_ratio < 0.0
        || forcing_denominator_floor <= 0.0
        || forcing_max_coefficient < 0.0
        || forcing_report_interval < 0
        || (forcing_spectrum == 2 && forcing_k_cutoff <= 0.0)) {
      set_error("invalid Petersen-Livescu forcing parameter");
      return 1;
    }
#endif
  }

  NseCudaContext* context = new (std::nothrow) NseCudaContext();
  if (context == nullptr) {
    set_error("failed to allocate the CUDA context on the host");
    return 1;
  }
  context->device = device;
  context->distributed_y = distributed_y != 0;
  context->distributed_z = distributed_z != 0;
  context->global_ny = global_ny;
  context->global_nz = global_nz;
  context->global_y_start = global_y_start;
  context->global_z_start = global_z_start;
  context->grid.nx = nx;
  context->grid.ny = ny;
  context->grid.nz = nz;
  context->grid.nghost = nghost;
  context->grid.nx_total = nx + 2 * nghost;
  context->grid.ny_total = ny + 2 * nghost;
  context->grid.nz_total = nz + 2 * nghost;
  context->grid.cell_count =
      static_cast<std::size_t>(context->grid.nx_total)
      * static_cast<std::size_t>(context->grid.ny_total)
      * static_cast<std::size_t>(context->grid.nz_total);
  context->physical_count =
      static_cast<std::size_t>(nx)
      * static_cast<std::size_t>(ny)
      * static_cast<std::size_t>(nz);
  if (context->physical_count >
      static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    set_error("CUDA reduction currently supports at most INT_MAX cells");
    release_context(context);
    return 1;
  }
  context->nvar = nvar;
  context->boundary.relaxation_strength = boundary_relaxation_strength;
  context->boundary.length_scale = boundary_length_scale;
  for (int face = 0; face < boundary_face_count; ++face) {
    context->boundary.type[face] = boundary_type[face];
    for (int variable = 0; variable < 5; ++variable) {
      context->boundary.reference[face][variable] =
          boundary_reference[5 * face + variable];
    }
  }
  context->convective_scheme = convective_scheme;
  context->hybrid_smooth_scheme = hybrid_smooth_scheme;
  context->hybrid_shock_scheme = hybrid_shock_scheme;
  context->hybrid_sensor = hybrid_sensor;
  context->hybrid_sensor_onset = hybrid_sensor_onset;
  context->hybrid_sensor_full = hybrid_sensor_full;
  context->gamma = gamma;
  context->cfl = cfl;
  context->small_rho = small_rho;
  context->small_p = small_p;
  context->reynolds = reynolds;
  context->prandtl = prandtl;
  context->viscous_enabled = viscous_enabled != 0;
  context->viscous_fv2 = viscous_enabled == 2;
  context->forcing_enabled = forcing_enabled != 0;
  context->forcing_spectrum = forcing_spectrum;
  context->forcing_report_interval = forcing_report_interval;
  context->forcing_k_cutoff = forcing_k_cutoff;
  context->forcing_target_dissipation = forcing_target_dissipation;
  context->forcing_dilatational_ratio = forcing_dilatational_ratio;
  context->forcing_denominator_floor = forcing_denominator_floor;
  context->forcing_max_coefficient = forcing_max_coefficient;
  context->dx = dx;
  context->dy = dy;
  context->dz = dz;
  context->state_bytes =
      context->grid.cell_count * static_cast<std::size_t>(nvar)
      * sizeof(double);
  const std::size_t y_halo_count = halo_value_count(
      context, halo_direction_y);
  const std::size_t z_halo_count = halo_value_count(
      context, halo_direction_z);
  context->halo_buffer_count = std::max(
      context->distributed_y ? y_halo_count : std::size_t{0},
      context->distributed_z ? z_halo_count : std::size_t{0});

  if (!check_cuda(cudaSetDevice(device), "select CUDA device")
      || !check_cuda(cudaFree(nullptr), "initialize CUDA runtime")
      || !check_cuda(
          cudaMalloc(reinterpret_cast<void**>(&context->q),
                     context->state_bytes),
          "allocate Q")
      || !check_cuda(
          cudaMalloc(reinterpret_cast<void**>(&context->q0),
                     context->state_bytes),
          "allocate Q0")
      || !check_cuda(
          cudaMalloc(reinterpret_cast<void**>(&context->rhs),
                     context->state_bytes),
          "allocate RHS")
      || (context->viscous_enabled
          && !check_cuda(
              cudaMalloc(reinterpret_cast<void**>(&context->primitive),
                         4 * context->grid.cell_count * sizeof(double)),
              "allocate primitive workspace"))
      || !check_cuda(
          cudaMalloc(reinterpret_cast<void**>(&context->speed),
                     context->physical_count * sizeof(double)),
          "allocate CFL speed")
      || !check_cuda(
          cudaMalloc(reinterpret_cast<void**>(&context->max_speed),
                     sizeof(double)),
          "allocate maximum CFL speed")
      || (context->halo_buffer_count > 0
          && !check_cuda(
              cudaMalloc(reinterpret_cast<void**>(&context->halo_buffer),
                         context->halo_buffer_count * sizeof(double)),
              "allocate MPI halo staging buffer"))) {
    release_context(context);
    return 1;
  }

#if defined(NSE_FORCING_CUFFT)
  if (context->forcing_enabled) {
    const std::size_t spectral_bytes = 3 * context->physical_count
        * sizeof(cufftDoubleComplex);
    const std::size_t scalar_spectral_bytes = context->physical_count
        * sizeof(cufftDoubleComplex);
    if (!check_cuda(
            cudaMalloc(
                reinterpret_cast<void**>(&context->forcing_spectral),
                spectral_bytes),
            "allocate forcing spectra")
        || !check_cuda(
            cudaMalloc(
                reinterpret_cast<void**>(&context->forcing_phi),
                scalar_spectral_bytes),
            "allocate forcing Helmholtz potential")
        || !check_cuda(
            cudaMalloc(
                reinterpret_cast<void**>(&context->forcing_energy_d),
                context->physical_count * sizeof(double)),
            "allocate dilatational forcing energy")
        || !check_cuda(
            cudaMalloc(
                reinterpret_cast<void**>(&context->forcing_sum),
                sizeof(double)),
            "allocate forcing reduction result")) {
      release_context(context);
      return 1;
    }
    int dimensions[3] = {nz, ny, nx};
    const int distance = static_cast<int>(context->physical_count);
    if (!check_cufft(
            cufftPlanMany(
                &context->forcing_plan,
                3,
                dimensions,
                nullptr,
                1,
                distance,
                nullptr,
                1,
                distance,
                CUFFT_Z2Z,
                3),
            "create batched forcing FFT plan")) {
      release_context(context);
      return 1;
    }
  }
#endif

  std::size_t max_reduce_bytes = 0;
  cudaError_t status = cub::DeviceReduce::Max(
      nullptr,
      max_reduce_bytes,
      context->speed,
      context->max_speed,
      static_cast<int>(context->physical_count));
  if (!check_cuda(status, "query CUB maximum reduction workspace")) {
    release_context(context);
    return 1;
  }
  context->reduce_storage_bytes = max_reduce_bytes;
#if defined(NSE_FORCING_CUFFT)
  if (context->forcing_enabled) {
    std::size_t sum_reduce_bytes = 0;
    status = cub::DeviceReduce::Sum(
        nullptr,
        sum_reduce_bytes,
        context->speed,
        context->forcing_sum,
        static_cast<int>(context->physical_count));
    if (!check_cuda(status, "query CUB sum reduction workspace")) {
      release_context(context);
      return 1;
    }
    context->reduce_storage_bytes =
        std::max(context->reduce_storage_bytes, sum_reduce_bytes);
  }
#endif
  if (!check_cuda(
          cudaMalloc(&context->reduce_storage, context->reduce_storage_bytes),
          "allocate CUB reduction workspace")) {
    release_context(context);
    return 1;
  }

  *handle = context;
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_configure_cufftmp(
    void* handle,
    int global_ny,
    int global_nz,
    int global_y_start,
    int global_z_start,
    int communicator) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr) {
    set_error("invalid CUDA context during cuFFTMp configuration");
    return 1;
  }
#if !defined(NSE_FORCING_CUFFTMP)
  static_cast<void>(global_ny);
  static_cast<void>(global_nz);
  static_cast<void>(global_y_start);
  static_cast<void>(global_z_start);
  static_cast<void>(communicator);
  set_error("this CUDA build does not include the cuFFTMp forcing backend");
  return 1;
#else
  if (!context->forcing_enabled) {
    set_error("cuFFTMp configuration requested while forcing is disabled");
    return 1;
  }
  if (context->forcing_distributed_ready) {
    set_error("cuFFTMp forcing is already configured");
    return 1;
  }
  if (global_ny <= 0 || global_nz <= 0
      || global_y_start < 0 || global_z_start < 0
      || global_y_start + context->grid.ny > global_ny
      || global_z_start + context->grid.nz > global_nz) {
    set_error("invalid global Y-Z pencil bounds for cuFFTMp forcing");
    return 1;
  }
  MPI_Comm source = MPI_Comm_f2c(static_cast<MPI_Fint>(communicator));
  if (source == MPI_COMM_NULL
      || MPI_Comm_dup(source, &context->forcing_comm) != MPI_SUCCESS
      || MPI_Comm_rank(
          context->forcing_comm, &context->forcing_rank) != MPI_SUCCESS) {
    set_error("initialize MPI communicator for cuFFTMp forcing");
    return 1;
  }
  context->global_ny = global_ny;
  context->global_nz = global_nz;
  context->global_y_start = global_y_start;
  context->global_z_start = global_z_start;

  if (!make_cufftmp_pencil_plan(
          &context->forcing_plan,
          &context->forcing_physical[0],
          &context->forcing_spectral[0],
          context->grid.nx, global_ny, global_nz,
          global_y_start, context->grid.ny,
          global_z_start, context->grid.nz,
          &context->forcing_comm)) {
    return 1;
  }
  for (int component = 1; component < 3; ++component) {
    if (!check_cufft(
            cufftXtMalloc(
                context->forcing_plan,
                &context->forcing_physical[component],
                CUFFT_XT_FORMAT_DISTRIBUTED_INPUT),
            "allocate cuFFTMp forcing physical descriptor")
        || !check_cufft(
            cufftXtMalloc(
                context->forcing_plan,
                &context->forcing_spectral[component],
                CUFFT_XT_FORMAT_DISTRIBUTED_OUTPUT),
            "allocate cuFFTMp forcing spectral descriptor")) {
      return 1;
    }
  }
  if (!check_cuda(
          cudaMalloc(
              reinterpret_cast<void**>(&context->forcing_phi),
              context->physical_count * sizeof(cufftDoubleComplex)),
          "allocate distributed forcing Helmholtz potential")
      || !check_cuda(
          cudaMalloc(
              reinterpret_cast<void**>(&context->forcing_energy_d),
              context->physical_count * sizeof(double)),
          "allocate distributed forcing dilatational energy")
      || !check_cuda(
          cudaMalloc(
              reinterpret_cast<void**>(&context->forcing_sum),
              sizeof(double)),
          "allocate distributed forcing reduction result")) {
    return 1;
  }

  std::size_t sum_reduce_bytes = 0;
  if (!check_cuda(
          cub::DeviceReduce::Sum(
              nullptr,
              sum_reduce_bytes,
              context->speed,
              context->forcing_sum,
              static_cast<int>(context->physical_count)),
          "query distributed forcing reduction workspace")) {
    return 1;
  }
  if (sum_reduce_bytes > context->reduce_storage_bytes) {
    cudaFree(context->reduce_storage);
    context->reduce_storage = nullptr;
    context->reduce_storage_bytes = sum_reduce_bytes;
    if (!check_cuda(
            cudaMalloc(
                &context->reduce_storage,
                context->reduce_storage_bytes),
            "resize distributed forcing reduction workspace")) {
      return 1;
    }
  }
  context->forcing_distributed_ready = true;
  if (context->forcing_rank == 0) {
    std::printf("# Petersen-Livescu forcing initialized\n");
    std::printf("# forcing FFT backend: cuFFTMp custom Y-Z pencils\n");
  }
  return 0;
#endif
}

NSE_CUDA_EXPORT int nse_cuda_upload(void* handle, const double* q) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr || q == nullptr) {
    set_error("invalid CUDA context or upload pointer");
    return 1;
  }
  if (!check_cuda(
          cudaMemcpy(
              context->q, q, context->state_bytes, cudaMemcpyHostToDevice),
          "copy Q to CUDA device")
      || !launch_boundary(context)
      || !check_cuda(cudaDeviceSynchronize(), "finish NSE upload")) {
    return 1;
  }
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_download(void* handle, double* q) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr || q == nullptr) {
    set_error("invalid CUDA context or download pointer");
    return 1;
  }
  if (!launch_boundary(context)
      || !check_cuda(
          cudaMemcpy(
              q, context->q, context->state_bytes, cudaMemcpyDeviceToHost),
          "copy Q from CUDA device")) {
    return 1;
  }
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_apply_local_boundary(void* handle) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr) {
    set_error("invalid CUDA context during local boundary update");
    return 1;
  }
  return launch_boundary(context) ? 0 : 1;
}

NSE_CUDA_EXPORT int nse_cuda_apply_local_periodic(void* handle) {
  return nse_cuda_apply_local_boundary(handle);
}

NSE_CUDA_EXPORT int nse_cuda_halo_count(
    void* handle, int direction, std::size_t* count) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr || count == nullptr
      || (direction != halo_direction_y && direction != halo_direction_z)) {
    set_error("invalid CUDA halo-count request");
    return 1;
  }
  *count = halo_value_count(context, direction);
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_pack_halo(
    void* handle, int direction, int side, double* host_buffer) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (host_buffer == nullptr
      || !valid_halo_request(context, direction, side)) {
    if (host_buffer == nullptr) set_error("CUDA halo pack buffer is null");
    return 1;
  }
  const std::size_t count = halo_value_count(context, direction);
  if (count > context->halo_buffer_count || context->halo_buffer == nullptr) {
    set_error("CUDA halo staging buffer is too small");
    return 1;
  }
  if (direction == halo_direction_y) {
    pack_y_halo_kernel<<<block_count(count), 256>>>(
        context->q, context->halo_buffer, context->grid, context->nvar,
        side, count);
  } else {
    pack_z_halo_kernel<<<block_count(count), 256>>>(
        context->q, context->halo_buffer, context->grid, context->nvar,
        side, count);
  }
  if (!check_cuda(cudaGetLastError(), "pack CUDA MPI halo")
      || !check_cuda(
          cudaMemcpy(host_buffer, context->halo_buffer,
                     count * sizeof(double), cudaMemcpyDeviceToHost),
          "copy packed CUDA MPI halo to host")) {
    return 1;
  }
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_unpack_halo(
    void* handle, int direction, int side, const double* host_buffer) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (host_buffer == nullptr
      || !valid_halo_request(context, direction, side)) {
    if (host_buffer == nullptr) set_error("CUDA halo unpack buffer is null");
    return 1;
  }
  const std::size_t count = halo_value_count(context, direction);
  if (count > context->halo_buffer_count || context->halo_buffer == nullptr) {
    set_error("CUDA halo staging buffer is too small");
    return 1;
  }
  if (!check_cuda(
          cudaMemcpy(context->halo_buffer, host_buffer,
                     count * sizeof(double), cudaMemcpyHostToDevice),
          "copy received MPI halo to CUDA device")) {
    return 1;
  }
  if (direction == halo_direction_y) {
    unpack_y_halo_kernel<<<block_count(count), 256>>>(
        context->q, context->halo_buffer, context->grid, context->nvar,
        side, count);
  } else {
    unpack_z_halo_kernel<<<block_count(count), 256>>>(
        context->q, context->halo_buffer, context->grid, context->nvar,
        side, count);
  }
  return check_cuda(cudaGetLastError(), "unpack CUDA MPI halo") ? 0 : 1;
}

// All ranks negotiate the transport before entering this path. No probing with
// device buffers on an MPI implementation whose CUDA support is unknown.
NSE_CUDA_EXPORT int nse_cuda_device_mpi_available() {
#if defined(NSE_CUDA_AWARE_MPI) && defined(OMPI_HAVE_MPI_EXT_CUDA) && OMPI_HAVE_MPI_EXT_CUDA
  int initialized=0;
  MPI_Initialized(&initialized);
  return initialized ? MPIX_Query_cuda_support() : 0;
#else
  return 0;
#endif
}

NSE_CUDA_EXPORT int nse_cuda_exchange_device_halo(void* handle, int direction,
    int low, int high, int communicator, int tag) {
  last_error.clear();
#if defined(NSE_CUDA_AWARE_MPI)
  auto* c=static_cast<NseCudaContext*>(handle);
  if(!nse_cuda_device_mpi_available() || !valid_halo_request(c,direction,halo_side_low)) {
    set_error("CUDA-aware MPI unavailable or invalid device halo request"); return 1;
  }
  const std::size_t count=halo_value_count(c,direction);
  if(count>c->halo_buffer_count || count>static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    set_error("device MPI halo count overflow"); return 1;
  }
  if(!c->halo_device_recv && !check_cuda(cudaMalloc(reinterpret_cast<void**>(&c->halo_device_recv),
      c->halo_buffer_count*sizeof(double)),"allocate device MPI receive buffer")) return 1;
  MPI_Comm comm=MPI_Comm_f2c(static_cast<MPI_Fint>(communicator));
  // Fortran MPI_PROC_NULL is normalized to -1 by the wrapper, not assumed ABI-compatible.
  const int peers[2]={low<0?MPI_PROC_NULL:low, high<0?MPI_PROC_NULL:high};
  for(int pass=0;pass<2;++pass) {
    const int side=pass==0?halo_side_low:halo_side_high;
    if(direction==halo_direction_y)
      pack_y_halo_kernel<<<block_count(count),256>>>(c->q,c->halo_buffer,c->grid,c->nvar,side,count);
    else
      pack_z_halo_kernel<<<block_count(count),256>>>(c->q,c->halo_buffer,c->grid,c->nvar,side,count);
    // MPI is not stream-aware. Complete packing before MPI reads device memory.
    if(!check_cuda(cudaGetLastError(),"pack device MPI halo") ||
       !check_cuda(cudaDeviceSynchronize(),"synchronize before device MPI")) return 1;
    int err=MPI_Sendrecv(c->halo_buffer,static_cast<int>(count),MPI_DOUBLE,peers[pass],tag+pass,
        c->halo_device_recv,static_cast<int>(count),MPI_DOUBLE,peers[1-pass],tag+pass,comm,MPI_STATUS_IGNORE);
    if(err!=MPI_SUCCESS) { set_error("device MPI_Sendrecv failed"); return 1; }
    if(peers[1-pass]!=MPI_PROC_NULL) {
      if(direction==halo_direction_y)
        unpack_y_halo_kernel<<<block_count(count),256>>>(c->q,c->halo_device_recv,c->grid,c->nvar,-side,count);
      else
        unpack_z_halo_kernel<<<block_count(count),256>>>(c->q,c->halo_device_recv,c->grid,c->nvar,-side,count);
      // Do not let the next receive overwrite a buffer still read by a kernel.
      if(!check_cuda(cudaGetLastError(),"unpack device MPI halo") ||
         !check_cuda(cudaDeviceSynchronize(),"complete device MPI unpack")) return 1;
    }
  }
  return 0;
#else
  set_error("rebuild with NSE_ENABLE_CUDA_AWARE_MPI=ON for device MPI"); return 1;
#endif
}

NSE_CUDA_EXPORT int nse_cuda_compute_dt(void* handle, double* dt) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr || dt == nullptr) {
    set_error("invalid CUDA context or time-step pointer");
    return 1;
  }

  if (!validate_state(context, 0)) return 1;
  if (context->grid.variable_viscosity && context->viscous_enabled && !launch_boundary(context)) return 1;
  FhCflView fh{};
  fh.enabled=context->fh_enabled;
  if (fh.enabled && context->grid.variable_viscosity) {
    const int global_start[3]={0,context->global_y_start,context->global_z_start};
    for(int d=0;d<3;++d) {
      const int face=2*d;
      fh.nonperiodic_low_face[d]=global_start[d]==0 && context->boundary.type[face]!=boundary_periodic;
      if(fh.nonperiodic_low_face[d] && context->fh_boundary_model[face]==1) {
        const auto& ref=context->boundary.reference[face];
        fh.low_reservoir_temperature[d]=ref[4]/ref[0];
      }
    }
  }
  wave_speed_kernel<<<block_count(context->physical_count), 256>>>(
      context->q,
      context->speed,
      context->grid,
      context->gamma,
      context->cfl,
      context->small_rho,
      context->small_p,
      context->reynolds,
      context->prandtl,
      1.0 / context->dx,
      1.0 / context->dy,
      1.0 / context->dz,
      context->viscous_enabled,
      fh,
      context->physical_count);
  if (!check_cuda(cudaGetLastError(), "CFL wave-speed kernel")) {
    return 1;
  }
  if (!check_cuda(
          cub::DeviceReduce::Max(
              context->reduce_storage,
              context->reduce_storage_bytes,
              context->speed,
              context->max_speed,
              static_cast<int>(context->physical_count)),
          "reduce maximum CFL speed")) {
    return 1;
  }

  double max_speed = 0.0;
  if (!check_cuda(
          cudaMemcpy(
              &max_speed,
              context->max_speed,
              sizeof(double),
              cudaMemcpyDeviceToHost),
          "copy maximum CFL speed")) {
    return 1;
  }
  if (!std::isfinite(max_speed) || max_speed <= 0.0) {
    set_error("computed CFL wave speed is not positive and finite");
    return 1;
  }
  *dt = std::min(context->cfl / max_speed, context->nrbc_dt_limit);
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_upload_axis(void* handle, int axis, int n,
    const double* centers, const double* widths, const double* coefficients, double domain_length) {
  auto* c=static_cast<NseCudaContext*>(handle);
  if(!c || axis<0 || axis>2 || !centers || !widths || !coefficients || !std::isfinite(domain_length) || domain_length<=0) {
    set_error("invalid axis geometry upload"); return 1;
  }
  const int expected[3]={c->grid.nx,c->grid.ny,c->grid.nz};
  if(!check_cuda(cudaSetDevice(c->device),"select axis upload device")) return 1;
  const bool mapped_norm=c->convective_scheme==convective_keep6 ||
      (c->convective_scheme==convective_hybrid && c->hybrid_smooth_scheme==convective_keep6);
  if(c->grid.nghost<3) {set_error("mapped geometry requires three ghost cells");return 1;}
  if(c->viscous_enabled && !c->viscous_fv2 && !c->fh_enabled) {
    if(!mapped_norm || c->grid.nghost<6) {
      set_error("mapped CENTRAL6 requires KEEP6 norm and six ghosts");return 1;
    }
    if(c->grid.cell_count>std::numeric_limits<std::size_t>::max()/(12*sizeof(double))) {
      set_error("mapped viscous allocation overflow");return 1;
    }
    if(!c->mapped_viscous_flux && !check_cuda(cudaMalloc(reinterpret_cast<void**>(&c->mapped_viscous_flux),
        12*c->grid.cell_count*sizeof(double)),"allocate mapped viscous flux")) return 1;
  }
  if(n!=expected[axis] || c->axis_storage[axis]) {
    set_error("axis size mismatch or geometry already uploaded"); return 1;
  }
  const std::size_t count=static_cast<std::size_t>(n)+2*c->grid.nghost;
  const std::size_t faces=60*(static_cast<std::size_t>(n)+1);
  if(count>(std::numeric_limits<std::size_t>::max()/sizeof(double)-faces)/3) {
    set_error("axis allocation overflow"); return 1;
  }
  for(std::size_t i=0;i<count;++i) {
    if(!std::isfinite(centers[i]) || !std::isfinite(widths[i]) || widths[i]<=0 ||
        (i && centers[i]<=centers[i-1])) {
      set_error("invalid axis coordinates/widths"); return 1;
    }
  }
  for(std::size_t i=0;i<faces;++i) if(!std::isfinite(coefficients[i])) {
    set_error("nonfinite axis reconstruction coefficients"); return 1;
  }
  std::vector<double> metric(widths,widths+count);
  for(int i=3;i<static_cast<int>(count)-3;++i) {
    metric[i]=.75*(centers[i+1]-centers[i-1])-.15*(centers[i+2]-centers[i-2])
        +(centers[i+3]-centers[i-3])/60.0;
    if(mapped_norm && (!std::isfinite(metric[i]) || metric[i]<=0)) {
      set_error("nonpositive KEEP6 mapping metric");return 1;
    }
  }
  if(!check_cuda(cudaSetDevice(c->device),"select axis upload device")) return 1;
  double* storage=nullptr;
  if(!check_cuda(cudaMalloc(reinterpret_cast<void**>(&storage),(3*count+faces)*sizeof(double)),
      "allocate resident axis geometry")) return 1;
  if(!check_cuda(cudaMemcpy(storage,centers,count*sizeof(double),cudaMemcpyHostToDevice),"upload centers") ||
     !check_cuda(cudaMemcpy(storage+count,widths,count*sizeof(double),cudaMemcpyHostToDevice),"upload widths") ||
     !check_cuda(cudaMemcpy(storage+2*count,metric.data(),count*sizeof(double),cudaMemcpyHostToDevice),"upload KEEP6 metric") ||
     !check_cuda(cudaMemcpy(storage+3*count,coefficients,faces*sizeof(double),cudaMemcpyHostToDevice),"upload WENO geometry")) {
    cudaFree(storage);return 1;
  }
  c->axis_storage[axis]=storage;
  c->grid.axis_center[axis]=storage;c->grid.axis_width[axis]=storage+count;
  c->grid.axis_keep6_metric[axis]=storage+2*count;
  c->grid.axis_domain_length[axis]=domain_length;
  c->grid.axis_weno[axis]=storage+3*count;
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_configure_nrbc_y(
    void* handle, const double* rates, const double* distances) {
  auto* context = static_cast<NseCudaContext*>(handle);
  if (!context || !rates || !distances || context->grid.ny < 2
      || context->boundary.type[boundary_face_y_min] != boundary_non_reflecting
      || context->boundary.type[boundary_face_y_max] != boundary_non_reflecting) {
    set_error("Delgado-Dejoan requires two non-reflecting y faces and at least two local y cells");
    return 1;
  }
  for (int side = 0; side < 2; ++side) {
    if (!std::isfinite(rates[side]) || rates[side] <= 0.0
        || !std::isfinite(distances[side]) || distances[side] <= 0.0) {
      set_error("invalid Delgado-Dejoan relaxation rate or y-center spacing");
      return 1;
    }
  }
  auto& boundary = context->boundary;
  boundary.delgado_dejoan_y = true;
  std::copy_n(rates, 2, boundary.nrbc_y_rate);
  std::copy_n(distances, 2, boundary.nrbc_y_distance);
  // Both end rates are global, including on ranks without a physical y face.
  context->nrbc_dt_limit = 2.0 * context->cfl / std::max(rates[0], rates[1]);
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_configure_transport(void* handle, int variable, double tref, double s) {
  auto* c=static_cast<NseCudaContext*>(handle);
  if(!c || (variable!=0 && variable!=1) || !std::isfinite(tref) || tref<=0 ||
      !std::isfinite(s) || s<0) {
    set_error("invalid viscosity model or reference temperature"); return 1;
  }
  c->grid.variable_viscosity=variable!=0;
  c->grid.viscosity_temperature_ref=tref;
  c->grid.sutherland_ratio=s;
  c->grid.transport_gamma=c->gamma;
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_configure_fh(void* handle, double beta, int seed, int step, const int* modes) {
  auto* c=static_cast<NseCudaContext*>(handle);
  if(!c || !std::isfinite(beta) || beta<0 || seed<0 || step<0 || c->fh_enabled ||
      !c->viscous_enabled) {
    set_error("invalid LLNS CUDA configuration"); return 1;
  }
  if(!modes) { set_error("Missing LLNS boundary models"); return 1; }
  for(int face=0;face<boundary_face_count;++face) {
    if((c->boundary.type[face]!=boundary_periodic && c->boundary.type[face]!=boundary_non_reflecting) ||
       modes[face]<0 || modes[face]>1 || (c->boundary.type[face]==boundary_periodic && modes[face]!=0)) {
      set_error("LLNS requires periodic/non-reflecting faces and valid reservoir modes"); return 1;
    }
    c->fh_boundary_model[face]=modes[face];
  }
  if(c->grid.cell_count>std::numeric_limits<std::size_t>::max()/(12*sizeof(double))) {
    set_error("LLNS allocation size overflow"); return 1;
  }
  if(!check_cuda(cudaMalloc(reinterpret_cast<void**>(&c->fh_flux),12*c->grid.cell_count*sizeof(double)),"allocate LLNS flux") ||
      (beta>0 && !check_cuda(cudaMalloc(reinterpret_cast<void**>(&c->fh_noise),c->state_bytes),
                             "allocate LLNS increment"))) return 1;
  c->fh_beta=beta; c->fh_seed=seed; c->fh_step=step; c->fh_enabled=true;
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_begin_ssprk3(void* handle, double dt) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr) {
    set_error("invalid CUDA context");
    return 1;
  }
  if (!std::isfinite(dt) || dt <= 0.0) {
    set_error("SSPRK3 time step must be positive and finite");
    return 1;
  }
  if (dt > context->nrbc_dt_limit) {
    set_error("dt exceeds incoming acoustic relaxation bound");
    return 1;
  }
  if(context->fh_enabled) {
    double limit=0;
    if(nse_cuda_compute_dt(handle,&limit)!=0) return 1;
    if(dt>limit || context->fh_step==std::numeric_limits<int>::max()) {
      set_error("LLNS dt exceeds stability bound or step counter exhausted"); return 1;
    }
    context->fh_begin_step=context->fh_step;
  }
  return check_cuda(
      cudaMemcpy(context->q0, context->q, context->state_bytes,
                 cudaMemcpyDeviceToDevice),
      "copy Q to Q0") && validate_state(context, 0) ? 0 : 1;
}

NSE_CUDA_EXPORT int nse_cuda_advance_ssprk3_stage(
    void* handle, double dt, int stage) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr || !std::isfinite(dt) || dt <= 0.0
      || stage < 1 || stage > 3) {
    set_error("invalid CUDA SSPRK3 stage request");
    return 1;
  }
  // Called after the MPI halo exchange (or local periodic fill). Capture the
  // beginning-of-step Ito increment before any RK update; keep it on device.
  if(context->fh_noise && stage==1 && !launch_fh(context,true,dt)) return 1;
  if (!launch_rhs(context)) return 1;
  if (context->jet_sponge) {
    jet_sponge_kernel<<<block_count(context->physical_count),256>>>(
        context->q,context->rhs,context->grid,context->jet_sponge,dt,context->physical_count);
    if (!check_cuda(cudaGetLastError(),"temporal jet sponge")) return 1;
  }
  const int budget_status = check_euler_budget(context, dt);
  if (budget_status != 0) return budget_status;
  if (!launch_stage(context, dt, stage)) return 1;
  if(context->fh_enabled && stage==3) {
    // The matched deterministic control retains FH transport and its dt bound.
    if(context->fh_noise) {
      fh_kick_kernel<<<block_count(context->physical_count),256>>>(context->q,context->fh_noise,context->grid,dt);
      if(!check_cuda(cudaGetLastError(),"LLNS Ito kick") || !validate_state(context,4)) return 1;
    }
    ++context->fh_step;
  }
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_configure_jet_sponge(void* handle, const double* weights) {
  auto* c = static_cast<NseCudaContext*>(handle);
  if (!c || !weights || c->jet_sponge) { set_error("invalid jet sponge setup"); return 1; }
  const auto bytes = 2*sizeof(double)*c->grid.ny;
  if (!check_cuda(cudaSetDevice(c->device), "select jet device") ||
      !check_cuda(cudaMalloc(reinterpret_cast<void**>(&c->jet_sponge),bytes), "allocate jet sponge") ||
      !check_cuda(cudaMemcpy(c->jet_sponge,weights,bytes,cudaMemcpyHostToDevice), "upload jet sponge")) return 1;
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_advance_ssprk3(void* handle, double dt) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr) {
    set_error("invalid CUDA context");
    return 1;
  }
  if (nse_cuda_begin_ssprk3(handle, dt) != 0) {
    return 1;
  }

  for (int stage = 1; stage <= 3; ++stage) {
    if (!launch_boundary(context)) return 1;
    const int status = nse_cuda_advance_ssprk3_stage(handle, dt, stage);
    if (status != 0) {
      // A fatal CUDA error may poison the context. Do not hide its cause
      // behind a second error from an attempted rollback.
      if (status != 2) return status;
      const std::string reason = last_error;
      if (!check_cuda(cudaMemcpy(context->q, context->q0, context->state_bytes,
              cudaMemcpyDeviceToDevice), "restore rejected fixed step")) {
        set_error(reason + "; rollback also failed: " + last_error);
        return 1;
      }
      set_error(reason);
      return status;
    }
  }
  return 0;
}

NSE_CUDA_EXPORT int nse_cuda_restore_ssprk3(void* handle) {
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr) { set_error("invalid CUDA context"); return 1; }
  if(context->fh_enabled) context->fh_step=context->fh_begin_step;
  return check_cuda(cudaMemcpy(context->q, context->q0, context->state_bytes,
      cudaMemcpyDeviceToDevice), "restore rejected SSPRK3 step") ? 0 : 1;
}

NSE_CUDA_EXPORT int nse_cuda_advance_adaptive(void* handle, double* dt) {
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr || dt == nullptr) { set_error("invalid adaptive step request"); return 1; }
  if (context->distributed_y || context->distributed_z) {
    set_error("distributed retry must be coordinated by the MPI driver"); return 1;
  }
  if (nse_cuda_begin_ssprk3(handle, *dt) != 0) return 1;
  const double requested_dt = *dt;
  for (int retry = 0; retry <= 20; ++retry) {
    int status = 0;
    for (int stage = 1; stage <= 3; ++stage) {
      if (!launch_boundary(context)) return 1;
      status = nse_cuda_advance_ssprk3_stage(handle, *dt, stage);
      if (status != 0) break;
    }
    if (status == 0) {
      if (retry > 0) std::printf("# positivity_retry count=%d requested_dt=%.9g accepted_dt=%.9g\n",
          retry, requested_dt, *dt);
      return 0;
    }
    if (status != 2) return status;
    const std::string reason = last_error;
    if (nse_cuda_restore_ssprk3(handle) != 0) {
      set_error(reason + "; rollback also failed: " + last_error);
      return 1;
    }
    // dt may vary between steps, but LLNS must not reject noise by its outcome.
    if (context->fh_enabled) { set_error(reason); return status; }
    if (retry == 20) break;
    *dt *= 0.5;
  }
  set_error("positivity retry exhausted (20 halvings); review forcing/resolution; original state restored");
  return 1;
}

NSE_CUDA_EXPORT int nse_cuda_synchronize(void* handle) {
  last_error.clear();
  auto* context = static_cast<NseCudaContext*>(handle);
  if (context == nullptr) {
    set_error("invalid CUDA context");
    return 1;
  }
  return check_cuda(cudaDeviceSynchronize(), "synchronize CUDA device") ? 0 : 1;
}

NSE_CUDA_EXPORT void nse_cuda_destroy(void* handle) {
  release_context(static_cast<NseCudaContext*>(handle));
}

NSE_CUDA_EXPORT void nse_cuda_get_last_error(
    char* buffer, int buffer_size) {
  if (buffer == nullptr || buffer_size <= 0) {
    return;
  }
  const std::size_t count = std::min(
      last_error.size(), static_cast<std::size_t>(buffer_size - 1));
  std::memcpy(buffer, last_error.data(), count);
  buffer[count] = '\0';
}
