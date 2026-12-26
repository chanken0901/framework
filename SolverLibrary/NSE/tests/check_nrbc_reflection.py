"""Measure normal-incidence acoustic reflection at both open y faces.

Two Gaussian pulses leave the middle of their respective half-domains.
Compare spatial peaks in the same interior strip before and after impact.
R = peak |Ain| / peak |Aout| measures reflected amplitude including transport
at the boundary. Test both central6 and the jet's deterministic FH transport.
With --mapped also compare both formulations on a y-stretched atanh grid
with deterministic FH and thermal reservoirs.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from nse_prepare_imported_turbulence import REQUIRED_FIELDS, validate_parameters, write_global_slf
from slf_to_paraview_merged_cropghost import mapped_axis_data, read_slf


GAMMA = 1.4
RHO = 1.0
PRESSURE = 1 / GAMMA
SOUND = np.sqrt(GAMMA * PRESSURE / RHO)
IMPEDANCE = RHO * SOUND
AMPLITUDE = 1.e-5
NX, NY, NZ = 4, 192, 4
MAPPED_NXZ = 6  # Mapped KEEP6 with central6 requires six ghost cells.
DY = 1 / 128
DT = 0.25 * DY / SOUND
SIGMA = 6 * DY
DISTANCE = NY * DY / 4
SAMPLE = round(DISTANCE / (2 * SOUND * DT))
LEGACY = "characteristic_relaxation"
DELGADO = "delgado_dejoan_2008"


def pulse(y):
    lower = AMPLITUDE * np.exp(-0.5 * ((y + DISTANCE) / SIGMA)**2)
    upper = AMPLITUDE * np.exp(-0.5 * ((y - DISTANCE) / SIGMA)**2)
    # Linear acoustics: p' = c^2 rho' = Z u_n' for each outgoing pulse.
    pressure = PRESSURE + lower + upper
    rho = RHO + (lower + upper) / SOUND**2
    v = (upper - lower) / IMPEDANCE
    q = np.zeros((1, NY, 1, 5))
    q[..., 0] = rho[:, None]
    q[..., 2] = (rho * v)[:, None]
    q[..., 4] = (pressure / (GAMMA - 1) + 0.5 * rho * v**2)[:, None]
    return q


def make_restart(path):
    y = (np.arange(NY) + 0.5 - NY / 2) * DY
    q = np.broadcast_to(pulse(y), (NX, NY, NZ, 5))
    write_global_slf(path, q, list(REQUIRED_FIELDS), 0, 0., (0., -2 * DISTANCE, 0.),
                     (1 / NX, DY, 1 / NZ))
    with path.open("ab") as stream:
        stream.write(validate_parameters((GAMMA, 14000., 0.71, RHO, 1.), "central6"))


def solver_input(formulation, fh, mapped=False, initial=False):
    reservoir = int(fh)
    nx, nz = (MAPPED_NXZ, MAPPED_NXZ) if mapped else (NX, NZ)
    grid = "grid_mapping='atanh', grid_stretch=0,1,0" if mapped else "grid_mapping='uniform'"
    restart = "" if initial else "restart_file='../pulse.slf'"
    return f"""&simulation
 equation='NSE', initial_condition='uniform_flow', {restart}
 nx={nx}, ny={NY}, nz={nz}, nghost={6 if mapped else 3}, {grid}
 x_min=0, x_max=1, y_min={-2 * DISTANCE}, y_max={2 * DISTANCE}, z_min=0, z_max=1
 dt={DT}, use_fixed_dt=.true., nsteps={1 if initial else 3 * SAMPLE}, t_max={3 * SAMPLE * DT}
 output_frequency={SAMPLE}, output_dir='out', output_format='slf', write_initial={'.true.' if initial else '.false.'}
/
&nse
 nv=5, gamma={GAMMA}, rho0={RHO}, mach=1, reynolds=14000, prandtl=0.71
 uniform_state={RHO},0,0,0,{PRESSURE}
 convective_scheme='keep6', viscous_scheme='central6', time_integrator='ssprk3'
 jet_sponge_width=0, jet_sponge_strength=0
 boundary_x_min='periodic', boundary_x_max='periodic'
 boundary_y_min='non_reflecting', boundary_y_max='non_reflecting'
 boundary_z_min='periodic', boundary_z_max='periodic'
 boundary_y_min_reference_rho={RHO}, boundary_y_min_reference_p={PRESSURE}
 boundary_y_max_reference_rho={RHO}, boundary_y_max_reference_p={PRESSURE}
 boundary_y_min_reference_u=0, boundary_y_min_reference_v=0, boundary_y_min_reference_w=0
 boundary_y_max_reference_u=0, boundary_y_max_reference_v=0, boundary_y_max_reference_w=0
 boundary_nrbc_formulation='{formulation}', boundary_nrbc_delta_r=0.4
 fh_enabled={'.true.' if fh else '.false.'}, fh_boltzmann_number=0
 fh_boundary_model=0,0,{reservoir},{reservoir},0,0
/
"""


def run(cpu, folder, text):
    folder.mkdir()
    (folder / "input.dat").write_text(text, encoding="ascii")
    with (folder / "run.log").open("w") as log:
        subprocess.run([str(cpu), "input.dat"], cwd=folder, env=dict(os.environ, OMP_NUM_THREADS="2"),
                       stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)


def make_mapped_restart(cpu, root):
    folder = root / "initial"
    run(cpu, folder, solver_input(DELGADO, True, mapped=True, initial=True))
    source = folder / "out" / "field_000000_rank00000.slf"
    snapshot = read_slf(source, allow_nonuniform=True, mmap=True)
    if snapshot.grid_header is None or snapshot.grid_header[11:15] != (2, 1, 0, 1):
        raise AssertionError("Expected an atanh grid, periodic only in x and z")
    np.testing.assert_array_equal(snapshot.grid_values[12:15], [0, 1, 0])
    edges, _, _ = mapped_axis_data(snapshot)
    y = (edges[1][:-1] + edges[1][1:]) / 2
    # Preserve the solver's grid and transport metadata and ghost cells.
    path = shutil.copyfile(source, root / "pulse.slf")
    data = np.memmap(path, dtype=snapshot.data.dtype, mode="r+", offset=snapshot.data.offset,
                     shape=snapshot.shape, order="F")
    g = int(snapshot.meta[5])
    data[g:g+MAPPED_NXZ, g:g+NY, g:g+MAPPED_NXZ] = pulse(y)
    data.flush()


def characteristics(folder, step, mapped):
    snapshot = read_slf(folder / "out" / f"field_{step:06d}_rank00000.slf", allow_nonuniform=mapped)
    np.testing.assert_allclose(snapshot.time, step * DT, atol=1.e-13, rtol=0)
    g = int(snapshot.meta[5])
    nx, nz = (MAPPED_NXZ, MAPPED_NXZ) if mapped else (NX, NZ)
    q = snapshot.data[g:g+nx, g:g+NY, g:g+nz]
    if not np.isfinite(q).all():
        raise AssertionError(f"Nonfinite field at step {step}")
    rho = q[..., 0]
    p = (GAMMA - 1) * (q[..., 4] - 0.5 * np.sum(q[..., 1:4]**2, axis=-1) / rho)
    un = q[..., 2] / rho
    un[:, :NY//2] *= -1  # outward normal points along -y at the lower face
    acoustic = (p - PRESSURE) / IMPEDANCE
    return (acoustic + un) / 2, (acoustic - un) / 2


def measure(cpu, root, formulation, fh, mapped):
    transport = "fh_reservoir" if fh else "central6"
    folder = root / f"{formulation}-{transport}"
    run(cpu, folder, solver_input(formulation, fh, mapped))

    # Sample half a travel time before impact, at impact and half a travel
    # time afterwards. The physical travel distance is the same on both grids.
    outgoing, initial_incoming = characteristics(folder, SAMPLE, mapped)
    at_impact, _ = characteristics(folder, 2 * SAMPLE, mapped)
    _, incoming = characteristics(folder, 3 * SAMPLE, mapped)
    ratios = []
    # Exclude the outermost three cells touched by ghost values in KEEP6.
    for face, wall, strip in [("y_min", 0, slice(3, NY//4)), ("y_max", -1, slice(-NY//4, -3))]:
        label = f"{transport} {formulation} {face}"
        if mapped:
            label = "atanh_y " + label
        incident = np.max(np.abs(outgoing[:, strip]))
        reflected = np.max(np.abs(incoming[:, strip]))
        np.testing.assert_allclose(incident, AMPLITUDE / IMPEDANCE, rtol=0.02, atol=0, err_msg=label)
        np.testing.assert_allclose(at_impact[:, wall], incident, rtol=0.1, atol=0, err_msg=label)
        if np.max(np.abs(initial_incoming[:, strip])) > 0.005 * incident:
            raise AssertionError(f"{label} pulse is not one-way before impact")
        ratio = reflected / incident
        print(f"{label} Aout={incident:.8g} Ain={reflected:.8g} R={ratio:.8g}", flush=True)
        ratios.append(ratio)
    return np.array(ratios)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", type=Path, required=True, help="Single-rank CPU or CUDA solver")
    parser.add_argument("--work-dir", type=Path)
    parser.add_argument("--mapped", action="store_true", help="Also test atanh y with FH reservoirs")
    args = parser.parse_args()
    root = Path(tempfile.mkdtemp(prefix="nrbc-reflection-", dir=args.work_dir)).resolve()
    print("Artifacts:", root, flush=True)
    make_restart(root / "pulse.slf")
    cpu = args.cpu.resolve()
    cases = [(root, False, False), (root, True, False)]
    if args.mapped:
        mapped_root = root / "atanh_y"
        mapped_root.mkdir()
        make_mapped_restart(cpu, mapped_root)
        cases.append((mapped_root, True, True))
    for directory, fh, mapped in cases:
        legacy = measure(cpu, directory, LEGACY, fh, mapped)
        ratios = measure(cpu, directory, DELGADO, fh, mapped)
        case = f"{DELGADO} FH={fh} mapped={mapped}"
        # These bounds apply to this pulse and discretization only.
        if not np.all(ratios < 0.005):
            raise AssertionError(f"{case} expected R < 0.005, got {ratios}")
        if np.any(np.isclose(ratios, legacy, rtol=1.e-6, atol=1.e-9)):
            raise AssertionError(f"{case} indistinguishable from {LEGACY}: {ratios}")


if __name__ == "__main__":
    main()
