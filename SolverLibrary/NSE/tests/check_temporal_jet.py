"""Short temporal-jet regression, using identical transport in both cases.

The CPU executable is the single-rank reference. Add optional backend paths
to compare identical cases and continue each run from its CPU midpoint.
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
from slf_to_paraview_merged_cropghost import merge_mapped, mapped_axis_data
from check_jet_thermal_spectrum import jet_scales


def jet_input(mach, noise, nrbc=False):
    p, beta = jet_scales(mach)
    boundary = ("boundary_nrbc_formulation='delgado_dejoan_2008',boundary_nrbc_delta_r=0.4"
                "\n fh_boundary_model=0,0,1,1,0,0" if nrbc else "")
    return f"""&simulation
 equation='NSE', initial_condition='temporal_planar_jet'
 nx=32,ny=96,nz=24,nghost=6
 grid_mapping='atanh',grid_stretch=0,4,0
 x_min=-6,x_max=6,y_min=-15,y_max=15,z_min=-3,z_max=3
 cfl=0.1, t_max=1, nsteps=4, use_fixed_dt=.false.
 output_dir='out',output_format='slf',output_frequency=1
 write_initial=.true.,write_meta=.true.
/
&nse
 nv=5, gamma=1.4, rho0=1, mach={mach}, reynolds=14000, prandtl=0.71
 jet_theta=0.03, jet_rms=0.02, jet_length=0.2, jet_seed=24680
 jet_sponge_width={0 if nrbc else 8}, jet_sponge_strength={0 if nrbc else 0.2}
 {boundary}
 convective_scheme='keep6',viscous_scheme='central6',time_integrator='ssprk3'
 viscosity_model='sutherland',viscosity_temperature_ref={p},sutherland_ratio={110.4/300}
 boundary_x_min='periodic', boundary_x_max='periodic'
 boundary_y_min='non_reflecting', boundary_y_max='non_reflecting'
 boundary_z_min='periodic', boundary_z_max='periodic'
 boundary_y_min_reference_rho=1, boundary_y_min_reference_p={p}
 boundary_y_max_reference_rho=1, boundary_y_max_reference_p={p}
 boundary_y_min_reference_u=0,boundary_y_min_reference_v=0,boundary_y_min_reference_w=0
 boundary_y_max_reference_u=0,boundary_y_max_reference_v=0,boundary_y_max_reference_w=0
 fh_enabled=.true.,fh_boltzmann_number={beta if noise else 0.0},fh_seed=13579
/
"""


def run(folder, command, text):
    folder.mkdir()
    (folder/'input.dat').write_text(text, encoding='ascii')
    with (folder/'run.log').open('w') as log:
        subprocess.run(command+['input.dat'], cwd=folder, stdout=log, stderr=subprocess.STDOUT,
                       env=dict(os.environ, OMP_NUM_THREADS='2', NSE_CUDA_DEVICE_POLICY='fixed'),
                       check=True, timeout=120)
    header, q = merge_mapped(sorted((folder/'out').glob('field_000004*.slf')))
    assert header.grid_header[11] == 2 and header.time > 0
    assert np.all(q[..., 0] > 0)
    assert np.all(q[..., 4] - np.sum(q[..., 1:4]**2, axis=-1)/(2*q[..., 0]) > 0)
    return q, header.time


def verify_first_kick(root, mach):
    """Compare a one-step paired difference to stochastic stress variances.

    For constant initial pressure the temperature profile is a function of y
    only. Each diagonal stress has variance 4/3 times a shear component's.
    """
    def read(label, step):
        return merge_mapped(sorted((root/f'{label}-cpu/out').glob(f'field_{step:06d}*.slf')))
    first, q = read('off', 0)
    off, base = read('off', 1)
    on, sample = read('on', 1)
    assert on.time == off.time
    np.testing.assert_array_equal(sample[..., 0], base[..., 0])
    edge, _, metric = mapped_axis_data(first)
    x, y, z = np.ix_(*metric)
    y_mid = (edge[1][:-1]+edge[1][1:])/2
    theta_a, beta = jet_scales(mach)
    theta = theta_a / q[..., 0]
    ratio = theta/theta_a
    mu = ratio**1.5 * (1 + 110.4/300) / (ratio + 110.4/300) / 14000.
    a2 = 2 * beta * mu * theta * on.time / (x*y*z)
    # Independent counter for each anchor. Sum the two adjacent flux
    # variances per direction, with the divergence weight of the target.
    directional = [(a2 + np.roll(a2, 1, axis=d))/h**2 for d, h in enumerate((x, y, z))]
    expected = sum(directional)[..., None] + np.stack(directional, axis=-1)/3
    increment = (sample-base)[..., 1:4]
    core = np.abs(y_mid) < 1.
    ratios = np.mean((increment**2/expected)[:, core], axis=(0, 1, 2))
    print('First-step momentum variance/theory in |y|<1:', ratios, flush=True)
    np.testing.assert_allclose(ratios, np.ones(3), atol=0, rtol=0.06)

    # Energy contains the heat flux and stochastic work on each face. After
    # removing u.cell dot delta(momentum), half-neighbor velocity differences
    # still multiply the shared stress tensor at each outgoing anchor.
    velocity = q[..., 1:4]/q[..., 0, None]
    internal = sample[..., 4]-base[..., 4]-np.sum(velocity*increment, axis=-1)
    heat2 = a2 * theta * (1.4 / (0.4*0.71))
    total = np.zeros_like(theta)
    outgoing = []
    for d, h in enumerate((x, y, z)):
        total += (heat2 + np.roll(heat2, 1, axis=d))/h**2
        incoming = (np.roll(velocity, 1, axis=d)-velocity)/(2*h[..., None])
        total += np.roll(a2, 1, axis=d)*(np.sum(incoming**2, axis=-1) + incoming[..., d]**2/3)
        outgoing.append((np.roll(velocity, -1, axis=d)-velocity)/(2*h[..., None]))
    a = np.stack(outgoing, axis=-1)
    total += a2 * (np.sum(a*(a + a.swapaxes(-2, -1)), axis=(-1, -2))
                   - (2/3)*np.trace(a, axis1=-2, axis2=-1)**2)
    ratio = np.mean((internal**2/total)[:, core])
    print('First-step internal energy (linearized) variance/theory:', ratio, flush=True)
    np.testing.assert_allclose(ratio, 1., atol=0, rtol=0.06)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for backend in ['cpu', 'cuda', 'mpi', 'mpi-cuda']:
        parser.add_argument('--'+backend, type=Path, required=backend=='cpu')
    parser.add_argument('--mpiexec', default=shutil.which('mpiexec'))
    parser.add_argument('--work-dir', type=Path)
    parser.add_argument('--mach', type=float, default=1.6)
    parser.add_argument('--hybrid', action='store_true', help='Test KEEP6 with WENO5Z-Roe switching')
    parser.add_argument('--nrbc', action='store_true', help='Use 2008 y boundaries and no sponge')
    args = parser.parse_args()
    root = Path(tempfile.mkdtemp(dir=args.work_dir, prefix='jet-compare-')).resolve()
    print('Artifacts:', root, flush=True)
    commands = {'cpu': [str(args.cpu.resolve())]}
    if args.cuda:
        commands['cuda'] = [str(args.cuda.resolve())]
    for name, path in [('mpi', args.mpi), ('mpi_cuda', args.mpi_cuda)]:
        if path:
            if not args.mpiexec:
                parser.error('MPI comparison requires mpiexec')
            commands[name] = [args.mpiexec, '-n', '4', str(path.resolve())]
    pairs = []
    for noise in [False, True]:
        text = jet_input(args.mach, noise, args.nrbc)
        if args.hybrid:
            text = text.replace("convective_scheme='keep6'", "convective_scheme='hybrid'")
        label = 'on' if noise else 'off'
        for backend, command in commands.items():
            output = root / f'{label}-{backend}'
            q, time = run(output, command, text)
            if backend == 'cpu':
                ref, tref = q, time
                checkpoint = (output/'out/field_000002_rank00000.slf').as_posix()
                _, initial = merge_mapped(sorted((output/'out').glob('field_000000*.slf')))
                pairs.append((initial, q))
            np.testing.assert_allclose(q, ref, atol=3e-11, rtol=1e-11)
            np.testing.assert_allclose(time, tref, atol=1e-13, rtol=1e-12)
            restart = text.replace('&simulation', f"&simulation\n restart_file='{checkpoint}'")
            continued, end = run(root/f'{label}-{backend}-restart', command, restart)
            np.testing.assert_allclose(continued, ref, atol=3e-11, rtol=1e-11)
            np.testing.assert_allclose(end, tref, atol=1e-13, rtol=1e-12)
            print('PASS', label, backend, 'and restart', flush=True)
    verify_first_kick(root, args.mach)
    np.testing.assert_array_equal(pairs[0][0], pairs[1][0])
    assert np.max(np.abs(pairs[0][1] - pairs[1][1])) > 1e-12


if __name__ == '__main__':
    main()
