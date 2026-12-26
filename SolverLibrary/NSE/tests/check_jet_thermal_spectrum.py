"""Measure thermal structure factors at jet-core scales, with or without mean advection.

Run with a single-rank CPU or CUDA solver. No synthetic forcing, no WENO and no
filtering. This is a periodic local-equilibrium test, not a jet DNS.
"""
import argparse
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from check_nonuniform_restart import assemble


def jet_scales(mach):
    gamma, gas, temperature = 1.4, 287., 300.
    rho = 101300. / (gas * temperature)
    mu = 1.724e-5 * (temperature / 273.)**1.5 * (273. + 110.4)/(temperature + 110.4)
    h = 14000. * mu / (rho * mach * math.sqrt(gamma * gas * temperature))
    return 1. / (gamma * mach**2), 1.380649e-23 / (rho * gas * h**3)


def run(executable, folder, mach, speed, refinement):
    folder.mkdir()
    theta, beta = jet_scales(mach)
    # A periodic 12^3 patch with the DNS core spacing. Use the same mapped
    # transport path (zero stretching) as at the jet center.
    dx = 12. / 2200.
    dt = 0.1 * dx / (3 * (1 + 1/mach)) / refinement
    stride = 200 * refinement
    template = f"""&simulation
 equation='NSE', initial_condition='uniform_flow'
 nx=12,ny=12,nz=12,nghost=6
 grid_mapping='atanh',grid_stretch=0,0,0
 x_max={12*dx}, y_max={12*dx}, z_max={12*dx}
 cfl=0.15, dt={dt}, t_max=100, nsteps={24*stride}, use_fixed_dt=.true.
 output_dir='out',output_format='slf',output_frequency={stride}
 write_initial=.false.,write_meta=.true.
/
&nse
 nv=5, gamma=1.4, mach={mach}, reynolds=14000, prandtl=0.71
 uniform_state=1,{speed},0,0,{theta}
 convective_scheme='keep6',viscous_scheme='central6',time_integrator='ssprk3'
 viscosity_model='sutherland', viscosity_temperature_ref={theta}, sutherland_ratio={110.4/300}
 boundary_condition='periodic'
 fh_enabled=.true.,fh_boltzmann_number={beta},fh_seed=13579
/
"""
    (folder/'input.dat').write_text(template, encoding='ascii')
    with (folder/'run.log').open('w') as log:
        subprocess.run([str(executable), 'input.dat'], cwd=folder, stdout=log,
                       stderr=subprocess.STDOUT, check=True,
                       env=dict(os.environ, OMP_NUM_THREADS='2'))
    # Compare the same resolved physical band in both runs. Exclude k=0,
    # late-equilibrating long waves and the collocated Nyquist null modes.
    k = np.fft.fftfreq(12) * 12
    magnitude = np.sqrt(sum(a*a for a in np.meshgrid(k, k, k, indexing='ij')))
    band = (magnitude >= 3) & (magnitude < 6)
    target = beta / dx**3 * np.array([1., theta, theta, theta, 0.4*theta**2])
    measurements = []
    for step in range(12*stride, 24*stride+1, stride):
        q, _ = assemble(folder/'out', step)
        rho = q[..., 0]
        u = q[..., 1:4] / rho[..., None]
        temperature = 0.4 * (q[..., 4]/rho - 0.5 * np.sum(u*u, axis=3))
        fluct = np.stack([rho-1, u[..., 0]-speed, u[..., 1], u[..., 2], temperature-theta], axis=-1)
        spectrum = np.fft.fftn(fluct, axes=(0, 1, 2), norm='ortho')
        measurements.append(np.mean(np.abs(spectrum[band])**2, axis=0) / target)
    ratios = np.mean(measurements, axis=0)
    print(f'Mj={mach} U={speed} dt={dt:.5g} S/S_eq [rho,u,v,w,T] {ratios}', flush=True)
    return ratios


def check_hybrid_restart(executable, folder, refinement):
    """Measure switching effects with a common thermal realization, after burn-in."""
    stride = 200 * refinement
    start, end = 23 * stride, 24 * stride
    checkpoint = folder/'out'/f'field_{start:06d}_rank00000.slf'
    text = (folder/'input.dat').read_text(encoding='ascii')
    text = text.replace('&simulation', f"&simulation\n restart_file='{checkpoint.as_posix()}'")
    text = text.replace("convective_scheme='keep6'", "convective_scheme='hybrid'")
    path = folder/'hybrid'
    path.mkdir()
    (path/'input.dat').write_text(text, encoding='ascii')
    with (path/'run.log').open('w') as log:
        subprocess.run([str(executable), 'input.dat'], cwd=path, stdout=log,
                       stderr=subprocess.STDOUT, check=True, env=dict(os.environ, OMP_NUM_THREADS='2'))
    ref, t = assemble(folder/'out', end)
    q, t2 = assemble(path/'out', end)
    assert t == t2
    # A pure equilibrium realization at the paper scale should not activate
    # either WENO sensor. The two KEEP6 implementations differ by roundoff.
    diff = np.abs(q - ref).max()
    print(f'Max |hybrid - KEEP6| after {stride} thermal steps: {diff:.5g}', flush=True)
    np.testing.assert_allclose(q, ref, rtol=0., atol=1.e-11)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solver', type=Path)
    parser.add_argument('--mach', type=float, choices=(0.6, 1.6, 2.6), default=1.6)
    parser.add_argument('--work-dir', type=Path)
    parser.add_argument('--refine', action='store_true', help='Also halve dt at fixed sampling times')
    parser.add_argument('--verify-hybrid', action='store_true', help='Replay the final interval with WENO sensors')
    args = parser.parse_args()
    root = Path(tempfile.mkdtemp(dir=args.work_dir, prefix='jet-thermal-')).resolve()
    print('Artifacts:', root, flush=True)
    for r in ([1, 2] if args.refine else [1]):
        for speed in (0., 1.):
            folder = root/f'u{speed:g}-r{r}'
            ratios = run(args.solver.resolve(), folder, args.mach, speed, r)
            if args.verify_hybrid:
                check_hybrid_restart(args.solver.resolve(), folder, r)
            # A regression guard for material attenuation, not a confidence interval.
            np.testing.assert_allclose(ratios, np.ones(5), rtol=0.1, atol=0.)


if __name__ == '__main__':
    main()
