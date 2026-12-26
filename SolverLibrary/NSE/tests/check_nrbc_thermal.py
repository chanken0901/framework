"""Measure thermal acoustic fluctuations in an open, initially quiescent patch.

Use the temporal-jet reference scales with a uniform mesh and no sponge.
The ratios are diagnostics for calibrating delta_r on the collocated grid.
The reported mass statistic is sensitive to the length of the time series.
"""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from check_jet_thermal_spectrum import jet_scales
from slf_to_paraview_merged_cropghost import read_slf


def measure(solver, root, delta_r, samples, seed):
    mach = 1.6
    theta, beta = jet_scales(mach)
    gamma, rho_e = 1.4, 1.
    c = np.sqrt(gamma * theta)
    dx = 12. / 2200
    nx, ny, nz = 12, 16, 12
    dt, stride = 0.05 * dx / c, 100
    # One sample every five acoustic cell crossing times. Allow at least
    # ten nominal incoming relaxation times for the initial transient.
    k = (4 / 3) / (14000. * (delta_r * dx)**2)
    burn = max(24, int(np.ceil(20 / (k * dt * stride))))
    steps = (burn + samples) * stride
    text = f"""&simulation
 equation='NSE', initial_condition='uniform_flow'
 nx={nx},ny={ny},nz={nz},nghost=3
 x_max={nx*dx},y_max={ny*dx},z_max={nz*dx}
 cfl=0.2,dt={dt},nsteps={steps},t_max={2*steps*dt},use_fixed_dt=.true.
 output_dir='out',output_format='slf',output_frequency={stride}
 write_initial=.false.,write_meta=.true.
/
&nse
 nv=5,gamma={gamma},mach={mach},reynolds=14000,prandtl=0.71
 uniform_state=1,0,0,0,{theta}
 convective_scheme='keep6',viscous_scheme='central6',time_integrator='ssprk3'
 viscosity_model='sutherland',viscosity_temperature_ref={theta},sutherland_ratio={110.4/300}
 boundary_x_min='periodic',boundary_x_max='periodic'
 boundary_z_min='periodic',boundary_z_max='periodic'
 boundary_y_min='non_reflecting',boundary_y_max='non_reflecting'
 boundary_y_min_reference_rho=1,boundary_y_min_reference_p={theta}
 boundary_y_max_reference_rho=1,boundary_y_max_reference_p={theta}
 boundary_nrbc_formulation='delgado_dejoan_2008',boundary_nrbc_delta_r={delta_r}
 fh_enabled=.true.,fh_boltzmann_number={beta},fh_seed={seed},fh_boundary_model=0,0,1,1,0,0
/
"""
    (root / 'input.dat').write_text(text, encoding='ascii')
    with (root / 'run.log').open('w') as log:
        subprocess.run([str(solver), 'input.dat'], cwd=root, check=True,
                       stdout=log, stderr=subprocess.STDOUT, env=dict(os.environ, OMP_NUM_THREADS='2'))
    edge, core, mass, tangent = [], [], [], []
    for i in range(burn + 1, burn + samples + 1):
        slab = read_slf(root / 'out' / f'field_{i*stride:06d}_rank00000.slf')
        g = int(slab.meta[5])
        q = slab.data[g:g+nx, g:g+ny, g:g+nz]
        rho = q[..., 0]
        velocity = q[..., 1:4] / rho[..., None]
        p = (gamma - 1) * (q[..., 4] - 0.5 * rho * np.sum(velocity**2, axis=-1))
        if not (np.all(np.isfinite(q)) and np.all(rho > 0) and np.all(p > 0)):
            raise AssertionError(f'invalid state at step {i * stride}')
        a = (p - rho_e * theta) / (rho_e * c)
        v = velocity[..., 1]
        edge.append(np.stack([(a[:, 0] + v[:, 0]) / 2, (a[:, -1] - v[:, -1]) / 2]))
        middle = slice(ny//4, -ny//4)
        core.append(((a - v) / 2)[:, middle])
        mass.append(rho.mean())
        tangent.append(velocity[:, [0, -1], :, :][:, :, :, [0, 2]])
    # Eq. 32. The uniform patch has T*=p*/rho*, V*=dx^3.
    variance = beta * theta / (2 * rho_e * dx**3)
    ratio = np.var(edge, axis=(0, 2, 3)) / variance
    center = np.var(core) / variance
    # Ideal gas isothermal compressibility for total mass at equilibrium.
    mass_ratio = np.var(mass, ddof=1) / (rho_e * beta / (nx * ny * nz * dx**3))
    print(f'delta_r={delta_r:g} K={k:.6g} dt={dt:.6g} samples={samples} seed={seed}')
    print(f'Var(Ain)/Eq32 y_min={ratio[0]:.5f} y_max={ratio[1]:.5f} interior={center:.5f}')
    tangential = np.var(tangent, axis=(0, 1, 3)) / (2 * variance)
    print(f'Var(u,w)/equilibrium at y_min,y_max={tangential.tolist()}')
    print(f'Var(mean rho)/isothermal ideal gas={mass_ratio:.5f} (correlated samples)')
    # Guard against losing the tangential pressure coupling in the boundary
    # projection. Apply regression bounds only to the reference experiment.
    if samples >= 48 and delta_r == 0.4:
        np.testing.assert_allclose(center, 1., rtol=0.1)
        np.testing.assert_allclose(tangential, 1., rtol=0.35)
        if abs(ratio[1] - ratio[0]) > 0.2 or np.min(ratio) < 0.55:
            raise AssertionError(f'unexpected attenuation or asymmetry on open faces: {ratio}')
    if not np.all(np.isfinite([*ratio, center, mass_ratio])) or min(*ratio, center, mass_ratio) <= 0:
        raise AssertionError('missing or nonfinite open-boundary fluctuations')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('solver', type=Path)
    parser.add_argument('--work-dir', type=Path)
    parser.add_argument('--samples', type=int, default=64)
    parser.add_argument('--seed', type=int, default=13579)
    parser.add_argument('--delta-r', type=float, default=0.4)
    args = parser.parse_args()
    if args.samples < 2 or not np.isfinite(args.delta_r) or args.delta_r <= 0:
        parser.error('need samples >= 2 and finite positive delta-r')
    root = Path(tempfile.mkdtemp(dir=args.work_dir, prefix='nrbc-thermal-')).resolve()
    print('Artifacts:', root, flush=True)
    measure(args.solver.resolve(), root, args.delta_r, args.samples, args.seed)


if __name__ == '__main__':
    main()
