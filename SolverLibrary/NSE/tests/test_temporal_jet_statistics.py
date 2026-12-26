"""Mapped plane reductions with ghost cells and partitions in both y and z."""
import json
import struct
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tools"))
import temporal_jet_statistics as jets


def snapshot(root, step, time, amplitude, blocks=2):
    nx, ny, nz, ng = 8, 20, 8, 3
    bounds = (0., 12., -15., 15., 0., 6.)
    values = (time, 1.4, 14000., .71, 1., 1.6, *bounds, 0., 4., 0.)
    edges = 15*np.arctanh(np.tanh(4.)*np.linspace(-1., 1., ny+1))/4
    mean_u = np.clip(1.5-np.abs((edges[:-1]+edges[1:])/2), 0., 1.)
    paths = []
    for rank in range(blocks**2):
        j, k = divmod(rank, blocks)
        my, mz = ny//blocks, nz//blocks
        js, ks = j*my, k*mz
        header = (1, step, nx, ny, nz, js+1, js+my, ks+1, ks+mz, 1, 2, 2, 1, 0, 1)
        meta = (step, rank, nx, ny, nz, ng, blocks**2, 1)
        q = np.full((nx+2*ng, my+2*ng, mz+2*ng, 5), np.nan, dtype="<f8")
        core = q[ng:-ng, ng:-ng, ng:-ng]
        core[..., 0] = 1.
        core[..., 1] = mean_u[None, js:js+my, None]+1e-8*(-1.)**np.arange(nx)[:, None, None]
        core[..., 2] = amplitude*(-1 if k == 0 else 1)
        core[..., 3] = 0.
        core[..., 4] = 1./(1.4*.4)+.5*np.sum(core[..., 1:4]**2, axis=3)
        path = root/f"field_{step:06d}_rank{rank:05d}.slf"
        with path.open("wb") as f:
            f.write(b"SLF1\0\0\0\0"+struct.pack("<3i4i8id6di", 1, 2, 4, *q.shape, *meta, time, *bounds, 5))
            for name in ("rho", "rho_u", "rho_v", "rho_w", "rho_E"):
                f.write(name.encode().ljust(32, b" "))
            f.write(q.tobytes(order="F"))
            f.write(b"NSEPAR2\0"+struct.pack("<5d", *values[1:6])+b"central6".ljust(32))
            f.write(b"sutherland".ljust(32)+struct.pack("<dd", 1., .368))
            f.write(b"NSEGRID1"+struct.pack("<15i15d", *header, *values)+b"NSREND1\0")
        paths.append(path)
    return paths


class JetStatisticsTest(unittest.TestCase):
    def test_profile_and_comparison(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            files = snapshot(root, 1, 17., .30)
            row, data, _ = jets.jet_statistics(files)
            self.assertAlmostEqual(row["U_c"], 1.)
            self.assertAlmostEqual(row["b_u_squared"], 1.)
            self.assertAlmostEqual(row["M_t_center"], .30)
            np.testing.assert_allclose(data[:, jets.PROFILE_COLUMNS.index("rms_u")], 1.e-8)
            np.testing.assert_allclose(data[:, jets.PROFILE_COLUMNS.index("rms_v")], .30)
            self.assertEqual(jets.table_comparison([row])["status"], "time_not_covered")
            snapshot(root, 2, 19., .32)
            self.assertEqual(jets.main([str(root), "-o", str(root/"jet.csv")]), 0)
            report = json.loads((root/"jet_table1.json").read_text())
            self.assertEqual(report["status"], "linear_interpolation")
            self.assertEqual(report["time_bracket"], [17., 19.])
            self.assertAlmostEqual(report["difference"], 0.)
            self.assertEqual(len((root/"jet_profiles.csv").read_text().splitlines()), 41)

    def test_rank_integrity_and_targets(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = snapshot(Path(tmp), 1, 18., .31)
            for files in (paths[:-1], [paths[0], *paths[:-1]]):
                with self.assertRaises(ValueError):
                    jets.jet_statistics(files)
            row, _, _ = jets.jet_statistics(paths)
            for mach, target in ((.6, .13), (1.6, .31), (2.6, .44)):
                report = jets.table_comparison([dict(row, M_J=mach)])
                self.assertEqual(report["status"], "sample")
                self.assertEqual(report["reference_M_t"], target)
            self.assertEqual(jets.table_comparison([dict(row, Re_J=100.)])["status"], "no_matching_reference")


if __name__ == "__main__":
    unittest.main()
