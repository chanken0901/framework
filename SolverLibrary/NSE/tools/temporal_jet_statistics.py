#!/usr/bin/env python3
"""Temporal planar jet, Nagata et al. (2018), Sec. III A, Figs. 2–3 and Table I."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from slf_to_paraview_merged_cropghost import (
    discover_files, group_by_step, iter_mapped_blocks, mapped_axis_data, read_slf,
    select_step_groups,
)

TARGET_MT = {0.6: 0.13, 1.6: 0.31, 2.6: 0.44}
PROFILE_COLUMNS = ("y", "y_over_b_u", "mean_u", "mean_v", "mean_w", "rms_u", "rms_v",
                   "rms_w", "mean_theta", "mean_u_over_U_c", "rms_u_over_U_c")


def half_width(y, mean_u, u_c):
    """Interpolate the first half-height crossing on each side of the midplane."""
    if u_c <= 0:
        raise ValueError("Nonpositive centerline jet velocity")
    distances = []
    for sign in (-1, 1):
        side = np.flatnonzero(sign*y > 0)[::sign]
        r = np.r_[0.0, sign*y[side]]
        u = np.r_[u_c, mean_u[side]]
        crossing = np.flatnonzero(u <= 0.5*u_c)
        if not len(crossing):
            raise ValueError("Jet does not reach half the centerline velocity on both sides")
        i = crossing[0]
        distances.append(np.interp(0.5*u_c, [u[i], u[i-1]], [r[i], r[i-1]]))
    return float(np.mean(distances))


def jet_statistics(files):
    """Reduce x-z planes in bounded chunks, retaining only a 1-D profile per field."""
    first = read_slf(files[0], allow_nonuniform=True, mmap=True)
    h, r = first.grid_header, first.grid_values
    if (h is None or h[11:] != (2, 1, 0, 1) or r[12] != 0 or r[14] != 0):
        raise ValueError("Expected temporal jet SLF with periodic uniform x,z and open atanh y")
    nx, ny, _ = h[2:5]
    edges = mapped_axis_data(first)[0][1]
    y = 0.5*(edges[:-1]+edges[1:]-edges[0]-edges[-1])
    mean = np.zeros((4, ny))
    m2 = np.zeros((3, ny))
    samples = np.zeros(ny)
    chunk = max(1, 262144//nx)
    for ys, _, local in iter_mapped_blocks(files, first, mmap=True):
        # Fortran order is x, y, z, component. Use Chan's update to resolve
        # small variances on top of a large mean flow without subtracting U².
        for k in range(local.shape[2]):
            for j in range(0, local.shape[1], chunk):
                q = local[:, j:j+chunk, k, :]
                s = slice(ys.start+j, ys.start+j+q.shape[1])
                rho = q[..., 0]
                if not np.all(np.isfinite(q)) or np.any(rho <= 0):
                    raise ValueError("Invalid jet state or density")
                velocity = q[..., 1:4]/rho[..., None]
                theta = (r[1]-1)*(q[..., 4]/rho-0.5*np.sum(velocity**2, axis=2))
                if not np.all(np.isfinite(theta)) or np.any(theta <= 0):
                    raise ValueError("Invalid jet temperature")
                block_mean = np.vstack((velocity.mean(axis=0).T, theta.mean(axis=0)))
                delta = block_mean-mean[:, s]
                samples[s] += nx
                mean[:, s] += delta*(nx/samples[s])
                velocity -= block_mean[:3].T
                m2[:, s] += np.sum(velocity**2, axis=0).T + delta[:3]**2*(nx*(samples[s]-nx)/samples[s])
    # Unweighted x-z means at fixed physical y. For even Ny, interpolate the
    # raw plane statistics at the center, before taking square roots.
    variance = m2/samples
    u_c = float(np.interp(0.0, y, mean[0]))
    bu = half_width(y, mean[0], u_c)
    mt = np.sqrt(np.interp(0.0, y, variance.sum(axis=0))/(r[1]*np.interp(0.0, y, mean[3])))
    series = dict(step=h[1], time=r[0], M_J=r[5], Re_J=r[2], U_c=u_c,
                  b_u=bu, b_u_squared=bu**2, M_t_center=float(mt))
    rms = np.sqrt(variance)
    profiles = np.vstack((y, y/bu, mean[:3], rms, mean[3], mean[0]/u_c, rms[0]/u_c)).T
    signature = (h[2:5], h[9:], r[1:])
    return series, profiles, signature


def table_comparison(rows):
    """Compare only bracketed times. A reference value alone is not validation."""
    mach, re = rows[0]["M_J"], rows[0]["Re_J"]
    target = TARGET_MT.get(mach)
    report = dict(M_J=mach, Re_J=re, time=18.0, reference_Re_J=14000, reference_M_t=target,
                  M_t_center=None, difference=None)
    if target is None or re != 14000:
        return dict(report, status="no_matching_reference")
    time = [row["time"] for row in rows]
    if not time[0] <= 18.0 <= time[-1]:
        return dict(report, status="time_not_covered")
    i = int(np.searchsorted(time, 18.0))
    before = i if time[i] == 18.0 else i-1
    mt = float(np.interp(18.0, time, [row["M_t_center"] for row in rows]))
    report.update(status="sample" if i == before else "linear_interpolation",
                  time_bracket=[time[before], time[i]], M_t_center=mt, difference=mt-target)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="SLF file or one jet's output directory with all ranks")
    parser.add_argument("-o", "--output", type=Path, default=Path("jet.csv"))
    parser.add_argument("--steps", default="all", help="all, latest, comma list or start:stop:stride")
    args = parser.parse_args(argv)
    if args.output.suffix.lower() != ".csv":
        parser.error("output must be a .csv path")
    files = discover_files(args.input)
    groups = select_step_groups(group_by_step(files), args.steps)
    if not groups:
        parser.error("no SLF files found")
    output = args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    profiles = output.with_name(output.stem+"_profiles.csv")
    with profiles.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(("step", "time", *PROFILE_COLUMNS))
        for paths in groups.values():
            row, data, signature = jet_statistics(paths)
            if rows and (signature != previous or row["time"] <= rows[-1]["time"]):
                raise ValueError("Mixed jet configurations or non-increasing times")
            previous = signature
            rows.append(row)
            writer.writerows((row["step"], row["time"], *plane) for plane in data)
    with output.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    report = json.dumps(table_comparison(rows), indent=2, allow_nan=False)
    output.with_name(output.stem+"_table1.json").write_text(report+"\n", encoding="utf-8")
    print(report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
