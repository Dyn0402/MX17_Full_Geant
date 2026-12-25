#!/usr/bin/env python3
"""make_b12_vertex_lib.py -- decay points of the 12B that the flash's fast neutrons make in the capsule's CFRP wrap (12C(n,p), threshold 13.6 MeV), for --ion 5:12 --pair-vertex-lib.

Beam: the 2D bands of ear2_profile_july2021_L19.3.root between 14 and 100 MeV, weighted with the EAR2 phase-4 flux (flat cross section over this range; no depletion: < 1 % interact).
These bands sit 3-4.5 mm off axis in x, unlike the thermal beam.  Capsule: STEP profile, nose at y = -35 mm (nose first), 0.9 mm CFRP on the aluminium.
Not included: carbon outside the capsule (beam halo on the chambers, air has none), recoil range of the 12B (micrometres).
A moved capsule (--pose, the values of mx17_full_sim --capsule-pose) and beam axis (--beam-offset x,z): the points are in world coordinates.
    make_b12_vertex_lib.py <out.csv> [n points] [--pose x,y,z,dx/dy,dz/dy --beam-offset x,z]"""
import sys
from pathlib import Path
import numpy as np
import uproot
D = Path(__file__).resolve().parents[1] / 'data'; 
import argparse
A = argparse.ArgumentParser(); A.add_argument('out'); A.add_argument('n', nargs='?', type=int, default=200000); f5 = lambda t: [float(v) for v in t.split(',')]
A.add_argument('--pose', type=f5, default=[0.] * 5); A.add_argument('--beam-offset', type=f5, default=[0., 0.]); A = A.parse_args(); out, N, POSE, OFF = A.out, A.n, A.pose, A.beam_offset; MOVED = any(POSE + OFF)
AX = np.array([POSE[3], 1., POSE[4]]); AX /= np.linalg.norm(AX); rng = np.random.default_rng(12)
yA = np.array([-35, -34, -33, -31, -29, -27, -25, -23, -21, -20, 20, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 40, 51.])
rA = np.array([0, 3.803, 5.287, 7.206, 8.48, 9.375, 9.994, 10.386, 10.6, 10.6, 10.6, 10.6, 10.386, 9.994, 9.375, 8.48, 7.206, 5.747, 4.708, 4.015, 3.621, 3.5, 3.5]); rC = rA + np.where(rA > 0, .9, 0.)
f = uproot.open(D / 'ear2_profile_july2021_L19.3.root'); b = f['bands'].arrays(library='np'); v, e = uproot.open(D / 'Final_evaluated_flux_Phase4_EAR2.root')['h_flux_ear2'].to_numpy(); c = np.sqrt(np.maximum(e[1:] * e[:-1], 1e-30)); du = np.log(e[1:] / np.maximum(e[:-1], 1e-9))
XZ = []
for i, lo, hi in zip(b['band'], b['e_lo'], b['e_hi']):
    m = (c > max(lo, 1.4e7)) & (c < min(hi, 1e8)); w = (v * du)[m].sum()                  # flux is per unit lethargy
    if w > 0: XZ.append((w, i))
W = np.array([x[0] for x in XZ]); W /= W.sum(); print('bands', [(int(i), round(float(w), 3)) for w, (_, i) in zip(W, XZ)])
def rays(n):
    r = []
    for w, k in zip(W, rng.multinomial(n, W)):
        h, x, z = f[f'prof_{XZ[len(r)][1]:03d}'].to_numpy(); j = rng.choice(h.size, k, p=(np.clip(h, 0, None) / np.clip(h, 0, None).sum()).ravel()); ix, iz = np.unravel_index(j, h.shape); s = x[1] - x[0]
        r.append(10 * np.c_[x[ix] + s * rng.random(k), z[iz] + s * rng.random(k)])
    return np.concatenate(r)
V = []; have = 0
while have < N:                                  # straight rays along y: accept a point with probability 1 per unit length in the CFRP
    p = rays(400000)
    if MOVED:                                    # height range that holds the leaning capsule; local axial s and radius decide
        p = p + OFF; q = np.c_[p[:, 0], rng.uniform(POSE[1] - 45, POSE[1] + 60, len(p)), p[:, 1]]; d = q - POSE[:3]; s = d @ AX; r = np.sqrt(np.maximum((d ** 2).sum(1) - s ** 2, 0))
        m = (r > np.interp(s, yA, rA) + .01) & (r < np.interp(s, yA, rC) - .01) & (s > -34.9) & (s < 50.9); V.append(q[m]); have += m.sum(); continue
    y = rng.uniform(-35, 51, len(p)); r = np.hypot(p[:, 0], p[:, 1]); m = (r > np.interp(y, yA, rA) + .01) & (r < np.interp(y, yA, rC) - .01) & (y > -34.9) & (y < 50.9); V.append(np.c_[p[m, 0], y[m], p[m, 1]]); have += m.sum()
V = np.concatenate(V); V = V[rng.permutation(len(V))[:N]]
print('points', len(V), 'mean x y z', V.mean(0).round(2), 'rms', V.std(0).round(2), 'median y', np.median(V[:, 1]).round(1))
with open(out, 'w') as o: o.write('volume,x_mm,y_mm,z_mm\n' + ''.join(f'He3Cap_CFRP,{x:.3f},{y:.3f},{z:.3f}\n' for x, y, z in V))
