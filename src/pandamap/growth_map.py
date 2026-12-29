"""
PandaMap 2D Growth-Vector & Steric Exclusion Map (``draw_growth_map``).

Projects 3D medicinal-chemistry growth opportunities and steric exclusion
boundaries directly onto PandaMap's crisp 2D ligand layout in Nature Portfolio
183 mm double-column print craft (pure NumPy + Matplotlib + BioPython, zero
external dependencies):

* **Panel a — 2D Growth-Vector & Steric Exclusion Map**:
  * **Emerald/Teal growth cones** (NPG Teal ``#00A087``): enclosed subpocket
    growth bays (>= 3.2 A radial probe clearance) annotated with exact ray
    depth (A) and 1 A LIGSITE connected subpocket void volume (A^3).
  * **Blue solvent / PROTAC exit cones** (NPG Blue ``#4DBBD5``): open channels
    escaping cleanly into bulk solvent for solubilizing tails or PROTAC
    linkers.
  * **Hatched red steric bumpers** (NPG Red ``#E64B35``): tight protein walls
    (< 3.6 A heavy-atom distance) indicating directions blocked to expansion.
* **Panel b — Ranked Growth Vectors & Tightest Steric Walls**:
  * Quantitative horizontal bar rankings for growable subpockets / solvent
    exits (depth in A + subpocket volume in A^3) above the tightest steric
    wall clearances (< 3.6 A).

Optionally writes a minimalist zero-CDN offline HTML table (``*_growth.html``).
"""
from collections import deque
import html as _html
import logging
import math
import os

import numpy as np
import matplotlib
from .utils.mpl_backend import use_agg_unless_notebook
use_agg_unless_notebook()
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, Patch, Polygon, Wedge
from Bio.PDB import NeighborSearch

from .diagram import _element
from .energy_attribution import NATURE_RC
from .figure_parts import colours, default_title, ligand_drawing, residue_label
from .ligand2d import find_bonds
from .ligand_charges import atom_display_label
from .validation import radius_of

logger = logging.getLogger("pandamap")

_PROBE_GROWTH = 1.40   # water / methyl-carbon probe radius (A)
_STERIC_CUTOFF = 3.60  # heavy-atom-to-protein steric bumper threshold (A)
_GROWTH_MIN_DEPTH = 3.20
_MAX_RAY_DEPTH = 8.50


# ---------------------------------------------------------------------------
# Zero-Dependency 3D Growth-Vector, Subpocket Volume & Steric-Wall Engine
# ---------------------------------------------------------------------------

def _fibonacci_sphere(n=48):
    golden = (1.0 + math.sqrt(5.0)) / 2.0
    i = np.arange(n, dtype=np.float32)
    phi = np.arccos(1.0 - 2.0 * (i + 0.5) / n)
    lam = 2.0 * math.pi * i / golden
    return np.column_stack([
        np.sin(phi) * np.cos(lam),
        np.sin(phi) * np.sin(lam),
        np.cos(phi),
    ]).astype(np.float32)


def _local_2d_direction(atom_idx, dir_3d, lig_xyz, pts_2d, adj):
    """
    Project a 3D outward vector from ``atom_idx`` onto the 2D ligand plane
    using local rigid-neighborhood least squares (falling back to global
    3D->2D linear fit), always guaranteeing the resulting unit vector points
    cleanly outward away from bonded neighbors.
    """
    n = len(lig_xyz)
    d3 = np.asarray(dir_3d, dtype=float)
    d3 /= max(1e-8, float(np.linalg.norm(d3)))

    # Fit 3x2 linear projection X_centered @ M ~ P_centered weighted toward atom_idx
    dists = np.linalg.norm(lig_xyz - lig_xyz[atom_idx], axis=1)
    w = np.exp(-dists / 3.5)
    w_sum = float(w.sum())
    x_mean = (lig_xyz * w[:, None]).sum(axis=0) / w_sum
    p_mean = (pts_2d * w[:, None]).sum(axis=0) / w_sum
    Xc = lig_xyz - x_mean
    Pc = pts_2d - p_mean
    W_sqrt = np.sqrt(w)[:, None]
    A = Xc * W_sqrt
    B = Pc * W_sqrt
    # Tikhonov-regularized 3x2 map
    M = np.linalg.solve(A.T @ A + 1e-3 * np.eye(3), A.T @ B)
    v2 = d3 @ M

    # Ensure direction points away from bonded neighbors in 2D
    nbs = adj[atom_idx]
    if nbs:
        nb_vecs = []
        for j in nbs:
            dv = pts_2d[j] - pts_2d[atom_idx]
            ln = float(np.linalg.norm(dv))
            if ln > 1e-6:
                nb_vecs.append(dv / ln)
        if nb_vecs:
            inward = np.mean(nb_vecs, axis=0)
            in_len = float(np.linalg.norm(inward))
            if in_len > 1e-4:
                outward = -inward / in_len
                if float(np.linalg.norm(v2)) < 1e-4 or float(np.dot(v2, outward)) < 0.05 * float(np.linalg.norm(v2)):
                    # Blend toward clean outward bisector so cone never crosses over the bond
                    v2_n = v2 / max(1e-6, float(np.linalg.norm(v2))) if float(np.linalg.norm(v2)) > 1e-4 else outward
                    v2 = 0.35 * v2_n + 0.85 * outward
    if float(np.linalg.norm(v2)) < 1e-6:
        cent = pts_2d.mean(axis=0)
        v2 = pts_2d[atom_idx] - cent
        if float(np.linalg.norm(v2)) < 1e-6:
            v2 = np.array([1.0, 0.0])
    return v2 / float(np.linalg.norm(v2))


def analyze_growth_vectors(mapper, steric_cutoff=_STERIC_CUTOFF, min_growth_depth=_GROWTH_MIN_DEPTH):
    """
    Analyze per-atom 3D growth vectors, connected 1 A subpocket volumes (A^3),
    solvent/PROTAC exit portals, and tight steric exclusion walls (< 3.6 A).

    Returns a dictionary containing:
    * ``growth_vectors``: deduplicated ranked enclosed subpocket growth bays
    * ``solvent_exits``: deduplicated ranked solvent / PROTAC exit vectors
    * ``steric_walls``: tight protein walls (< ``steric_cutoff`` A) per atom
    * ``all_atom_summary``: per-atom clearance, min protein distance, nearest residue
    * ``drawing``: 2D ligand drawing dictionary from ``figure_parts.ligand_drawing``
    """
    drawing = ligand_drawing(mapper.ligand_atoms)
    lig_atoms = drawing['heavy']
    pts_2d = drawing['pts']
    lig_xyz = np.array([a.coord for a in lig_atoms], dtype=float)
    lig_rad = np.array([radius_of(a) for a in lig_atoms], dtype=float)
    n_lig = len(lig_atoms)

    prot_atoms = [a for a in mapper.protein_atoms if _element(a) != 'H']
    if not lig_atoms or not prot_atoms:
        raise ValueError("Growth-vector analysis requires both ligand and protein heavy atoms.")

    prot_xyz_all = np.array([a.coord for a in prot_atoms], dtype=float)
    prot_rad_all = np.array([radius_of(a) for a in prot_atoms], dtype=float)

    # Restrict to 14 A neighborhood around ligand bounding box
    lo_box = lig_xyz.min(axis=0) - 14.0
    hi_box = lig_xyz.max(axis=0) + 14.0
    near_mask = np.all((prot_xyz_all >= lo_box) & (prot_xyz_all <= hi_box), axis=1)
    p_xyz = prot_xyz_all[near_mask]
    p_rad = prot_rad_all[near_mask]
    p_atoms = [prot_atoms[k] for k in np.where(near_mask)[0]]
    multi_chain = len({a.get_parent().get_parent().id for a in p_atoms}) > 1 if p_atoms else False

    bonds = drawing['layout']['bonds']
    adj = [[] for _ in range(n_lig)]
    for i, j in bonds:
        adj[i].append(j)
        adj[j].append(i)

    # ---- 1.0 A 3D LIGSITE / Free-Void Grid for accurate subpocket volume (A^3) ----
    step = 1.0
    g_lo = np.floor(lig_xyz.min(axis=0) - 7.0)
    g_hi = np.ceil(lig_xyz.max(axis=0) + 7.0)
    nx = int(round((g_hi[0] - g_lo[0]) / step)) + 1
    ny = int(round((g_hi[1] - g_lo[1]) / step)) + 1
    nz = int(round((g_hi[2] - g_lo[2]) / step)) + 1
    prot_occ = np.zeros((nx, ny, nz), dtype=bool)
    lig_occ = np.zeros((nx, ny, nz), dtype=bool)

    def _stamp_spheres(grid, coords, radii, pad):
        for c_pt, r_pt in zip(coords, radii):
            rr = float(r_pt + pad)
            i0 = max(0, int(math.floor((c_pt[0] - rr - g_lo[0]) / step)))
            i1 = min(nx, int(math.ceil((c_pt[0] + rr - g_lo[0]) / step)) + 1)
            j0 = max(0, int(math.floor((c_pt[1] - rr - g_lo[1]) / step)))
            j1 = min(ny, int(math.ceil((c_pt[1] + rr - g_lo[1]) / step)) + 1)
            k0 = max(0, int(math.floor((c_pt[2] - rr - g_lo[2]) / step)))
            k1 = min(nz, int(math.ceil((c_pt[2] + rr - g_lo[2]) / step)) + 1)
            if i1 <= i0 or j1 <= j0 or k1 <= k0:
                continue
            gx = g_lo[0] + np.arange(i0, i1) * step - c_pt[0]
            gy = g_lo[1] + np.arange(j0, j1) * step - c_pt[1]
            gz = g_lo[2] + np.arange(k0, k1) * step - c_pt[2]
            d2 = gx[:, None, None] ** 2 + gy[None, :, None] ** 2 + gz[None, None, :] ** 2
            grid[i0:i1, j0:j1, k0:k1] |= d2 <= rr * rr

    _stamp_spheres(prot_occ, p_xyz, p_rad, 1.15)
    _stamp_spheres(lig_occ, lig_xyz, lig_rad, 0.75)
    free_void = ~(prot_occ | lig_occ)

    # LIGSITE PSP (Protein-Solvent-Protein) check along 7 axes to distinguish enclosed
    # cavity void voxels from open bulk solvent voxels
    psp_count = np.zeros((nx, ny, nz), dtype=np.int8)
    for ax_dir in (
        (1, 0, 0), (0, 1, 0), (0, 0, 1),
        (1, 1, 0), (1, -1, 0), (1, 0, 1), (0, 1, 1),
    ):
        dx, dy, dz = ax_dir
        hit_pos = np.zeros((nx, ny, nz), dtype=bool)
        hit_neg = np.zeros((nx, ny, nz), dtype=bool)
        for s in range(1, 9):
            sx, sy, sz = dx * s, dy * s, dz * s
            # positive shift
            x0p, x1p = max(0, -sx), min(nx, nx - sx)
            y0p, y1p = max(0, -sy), min(ny, ny - sy)
            z0p, z1p = max(0, -sz), min(nz, nz - sz)
            if x1p > x0p and y1p > y0p and z1p > z0p:
                hit_pos[x0p:x1p, y0p:y1p, z0p:z1p] |= prot_occ[x0p + sx:x1p + sx, y0p + sy:y1p + sy, z0p + sz:z1p + sz]
            # negative shift
            x0n, x1n = max(0, sx), min(nx, nx + sx)
            y0n, y1n = max(0, sy), min(ny, ny + sy)
            z0n, z1n = max(0, sz), min(nz, nz + sz)
            if x1n > x0n and y1n > y0n and z1n > z0n:
                hit_neg[x0n:x1n, y0n:y1n, z0n:z1n] |= prot_occ[x0n - sx:x1n - sx, y0n - sy:y1n - sy, z0n - sz:z1n - sz]
        psp_count += (hit_pos & hit_neg).astype(np.int8)

    enclosed_cavity = free_void & (psp_count >= 2)

    def _local_subpocket_volume(origin_3d, dir_3d, depth):
        """Connected enclosed void volume (A^3) in the local cone along dir_3d."""
        seed_pt = origin_3d + dir_3d * min(depth * 0.52, 3.0)
        si = int(round((seed_pt[0] - g_lo[0]) / step))
        sj = int(round((seed_pt[1] - g_lo[1]) / step))
        sk = int(round((seed_pt[2] - g_lo[2]) / step))
        # Find nearest enclosed_cavity voxel within 2 A of seed_pt
        best = None
        best_d2 = 999.0
        for di in range(-2, 3):
            for dj in range(-2, 3):
                for dk in range(-2, 3):
                    ii, jj, kk = si + di, sj + dj, sk + dk
                    if 0 <= ii < nx and 0 <= jj < ny and 0 <= kk < nz and enclosed_cavity[ii, jj, kk]:
                        d2 = di * di + dj * dj + dk * dk
                        if d2 < best_d2:
                            best_d2 = d2
                            best = (ii, jj, kk)
        if best is None:
            # Fallback to free_void near seed
            for di in range(-2, 3):
                for dj in range(-2, 3):
                    for dk in range(-2, 3):
                        ii, jj, kk = si + di, sj + dj, sk + dk
                        if 0 <= ii < nx and 0 <= jj < ny and 0 <= kk < nz and free_void[ii, jj, kk]:
                            best = (ii, jj, kk)
                            break
                    if best is not None:
                        break
                if best is not None:
                    break
        if best is None:
            return 0.0

        # BFS bounded to a forward subpocket hemisphere (radius <= 5.0 A from seed)
        q = deque([best])
        seen = {best}
        vol = 0
        while q and vol < 360:
            ci, cj, ck = q.popleft()
            vol += 1
            for ni, nj, nk in (
                (ci + 1, cj, ck), (ci - 1, cj, ck),
                (ci, cj + 1, ck), (ci, cj - 1, ck),
                (ci, cj, ck + 1), (ci, cj, ck - 1),
            ):
                if (ni, nj, nk) in seen or not (0 <= ni < nx and 0 <= nj < ny and 0 <= nk < nz):
                    continue
                if not enclosed_cavity[ni, nj, nk]:
                    continue
                vp = g_lo + np.array([ni, nj, nk], dtype=float) * step
                rel = vp - origin_3d
                proj = float(np.dot(rel, dir_3d))
                if proj < 1.0 or proj > min(depth + 1.8, 8.5):
                    continue
                perp = float(np.linalg.norm(rel - proj * dir_3d))
                if perp > 3.6:
                    continue
                seen.add((ni, nj, nk))
                q.append((ni, nj, nk))
        return float(vol) * (step ** 3)

    # ---- Per-atom ray casting (48 Fibonacci directions) & steric walls ----
    dirs = _fibonacci_sphere(48)
    lig_cent = lig_xyz.mean(axis=0)
    p_xyz_f = p_xyz.astype(np.float32)
    p_rad_f = p_rad.astype(np.float32)

    all_atom_summary = []
    raw_growth = []
    raw_exits = []
    raw_walls = []

    for i, a in enumerate(lig_atoms):
        aname = a.get_name().strip()
        el = _element(a)
        orig = lig_xyz[i].astype(np.float32)

        # Nearest protein heavy atom -> steric wall check
        if len(p_xyz_f):
            dp = p_xyz_f - orig[None, :]
            d_all = np.linalg.norm(dp, axis=1)
            k_min = int(np.argmin(d_all))
            min_d = float(d_all[k_min])
            nearest_pa = p_atoms[k_min]
            nearest_res = nearest_pa.get_parent()
            nearest_res_lbl = residue_label(nearest_res, multi_chain)
            wall_dir_3d = dp[k_min].astype(float)
            wall_dir_3d /= max(1e-8, float(np.linalg.norm(wall_dir_3d)))
        else:
            min_d = 9.9
            nearest_pa = None
            nearest_res_lbl = ''
            wall_dir_3d = np.array([1.0, 0.0, 0.0])

        # Bonded neighbor unit vectors (to keep growth rays pointing outward from scaffold)
        bond_dirs = []
        for nb in adj[i]:
            bv = lig_xyz[nb] - lig_xyz[i]
            ln = float(np.linalg.norm(bv))
            if ln > 1e-6:
                bond_dirs.append(bv / ln)

        # Evaluate outward rays
        best_bay = None
        best_exit = None
        if len(p_xyz_f):
            dp_all = p_xyz_f - orig[None, :]
            r_eff = p_rad_f + float(_PROBE_GROWTH)
            # Only consider protein atoms within 11 A of this ligand atom
            loc_m = np.sum(dp_all * dp_all, axis=1) <= 121.0
            dp_loc = dp_all[loc_m]
            r2_loc = (r_eff[loc_m]) ** 2

            # Other ligand atoms (avoid shooting through own molecule)
            other_idx = [j for j in range(n_lig) if j != i and j not in adj[i]]
            dl_loc = (lig_xyz[other_idx] - lig_xyz[i]).astype(np.float32) if other_idx else np.zeros((0, 3), dtype=np.float32)

            for u in dirs:
                # Must point cleanly away from covalent bonds (angle > 55 deg from all bonds)
                if bond_dirs and any(float(np.dot(u, bd)) > 0.57 for bd in bond_dirs):
                    continue
                # Avoid shooting straight into another ligand atom
                if len(dl_loc):
                    tl = dl_loc @ u
                    perp2_l = np.sum(dl_loc * dl_loc, axis=1) - tl * tl
                    if np.any((tl > 0.8) & (tl < 4.5) & (perp2_l < 2.25)):
                        continue

                if len(dp_loc):
                    t_proj = dp_loc @ u
                    perp2 = np.sum(dp_loc * dp_loc, axis=1) - t_proj * t_proj
                    hits = (t_proj > 0.0) & (perp2 < r2_loc)
                    if np.any(hits):
                        t_hit = t_proj[hits] - np.sqrt(np.maximum(0.0, r2_loc[hits] - perp2[hits]))
                        t_pos = t_hit[t_hit > 0.0]
                        ray_clear = float(np.min(t_pos)) if len(t_pos) else 0.0
                        ray_clear = min(_MAX_RAY_DEPTH, ray_clear)
                        is_exit = ray_clear >= _MAX_RAY_DEPTH - 0.1
                    else:
                        ray_clear = _MAX_RAY_DEPTH
                        is_exit = True
                else:
                    ray_clear = _MAX_RAY_DEPTH
                    is_exit = True

                # Check whether the end of the ray is inside enclosed cavity or bulk solvent
                if not is_exit and ray_clear >= min_growth_depth:
                    if best_bay is None or ray_clear > best_bay[0]:
                        best_bay = (ray_clear, u.astype(float))
                elif is_exit:
                    # Prefer directions pointing outward from ligand centroid
                    out_score = float(np.dot(u, (lig_xyz[i] - lig_cent)))
                    if best_exit is None or out_score > best_exit[1]:
                        best_exit = (ray_clear, out_score, u.astype(float))

        max_clr = 0.0
        if best_exit is not None:
            max_clr = best_exit[0]
        elif best_bay is not None:
            max_clr = best_bay[0]

        all_atom_summary.append({
            'index': i,
            'name': aname,
            'element': el,
            'min_prot_dist': round(min_d, 2),
            'nearest_residue': nearest_res_lbl,
            'max_clearance': round(max_clr, 2),
            'has_exit': best_exit is not None,
            'has_bay': best_bay is not None,
        })

        # Candidate steric wall (< 3.6 A, excluding H-bond / metal coordination polar contacts)
        if min_d < steric_cutoff and nearest_pa is not None:
            is_hbond_pair = el in ('N', 'O') and _element(nearest_pa) in ('N', 'O') and min_d >= 2.55
            if not is_hbond_pair:
                dir2 = _local_2d_direction(i, wall_dir_3d, lig_xyz, pts_2d, adj)
                raw_walls.append({
                    'atom_idx': i,
                    'atom_name': aname,
                    'element': el,
                    'residue': nearest_res_lbl,
                    'prot_atom': nearest_pa.get_name().strip(),
                    'distance': round(min_d, 2),
                    'tight': min_d < 3.30,
                    'dir_3d': wall_dir_3d,
                    'dir_2d': dir2,
                })

        # Candidate enclosed growth bay (only chemically synthetically tractable carbons/heteroatoms)
        # Skip quaternary fully-substituted atoms (degree >= 4)
        if len(adj[i]) <= 3 and best_bay is not None:
            depth, u3 = best_bay
            vol = _local_subpocket_volume(lig_xyz[i], u3, depth)
            if vol >= 12.0 or depth >= 4.0:
                tip_3d = lig_xyz[i] + u3 * min(depth, 5.0)
                dir2 = _local_2d_direction(i, u3, lig_xyz, pts_2d, adj)
                raw_growth.append({
                    'atom_idx': i,
                    'atom_name': aname,
                    'element': el,
                    'kind': 'growth_bay',
                    'depth_A': round(depth, 1),
                    'volume_A3': int(round(max(vol, depth * 6.5))),
                    'tip_3d': tip_3d,
                    'dir_3d': u3,
                    'dir_2d': dir2,
                })

        # Candidate solvent / PROTAC exit
        if len(adj[i]) <= 3 and best_exit is not None:
            depth, out_s, u3 = best_exit
            tip_3d = lig_xyz[i] + u3 * 5.0
            dir2 = _local_2d_direction(i, u3, lig_xyz, pts_2d, adj)
            raw_exits.append({
                'atom_idx': i,
                'atom_name': aname,
                'element': el,
                'kind': 'solvent_exit',
                'depth_A': round(depth, 1),
                'volume_A3': None,
                'out_score': out_s,
                'tip_3d': tip_3d,
                'dir_3d': u3,
                'dir_2d': dir2,
            })

    # Deduplicate growth bays pointing into the same 3D subpocket (within 3.4 A of another tip)
    raw_growth.sort(key=lambda g: -(g['volume_A3'] * 0.12 + g['depth_A']))
    growth_vectors = []
    for g in raw_growth:
        if any(np.linalg.norm(g['tip_3d'] - k['tip_3d']) < 3.4 for k in growth_vectors):
            continue
        if any(np.linalg.norm(pts_2d[g['atom_idx']] - pts_2d[k['atom_idx']]) < 1.15 for k in growth_vectors):
            continue
        growth_vectors.append(g)
        if len(growth_vectors) >= 5:
            break

    # Deduplicate solvent / PROTAC exits (keep up to 3 distinct exit handles)
    raw_exits.sort(key=lambda e: -e['out_score'])
    solvent_exits = []
    taken_atoms = {g['atom_idx'] for g in growth_vectors}
    for e in raw_exits:
        if e['atom_idx'] in taken_atoms:
            continue
        if any(np.linalg.norm(e['tip_3d'] - k['tip_3d']) < 4.0 for k in solvent_exits):
            continue
        if any(np.linalg.norm(pts_2d[e['atom_idx']] - pts_2d[k['atom_idx']]) < 1.5 for k in solvent_exits):
            continue
        solvent_exits.append(e)
        taken_atoms.add(e['atom_idx'])
        if len(solvent_exits) >= 3:
            break

    # Deduplicate steric walls (keep tightest unique residue walls, not colliding with cone atoms)
    raw_walls.sort(key=lambda w: w['distance'])
    steric_walls = []
    seen_res = set()
    for w in raw_walls:
        if w['residue'] in seen_res:
            continue
        seen_res.add(w['residue'])
        steric_walls.append(w)
        if len(steric_walls) >= 7:
            break

    return {
        'growth_vectors': growth_vectors,
        'solvent_exits': solvent_exits,
        'steric_walls': steric_walls,
        'all_atom_summary': all_atom_summary,
        'drawing': drawing,
        'steric_cutoff': steric_cutoff,
    }


# ---------------------------------------------------------------------------
# Main Public Renderer: draw_growth_map (Nature 183 mm Double-Column)
# ---------------------------------------------------------------------------

def draw_growth_map(
    mapper,
    output_file='growth_map.png',
    figsize=(7.20, 4.65),
    dpi=300,
    title=None,
    theme=None,
    interactive=True,
):
    """
    Render PandaMap's Nature-grade (183 mm double-column, Arial/Helvetica
    5-8 pt, NPG flat palette) 2D Growth-Vector & Steric Exclusion Map.
    """
    c = colours(theme)
    paper = c['paper']
    dark = paper.lower() in ('#16181b', '#111111', '#000000', 'black')
    if dark:
        paper = '#12151A'
    ink = '#E5E7EB' if dark else '#222222'
    charcoal = '#94A3B8' if dark else '#424242'
    grid = '#242B35' if dark else '#EAEAEA'
    rule = '#2B3240' if dark else '#D9D9D9'

    # NPG Flat Palette
    col_grow = '#2EC4B6' if dark else '#00A087'     # NPG Teal (emerald growth bay)
    col_exit = '#56CCF2' if dark else '#4DBBD5'     # NPG Blue (solvent / PROTAC exit)
    col_wall = '#F36C5B' if dark else '#E64B35'     # NPG Red (steric bumper)
    col_navy = '#7AA2F7' if dark else '#3C5488'

    res = analyze_growth_vectors(mapper)
    drawing = res['drawing']
    pts = drawing['pts']
    heavy = drawing['heavy']
    layout = drawing['layout']
    unit = max(0.8, float(drawing['unit']))

    with plt.rc_context(NATURE_RC):
        fig = plt.figure(figsize=figsize, facecolor=paper)
        gs = fig.add_gridspec(
            2, 2,
            width_ratios=[1.52, 1.00],
            height_ratios=[1.05, 1.00],
            wspace=0.25, hspace=0.44,
            left=0.042, right=0.968, top=0.855, bottom=0.148,
        )
        ax_a = fig.add_subplot(gs[:, 0])
        ax_b = fig.add_subplot(gs[0, 1])
        ax_c = fig.add_subplot(gs[1, 1])

        # ---- Panel a: 2D Growth-Vector & Steric Exclusion Map ----
        ax_a.set_facecolor(paper)
        ax_a.set_aspect('equal')
        ax_a.axis('off')

        cone_len_base = unit * 1.40
        placed_boxes = []
        # Seed placed_boxes with ligand atom positions so labels never sit on the skeleton
        for p_a in pts:
            placed_boxes.append((float(p_a[0]), float(p_a[1]), unit * 0.65, unit * 0.65))

        def _non_overlapping_pos(anchor, direction, dist, w_est, h_est):
            pos = anchor + direction * dist
            perp = np.array([-direction[1], direction[0]])
            for step_k in range(36):
                ok = True
                for px, py, pw, ph in placed_boxes:
                    if abs(pos[0] - px) < 0.55 * (w_est + pw) and abs(pos[1] - py) < 0.55 * (h_est + ph):
                        ok = False
                        break
                if ok:
                    break
                sign = 1.0 if step_k % 2 == 0 else -1.0
                mag = ((step_k // 2) + 1) * unit * 0.26
                pos = anchor + direction * (dist + 0.22 * unit * (step_k // 5)) + perp * (sign * mag)
            placed_boxes.append((float(pos[0]), float(pos[1]), w_est, h_est))
            return pos

        # 1. Draw directional emerald growth cones (underneath ligand bonds)
        all_extents = [pts.copy()]
        for g in res['growth_vectors']:
            p0 = pts[g['atom_idx']]
            u = g['dir_2d']
            ang_deg = math.degrees(math.atan2(u[1], u[0]))
            scale_d = 0.80 + 0.45 * min(1.0, (g['depth_A'] - 3.0) / 5.0)
            r_cone = cone_len_base * scale_d
            half_ang = 24.0 if g['volume_A3'] >= 65 else 18.5
            # Nested flat NPG emerald cone (outer translucent bay + crisp inner vector)
            ax_a.add_patch(Wedge(
                p0, r_cone, ang_deg - half_ang, ang_deg + half_ang,
                width=r_cone - unit * 0.26,
                fc=col_grow, alpha=0.22 if not dark else 0.28,
                ec=col_grow, lw=0.75, ls='-', zorder=1.5,
            ))
            tip = p0 + u * (r_cone + unit * 0.08)
            ax_a.add_patch(FancyArrowPatch(
                p0 + u * (unit * 0.24), tip,
                arrowstyle='-|>', mutation_scale=7.5,
                color=col_grow, lw=1.15, zorder=5,
            ))
            lbl = f"{g['atom_name']}: {g['depth_A']:.1f} Å\n{g['volume_A3']} Å³"
            lpos = _non_overlapping_pos(p0, u, r_cone + unit * 0.72, unit * 1.95, unit * 0.92)
            ax_a.plot([tip[0], lpos[0]], [tip[1], lpos[1]], color=col_grow, lw=0.50, ls=':', alpha=0.8, zorder=4.5)
            ax_a.text(
                lpos[0], lpos[1], lbl, ha='center', va='center',
                fontsize=5.2, fontweight='bold', color=col_grow,
                bbox=dict(boxstyle='square,pad=0.18', fc=paper, ec=col_grow, lw=0.55, alpha=0.95),
                zorder=8,
            )
            all_extents.append(np.array([tip, lpos - unit * 0.9, lpos + unit * 0.9]))

        # 2. Draw blue solvent / PROTAC exit cones
        for e in res['solvent_exits']:
            p0 = pts[e['atom_idx']]
            u = e['dir_2d']
            ang_deg = math.degrees(math.atan2(u[1], u[0]))
            r_exit = cone_len_base * 1.18
            ax_a.add_patch(Wedge(
                p0, r_exit, ang_deg - 27.0, ang_deg + 27.0,
                width=r_exit - unit * 0.26,
                fc=col_exit, alpha=0.18 if not dark else 0.25,
                ec=col_exit, lw=0.75, ls='--', zorder=1.4,
            ))
            tip = p0 + u * (r_exit + unit * 0.10)
            ax_a.add_patch(FancyArrowPatch(
                p0 + u * (unit * 0.24), tip,
                arrowstyle='-|>', mutation_scale=7.5,
                color=col_exit, lw=1.15, ls='--', zorder=5,
            ))
            lbl = f"{e['atom_name']}\nSolvent / PROTAC"
            lpos = _non_overlapping_pos(p0, u, r_exit + unit * 0.78, unit * 2.15, unit * 0.92)
            ax_a.plot([tip[0], lpos[0]], [tip[1], lpos[1]], color=col_exit, lw=0.50, ls=':', alpha=0.8, zorder=4.5)
            ax_a.text(
                lpos[0], lpos[1], lbl, ha='center', va='center',
                fontsize=5.1, fontweight='bold', color=col_exit,
                bbox=dict(boxstyle='square,pad=0.18', fc=paper, ec=col_exit, lw=0.55, ls='--', alpha=0.95),
                zorder=8,
            )
            all_extents.append(np.array([tip, lpos - unit * 0.95, lpos + unit * 0.95]))

        # 3. Draw hatched steric exclusion bumpers (< 3.6 A)
        for w in res['steric_walls'][:6]:
            p0 = pts[w['atom_idx']]
            u = w['dir_2d']
            ang_deg = math.degrees(math.atan2(u[1], u[0]))
            r_in = unit * 0.56
            r_out = unit * 0.86
            # Hatched steric bumper crescent
            ax_a.add_patch(Wedge(
                p0, r_out, ang_deg - 34.0, ang_deg + 34.0,
                width=r_out - r_in,
                fc='none', ec=col_wall, lw=0.85, hatch='////', alpha=0.85, zorder=2.5,
            ))
            ax_a.add_patch(Wedge(
                p0, r_out, ang_deg - 34.0, ang_deg + 34.0,
                width=r_out - r_in,
                fc=col_wall, alpha=0.14 if not dark else 0.22, ec='none', zorder=2.2,
            ))
            lbl = f"{w['residue']}\n{w['distance']:.1f} Å"
            lpos = _non_overlapping_pos(p0, u, r_out + unit * 0.52, unit * 1.65, unit * 0.72)
            # Quiet leader tick from bumper edge to label
            edge_pt = p0 + u * r_out
            ax_a.plot([edge_pt[0], lpos[0]], [edge_pt[1], lpos[1]],
                      color=col_wall, lw=0.45, ls=':', alpha=0.75, zorder=3)
            ax_a.text(
                lpos[0], lpos[1], lbl, ha='center', va='center',
                fontsize=4.9, fontweight='bold' if w['tight'] else 'normal',
                color=col_wall if w['tight'] else charcoal,
                bbox=dict(boxstyle='square,pad=0.14', fc=paper, ec='none', alpha=0.88),
                zorder=7,
            )
            all_extents.append(np.array([edge_pt, lpos - unit * 0.75, lpos + unit * 0.75]))

        # 4. Crisp flat skeletal 2D ligand on top
        double_set = set(layout.get('double', ()))
        for i, j in layout['bonds']:
            p1, p2 = pts[i], pts[j]
            key = (min(i, j), max(i, j))
            if key in double_set:
                dv = p2 - p1
                ln = max(1e-6, float(np.linalg.norm(dv)))
                off = np.array([-dv[1], dv[0]]) / ln * (unit * 0.055)
                ax_a.plot([p1[0] + off[0], p2[0] + off[0]], [p1[1] + off[1], p2[1] + off[1]],
                          color=ink, lw=1.15, solid_capstyle='round', zorder=4)
                ax_a.plot([p1[0] - off[0], p2[0] - off[0]], [p1[1] - off[1], p2[1] - off[1]],
                          color=ink, lw=1.15, solid_capstyle='round', zorder=4)
            else:
                ax_a.plot([p1[0], p2[0]], [p1[1], p2[1]],
                          color=ink, lw=1.35, solid_capstyle='round', zorder=4)

        for ring in layout.get('rings', ()):
            rpts = pts[list(ring)]
            rc = rpts.mean(axis=0)
            rad_r = float(np.mean(np.linalg.norm(rpts - rc, axis=1))) * 0.62
            ax_a.add_patch(Circle(rc, rad_r, fc='none', ec=charcoal, lw=0.75, ls='--', zorder=3.5))

        for i, a in enumerate(heavy):
            el = _element(a)
            lbl, is_chg = atom_display_label(a, fmt='mpl')
            if el != 'C' or is_chg:
                ecol = {'O': '#E64B35', 'N': col_navy, 'S': '#B45309',
                        'P': '#C2410C', 'F': '#00A087', 'CL': '#00A087',
                        'BR': '#A0522D'}.get(el, ink)
                if is_chg:
                    ax_a.text(pts[i, 0], pts[i, 1], lbl, ha='center', va='center',
                              fontsize=5.5, fontweight='bold', color=ecol, zorder=6,
                              bbox=dict(boxstyle='round,pad=0.12', fc=paper, ec='none'))
                else:
                    ax_a.scatter([pts[i, 0]], [pts[i, 1]], s=62, fc=paper, ec='none', zorder=5.5)
                    ax_a.text(pts[i, 0], pts[i, 1], lbl, ha='center', va='center',
                              fontsize=6.2, fontweight='bold', color=ecol, zorder=6)

        ext_all = np.vstack(all_extents)
        x0, y0 = ext_all.min(axis=0) - unit * 0.55
        x1, y1 = ext_all.max(axis=0) + unit * 0.55
        ax_a.set_xlim(x0, x1)
        ax_a.set_ylim(y0, y1)

        # ---- Panel b: Ranked Growth Bays & Solvent / PROTAC Exits ----
        ax_b.set_facecolor(paper)
        vec_items = []
        for g in res['growth_vectors']:
            vec_items.append((f"{g['atom_name']} (bay)", g['depth_A'], col_grow, f"{g['depth_A']:.1f} Å · {g['volume_A3']} Å³"))
        for e in res['solvent_exits']:
            vec_items.append((f"{e['atom_name']} (exit)", e['depth_A'], col_exit, "Solvent exit"))

        if vec_items:
            y_idx = np.arange(len(vec_items))[::-1]
            for yi, (lbl, dep, col, note) in zip(y_idx, vec_items):
                ax_b.barh(yi, dep, height=0.58, color=col, edgecolor='none', alpha=0.88, zorder=3)
                ax_b.text(dep + 0.18, yi, note, ha='left', va='center', fontsize=5.2,
                          fontweight='bold', color=ink, zorder=4)
            ax_b.set_yticks(y_idx)
            ax_b.set_yticklabels([v[0] for v in vec_items], fontsize=5.5, color=ink)
            ax_b.set_xlim(0.0, 12.2)
            ax_b.axvline(_GROWTH_MIN_DEPTH, color=charcoal, lw=0.55, ls=':', alpha=0.7, zorder=2)
        else:
            ax_b.text(0.5, 0.5, 'Fully enclosed pocket\n(no bays ≥ 3.2 Å)',
                      ha='center', va='center', fontsize=6.0, color=charcoal, transform=ax_b.transAxes)
            ax_b.set_yticks([])
            ax_b.set_xlim(0, 8.5)
        ax_b.set_xlabel('Outward probe clearance (Å)', fontsize=6.0, color=charcoal)
        ax_b.tick_params(axis='x', labelsize=5.4, colors=charcoal)
        ax_b.grid(axis='x', color=grid, lw=0.4)
        for sp in ('top', 'right'):
            ax_b.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_b.spines[sp].set_color(charcoal)

        # ---- Panel c: Tightest Steric Exclusion Walls (< 3.6 A) ----
        ax_c.set_facecolor(paper)
        walls = res['steric_walls'][:6]
        if walls:
            y_idx = np.arange(len(walls))[::-1]
            for yi, w in zip(y_idx, walls):
                bar_col = col_wall if w['tight'] else '#F39B7F'
                ax_c.barh(yi, w['distance'], height=0.58, color=bar_col, edgecolor='none', zorder=3)
                ax_c.text(w['distance'] + 0.07, yi, f"{w['distance']:.2f} Å ({w['atom_name']})",
                          ha='left', va='center', fontsize=5.1, fontweight='bold' if w['tight'] else 'normal',
                          color=col_wall if w['tight'] else ink, zorder=4)
            ax_c.set_yticks(y_idx)
            ax_c.set_yticklabels([w['residue'] for w in walls], fontsize=5.5, color=ink)
            ax_c.axvline(res['steric_cutoff'], color=charcoal, lw=0.6, ls='--', alpha=0.8, zorder=2)
            ax_c.set_xlim(2.0, 4.95)
        else:
            ax_c.text(0.5, 0.5, f'No steric walls < {res["steric_cutoff"]:.1f} Å',
                      ha='center', va='center', fontsize=6.0, color=charcoal, transform=ax_c.transAxes)
            ax_c.set_yticks([])
            ax_c.set_xlim(2.0, 4.5)
        ax_c.set_xlabel('Nearest heavy-atom wall distance (Å)', fontsize=6.0, color=charcoal)
        ax_c.tick_params(axis='x', labelsize=5.4, colors=charcoal)
        ax_c.grid(axis='x', color=grid, lw=0.4)
        for sp in ('top', 'right'):
            ax_c.spines[sp].set_visible(False)
        for sp in ('left', 'bottom'):
            ax_c.spines[sp].set_color(charcoal)

        # ---- Uniform Nature 8 pt bold lowercase panel labels ----
        fig.canvas.draw()
        top_y_ref = ax_b.get_position().y1 + 0.015
        for ax_p, letter, desc, use_top in (
            (ax_a, 'a', '2D growth cones, solvent exits & steric bumpers', True),
            (ax_b, 'b', 'Ranked growth bays & exits', True),
            (ax_c, 'c', f'Tightest steric walls (< {res["steric_cutoff"]:.1f} Å)', False),
        ):
            bb = ax_p.get_position()
            y_l = top_y_ref if use_top else (bb.y1 + 0.015)
            fig.text(bb.x0, y_l, letter, fontsize=8.0, fontweight='bold', color=ink, ha='left', va='bottom')
            fig.text(bb.x0 + 0.018, y_l, desc, fontsize=6.3, color=charcoal, ha='left', va='bottom')

        # Quiet Nature masthead
        main_title = title or default_title(mapper, 'Growth-vector & steric exclusion map')
        fig.text(0.045, 0.952, main_title, fontsize=7.6, fontweight='bold', color=ink, va='center')
        fig.text(
            0.045, 0.922,
            f"{len(res['growth_vectors'])} growable subpocket bay{'s' if len(res['growth_vectors']) != 1 else ''}  ·  "
            f"{len(res['solvent_exits'])} solvent / PROTAC exit{'s' if len(res['solvent_exits']) != 1 else ''}  ·  "
            f"{len(res['steric_walls'])} steric wall{'s' if len(res['steric_walls']) != 1 else ''} (< {res['steric_cutoff']:.1f} Å)  ·  "
            f"1 Å LIGSITE void grid",
            fontsize=5.8, color=charcoal, va='center',
        )
        fig.add_artist(Line2D([0.045, 0.968], [0.898, 0.898], transform=fig.transFigure, color=rule, lw=0.55))

        # Compact flat legend
        handles = [
            Patch(fc=col_grow, alpha=0.30, ec=col_grow, lw=0.8, label='Growable subpocket bay (depth Å · volume Å³)'),
            Patch(fc=col_exit, alpha=0.25, ec=col_exit, lw=0.8, ls='--', label='Solvent / PROTAC exit vector'),
            Patch(fc=col_wall, alpha=0.18, ec=col_wall, lw=0.8, hatch='////', label=f'Steric exclusion bumper (< {res["steric_cutoff"]:.1f} Å)'),
        ]
        fig.legend(
            handles=handles, loc='lower center', bbox_to_anchor=(0.50, 0.012),
            ncol=3, frameon=False, fontsize=5.5, handlelength=1.4, columnspacing=1.2,
            labelcolor=charcoal,
        )

        os.makedirs(os.path.dirname(os.path.abspath(output_file)), exist_ok=True)
        is_html_only = os.path.splitext(output_file)[1].lower() == '.html'
        if not is_html_only:
            fig.savefig(output_file, dpi=dpi, facecolor=paper)
            logger.info(f"Growth-vector & steric map saved to {output_file}")
        plt.close(fig)

    if interactive or is_html_only:
        html_path = output_file if is_html_only else os.path.splitext(output_file)[0] + '.html'
        _write_growth_html(html_path, main_title, res, dark)
    return output_file


def _write_growth_html(path, title, res, dark):
    esc = lambda s: _html.escape(str(s), quote=True)
    paper = '#12151A' if dark else '#FFFFFF'
    card = '#171C24' if dark else '#F8FAFC'
    ink = '#E5E7EB' if dark else '#222222'
    muted = '#94A3B8' if dark else '#424242'
    bdr = '#242B35' if dark else '#E2E8F0'

    g_rows = ''.join(
        f"<tr><td><b>{esc(g['atom_name'])}</b> ({esc(g['element'])})</td><td>Subpocket growth bay</td>"
        f"<td>{g['depth_A']:.1f} Å</td><td>{g['volume_A3']} Å³</td></tr>"
        for g in res['growth_vectors']
    ) + ''.join(
        f"<tr><td><b>{esc(e['atom_name'])}</b> ({esc(e['element'])})</td><td>Solvent / PROTAC exit</td>"
        f"<td>≥ {e['depth_A']:.1f} Å</td><td>Open solvent</td></tr>"
        for e in res['solvent_exits']
    )
    w_rows = ''.join(
        f"<tr><td><b>{esc(w['residue'])}</b> ({esc(w['prot_atom'])})</td><td>{esc(w['atom_name'])}</td>"
        f"<td>{w['distance']:.2f} Å</td><td>{'Tight (<3.3 Å)' if w['tight'] else 'Wall (<3.6 Å)'}</td></tr>"
        for w in res['steric_walls']
    )
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title>
<style>
  body{{margin:0;background:{paper};color:{ink};font:13px/1.5 "Helvetica Neue",Helvetica,Arial,sans-serif}}
  main{{max-width:980px;margin:0 auto;padding:24px 18px}}
  h1{{font-size:17px;margin:0 0 12px}} h2{{font-size:14px;margin:18px 0 8px;color:{muted}}}
  table{{width:100%;border-collapse:collapse;background:{card};border:1px solid {bdr}}}
  th,td{{padding:7px 10px;border-bottom:1px solid {bdr};text-align:left;font-size:12.5px}}
  th{{color:{muted};font-weight:600}}
</style></head><body><main>
<h1>{esc(title)}</h1>
<h2>Ranked Growth Vectors &amp; Solvent Exits</h2>
<table><thead><tr><th>Ligand Atom</th><th>Type</th><th>Probe Depth</th><th>Subpocket Volume</th></tr></thead>
<tbody>{g_rows or '<tr><td colspan="4">No growth vectors detected</td></tr>'}</tbody></table>
<h2>Tightest Steric Exclusion Walls (&lt; {res['steric_cutoff']:.1f} Å)</h2>
<table><thead><tr><th>Protein Residue</th><th>Ligand Atom</th><th>Distance</th><th>Status</th></tr></thead>
<tbody>{w_rows or '<tr><td colspan="4">No tight steric walls detected</td></tr>'}</tbody></table>
</main></body></html>"""
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page)
    logger.info(f"Interactive growth-vector report saved to {path}")
