#!/usr/bin/env python3
"""Standalone verification suite for:
Weyl-Heisenberg clock-and-shift holonomy, modular Shoelace forms, and a non-homological
proof of Euler's polyhedron formula (v3.0.0).

Uses only the Python 3 standard library (cmath, fractions, math, platform, sys) with
explicit RuntimeError guards (never stripped under python3 -O) so that offline container
replay runs deterministically with zero external dependencies.
"""
from __future__ import annotations

import cmath
from fractions import Fraction
import math
import platform
import sys
from typing import Dict, Tuple

Poly = Dict[Tuple[int, ...], Fraction]


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def p_var(idx: int, nvars: int) -> Poly:
    m = [0] * nvars
    m[idx] = 1
    return {tuple(m): Fraction(1)}


def p_add(a: Poly, b: Poly, scale: int | Fraction = 1) -> Poly:
    s = Fraction(scale)
    out = dict(a)
    for m, c in b.items():
        nv = out.get(m, Fraction(0)) + s * c
        if nv == 0:
            out.pop(m, None)
        else:
            out[m] = nv
    return out


def p_sub(a: Poly, b: Poly) -> Poly:
    return p_add(a, b, -1)


def p_mul(a: Poly, b: Poly) -> Poly:
    if not a or not b:
        return {}
    out: Poly = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(x + y for x, y in zip(ma, mb))
            nv = out.get(m, Fraction(0)) + ca * cb
            if nv == 0:
                out.pop(m, None)
            else:
                out[m] = nv
    return out


def get_cycles(perm: list[int]) -> list[list[int]]:
    n = len(perm)
    vis = [False] * n
    cycs = []
    for d in range(n):
        if not vis[d]:
            c = []
            cur = d
            while not vis[cur]:
                vis[cur] = True
                c.append(cur)
                cur = perm[cur]
            cycs.append(c)
    return cycs


def count_components(sigma: list[int], alpha: list[int]) -> int:
    n = len(sigma)
    vis = [False] * n
    comps = 0
    for d in range(n):
        if not vis[d]:
            comps += 1
            stack = [d]
            vis[d] = True
            while stack:
                u = stack.pop()
                for nxt in (sigma[u], alpha[u]):
                    if not vis[nxt]:
                        vis[nxt] = True
                        stack.append(nxt)
    return comps


def map_from_planar_coords(coords: list[tuple[float, float]], edge_list: list[tuple[int, int]]):
    e_cnt = len(edge_list)
    d_len = 2 * e_cnt
    alpha = [0] * d_len
    v_darts: dict[int, list[tuple[float, int]]] = {v: [] for v in range(len(coords))}
    for idx, (u, v) in enumerate(edge_list):
        d1, d2 = 2 * idx, 2 * idx + 1
        alpha[d1], alpha[d2] = d2, d1
        ang_uv = math.atan2(coords[v][1] - coords[u][1], coords[v][0] - coords[u][0])
        ang_vu = math.atan2(coords[u][1] - coords[v][1], coords[u][0] - coords[v][0])
        v_darts[u].append((ang_uv, d1))
        v_darts[v].append((ang_vu, d2))
    sigma = [0] * d_len
    for _, lst in v_darts.items():
        lst.sort(key=lambda item: item[0])
        k = len(lst)
        for i in range(k):
            sigma[lst[i][1]] = lst[(i + 1) % k][1]
    return sigma, alpha


def mat_mul(A: list[list[complex]], B: list[list[complex]]) -> list[list[complex]]:
    n = len(A)
    return [[sum(A[i][t] * B[t][j] for t in range(n)) for j in range(n)] for i in range(n)]


def mat_pow(A: list[list[complex]], exp: int) -> list[list[complex]]:
    n = len(A)
    res = [[1.0 + 0.0j if i == j else 0.0j for j in range(n)] for i in range(n)]
    for _ in range(exp):
        res = mat_mul(res, A)
    return res


def verify_symbolic_shoelace_and_torus() -> None:
    # 1. Symbolic polynomial-ring proof of cyclic invariance of A_f(a, b) for k = 3..7:
    for k in range(3, 8):
        nv = 2 * (k - 1)
        at = [p_var(r, nv) for r in range(k - 1)]
        bt = [p_var(k - 1 + r, nv) for r in range(k - 1)]
        last_a: Poly = {}
        last_b: Poly = {}
        for r in range(k - 1):
            last_a = p_sub(last_a, at[r])
            last_b = p_sub(last_b, bt[r])
        at.append(last_a)
        bt.append(last_b)

        def shoelace_double(av: list[Poly], bv: list[Poly]) -> Poly:
            acc: Poly = {}
            for r in range(k):
                for s in range(r + 1, k):
                    acc = p_add(acc, p_sub(p_mul(av[r], bv[s]), p_mul(bv[r], av[s])))
            return acc

        orig = shoelace_double(at, bt)
        rot = shoelace_double(at[1:] + at[:1], bt[1:] + bt[:1])
        require(p_sub(orig, rot) == {}, f"Symbolic cyclic invariance failed at k={k}")

    # 2. Symbolic check of 1-vertex 2-loop torus form A_tot((a1,a2),(b1,b2)) = -(a1 b2 - b1 a2):
    a1, a2, b1, b2 = (p_var(i, 4) for i in range(4))
    at_tor = [a1, p_sub({}, a2), p_sub({}, a1), a2]
    bt_tor = [b1, p_sub({}, b2), p_sub({}, b1), b2]
    tor_sum: Poly = {}
    for r in range(4):
        for s in range(r + 1, 4):
            tor_sum = p_add(tor_sum, p_sub(p_mul(at_tor[r], bt_tor[s]), p_mul(bt_tor[r], at_tor[s])))
    expected_double = p_add({}, p_sub(p_mul(a1, b2), p_mul(b1, a2)), -2)
    require(tor_sum == expected_double, "Symbolic torus Shoelace determinant mismatch")
    print("[PASS] 1. Symbolic Q-ring cyclic invariance (3 <= k <= 7) and torus determinant verified.")


def verify_weyl_operators_and_factorization() -> None:
    max_err = 0.0
    for n_mod in (3, 5, 9):
        inv2 = (n_mod + 1) // 2
        omega = cmath.exp(2j * math.pi / n_mod)

        # Clock Z|x> = omega^x |x> and shift X|x> = |x + 1>:
        Z = [[omega**x if r == x else 0j for x in range(n_mod)] for r in range(n_mod)]
        X = [[1.0 + 0j if r == (x + 1) % n_mod else 0j for x in range(n_mod)] for r in range(n_mod)]

        # Verify Z X = omega X Z (and NOT X Z = omega Z X):
        ZX = mat_mul(Z, X)
        XZ = mat_mul(X, Z)
        for i in range(n_mod):
            for j in range(n_mod):
                err = abs(ZX[i][j] - omega * XZ[i][j])
                max_err = max(max_err, err)
                require(err < 1e-12, f"Z X = omega X Z failed at N={n_mod}")
        require(abs(XZ[1][0] - omega * ZX[1][0]) > 0.5, "Wrong commutation sign unexpectedly matched")

        def w_mat(p: int, q: int) -> list[list[complex]]:
            m = [[0j] * n_mod for _ in range(n_mod)]
            for x in range(n_mod):
                y = (x + p) % n_mod
                m[y][x] = omega ** ((q * (x + inv2 * p)) % n_mod)
            return m

        # Explicit regression test on |0> at p = q = 1:
        # W(1, 1)|0> = omega^{2^{-1}} |1> == omega^{-2^{-1}} Z X |0>
        w11 = w_mat(1, 1)
        fac11 = mat_mul(Z, X)
        pref11 = omega ** ((-inv2 * 1 * 1) % n_mod)
        require(
            abs(w11[1][0] - (omega**inv2)) < 1e-12 and abs(w11[1][0] - pref11 * fac11[1][0]) < 1e-12,
            f"Regression W(1,1)|0> = omega^(-2^-1) Z X |0> failed at N={n_mod}",
        )

        # Verify W(p, q) == omega^{-2^{-1} p q} Z^q X^p and trace filter for all (p, q):
        mats_pos = [[w_mat(p, q) for q in range(n_mod)] for p in range(n_mod)]
        for p1 in range(n_mod):
            Xp = mat_pow(X, p1)
            for q1 in range(n_mod):
                wm = mats_pos[p1][q1]
                ZqXp = mat_mul(mat_pow(Z, q1), Xp)
                pref = omega ** ((-inv2 * p1 * q1) % n_mod)
                for i in range(n_mod):
                    for j in range(n_mod):
                        err = abs(wm[i][j] - pref * ZqXp[i][j])
                        max_err = max(max_err, err)
                        require(err < 1e-11, f"Factorization W(p,q)=omega^(-pq/2)Z^q X^p failed at ({p1},{q1})")

                tr_val = sum(wm[i][i] for i in range(n_mod)) / n_mod
                exp_tr = 1.0 if (p1 == 0 and q1 == 0) else 0.0
                require(abs(tr_val - exp_tr) < 1e-12, "Trace filter failed")

        # Verify multiplication law across all pairs at N=3 and representative pairs at N=5, 9:
        pairs = [(p, q) for p in range(n_mod) for q in range(n_mod)] if n_mod == 3 else [(1, 2), (2, 1), (3 % n_mod, 4 % n_mod)]
        for p1, q1 in pairs:
            for p2, q2 in pairs:
                lhs = mat_mul(mats_pos[p1][q1], mats_pos[p2][q2])
                pref = omega ** ((-inv2 * (p1 * q2 - q1 * p2)) % n_mod)
                m3 = mats_pos[(p1 + p2) % n_mod][(q1 + q2) % n_mod]
                for i in range(n_mod):
                    for j in range(n_mod):
                        require(abs(lhs[i][j] - pref * m3[i][j]) < 1e-11, "Weyl multiplication law failed")

        # Verify completeness sum_{p,q} W(p,q)_{yx} W(-p,-q)_{vu} == N delta_{yu} delta_{vx}:
        for y in range(n_mod):
            for x in range(n_mod):
                for v in range(n_mod):
                    for u in range(n_mod):
                        tot = 0j
                        for p in range(n_mod):
                            pm = (-p) % n_mod
                            for q in range(n_mod):
                                qm = (-q) % n_mod
                                tot += mats_pos[p][q][y][x] * mats_pos[pm][qm][v][u]
                        target = float(n_mod) if (y == u and v == x) else 0.0
                        require(abs(tot - target) < 1e-10, "Weyl completeness failed")
    print(f"[PASS] 2. Z X = omega X Z, W(p,q) = omega^(-pq/2) Z^q X^p (incl. |0> at p=q=1), and completeness verified (max_err={max_err:.2e}).")


def verify_expectation(name: str, sigma: list[int], alpha: list[int], n_mod: int) -> None:
    require(n_mod % 2 == 1, "n_mod must be odd")
    inv2 = (n_mod + 1) // 2
    d_len = len(sigma)
    e_cnt = d_len // 2
    used = [False] * d_len
    dart_to_edge: dict[int, tuple[int, int]] = {}
    idx = 0
    for d in range(d_len):
        if not used[d]:
            used[d] = used[alpha[d]] = True
            dart_to_edge[d] = (idx, +1)
            dart_to_edge[alpha[d]] = (idx, -1)
            idx += 1

    phi = [sigma[alpha[d]] for d in range(d_len)]
    v_cnt = len(get_cycles(sigma))
    f_cycs = get_cycles(phi)
    f_cnt = len(f_cycs)
    c_cnt = count_components(sigma, alpha)
    chi = v_cnt - e_cnt + f_cnt

    flat_zn = []
    for code in range(n_mod**e_cnt):
        arr = []
        tmp = code
        for _ in range(e_cnt):
            arr.append(tmp % n_mod)
            tmp //= n_mod
        ok = True
        for fc in f_cycs:
            s = sum(dart_to_edge[d][1] * arr[dart_to_edge[d][0]] for d in fc) % n_mod
            if s != 0:
                ok = False
                break
        if ok:
            flat_zn.append(arr)

    require(len(flat_zn) == n_mod ** (e_cnt - f_cnt + c_cnt), f"{name}: circulation count mismatch")
    pows = [cmath.exp(2j * math.pi * r / n_mod) for r in range(n_mod)]
    char_sum = 0.0 + 0.0j
    for a in flat_zn:
        for b in flat_zn:
            a_tot = 0
            for fc in f_cycs:
                k = len(fc)
                at = [(dart_to_edge[d][1] * a[dart_to_edge[d][0]]) % n_mod for d in fc]
                bt = [(dart_to_edge[d][1] * b[dart_to_edge[d][0]]) % n_mod for d in fc]
                f_sum = sum(at[r] * bt[s] - bt[r] * at[s] for r in range(k) for s in range(r + 1, k))
                a_tot = (a_tot + inv2 * f_sum) % n_mod
            char_sum += pows[a_tot]

    avg = char_sum / (len(flat_zn) ** 2)
    expected = float(n_mod) ** (chi - 2 * c_cnt)
    require(abs(avg - expected) < 1e-10, f"{name} failed: {avg} != {expected}")


def check_local_region_labels_and_telescoping(
    coords: list[tuple[float, float]],
    edge_list: list[tuple[int, int]],
    n_mod: int = 3,
    max_cycles: int = 40,
) -> tuple[int, int]:
    """Verify BOTH A_tot(1_gamma1, 1_gamma2) == 0 AND the exact local face identity
    A_f(1_gamma1, b) == sum_{d in C_f} s(e(d)) b_tilde_d for the global region label s : E -> Z_3!
    """
    inv2 = (n_mod + 1) // 2
    sigma, alpha = map_from_planar_coords(coords, edge_list)
    d_len = len(sigma)
    e_cnt = d_len // 2
    dart_to_edge = {}
    for idx in range(e_cnt):
        dart_to_edge[2 * idx] = (idx, +1)
        dart_to_edge[2 * idx + 1] = (idx, -1)
    phi = [sigma[alpha[d]] for d in range(d_len)]
    f_cycs = get_cycles(phi)
    f_cnt = len(f_cycs)
    dart_to_face = {d: fid for fid, fc in enumerate(f_cycs) for d in fc}

    adj_dual: dict[int, list[tuple[int, int]]] = {f: [] for f in range(f_cnt)}
    simple_cycles: list[list[int]] = []
    for d in range(d_len):
        f_from = dart_to_face[alpha[d]]
        f_to = dart_to_face[d]
        if f_from == f_to:
            if dart_to_edge[d][1] == +1:
                simple_cycles.append([d])
        else:
            adj_dual[f_from].append((f_to, d))

    for start_f in range(f_cnt):
        def dfs(cur_f: int, visited_f: set[int], path: list[int]) -> None:
            for nxt_f, d_step in adj_dual[cur_f]:
                if nxt_f == start_f and len(path) >= 1:
                    cyc = list(path) + [d_step]
                    edges_used = {dart_to_edge[x][0] for x in cyc}
                    if len(edges_used) == len(cyc):
                        simple_cycles.append(cyc)
                elif nxt_f > start_f and nxt_f not in visited_f:
                    visited_f.add(nxt_f)
                    path.append(d_step)
                    dfs(nxt_f, visited_f, path)
                    path.pop()
                    visited_f.remove(nxt_f)
        dfs(start_f, {start_f}, [])

    def cyc_flow(cyc: list[int]) -> list[int]:
        arr = [0] * e_cnt
        for d in cyc:
            ei, sgn = dart_to_edge[d]
            arr[ei] = (arr[ei] + sgn) % n_mod
        return arr

    def build_region_labels(cyc: list[int]) -> list[int]:
        """Construct the global region label s : E -> Z_n from the local clockwise arcs at visited
        faces of cyc and propagate across unvisited faces in S^2 \\ gamma_1*, verifying global
        consistency (zero conflicts across S^2!).
        """
        cyc_edges = {dart_to_edge[d][0] for d in cyc}
        s_edge: dict[int, int] = {ei: (-inv2) % n_mod for ei in cyc_edges}
        # Map each visited face f to (d_in in C_f, d_exit = alpha(d_out) in C_f):
        in_dart: dict[int, int] = {}
        exit_dart: dict[int, int] = {}
        for d in cyc:
            f_head = dart_to_face[d]
            f_tail = dart_to_face[alpha[d]]
            in_dart[f_head] = d
            exit_dart[f_tail] = alpha[d]

        # Assign local left (0) and right (-1) labels at every visited face:
        for f_vis, d_in in in_dart.items():
            d_ex = exit_dart[f_vis]
            fc = f_cycs[f_vis]
            k = len(fc)
            idx_in = fc.index(d_in)
            # Rotate fc so d_in is last (index k - 1):
            rot = fc[idx_in + 1 :] + fc[: idx_in + 1]
            require(rot[-1] == d_in, "Rotation error")
            p_idx = rot.index(d_ex)  # 0 <= p_idx < k - 1
            for pos in range(k - 1):
                if pos == p_idx:
                    continue
                lbl = 0 if pos < p_idx else (-1) % n_mod
                ei = dart_to_edge[rot[pos]][0]
                if ei in s_edge:
                    require(s_edge[ei] == lbl, f"Region-label Jordan consistency conflict on edge {ei}")
                else:
                    s_edge[ei] = lbl

        # Propagate constant region labels across unvisited faces (connected components of S^2 \ gamma_1*):
        changed = True
        while changed:
            changed = False
            for fid, fc in enumerate(f_cycs):
                if fid in in_dart:
                    continue
                known = {s_edge[dart_to_edge[d][0]] for d in fc if dart_to_edge[d][0] in s_edge}
                require(len(known) <= 1, f"Unvisited face {fid} straddled two regions: {known}")
                if len(known) == 1:
                    val = next(iter(known))
                    for d in fc:
                        ei = dart_to_edge[d][0]
                        if ei not in s_edge:
                            s_edge[ei] = val
                            changed = True
        # Any isolated component with no boundary edges on visited faces (impossible when c=1 and cyc nonempty):
        require(len(s_edge) == e_cnt, f"Unlabeled edges remaining: {e_cnt - len(s_edge)}")
        return [s_edge[ei] for ei in range(e_cnt)]

    sel = simple_cycles[:max_cycles]
    pair_cnt = 0
    face_checks = 0
    for c1 in sel:
        a = cyc_flow(c1)
        s_lbl = build_region_labels(c1)
        for c2 in sel:
            b = cyc_flow(c2)
            a_tot = 0
            for fc in f_cycs:
                k = len(fc)
                at = [(dart_to_edge[d][1] * a[dart_to_edge[d][0]]) % n_mod for d in fc]
                bt = [(dart_to_edge[d][1] * b[dart_to_edge[d][0]]) % n_mod for d in fc]
                f_sum = sum(at[r] * bt[s] - bt[r] * at[s] for r in range(k) for s in range(r + 1, k))
                af_val = (inv2 * f_sum) % n_mod
                reg_val = sum(s_lbl[dart_to_edge[d][0]] * bt[idx] for idx, d in enumerate(fc)) % n_mod
                require(af_val == reg_val, f"Local face region formula mismatch: {af_val} != {reg_val}")
                face_checks += 1
                a_tot = (a_tot + af_val) % n_mod
            require(a_tot == 0, f"A_tot != 0 on planar cycle pair: {a_tot}")
            pair_cnt += 1
    return pair_cnt, face_checks


def verify_explicit_k4_example() -> None:
    coords_k4 = [(0.0, 0.0), (1.0, 0.0), (-0.5, math.sqrt(3.0) / 2.0), (-0.5, -math.sqrt(3.0) / 2.0)]
    edges_k4 = [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3), (3, 1)]
    sigma, alpha = map_from_planar_coords(coords_k4, edges_k4)
    phi = [sigma[alpha[d]] for d in range(12)]
    f_cycs = get_cycles(phi)
    require(f_cycs == [[0, 11, 5], [1, 2, 7], [3, 4, 9], [6, 8, 10]], f"Unexpected K4 face cycles: {f_cycs}")

    d2e = {2 * i: (i, +1) for i in range(6)} | {2 * i + 1: (i, -1) for i in range(6)}

    def flow(cyc: list[int]) -> list[int]:
        arr = [0] * 6
        for d in cyc:
            ei, sgn = d2e[d]
            arr[ei] = (arr[ei] + sgn) % 3
        return arr

    # gamma_1* = [1, 3, 5] (f0 -> f1 -> f2 -> f0), gamma_2* = [1, 6, 11] (f0 -> f1 -> f3 -> f0):
    a, b = flow([1, 3, 5]), flow([1, 6, 11])
    af_list = []
    for fc in f_cycs:
        at = [(d2e[d][1] * a[d2e[d][0]]) % 3 for d in fc]
        bt = [(d2e[d][1] * b[d2e[d][0]]) % 3 for d in fc]
        af = (2 * sum(at[r] * bt[s] - bt[r] * at[s] for r in range(3) for s in range(r + 1, 3))) % 3
        af_list.append(af)
    require(af_list == [1, 2, 0, 0] and sum(af_list) % 3 == 0, f"K4 example face values mismatch: {af_list}")


def main() -> None:
    print(f"Environment: Python {sys.version.split()[0]} on {platform.platform()}")
    verify_symbolic_shoelace_and_torus()
    verify_weyl_operators_and_factorization()

    coords_k4 = [(0.0, 0.0), (1.0, 0.0), (-0.5, 0.8660254037844386), (-0.5, -0.8660254037844386)]
    edges_k4 = [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3), (3, 1)]
    sig_k4, alp_k4 = map_from_planar_coords(coords_k4, edges_k4)

    coords_dumbbell = [(-2.0, 0.0), (-3.0, 1.0), (-3.0, -1.0), (2.0, 0.0), (3.0, 1.0), (3.0, -1.0)]
    edges_dumbbell = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 5), (5, 3)]
    sig_db, alp_db = map_from_planar_coords(coords_dumbbell, edges_dumbbell)

    tested_combos = []
    for n_mod in (3, 5, 9):
        for m_name, m_sig, m_alp in (
            ("SingleLoop(g=0)", [1, 0], [1, 0]),
            ("BridgeK2(g=0)", [0, 1], [1, 0]),
            ("TwoLoops(c=2)", [1, 0, 3, 2], [1, 0, 3, 2]),
            ("TorusBouquet(g=1)", [1, 2, 3, 0], [2, 3, 0, 1]),
        ):
            verify_expectation(m_name, m_sig, m_alp, n_mod)
            tested_combos.append(f"{m_name}@N={n_mod}")
    for m_name, m_sig, m_alp in (
        ("Dumbbell(g=0)", sig_db, alp_db),
        ("PlanarK4(g=0)", sig_k4, alp_k4),
        ("TwistedK4Torus(g=1)", [1, 2, 0, 4, 5, 3, 7, 8, 6, 10, 11, 9], [3, 6, 9, 0, 8, 10, 1, 11, 4, 2, 5, 7]),
        ("Genus2Bouquet(g=2)", [1, 2, 3, 4, 5, 6, 7, 0], [2, 3, 0, 1, 6, 7, 4, 5]),
    ):
        verify_expectation(m_name, m_sig, m_alp, 3)
        tested_combos.append(f"{m_name}@N=3")
    print(f"[PASS] 3. Exhaustive circulation expectation (tol=1e-10) verified on {len(tested_combos)} map-modulus runs: {', '.join(tested_combos)}.")

    coords_cube = [
        (-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0),
        (-0.4, -0.4), (0.4, -0.4), (0.4, 0.4), (-0.4, 0.4),
    ]
    edges_cube = [
        (0, 1), (1, 2), (2, 3), (3, 0),
        (4, 5), (5, 6), (6, 7), (7, 4),
        (0, 4), (1, 5), (2, 6), (3, 7),
    ]
    coords_oct = [(0.0, 2.0), (-1.732, -1.0), (1.732, -1.0), (0.0, -0.5), (0.433, 0.25), (-0.433, 0.25)]
    edges_oct = [
        (0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
        (0, 4), (0, 5), (1, 5), (1, 3), (2, 3), (2, 4),
    ]
    total_pairs = 0
    total_faces = 0
    per_map = []
    for m_lbl, c_pts, e_lst in (
        ("Dumbbell", coords_dumbbell, edges_dumbbell),
        ("K4", coords_k4, edges_k4),
        ("Cube", coords_cube, edges_cube),
        ("Octahedron", coords_oct, edges_oct),
    ):
        pc, fc = check_local_region_labels_and_telescoping(c_pts, e_lst, n_mod=3, max_cycles=40)
        total_pairs += pc
        total_faces += fc
        per_map.append(f"{m_lbl}:{pc}p/{fc}f")
    verify_explicit_k4_example()
    print(
        f"[PASS] 4. Disjoint region-label consistency (N=3, cycle_cap=40) verified across {total_faces} "
        f"face evaluations ({total_pairs} cycle pairs; {', '.join(per_map)}; K4=[1,2,0,0])."
    )
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
