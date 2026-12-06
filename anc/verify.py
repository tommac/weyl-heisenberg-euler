#!/usr/bin/env python3
"""Standalone verification suite for:
Weyl-Heisenberg clock-and-shift holonomy, modular Shoelace forms, and a non-homological
proof of Euler's polyhedron formula.

Uses only the Python 3 standard library (cmath, math, random) so that offline container
replay runs with zero external dependencies.
"""
import cmath
import math
import random


def get_cycles(perm):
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


def count_components(sigma, alpha):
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


def map_from_planar_coords(coords, edge_list):
    e_cnt = len(edge_list)
    d_len = 2 * e_cnt
    alpha = [0] * d_len
    v_darts = {v: [] for v in range(len(coords))}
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


def verify_expectation(name, sigma, alpha, n_mod):
    assert n_mod % 2 == 1
    inv2 = (n_mod + 1) // 2
    d_len = len(sigma)
    e_cnt = d_len // 2
    used = [False] * d_len
    dart_to_edge = {}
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

    assert len(flat_zn) == n_mod ** (e_cnt - f_cnt + c_cnt)
    pows = [cmath.exp(2j * math.pi * r / n_mod) for r in range(n_mod)]
    char_sum = 0.0 + 0.0j
    for a in flat_zn:
        for b in flat_zn:
            a_tot = 0
            for fc in f_cycs:
                k = len(fc)
                at = [(dart_to_edge[d][1] * a[dart_to_edge[d][0]]) % n_mod for d in fc]
                bt = [(dart_to_edge[d][1] * b[dart_to_edge[d][0]]) % n_mod for d in fc]
                f_sum = sum(
                    at[r] * bt[s] - bt[r] * at[s] for r in range(k) for s in range(r + 1, k)
                )
                a_tot = (a_tot + inv2 * f_sum) % n_mod
            char_sum += pows[a_tot]

    avg = char_sum / (len(flat_zn) ** 2)
    expected = float(n_mod) ** (chi - 2 * c_cnt)
    assert abs(avg - expected) < 1e-10, f"{name} failed: {avg} != {expected}"


def check_dual_cycle_telescoping(coords, edge_list, n_mod=3, max_cycles=40):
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

    adj_dual = {f: [] for f in range(f_cnt)}
    simple_cycles = []
    for d in range(d_len):
        f_from = dart_to_face[alpha[d]]
        f_to = dart_to_face[d]
        if f_from == f_to:
            if dart_to_edge[d][1] == +1:
                simple_cycles.append([d])
        else:
            adj_dual[f_from].append((f_to, d))

    for start_f in range(f_cnt):
        def dfs(cur_f, visited_f, path):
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

    def cyc_flow(cyc):
        arr = [0] * e_cnt
        for d in cyc:
            ei, sgn = dart_to_edge[d]
            arr[ei] = (arr[ei] + sgn) % n_mod
        return arr

    sel = simple_cycles[:max_cycles]
    checked = 0
    for c1 in sel:
        a = cyc_flow(c1)
        for c2 in sel:
            b = cyc_flow(c2)
            a_tot = 0
            for fc in f_cycs:
                k = len(fc)
                at = [(dart_to_edge[d][1] * a[dart_to_edge[d][0]]) % n_mod for d in fc]
                bt = [(dart_to_edge[d][1] * b[dart_to_edge[d][0]]) % n_mod for d in fc]
                f_sum = sum(
                    at[r] * bt[s] - bt[r] * at[s] for r in range(k) for s in range(r + 1, k)
                )
                a_tot = (a_tot + inv2 * f_sum) % n_mod
            assert a_tot == 0
            checked += 1
    return checked


def main():
    # 1. Exact integer check of cyclic invariance of A_f(a, b) when sum_r a_r = sum_r b_r = 0:
    rng = random.Random(202607)
    for k in range(3, 8):
        for _ in range(50):
            at = [rng.randint(-10, 10) for _ in range(k - 1)]
            bt = [rng.randint(-10, 10) for _ in range(k - 1)]
            at.append(-sum(at))
            bt.append(-sum(bt))
            s_orig = sum(at[r] * bt[s] - bt[r] * at[s] for r in range(k) for s in range(r + 1, k))
            at_r, bt_r = at[1:] + at[:1], bt[1:] + bt[:1]
            s_rot = sum(at_r[r] * bt_r[s] - bt_r[r] * at_r[s] for r in range(k) for s in range(r + 1, k))
            assert s_orig == s_rot
    print("[PASS] 1. Exact integer cyclic invariance of face Shoelace form verified.")

    # 2. Check Weyl matrix identities on C^N for N = 3, 5, 9:
    for n_mod in (3, 5, 9):
        inv2 = (n_mod + 1) // 2
        omega = cmath.exp(2j * math.pi / n_mod)

        def w_mat(p, q):
            m = [[0j] * n_mod for _ in range(n_mod)]
            for x in range(n_mod):
                y = (x + p) % n_mod
                m[y][x] = omega ** ((q * (x + inv2 * p)) % n_mod)
            return m

        for p1 in range(n_mod):
            for q1 in range(n_mod):
                wm = w_mat(p1, q1)
                tr_val = sum(wm[i][i] for i in range(n_mod)) / n_mod
                exp_tr = 1.0 if (p1 == 0 and q1 == 0) else 0.0
                assert abs(tr_val - exp_tr) < 1e-12

        # Multiplication law check
        m1, m2 = w_mat(1, 2), w_mat(2, 1)
        lhs = [[sum(m1[i][t] * m2[t][j] for t in range(n_mod)) for j in range(n_mod)] for i in range(n_mod)]
        pref = omega ** ((-inv2 * (1 * 1 - 2 * 2)) % n_mod)
        m3 = w_mat(3 % n_mod, 3 % n_mod)
        for i in range(n_mod):
            for j in range(n_mod):
                assert abs(lhs[i][j] - pref * m3[i][j]) < 1e-12

        # Completeness identity sum_{p,q} W(p,q)_{yx} W(-p,-q)_{vu} == N delta_{yu} delta_{vx}:
        mats_pos = [[w_mat(p, q) for q in range(n_mod)] for p in range(n_mod)]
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
                        assert abs(tot - target) < 1e-10
    print("[PASS] 2. Weyl clock-and-shift trace, multiplication, and completeness verified.")

    # 3. Theorem 1 expectation across planar, disconnected, and genus-g maps:
    coords_k4 = [(0.0, 0.0), (1.0, 0.0), (-0.5, 0.866), (-0.5, -0.866)]
    edges_k4 = [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3), (3, 1)]
    sig_k4, alp_k4 = map_from_planar_coords(coords_k4, edges_k4)

    coords_dumbbell = [(-2.0, 0.0), (-3.0, 1.0), (-3.0, -1.0), (2.0, 0.0), (3.0, 1.0), (3.0, -1.0)]
    edges_dumbbell = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 5), (5, 3)]
    sig_db, alp_db = map_from_planar_coords(coords_dumbbell, edges_dumbbell)

    for n_mod in (3, 5, 9):
        verify_expectation("Single loop (g=0)", [1, 0], [1, 0], n_mod)
        verify_expectation("Bridge K2 (g=0)", [0, 1], [1, 0], n_mod)
        verify_expectation("Disconnected 2 loops (c=2)", [1, 0, 3, 2], [1, 0, 3, 2], n_mod)
        verify_expectation("Torus bouquet (g=1)", [1, 2, 3, 0], [2, 3, 0, 1], n_mod)
    verify_expectation("Dumbbell bridge+cycles (g=0)", sig_db, alp_db, 3)
    verify_expectation("Planar K4 (g=0)", sig_k4, alp_k4, 3)
    verify_expectation(
        "Twisted K4 torus (g=1)",
        [1, 2, 0, 4, 5, 3, 7, 8, 6, 10, 11, 9],
        [3, 6, 9, 0, 8, 10, 1, 11, 4, 2, 5, 7],
        3,
    )
    verify_expectation("Genus-2 bouquet (g=2)", [1, 2, 3, 4, 5, 6, 7, 0], [2, 3, 0, 1, 6, 7, 4, 5], 3)
    print("[PASS] 3. Character expectation N^((V-E+F)-2c) verified across g = 0, 1, 2 and disconnected maps.")

    # 4. Pairwise midpoint telescoping on planar maps:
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
    total_pairs = (
        check_dual_cycle_telescoping(coords_dumbbell, edges_dumbbell, n_mod=3)
        + check_dual_cycle_telescoping(coords_k4, edges_k4, n_mod=3)
        + check_dual_cycle_telescoping(coords_cube, edges_cube, n_mod=3)
        + check_dual_cycle_telescoping(coords_oct, edges_oct, n_mod=3)
    )
    print(f"[PASS] 4. Verified {total_pairs} pairs of simple dual cycles: all A_tot == 0 mod 3.")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
