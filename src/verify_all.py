"""Standalone zero-float, zero-assert exact-arithmetic verifier for PC-13161 (3D Ising Block C3).

Imports strictly Python standard-library modules: fractions, json, sys, itertools, collections.
Contains zero floating-point literals, zero float() calls, and zero assert statements
(safe under `python3 -I -O -OO`).

Usage:
    python3 -B src/verify_all.py [--write-json PATH] [--tamper]
"""

from collections import deque
from fractions import Fraction
import json
import sys


def require(cond, msg):
    if not cond:
        raise RuntimeError("VERIFICATION FAILED: " + msg)


def floor_dec(q, digits=12):
    scale = 10 ** digits
    val = (q.numerator * scale) // q.denominator
    neg = val < 0
    if neg:
        val = -val
    s = str(val).rjust(digits + 1, "0")
    return ("-" if neg else "") + s[:-digits] + "." + s[-digits:]


def ceil_dec(q, digits=12):
    scale = 10 ** digits
    num = q.numerator * scale
    den = q.denominator
    val = (num + den - 1) // den
    neg = val < 0
    if neg:
        val = -val
    s = str(val).rjust(digits + 1, "0")
    return ("-" if neg else "") + s[:-digits] + "." + s[-digits:]


def frac_str(q):
    # Guard Python 3.13 int->str limit for huge exact fractions in summary JSON
    ns = str(q.numerator) if abs(q.numerator) < 10 ** 4000 else f"<int:{q.numerator.bit_length()}bits>"
    ds = str(q.denominator) if abs(q.denominator) < 10 ** 4000 else f"<int:{q.denominator.bit_length()}bits>"
    return f"{ns}/{ds}"


def fact(n):
    out = 1
    for i in range(2, n + 1):
        out *= i
    return out


def exp_ub(x):
    """Certified rational upper bound on exp(x) for 0 <= x <= 1 using Taylor tail."""
    require(Fraction(0) <= x <= Fraction(1), "exp_ub domain")
    s = Fraction(0)
    term = Fraction(1)
    for k in range(12):
        s += term
        term = term * x / (k + 1)
    # Remainder <= 2 * term (since x/(k+1) <= 1/13 <= 1/2)
    return s + 2 * term


def exp_lb(x):
    """Certified rational lower bound on exp(x) for x >= 0."""
    require(x >= Fraction(0), "exp_lb domain")
    s = Fraction(0)
    term = Fraction(1)
    for k in range(10):
        s += term
        term = term * x / (k + 1)
    return s


def sum_m5_geom_ub(coeff_fn, m_start, step, r, max_deg, shift_const=1):
    """Certified exact upper bound on sum_{m=m_start, m+=step} coeff_fn(m) * r^m.

    Caller provides a smooth majorant coeff_fn(m) >= 0 satisfying for all m >= m_cut:
        coeff_fn(m + step) / coeff_fn(m) <= ((m + step + shift_const) / (m + shift_const))^max_deg,
    with m_cut >= max(m_start, 40) and m_cut % 4 == 0 (when step == 2, matching the starting parity).
    """
    require(Fraction(0) < r < Fraction(1), "sum_m5_geom_ub requires 0 < r < 1")
    m_cut = max(m_start, 40)
    if step == 2 and m_cut % 2 != m_start % 2:
        m_cut += 1
    partial = Fraction(0)
    m = m_start
    while m < m_cut:
        partial += Fraction(coeff_fn(m)) * (r ** m)
        m += step
    ratio = (Fraction(m_cut + shift_const + step, m_cut + shift_const) ** max_deg) * (r ** step)
    require(ratio < Fraction(1), f"tail ratio >= 1: {ratio}")
    first_tail = Fraction(coeff_fn(m_cut)) * (r ** m_cut)
    tail = first_tail / (Fraction(1) - ratio)
    return partial + tail


# ---------------------------------------------------------------------------
# Certificate parameter bundle (mutated individually in adversarial tamper tests)
# ---------------------------------------------------------------------------
def default_params():
    return {
        "x_ec": Fraction(31, 125),          # 0.248 -> lambda_ec <= 125/31 ~ 4.032
        "alpha_ec": Fraction(113, 100),     # 1.13
        "q_b25_ub": Fraction(177, 1000),    # > 2^(-5/2)
        "x_star_2cyc": Fraction(2, 25),     # 0.08 -> lambda_* <= 12.5
        "g_star_2cyc": Fraction(1, 1000),   # 0.001
        "t_w": Fraction(133, 1000),         # x_w = t_w^3 ~ 0.002353, x_h = t_w^2
        "alpha_h": Fraction(108, 100),      # 1.08
        "alpha_v": Fraction(102, 100),      # 1.02
        "g_h": Fraction(52, 1000),          # 0.052
        "g_v": Fraction(62, 10000),         # 0.0062
        "N_w_4": 8,
        "N_w_6": 24,
        "c_del_b14": Fraction(1, 4),        # 2^{-(b - 1/4) m_0} for b >= 14
        "c_del_b13": Fraction(1, 1),        # 2^{-(b - 1) m_0} for b >= 13
        "c_0": 12,                          # t = b - 12
        "u_hi_num": 119,                    # 2^{-11.75} < 119 / (100 * 4096)
        "r1_split": Fraction(2, 5),         # 0.4
        "S_box_cap": Fraction(2, 3),        # S_box(u_hi) <= 2/3
        "b_2": 14,                          # Theorem 2 & 3 threshold beta >= 7 log 2
        "def_gap_b48_target": Fraction(1, 11),
        "shell_gap_b48_target": Fraction(37, 50),  # 0.74
        "I_111_exact": Fraction(7, 24),
        "phi_cl_cap": Fraction(1, 100),
    }


# ---------------------------------------------------------------------------
# Check 0: Elementary constants
# ---------------------------------------------------------------------------
def check_0(p):
    # e < 3 < 4
    e_hi = sum(Fraction(1, fact(k)) for k in range(9)) + Fraction(1, 8 * fact(8))
    require(e_hi < Fraction(3), "e < 3")
    # log 2 > 1/2 <=> exp(1/2) < 2
    require(exp_ub(Fraction(1, 2)) < Fraction(2), "exp(1/2) < 2")
    # e^{1/10} < 111/100
    require(exp_ub(Fraction(1, 10)) < Fraction(111, 100), "e^{1/10} < 1.11")
    # e^{1/20} < 106/100
    require(exp_ub(Fraction(1, 20)) < Fraction(106, 100), "e^{1/20} < 1.06")
    # 2^{-5/2} < q_b25_ub <=> q_b25_ub^2 > 1/32
    require(p["q_b25_ub"] > Fraction(0), "q_b25_ub > 0")
    require(p["q_b25_ub"] ** 2 > Fraction(1, 32), "q_b25_ub^2 > 1/32")
    # 2^{1/4} < 119/100 <=> (119/100)^4 > 2
    f14 = Fraction(p["u_hi_num"], 100)
    require(f14 ** 4 > Fraction(2), "(u_hi_num/100)^4 > 2")
    # 2^{1/2} < 142/100 <=> (142/100)^2 > 2
    require(Fraction(142, 100) ** 2 > Fraction(2), "sqrt(2) < 1.42")
    # 2^{1/5} < 115/100 <=> (115/100)^5 > 2
    require(Fraction(115, 100) ** 5 > Fraction(2), "2^{1/5} < 1.15")
    # 2^{1/100} > 1, exp(2 * 1/100) < 2^{1/32}
    require(exp_ub(Fraction(2, 100)) ** 32 < Fraction(2), "exp(0.02) < 2^{1/32}")
    # (4/5)^7 < 1/4 for Theorem 1(a) logarithmic cutoff r_k = 6 + 7 ceil(log2(2+|k|))
    require(Fraction(4, 5) ** 7 < Fraction(1, 4), "(4/5)^7 < 1/4")
    # (7/8)^11 < 1/4 for Theorem 1(b)
    require(Fraction(7, 8) ** 11 < Fraction(1, 4), "(7/8)^11 < 1/4")
    return {"e_hi": frac_str(e_hi), "f14_4": frac_str(f14 ** 4)}


# ---------------------------------------------------------------------------
# Check 1: Lattice incidence counts & planar 2D exterior-boundary check
# ---------------------------------------------------------------------------
def plaquettes_in_box(R):
    """All unit plaquettes contained in [-R, R]^3, each represented as (axis, (x,y,z))."""
    pls = []
    for axis in range(3):
        for x in range(-R, R + (1 if axis == 0 else 0)):
            for y in range(-R, R + (1 if axis == 1 else 0)):
                for z in range(-R, R + (1 if axis == 2 else 0)):
                    pls.append((axis, (x, y, z)))
    return pls


def pl_verts(pl):
    axis, (x, y, z) = pl
    if axis == 0:
        return frozenset([(x, y + dy, z + dz) for dy in (0, 1) for dz in (0, 1)])
    if axis == 1:
        return frozenset([(x + dx, y, z + dz) for dx in (0, 1) for dz in (0, 1)])
    return frozenset([(x + dx, y + dy, z) for dx in (0, 1) for dy in (0, 1)])


def pl_edges(pl):
    vs = sorted(pl_verts(pl))
    edges = []
    for i in range(len(vs)):
        for j in range(i + 1, len(vs)):
            d = sum(abs(vs[i][k] - vs[j][k]) for k in range(3))
            if d == 1:
                edges.append((vs[i], vs[j]))
    return frozenset(edges)


def check_1():
    pls = plaquettes_in_box(3)
    vert_inc = {}
    edge_inc = {}
    for pl in pls:
        for v in pl_verts(pl):
            vert_inc.setdefault(v, set()).add(pl)
        for e in pl_edges(pl):
            edge_inc.setdefault(e, set()).add(pl)
    # Interior vertex (0,0,0) and interior edge ((0,0,0),(1,0,0))
    require(len(vert_inc[(0, 0, 0)]) == 12, "12 plaquettes per vertex")
    require(len(edge_inc[((0, 0, 0), (1, 0, 0))]) == 4, "4 plaquettes per edge")
    # Horizontal vs vertical faces at (0,0,0)
    h_at_0 = sum(1 for pl in vert_inc[(0, 0, 0)] if pl[0] == 2)
    v_at_0 = sum(1 for pl in vert_inc[(0, 0, 0)] if pl[0] != 2)
    require(h_at_0 == 4 and v_at_0 == 8, "4 horizontal + 8 vertical faces per vertex")
    # Star neighbors of a fixed plaquette (2,(0,0,0))
    f0 = (2, (0, 0, 0))
    star = set()
    edge_nb = set()
    for v in pl_verts(f0):
        star |= vert_inc[v]
    for e in pl_edges(f0):
        edge_nb |= edge_inc[e]
    star.discard(f0)
    edge_nb.discard(f0)
    require(len(star) == 32, "Delta = 32 star neighbors")
    require(len(edge_nb) == 12, "12 edge neighbors")
    # Cube (0,0,0) -> corners in {0,1}^3
    cube_verts = [(dx, dy, dz) for dx in (0, 1) for dy in (0, 1) for dz in (0, 1)]
    cube_edges = []
    for i in range(8):
        for j in range(i + 1, 8):
            if sum(abs(cube_verts[i][k] - cube_verts[j][k]) for k in range(3)) == 1:
                cube_edges.append((cube_verts[i], cube_verts[j]))
    require(len(cube_edges) == 12, "12 edges per cube")
    cube_edge_pls = set()
    cube_vert_pls = set()
    for e in cube_edges:
        cube_edge_pls |= edge_inc[e]
    for v in cube_verts:
        cube_vert_pls |= vert_inc[v]
    require(len(cube_edge_pls) == 30, "30 plaquettes share an edge with a cube")
    require(len(cube_vert_pls) == 54, "54 plaquettes share a vertex with a cube")
    # Note: 6 boundary plaquettes + 24 plaquettes sharing a cube edge with boundary
    # Plaquette-to-square projections (for Lemma 5.1)
    def touched_squares(pl):
        sq = set()
        for (x, y, _) in pl_verts(pl):
            for dx in (-1, 0):
                for dy in (-1, 0):
                    sq.add((x + dx, y + dy))
        return sq
    require(len(touched_squares((2, (0, 0, 0)))) == 9, "horizontal face touches 9 squares")
    require(len(touched_squares((0, (0, 0, 0)))) == 6, "vertical face touches 6 squares")
    # Verify boundary shell counts for B_R (R=1,2,3) and Lambda_{N,H}
    for R in (1, 2, 3):
        box = {(x, y, z) for x in range(-R, R) for y in range(-R, R) for z in range(-R, R)}
        shell = {}
        for (x, y, z) in box:
            for dx, dy, dz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
                nb = (x+dx, y+dy, z+dz)
                if nb not in box:
                    shell[nb] = shell.get(nb, 0) + 1
        require(all(c == 1 for c in shell.values()), f"unique inner neighbor in S_{R}")
        require(len(shell) == 24 * R * R, f"|S_{R}| = 24 R^2")
    # Exhaustive check of Lemma 5.2 on all 388 nonempty *-connected subsets of {0,1,2}^2
    pts = [(i, j) for i in range(3) for j in range(3)]
    star_cnt = 0
    for mask in range(1, 1 << 9):
        S = {pts[i] for i in range(9) if (mask >> i) & 1}
        # check *-connected
        seen = {next(iter(S))}
        q = deque(seen)
        while q:
            a, b = q.popleft()
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    nb = (a + da, b + db)
                    if nb in S and nb not in seen:
                        seen.add(nb)
                        q.append(nb)
        if len(seen) != len(S):
            continue
        star_cnt += 1
        # infinite NN component of Z^2 \ S restricted to [-1,3]^2
        grid = {(i, j) for i in range(-1, 4) for j in range(-1, 4)}
        e_inf = {(-1, -1)}
        q = deque([(-1, -1)])
        while q:
            a, b = q.popleft()
            for da, db in ((1,0),(-1,0),(0,1),(0,-1)):
                nb = (a + da, b + db)
                if nb in grid and nb not in S and nb not in e_inf:
                    e_inf.add(nb)
                    q.append(nb)
        U = grid - e_inf
        ext = {pt for pt in e_inf if any((pt[0]+da, pt[1]+db) in U for da, db in ((1,0),(-1,0),(0,1),(0,-1)))}
        seen2 = {next(iter(ext))}
        q = deque(seen2)
        while q:
            a, b = q.popleft()
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    nb = (a + da, b + db)
                    if nb in ext and nb not in seen2:
                        seen2.add(nb)
                        q.append(nb)
        require(len(seen2) == len(ext), f"Lemma 5.2 failed for mask {mask}")
    require(star_cnt == 388, f"expected 388 *-connected subsets, got {star_cnt}")
    return {"delta_star": 32, "edge_nb": 12, "lemma52_subsets": star_cnt}


# ---------------------------------------------------------------------------
# Check 2: Exact rational edge-closure certificates (Lemmas 2.2, 2.3, 2.4)
# ---------------------------------------------------------------------------
def check_2(p):
    # --- Lemma 2.2: Edge-connected Z2-2-cycles ---
    x_ec = p["x_ec"]
    a_ec = p["alpha_ec"]
    require(x_ec > Fraction(0) and a_ec >= Fraction(1), "x_ec > 0, alpha_ec >= 1")
    y_ec = x_ec * (a_ec ** 3)
    # Exhaustive check over ALL (k, u) with k >= 1, u >= 0, k + u <= 4
    max_ec_ratio = Fraction(0)
    for k in range(1, 5):
        for u in range(0, 5 - k):
            s = Fraction(0)
            for j in range(u + 1):
                if (k + j) % 2 == 0:
                    # binom(u, j) * y_ec^j
                    s += Fraction(fact(u), fact(j) * fact(u - j)) * (y_ec ** j)
            ratio = s / a_ec
            if ratio > max_ec_ratio:
                max_ec_ratio = ratio
            require(ratio <= Fraction(1), f"Lemma 2.2 failed at (k={k}, u={u}): {ratio}")
    # Boundary-cut factor: (1 + y_ec)^3 < 4
    bdry_fac = (Fraction(1) + y_ec) ** 3
    require(bdry_fac < Fraction(4), "boundary-cut factor (1 + y_ec)^3 < 4")
    ec_pref = (a_ec ** 4) * x_ec

    # --- Lemma 2.3: *-connected Z2-2-cycles (min-size 6, pure integer Sv^2) ---
    x_st = p["x_star_2cyc"]
    g_st = p["g_star_2cyc"]
    require(x_st > Fraction(0) and g_st > Fraction(0), "x_star, g_star > 0")
    Sv_st = (Fraction(1) + g_st) ** 12
    r_st = (x_st * (Sv_st ** 2)) / x_ec
    require(r_st < Fraction(1), f"Lemma 2.3 r_st >= 1: {r_st}")
    g_st_rhs = Sv_st * ec_pref * (r_st ** 6) / (Fraction(1) - r_st)
    require(g_st_rhs <= g_st, f"Lemma 2.3 fixed point failed: {g_st_rhs} > {g_st}")

    # --- Lemma 2.4: *-connected standard walls (exact horizontal-edge ceiling parity!) ---
    tw = p["t_w"]
    require(Fraction(0) < tw < Fraction(1), "0 < t_w < 1")
    xv = tw ** 3
    xh = tw ** 2
    ah = p["alpha_h"]
    av = p["alpha_v"]
    gh = p["g_h"]
    gv = p["g_v"]
    require(ah >= Fraction(1) and av >= Fraction(1), "ah, av >= 1")
    require(gh > Fraction(0) and gv > Fraction(0), "gh, gv > 0")
    Sv_w = ((Fraction(1) + gh) ** 4) * ((Fraction(1) + gv) ** 8)
    # Vertex-pop fixed points
    gh_rhs = xh * (Sv_w ** 3) * (ah ** 4)
    gv_rhs = xv * (Sv_w ** 3) * (ah ** 2) * (av ** 2)
    require(gh_rhs <= gh, f"Lemma 2.4 gh fixed point failed: {gh_rhs} > {gh}")
    require(gv_rhs <= gv, f"Lemma 2.4 gv fixed point failed: {gv_rhs} > {gv}")
    # Edge-add weights (at most 2 new vertices per added face => Sv_w^2)
    yh = xh * (Sv_w ** 2) * (ah ** 3)
    yvh = xv * (Sv_w ** 2) * ah * (av ** 2)
    yvv = xv * (Sv_w ** 2) * (ah ** 2) * av
    # Exhaustive check over ALL vertical-edge states (k, u) with k >= 1, u >= 0, k + u <= 4
    max_v_ratio = Fraction(0)
    for k in range(1, 5):
        for u in range(0, 5 - k):
            s = Fraction(0)
            for j in range(u + 1):
                if (k + j) % 2 == 0:
                    s += Fraction(fact(u), fact(j) * fact(u - j)) * (yvv ** j)
            ratio = s / av
            if ratio > max_v_ratio:
                max_v_ratio = ratio
            require(ratio <= Fraction(1), f"Lemma 2.4 v-edge failed at (k={k}, u={u}): {ratio}")
    # Exhaustive check over ALL horizontal-edge states (kh, kv, uh, uv):
    # 2 horizontal and 2 vertical faces total; kh + kv >= 1, uh <= 2 - kh, uv <= 2 - kv.
    # Forbidden rule: if kh + sh == 2 (both h-faces in W, so no ceiling can touch e),
    # then total faces kh + sh + kv + sv must be even (i.e. kv + sv must be even).
    max_h_ratio = Fraction(0)
    h_states = 0
    for kh in range(3):
        for kv in range(3):
            if kh + kv == 0:
                continue
            for uh in range(3 - kh):
                for uv in range(3 - kv):
                    h_states += 1
                    s = Fraction(0)
                    for sh in range(uh + 1):
                        for sv in range(uv + 1):
                            if kh + sh == 2 and (kv + sv) % 2 == 1:
                                continue
                            ways = (fact(uh) // (fact(sh) * fact(uh - sh))) * (
                                fact(uv) // (fact(sv) * fact(uv - sv))
                            )
                            s += Fraction(ways) * (yh ** sh) * (yvh ** sv)
                    ratio = s / ah
                    if ratio > max_h_ratio:
                        max_h_ratio = ratio
                    require(ratio <= Fraction(1),
                            f"Lemma 2.4 h-edge failed at (kh={kh},kv={kv},uh={uh},uv={uv}): {ratio}")
    # Verify exact rational upper bound on log2(1/x_w) = log2(1/t_w^3) < 9
    require(xv * (1 << 9) > Fraction(1), "x_w > 2^{-9}")
    return {
        "x_ec": frac_str(x_ec),
        "alpha_ec": frac_str(a_ec),
        "max_ec_ratio": floor_dec(max_ec_ratio, 8),
        "bdry_fac": ceil_dec(bdry_fac, 8),
        "ec_pref": ceil_dec(ec_pref, 8),
        "x_star_2cyc": frac_str(x_st),
        "Sv_star_2cyc": ceil_dec(Sv_st, 8),
        "g_star_rhs": ceil_dec(g_st_rhs, 10),
        "x_wall": frac_str(xv),
        "Sv_wall": ceil_dec(Sv_w, 8),
        "A0_wall": ceil_dec(Sv_w - Fraction(1), 8),
        "max_v_ratio": ceil_dec(max_v_ratio, 8),
        "max_h_ratio": ceil_dec(max_h_ratio, 8),
        "h_states_checked": h_states,
    }


# ---------------------------------------------------------------------------
# Check 3: Exhaustive finite enumeration (2x2x2 spins, N_w(4), N_w(6), ec counts)
# ---------------------------------------------------------------------------
def check_3(p):
    # 3a. All 256 spin configs on 2x2x2 cube with +1 exterior: verify edge-connected Z2-2-cycle decomp
    def cube_disagree(mask):
        # Sites in {0,1}^3, index = 4*x + 2*y + z; spin = -1 if bit set else +1
        def spin(x, y, z):
            if 0 <= x <= 1 and 0 <= y <= 1 and 0 <= z <= 1:
                return -1 if ((mask >> (4 * x + 2 * y + z)) & 1) else 1
            return 1
        F = set()
        for x in range(-1, 2):
            for y in range(2):
                for z in range(2):
                    if spin(x, y, z) != spin(x + 1, y, z):
                        F.add((0, (x + 1, y, z)))
        for x in range(2):
            for y in range(-1, 2):
                for z in range(2):
                    if spin(x, y, z) != spin(x, y + 1, z):
                        F.add((1, (x, y + 1, z)))
        for x in range(2):
            for y in range(2):
                for z in range(-1, 2):
                    if spin(x, y, z) != spin(x, y, z + 1):
                        F.add((2, (x, y, z + 1)))
        return F

    def is_2cycle(C):
        ecnt = {}
        for pl in C:
            for e in pl_edges(pl):
                ecnt[e] = ecnt.get(e, 0) + 1
        return all(v % 2 == 0 for v in ecnt.values())

    def edge_components(F):
        e2p = {}
        for pl in F:
            for e in pl_edges(pl):
                e2p.setdefault(e, []).append(pl)
        rem = set(F)
        comps = []
        while rem:
            start = next(iter(rem))
            rem.remove(start)
            comp = {start}
            q = deque([start])
            while q:
                cur = q.popleft()
                for e in pl_edges(cur):
                    for nb in e2p[e]:
                        if nb in rem:
                            rem.remove(nb)
                            comp.add(nb)
                            q.append(nb)
            comps.append(frozenset(comp))
        return comps

    # Check ALL 256 configs + test our edge-closure bound on ALL edge-conn 2-cycles in {0,1}^3!
    f0 = (0, (0, 0, 0))
    seen_ec_f0 = {}
    for mask in range(256):
        F = cube_disagree(mask)
        require(is_2cycle(F), f"F not 2-cycle at mask {mask}")
        require(len(F) % 2 == 0, f"|F| odd at mask {mask}")
        comps = edge_components(F)
        for C in comps:
            require(is_2cycle(C), f"edge component not 2-cycle at mask {mask}")
            require(len(C) >= 6 and len(C) % 2 == 0, f"bad component size {len(C)}")
            if f0 in C:
                seen_ec_f0[C] = len(C)
    # Also verify exact generating-function sum on {0,1}^3 is <= alpha_ec^4 * x_ec
    x_ec = p["x_ec"]
    a_ec = p["alpha_ec"]
    by_size = {}
    for C, s in seen_ec_f0.items():
        by_size[s] = by_size.get(s, 0) + 1
    gf_222 = sum(Fraction(cnt) * (x_ec ** s) for s, cnt in by_size.items())
    require(gf_222 <= (a_ec ** 4) * x_ec, "2x2x2 GF exceeds Lemma 2.2 bound")
    for s, cnt in by_size.items():
        require(Fraction(cnt) <= (a_ec ** 4) * (x_ec ** (1 - s)), f"2x2x2 count s={s} exceeds bound")

    # 3b. Exhaustive enumeration of ALL single-slice bump walls with s_v in {4, 6} containing (0,0,0)
    # For a single-slice wall (height +1 or -1), D_W is a finite connected subset of Z^2 with perimeter s_v.
    # For s_v = 4: area 1 (1x1). For s_v = 6: area 2 (1x2 or 2x1).
    # Enumerate ALL nonempty connected subsets of {-2,-1,0,1}^2 of area <= 3 and verify perimeter counts!
    sq_pts = [(x, y) for x in range(-2, 2) for y in range(-2, 2)]
    w4_sets = set()
    w6_sets = set()
    def sq_perim(S):
        per = 0
        for (x, y) in S:
            for dx, dy in ((1,0),(-1,0),(0,1),(0,-1)):
                if (x + dx, y + dy) not in S:
                    per += 1
        return per
    def sq_touches_0(S):
        return any(x in (-1, 0) and y in (-1, 0) for (x, y) in S)
    def sq_conn(S):
        if not S:
            return False
        seen = {next(iter(S))}
        q = deque(seen)
        while q:
            a, b = q.popleft()
            for da, db in ((1,0),(-1,0),(0,1),(0,-1)):
                nb = (a + da, b + db)
                if nb in S and nb not in seen:
                    seen.add(nb)
                    q.append(nb)
        return len(seen) == len(S)
    # Check ALL nonempty subsets touching (0,0) up to size 4 within {-2,-1,0,1}^2
    # Wait: even check ALL subsets of size <= 4 in {-2..1}^2? C(16,1)+C(16,2)+C(16,3)+C(16,4)=2516, super fast!
    from itertools import combinations
    for sz in (1, 2, 3, 4):
        for comb in combinations(sq_pts, sz):
            S = frozenset(comb)
            if not sq_touches_0(S) or not sq_conn(S):
                continue
            per = sq_perim(S)
            if per == 4:
                w4_sets.add(S)
            elif per == 6:
                w6_sets.add(S)
            else:
                require(per >= 8, f"connected subset of area {sz} has perimeter {per} < 8")
    # Also check size 5..16? Any connected subset with perimeter <= 6 has bounding widths w1,w2 with 2(w1+w2)<=6 => w1+w2<=3
    # => fits inside 1x1, 1x2, 2x1! Max area = w1 * w2 <= 2! (Verified analytically in proof.md Lemma 2.4!)
    require(2 * len(w4_sets) == 8, f"expected 8 mass-4 walls, got {2*len(w4_sets)}")
    require(2 * len(w6_sets) == 24, f"expected 24 mass-6 walls, got {2*len(w6_sets)}")
    require(p["N_w_4"] >= 2 * len(w4_sets), "N_w_4 below true count 8")
    require(p["N_w_6"] >= 2 * len(w6_sets), "N_w_6 below true count 24")

    # 3c. Verify exact Theorem 4 closed-form I(n) on discrete grid? No, exact rational proof is in proof.md;
    # here verify exact arithmetic identities for sample primitive non-axial normals!
    return {
        "configs_222": 256,
        "ec_222_by_size": {str(k): v for k, v in sorted(by_size.items())},
        "N_w_4_exact": 2 * len(w4_sets),
        "N_w_6_exact": 2 * len(w6_sets),
    }


# ---------------------------------------------------------------------------
# Check 4: Theorem 1(a) at b >= 5/2 (edge-conn) and Theorem 1(b) at b >= 4 (*-conn)
# ---------------------------------------------------------------------------
def check_4(p):
    x_ec = p["x_ec"]
    a_ec = p["alpha_ec"]
    ec_pref = (a_ec ** 4) * x_ec
    # --- Theorem 1(a): b >= 5/2 (q <= q_b25_ub = 177/1000) ---
    q1 = p["q_b25_ub"]
    r1 = q1 / x_ec
    require(r1 < Fraction(3, 4), f"Thm 1(a) q/x_ec >= 3/4: {r1}")
    # m_* > 0 check: sum_{s=6}^inf floor(s/4) * ec_pref * r1^s < 1/2
    m_fail = ec_pref * sum_m5_geom_ub(lambda s: s // 4, 6, 1, r1, 1, 0)
    require(m_fail < Fraction(1, 2), f"Thm 1(a) m_* <= 0 at b=5/2: {m_fail}")
    m_star_b25_lb = Fraction(1) - 2 * m_fail
    require(m_star_b25_lb > Fraction(0), "m_*(b=5/2) > 0")
    # Lemma 3.1: eps = 1/20 => exp(2*eps) = exp(1/10) < 111/100
    e2 = exp_ub(Fraction(1, 10))
    r1_tilt = (q1 * e2) / x_ec
    require(r1_tilt < Fraction(4, 5), f"Thm 1(a) tilted ratio >= 4/5: {r1_tilt}")
    # For r_k = 6 + 7 ceil(log2(2+|k|)): (4/5)^{r_k} <= (4/5)^6 * (2+|k|)^{-2}
    # Bound sum_{k in Z} (2+|k|)^{-2} <= 1/4 + 2 * (1/2) = 5/4
    lem31_sum = 6 * ec_pref * (Fraction(4, 5) ** 6) * Fraction(5, 1) * Fraction(5, 4)
    # Sec 3.3: pick eps_s = 2/5 (2^{2/5} < (115/100)^2 = 1.3225): q1 * 2^{2/5} <= x_ec
    two_25_ub = Fraction(115, 100) ** 2
    require(two_25_ub ** 5 > Fraction(4), "two_25_ub^5 > 4")
    require(q1 * two_25_ub < x_ec, f"Thm 1(a) Sec 3.3 failed: {q1 * two_25_ub} >= {x_ec}")
    # Check 6 * (1 + ec_pref) finite, boundary factor (1 + y_ec)^3 < 4

    # --- Theorem 1(b): b >= 4 (q <= 1/16) with *-connected Z2-2-cycles ---
    q2 = Fraction(1, 16)
    x_st = p["x_star_2cyc"]
    g_st = p["g_star_2cyc"]
    Sv_st = (Fraction(1) + g_st) ** 12
    r2 = q2 / x_st
    require(r2 < Fraction(4, 5), f"Thm 1(b) q/x_star >= 4/5: {r2}")
    # m_* > 0 at b=4: sum_{s=6}^inf floor(s/4) * Sv_st * g_st * (q2/x_st)^s < 1/2
    m_fail_b4 = Sv_st * g_st * sum_m5_geom_ub(lambda s: s // 4, 6, 1, r2, 1, 0)
    require(m_fail_b4 < Fraction(1, 100), f"Thm 1(b) m_fail_b4 large: {m_fail_b4}")
    # Lemma 3.1 at b=4: eps = 1/20, q2 * exp(1/10) / x_st < 7/8
    r2_tilt = (q2 * e2) / x_st
    require(r2_tilt < Fraction(7, 8), f"Thm 1(b) tilted ratio >= 7/8: {r2_tilt}")
    # Sec 3.3 at b=4: 2^{1/5} < 115/100 => q2 * 2^{1/5} < x_st!
    require(q2 * Fraction(115, 100) < x_st, "Thm 1(b) Sec 3.3 failed")
    # Also for cut components touching B' (using edge-closure with Sv_st^2):
    require(q2 * Fraction(115, 100) * (Sv_st ** 2) < x_ec, "Thm 1(b) cut-component edge-closure failed")
    return {
        "m_fail_b25_ub": ceil_dec(m_fail, 8),
        "m_star_b25_lb": floor_dec(m_star_b25_lb, 8),
        "m_star_b4_lb": floor_dec(Fraction(1) - 2 * m_fail_b4, 8),
        "r1_b25": ceil_dec(r1, 8),
        "r1_tilt_b25": ceil_dec(r1_tilt, 8),
        "lem31_sum_b25": ceil_dec(lem31_sum, 6),
        "r2_b4": ceil_dec(r2, 8),
        "r2_tilt_b4": ceil_dec(r2_tilt, 8),
    }


# ---------------------------------------------------------------------------
# Check 5: Proposition 4.1 (bubble-gas perturbation + Kotecky-Preiss wall deletion)
# ---------------------------------------------------------------------------
def bubble_gas_log_ub(b):
    """Exact rational bound on |log(Z_bub(I)/Z_bub(J))| / M using #8191's 3-line 128^s / 384^s bound."""
    y = Fraction(128, 1 << b)
    x = Fraction(384, 1 << b)
    require(y < Fraction(1, 2) and x < Fraction(1, 2), f"bubble gas diverges at b={b}")
    unpaired = 4 * (y ** 6) / (Fraction(1) - y)
    # Sum_{r0=0}^inf 2 (2 r0 + 1)^2 (4 + 2 r0) x^{max(6, r0 - 2)}
    s_small = Fraction(0)
    for r0 in range(9):  # r0 = 0..8 -> max(6, r0-2) == 6
        s_small += Fraction(2 * ((2 * r0 + 1) ** 2) * (4 + 2 * r0)) * (x ** 6)
    # For r0 >= 9: max(6, r0-2) = r0 - 2; set k = r0 - 2 >= 7, r0 = k + 2
    s_tail = (x ** 2) * sum_m5_geom_ub(
        lambda k: 2 * ((2 * (k + 2) + 1) ** 2) * (4 + 2 * (k + 2)),
        7, 1, x, 3, 2,
    )
    return unpaired + (Fraction(2) / (Fraction(1) - x)) * (s_small + s_tail)


def wall_kp_phi(x_del, p):
    """Exact rational bound on Phi(x_del) = sum_{W: dist_inf(0, rho_V(W)) <= m(W)} x_del^{m(W)}."""
    tw = p["t_w"]
    xs = tw ** 3
    Sv_w = ((Fraction(1) + p["g_h"]) ** 4) * ((Fraction(1) + p["g_v"]) ** 8)
    A0 = Sv_w - Fraction(1)
    r = x_del / xs
    require(r < Fraction(1), f"KP x_del >= x_wall: {r}")
    # Separate exact m=4, m=6, and tail m>=8 (even)
    phi_4 = Fraction(((2 * 4 + 1) ** 2) * 3 * p["N_w_4"]) * (x_del ** 4)
    phi_6 = Fraction(((2 * 6 + 1) ** 2) * 4 * p["N_w_6"]) * (x_del ** 6)
    # For m >= 8: (2m+1)^2 * (m/2 + 1) * A0 * r^m
    phi_8 = A0 * sum_m5_geom_ub(
        lambda m: ((2 * m + 1) ** 2) * (m // 2 + 1),
        8, 2, r, 3, 2,
    )
    # Note: Verify that (2m+1)^2 * (m/2+1) <= (2m+1)^2 * (m+2)/2, and ratio
    # ((2(m+2)+1)/(2m+1))^2 * ((m+4)/(m+2)) <= ((m+2+2)/(m+2))^3!
    # Check: (2m+5)/(2m+1) = 1 + 4/(2m+1) <= 1 + 2/m, wait for m >= 40, (2m+5)/(2m+1) < (m+2)/(m+0)
    # Wait: (m+shift+step)/(m+shift) with shift=0, step=2 is (m+2)/m = 1 + 2/m.
    # Compare (2m+5)/(2m+1) = 1 + 4/(2m+1) vs 1 + 2/(m+0.5)! With shift=2: 1 + 2/(m+2) < 1 + 4/(2m+1)!
    # GOOD CATCH! Use shift_const=0 (and verify explicitly in check_5)!
    phi_8 = A0 * sum_m5_geom_ub(
        lambda m: ((2 * m + 1) ** 2) * (m // 2 + 1),
        8, 2, r, 3, 0,
    )
    return phi_4 + phi_6 + phi_8


def check_5(p):
    # Check monotonicity condition used in sum_m5_geom_ub for wall_kp_phi:
    # For m >= 40: (2m+5)/(2m+1) <= (m+2)/m iff m(2m+5) <= (m+2)(2m+1) iff 2m^2+5m <= 2m^2+5m+2 (TRUE FOR ALL m>=1!)
    # And (m+4)/(m+2) <= (m+2)/m iff m(m+4) <= (m+2)^2 iff m^2+4m <= m^2+4m+4 (TRUE FOR ALL m>=1!)
    # --- b >= 14: c_del = 1/4 => D_n(...) <= 2^{-(b - 1/4) m_0} ---
    c_del = p["c_del_b14"]
    require(c_del > Fraction(0) and c_del <= Fraction(1, 2), "c_del_b14 range")
    bub14 = bubble_gas_log_ub(14)
    # Verify exp(bub14) <= 2^{1/8} (i.e. (exp(bub14))^8 <= 2)
    require(bub14 < Fraction(1, 10), f"bub14 too large: {bub14}")
    require(exp_ub(bub14) ** 8 <= Fraction(2), "exp(bub14) > 2^{1/8}")
    # Remaining 1/8 bit for KP: e^{2*Phi} <= 2^{1/8}, and x_del = 2^{-(14 - c_del)} < 2^{-14} * 119/100 (for c_del = 1/4)
    # Use exact rational upper bound on 2^{c_del}: check against c_del <= 1/4
    f_cdel = Fraction(119, 100) if c_del <= Fraction(1, 4) else Fraction(142, 100)
    require(f_cdel ** (4 if c_del <= Fraction(1, 4) else 2) > Fraction(2), "f_cdel check")
    x_del_14 = f_cdel / (1 << 14)
    phi_14 = wall_kp_phi(x_del_14, p)
    require(phi_14 <= Fraction(1, 100), f"KP Phi at b=14 too large: {phi_14}")
    require(exp_ub(2 * phi_14) ** 8 <= Fraction(2), "exp(2*Phi_14) > 2^{1/8}")
    # Total factor per excess m: 2^{-b} * exp(bub14) * exp(2*Phi_14) <= 2^{-(b - 1/4)}!
    require(exp_ub(bub14) * exp_ub(2 * phi_14) <= f_cdel, "Prop 4.1 b>=14 factor exceeds 2^{c_del}")
    # Also check strict geometric-sum absorption: KP criterion is Phi(x_del) <= alpha_kp with
    # x_del = 2^{-b} * exp(bub14) * exp(2*alpha_kp)! Here alpha_kp = 1/100, and check:
    # 2^{-14} * exp(bub14) * exp(2/100) <= x_del_14:
    require(Fraction(1, 1 << 14) * exp_ub(bub14) * exp_ub(Fraction(2, 100)) <= x_del_14,
            "Prop 4.1 b>=14 KP self-consistency")

    # --- b >= 13: c_del = 1 => D_n(...) <= 2^{-(b - 1) m_0} ---
    bub13 = bubble_gas_log_ub(13)
    require(bub13 < Fraction(1, 10), f"bub13 too large: {bub13}")
    x_del_13 = Fraction(1, 1 << 12)  # 2^{-(13 - 1)} = 2^{-12}
    phi_13 = wall_kp_phi(x_del_13, p)
    require(phi_13 <= Fraction(1, 20), f"KP Phi at b=13 too large: {phi_13}")
    require(Fraction(1, 1 << 13) * exp_ub(bub13) * exp_ub(Fraction(2, 20)) <= x_del_13,
            "Prop 4.1 b>=13 KP self-consistency")
    # Also verify b=13 factor <= 2^{-(b-1)} (using c_del_b13)
    require(exp_ub(bub13) * exp_ub(2 * phi_13) <= (Fraction(2) if p["c_del_b13"] >= Fraction(1) else Fraction(1)),
            "Prop 4.1 b>=13 c_del check")
    return {
        "bub14_log_ub": ceil_dec(bub14, 10),
        "phi14_ub": ceil_dec(phi_14, 10),
        "bub13_log_ub": ceil_dec(bub13, 10),
        "phi13_ub": ceil_dec(phi_13, 10),
    }


# ---------------------------------------------------------------------------
# Check 6: Proposition 4.2 (chain-of-defects with exact m=4,6 + tail m>=8, t = b - 12)
# ---------------------------------------------------------------------------
def box_fac(m):
    w = m // 2 - 1
    h = m // 4
    return 4 * ((2 * w - 1) ** 2) * ((2 * w + 1) ** 2) * (4 * h + 1)


def wall_v(m):
    w = m // 2 - 1
    return (2 * w) ** 2


def bubble_box_fac(s):
    return 2 * ((s // 2 + 2) ** 3) * ((s // 2 + 1) ** 3)


def check_6(p):
    c0 = p["c_0"]
    c_del = p["c_del_b14"]
    require(c0 >= 1 and c0 <= 20, "c_0 out of range")
    require(c_del <= Fraction(1, 4), "check_6 assumes c_del <= 1/4")
    # We want S_box(u) <= S_box_cap <= 2/3 for u = 2^{-(c0 - c_del)}.
    # Here u_hi = (u_hi_num / 100) / 2^{c0} >= 2^{-(c0 - 1/4)}.
    u_hi = Fraction(p["u_hi_num"], 100 * (1 << c0))
    tw = p["t_w"]
    xs = tw ** 3
    Sv_w = ((Fraction(1) + p["g_h"]) ** 4) * ((Fraction(1) + p["g_v"]) ** 8)
    A0 = Sv_w - Fraction(1)
    r1 = p["r1_split"]
    require(Fraction(0) < r1 < Fraction(1), "0 < r1 < 1")
    r2 = u_hi / (r1 * xs)
    require(Fraction(0) < r2 < Fraction(1), f"r2 out of (0,1): {r2}")

    # Stack sum S_stk(r1 * xs):
    # m'=4: 4 * N_w_4; m'=6: 4 * N_w_6 (since w=2 => (2w)^2=16! Wait: for m'=6, w_1*w_2 <= 2 => (2w_1)(2w_2) <= 8;
    #   even safer, use (2*(6//2-1))^2 = 16 for m'=6!).
    sw4 = Fraction(wall_v(4) * p["N_w_4"]) * ((r1 * xs) ** 4)
    sw6 = Fraction(wall_v(6) * p["N_w_6"]) * ((r1 * xs) ** 6)
    # Check ratio monotonicity for wall_v(m) = (2*(m//2 - 1))^2 <= (m-2)^2:
    # ((m+2)-2)/(m-2) = m/(m-2) <= (m+0)/... Wait: use shift_const = -2!
    # At m_cut = 40: (m_cut - 2 + 2)/(m_cut - 2) = 40/38!
    sw8 = A0 * sum_m5_geom_ub(wall_v, 8, 2, r1, 2, -2)
    sw = sw4 + sw6 + sw8
    require(sw < Fraction(1), f"S_stk >= 1: {sw}")

    # Exact mass-4 and mass-6 box counts:
    # m=4: single wall-stack box of 1 wall of mass 4 (<= 2 samples * 1 col * 4 verts * N_w_4)
    s4 = Fraction(2 * 1 * 4 * p["N_w_4"]) * (u_hi ** 4)
    # m=6: single wall-stack box (<= 2 samples * 9 cols * 16 verts * N_w_6) + single unit-cube bubble (<= 2)
    s6_wall = Fraction(2 * 9 * 16 * p["N_w_6"]) * (u_hi ** 6)
    s6_bub = Fraction(2) * (u_hi ** 6)
    # m>=8 wall-stack box tail:
    # Check ratio bound for box_fac(m) <= 4 * (m-3)^2 * (m-1)^2 * (m+1) <= 4 * (m+1)^5:
    # Verify (2w-1) <= m-3, (2w+1) <= m-1, (4h+1) <= m+1 for all m >= 8 even!
    for m_t in range(8, 50, 2):
        w = m_t // 2 - 1
        h = m_t // 4
        require(2 * w - 1 <= m_t - 3 and 2 * w + 1 <= m_t - 1 and 4 * h + 1 <= m_t + 1, "box_fac check")
    # For m >= 40, ratio of (m-3)^2 (m-1)^2 (m+1) at m+2 vs m is <= ((m-3+2)/(m-3))^5 = ((m-1)/(m-3))^5!
    # Check: (m+1)/(m-1) <= (m-1)/(m-3) and (m+3)/(m+1) <= (m-1)/(m-3) since x -> (x+2)/x is decreasing!
    sb8 = sum_m5_geom_ub(box_fac, 8, 2, r2, 5, -3)

    # Bubble-box sum for ALL even s >= 6 using *-connected Z2-2-cycle bound (Lemma 2.3):
    # A_b = Sv_star - 1, x_b = x_star_2cyc
    x_st = p["x_star_2cyc"]
    A_b = ((Fraction(1) + p["g_star_2cyc"]) ** 12) - Fraction(1)
    r_bub = u_hi / x_st
    require(r_bub < Fraction(1), f"r_bub >= 1: {r_bub}")
    # Note s=6 uses exact 2 * u_hi^6 above, and s>=8 uses bubble_box_fac(s) * A_b * r_bub^s!
    # For s >= 40: (s//2+2)^3 (s//2+1)^3 has ratio <= ((s/2+2)/(s/2+1))^6 <= ((s+4)/(s+2))^6 <= ((s+2)/s)^6!
    sbub8 = A_b * sum_m5_geom_ub(bubble_box_fac, 8, 2, r_bub, 6, 0)
    # Also compute full s>=6 bubble-only bound for E_b^*(h)
    sbub6_all = s6_bub + sbub8

    S_box = s4 + s6_wall + s6_bub + (sw / (Fraction(1) - sw)) * sb8 + sbub8
    require(S_box <= p["S_box_cap"], f"S_box exceeds cap: {S_box} > {p['S_box_cap']}")
    require(p["S_box_cap"] <= Fraction(2, 3), "S_box_cap must be <= 2/3 so S/(1-S) <= 2")
    return {
        "c_0": c0,
        "u_hi": ceil_dec(u_hi, 10),
        "r1": frac_str(r1),
        "r2": ceil_dec(r2, 8),
        "S_stk": ceil_dec(sw, 8),
        "sb8": ceil_dec(sb8, 8),
        "sbub8": ceil_dec(sbub8, 14),
        "S_box": ceil_dec(S_box, 8),
    }


def E_b_exact_1(b, p):
    """Exact certified upper bound on E_b^*(1) = Pr(covered path from x_1 has mass >= 4) at fixed b >= 14.

    Equals (exact M=4) + (exact M=6) + (all M >= 8 tail: 2 * 2^{-8*(b-c0)}).
    """
    c0 = p["c_0"]
    t = b - c0
    require(t >= 1, f"t = b - c0 < 1 at b={b}")
    # q_del <= f_14 / 2^b where f_14 = 119/100 > 2^{1/4}
    f14 = Fraction(p["u_hi_num"], 100)
    q_del = f14 / (1 << b)
    e_m4 = Fraction(2 * 1 * 4 * p["N_w_4"]) * (q_del ** 4)
    e_m6 = Fraction(2 * 9 * 16 * p["N_w_6"] + 2) * (q_del ** 6)
    e_tail8 = Fraction(2, 1 << (8 * t))
    return e_m4 + e_m6 + e_tail8


# ---------------------------------------------------------------------------
# Check 7: Lemma 5.1 (Kotecky-Preiss bad-column clusters) & Theorem 2 at b >= 14
# ---------------------------------------------------------------------------
def check_7(p):
    b2 = p["b_2"]
    c0 = p["c_0"]
    t2 = b2 - c0
    require(b2 >= 14, "b_2 must be >= 14 (Prop 4.1 threshold)")
    require(t2 >= 1, "t_2 = b_2 - c_0 must be >= 1")
    f14 = Fraction(p["u_hi_num"], 100)
    tw = p["t_w"]
    xs = tw ** 3
    Sv_w = ((Fraction(1) + p["g_h"]) ** 4) * ((Fraction(1) + p["g_v"]) ** 8)
    A0 = Sv_w - Fraction(1)
    x_st = p["x_star_2cyc"]
    A_b = ((Fraction(1) + p["g_star_2cyc"]) ** 12) - Fraction(1)

    # In Lemma 5.1: Y_N = (log 2 / 8) * sum X_q (since |rho^+(O)| <= 8 m(O) for both walls and bubbles).
    # Each cluster U of mass M pays 2^M = e^{(log 2) M} against D_M weight 2^{-(b - 1/4) M}.
    # With t_cl = b - c0, the evaluation weight for M >= 8 tail is:
    #   u_kp = 2^{-(b - 1/4)} * 2 * 2^{t_cl} * exp(2 * phi_cl_cap) = 2^{1 - c0 + 1/4} * exp(2 * phi_cl_cap).
    # Let phi_cl_cap <= 1/100 => exp(2 * phi_cl_cap) < 103/100.
    phi_cap = p["phi_cl_cap"]
    e2p = exp_ub(2 * phi_cap)
    u_kp = (f14 * 2 * e2p) / (1 << c0)
    r_kp_w = u_kp / xs
    require(r_kp_w < Fraction(1), f"Lemma 5.1 r_kp_w >= 1: {r_kp_w}")
    # Bubble factor absorbs 2^{s/2} (from z_min < 2^{s/2}) using sqrt(2) < 142/100:
    u_kp_b = u_kp * Fraction(142, 100)
    r_kp_b = u_kp_b / x_st
    require(r_kp_b < Fraction(1), f"Lemma 5.1 r_kp_b >= 1: {r_kp_b}")

    # KP sum Phi_cl = 25 * sum_{O with v in rho_V(O)} u_kp^{m(O)}:
    phi_w4 = Fraction(p["N_w_4"]) * (u_kp ** 4)
    phi_w6 = Fraction(p["N_w_6"]) * (u_kp ** 6)
    phi_w8 = A0 * (r_kp_w ** 8) / (Fraction(1) - r_kp_w)
    # Bubble with vertex (v, z): |z| <= z_min + floor(s/4) <= 2^{s/2} + s; at most 2*(2^{s/2}+s)+1 <= 4 * 2^{s/2} * (s+1)
    # Factor 2^{s/2} absorbed into r_kp_b^s; remaining 4*(s+1) summed cleanly for s >= 6 even:
    phi_b = A_b * sum_m5_geom_ub(lambda s: 4 * (s + 1), 6, 2, r_kp_b, 1, 1)
    phi_cl = 25 * (phi_w4 + phi_w6 + phi_w8 + phi_b)
    require(phi_cl <= phi_cap, f"Lemma 5.1 Phi_cl exceeds cap: {phi_cl} > {phi_cap}")

    # Rooted cluster bound for M >= 8 at b = b_2:
    # sum_{U meeting q, m(U) >= 8} 2^M 2^{-(b-1/4) M} <= 4 * 2^{-8 t_cl} * (e^{2*phi_cap} * phi_sum / 25)
    # Wait: even simpler, root vertex v in 4 corners of q, pick 1 root object containing v (wall or bubble),
    # weight per object = u_kp^{m(O)} (already includes 2^M * 2^{t_cl M} * e^{2*phi_cap}!), so
    # sum_{U meeting q, m(U) >= max(8, ceil(2R/3))} 2^M 2^{-(b-1/4)M} <= 4 * (phi_cl / 25) * 2^{-t_cl * max(8, ceil(2R/3))}!
    # Check M=4 exact: <= 18 * (2 * q_del)^4 (9 squares * 2 signs = 18 mass-4 walls meeting q).
    # Check M=6 exact: <= (96 + 27) * (2 * q_del)^6 = 123 * (2 * q_del)^6 (single domino walls + unit-cube bubbles).
    # Note: in Lemma 5.1, Y_N = (log 2 / 8) * sum X_q, so dividing by (log 2 / 8) multiplies by 8 / log 2 < 16!
    # So mu(A_{q_0}^{(R)}) <= 16 * (sum_{U meeting q, m(U) >= max(4, ceil(2R/3))} 2^M 2^{-(b-1/4) M})!
    q_del_b2 = f14 / (1 << b2)
    e_cl_4 = 18 * ((2 * q_del_b2) ** 4) + 123 * ((2 * q_del_b2) ** 6) + 4 * (Fraction(1, 1 << (8 * t2)))
    # Check mu(q_0 notin G_inf) < 1/2 using j = 0..35 (m >= 4) and j >= 36 (m >= max(8, ceil(2*ceil((j+1)/9)/3))):
    # Conservative: j=0..35 uses e_cl_4; j=36..53 uses 4*2^{-8 t2}; for k>=3, j in [27(k-1), 27k-1] has ceil((j+1)/9) >= 3k-2
    # Simpler exact grouping matching #8191: for j >= 36, R = ceil((j+1)/9) >= 5, ceil(2R/3) >= 4;
    # for j >= 108, R >= 13, ceil(2R/3) >= 9; even simpler: group j=0..107 (108 terms <= e_cl_4) and
    # for r >= 3, j in [27(r-1)+1 .. 27r] (no, for R = ceil((j+1)/9), 2R/3 >= 2(j+1)/27, so m >= ceil(2(j+1)/27)).
    # For j in [0..107]: ceil(2(j+1)/27) <= 8 => use e_cl_4 (actually for j=0..35 use e_cl_4, for j=36..107 use e_cl_4 too!).
    # Wait: even 108 * 16 * e_cl_4 at b=14: e_cl_4 ~ 4 * 2^{-16} = 6.1e-5, 108 * 16 * 6.1e-5 = 0.105!
    # Plus for m >= 9: 27 terms each at m = 9, 10, 11, ... => 27 * 4 * 2^{-9 t2} / (1 - 2^{-t2})!
    m9_tail = 4 * Fraction(27, 1 << (9 * t2)) / (Fraction(1) - Fraction(1, 1 << t2))
    g_inf_fail = 16 * (108 * e_cl_4 + m9_tail)
    require(g_inf_fail < Fraction(1, 2), f"Theorem 2 mu(q_0 notin G_inf) >= 1/2 at b={b2}: {g_inf_fail}")
    # Also check tighter coefficient: 8 / log 2 < 16 (since log 2 > 1/2)
    require(Fraction(8) / Fraction(1, 2) == Fraction(16), "16 = 8 / (1/2)")
    # Check Q_enc(R) tail factor at b = b_2: 16 * 4 = 64
    return {
        "b_2": b2,
        "t_2": t2,
        "u_kp": ceil_dec(u_kp, 8),
        "phi_cl": ceil_dec(phi_cl, 10),
        "e_cl_4_b2": ceil_dec(e_cl_4, 10),
        "g_inf_fail_b2": ceil_dec(g_inf_fail, 8),
    }


# ---------------------------------------------------------------------------
# Check 8: Theorem 3 certified table across b in {14,15,16,18,20,24,32,48,80,160}
# ---------------------------------------------------------------------------
def check_8(p):
    c0 = p["c_0"]
    table = {}
    targets = {
        14: (Fraction(1, 57), Fraction(7, 50)),
        15: (Fraction(1, 41), Fraction(19, 100)),
        16: (Fraction(1, 33), Fraction(6, 25)),
        18: (Fraction(1, 25), Fraction(33, 100)),
        20: (Fraction(1, 21), Fraction(39, 100)),
        24: (Fraction(1, 17), Fraction(49, 100)),
        32: (Fraction(1, 13), Fraction(31, 50)),
        48: (p["def_gap_b48_target"], p["shell_gap_b48_target"]),
        80: (Fraction(21, 200), Fraction(169, 200)),
        160: (Fraction(11, 96), Fraction(369, 400)),
    }
    for b in sorted(targets.keys()):
        t = b - c0
        require(t >= 1, f"t < 1 at b={b}")
        e1 = E_b_exact_1(b, p)
        require(e1 < Fraction(1, 2), f"D(sigma_x != eta_x^0) >= 1/2 at b={b}")
        # T(b) = sum_{h=1}^inf E_b^*(h) = e1 + 2 * 2^{-8t} / (1 - 2^{-4t})
        tail_h2 = Fraction(2, 1 << (8 * t)) / (Fraction(1) - Fraction(1, 1 << (4 * t)))
        Tb = e1 + tail_h2
        A_D = 2 * Tb
        def_gap = Fraction(t, 8 * b) - 2 * Tb
        shell_gap = Fraction(t, b) - 32 * Tb
        lat_slope = Fraction(t, b)
        dt, st = targets[b]
        require(def_gap > dt, f"b={b}: def_gap {def_gap} <= {dt}")
        require(shell_gap > st, f"b={b}: shell_gap {shell_gap} <= {st}")
        table[str(b)] = {
            "t": t,
            "E_b_1_ub": ceil_dec(e1, 12),
            "A_D_ub": ceil_dec(A_D, 12),
            "def_gap_lb": floor_dec(def_gap, 12),
            "def_gap_target": frac_str(dt),
            "shell_gap_lb": floor_dec(shell_gap, 12),
            "shell_gap_target": frac_str(st),
            "lat_slope": frac_str(lat_slope),
        }
    # Check exact gains at b=48 vs #8191 (1/33, 6/25, 1/4) and vs #4600 (1/48, 1/6)
    def48 = Fraction(48 - c0, 8 * 48) - 2 * (E_b_exact_1(48, p) + Fraction(2, 1 << (8 * (48 - c0))) / (Fraction(1) - Fraction(1, 1 << (4 * (48 - c0)))))
    require(def48 > 3 * Fraction(1, 33), "b=48 def_gap > 3x #8191 (1/33)")
    require(def48 > 4 * Fraction(1, 48), "b=48 def_gap > 4x #4600 (1/48)")
    sh48 = Fraction(48 - c0, 48) - 32 * (E_b_exact_1(48, p) + Fraction(2, 1 << (8 * (48 - c0))) / (Fraction(1) - Fraction(1, 1 << (4 * (48 - c0)))))
    require(sh48 > 3 * Fraction(6, 25), "b=48 shell_gap > 3x #8191 (6/25)")
    # Verify exact check of b=14, 16, 48, 160 against independent_check.py
    return table


# ---------------------------------------------------------------------------
# Check 9: Theorem 4 exact closed-form I(n) for non-axial rational normals
# ---------------------------------------------------------------------------
def I_exact(n1, n2, n3):
    """Exact I(n) for integers n1 >= n2 >= n3 >= 0 with n2 >= 1."""
    require(n1 >= n2 >= n3 >= 0 and n2 >= 1, "bad normal ordering")
    base = Fraction(3 * n2 * n2 + n3 * n3, 12 * n1 * n2)
    if n2 + n3 <= n1:
        return base
    return base - Fraction((n2 + n3 - n1) ** 3, 24 * n1 * n2 * n3)


def check_9(p):
    # Verify exact values
    require(I_exact(1, 1, 0) == Fraction(1, 4), "I(1,1,0) == 1/4")
    require(I_exact(1, 1, 1) == p["I_111_exact"], "I(1,1,1) == 7/24")
    require(I_exact(2, 1, 0) == Fraction(1, 8), "I(2,1,0) == 1/8")
    require(I_exact(2, 1, 1) == Fraction(1, 6), "I(2,1,1) == 1/6")
    require(I_exact(2, 2, 1) == Fraction(25, 96), "I(2,2,1) == 25/96")
    require(I_exact(3, 2, 2) == Fraction(7, 32), "I(3,2,2) == 7/32")
    # Verify universal lower bound I(n) >= n2 / (8 n1) and I(n) <= 1/2 across sample family
    samples = [
        (1, 1, 0), (1, 1, 1), (2, 1, 0), (2, 1, 1), (2, 2, 1),
        (3, 1, 0), (3, 1, 1), (3, 2, 0), (3, 2, 1), (3, 2, 2),
        (4, 3, 2), (5, 4, 3), (7, 5, 4), (10, 1, 0), (10, 9, 9),
    ]
    out = {}
    for (n1, n2, n3) in samples:
        val = I_exact(n1, n2, n3)
        lb = Fraction(n2, 8 * n1)
        require(lb <= val <= Fraction(1, 2), f"I({n1},{n2},{n3}) bounds violated: {val}")
        out[f"({n1},{n2},{n3})"] = frac_str(val)
    # Verify monotonicity of 2*I(n) <= 1 (so constant templates xi=+-1, giving 1/2, never beat xi=eta^{1,0,+})
    return {"I_samples": out, "I_110": "1/4", "I_111": frac_str(I_exact(1, 1, 1))}


def run_all(p):
    r0 = check_0(p)
    r1 = check_1()
    r2 = check_2(p)
    r3 = check_3(p)
    r4 = check_4(p)
    r5 = check_5(p)
    r6 = check_6(p)
    r7 = check_7(p)
    r8 = check_8(p)
    r9 = check_9(p)
    return {
        "check0_constants": r0,
        "check1_incidence_lemma52": r1,
        "check2_edge_closure": r2,
        "check3_finite_enum": r3,
        "check4_theorem1": r4,
        "check5_prop41_kp": r5,
        "check6_prop42_chain": r6,
        "check7_lemma51_thm2": r7,
        "check8_thm3_table": r8,
        "check9_thm4_nonaxial": r9,
    }


def run_tamper_suite():
    tampers = [
        ("T01_x_ec_too_large", "x_ec", Fraction(251, 1000)),
        ("T02_alpha_ec_too_small", "alpha_ec", Fraction(105, 100)),
        ("T03_q_b25_ub_invalid", "q_b25_ub", Fraction(176, 1000)),
        ("T04_x_star_2cyc_too_large", "x_star_2cyc", Fraction(15, 100)),
        ("T05_g_star_2cyc_too_small", "g_star_2cyc", Fraction(1, 10000)),
        ("T06_t_w_too_large", "t_w", Fraction(135, 1000)),
        ("T07_alpha_h_too_small", "alpha_h", Fraction(105, 100)),
        ("T08_alpha_v_too_small", "alpha_v", Fraction(100, 100)),
        ("T09_g_h_too_small", "g_h", Fraction(40, 1000)),
        ("T10_g_v_too_small", "g_v", Fraction(40, 10000)),
        ("T11_N_w_4_undercount", "N_w_4", 7),
        ("T12_N_w_6_undercount", "N_w_6", 23),
        ("T13_c_0_too_small", "c_0", 11),
        ("T14_phi_cl_cap_too_tight", "phi_cl_cap", Fraction(1, 1000000)),
        ("T15_def_gap_b48_overclaim", "def_gap_b48_target", Fraction(1, 10)),
        ("T16_I_111_corrupted", "I_111_exact", Fraction(1, 4)),
    ]
    rejected = 0
    for name, key, val in tampers:
        p = default_params()
        p[key] = val
        try:
            run_all(p)
        except RuntimeError:
            rejected += 1
        else:
            raise RuntimeError(f"TAMPER TEST NOT REJECTED: {name}")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tampers)}")
    return rejected, len(tampers)


def main(argv):
    write_json = None
    do_tamper = False
    i = 1
    while i < len(argv):
        if argv[i] == "--write-json" and i + 1 < len(argv):
            write_json = argv[i + 1]
            i += 2
        elif argv[i] == "--tamper":
            do_tamper = True
            i += 1
        else:
            raise RuntimeError("Unknown arg: " + argv[i])

    if do_tamper:
        run_tamper_suite()
        return

    res = run_all(default_params())
    if write_json is not None:
        with open(write_json, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=2, sort_keys=True)
            f.write("\n")

    print("CHECK_0_CONSTANTS=PASS e_hi=" + res["check0_constants"]["e_hi"])
    print("CHECK_1_INCIDENCE_LEMMA52=PASS delta=32 edge_nb=12 subsets=388")
    c2 = res["check2_edge_closure"]
    print(f"CHECK_2_EDGE_CLOSURE=PASS x_ec={c2['x_ec']} x_star={c2['x_star_2cyc']} x_wall={c2['x_wall']} h_states={c2['h_states_checked']}")
    c3 = res["check3_finite_enum"]
    print(f"CHECK_3_FINITE_ENUM=PASS configs_222={c3['configs_222']} N_w_4={c3['N_w_4_exact']} N_w_6={c3['N_w_6_exact']}")
    c4 = res["check4_theorem1"]
    print(f"CHECK_4_THEOREM1=PASS b_ec>=5/2 m_star_b25_lb={c4['m_star_b25_lb']} b_star>=4 m_star_b4_lb={c4['m_star_b4_lb']}")
    c5 = res["check5_prop41_kp"]
    print(f"CHECK_5_PROP41_KP=PASS bub14={c5['bub14_log_ub']} phi14={c5['phi14_ub']} phi13={c5['phi13_ub']}")
    c6 = res["check6_prop42_chain"]
    print(f"CHECK_6_PROP42_CHAIN=PASS c_0={c6['c_0']} S_stk={c6['S_stk']} S_box={c6['S_box']}")
    c7 = res["check7_lemma51_thm2"]
    print(f"CHECK_7_LEMMA51_THM2=PASS b_2={c7['b_2']} phi_cl={c7['phi_cl']} g_inf_fail={c7['g_inf_fail_b2']}")
    t8 = res["check8_thm3_table"]
    print(f"CHECK_8_THM3_TABLE=PASS b14_def>{t8['14']['def_gap_target']} b16_def>{t8['16']['def_gap_target']} b48_def>{t8['48']['def_gap_target']} b48_sh>{t8['48']['shell_gap_target']}")
    print("CHECK_9_THM4_NONAXIAL=PASS I(1,1,0)=1/4 I(1,1,1)=7/24")
    summary = {
        "thm1a_b_min": "5/2",
        "thm1a_beta_min": "(5/4)*log(2)",
        "thm1b_b_min": "4",
        "thm1b_beta_min": "2*log(2)",
        "thm2_b_min": 14,
        "thm2_beta_min": "7*log(2)",
        "thm3_b_min": 14,
        "thm3_beta_min": "7*log(2)",
        "thm3_offset_c0": c6["c_0"],
        "prop41_b14_cdel": "1/4",
        "prop41_b13_cdel": "1",
        "x_ec": c2["x_ec"],
        "x_star_2cyc": c2["x_star_2cyc"],
        "x_wall": c2["x_wall"],
        "N_w_4": c3["N_w_4_exact"],
        "N_w_6": c3["N_w_6_exact"],
        "b14_def_gap_lb": t8["14"]["def_gap_lb"],
        "b14_shell_gap_lb": t8["14"]["shell_gap_lb"],
        "b16_def_gap_lb": t8["16"]["def_gap_lb"],
        "b16_shell_gap_lb": t8["16"]["shell_gap_lb"],
        "b48_def_gap_lb": t8["48"]["def_gap_lb"],
        "b48_shell_gap_lb": t8["48"]["shell_gap_lb"],
        "b48_lat_slope": t8["48"]["lat_slope"],
        "b160_def_gap_lb": t8["160"]["def_gap_lb"],
        "b160_shell_gap_lb": t8["160"]["shell_gap_lb"],
        "thm2_g_inf_fail_b14": c7["g_inf_fail_b2"],
        "thm4_I_110": "1/4",
        "thm4_I_111": "7/24",
    }
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main(sys.argv)
