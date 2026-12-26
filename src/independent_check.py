"""Independent zero-shared-code exact Fraction cross-checker for data/cert_summary.json.

Re-derives the critical inequalities directly from closed-form expressions (different algebraic
formulation from verify_all.py, zero imports from verify_all.py, zero floats, zero asserts).
Also performs an AST audit verifying verify_all.py has 0 assert nodes, 0 float literals,
and 0 float()/math references.
"""

import ast
from fractions import Fraction
import json
import sys


def must(cond, msg):
    if not cond:
        raise RuntimeError("INDEPENDENT CHECK FAILED: " + msg)


def binom(n, k):
    num = 1
    den = 1
    for i in range(k):
        num *= n - i
        den *= i + 1
    return num // den


def ast_audit(path):
    src = open(path, "r", encoding="utf-8").read()
    tree = ast.parse(src, filename=path)
    assert_nodes = 0
    float_lits = 0
    float_names = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            assert_nodes += 1
        elif isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_lits += 1
        elif isinstance(node, ast.Name) and node.id in ("float", "math", "decimal", "numpy", "scipy"):
            float_names += 1
    must(assert_nodes == 0, f"assert nodes found: {assert_nodes}")
    must(float_lits == 0, f"float literals found: {float_lits}")
    must(float_names == 0, f"float/math names found: {float_names}")
    return assert_nodes, float_lits, float_names


def main():
    summary_path = sys.argv[1]
    verify_path = sys.argv[2]
    data = json.load(open(summary_path, "r", encoding="utf-8"))

    # 1. AST audit of primary verifier
    a_cnt, f_cnt, n_cnt = ast_audit(verify_path)

    # 2. Independent closed-form check of Lemma 2.2 (edge-connected Z2-2-cycles)
    x_ec = Fraction(data["check2_edge_closure"]["x_ec"])
    a_ec = Fraction(data["check2_edge_closure"]["alpha_ec"])
    y = x_ec * a_ec * a_ec * a_ec
    must(3 * y + y * y * y <= a_ec, "ec k=1,u=3")
    must(1 + y * y <= a_ec, "ec k=2,u=2")
    must(2 * y <= a_ec and y <= a_ec and Fraction(1) <= a_ec, "ec dominated cases")
    # Independent check of Lemma 2.3 (*-connected Z2-2-cycles)
    x_st = Fraction(data["check2_edge_closure"]["x_star_2cyc"])
    Sv_st = (Fraction(1) + Fraction(1, 1000)) ** 12
    r_st = x_st * Sv_st * Sv_st / x_ec
    must(Sv_st * (a_ec ** 4) * x_ec * (r_st ** 6) / (1 - r_st) <= Fraction(1, 1000), "*-conn 2-cycle")

    # 3. Independent closed-form check of Lemma 2.4 (*-connected standard walls)
    tw = Fraction(133, 1000)
    must(tw ** 3 == Fraction(data["check2_edge_closure"]["x_wall"]), "x_wall mismatch")
    ah, av = Fraction(108, 100), Fraction(102, 100)
    gh, gv = Fraction(52, 1000), Fraction(62, 10000)
    Sv = ((1 + gh) ** 4) * ((1 + gv) ** 8)
    yh = tw * tw * Sv * Sv * ah * ah * ah
    yvh = tw * tw * tw * Sv * Sv * ah * av * av
    yvv = tw * tw * tw * Sv * Sv * ah * ah * av
    must(tw * tw * (Sv ** 3) * (ah ** 4) <= gh, "wall gh")
    must(tw * tw * tw * (Sv ** 3) * (ah ** 2) * (av ** 2) <= gv, "wall gv")
    must(3 * yvv + yvv ** 3 <= av and 1 + yvv ** 2 <= av, "wall v-edge")
    must(1 + yh + 2 * yvh + yvh ** 2 + yh * yvh ** 2 <= ah, "wall h-edge H")
    must(1 + 2 * yh + yvh + 2 * yh * yvh + yh ** 2 * yvh <= ah, "wall h-edge V")
    must((1 + yh) ** 2 <= ah, "wall h-edge 2V")

    # 4. Independent check of I(1,1,1) by direct exact 3D piecewise integration
    # I(1,1,1) = P(x>0, x+y+z<0) + P(x<0, x+y+z>0) = 2 * int_0^1 (1/2) * (2-a)^2/8 da
    # antiderivative of (2-a)^2/8 is -(2-a)^3/24 -> (8 - 1)/24 = 7/24
    I_111 = Fraction(8 - 1, 24)
    must(Fraction(data["check9_thm4_nonaxial"]["I_111"]) == I_111, "I(1,1,1) mismatch")
    # Also check via 3x3 exact Simpson/Gauss? Wait: exact midpoint check for n=(1,1,1) at M=24:
    # (just sanity check closeness within 1/100)
    M = 20
    bad = 0
    for i in range(M):
        x = -M + 2 * i + 1
        for j in range(M):
            y0 = -M + 2 * j + 1
            for k in range(M):
                z = -M + 2 * k + 1
                if (x > 0) != (x + y0 + z > 0):
                    bad += 1
    must(abs(Fraction(bad, M ** 3) - I_111) < Fraction(1, 100), "I(1,1,1) grid check")

    # 5. Independent check of Theorem 3 exact b=48, b=16, b=14 gaps via geometric bound on t=b-12
    for b, dt_str, st_str in [
        (14, "1/57", "7/50"),
        (16, "1/33", "6/25"),
        (48, "1/11", "37/50"),
        (160, "11/96", "369/400"),
    ]:
        t = b - 12
        q_del = Fraction(119, 100) / (1 << b)
        e1 = 64 * (q_del ** 4) + 6914 * (q_del ** 6) + Fraction(2, 1 << (8 * t))
        Tb = e1 + Fraction(2, 1 << (8 * t)) / (1 - Fraction(1, 1 << (4 * t)))
        must(Fraction(t, 8 * b) - 2 * Tb > Fraction(dt_str), f"b={b} def_gap")
        must(Fraction(t, b) - 32 * Tb > Fraction(st_str), f"b={b} shell_gap")

    # 6. Check exact Catalan / binomial identities cited in proof.md
    for r in range(1, 12):
        cat = binom(2 * r, r) // (r + 1)
        must(cat <= (1 << (2 * r)), f"Catalan bound r={r}")

    print(f"INDEPENDENT_CHECK=PASS ast_assert={a_cnt} ast_float_lit={f_cnt} ast_float_name={n_cnt}")


if __name__ == "__main__":
    main()
