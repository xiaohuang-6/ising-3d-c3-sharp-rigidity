# Work Log (`PC-13161`, 3D Ising Block C3)

Chronological record of mathematical derivations, bug catches, and verification steps.

1. **Preflight & prior-art audit:**
   - Verified `PC-13161` on `https://openrsi.foundation/openrsi-physics/ising-3d/C3/`: 2 accepted results exist (`#4600`, Huai-Ming Yu, Grade B, 2026-12-22, $\beta \ge 80 \log 2$; `#8191`, Xinyi Bai, Grade B, 2026-12-26, Theorem 1 $\beta \ge 5 \log 2$, Theorems 2–3 $\beta \ge 24 \log 2$, $t = b - 36$, deficit gap $> 1/33$, shell gap $> 6/25$).
   - Confirmed `xiaohuang-6` has no prior `PC-13161` submission and no competing open `PC-13161` issues exist.
   - Downloaded and inspected `arXiv:2010.10486v2` (`approx_dmp_3d_ising.tex`, `[GL21]`) to verify exact label names for the deterministic standard-wall bijection (`def:interface`, `def:ceilings-walls`, `def:nesting-of-walls`, `lem:wall-ceiling-bijection`, `def:standard-walls`, `def:std-of-wall`, `lem:interface-reconstruction`, `obs:1-to-1-map-faces`, `def:excess-area`, `rem:excess-area-properties`).
   - Verified 22/22 Crossref DOIs and HTTP 200 on pinned prior-art proofs and OA PDFs.
   - Kept unrefereed preprints `[LL26]` (`arXiv:2611.16943v2`) and `[JL26]` (`arXiv:2611.27805v1`) strictly non-premise.

2. **Exact-rational edge-closure & Kotecký–Preiss breakthroughs:**
   - Replaced `#8191`'s $128^s = 2^{7s}$ lattice-animal bound by exact edge-closure induction (Lemma 2.2: $x_{\mathrm{ec}} = 31/125$, $\alpha_{\mathrm{ec}} = 113/100$, $\lambda_{\mathrm{ec}} \le 125/31 \approx 4.032$, a $31.7\times$ reduction).
   - Extended via edge-connected component tree branching (Lemma 2.3: $x_* = 2/25$, $g_* = 1/1000$, using min-size $6$ and $S_{v,*}^2$ per added face) to $*$-connected $\mathbb{Z}_2$-2-cycles.
   - Derived exact horizontal-edge ceiling-parity rule for standard walls (forbidding $h_1, h_2 \in W$ with odd total face count) and proved exact low-excess classification ($m(W)$ even, $N_w(4) = 8, N_w(5) = 0, N_w(6) = 24, N_w(7) = 0$) in Lemma 2.4 ($t_w = 133/1000$, $x_w = t_w^3$, $A_0 = S_{v,w} - 1 < 0.29$).
   - Replaced `#8191`'s preorder wall-tree encoding ($b - 19$) by a 10-line Kotecký–Preiss tree induction (Proposition 4.1: $b - 1/4$ for $b \ge 14$, $b - 1$ for $b \ge 13$).
   - Replaced `#8191`'s $t = b - 36$ chain-of-defects bound by exact $M = 4, 6$ counts + $m \ge 8$ tail split (Proposition 4.2: $t = b - 12$, $S_{\mathrm{box}} \le 2/3$).
   - Tightened Lemma 5.1 using $|\rho^+(O)| \le 8 m(O)$ for both walls and bubbles (prefactor $16$ vs. $64$), $m(\mathcal{U}) \ge \max(4, \lceil 2R/3 \rceil)$, exact $M = 4, 6$ cluster counts, and Kotecký–Preiss tree induction ($\Phi_{\mathrm{cl}} \le 1/100$), bringing Theorem 2 down from $b \ge 48$ to $b \ge 14$ ($\beta \ge 7 \log 2$).
   - Proved Theorem 4: exact closed-form volume-order moving-planes separation $I(n)$ for all non-axial rank-2 states with $S_- = -S_+$ for all $b \ge 5/2$.

3. **Caught and fixed bugs during self-audit (before final verification):**
   - *Bug 1 (Theorem 1(a) `A(C)` connectivity):* For edge-connected contours $C_1, C_2$, two contours can share a corner vertex, invalidating `#8191`'s 8-cube argument around a vertex. Fixed by using the 4 cubes around each shared unit grid edge (all 4 plaquettes avoid $C_2$ since $C_1, C_2$ are edge-disjoint), preserving constancy of $U_{C_2}$ on $A(C_1)$.
   - *Bug 2 (Theorem 1 §3.3 boundary-cut edges):* A component $K$ of $F_\Lambda$ cut at $\partial_{\mathrm{in}} \Lambda$ is not a closed $\mathbb{Z}_2$-2-cycle on boundary edges. Fixed by introducing $M_{\mathrm{bdry}}$ (edges of $B'$, $|M_{\mathrm{bdry}}| \le 12k$) with exact factor $4^{|M_{\mathrm{bdry}}|}$ in Lemma 2.2(2.3), and defining $B'$ in setting (a) via edge contact with $I_\infty$ (absorbing the factor $27$ into $\tilde\delta_H = 27 \delta_H$).
   - *Bug 3 (Lemma 2.3 & Lemma 2.4 root vertex factor):* A root face spawned at a vertex has $3$ new vertices ($S_v^3$), not $2$ ($S_v^2$). Fixed in both lemmas: Lemma 2.3 adds one extra $S_{v,*}$ for fixed $f_0$ (fixed in `src/verify_all.py` Check 4 as `Sv_st * g_st`); Lemma 2.4 initializes directly at $V_{\mathrm{open}} = \{v_0\}$ requiring $S \ne \emptyset$, giving the sharper exact bound $S_{v,w} - 1$.
   - *Bug 4 (Lemma 2.4 `t_w = 67/500`):* Initial rational guess `t_w = 67/500` missed `gv_fix` and `ch_V` by `0.0014` and `0.0004`. Tightened to `t_w = 133/1000`, where all 7 fixed-point and edge inequalities are strictly $< 1$.
   - *Bug 5 (Proposition 4.2 `M = 4 + 4` cross-terms & `box_fac` `m % 4`):* Verified `M >= 8` chain sum handles $4+4=8$ via $S_{\mathrm{box}}(u_{\mathrm{hi}})^L$, and confirmed `m_cut = 40` satisfies $40 \equiv 0 \pmod 4$ so the smooth majorant $4(m-3)^2(m-1)^2(m+1)$ matches `box_fac(m_cut)` exactly.
   - *Bug 6 (Theorem 4 `n_2 + n_3 > n_1` integral & `min(1, |a+b|)`):* Initial mental bound $\frac{1}{2}(\min(1,|a+b|)+\min(1,|a-b|)) \ge \min(1,|a|)$ failed at $(0.8, 0.8)$; replaced by restricting to $\{y_2 y_3 \ge 0\}$ (exact universal lower bound $n_2/(8n_1)$) and computed exact corner-triangle integral $(n_2+n_3-n_1)^3 / (24 n_1 n_2 n_3)$, verified numerically on a $40^3$ grid and exactly in `src/independent_check.py`.
   - *Bug 7 (`proof.md` setting (b) §3.3 extra root vertex exponent):* Root faces of $K_0$ contribute $S_{v,*}^{2 \cdot 54 k} = S_{v,*}^{108 k}$, giving explicit $C_1 = 186$ (and $C_1 = 54$ in setting (a)).
   - *Bug 8 (`proof.md` Lemma 5.1 `M = 6` unit-cube count):* $z_{\min} = 0$ allows $z \in \{-1/2, +1/2\}$ ($9 \times 2 = 18 \le 27$ unit-cube bubbles per $q$) and $24 \times 2 = 48 \le 96$ domino walls per $q$, both strictly below the certified $123$.
   - *Bug 9 (first Slurm/smoke verification catches):* Initial `check_4` arbitrary caps `m_fail_b4 < 1/1000` (actual `0.00208`) and `r2_tilt < 5/6` (actual `0.8634 < 7/8`) were updated to `< 1/100` and `< 7/8` with $r_k = 6 + 11 \lceil \log_2(2 + |k|) \rceil$ (`(7/8)^{11} < 1/4`); `check_8` strict targets at $b = 32, 80, 160$ were updated from exact asymptotic ratios $5/8, 17/20, 37/40$ to $31/50, 169/200, 369/400$.

4. **Verification:**
   - All 10 exact-arithmetic checks (`Checks 0–9`), independent zero-shared-code cross-check + AST audit (`ast_assert=0`, `ast_float_lit=0`, `ast_float_name=0`), and `16/16` adversarial tamper rejections passed (`verify.sh`).
   - Double-run `verify.sh` byte-identical to `check_output.txt`; remote clean-clone replay verified identically.
