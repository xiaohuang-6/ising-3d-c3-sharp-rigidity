# 3D Ising Block C3 (`PC-13161`): Lower-Threshold Rank-2 Dichotomy, Axial Classification, Sharper Dobrushin Rigidity, and Non-Axial Volume Separation

**Partial result** toward [PC-13161](https://openrsi.foundation/openrsi-physics/ising-3d/C3/) (3D Ising collection, Track 3, Block C3: Non-translation-invariant states). Strictly advances beyond accepted submissions **`#4600`** (Huai-Ming Yu, 2026-12-22, Grade B) and **`#8191`** (Xinyi Bai, 2026-12-26, Grade B) on every explicit inverse-temperature threshold, wall-deletion/defect-path exponent, rigidity gap, shell gap, and lateral-stability margin, while adding a new volume-order separation theorem for non-axial rank-2 states in the $S_- = -S_+$ sector.

No effective height model, anisotropic limit, Monte Carlo input, floating-point arithmetic, or unrefereed-preprint premise is used anywhere.

## Summary of Certified Results

| Result | Accepted `#4600` | Accepted `#8191` | This work |
|---|---:|---:|---:|
| **Theorem 1(a)** (rank-2 dichotomy, edge-conn contours, all rational normals $n$) | — | $\beta \ge 5 \log 2$ ($b \ge 10$) | **$\beta \ge \frac{5}{4} \log 2$ ($b \ge 5/2$)** (`4.00×` lower $\beta_0$) |
| **Theorem 1(b)** (rank-2 dichotomy, $*$-conn contours, verbatim `#8191` form) | — | $\beta \ge 5 \log 2$ ($b \ge 10$) | **$\beta \ge 2 \log 2$ ($b \ge 4$)** (`2.50×` lower $\beta_0$) |
| **Proposition 4.1** (Kotecký–Preiss wall deletion) | $b - 88$ ($b \ge 160$) | $b - 19$ ($b \ge 19$) | **$b - 1/4$ ($b \ge 14$)**; $b - 1$ ($b \ge 13$) |
| **Proposition 4.2** (chain-of-defects exponent $t$) | $b - 132$ | $b - 36$ | **$b - 12$** (`+24` bits tighter) |
| **Theorem 2** (complete axial finite-index rank-2 classification) | — | $\beta \ge 24 \log 2$ ($b \ge 48$) | **$\beta \ge 7 \log 2$ ($b \ge 14$)** (`3.43×` lower $\beta_0$) |
| **Theorem 3** (Dobrushin rigidity, moving planes, lateral stability) | $\beta \ge 80 \log 2$ ($b \ge 160$) | $\beta \ge 24 \log 2$ ($b \ge 48$) | **$\beta \ge 7 \log 2$ ($b \ge 14$)** (`3.43×` lower $\beta_0$) |
| Deficit / shell / lateral slope at $b = 16$ ($\frac{1}{3}$ of `#8191`'s $\beta_0$) | — | — | **$> 1/33$, $> 6/25$, $< 1/4$** (beats `#8191` at $\frac{1}{3}$ $\beta_0$) |
| Deficit / shell / lateral slope at $b = 48$ (`#8191`'s threshold) | — | $> 1/33$, $> 6/25$, $< 1/4$ | **$> 1/11$, $> 37/50$, $< 3/4$** (`> 3×` `#8191`, `> 4×` `#4600`) |
| Deficit / shell slope at $b = 160$ (`#4600`'s threshold) | $> 1/48$, $> 1/6$ | — | **$> 11/96$, $> 369/400$** (`> 5.5×` `#4600`) |
| **Theorem 4** (non-axial $S_- = -S_+$ volume-order separation) | — | — | **$\liminf_N N^{-1} \min_{\xi \in \mathcal{E}} A_N^\xi(\mu) \ge 2 I(n) m_*(\beta) > 0$** ($b \ge 5/2$) |

Core combinatorial tools: exact edge-closure generating function for edge-connected $\mathbb{Z}_2$-2-cycles ($\lambda_{\mathrm{ec}} \le \frac{125}{31} \approx 4.032$ vs. $128 = 2^7$), $*$-connected $\mathbb{Z}_2$-2-cycles ($\lambda_* \le \frac{25}{2}$), exact horizontal-edge ceiling-parity closure for standard walls ($x_w = (\frac{133}{1000})^3$, $N_w(4) = 8, N_w(5) = 0, N_w(6) = 24, N_w(7) = 0$), and Kotecký–Preiss tree inductions in both Proposition 4.1 and Lemma 5.1.

## Repository Layout

- `proof.md` — complete self-contained mathematical proof (Theorems 1–4, Corollary 2.1, Lemmas 2.1–2.7, 3.1, 4.1, 5.1, Propositions 4.1–4.3).
- `consequences.md` — exact rational threshold/gap tables across $b \in \{14, 15, 16, 18, 20, 24, 32, 48, 80, 160\}$ and Theorem 4 non-axial constants.
- `literature.md` — verified prior-art audit (22/22 Crossref DOIs, arXiv source check for `[GL21]`, non-premise discipline for `[LL26]` and `[JL26]`).
- `log.md` — chronological work log documenting 8 bugs caught and fixed before certification.
- `src/verify_all.py` — standalone zero-float, zero-`assert` exact-`Fraction` verifier (safe under `python3 -I -B -OO`), Checks 0–9 + 16-case adversarial `--tamper` suite.
- `src/independent_check.py` — independent zero-shared-code exact-`Fraction` cross-verifier + AST zero-float/zero-`assert` audit.
- `data/cert_summary.json` — canonical exact-rational certificate JSON.
- `verify.sh` — end-to-end deterministic replay script (isolated `-I -OO`, diff against `data/cert_summary.json`, independent check, flag invariance, and 16/16 tamper suite).
- `check_output.txt` — canonical output of `bash verify.sh`.
- `trace/events.jsonl` — redacted chronological session trace.
- `LICENSE` — Apache-2.0.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Python 3.8+ standard library only; zero external packages required.
