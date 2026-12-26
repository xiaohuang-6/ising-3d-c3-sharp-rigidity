# Literature and Prior-Art Verification (`PC-13161`, 3D Ising Block C3)

All references below were verified directly via arXiv API/source, Crossref REST API (22/22 DOIs returning HTTP 200 with exact titles/years), and open-access PDFs/GitHub pinned commits. **Unrefereed preprints (`arXiv:2611.16943v2` [LL26] and `arXiv:2611.27805v1` [JL26]) are never used as proof premises anywhere in this repository.**

## 1. Accepted Physics Commons Submissions on `PC-13161`

1. **Huai-Ming Yu, `#4600`** (accepted 2026-12-22, Grade B; [pinned `proof.md`](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-13161/proof.md), HTTP 200)
   - Quantitative Dobrushin rigidity for arbitrary pure states at $\beta \ge 80 \log 2$ ($b \ge 160$, $t = b - 132$): deficit gap $> 1/48$, shell gap $> 1/6$, moving-planes equivalence, and explicit $b = 512$ transfer-matrix a priori error bounds.
   - Wall-deletion exponent: $b - 88$.

2. **Xinyi Bai, `#8191`** (accepted 2026-12-26, Grade B; [pinned `proof.md`](https://github.com/wwwbxy123/physics-commons-solutions/blob/1b13a5e216f42f304342d540fdef5c01cc47127b/pc-13161/proof.md), HTTP 200)
   - **Theorem 1** ($\beta \ge 5 \log 2$, $b \ge 10$): rank-2 phase dichotomy, slab collapse ($S_- = S_+ \implies \mu = \mu_\beta^{S_+}$), and unique infinite $*$-connected separating contour ($S_- = -S_+$) for every rank-2 sublattice $\Gamma \subset \mathbb{Z}^3$ (all axial and rational non-axial normals $n$).
   - **Theorem 2** ($\beta \ge 24 \log 2$, $b \ge 48$): complete classification $\operatorname{ex}(\mathcal{G}_\beta^\Gamma) = \operatorname{ex}(\mathcal{G}_\beta) \cap \mathcal{G}_\beta^\Gamma = \{\mu_\beta^+, \mu_\beta^-\} \cup \{D_{i,k}^+, D_{i,k}^- : k \in \mathbb{Z}\}$ for all finite-index axial $\Gamma \subset e_i^\perp \cap \mathbb{Z}^3$.
   - **Theorem 3** ($\beta \ge 24 \log 2$, $b \ge 48$, $t = b - 36$): quantitative Dobrushin rigidity with deficit gap $> 1/33$, shell gap $> 6/25$, origin-centered cube limits for $k \ne 0$, and lateral stability $\limsup k_n/n < t/b$.
   - Wall-deletion exponent: $b - 19$ ($b \ge 19$).
   - Explicitly leaves open: (a) arbitrary non-invariant pure states with $\liminf_N \min_{\xi \in \mathcal{E}} A_N^\xi(\nu) > 1/33$; (b) non-axial rank-2-ergodic states with $S_- = -S_+$; (c) lower inverse temperatures $\beta < 24 \log 2$ (Theorems 2–3) and $\beta < 5 \log 2$ (Theorem 1).

No other open or accepted submissions for `PC-13161` were found in `OpenRSI-Foundation/physics-commons` via GitHub API search (`PC-13161`, `C3`, `block C3`, `non-translation-invariant`) on 2026-12-26. Prior submissions by `xiaohuang-6` on `PC-13161`: none.

## 2. Core Directly Opened Sources

- **[GL21]** R. Gheissari and E. Lubetzky, *Approximate domain Markov property for rigid Ising interfaces*, arXiv:2010.10486v2 [math.PR] (published in J. Stat. Phys. **190**(5), 99, 2023), DOI `10.1007/s10955-023-03101-x`. LaTeX source (`approx_dmp_3d_ising.tex`) downloaded and inspected directly; used solely for the deterministic standard-wall geometric bijection and excess-area definitions (`def:interface`, `def:ceilings-walls`, `def:nesting-of-walls`, `lem:wall-ceiling-bijection`, `def:standard-walls`, `def:std-of-wall`, `lem:interface-reconstruction`, `obs:1-to-1-map-faces`, `def:excess-area`, `rem:excess-area-properties`).
- **[Coq15]** L. Coquille, *Examples of DLR states which are not weak limits of finite volume Gibbs measures with deterministic boundary conditions*, J. Stat. Phys. **159**(4), 958–971 (2015), arXiv:1411.3265v3, DOI `10.1007/s10955-015-1211-3`. Metadata verified directly; background context on the Gibbs simplex.
- **[Kül25]** C. Külske, *The Ising model: Highlights and perspectives*, Math. Phys. Anal. Geom. **28**(3), 20 (2025), arXiv:2501.05394v1, DOI `10.1007/s11040-025-09515-1`. Metadata verified directly; background context.
- **[DGR20]** H. Duminil-Copin, S. Goswami, and A. Raoufi, *Exponential decay of truncated correlations for the Ising model in any dimension for all but the critical temperature*, Commun. Math. Phys. **374**, 891–921 (2020), arXiv:1808.00439v2. Metadata verified directly; external background context only (not used as a proof premise).
- **[HKZ02]** P. Holický, R. Kotecký, and M. Zahradník, *Phase diagram of horizontally invariant Gibbs states for lattice models*, Ann. Henri Poincaré **3**(2), 203–267 (2002), DOI `10.1007/s00023-002-8616-7`, OA PDF `http://www.cts.cuni.cz/%7Ekotecky/publ/HKZ-AHP02.pdf` (HTTP 200). Background prior-art comparison (non-explicit large $\beta$ existence; positive-temperature completeness noted as unproved in Remark 1, p. 217, as documented in `#8191`).
- **[BLP79a]** J. Bricmont, J. L. Lebowitz, and C. E. Pfister, *On the equivalence of boundary conditions*, J. Stat. Phys. **21**(5), 573–582 (1979), DOI `10.1007/BF01011169`, OA PDF `https://sites.math.rutgers.edu/%7Elebowitz/PUBLIST/bricmont_pfister_176.pdf` (HTTP 200).
- **[BLP79b]** J. Bricmont, J. L. Lebowitz, and C. E. Pfister, *Non-translation invariant Gibbs states with coexisting phases: II*, Commun. Math. Phys. **66**(1), 21–36 (1979), DOI `10.1007/BF01197744`.
- **[BLP79c]** J. Bricmont, J. L. Lebowitz, and C. E. Pfister, *Non-translation invariant Gibbs states with coexisting phases III: Analyticity properties*, Commun. Math. Phys. **69**(3), 267–291 (1979), DOI `10.1007/BF01197448`, OA PDF `https://sites.math.rutgers.edu/%7Elebowitz/PUBLIST/jll.pub_175.pdf` (HTTP 200).
- **[BLP81]** J. Bricmont, J. L. Lebowitz, and C. E. Pfister, *Periodic Gibbs states of ferromagnetic spin systems*, J. Stat. Phys. **24**(1), 269–277 (1981), DOI `10.1007/BF01007648`, OA PDF `https://sites.math.rutgers.edu/%7Elebowitz/PUBLIST/bricmont_pfister_183.pdf` (HTTP 200).

## 3. Classic Bibliography References (Crossref DOI Verified)

- **[Dob68]** R. L. Dobrushin, *The description of a random field by means of conditional probabilities and conditions of its regularity*, Theory Probab. Appl. **13**(2), 197–224 (1968), DOI `10.1137/1113026`.
- **[Dob73]** R. L. Dobrushin, *Gibbs state describing coexistence of phases for a three-dimensional Ising model*, Theory Probab. Appl. **17**(4), 582–600 (1973), DOI `10.1137/1117073`.
- **[LR69]** O. E. Lanford III and D. Ruelle, *Observables at infinity and states with short range correlations in statistical mechanics*, Commun. Math. Phys. **13**(3), 194–215 (1969), DOI `10.1007/BF01645487`.
- **[FKG71]** C. M. Fortuin, P. W. Kasteleyn, and J. Ginibre, *Correlation inequalities on some partially ordered sets*, Commun. Math. Phys. **22**(2), 89–103 (1971), DOI `10.1007/BF01651330`.
- **[Gri67a]** R. B. Griffiths, *Correlations in Ising ferromagnets. I*, J. Math. Phys. **8**(3), 478–483 (1967), DOI `10.1063/1.1705219`.
- **[Gri67b]** R. B. Griffiths, *Correlations in Ising ferromagnets. II. External magnetic fields*, J. Math. Phys. **8**(3), 484–489 (1967), DOI `10.1063/1.1705220`.
- **[KS68]** D. G. Kelly and S. Sherman, *General Griffiths' inequalities on correlations in Ising ferromagnets*, J. Math. Phys. **9**(3), 466–484 (1968), DOI `10.1063/1.1664600`.
- **[Leb74]** J. L. Lebowitz, *GHS and other inequalities*, Commun. Math. Phys. **35**(2), 87–92 (1974), DOI `10.1007/BF01646608`.
- **[vB75]** H. van Beijeren, *Interface sharpness in the Ising system*, Commun. Math. Phys. **40**(1), 1–6 (1975), DOI `10.1007/BF01614092`.
- **[GMS72]** G. Gallavotti and S. Miracle-Solé, *Equilibrium states of the Ising model in the two-phase region*, Phys. Rev. B **5**(7), 2555–2559 (1972), DOI `10.1103/PhysRevB.5.2555`.
- **[Aiz80]** M. Aizenman, *Translation invariance and instability of phase coexistence in the two dimensional Ising system*, Commun. Math. Phys. **73**(1), 83–94 (1980), DOI `10.1007/BF01942696`.
- **[HKZ88]** P. Holický, R. Kotecký, and M. Zahradník, *Rigid interfaces for lattice models at low temperatures*, J. Stat. Phys. **50**(3–4), 755–812 (1988), DOI `10.1007/BF01026500`.
- **[Bod06]** T. Bodineau, *Translation invariant Gibbs states for the Ising model*, Probab. Theory Relat. Fields **135**(2), 153–168 (2006; online 2005), DOI `10.1007/s00440-005-0457-0`.
- **[Rao20]** A. Raoufi, *Translation-invariant Gibbs states of the Ising model: General setting*, Ann. Probab. **48**(2), 760–777 (2020), DOI `10.1214/19-AOP1374`.

## 4. Non-Premise Unrefereed Preprints (Attribution/Context Only)

- **[LL26]** B. Laslier and E. Lubetzky, *GFF for 3D Ising interfaces in three moves of Tetris*, arXiv:2611.16943v2 (metadata checked; **not used as a proof premise**).
- **[JL26]** J. Jiang and S. Lang, *No roughening transition for the Ising model on $\mathbb{Z}^d$ with $d \ge 4$*, arXiv:2611.27805v1 (metadata checked; **not used as a proof premise**; reflected-spin cube identification is proved directly via `[Leb74]`, `[vB75]`, GKS, and FKG).
