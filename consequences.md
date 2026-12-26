# Quantitative Consequences and Certified Comparison Tables (`PC-13161`, Block C3)

All rational bounds below are certified by `src/verify_all.py` (exact `fractions.Fraction`, zero floats, zero `assert` statements) and independently cross-checked by `src/independent_check.py`.

## 1. Inverse-Temperature Threshold Reductions

Parameterization: $q = e^{-2\beta} = 2^{-b}$, so $\beta = \frac{b}{2} \log 2$. For reference, the exact 2D critical inverse temperature is $\beta_c(2) = \frac{1}{2} \log(1 + \sqrt{2}) \approx 0.4407$ ($b_c(2) \approx 1.2715$) and the 3D critical inverse temperature is $\beta_c(3) \approx 0.22165$ ($b_c(3) \approx 0.6396$).

| Result | Accepted `#4600` (2026-12-22) | Accepted `#8191` (2026-12-26) | This submission | $\beta_0$ gain vs. `#8191` | $q = e^{-2\beta}$ gain vs. `#8191` |
|---|---:|---:|---:|---:|---:|
| Rank-2 dichotomy (edge-conn, Thm. 1(a)) | — | $b \ge 10$ ($5 \log 2$) | **$b \ge 5/2$ ($\frac{5}{4} \log 2$)** | **$4.00\times$** | **$2^{7.5}\times \approx 181\times$** |
| Rank-2 dichotomy ($*$-conn, Thm. 1(b)) | — | $b \ge 10$ ($5 \log 2$) | **$b \ge 4$ ($2 \log 2$)** | **$2.50\times$** | **$2^{6}\times = 64\times$** |
| Wall deletion (Prop. 4.1) | $b - 88$ ($b \ge 160$) | $b - 19$ ($b \ge 19$) | **$b - 1/4$ ($b \ge 14$)**; $b - 1$ ($b \ge 13$) | **$+18.75$ bits** | **$2^{18.75}\times$** |
| Chain-of-defects offset $c_0$ (Prop. 4.2) | $t = b - 132$ | $t = b - 36$ | **$t = b - 12$** | **$+24$ bits** | **$2^{24}\times$** |
| Axial rank-2 classification (Thm. 2) | — | $b \ge 48$ ($24 \log 2$) | **$b \ge 14$ ($7 \log 2$)** | **$3.43\times$** | **$2^{34}\times \approx 1.72 \times 10^{10}\times$** |
| Dobrushin rigidity & moving planes (Thm. 3) | $b \ge 160$ ($80 \log 2$) | $b \ge 48$ ($24 \log 2$) | **$b \ge 14$ ($7 \log 2$)** | **$3.43\times$** | **$2^{34}\times \approx 1.72 \times 10^{10}\times$** |
| Non-axial volume-order separation (Thm. 4) | — | — | **$b \ge 5/2$ ($\frac{5}{4} \log 2$)** | **new** | **new** |

## 2. Certified Theorem 3 Rigidity, Shell-Gap, and Lateral-Stability Curve

For every $b \ge 14$ ($t = b - 12$), every $\nu \in \mathrm{ex}(\mathcal{G}_\beta) \setminus \{D\}$ satisfies $\liminf_N A_N(\nu) \ge \frac{t}{8b} - 2 T(b)$ and $\liminf_R (2R)^{-1} \sum_{x \in S_R} |\nu(\sigma_x) - D(\sigma_x)| \ge \frac{t}{b} - 32 T(b)$, and any sequence of $k_n$ lateral exterior flips on $\Lambda_n$ with $\limsup_n k_n / n < t / b$ converges weakly to $D$. Exact certified rational targets (verified in `src/verify_all.py`, Check 8; exact decimal floors appear in `data/cert_summary.json`):

| $b$ | $\beta$ | $t = b - 12$ | Deficit gap lower bound | Shell gap lower bound | Lateral slope $t/b$ | Comparison |
|---:|---:|---:|---:|---:|---:|---|
| 14 | $7 \log 2$ | 2 | $> 1/57$ | $> 7/50$ | $1/7$ | New regime ($3.43\times$ lower $\beta_0$ than `#8191`) |
| 15 | $\frac{15}{2} \log 2$ | 3 | $> 1/41$ | $> 19/100$ | $1/5$ | Exceeds `#4600`'s $1/48$ & $1/6$ at $1/10.7$ of $\beta_0$ |
| 16 | $8 \log 2$ | 4 | $> 1/33$ | $> 6/25$ | $1/4$ | **Exceeds `#8191`'s constants at $1/3$ of `#8191`'s $\beta_0$** |
| 18 | $9 \log 2$ | 6 | $> 1/25$ | $> 33/100$ | $1/3$ | |
| 20 | $10 \log 2$ | 8 | $> 1/21$ | $> 39/100$ | $2/5$ | |
| 24 | $12 \log 2$ | 12 | $> 1/17$ | $> 49/100$ | $1/2$ | Half of `#8191`'s $\beta_0$, $> 2\times$ `#8191`'s shell gap |
| 32 | $16 \log 2$ | 20 | $> 1/13$ | $> 31/50$ | $5/8$ | |
| 48 | $24 \log 2$ | 36 | **$> 1/11$** | **$> 37/50$** | **$3/4$** | **`> 3x` `#8191` (`1/33`, `6/25`, `1/4`), `> 4x` `#4600` (`1/48`, `1/6`)** |
| 80 | $40 \log 2$ | 68 | $> 21/200$ | $> 169/200$ | $17/20$ | $84.5\%$ of the asymptotic $(1/8, 1)$ ceilings |
| 160 | $80 \log 2$ | 148 | **$> 11/96$** | **$> 369/400$** | **$37/40$** | **`> 5.5x` `#4600` (`1/48`, `1/6`), $92.25\%$ of asymptotic ceiling** |

As $b \to \infty$, $\frac{t}{8b} = \frac{1}{8}(1 - \frac{12}{b}) \uparrow \frac{1}{8}$ and $\frac{t}{b} = 1 - \frac{12}{b} \uparrow 1$, approaching the theoretical ceilings at $3\times$ faster rate than `#8191` ($1 - \frac{36}{b}$) and $11\times$ faster rate than `#4600` ($1 - \frac{132}{b}$).

## 3. Non-Axial Rank-2 Separation Constants (Theorem 4)

For any primitive non-axial $n \in \mathbb{Z}^3$ with $|n|_{(1)} \ge |n|_{(2)} \ge |n|_{(3)} \ge 0$ ($|n|_{(2)} \ge 1$), any $\Gamma \subset n^\perp \cap \mathbb{Z}^3$ of rank 2, any $\beta \ge \frac{5}{4} \log 2$, and any $\mu \in \mathrm{ex}(\mathcal{G}_\beta^\Gamma)$ with $S_- = -S_+$:
$$\liminf_{N \to \infty} \frac{1}{N} \min_{\xi \in \mathcal{E}} A_N^\xi(\mu) \ge 2 I(n)\, m_*(\beta) \ge \frac{|n|_{(2)}}{4 |n|_{(1)}} m_*(\beta) > 0.$$

| Normal $n$ | Type | Exact $I(n)$ | Exact coefficient $2 I(n)$ | Elementary floor $|n|_{(2)} / (4|n|_{(1)})$ |
|---|---|---:|---:|---:|
| $(1, 1, 0)$ | degenerate tilted | $1/4$ | $1/2$ | $1/4$ |
| $(1, 1, 1)$ | strictly tilted | $7/24$ | $7/12$ | $1/4$ |
| $(2, 1, 0)$ | degenerate tilted | $1/8$ | $1/4$ | $1/8$ |
| $(2, 1, 1)$ | strictly tilted | $1/6$ | $1/3$ | $1/8$ |
| $(2, 2, 1)$ | strictly tilted | $25/96$ | $25/48$ | $1/4$ |
| $(3, 2, 2)$ | strictly tilted | $7/32$ | $7/16$ | $1/6$ |

Consequently, no non-axial rank-2-ergodic single-interface state can ever approach the flat-split deficit threshold of Theorem 3: its moving-planes deficit diverges linearly in $N$ (volume order $\Theta(N^3)$ in unnormalized sum).
