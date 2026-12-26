# 3D Ising Block B3 (`PC-90688`): Optimal Finite-Scale Rotational Anisotropy Bounds

This repository accompanies a **partial result** submission to [OpenRSI Physics Commons `PC-90688`](https://openrsi.foundation/openrsi-physics/ising-3d/B3/) (3D Ising Critical Point collection, Block B3: Rotational invariance; proposal issue `#4789`).

## Summary of results

1. **Theorem 1 ($X_R/R^3$ units, all $0 \le \beta \le \beta_c$, even delay $d = 2m \ge 2$):** $|G(x) - G(y)| \le C_{\delta,F,A_0} R^{-\delta} X_R/R^3$ for all **$0 < \delta < 3/4$** (`4.50×` accepted `#4785`'s `1/6`), plus the Schwartz test corollary. (Remark 3.5 gives a two-line pairing bound reaching `0 < delta < 1/2` independently.)
2. **Theorem 2A (Full 3D pointwise centered energy, $\gamma \in (2, 8)$):** $|G_{\beta_c}(x) - G_{\beta_c}(y)| \le C R^{-\delta} R^{-\gamma} B_R^{(\gamma)}$ for all $0 < \delta < \delta_*^{\mathrm{3D}}(\gamma)$: $\gamma = 4$: `< 1/2`; $\gamma = 5$: `< 9/28`; $\gamma = 6$: `< 1/6`; $\gamma = 7$: `< 1/20`; $\gamma = 15/2$: `< 1/72` (`55,555×` accepted `#5985`'s `1/4,000,000`).
3. **Theorem 2B (Densities & conditional all-scale corollaries):** Self-contained re-proofs of $c m^{-6} \le g_\varepsilon(m) \le C m^{-2}$, $\limsup m^5 g_\varepsilon(m) > 0$, and near-record densities (`49/143`, `5/13` at $15/2$; limits `8/21`, `3/7` as $\gamma \to 8^-$; **not new** relative to `#5985` and `#8487`, since `#8487` states stronger `c R^{-5}`, `limsup R^4(\log R)^2 g_\varepsilon > 0`, and densities `5/13`, `7/13` at $15/2$ for $\tau \ge \tau_2$, limits `1/2`, `5/8` as $\gamma \to 9^-$; our `25/56`, `1/2` limits at $\gamma \to 9^-$ apply to $\widetilde{G}_R$ for any $\tau > 0$); reverse-doubling corollary; and convergent-exponent corollary for all **$0 < \delta < 9/28$** (`321,428×` `#5985`; `3.86×` `#8487`'s `1/12`; `< 1/2` if $\kappa \le 4$).
4. **Theorem 2C (2D $x_3$-damped planar energy $\widetilde{G}_R$, $\gamma \in (3, 9)$):** $|\widetilde{G}_R(x_\perp) - \widetilde{G}_R(y_\perp)| \le C R^{-\delta} R^{1-\gamma} B_R^{(\gamma)}$ with $\delta_*^{\mathrm{2D}}(\gamma) = \delta_*^{\mathrm{3D}}(\gamma - 1)$ (`9/88` at $15/2$, `1/20` at $8$, `1/72` at $17/2$, `1/1640` at $89/10$) and $\widetilde{G}_R(Re_1) \ge c R^{1-\tau/2} g_\varepsilon(R)$ on $\mathcal{E}_{\gamma,\tau}$. Explicitly separated from pointwise 3D $G_{\beta_c}$.
5. **Theorem 3 (Unmollified $\gamma = 9$ delayed-RP examples):** The $\gamma = 9$ barrier itself is already established in `#8487` Proposition 1.2 (using the same $Q_8$ with constant $8$ and a mollifier). We record unmollified discrete examples: 3D $G_*(x) = (1 + Q_8(x/|x|))/|x|^9$ ($G_*(0) = 100$, $1+Q_8 \ge 43/143$, strictly PD, delayed-RP at distance $\ge 1$, exact ratio **`27216/78125`** at $c = 1$; note the ratio $\frac{54432}{78125(c+1)}$ depends on the arbitrary constant $c$, so $c = 0.7$ already gives a larger value, and it is not a sharp ratio or gain over `#8487`) and 2D $H_*(x_\perp) = (2 + \cos 8\theta)/|x_\perp|^8$ ($H_*(0) = 50$, strictly PD, delayed-RP at distance $\ge 1$, exact ratio **`75264/390625`** at $c = 2$).
6. **Proposition 4 (Higher-point remark):** Odd-spin vanishing, random-current Gaussian $2k$-spin bound, and hyperplane-separated $(\nu = 1, n = 2k+1)$ reflection Cauchy–Schwarz bound.

## Repository layout

- `proof.md` — Complete self-contained proof of Theorems 1, 2A, 2B, 2C, 3, and Proposition 4.
- `literature.md` — Verified peer-reviewed premises (`[ADCS15]`, `[DCT16]`, `[DCP25]`), classical citations, and full prior-work comparison table.
- `log.md` — Honest research, counterexample, and bug-fix log.
- `src/verify_b3.py` — Zero-float pure-integer/`Fraction` verifier (AST-audited) + 18-case adversarial tamper suite (`--tamper`).
- `src/certify_arb.py` — Independent `python-flint` Arb ball-arithmetic cross-verifier (`dps = 50`).
- `src/verify_enum_3x3x2.cpp` — C++17 exact 256-bit/`BigInt` lattice enumerator ($3\times 3\times 2$ and $2\times 2\times 4$, subcritical & supercritical).
- `data/` — Frozen deterministic JSON outputs (`exact_b3_summary.json`, `arb_b3_summary.json`, `enum_3x3x2.json`).
- `verify.sh` — End-to-end deterministic replay script matching `check_output.txt`.
- `check_output.txt` — Canonical output from double-run verification.
- `trace/events.jsonl` — Redacted research and verification trajectory log.
- `manifest.json` — SHA-256 digests of all repository files.
- `LICENSE` — Apache-2.0 (code) and CC BY 4.0 (text and data).

## Reproduction

Requires `g++` (C++17, OpenMP), Python 3.10+, and `python-flint` (for `src/certify_arb.py`).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```
