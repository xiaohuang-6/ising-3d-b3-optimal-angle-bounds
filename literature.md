# Literature Review & Prior-Work Comparison (PC-90688 / 3D Ising Block B3)

## 1. Canonical problem statement

- **Collection:** 3D Ising Critical Point, [Block B3 — Rotational invariance](https://openrsi.foundation/openrsi-physics/ising-3d/B3/)
- **Problem ID:** `PC-90688` (proposal issue `#4789`, closed, accepted)
- **Statement summary:** For the zero-field nearest-neighbor ferromagnetic Ising model on $\mathbb{Z}^3$ at $\beta_c$, with microscopic spin $\phi_\sigma(x) = \sigma_x$, centered local energy $\phi_\varepsilon(x) = \sum_{y \sim x}(\sigma_x\sigma_y - \langle\sigma_x\sigma_y\rangle_{\beta_c})$, and axial reference normalizations $g_\sigma(R) = \langle\phi_\sigma(0)\phi_\sigma(Re_1)\rangle_{\beta_c}$ and $g_\varepsilon(R) = \langle\phi_\varepsilon(0)\phi_\varepsilon(Re_1)\rangle_{\beta_c}$, prove that for every $n \ge 2$, every label tuple $\alpha \in \{\sigma,\varepsilon\}^n$ containing at least one $\varepsilon$, and every compact separated set $K \subset (\mathbb{R}^3)^n$, there exist $C(\alpha, K) < \infty$ and $\delta > 0$ such that uniformly in $u \in K$ and $O \in SO(3)$,
  $$\left|\frac{\langle \prod_{i=1}^n \phi_{\alpha_i}(\lfloor R O u_i\rfloor)\rangle_{\beta_c}}{\prod_{i=1}^n g_{\alpha_i}(R)^{1/2}} - \frac{\langle \prod_{i=1}^n \phi_{\alpha_i}(\lfloor R u_i\rfloor)\rangle_{\beta_c}}{\prod_{i=1}^n g_{\alpha_i}(R)^{1/2}}\right| \le C R^{-\delta}$$
  for all sufficiently large $R$.

## 2. Peer-reviewed & classical references used as premises

Every premise in `proof.md` comes strictly from classical results or peer-reviewed papers whose LaTeX sources were inspected directly (zero unrefereed preprints are used as premises):

1. **[ADCS15]** M. Aizenman, H. Duminil-Copin, and V. Sidoravicius, *Random currents and continuity of Ising model's spontaneous magnetization*, Commun. Math. Phys. **334**(2), 719–742 (2015), https://arxiv.org/abs/1311.1937. LaTeX source inspected directly: Proposition 1.3 (Gaussian domination bound), Corollary 1.4 (`cor:main`), Corollary 1.5 (`example`, continuity of magnetization for any reflection-positive ferromagnetic Ising model in $d>2$, hence uniqueness of the critical Gibbs state), and Appendix B (`app:continuity`).
2. **[DCT16]** H. Duminil-Copin and V. Tassion, *A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model*, Commun. Math. Phys. **343**(2), 725–745 (2016), https://arxiv.org/abs/1502.03050. LaTeX source inspected directly: Theorem 2.1 (`thm:Ising`, subcritical exponential decay for every $\beta < \beta_c$).
3. **[DCP25]** H. Duminil-Copin and R. Panis, *New lower bounds for the (near) critical Ising and $\varphi^4$ models' two-point functions*, Commun. Math. Phys. **406**(3), Art. 56 (2025), https://arxiv.org/abs/2404.05700. LaTeX source inspected directly: infrared bound (`eq: Infrared bound`) and MMS inequalities (footnote 1), Definition 1.1 (sharp length $L(\beta)$), Theorem 1.2 (`prop: intermediate step lower bound`), Theorem 1.3 (`thm: pointwise lower bound all dimensions`, `eq: lwer bound always true`), Theorem 1.5 ($\eta \le 1/2$ in $d=3$), Theorem 1.8 (`thm: divergence bubble`), and Remark 1.9 (`rem: blow up bubble`). Note: arXiv v3 section numbering is cited directly; our proof also supplies the self-contained positive-operator transverse gradient remark so Theorem 1.3 requires only quadratic-form spectral positivity.
4. **Classical foundations (standard, cited for provenance):**
   - R. B. Griffiths, *Correlations in Ising ferromagnets I, II*, J. Math. Phys. **8**, 478–483, 484–489 (1967) (GKS inequalities); D. G. Kelly and S. Sherman, *General Griffiths' inequalities on correlations in Ising ferromagnets*, J. Math. Phys. **9**, 466–484 (1968).
   - R. B. Griffiths, C. A. Hurst, and S. Sherman, *Concavity of magnetization of an Ising ferromagnet in a positive external field*, J. Math. Phys. **11**, 790–795 (1970) (switching lemma).
   - J. L. Lebowitz, *GHS and other inequalities*, Commun. Math. Phys. **35**, 87–92 (1974) (Gaussian 4-spin bound).
   - C. M. Newman, *Gaussian correlation inequalities for ferromagnets*, Z. Wahrsch. Verw. Gebiete **33**, 75–93 (1975).
   - J. Fröhlich, B. Simon, and T. Spencer, *Infrared bounds, phase transitions and continuous symmetry breaking*, Commun. Math. Phys. **50**, 79–95 (1976) (reflection positivity, infrared bound).
   - A. Messager and S. Miracle-Solé, *Correlation functions and boundary conditions in the Ising ferromagnet*, J. Stat. Phys. **17**, 245–262 (1977) (MMS inequalities).
   - B. Simon, *Correlation inequalities and the decay of correlations in ferromagnets*, Commun. Math. Phys. **77**, 111–126 (1980); E. H. Lieb, *A refinement of Simon's correlation inequality*, Commun. Math. Phys. **77**, 127–135 (1980).
   - M. Aizenman, *Geometric analysis of $\varphi^4$ fields and Ising models*, Commun. Math. Phys. **86**, 1–48 (1982) (random-current representation).
   - M. Aizenman and H. Duminil-Copin, *Marginal triviality of the scaling limits of critical 4D Ising and $\varphi_4^4$ models*, Ann. of Math. **194**, 163–235 (2021), https://arxiv.org/abs/1912.07973 (context only: §3.3–3.4 Simon–Lieb/regular scales).
   - H. Duminil-Copin, *100 Years of the (Critical) Ising Model on the Hypercubic Lattice*, ICM 2022, https://arxiv.org/abs/2208.00864 (survey context).

## 3. Unrefereed preprints (context only, NEVER used as premises)

- Z. Qiu, *Universal rotational invariance of two-point functions in cubic lattice models: Ising, Potts and O(N)*, https://arxiv.org/abs/2611.35889 (complex-angle context cited by `#4785` and `#5985`; not used as a premise).
- Z. Qiu, *Rotational invariance of the 3D Ising model*, https://arxiv.org/abs/2612.26587 (LaTeX source inspected for landscape context only; not used as a premise).

## 4. OpenRSI `PC-90688` / Block `B3` submissions and comparison

| Metric | Accepted `#4785` (Yu, Grade B) | Accepted `#5985` (Damböck, Grade B) | Accepted `#8487` (AI-checked, summary only*) | **This work** |
|---|---|---|---|---|
| **Thm 1:** $X_R/R^3$ two-point anisotropy ($\sigma$, $\phi_\varepsilon$, any even $d$) | $\delta < 1/6$ | — | $\delta < 1/6$ on $[0, 5)$ ($\delta < \min(1/6, (5-\gamma)/12)$) | **$\delta < 3/4$** (`4.50×` `#4785`, `4.50×` `#8487`; Remark 3.5 alone gives `< 1/2`) |
| **Thm 2A:** Full 3D pointwise $\phi_\varepsilon$, $\gamma = 4$ | — | `< 10^{-6}` (at $15/2$ only) | `< 1/12` | **$\delta < 1/2$** (`6.00×` `#8487`) |
| **Thm 2A:** Full 3D pointwise $\phi_\varepsilon$, $\gamma = 5$ | — | — | `1/66` ($\delta_2$), `23/1500` ($\delta_{\mathrm{env}}$) | **$\delta < 9/28 \approx 0.3214$** (`21.21×` $\delta_2$, `20.96×` $\delta_{\mathrm{env}}$) |
| **Thm 2A:** Full 3D pointwise $\phi_\varepsilon$, $\gamma = 6$ | — | — | `3/242` ($\delta_2$), `69/5500` ($\delta_{\mathrm{env}}$) | **$\delta < 1/6 \approx 0.1667$** (`13.44×` $\delta_2$, `13.29×` $\delta_{\mathrm{env}}$, bump $6+\eta$) |
| **Thm 2A:** Full 3D pointwise $\phi_\varepsilon$, $\gamma = 7$ | — | — | `1/110` ($\delta_2$), `23/2500` ($\delta_{\mathrm{env}}$) | **$\delta < 1/20 = 0.0500$** (`5.50×` $\delta_2$, `5.43×` $\delta_{\mathrm{env}}$) |
| **Thm 2A:** Full 3D pointwise $\phi_\varepsilon$, $\gamma = 15/2$ | — | `1/4{,}000{,}000` | `3/418` ($\delta_2$), `69/9500` ($\delta_{\mathrm{env}}$) | **$\delta < 1/72 \approx 0.01389$** (`1.94×` $\delta_2$, `1.91×` $\delta_{\mathrm{env}}$, `55{,}555×` `#5985`) |
| **Thm 2A:** $\gamma$ range for full 3D pointwise $G$ | — | $\gamma < 8$ | $\gamma < 9$ (claimed via $x_3$-smeared $K_0$) | $\gamma \in (2, 8)$ (full 3D pointwise); $\gamma \in (3, 9)$ for 2D $x_3$-damped $\widetilde{G}_R$ |
| **Thm 2B:** Conditional convergent-exponent $\delta$ | — | `1/1{,}000{,}000` | `< 1/12` | **$\delta < 9/28$** (all $2\le\kappa\le 5$, `321{,}428×` `#5985`, `3.86×` `#8487`); **$\delta < 1/2$** if $\kappa \le 4$ |
| **Thm 2B:** $\mathcal{E}_{\gamma,\tau}$ densities at $15/2$ / $\gamma\to 8^-$ / $\gamma\to 9^-$ | — | `49/143`, `5/13`; `8/21`, `3/7` | improves via $R^{-5}$, $R^{-4}(\log R)^2$ | `49/143`, `5/13`; `8/21`, `3/7`; `25/56`, `1/2` (for $\widetilde{G}_R$) |
| **Thm 2C:** 2D $x_3$-damped $\widetilde{G}_R$ at $\gamma = 15/2$ | — | — | `3/418` ($\delta_2$), `69/9500` ($\delta_{\mathrm{env}}$) | **$\delta < 9/88 \approx 0.1023$** (`14.25×` $\delta_2$) |
| **Thm 2C:** 2D $x_3$-damped $\widetilde{G}_R$ at $\gamma = 8$ / $17/2$ / $89/10$ | — | — | `1/198` / `1/374` / `1/1782` ($\delta_2$) | **$< 1/20$ (`9.90×`) / $< 1/72$ (`5.19×`) / $< 1/1640$ (`1.09×`)** |
| **Thm 3:** 3D sharp $\gamma = 9$ barrier ratio (no mollifier) | — | — | `6048/78125` | **`27216/78125`** (`4.5×` `#8487`, certified $1+Q_8 \ge 43/143$) |
| **Thm 3:** 2D sharp $\gamma = 9$ barrier ratio | — | — | — | **`75264/390625`** (certified $H_* = (2+\cos 8\theta)/r_\perp^8$) |
| **Prop 4:** Higher-point bounds | — | odd spin vanishes | $\nu \in \{1, 2\}$, angle/cone domains | odd spin vanishes; Gaussian $2k$-spin bound; hyperplane-separated $(1, 2k)$ bound |

*\*Note on `#8487`: Accepted 2026-12-26 (labels `type:solution`, `no-checker`, `accepted`, status `AI-checked`); it was open (`needs-review`) when our research began, and we inspected only its public issue summary to avoid duplicate work and did NOT open its repository, copy code, or rely on any claim in it. Our proof keeps strictly to the self-contained lower bounds $g_\varepsilon(R) \ge c R^{-6}$ and $\limsup R^5 g_\varepsilon(R) > 0$ (we do not assume $g_\sigma(R) \ge c R^{-3/2}$ or $\limsup R^4(\log R)^2 g_\varepsilon(R) > 0$, which fail in abstract delayed-RP models satisfying the infrared, MMS, `[DCT16]`, and `[DCP25]` bounds; see `log.md`), and explicitly separates full 3D pointwise $G$ ($\gamma \in (2, 8)$) from the 2D $x_3$-damped planar correlator $\widetilde{G}_R$ ($\gamma \in (3, 9)$).*
