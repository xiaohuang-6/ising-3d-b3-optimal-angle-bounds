# Optimal Finite-Scale Rotational Anisotropy Bounds for 3D Ising Spin and Energy Correlations (`PC-90688`, Block B3)

**Status:** Partial result for `PC-90688` (3D Ising Critical Point collection, Block B3: Rotational invariance).  
**Premises:** Classical inequalities and peer-reviewed papers `[ADCS15]`, `[DCT16]`, and `[DCP25]` only (zero unrefereed preprints used as premises; zero Monte Carlo or conformal bootstrap input).  
**Machine verification:** Three independent deterministic layers (`verify_b3.py` zero-float pure-integer/`Fraction` verifier + 18-case adversarial tamper suite, `certify_arb.py` independent `python-flint` Arb ball-arithmetic verifier, and `verify_enum_3x3x2.cpp` exact 256-bit/`BigInt` C++17 lattice enumerator across all $2^{18} = 262{,}144$ states of $3\times 3\times 2$ and $2^{16} = 65{,}536$ states of $2\times 2\times 4$).

---

## 1. Setup and main theorems

Consider the zero-field nearest-neighbor ferromagnetic Ising model on $\mathbb{Z}^3$ with spins $\sigma_x \in \{\pm 1\}$ and formal Hamiltonian $-\beta \sum_{\langle x,y\rangle} \sigma_x \sigma_y$ (each unordered nearest-neighbor bond counted once). By `[ADCS15]` (Corollary 1.5 and Appendix B), the critical Gibbs measure at $\beta_c$ is unique, so we work with the infinite-volume limit $\langle \cdot \rangle_\beta$ of free-boundary boxes for $0 \le \beta \le \beta_c$. Write $\|\cdot\|$ or $|\cdot|$ for the Euclidean norm, $|\cdot|_1$ for $\ell^1$, and $|\cdot|_\infty$ for $\ell^\infty$.

Define the microscopic spin and centered local energy fields
$$
\phi_\sigma(x) = \sigma_x, \qquad
\phi_\varepsilon(x) = \sum_{y : |y - x|_1 = 1} \big(\sigma_x \sigma_y - \langle \sigma_x \sigma_y \rangle_\beta\big),
$$
together with the two-point functions $S_\beta(x) = \langle \sigma_0 \sigma_x \rangle_\beta$, $G_\beta(x) = \langle \phi_\varepsilon(0)\phi_\varepsilon(x)\rangle_\beta$, and axial reference normalizations $s_m = S_{\beta_c}(m e_1)$ and $g(m) = g_\varepsilon(m) = G_{\beta_c}(m e_1)$ (and $g_\sigma(m) = s_m$). For any integer $R \ge 4$ and exponent $\gamma > 0$, define the running maximum and near-record set
$$
B_R^{(\gamma)} = \max_{4 \le m \le R} m^\gamma g(m), \qquad
\mathcal{E}_{\gamma,\tau} = \big\{ R \ge 4 : B_R^{(\gamma)} \le R^\tau R^\gamma g(R) \big\} \quad (\tau > 0),
$$
with logarithmic density
$$
D_{\gamma,\tau}(X) = \frac{1}{\log X} \sum_{\substack{4 \le R \le X \\ R \in \mathcal{E}_{\gamma,\tau}}} \frac{1}{R}.
$$
Define the unified exponent function on $a \in [0, 6)$:
$$
\delta_*(a) = \begin{cases}
\dfrac{6 - a}{8}, & 0 \le a \le 2, \\[8pt]
\dfrac{(6 - a)^2}{4(10 - a)}, & 2 < a < 6.
\end{cases}
$$
Note that $\delta_*(a)$ is continuous at $a = 2$ ($\delta_*(2) = 1/2$) and satisfies $\delta_*(a) < 4 - a$ for all $a \in [0, a_0)$ with $a_0 = (44 - 8\sqrt{7})/6 \approx 3.8056$ (so $\gamma_0 = a_0 + 2 \approx 5.8056$ in 3D). Define the 3D energy exponent
$$
\delta_*^{\mathrm{3D}}(\gamma) = \begin{cases}
\delta_*(\gamma - 2) = \dfrac{8 - \gamma}{8}, & 2 < \gamma \le 4, \\[8pt]
\min\!\left(\delta_*(\gamma - 2),\, 6 - \gamma\right), & 4 < \gamma < 35/6, \\[8pt]
\dfrac{1}{6}, & 35/6 \le \gamma \le 6, \\[8pt]
\delta_*(\gamma - 2) = \dfrac{(8 - \gamma)^2}{4(12 - \gamma)}, & 6 < \gamma < 8.
\end{cases}
$$
(At $\gamma = 35/6$, $6 - 35/6 = 1/6 < \delta_*(23/6) = 169/888 \approx 0.1903$; at $\gamma = 29/5$, $\delta_*(19/5) = 121/620 \approx 0.1952 < 1/5 = 6 - 29/5$.)

Our results are as follows.

### Theorem 1 (Universal two-point anisotropy in $X_R / R^3$ units)
Let $F_0 = c + \sum_A c_A \prod_{u \in A} \sigma_u$ be any fixed finite local observable with $c_A \ge 0$ invariant under the octahedral group $O_h$ of signed coordinate permutations about $0$ (including the spin $\phi_\sigma$ with minimal even delay $d = 2$ and the energy $\phi_\varepsilon$ with $d = 4$, and any even $d = 2m \ge 2$). Set $G(x) = \mathrm{Cov}_\beta(F_0, F_x)$ and $X_R = \sum_{|x|_\infty \le R} G(x)$. Fix any **$0 < \delta < 3/4$** and $A_0 < \infty$. Then there exist constants $C_{\delta,F,A_0}, C_{\delta,F,f} < \infty$, independent of $\beta, R, O$, such that for all $0 \le \beta \le \beta_c$, all $R \ge 1$, and all $x, y \in \mathbb{Z}^3$ with $R \le |x|, |y| \le 2R$ and $\big||x| - |y|\big| \le A_0$,
$$
|G(x) - G(y)| \le C_{\delta,F,A_0}\, R^{-\delta}\, \frac{X_R}{R^3},
\tag{1}
$$
and for every Schwartz function $f$ on $\mathbb{R}^3$ and every $O \in O(3)$,
$$
\left|\sum_{x \in \mathbb{Z}^3} G(x)\,[f(Ox/R) - f(x/R)]\right| \le C_{\delta,F,f}\, R^{-\delta}\, X_R.
\tag{2}
$$
In particular, this raises the exponent range of accepted `#4785` from $0 < \delta < 1/6$ to $0 < \delta < 3/4$ (**`4.50×`**) on the exact same scope. (Remark 3.5 records a two-line pairing observation that independently gives $0 < \delta < 1/2$, **`3.00×`** `#4785`.)

### Theorem 2A (Full 3D pointwise centered-energy anisotropy, all $\gamma \in (2, 8)$)
For the critical 3D Ising model ($\beta = \beta_c$), fix any $\gamma \in (2, 8)$, any $0 < \delta < \delta_*^{\mathrm{3D}}(\gamma)$, and any $0 < c_0 \le C_0 < \infty$, $A > 0$. Then there exists $C = C(\gamma, \delta, c_0, C_0, A) < \infty$ such that for all integers $R \ge 4$ and all $x, y \in \mathbb{Z}^3$ with $c_0 R \le |x|, |y| \le C_0 R$ and $\big||x| - |y|\big| \le A$,
$$
|G_{\beta_c}(x) - G_{\beta_c}(y)| \le C\, R^{-\delta}\, R^{-\gamma} B_R^{(\gamma)}.
\tag{3}
$$
Representative supremum exponents:
- $\gamma = 4$: $\delta < 1/2$ (`6.00×` accepted `#8487`'s $1/12$);
- $\gamma = 5$: $\delta < 9/28 \approx 0.3214$ (`21.21×` `#8487`'s $\delta_2 = 1/66$);
- $\gamma = 6$: $\delta < 1/6 \approx 0.1667$ (`13.44×` `#8487`'s $\delta_2 = 3/242$, via bumping to $\gamma' = 6 + \eta$);
- $\gamma = 7$: $\delta < 1/20 = 0.0500$ (`5.50×` `#8487`'s $\delta_2 = 1/110$);
- $\gamma = 15/2$: $\delta < 1/72 \approx 0.01389$ (`55{,}555×` accepted `#5985`'s $1/4{,}000{,}000$, `1.94×` `#8487`'s $\delta_2 = 3/418$).

Moreover, on the near-record set $\mathcal{E}_{\gamma,\tau}$ with any $0 < \tau < \delta$, (3) implies the relative bound
$$
\frac{|G_{\beta_c}(x) - G_{\beta_c}(y)|}{g_\varepsilon(R)} \le C\, R^{-(\delta - \tau)}.
$$

### Theorem 2B (Lower bounds, near-record densities, and conditional all-scale corollaries)
At $\beta = \beta_c$ in $d = 3$:
1. **Unconditional axial bounds (*not new* relative to `#5985` and `#8487`):** $c m^{-6} \le g(m) \le C m^{-2}$ for all $m \ge 4$, $\limsup_{m\to\infty} m^5 g(m) > 0$, and sub-unitarity decay $u_m \le C_\delta (n/m)^\delta u_n$ ($m \ge n \ge 4$, all $0 < \delta < 1$) holds for both $u_m = s_m$ and $u_m = g(m)$. *(These lower bounds are strictly weaker than accepted `#8487`'s stated $g_\varepsilon(R) \ge c R^{-5}$ and $\limsup R^4(\log R)^2 g_\varepsilon(R) > 0$, which use `[DSS23]`, and are re-proved here only to keep the argument self-contained under `[ADCS15]`, `[DCT16]`, `[DCP25]`.)*
2. **Logarithmic densities of $\mathcal{E}_{\gamma,\tau}$ (*not new* for $\gamma \in (5, 8]$ relative to `#5985` and `#8487`):** For every fixed $\tau > 0$,
   $$
   \liminf_{X\to\infty} D_{\gamma,\tau}(X) \ge \frac{(\gamma - 4)^2}{(\gamma - 2)(\gamma - 1)} \quad (\gamma \in [6, 9)), \qquad
   \limsup_{X\to\infty} D_{\gamma,\tau}(X) \ge \frac{\gamma - 5}{\gamma - 1} \quad (\gamma \in (5, 9)).
   \tag{4}
   $$
   At $\gamma = 15/2$: lower $\ge 49/143$, upper $\ge 5/13$. Limits as $\gamma \to 8^-$: $8/21$ and $3/7$. Limits as $\gamma \to 9^-$ (applicable to Theorem 2C): $25/56$ and $1/2$. *(Relative to accepted `#8487` — which states stronger densities $(\gamma-5)/(\gamma-1)$ and $(\gamma-4)/(\gamma-1)$ for $\tau \ge \tau_2$, e.g. `5/13` and `7/13` at $\gamma = 15/2$, `3/7` and `4/7` at $\gamma = 8$, limits `1/2` and `5/8` as $\gamma \to 9^-$ — our density bounds are strictly weaker, though valid for every fixed $\tau > 0$.)*
3. **Conditional reverse-doubling:** If there exist an integer $m \ge 2$ and $\gamma \in (2, 8)$ such that $\liminf_{R\to\infty} g(mR)/g(R) > m^{-\gamma}$, then $B_R^{(\gamma)} \le C R^\gamma g(R)$ for all $R \ge 4$, so $|G_{\beta_c}(x) - G_{\beta_c}(y)| \le C_\delta R^{-\delta} g(R)$ holds for **all** $R \ge 4$ and all $0 < \delta < \delta_*^{\mathrm{3D}}(\gamma)$. *(Accepted `#8487` states the analogous reduction for $\gamma < 9$ with smaller exponents on $[5, 9)$.)*
4. **Conditional convergent-exponent:** If $\kappa = -\lim_{R\to\infty} \log g(R)/\log R$ exists, then $2 \le \kappa \le 5$, and for **all** large $R$,
   $$
   |G_{\beta_c}(x) - G_{\beta_c}(y)| \le C_\delta R^{-\delta} g(R)
   $$
   for every **$0 < \delta < 9/28$** (`321{,}428×` accepted `#5985`'s $10^{-6}$, `3.86×` `#8487`'s $1/12$), and for every **$0 < \delta < 1/2$** if $\kappa \le 4$ (`6.00×` `#8487`'s $1/12$).

### Theorem 2C (2D $x_3$-damped planar energy correlator, all $\gamma \in (3, 9)$)
For integers $R \ge 4$ and $x_\perp \in \mathbb{Z}^2$, define the $x_3$-damped planar energy correlator
$$
\widetilde{G}_R(x_\perp) = \sum_{x_3 \in \mathbb{Z}} e^{-|x_3|/R} G_{\beta_c}(x_\perp, x_3).
$$
Set $\delta_*^{\mathrm{2D}}(\gamma) = \delta_*^{\mathrm{3D}}(\gamma - 1)$ for $\gamma \in (3, 9)$. For every $\gamma \in (3, 9)$, every $0 < \delta < \delta_*^{\mathrm{2D}}(\gamma)$, and every $0 < c_0 \le C_0 < \infty$, $A > 0$, uniformly for $c_0 R \le |x_\perp|, |y_\perp| \le C_0 R$ and $\big||x_\perp| - |y_\perp|\big| \le A$,
$$
|\widetilde{G}_R(x_\perp) - \widetilde{G}_R(y_\perp)| \le C_{\gamma,\delta,c_0,C_0,A}\, R^{-\delta}\, R^{1 - \gamma} B_R^{(\gamma)}.
\tag{5}
$$
Moreover, for any $0 < \tau < \frac{2}{3}\delta$ and all $R \in \mathcal{E}_{\gamma,\tau}$, we have the lower bound $\widetilde{G}_R(R e_1) \ge c R^{1 - \tau/2} g(R)$, giving relative error
$$
\frac{|\widetilde{G}_R(x_\perp) - \widetilde{G}_R(y_\perp)|}{\widetilde{G}_R(R e_1)} \le C\, R^{-(\delta - \frac{3}{2}\tau)}.
$$
Representative supremum exponents (for 2D $x_3$-damped $\widetilde{G}_R$ only; `#8487` claims its exponents for full 3D pointwise $G$): $\gamma = 15/2$: $\delta < 9/88 \approx 0.1023$; $\gamma = 8$: $\delta < 1/20$; $\gamma = 17/2$: $\delta < 1/72$; $\gamma = 89/10$: $\delta < 1/1640$. (Under the convergent-exponent hypothesis, $\widetilde{G}_R$ satisfies relative error $O(R^{-\delta})$ for all $\delta < 1/2$ across the entire range $2 \le \kappa \le 5$.)

**Honesty boundary.** Theorem 2C applies strictly to the $x_3$-damped planar correlator $\widetilde{G}_R(x_\perp)$, **not** to pointwise 3D $G_{\beta_c}(x_1, x_2, x_3)$: summing over $x_3$ fixes $p_3 = 0$ and suppresses terms such as $6 p_1^2 p_2^2 p_3^2 / |p|^2$ in the 3D symbol. Full 3D pointwise control in this proof covers $\gamma \in (2, 8)$ (Theorem 2A).

### Theorem 3 (Unmollified $\gamma = 9$ delayed-RP examples in 3D and 2D)
The $\gamma = 9$ delayed-RP barrier in 3D is already established in accepted `#8487` Proposition 1.2 (using the same polynomial $Q_8$ with additive constant $8$ and a radius-$1/4$ mollifier). Here we record unmollified discrete examples in 3D and 2D:
1. **3D example:** Let $L_4 = \partial_x^4 + \partial_y^4 + \partial_z^4$. On $\mathbb{R}^3 \setminus \{0\}$,
   $$
   L_4(r^{-1}) = 42\,\frac{x^4 + y^4 + z^4 - 3(x^2y^2 + y^2z^2 + z^2x^2)}{r^9}, \qquad
   L_4^2(r^{-1}) = 124740\,\frac{Q_8(x, y, z)}{r^{17}},
   $$
   where on $r = 1$ (with $e_2 = x^2y^2 + y^2z^2 + z^2x^2$, $e_3 = x^2y^2z^2$),
   $$
   Q_8(x, y, z) = 1 - 18 e_2 + 65 e_2^2 - 52 e_3.
   $$
   Define $G_*(x) = (1 + Q_8(x/|x|))/|x|^9$ for $x \in \mathbb{Z}^3 \setminus \{0\}$ and $G_*(0) = 100$. Then:
   - $G_*$ is $O_h$-invariant, strictly positive ($1 + Q_8 \ge 43/143 > 0$; certified Arb enclosure $\min_{S^2}(1+Q_8) \ge 0.39185126$ in `data/arb_b3_summary.json`), and strictly positive definite on $\mathbb{Z}^3$ (strict diagonal dominance: $\sum_{x \ne 0} 2|x|^{-9} \le 182/3 < 100$);
   - $G_*$ satisfies exact delayed reflection positivity for every axial site mirror ($x\cdot v \ge 1$), axial bond mirror ($x\cdot v \ge 1$), and face-diagonal site mirror ($x\cdot v \ge 1$) without a mollifier;
   - $\sum_{x \ne 0} |x|^a G_*(x) < \infty$ for every $a < 6$ (corresponding to $\gamma < 9$);
   - For the one-parameter family $G_c(x) = (c + Q_8(x/|x|))/|x|^9$, the constant-in-$k$ anisotropy ratio between $(5k, 0, 0)$ and $(3k, 4k, 0)$ is
     $$
     \frac{G_c(5k,0,0) - G_c(3k,4k,0)}{G_c(5k,0,0)} = \frac{1 - 23693/78125}{c + 1} = \frac{54432}{78125(c + 1)},
     $$
     which equals `27216/78125` $\approx 0.348365$ at $c = 1$ (and `6048/78125` at `#8487`'s $c = 8$). Because this ratio depends on the arbitrary additive constant $c$ (for instance $c = 7/10$ keeps $0.7 + Q_8 \ge 0.091851261 > 0$ and already yields the larger ratio `108864/265625` $\approx 0.4098$), `27216/78125` is **not** a sharp ratio and is **not** compared as a mathematical gain over `#8487`'s `6048/78125`.
2. **2D example:** Let $L_{4,\mathrm{2D}} = \partial_x^4 + \partial_y^4$. On $\mathbb{R}^2 \setminus \{0\}$, $L_{4,\mathrm{2D}}^2(-\log r_\perp) = 20160\,\operatorname{Re}((x+iy)^8)/r_\perp^{16}$. Define $H_*(x_\perp) = (2 + \cos 8\theta)/|x_\perp|^8$ ($x_\perp \ne 0$) and $H_*(0) = 50$. Then $H_*$ is $D_4$-invariant, strictly positive ($H_* \ge |x_\perp|^{-8}$), strictly positive definite on $\mathbb{Z}^2$ ($\sum_{x_\perp \ne 0} 3|x_\perp|^{-8} \le 28 < 50$), satisfies delayed RP for all axial site, axial bond, and diagonal site mirrors at distance $\ge 1$, satisfies $\sum_{x_\perp \ne 0} |x_\perp|^a H_*(x_\perp) < \infty$ for every $a < 6$ ($\gamma = a + 3 < 9$), and has exact constant anisotropy ratio between $(5k, 0)$ and $(3k, 4k)$ equal to
   $$
   \frac{H_*(5k,0) - H_*(3k,4k)}{H_*(5k,0)} = \frac{1 - 164833/390625}{3} = \frac{75264}{390625} \approx 0.192676
   $$
   (which similarly depends on the arbitrary additive constant $2$ in $c + \cos 8\theta$, giving $\frac{225792}{390625(c+1)}$ for any $c > 1$).

Together with `#8487` Proposition 1.2, these examples confirm that $\gamma = 9$ (equivalently $a = 6$) cannot be crossed using delayed RP and $O_h$- (resp. $D_4$-) invariance alone.

### Proposition 4 (Higher-point bounds)
At $\beta = \beta_c$ in $d = 3$:
1. **Odd-spin vanishing:** For every $n \ge 2$ and every $\alpha \in \{\sigma, \varepsilon\}^n$ with an odd number of $\sigma$ labels, $\langle \prod_{i=1}^n \phi_{\alpha_i}(x_i) \rangle_{\beta_c} = 0$ by global spin-flip symmetry $\sigma \mapsto -\sigma$.
2. **Gaussian $2k$-spin bound:** For all $k \ge 1$ and $y_1, \dots, y_{2k} \in \mathbb{Z}^3$,
   $$
   0 \le \left\langle \prod_{j=1}^{2k} \sigma_{y_j} \right\rangle_{\beta_c} \le \sum_{\text{pairings } \pi} \prod_{\{a,b\}\in\pi} \langle \sigma_{y_a}\sigma_{y_b}\rangle_{\beta_c} \le (2k-1)!! \max_{a < b} S_{\beta_c}(y_a - y_b)^k.
   $$
3. **Hyperplane-separated $(\nu = 1, n = 2k+1)$ bound:** Suppose there exist an axial or face-diagonal vector $v$ and an integer $m$ defining a separating mirror $H$ ($x\cdot v = m$, or $x\cdot v = m + 1/2$ for axial $v$) with reflection $\vartheta$, such that $x_1\cdot v \ge m + 2$ (resp. $m + 3$) and $y_j\cdot v \le m - 1$ (resp. $m$) for all $j = 1, \dots, 2k$. Set $d_1 = |x_1 - \vartheta x_1|_\infty$ (assuming $d_1 \ge 4$) and $d_{\min} = \min\big(\min_j |y_j - \vartheta y_j|_\infty,\, \min_{a<b} |y_a - y_b|_\infty,\, \min_{a<b} |y_a - \vartheta y_b|_\infty\big) \ge 1$. Then reflection Cauchy–Schwarz across $H$, the reflection bound $|G_{\beta_c}(x)| \le g_\varepsilon(|x|_\infty)$, MMS monotonicity, and the Gaussian $4k$-spin bound (2) yield
   $$
   \left|\left\langle \phi_\varepsilon(x_1) \prod_{j=1}^{2k} \sigma_{y_j} \right\rangle_{\beta_c}\right|
   \le \langle \phi_\varepsilon(x_1)\phi_\varepsilon(\vartheta x_1)\rangle_{\beta_c}^{1/2} \left\langle \prod_{j=1}^{2k} \sigma_{y_j}\sigma_{\vartheta y_j}\right\rangle_{\beta_c}^{1/2}
   \le \sqrt{(4k-1)!!}\; g_\varepsilon(d_1)^{1/2}\, g_\sigma(d_{\min})^k.
   $$
   *(All three parts are exact and require no reverse-doubling or unproved lower bound on $g_\sigma$; converting $g_\sigma(d_{\min})$ to $g_\sigma(R)$ when $d_{\min} = c_1 R < R$ would require an additional scale-comparison bound.)*

---

## 2. Preliminaries: positivity, delayed RP, and transfer measures

### 2.1. Random-current and reflection-positivity inputs
In a finite free-boundary graph, expanding $e^{\beta \sigma_u \sigma_v} = \sum_{n_e \ge 0} \frac{\beta^{n_e}}{n_e!}(\sigma_u\sigma_v)^{n_e}$ defines the random-current representation (`[Aiz82]`, `[GHS70]`, `[ADCS15]`, `[DCT16]`). Using the switching lemma:
- For any disjoint sets $A, B$, $0 \le \mathrm{Cov}(\sigma_A, \sigma_B) \le \sum_{u \in A, v \in B} \langle \sigma_u \sigma_v \rangle_\beta$ (GKS II + switching). In particular, for any $O_h$-invariant $F_0$ with $c_A \ge 0$, $G_\beta(x) = \mathrm{Cov}_\beta(F_0, F_x) \ge 0$ for all $x$ with disjoint supports (for $\phi_\varepsilon$, all $|x|_1 \ge 2$, and for $S_\beta$ all $x$), and for $\phi_\varepsilon$ we obtain $G_{\beta_c}(x) \le \sum_{|u|=|v|=1} (S_{\beta_c}(x)S_{\beta_c}(x+v-u) + S_{\beta_c}(x+v)S_{\beta_c}(x-u)) \le C/|x|^2$ for $|x| \ge 4$ from the infrared bound (`[DCP25]`, eq. `eq: Infrared bound`).
- **Four-spin switching lower bound (VII):** For vertex-disjoint bonds $(a, b)$ and $(c, d)$, writing $A = S(a,b)S(c,d)$, $B = S(a,c)S(b,d)$, $C = S(a,d)S(b,c)$, and $T$ for the normalized double-current mass with sources $(\{a,b,c,d\}, \varnothing)$ where all four vertices belong to the same union cluster, switching along a path between each pair gives $A = T + m_{A}$, $B = T + m_{B}$, $C = T + m_{C}$ with $m_A, m_B, m_C \ge 0$, while $\langle \sigma_a\sigma_b\sigma_c\sigma_d\rangle = A + B + C - 2T$. Hence
  $$
  |B - C| = |m_B - m_C| \le m_B + m_C = \operatorname{Cov}(\sigma_a\sigma_b, \sigma_c\sigma_d) \le m_B + m_C + 2T = B + C.
  \tag{6}
  $$
  Passing to the infinite-volume limit gives $|S(x)S(x+e_j-e_i) - S(x+e_j)S(x-e_i)| \le \operatorname{Cov}(\sigma_0\sigma_{e_i}, \sigma_x\sigma_{x+e_j}) \le G_{\beta_c}(x)$ for $|x|_1 \ge 2$ (allowing $i = j$).
- **Subcritical exponential decay:** For every fixed $\beta < \beta_c$, $G_\beta$ decays exponentially (`[DCT16]`, Theorem 2.1). By monotonicity in $\beta$ and box size, every free spin monomial moment increases as $\beta \uparrow \beta_c$ to its critical value.
- **Volume-growth and Gaussian ball bounds (for Theorem 1):** Let $X_R = \sum_{|x|_\infty \le R} G_\beta(x)$ for $F_0$ with $c_A \ge 0$. For $T \ge L \ge 1$, the Cauchy–Schwarz cube argument yields $X_T \le C \max(1, (T/L)^3) X_L$. For $0 < r \le 1$, majorizing $\mathbf{1}_{|u|\le c_1 r}$ by $C_{c_1} e^{-|u|^2/(2r^2)}$ gives $\int_{|u|\le c_1 r} S_\beta(p+u)\,du \le C_{c_1} r^3 X_{1/r}$. (When $F_0$ has overlapping supports at small $|x|_\infty$, the finitely many terms with $|x|_\infty < d$ are controlled by $G_\beta(0) \le C_F X_1 \le C_F X_R$ — note that for $\phi_\varepsilon$, $\mathrm{Cov}(\sigma_0\sigma_u, \sigma_0\sigma_v) \ge 0$ by GKS II even when the bonds share the vertex $0$, so **all** $G_\beta(x) \ge 0$ identically for every $x \in \mathbb{Z}^3$!)
- **Gaussian $2k$-spin bound (for Proposition 4):** In a finite free graph, we prove $\langle \sigma_{y_1}\cdots\sigma_{y_{2k}}\rangle \le \sum_{j=2}^{2k} \langle \sigma_{y_1}\sigma_{y_j}\rangle \langle \prod_{r\notin\{1,j\}} \sigma_{y_r}\rangle$ by induction on $k$ (the $k=2$ case is Lebowitz's inequality $\langle \sigma_a\sigma_b\sigma_c\sigma_d\rangle = A+B+C-2T \le A+B+C$). For general $k \ge 2$, take two independent currents $\mathbf{n}_1$ (source $\{y_1, \dots, y_{2k}\}$) and $\mathbf{n}_2$ (sourceless). In every configuration contributing to $\mathbf{n}_1$, the vertex $y_1$ has odd degree, so its cluster in $\mathbf{n}_1 + \mathbf{n}_2$ contains at least one other odd vertex $y_j$ ($j \in \{2, \dots, 2k\}$). Applying a union bound over $j = 2, \dots, 2k$ and switching along a path from $y_1$ to $y_j$ toggles both $y_1$ and $y_j$ into $\mathbf{n}_2$ while preserving $\mathbf{n}_1 + \mathbf{n}_2$, yielding
  $$
  \frac{\sum_{\partial\mathbf{n}_1=\{y_1,\dots,y_{2k}\},\,\partial\mathbf{n}_2=\varnothing,\,y_1\leftrightarrow y_j} w(\mathbf{n}_1)w(\mathbf{n}_2)}{Z^2}
  = \frac{\sum_{\partial\mathbf{n}_1=\{y_r:r\ne 1,j\},\,\partial\mathbf{n}_2=\{y_1,y_j\}} w(\mathbf{n}_1)w(\mathbf{n}_2)}{Z^2}
  = \langle \sigma_{y_1}\sigma_{y_j}\rangle \left\langle \prod_{r\notin\{1,j\}} \sigma_{y_r}\right\rangle.
  $$
  (The connection condition $y_1 \leftrightarrow y_j$ is automatic on the right-hand side because $\partial\mathbf{n}_2 = \{y_1, y_j\}$.) Summing over $j = 2, \dots, 2k$ and iterating yields the $(2k-1)!!$ Gaussian bound; passing to the infinite-volume limit finishes Proposition 4(2).

### 2.2. Delayed reflection positivity and Stieltjes/Cauchy representation
Let $v$ be either a signed coordinate axis $\pm e_i$ or a face diagonal $\pm e_i \pm e_j$ ($i \ne j$), with unit normal $n = v/|v|$. Let $G$ be a real $O_h$-invariant kernel on $\mathbb{Z}^3$ satisfying delayed reflection positivity with delay $m \ge 1$ ($d = 2m$, even): for every such $v$, the matrix $[G(x - \vartheta y)]$ is positive semidefinite on $\{x : x\cdot v \ge m\}$ (where $\vartheta$ reflects across $x\cdot v = 0$), and for axial $v$, also on $\{x : x\cdot v \ge m+1\}$ with respect to the axial bond mirror $x\cdot v = 1/2$. For the Ising covariance of $F_0$, choosing $m$ strictly larger than $\max_{u \in \mathrm{supp}(F_0)} |u\cdot v|$ ensures that every translate $F_x$ ($x\cdot v \ge m$) lies strictly inside the open half-space $x\cdot v > 0$ (and for axial bond mirrors $x\cdot v = 1/2$, $x\cdot v \ge m+1$ keeps every bond strictly on one side). Notice $d = 2$ for $\sigma$ ($m = 1$) and $d = 4$ for $\phi_\varepsilon$ ($m = 2$).

*(Why delay is necessary.)* Even for independent spins ($\beta = 0$) with $F_x = \sum_{|e|=1} \sigma_{x+e}$, the axial layer sums at $k = 0$ are the autocorrelation of $(1, 4, 1)$: $A_0 = 18$, $A_1 = 8$, $A_2 = 1$, $A_l = 0$ ($l \ge 3$). The undelayed $2\times 2$ Hankel determinant is $A_0 A_2 - A_1^2 = 18 - 64 = -46 < 0$. Shifting past the support ($d = 4$) restores PSD trivially.

For $k \in \mathbb{R}^3$ with $k \perp v$, define the layer sums $A_l(k) = \sum_{x\cdot v = l} G(x) e^{ik\cdot x}$, which are real and even in $l$. Assuming $\sum_x |G(x)| < \infty$ (valid for $G_\beta$ at $\beta < \beta_c$ by `[DCT16]`, and for weighted kernels in Theorems 2A/2C by summability), the normalized square-average argument shows that $[A_{d+i+j}(k)]_{i,j\ge 0}$ is PSD for all allowed $v$, and $[A_{d+1+i+j}(k)]_{i,j\ge 0}$ is PSD for axial $v$. By the bounded log-convex norm argument and the spectral theorem,
$$
A_{d+j}(k) = \int_{-1}^{1} \lambda^j\, d\mu_k(\lambda) \qquad (j \ge 0),
$$
with a finite positive measure $\mu_k$ supported on $[0, 1]$ for axial $v$ and $[-1, 1]$ for face-diagonal $v$, and total mass $\mu_k([-1, 1]) = A_d(k)$. Writing $w = 1 - \cos(s/|v|)$ and summing the geometric series yields, for complex $s$ near $0$,
$$
S(k + sn) = H_k(w) + \int_{A > 0} \frac{d\nu_k(A)}{A + w},
\tag{7}
$$
where $H_k$ is holomorphic on a fixed disk $|w| \le w_*$ and real on its real diameter (absorbing the degree-$<d$ polynomial in $1-w$, the $\lambda \le 1/2$ integral including all $\lambda < 0$, and the regular polynomial quotient for $\lambda > 1/2$), and $\nu_k$ is the nonnegative pushforward of $\frac{\lambda^{-d}(1-\lambda^2)}{2\lambda}\,d\mu_k(\lambda)\big|_{\lambda > 1/2}$ under $A = (1-\lambda)^2/(2\lambda) > 0$.

---

## 3. Core analytic lemmas: one-sided imaginary bounds and boundary-clustered continuation

### Lemma 3.1 (One-sided imaginary-part bound without subtraction, uniform in $\beta < \beta_c$)
Let $G_\beta$ ($0 \le \beta < \beta_c$) be the covariance of an $O_h$-invariant observable $F_0$ with $c_A \ge 0$ and **even** delay $d = 2m \ge 2$, and set $S(p) = \sum_x G_\beta(x) e^{ip\cdot x}$. Let $k \in \mathbb{R}^3$, $k \perp n$, and $s \in \mathbb{C}$ with $|k| + |s|$ sufficiently small and $\Re s \ne 0$. Write $w = 1 - \cos(s/|v|)$ and $b = |w| \asymp |s|^2$. Then:
1. (Upper bound) $|S(k + sn)| \le C_d \frac{|s|}{|\Re s|} X_{1/(|k|+|s|)}$.
2. (One-sided imaginary bound) If $\Im w < 0$ and $\zeta = w/b$ satisfies $|\zeta + 1| \le \eta_0 = \frac{1}{16d}$, then
   $$
   \Im S(k + sn) \ge -C_d\, \frac{|\Im w|}{b}\, X_{1/(|k|+|s|)}.
   \tag{8}
   $$

**Proof.** Set $d$ real Lagrange nodes $w_j = \epsilon_j b$ with $\epsilon_j = \frac{j+1}{20d} \in (0, \frac{1}{20}]$ ($j = 0, \dots, d-1$) and one auxiliary real node $w_d = b$. Let $s_0, \dots, s_d > 0$ be the corresponding real line parameters with $1 - \cos(s_j/|v|) = w_j$, so $s_j \asymp |s|$. Subtract the degree-$(d-1)$ Lagrange interpolant $\sum_{j=0}^{d-1} \ell_j(w) S(k + s_j n)$ from (7). By realness of the coefficients $S(k + s_j n) \ge 0$ and nodes $w_j$,
$$
\left|\Im \sum_{j=0}^{d-1} \ell_j(w) S(k + s_j n)\right| \le C_d \frac{|\Im w|}{b} \max_{0 \le j < d} S(k + s_j n) \le C_d \frac{|\Im w|}{b} X_{1/(|k|+|s|)},
$$
using the real structure-factor bound $0 \le S(p) \le C X_{1/|p|}$ (proved by 3-direction averaged interpolation as in `#4785` §4) and volume growth $X_T \le C \max(1, (T/L)^3) X_L$. For the holomorphic term $H_k(w)$, the degree-$<d$ polynomial is annihilated identically by the interpolant, and the $\lambda \le 1/2$ integral has total mass $\le A_d(0) \le C_d X_{1/(|k|+|s|)}$ and analytic remainder $O_d(b^d X_{1/(|k|+|s|)})$ with imaginary part $O_d(|\Im w| b^{d-1} X_{1/(|k|+|s|)}) = O_d(\frac{|\Im w|}{b} X_{1/(|k|+|s|)})$.

For the Stieltjes integral in (7), we have the **exact algebraic partial-fraction identity**
$$
\frac{1}{A + w} - \sum_{j=0}^{d-1} \frac{\ell_j(w)}{A + w_j} = \frac{\prod_{j=0}^{d-1}(w - w_j)}{(A + w)\prod_{j=0}^{d-1}(A + w_j)}.
\tag{9}
$$
Split the integral over $A > 0$ into two regimes:
- **Regime 2 ($A \ge 2b$):** Write $t = b/A \in (0, 1/2]$ and $\zeta = w/b = -1 + \xi - i\psi$ with $0 \le \xi \le \eta_0$ and $0 < \psi \le \eta_0$ (since $|\zeta| = 1$, $\xi = 1 + \Re\zeta \ge 0$, and $\Im w < 0 \implies \psi > 0$). The integrand in (9) equals $\frac{b^d}{A^{d+1}} h(\zeta)$, where
  $$
  h(\zeta) = \frac{\prod_{j=0}^{d-1}(\zeta - \epsilon_j)}{1 + t\zeta}.
  $$
  Because $d$ is **even**, $(-1)^d = +1$, so $h(-1 + \xi) = \frac{\prod_{j=0}^{d-1}(1 - \xi + \epsilon_j)}{1 - t + t\xi} > 0$ strictly! Moreover,
  $$
  \frac{h'(\zeta)}{h(\zeta)} = \sum_{j=0}^{d-1} \frac{1}{\zeta - \epsilon_j} - \frac{t}{1 + t\zeta}.
  $$
  For $0 \le \xi \le \eta_0$, $0 \le s \le \psi \le \eta_0$, $\epsilon_j \in (0, 1/20]$, and $t \in [0, 1/2]$, writing $\zeta_s = -1 + \xi - is$:
  - $\Re\frac{1}{\zeta_s - \epsilon_j} \le \frac{-1+\eta_0}{(1+1/20)^2 + \eta_0^2} \le -\frac{4}{5}$, while $\Re\big(-\frac{t}{1+t\zeta_s}\big) < 0$;
  - $|\Im\frac{1}{\zeta_s - \epsilon_j}| \le \frac{\eta_0}{(1-\eta_0)^2}$ and $|\Im\frac{t}{1+t\zeta_s}| \le \frac{(1/4)\eta_0}{(1/2)^2} = \eta_0$, so $|\Im(h'/h)| \le \frac{1}{4}|\Re(h'/h)|$ and $|\arg(-h'/h)| \le \arctan(1/4) < 1/4$;
  - Along the vertical segment $s \in [0, \psi]$, $\big|\frac{d}{ds}\arg h(\zeta_s)\big| = |\Re(h'/h)| \le \frac{d}{1-\eta_0} + 1$, so $|\arg h(\zeta_s)| \le \eta_0(\frac{d}{1-\eta_0} + 1) \le \frac{1}{8}$.
  Hence $|\arg(-h'(\zeta_s))| \le \frac{3}{8} < \frac{\pi}{2}$, which gives $-\Re h'(\zeta_s) > 0$ everywhere on $[0, \psi]$. By the Cauchy–Riemann equations and $h(-1+\xi) \in \mathbb{R}$,
  $$
  \Im h(-1 + \xi - i\psi) = -\int_0^\psi \Re h'(-1 + \xi - is)\,ds > 0!
  $$
  *(This exact inequality is also independently certified across the entire domain $(t, \xi, \psi) \in [0, 1/2]\times [0, \eta_0]\times [0, \eta_0]$ for $d \in \{2, 4, 6\}$ by `python-flint` Arb adaptive bisection in `certify_arb.py`.)* Thus the entire $A \ge 2b$ integral has **nonnegative** imaginary part.
- **Regime 3 ($0 < A < 2b$):** In the left-hand side of (9), $\Im\frac{1}{A+w} = \frac{-\Im w}{|A+w|^2} > 0$, while $|\Im \ell_j(w)| \le C_d \frac{|\Im w|}{b}$. At the real node $w_d = b$, evaluating (9) gives the strictly positive integrand $p_d(A) = \frac{\prod_{i=0}^{d-1}(b - w_i)}{(A+b)\prod_{i=0}^{d-1}(A+w_i)}$. For $0 < A < 2b$ and $0 \le j < d$,
  $$
  \frac{1/(A + w_j)}{p_d(A)} = \frac{(A + b)\prod_{i \ne j}(A + w_i)}{\prod_{i=0}^{d-1}(b - w_i)} \le 3\left(\frac{41}{20}\right)^{d-1}\left(\frac{20}{19}\right)^d \le \left(\frac{60}{19}\right)^d.
  $$
  Meanwhile, evaluating (9) at the real node $w = w_d = b$ directly gives
  $$
  \int_{A > 0} p_d(A)\,d\nu_k(A)
  = \big(S(k+s_d n) - H_k(b)\big) - \sum_{j=0}^{d-1} \ell_j(b)\big(S(k+s_j n) - H_k(w_j)\big).
  $$
  Since $|\ell_j(b)| \le C_d$, $S(k+s_j n) \le C X_{1/(|k|+|s|)}$, and the interpolation remainder of $H_k$ is $O_d(b^d A_d(0)) \le O_d(X_{1/(|k|+|s|)})$, we obtain $\int_{A > 0} p_d(A)\,d\nu_k(A) \le C_d X_{1/(|k|+|s|)}$. Combining with the pointwise ratio bound above yields $\int_{0 < A < 2b} \frac{d\nu_k(A)}{A + w_j} \le (\frac{60}{19})^d \int_{A > 0} p_d(A)\,d\nu_k(A) \le C_d X_{1/(|k|+|s|)}$. Therefore the $0 < A < 2b$ integral has imaginary part $\ge -C_d \frac{|\Im w|}{b} X_{1/(|k|+|s|)}$.

Adding the interpolant, $H_k$, Regime 2, and Regime 3 yields (8). Part (1) follows from evaluating (9) at $w = b$ together with $|A + w| \ge c(A + b)|\Re s|/|s|$. $\square$

### Lemma 3.2 (One-sided imaginary-part bound with degree-$(2m-2)$ subtraction, $a \in (0, 6)$)
Let $G$ be a real $O_h$-invariant kernel on $\mathbb{Z}^3$ (or $D_4$-invariant on $\mathbb{Z}^2$) with $G(0) = 0$, $M = \sum_x |x|^a |G(x)| = 1$ for some $a \in (0, 6)$, and delayed RP ($d = 4$ for site mirrors $x\cdot v \ge 2$, axial bond mirrors $x\cdot v \ge 3$). Let $m \in \{1, 2, 3\}$ be chosen as: $m = 1$ for $a \in (0, 2)$, $m = 2$ for $a \in [2, 4)$, and $m = 3$ for $a \in [4, 6)$. Let $T(p)$ be obtained from $S(p)$ by subtracting its Taylor polynomial of degree $2m - 2$ at $0$ (constant for $m=1$; constant + quadratic for $m=2$; constant + quadratic + quartic for $m=3$). Then for all small real $p$, $\|\nabla^j T(p)\| \le C |p|^{a-j}$ ($0 \le j \le 2m-2$), and for small $|k| + |s|$ with $\Re s \ne 0$:
1. $|T(k + sn)| \le C \frac{|s|}{|\Re s|}(|k| + |s|)^a$.
2. If $\Im w < 0$ and $|\zeta + 1| \le \eta_m = \frac{1}{48}$ ($\zeta = w/b$, $b = |w| \asymp |s|^2$), then
   $$
   \Im T(k + sn) \ge -C \frac{|\Im w|}{b} (|k| + |s|)^a.
   \tag{10}
   $$

**Proof.** On each line $k + sn$, the subtracted polynomial is even in $s$ by mirror symmetry and hence polynomial in $w = 1 - \cos(s/|v|)$ up to analytic $O(|w|^m)$ terms absorbed into $H_k(w)$. Expanding (7) in $w$ through order $m - 1$ yields a remainder integral
$$
\int_{A > 0} \frac{(-1)^m w^m}{A^m(A + w)}\,d\nu_k(A).
$$
Monotone convergence as $w \downarrow 0$ shows $\int A^{-m} d\nu_k(A) < \infty$, and the coefficients of $w^j$ ($0 \le j \le m-1$) in $T$ are $O(|k|^{a-2j})$ by the derivative bounds on $T$ (valid also at the boundary values $a = 2, m = 2$ and $a = 4, m = 3$ because $2m > a$ in every case). Evaluating at $w = b$ gives $\int \frac{b^m}{A^m(A+b)}\,d\nu_k(A) \le C(|k| + |s|)^a$, yielding (1) via $|A+w| \ge c(A+b)|\Re s|/|s|$.

For (2), the polynomial and analytic remainders have real coefficients and imaginary part $O(|\Im w| b^{m-1}) = O(\frac{|\Im w|}{b}(|k|+|s|)^a)$ (since $b^m \asymp |s|^{2m} \le (|k|+|s|)^a$). For $m = 1$, $\Im\frac{-w}{A(A+w)} = \Im\frac{1}{A+w} > 0$ for all $A > 0$. For $m \in \{2, 3\}$:
- **Regime $A \ge 2b$:** Set $t = b/A \in (0, 1/2]$ and $f_m(\zeta) = (-1)^m \zeta^m / (1 + t\zeta)$. At $\zeta_s = -1 + \xi - is$ ($0 \le \xi \le \eta_m$, $0 \le s \le \psi \le \eta_m$), we have $f_m(-1+\xi) > 0$ and $f_m'/f_m = m/\zeta_s - t/(1+t\zeta_s)$, satisfying $|\Im(f_m'/f_m)| \le \frac{1}{4}|\Re(f_m'/f_m)|$ and $|\arg f_m(\zeta_s)| \le \frac{1}{8}$ (verified symbolically in `verify_b3.py` and globally across $(t, \xi, \psi) \in [0, 1/2]\times [0, 1/48]\times [0, 1/48]$ in `certify_arb.py`). Hence $\Im f_m(\zeta) = -\int_0^\psi \Re f_m'(\zeta_s)\,ds > 0$.
- **Regime $0 < A < 2b$:** Expanding $\frac{(-1)^m w^m}{A^m(A+w)} = \frac{1}{A+w} - \sum_{j=0}^{m-1} \frac{(-w)^j}{A^{j+1}}$, we have $\Im\frac{1}{A+w} > 0$ and $\sum_{j=1}^{m-1} \frac{|\Im w^j|}{A^{j+1}} \le C \frac{|\Im w|}{b} \frac{b^2}{A^2} \le C' \frac{|\Im w|}{b} \frac{b^m}{A^m(A+b)}$ (for $A < 2b$, since $b/A > 1/2$ and $A+b < 3b$). Integrating gives (10). $\square$

### Lemma 3.3 (Boundary-clustered Mellin–Fourier continuation and 3-round bootstrap)
Fix $a \in [0, 6)$ and write $T$ for $S/X_{1/p_*}$ when $a = 0$ (Theorem 1, with $p_* = \sqrt{r^2 + z^2}$, $|z|$ arbitrary) and for the subtracted symbol $T$ of Lemma 3.2 when $a \in (0, 6)$ (Theorems 2A/2C, with $|z| \le 2r$ in 3D or $z = 0$ in 2D). Let $e_{\mathrm{im}}(a) = 4$ for $a \in [0, 2]$ and $e_{\mathrm{im}}(a) = 6 - a$ for $a \in (2, 6)$, and set
$$
L(a) = \begin{cases}
\dfrac{8}{6 - a}, & 0 \le a \le 2, \\[8pt]
\dfrac{10 - a}{6 - a}, & 2 < a < 6.
\end{cases}
$$
Note that $L(0) = 4/3$, $L(2) = 2$, $L(a) > 1$ for all $a \in [0, 6)$, and $L(a)(a + 2) - 8(L(a) - 1) = \max(0, a - 2) = 4 - e_{\mathrm{im}}(a)$.

Fix a large integer $M \ge 16$ and choose tiny constants $0 < \delta_1 = \delta_1(M) \le e^{-2M}$ (so $\delta_1 < \frac{1}{4M^2} \le \frac{1}{1024}$ since $e^{2M} > \frac{4}{3}M^3 > 4M^2$), $\delta_2 = \delta_1^2$, $\varepsilon = \delta_2 / 8 = \delta_1^2 / 8$, and
$$
\beta = \left(1 + \frac{12\delta_1}{\pi}\right)^{-1} > 1 - \frac{1}{M}, \qquad
\kappa = \frac{\pi}{\pi/4 - 2\varepsilon} = \frac{4}{1 - \delta_1^2/\pi} < 4 + \frac{1}{M}, \qquad
Y = \frac{\beta(1 - 1/M)}{\kappa L(a)} \log(1/r).
$$
For real $\tau$, define the nonnegative radial kernel
$$
W(t) = \exp\!\big(8t - e^{\beta t}\big)\, P(t), \qquad P(t) \in \{1,\, 1 + \cos(\tau t),\, 1 + \sin(\tau t)\},
$$
and for complex $q$ with $|\Im q| \le 2\sqrt{\delta_1}$, define
$$
\Psi(\theta, q) = \int_{\mathbb{R}} W(t + q)\,\psi(r e^t)^2\, T(r e^t e(\theta) + z e_3)\,dt,
$$
where $\psi \in C^\infty([0, \infty))$ equals $1$ on $[0, b_0/2]$ and $0$ on $[b_0, \infty)$ for sufficiently small $b_0 = b_0(\delta_1) \in (0, 1/4]$ (chosen so that $b_0(3 + \cot\varepsilon) \le s_{\max}$, and for $a = 0$ also $c_0 + b_0(1 + \cot\varepsilon) \le s_{\max}$, where $s_{\max}$ is the small-momentum radius of Lemmas 3.1–3.2). Write $c_m(q)$ for the $\theta$-Fourier coefficients of $\Psi(\cdot, q)$ ($c_m = 0$ unless $m \in 4\mathbb{Z}$, and $c_{-m} = c_m$ by evenness), and set $F(q) = e^{4q} c_4(q)$.

Then, for all $|\tau| \le 2\log(1/r)$ and all sufficiently small $r$ (depending on $a, M, \delta_1$), with $c_\tau = 2\sqrt{\delta_1} < \frac{1}{M}$, $\theta_3 = \frac{\log(\sqrt{\delta_1}/(2\delta_1 + \delta_2))}{\log(\sqrt{\delta_1}/(\frac{3}{2}\delta_1))} = 1 - \frac{\log(\frac{4}{3} + \frac{2}{3}\delta_1)}{\frac{1}{2}\log(1/\delta_1) - \log(3/2)} > 1 - \frac{1/2}{M - 1/2} > 1 - \frac{1}{M}$ (using $e > 5/2 > 9/4 \implies \log(3/2) < 1/2$), and $\sigma_0 = e_{\mathrm{im}}(a)\, \theta_3\, \frac{Y}{\log(1/r)}$:
1. If $a < 4$ (taking $M$ large enough that $1/M < 4 - a$), take $\sigma = \min(\sigma_0, 4 - a - \frac{1}{M})$ (note $\sigma_0 < 4 - a$ already holds for $a \in [0, a_0)$). Then the unsmoothed fourth harmonic $b_4(r, z)$ of $T(r e(\theta) + z e_3)$ satisfies
   $$
   |b_4(r, z)| \le C_{a,M}\, r^{a + \nu}, \qquad
   \nu = \sigma \cdot \frac{\rho/2}{c_\tau + \rho/2} \cdot \left(1 - \frac{1}{M}\right),
   \tag{11}
   $$
   for any fixed $0 < \rho < \pi/2$, and hence $|T(r e(\theta) + z e_3) - T(r e(\theta') + z e_3)| \le C_{a,M}\, r^{a + \nu}$ for all $\theta, \theta' \in \mathbb{R}$.
2. If $a \in (4, 6)$ (in 3D or 2D), then with $\sigma = \sigma_0$ and $\nu$ as in (11) (requiring $a + \nu < 6$), the unsmoothed coefficients $b_0(r, z), b_4(r, z)$ satisfy, uniformly for $1 \le \lambda \le 3$ and $|z| \le 2r$,
   $$
   T(r e(\theta) + z e_3) = b_0(r, z) + 2 b_4(r, z)\cos(4\theta) + O_{a,M}(r^{a + \nu}), \qquad
   b_4(\lambda r, z) = \lambda^4 b_4(r, z) + O_{a,M}(r^{a + \nu}).
   \tag{12}
   $$

**Proof.** We detail the five exact steps.

*Step 1 (Charts and overlap propagation).* Decompose $W(t)$ into a linear combination of $W_\omega(t) = \exp((8 + i\omega)t - e^{\beta t})$ with $\omega \in \{0, +\tau, -\tau\}$ (specifically $W_0$, $W_0 + \frac{1}{2}(W_{+\tau} + W_{-\tau})$, or $W_0 + \frac{1}{2i}(W_{+\tau} - W_{-\tau})$). For each $\alpha \in (\pi/4)\mathbb{Z}$, set $n = e(\alpha)$, $e = e(\alpha + \pi/2)$, $u = \theta - \alpha$, $s_0 = \sin u$, and define on the strip $\varepsilon \le \Re u \le \pi/2 - \varepsilon$ (for $W$ and each component $W_\omega$):
$$
A_{\alpha, W_\omega}(\theta, q) = \int_0^{b_0} W_\omega\!\left(\log\frac{b}{r s_0} + q\right) T(b\cot u\, n + b e + z e_3)\,\frac{db}{b},
$$
with $A_\alpha$ the corresponding linear combination. For $u = x + iy$ on $\varepsilon \le x \le \pi/2 - \varepsilon$, we have $\operatorname{sgn}(\arg s_0) = \operatorname{sgn}(y)$, $|\arg s_0| \le \pi/2 - \varepsilon$, $|\cot u| \le \cot\varepsilon$, $\Re\cot u > 0$, and $|\cot u|/\Re\cot u \le C_{\delta_1} e^{2|y|}$. Whenever $|\Im q| \le 5\delta_1$, we have $|-\arg s_0 + \Im q| \le (\pi/2 - \varepsilon) + 5\delta_1 < \pi/2 + 5\delta_1$, so $\beta|-\arg s_0 + \Im q| < \frac{\pi}{2} - \frac{\delta_1}{2}$ (as $\frac{\pi}{2} - \frac{\pi/2 + 5\delta_1}{1 + 12\delta_1/\pi} = \frac{\delta_1}{1 + 12\delta_1/\pi} > \frac{\delta_1}{2}$) and $\cos(\beta(-\arg s_0 + \Im q)) > \sin(\delta_1/2) > 0$. Setting $D_1 = r^a e^{5\delta_1|\tau|}$ (or $D_1 = e^{5\delta_1|\tau|}$ for $a = 0$) and noting $|e^{i\omega(\log(b/(rs_0)) + q)}| = e^{\omega(\arg s_0 - \Im q)}$, Lemmas 3.1(1)/3.2(1) yield, with $v_b = b/(r|s_0|)$,
$$
|A_{\alpha, W_\omega}(\theta, q)| \le \begin{cases}
C_{\delta_1}\, D_1\, e^{(a+2)|y|}, & \omega y \le 0, \\
C_{\delta_1}\, D_1\, e^{(\pi/2)|\omega|}\, e^{(a+2)|y|}, & \omega y \ge 0.
\end{cases}
$$
(For $a = 0$, $X_{1/(|k|+|s|)}/X_{1/p_*} \le C(1 + v_b^{-3})$ is absorbed by $v_b^8$ since $|s_0| \ge \sin\varepsilon > 0$.)

On the real overlap interval $[\alpha + \pi/4 + \varepsilon,\, \alpha + \pi/2 - \varepsilon]$ of width $W = \pi/4 - 2\varepsilon = \pi/4 - \delta_2/4$, we have $\arg s_0 = 0$ and disagreement requires $r e^t \ge b_0/2$, so $|A_{\alpha, W_\omega} - A_{\alpha+\pi/4, W_\omega}| \le C_{\delta_1} D_1 \exp(-c_{\delta_1} r^{-\beta})$. Fix the integer $K_0(a) = 8 + \lceil 5\pi L(a)/(L(a)-1) \rceil$. On the upper rectangle $[0, W]\times [0, LY+1]$ (and the reflected lower rectangle $[0, W]\times [-LY-1, 0]$), compare the harmonic measure $\omega_{\mathrm{bot}}(x, y)$ of the bottom side $[0, W]\times\{0\}$ with the harmonic minorant $V(x, y) = \sin(\pi x/W)\frac{\sinh(\kappa(LY+1-|y|))}{\sinh(\kappa(LY+1))} \le \omega_{\mathrm{bot}}(x, y)$ (by the maximum principle, since $V \le 1$ on $y = 0$ and $V = 0$ on the other three sides). At every horizontal point at fixed distance $\ge \frac{3}{8}\delta_2$ from both overlap endpoints and every $|y| \le LY$,
$$
\omega_{\mathrm{bot}}(x, y) \ge \sin\!\left(\frac{3\pi\delta_2}{8W}\right)(1 - e^{-2\kappa})\, e^{-\kappa LY} = c_0(\delta_1)\, r^{\beta(1 - 1/M)},
$$
since $\kappa L Y = \beta(1 - 1/M)\log(1/r)$. Because $c_{\delta_1} c_0(\delta_1) r^{-\beta} r^{\beta(1 - 1/M)} = c_{\delta_1} c_0(\delta_1) r^{-\beta/M} \to +\infty$ dominates $\frac{\pi}{2}|\tau| + (a+2)(LY+1) + B\log(1/r) = O_{a,M}(\log(1/r))$ uniformly for $|\tau| \le 2\log(1/r)$, the maximum principle applied to $\log|A_{\alpha, W_\omega} - A_{\alpha+\pi/4, W_\omega}|$ gives, for every fixed $B > 0$ (we take $B = K_0(a) + 10$),
$$
|A_{\alpha, W_\omega}(\theta, q) - A_{\alpha+\pi/4, W_\omega}(\theta, q)| \le C_{\delta_1, B}\, D_1\, r^B
\tag{13}
$$
and hence the same bound for $A_\alpha - A_{\alpha+\pi/4}$, at every horizontal point at distance $\ge \frac{3}{8}\delta_2$ from the overlap endpoints and every $|y| \le LY$.

*Step 2 (Contour shift and Fejér summation).* Define $A_{y, W_\omega}(t, q)$ by taking chart $\alpha$ on $\pi/8 \le t - \alpha < 3\pi/8$ (the seams lie at distance $\pi/8 - \varepsilon > \pi/16 \gg \frac{3}{8}\delta_2$ from the overlap endpoints), and denote its $t$-Fourier coefficients by $d_{m, \omega}(y, q)$ (and those of $A_y$ by $d_m(y, q)$, and of $\Psi_{W_\omega}$ by $c_{m, \omega}(q)$). Note $|d_{m,\omega}(0, q) - c_{m,\omega}(q)| \le C_{\delta_1} D_1 \exp(-c_{\delta_1} r^{-\beta})$ for all $m$, and $c_{m,\omega}(q) = c_{-m,\omega}(q)$ by $O_h$ evenness (with $c_{m,\omega} = 0$ unless $m \in 4\mathbb{Z}$). By Cauchy's theorem on each chart strip:
- For any $m \ge 0$ (or any $m < 0$ with $|m| \le K_0(a)$), shifting from $y = 0$ to $y = Y$ gives $|d_{m,\omega}(Y, q) - e^{-mY} c_{m,\omega}(q)| \le C_{\delta_1, B} D_1 (1 + e^{K_0 Y}) r^B \le C_{\delta_1, B} D_1 r^{10}$ (since $Y < \log(1/r)$ and $B = K_0(a) + 10$).
- For $|m| \ge 8$: whenever $\omega m \ge 0$ (including $\omega = 0$), shift $c_{m,\omega}$ to $y' = -LY\operatorname{sgn} m$ (where $\omega y' \le 0$, so **no** $e^{(\pi/2)|\omega|}$ factor appears!), giving $|c_{m,\omega}(q)| \le C_{\delta_1} D_1 e^{(a+2-|m|)LY} + C_{\delta_1, B} D_1 r^B$; by evenness $c_{-m,\omega} = c_{m,\omega}$, this holds for **all** $|m| \ge 8$ and all $\omega \in \{0, +\tau, -\tau\}$.
- Consequently, for $8 \le |m| \le K_0(a)$ we get $|d_{m,\omega}(Y, q)| \le C_{\delta_1} D_1 e^{(L(a+2) - (L-1)|m|)Y} + C_{\delta_1, B} D_1 r^{10}$ (using $e^{-mY} e^{(a+2-|m|)LY} \le e^{(L(a+2)-(L-1)|m|)Y}$). For $K_0(a) < |m| \le M_0 := \lceil r^{-6}\rceil$, shift $d_{m,\omega}(Y, q)$ directly to $y' = -LY\operatorname{sgn} m$ (paying at most $e^{(\pi/2)|\tau|}$ when $\omega m < 0$, with $e^{-m(Y-y')} \le 1$ for $m > 0$ and $e^{|m|(Y-y')} \le 1$ for $m < 0$). Because $Y \ge \frac{(15/16)^2}{(4+1/16)L(a)}\log(1/r) > \frac{1}{5L(a)}\log(1/r)$ and $|\tau| \le 2\log(1/r)$, we have $(L-1)(|m|-8)Y \ge \pi\log(1/r) \ge \frac{\pi}{2}|\tau|$ for all $|m| > K_0(a)$, so $e^{(\pi/2)|\tau|}$ is absorbed and
  $$
  |d_{m,\omega}(Y, q)| \le C_{\delta_1}\, D_1\, e^{(L(a+2) - 8(L-1))Y - (L-1)(|m|-K_0)_+ Y} + C_{\delta_1, B}\, D_1\, r^{10}
  $$
  for all $8 \le |m| \le M_0$!

Because $L > 1$ and $L(a+2) - 8(L-1) = 4 - e_{\mathrm{im}}(a)$, summing over $8 \le |m| \le M_0 = \lceil r^{-6}\rceil$ yields $O_{\delta_1}(D_1 e^{(4 - e_{\mathrm{im}}(a))Y})$ (note the $r^{10}$ tail summed over $2M_0 + 1$ modes is $O(D_1 r^4) \ll D_1 e^{(4-e_{\mathrm{im}}(a))Y}$). For $m \in \{0, \pm 4\}$ we have $d_m(Y, q) = e^{-mY} c_m(q) + O_{\delta_1}(D_1 r^{10})$, and for $m \notin 4\mathbb{Z}$ with $|m| < 8$ we have $d_m(Y, q) = O_{\delta_1}(D_1 r^{10})$. Convolving $A_Y$ with the Fejér kernel of order $M_0 = \lceil r^{-6}\rceil$ at any $t$ at distance $\ge \pi/16$ from the seams (using $|A_Y'(s+iY, q)| \le C_{\delta_1} D_1 e^{(\pi/2)|\tau|} e^{(a+2)Y}$ on $|s-t| \le \pi/32$ by Cauchy's estimate on radius $\pi/64$, with $e^{(\pi/2)|\tau|} e^{(a+2)Y}\frac{\log M_0}{M_0} \le C r^{6 - \pi - 1}\log(2/r) \ll r$, and Fejér weight loss $\frac{4}{M_0+1}|e^{4Y}c_4(q)| \ll D_1 r^4$) yields
$$
A_Y(t, q) = c_0(q) + c_4(q)(e^{4it - 4Y} + e^{-4it + 4Y}) + O_{\delta_1}\!\big(D_1 e^{(4 - e_{\mathrm{im}}(a))Y}\big).
$$
For any $t$ in the overlap $[\alpha + \pi/4 + \varepsilon,\, \alpha + \pi/2 - \varepsilon]$ at distance $\ge \frac{3}{8}\delta_2$ from both endpoints and $\ge \pi/16$ from the seams, (13) replaces $A_Y(t, q) = A_{\alpha+\pi/4}(t+iY, q)$ by $A_\alpha(t+iY, q)$ with error $O_{\delta_1, B}(D_1 r^B)$, giving
$$
A_\alpha(t + iY, q) = c_0(q) + c_4(q)(e^{4it - 4Y} + e^{-4it + 4Y}) + O_{\delta_1}\!\big(D_1 e^{(4 - e_{\mathrm{im}}(a))Y}\big).
\tag{14}
$$
On the real line, the same Fejér argument on $\Psi(t, q)$ (where $|\Psi'(t, q)| \le C_{\delta_1} D_1$ directly and $|c_m(q)| \le C_{\delta_1} D_1 e^{(a+2-|m|)LY} + C_{\delta_1, B} D_1 r^B$ for $|m| \ge 8$) yields $\Psi(t, q) = c_0(q) + 2c_4(q)\cos(4t) + O_{\delta_1}(D_1 e^{-e_{\mathrm{im}}(a)Y})$ (note $L(6-a) \ge 8 > e_{\mathrm{im}}(a)$ for all $a \in [0, 6)$ and $2 M_0 r^B \le 4 r^{B-6} \le 4 r^{12}$).

*Step 3 (Boundary-clustered two-angle sign bound).* Take
$$
t \in \left[\frac{\pi}{2} - 5\delta_1,\; \frac{\pi}{2} - \frac{1}{2}\delta_2\right], \qquad v_0 = \frac{\pi}{2} - t \in \left[\frac{1}{2}\delta_2,\; 5\delta_1\right] \subset \left(0, \frac{\pi}{4}\right],
$$
and recall $\varepsilon = \delta_2 / 8$ (with $\delta_1 \le e^{-2M} < 1/100$). Check all strip and seam margins:
- Right overlap/strip margin: $(\pi/2 - \varepsilon) - t = v_0 - \varepsilon \ge \frac{1}{2}\delta_2 - \frac{1}{8}\delta_2 = \frac{3}{8}\delta_2 > 0$;
- Left overlap margin: $t - (\pi/4 + \varepsilon) = \frac{\pi}{4} - v_0 - \varepsilon \ge \frac{\pi}{4} - 5\delta_1 - \frac{1}{8}\delta_2 > \frac{\pi}{8} > \frac{3}{8}\delta_2$;
- Distance to the nearest seam ($3\pi/8$ or $5\pi/8$): $\min(t - 3\pi/8,\, 5\pi/8 - t) \ge \frac{\pi}{8} - 5\delta_1 > \frac{\pi}{16}$.
Thus (14) applies strictly to **both** chart $\alpha = 0$ at $\theta = t + iY$ (comparing with $A_Y(t, q) = A_{\pi/4}(t+iY, q)$ via (13)) and chart $\alpha = \pi/4$ at $\theta = \pi/4 + t + iY$ (comparing with $A_Y(\pi/4+t, q) = A_{\pi/2}(\pi/4+t+iY, q)$ via (13)).

Set $u = t + iY$ and define $\phi(t) = \arg\sin u = \arctan(\cot t \tanh Y)$. By the tangent subtraction identity,
$$
\tan(v_0 - \phi(t)) = \frac{\sin(2v_0)\, e^{-2Y}}{1 + \cos(2v_0)\, e^{-2Y}},
$$
and since $0 < \phi(t) < v_0 \le \pi/4$, we obtain $0 < v_0 - \phi(t) < \tan(v_0 - \phi(t)) \le e^{-2Y}$ strictly! (Also verified across $v_0 \in [\delta_2/2, 5\delta_1]$ in `certify_arb.py`.) Choose $r$ small enough (depending on $a, M, \delta_1$) that $e^{-2Y} \le \frac{1}{4}\delta_2$, $4 e^{-2Y} \le \pi/3$, and $64 e^{-2Y} \le \min(\eta_d, \eta_m)$. Then the continuous strictly decreasing map $\phi$ satisfies:
- $\phi(\pi/2 - \frac{1}{2}\delta_2) \in [\frac{1}{4}\delta_2,\, \frac{1}{2}\delta_2)$, strictly **below** $\delta_2$;
- $\phi(\pi/2 - 5\delta_1) \ge 5\delta_1 - \frac{1}{4}\delta_2 > 4\delta_1 + \delta_2$ (since $\delta_1 < 4/5$), strictly **above** $4\delta_1 + \delta_2$.
Hence $\phi([\pi/2 - 5\delta_1,\, \pi/2 - \frac{1}{2}\delta_2]) \supset [\delta_2,\, 4\delta_1 + \delta_2]$ strictly, and every sampled $q = x + i\phi(t)$ with $x \in [-2\delta_1, 2\delta_1]$ satisfies $|\Im q| = \phi(t) \in [\frac{1}{4}\delta_2, 5\delta_1] \subset [-5\delta_1, 5\delta_1]$ (within Step 1's strip hypothesis).

For each such $q = x + i\phi(t)$, in **both** charts $\alpha = 0$ and $\alpha = \pi/4$ at $\theta = \alpha + u$, the kernel argument $\log\frac{b}{r|s_0|} + x$ is **purely real**, so $W \ge 0$ pointwise! Moreover, writing $\cot u = \frac{\sin(2v_0) - i\sinh(2Y)}{\cosh(2Y) + \cos(2v_0)}$, we have $0 < \Re\cot u \le 2 e^{-2Y}$, $\Im\cot u < 0$, and $\frac{\Re\cot u}{-\Im\cot u} = \frac{\sin(2v_0)}{\sinh(2Y)} \le 4 e^{-2Y}$ (for $Y \ge 1$). Thus for $s = b\cot u/|v| = \alpha_s - i\beta_s$ ($0 < b \le b_0 \le 1/4$, so $\beta_s \le 1/2$), $w = 1 - \cos s$ satisfies $\Im w = -\sin\alpha_s \sinh\beta_s < 0$, $\Re w < 0$, $|\Im w|/|w| \le 32 e^{-2Y}$, and $|\zeta + 1| \le 64 e^{-2Y} \le \min(\eta_d, \eta_m)$ uniformly for all $0 < b \le b_0$! (Also verified in `certify_arb.py`.) Applying Lemma 3.1(2) (for $a = 0$) or Lemma 3.2(2) (for $a \in (0, 6)$) and integrating against $W \ge 0$ gives
$$
\Im A_\alpha(\alpha + t + iY,\, x + i\phi(t)) \ge -C_{\delta_1}\, r^a e^{(a-2)Y} \qquad (\alpha = 0, \pi/4).
$$
(For $a = 0$, the right-hand side is $-C_{\delta_1} e^{-2Y}$.) In (14), $e^{-4i(\alpha + t)}$ equals $+e^{-4it}$ at $\alpha = 0$ and $-e^{-4it}$ at $\alpha = \pi/4$, giving two opposite-sign lower bounds:
$$
\pm \Im(e^{-4it} c_4(q)) \ge -e^{-4Y} \Im c_0(q) - e^{-4Y}|c_4(q) e^{-4Y}| - C_{\delta_1} D_1 e^{-e_{\mathrm{im}}(a)Y}
$$
(since $a - 6 \le -e_{\mathrm{im}}(a)$ for all $a \in [0, 6)$). Using $|\Im c_0(q)| \le C_{\delta_1} D_1$, $|c_4(q)| \le C_{\delta_1} D_1$, and $e^{-4Y} \le e^{-e_{\mathrm{im}}(a)Y}$, combining the two inequalities yields
$$
|\Im(e^{-4it} c_4(q))| \le C_{\delta_1}\, D_1\, e^{-e_{\mathrm{im}}(a) Y}.
$$
Let $\rho(t) = v_0 - \phi(t) \in (0, e^{-2Y}]$. Then $e^{-4it} c_4(q) = e^{4i\rho(t)} e^{-4x} F(q)$, so (using $\cos(4\rho(t)) \ge 1/2$ and $e^{4x} \le 2$)
$$
|\Im F(q)| \le C_{\delta_1}\, D_1\, e^{-e_{\mathrm{im}}(a) Y} + C e^{-2Y} |F(q)|
\tag{15}
$$
holds across the **entire** closed disk $\overline{B_1} = \overline{B(q_0, 2\delta_1)}$ centered at $q_0 = i(2\delta_1 + \delta_2)$, since $\overline{B_1}$ lies inside $[-2\delta_1, 2\delta_1] \times [\delta_2, 4\delta_1 + \delta_2]$, which is strictly covered by $\{x + i\phi(t) : x \in [-2\delta_1, 2\delta_1],\, t \in [\pi/2 - 5\delta_1, \pi/2 - \frac{1}{2}\delta_2]\}$.

*Step 4 (Three-circles and 3-round bootstrap).* Let $B_1' = B(q_0, \frac{3}{2}\delta_1)$, $B_2 = B(q_0, 2\delta_1 + \delta_2)$ (which contains $0 \in \partial B_2$), and $B_3 = B(q_0, \sqrt{\delta_1})$. For $\delta_1 \le e^{-2M} < 1/100$, the radii satisfy $\frac{3}{2}\delta_1 < 2\delta_1 < 2\delta_1 + \delta_2 < \sqrt{\delta_1}$ and $2\delta_1 + \delta_2 + \sqrt{\delta_1} < 2\sqrt{\delta_1} = c_\tau$ (with distance $\ge \frac{1}{2}\sqrt{\delta_1}$ from $\overline{B_3}$ to $|\Im q| = c_\tau$), and $\cos(\beta \Im q) \ge 1/2$ on $|\Im q| \le c_\tau$. Directly from the defining integral of $\Psi(\theta, q)$ we have $|F(q)| \le C_{\delta_1} r^a e^{c_\tau |\tau|}$ on $|\Im q| \le c_\tau$, and hence (by Cauchy's estimate on radius $\frac{1}{2}\sqrt{\delta_1}$) $|F'(q)| \le C_{\delta_1} r^a e^{c_\tau |\tau|}$ on $\overline{B_3}$. (Note $D_1 = r^a e^{5\delta_1|\tau|} \le r^a e^{c_\tau|\tau|}$ since $5\delta_1 < 2\sqrt{\delta_1}$.)

Set $E_0 = 0$. Suppose at round $k \in \{0, 1, 2\}$ that $|F(q)| \le C_{\delta_1} r^a e^{c_\tau |\tau|} e^{-E_k Y}$ holds on $\overline{B_1}$ (true at $k = 0$). Then (15) gives $|\Im F(q)| \le C_{\delta_1} r^a e^{c_\tau |\tau|} e^{-\min(e_{\mathrm{im}}(a),\, 2 + E_k) Y}$ on all of $\overline{B_1}$. For every $q \in B_1'$, $B(q, \delta_1/2) \subset B_1$, so the interior harmonic gradient bound and Cauchy–Riemann equations yield $|F'(q)| = |\nabla \Im F(q)| \le \frac{4}{\delta_1} \sup_{B_1} |\Im F| \le C_{\delta_1} r^a e^{c_\tau |\tau|} e^{-\min(e_{\mathrm{im}}(a),\, 2 + E_k) Y}$ on $B_1'$. Hadamard's three-circles theorem on $(r_1', r_2, r_3) = (\frac{3}{2}\delta_1, 2\delta_1 + \delta_2, \sqrt{\delta_1})$ yields, for all $q \in \overline{B_2}$,
$$
|F'(q)| \le C_{\delta_1}\, r^a e^{c_\tau |\tau|} e^{-E_{k+1} Y}, \qquad E_{k+1} = \theta_3 \min\!\big(e_{\mathrm{im}}(a),\, 2 + E_k\big).
\tag{16}
$$
- For $a \in [4, 6)$, $e_{\mathrm{im}}(a) = 6 - a \le 2$, so **Round 0** ($k = 0$) already gives $E_1 = \theta_3 e_{\mathrm{im}}(a)$, establishing (17) below.
- For $a \in [0, 4)$, if $E_{k+1} Y \ge (4 - a - 1/M)\log(1/r)$, then (16) at $q = 0$ immediately gives $|F'(0; r, z)| \le C_{\delta_1} r^{4 - 1/M} e^{c_\tau|\tau|} \le C_{a,M} r^{a + \sigma} e^{c_\tau|\tau|}$, so (17) holds and the iteration terminates. Otherwise $E_{k+1} Y < (4 - a - 1/M)\log(1/r)$; noting $F(x) = e^{4x} B(r e^{-x}, z)$ for real $x$ (where $B(r, z) = c_4(0; r, z)$), so $F'(0; s, z) = (4 - s\partial_s) B(s, z)$, integrating $\frac{d}{ds}(B(s, z)/s^4) = -F'(0; s, z)/s^5$ from $r$ to $r_0$ (with $|z| \le 2r \le 2s$ for all $s \in [r, r_0]$ when $a > 0$; for $a = 0$, $s_* = \sqrt{s^2 + z^2} \ge p_*$ gives $X_{1/s_*} \le X_{1/p_*}$ monotonically!) converges and yields $|F(0; r, z)| = |B(r, z)| \le C_{a,M} r^a e^{c_\tau|\tau|} e^{-E_{k+1} Y}$. Integrating $F'$ along the straight segment from $0 \in \partial B_2$ to any $q \in \overline{B_1} \subset \overline{B_2}$ gives the same bound on all of $\overline{B_1}$, closing the induction! For $\theta_3 \ge 15/16$ (in fact $\theta_3 \ge 5/6$ suffices; checked in `verify_b3.py`), $E_1 = 2\theta_3$, $E_2 = (2 + 2\theta_3)\theta_3$, and $E_3 = (2 + E_2)\theta_3 > 4 \ge e_{\mathrm{im}}(a)$, so after at most **3 rounds** we obtain
  $$
  |(4 - r\partial_r) B(r, z)| = |F'(0; r, z)| \le C_{a,M}\, r^{a + \sigma} e^{c_\tau |\tau|}.
  \tag{17}
  $$

*Step 5 (Removing the radial weight via two-variable Fourier inversion).* Lift the diagonal $t \mapsto (t, t)$ to
$$
K(u, v) = e^{4u + 4v - \frac{1}{2}(e^{\beta u} + e^{\beta v})} \psi(re^u)\psi(re^v)\, T(r c e^u, r d' e^v, z),
$$
with $c = |\cos\theta| \ge 1/\sqrt{2}$, $d' = |\sin\theta|$. Shifting one coordinate vertically by any fixed $\rho \in (0, \pi/2)$ keeps $\cos(\beta\rho) > \cos\rho > 0$ and invokes only Lemmas 3.1(1)/3.2(1) (no joint analytic continuation needed!). As in `#5985` `angles.md` §4.1 (and `#4785` §6), the Fourier transform $\widehat{K}(\xi, \nu)$ satisfies $|\widehat{K}| \le C_j r^a (1 + L)^{-j}$ and $|\widehat{K}| \le C_\rho r^a (e^{-\rho L} + e^{-c_\beta r^{-\beta}})$ for $L = \max(|\xi|, |\nu|)$, whence for any $T_0 \ge 1$ and $B > 0$,
$$
\int_{|\tau| > T_0} |\widehat{H}_\theta(\tau)|\,d\tau \le C_\rho r^a (1 + T_0) e^{-\rho T_0/2} + C_{\rho, B} r^B,
$$
where $H_\theta(t) = K(t, t)$. For $a < 4$, integrating (17) from $r$ to $r_0$ bounds $|B(r, z)| \le C r^{a + \sigma} e^{c_\tau|\tau|}$; combining the three real weights $P(t) \in \{1, 1+\cos\tau t, 1+\sin\tau t\}$ yields $|\widehat{H}_\theta(\tau) - \widehat{H}_{\theta'}(\tau)| \le C r^{a+\sigma} e^{c_\tau|\tau|}$ (using Step 2's real-line Fejér bound $e^{-e_{\mathrm{im}}(a)Y} \le r^\sigma$). Balancing $c_\tau T_0 - \sigma\log(1/r) = -(\rho/2) T_0$ at $T_0 = \frac{\sigma}{c_\tau + \rho/2}\log(1/r)$ (note $T_0 \le \frac{3/4}{3/4 - 1/16}\log(1/r) = \frac{12}{11}\log(1/r) < 2\log(1/r)$, matching the hypothesis $|\tau| \le 2\log(1/r)$!) and inverting at $t = 0$ (where $H_\theta(0) = e^{-1} T(r e(\theta) + z e_3)$) yields (11) (losing an arbitrarily small factor $1/M$ to absorb $(1 + T_0)$). For $a \in (4, 6)$, integrating (17) from $r$ to $\lambda r$ ($1 \le \lambda \le 3$) at fixed $z$ gives $|B(\lambda r, z) - \lambda^4 B(r, z)| \le C r^{a+\sigma} e^{c_\tau|\tau|}$, and the same $T_0$ balancing gives (12). $\square$

*(Remark 3.4: Optimal exponent check.)* Notice that as $M \to \infty$, $\beta \to 1^-$, $\kappa \to 4^+$, $\theta_3 \to 1^-$, $c_\tau \to 0^+$, $\rho \to (\pi/2)^-$, so $\frac{Y}{\log(1/r)} \to \frac{1}{4 L(a)}$ and $\nu \to \frac{e_{\mathrm{im}}(a)}{4 L(a)} = \delta_*(a)$! At $a = 0$, $L(0) = 4/3$, $e_{\mathrm{im}}(0) = 4$, giving $\delta_*(0) = 3/4$. At $a \in (2, 6)$, $L(a) = (10-a)/(6-a)$, $e_{\mathrm{im}}(a) = 6-a$, giving $\delta_*(a) = (6-a)^2/(4(10-a))$. Moreover, the Fejér condition $(a+2)Y < \log(1/r)$ holds automatically across the entire interval $a \in [0, 6)$ because $4(10-a) - (a+2)(6-a) = (a-4)^2 + 12 > 0$ identically!

*(Remark 3.5: Two-line standalone $0 < \delta < 1/2$ bound for Theorem 1.)* In `#4785` (11), the factor $e^{\pi|\tau|/2}$ came solely from bounding $|(b/(rs))^{-i\tau}| = e^{\tau \arg s}$ without taking the sign of $\tau$. Using the evenness $c_{+m}(\tau) = c_{-m}(\tau)$ in the Fourier series of $\Psi_\tau$, for every $m > 0$ we evaluate $c_m(\tau)$ by shifting the contour to $y = -Y < 0$ (where $\tau \arg \sin(t - iY) \le 0$ for $\tau > 0$!), and for $m < 0$ we simply use $c_m(\tau) = c_{-m}(\tau)$! This removes $e^{\pi|\tau|/2}$ completely, yielding $|\Psi_\tau(\theta) - \Psi_\tau(\theta')| \le C_\gamma r^\gamma$ for all $0 < \gamma < 1/2$, and balancing $T = \frac{2\gamma}{\rho}\log(1/r)$ directly gives $0 < \delta < 1/2$ (`3.00×` `#4785`).

---

## 4. Proofs of Theorems 1, 2A, 2B, 2C

### 4.1. Proof of Theorem 1
Apply Lemma 3.3(1) with $a = 0$ ($L(0) = 4/3$, $e_{\mathrm{im}}(0) = 4$, $\delta_*(0) = 3/4$). For any target $0 < \delta < 3/4$, choose integer $M$ large enough (certified explicitly in `verify_b3.py` for $\delta \in \{1/2, 5/8, 7/10, 37/50\}$) so that $\nu > \delta$. Every $O(3)$ rotation decomposes into at most three coordinate-plane rotations (plus possibly a reflection), keeping $p_* = \sqrt{r^2 + z^2}$ unchanged, so
$$
|S_\beta(p) - S_\beta(Op)| \le C_{\delta, F}\, |p|^\nu\, X_{1/|p|} \qquad (0 < |p| \le c_0).
$$
Perform spatial Fourier inversion with a smooth cutoff $\zeta(p/P_*)$ at $P_* = R^{-1 + 1/M^2}$ and integration-by-parts order $j = M^3$ on dyadic annuli (with the spanning triple of axial/diagonal normals as in `#4785` §7). The low-frequency error is $O(X_R R^{-3}[R^{-\nu} + (R P_*)^{3+\nu} R^{-3}]) = O(X_R R^{-3 - \delta})$ and the high-frequency error is $O_j(X_R R^{-3} (R P_*)^{3-j}) = O(X_R R^{-3 - \delta})$ since $(3+\nu)(1 - M^{-2}) - 3 \ge \delta$ and $(M^3 - 3)M^{-2} \ge \delta$. The bounded-radius change $\big||x| - |y|\big| \le A_0$ contributes $O(X_R R^{-4})$. This proves (1) for all $\beta < \beta_c$; Fourier inversion of Schwartz $f$ yields (2). Passing $\beta \uparrow \beta_c$ by monotone convergence of finite-box free spin monomial moments (and dominated convergence for fixed $R$) establishes (1) and (2) at $\beta_c$ with identical constants. $\square$

### 4.2. Proof of Theorem 2A (Full 3D pointwise energy, $\gamma \in (2, 8)$)
Take the $O_h$-symmetric 3D Yukawa multiplier
$$
K_R(x) = \frac{e^{-|x|/R}}{|x|}\, G_{\beta_c}(x) \quad (x \ne 0), \qquad K_R(0) = 0.
$$
By the 2D Fourier representation
$$
\frac{e^{-m_0 \sqrt{s^2 + |u|^2}}}{\sqrt{s^2 + |u|^2}} = \frac{1}{2\pi} \int_{\mathbb{R}^2} e^{ik\cdot u}\, \frac{e^{-s\sqrt{|k|^2 + m_0^2}}}{\sqrt{|k|^2 + m_0^2}}\,dk \qquad (s > 0,\, m_0 = 1/R > 0)
$$
and the Schur product theorem, $K_R$ inherits all delayed-RP properties of $G_{\beta_c}$ ($d = 4$ for site mirrors $x\cdot v \ge 2$, axial bond mirrors $x\cdot v \ge 3$). Let $\gamma \in (2, 8)$ and $a = \gamma - 2 \in (0, 6)$. Using $|G_{\beta_c}(x)| \le g(|x|_\infty)$ for $|x|_\infty \ge 4$ (reflection Cauchy–Schwarz across the midplane of a largest coordinate), summing over $\ell^\infty$-shells $m \ge 4$ gives $O(m^{a+1} e^{-m/R} g(m)) = O(B_R^{(\gamma)} / m)$ for $m \le R$ and $O(m^{a+1} e^{-m/R} R^{-\gamma} B_R^{(\gamma)})$ for $m > R$, while $m \le 3$ contributes $O(1) = O(B_R^{(\gamma)})$ since $g(4) > 0$. Hence
$$
M_a = \sum_{x \in \mathbb{Z}^3} |x|^a |K_R(x)| \le C_a \log(2R)\, B_R^{(\gamma)}.
\tag{18}
$$
Normalize $M_a = 1$ and apply Lemma 3.3 to $K_R$:
- **Case $a \in (0, 4)$ ($\gamma \in (2, 6)$, skipping $\gamma = 6$):** Lemma 3.3(1) directly yields $|T(r e(\theta) + z e_3) - T(r e(\theta') + z e_3)| \le C r^{a + \nu}$ for any $\nu < \min(\delta_*(a), 4 - a)$. For any two small 3D momenta of equal norm $p$, reducing each to the first axis via two coordinate-plane rotations (starting with the largest coordinate, so $r \ge p/\sqrt{3}$ and $|z| \le \sqrt{2} r \le 2r$) yields $|T(p) - T(p')| \le C p^{a + \nu}$.
- **Case $a \in (4, 6)$ ($\gamma \in (6, 8)$):** Lemma 3.3(2) yields (12) for any $\nu < \delta_*(a)$ (note $a + \delta_*(a) < 6$ always since $\delta_*(a) < (6-a)/4 < 6-a$). We run the exact 3-plane consistency argument (`#5985` `density.md` §3.3): on the simplex $X + Y' + Z = 1$, $X, Y', Z \ge 0$, set $V_p(X, Y', Z) = T(p\sqrt{X}, p\sqrt{Y'}, p\sqrt{Z})$. For $Z \le 4/5$, setting $r = p\sqrt{1-Z}$, $z = p\sqrt{Z}$, and $\cos(4\theta) = 1 - 8XY'/(1-Z)^2$ gives
  $$
  V_p(X, Y', Z) = A_p(Z) + C_p(Z) X Y' + O(p^{a+\nu}), \qquad C_p(Z) = -\frac{16 b_4(r, z)}{(1-Z)^2}.
  $$
  Symmetry at $Y' = 0$ gives $A_p(Z) = A_p(0) + C_p(0) Z(1-Z) + O(p^{a+\nu})$. Comparing $V_p(X, Y', Z) - A_p(0) - C_p(0)(XY' + Y'Z + ZX) = (C_p(Z) - C_p(0))XY' + O(p^{a+\nu})$ with $X = 1/10$ gives $C_p(Z) = C_p(0) + E_p Z + O(p^{a+\nu})$ with $E_p = 10(C_p(1/10) - C_p(0))$.
  - At $Z = 0$, $C_{2p}(0) = 16 C_p(0) + O(p^{a+\nu})$ by (12) ($\lambda = 2$). Iterating to **smaller** radii $2^{-k} p$ and using $C_q(0) = O(q^a)$ with $a > 4$ gives $C_p(0) = O(p^{a+\nu})$.
  - Comparing $(p, Z=1/4)$ with $(2p, Z=1/16)$ keeps $z = p/2$ fixed while multiplying $r$ by $\lambda = \sqrt{5} \in [1, 3]$, giving $C_{2p}(1/16) = 16 C_p(1/4) + O(p^{a+\nu})$, hence $E_{2p} = 64 E_p + O(p^{a+\nu})$. Iterating to **larger** radii up to a fixed $p_0$ and using $a + \nu < 6$ (so $\sum_k (2^k)^{a+\nu-6} < \infty$) gives $E_p = O(p^{a+\nu})$.
  Since every triple can be permuted so $Z \le 4/5$, $|T(p) - T(p')| \le C p^{a + \nu}$ holds for all small $|p| = |p'|$.
- **Boundary bump at $\gamma \in [35/6, 6]$:** For any $\gamma \in [35/6, 6]$ and $0 < \delta < 1/6$, choose small $\eta > 0$ such that $\gamma' = 6 + \eta$ satisfies $\delta < \delta_*(\gamma' - 2) = (2 - \eta)^2 / (4(6 - \eta)) \to 1/6$. Since $B_R^{(\gamma')} \le R^{\gamma' - \gamma} B_R^{(\gamma)}$, applying Case $a' = 4 + \eta$ gives $R^{-\delta} R^{-\gamma'} B_R^{(\gamma')} \le R^{-\delta} R^{-\gamma} B_R^{(\gamma)}$, proving $\delta_*^{\mathrm{3D}}(\gamma) = 1/6$ on $[35/6, 6]$!

Finally, spatial Fourier inversion on $\mathbb{T}^3$ (subtracting the degree-$(2m-2)$ Taylor polynomial times a smooth cutoff, with $P_* = R^{-1 + 1/M^2}$ and $j = M^3$) yields $|K_R(x) - K_R(y)| \le C M_a R^{-3 - a - \delta'}$ for any $\delta' < \nu$. Undoing the multiplier $t e^{t/R}$ on $c_0 R \le |x|, |y| \le C_0 R$ (with $\big||x| - |y|\big| \le A$ adding an error $O(R^{-1} R^{-\gamma} B_R^{(\gamma)})$), plugging in (18), and absorbing $\log(2R)$ by choosing $\delta' \in (\delta, \nu)$ establishes (3). $\square$

### 4.3. Proof of Theorem 2B (Lower bounds, densities, conditional corollaries)
We collect the self-contained arguments (adapting `#5985` `proof.md` §2 and `density.md` §§1–2):
1. **Uniform second differences & sub-unitarity decay (D3)–(D6):** Let $U \in \{S_{\beta_c}, G_{\beta_c}\}$ and $u_m = U(m e_1)$. Delayed RP gives PSD Gram matrices $(b_x, b_y) = U(x - \vartheta y)$ with symmetric positive shift contraction $T b_x = b_{x+v}$ ($0 \le T \le I$). Moving $j = \lfloor l/16\rfloor$ steps back along $v$ bounds $\|(I - T^k)^2 T^{2j}\| \le C l^{-2}$ ($k = 1, 2$), giving $|\Delta_{kv}^2 U(x)| \le C l^{-2} u_{\lfloor cl\rfloor}$ and hence (using the lattice diagonal identity $\Delta_e^2 U(x) = \frac{1}{2}[\Delta_{e+w}^2 U(x-w) + \Delta_{e-w}^2 U(x+w)] + \Delta_w^2 U(x) - \frac{1}{2}\Delta_{2w}^2 U(x-e)$ when $|x\cdot e| < |x|_\infty/2$)
   $$
   |\Delta_e^2 U(x)| \le C |x|_\infty^{-2} u_{\lfloor c|x|_\infty\rfloor}.
   \tag{19}
   $$
   Averaging $H(t) = M^{-4} \sum_{p,q \in \{1,\dots,M\}^2} U((t, p-q))$ ($M = \lfloor \rho m\rfloor$) at a maximizer $m$ of $j^\delta u_j$ ($j \ge n$) yields $u_m \le C_\delta (n/m)^\delta u_n$ for every $0 < \delta < 1$, and log-convexity of $u_n$ gives $\log(u_n / u_{n+1}) \ge c/n$ for all $n \ge 4$.
2. **Axial energy lower bounds:** Combining `[DCP25]` Theorem 1.3 (at $L(\beta_c) = \infty$, with the positive-operator transverse gradient remark verifying that $\sum_{z,w}\overline{b_z} b_w [S((m,z-w)) - S((m+1,z-w))] \ge 0$ needs only quadratic-form positivity) with the infrared bound $s_j \le C/j$ gives $1 \le C s_n n \sum_{j=0}^{4n}(j+2)s_j$, hence $s_m \ge c m^{-2}$ and $\limsup m^{3/2} s_m > 0$. Applying (6) around the square $|x|_\infty = m$ with $D(x) = \log S(x) - \log S(x-e_1)$ yields $c/m \le 4m\, g(m)/s_{3m}^2$, i.e.
   $$
   g(m) \ge c\, s_{3m}^2 / m^2 \ge c' m^{-6}.
   \tag{20}
   $$
   And if $g(m) = o(m^{-5})$, along arbitrarily large $n$ with $s_n \ge c n^{-3/2}$ we obtain $0 \le \log(s_n/s_{n+1}) = o(1/n)$, forcing $s_{n+1} \ge c(n+1)^{-3/2}$ inductively forever and contradicting $s_n \le C/n$. Thus $\limsup_{m\to\infty} m^5 g(m) > 0$.
3. **Running maximum & density of $\mathcal{E}_{\gamma,\tau}$:** For $\gamma > 6$, feeding $s_j \le C (B_R^{(\gamma)})^{1/2} j^{1-\gamma/2}$ (from (20) and MMS) into `[DCP25]` Theorem 1.3 gives
   $$
   1 \le C R^{2 - \gamma/2} (B_R^{(\gamma)})^{1/2 + 1/(\gamma - 4)} \implies \liminf_{R\to\infty} \frac{\log B_R^{(\gamma)}}{\log R} \ge \frac{(\gamma - 4)^2}{\gamma - 2}.
   $$
   (At $\gamma = 6$, $\sum_{j=1}^{2R}\min(1, B_R^{1/2}j^{-1}) \le C B_R^{1/2}\log(2R)$ gives $B_R^{(6)} \ge c R/\log(2R)$, so $\liminf \log B_R^{(6)}/\log R \ge 1 = (6-4)^2/(6-2)$ as well.) For $\gamma > 5$, $\limsup m^5 g(m) > 0$ gives $\limsup \log B_R^{(\gamma)}/\log R \ge \gamma - 5$. For any fixed $\tau > 0$ and $\theta \in (0, 1)$, splitting the exact records in $[X^\theta, X]$ whenever an intermediate radius exits $\mathcal{E}_{\gamma,\tau}$ costs $\log(g(p)/g(q)) > \tau\theta\log X$ per gap, so there are at most $6/(\tau\theta) = O_{\tau,\theta}(1)$ blocks (by (20)). Within each block $[p, q] \subset \mathcal{E}_{\gamma,\tau}$, sub-unitarity decay gives $\log B_q^{(\gamma)} - \log B_p^{(\gamma)} \le (\gamma - \delta)\log(q/p) + O_\delta(1)$, so $\frac{\log B_{\lfloor X\rfloor}^{(\gamma)}}{\log X} \le \gamma\theta + (\gamma - \delta) D_{\gamma,\tau}(X) + o(1)$. Sending $\theta \downarrow 0$ and $\delta \uparrow 1$ yields (4).
4. **Conditional corollaries:** Under reverse-doubling $\liminf g(mR)/g(R) > m^{-\gamma}$, picking $\gamma' < \gamma$ with $g(mR) \ge m^{-\gamma'} g(R)$ for $R \ge R_0$ yields $k^\gamma g(k) \le C R^\gamma g(R)$ for all $4 \le k \le R$ by monotonicity, hence $B_R^{(\gamma)} \le C R^\gamma g(R)$. Under convergent exponent $\kappa = -\lim \log g(R)/\log R$, we have $2 \le \kappa \le 5$; taking $\gamma = 5 + \eta$ gives $B_R^{(\gamma)} = R^{o(1)} R^\gamma g(R)$ and $\delta_*^{\mathrm{3D}}(5+\eta) \to 9/28$ (and if $\kappa \le 4$, taking $\gamma = 4 + \eta$ gives $\delta_*^{\mathrm{3D}}(4+\eta) \to 1/2$). $\square$

### 4.4. Proof of Theorem 2C (2D $x_3$-damped planar energy, $\gamma \in (3, 9)$)
Define $\widetilde{G}_R(x_\perp) = \sum_{x_3 \in \mathbb{Z}} e^{-|x_3|/R} G_{\beta_c}(x_\perp, x_3)$ and $K_R^{\mathrm{2D}}(x_\perp) = K_0(|x_\perp|/R)\widetilde{G}_R(x_\perp)$ for $x_\perp \ne 0$, $K_R^{\mathrm{2D}}(0) = 0$.
- **Delayed RP on $\mathbb{Z}^2$:** For any 2D axial or diagonal mirror $\vartheta$ and finite test points $x_\perp^{(i)}$ ($x_\perp^{(i)}\cdot v \ge 2$, or $\ge 3$ for axial bond mirrors), applying 3D delayed RP to layers $z \in \{-L,\dots,L\}$ with phases $e^{ikz}$, dividing by $2L+1$, sending $L\to\infty$ (using $G_{\beta_c}(x_\perp, \cdot) \in \ell^1(\mathbb{Z})$ since $|G_{\beta_c}(x_\perp, z)| \le C/(1+z^2)$), and integrating against the nonnegative Cauchy kernel $\frac{1}{\pi}\frac{m_0}{k^2+m_0^2}\,dk$ ($m_0 = 1/R$) via Fubini certifies delayed RP of $\widetilde{G}_R$ on $\mathbb{Z}^2$. Next, the 2D Yukawa identity $K_0(m_0\sqrt{s^2 + u^2}) = \frac{1}{2}\int_{-\infty}^\infty e^{iku}\frac{e^{-s\sqrt{k^2+m_0^2}}}{\sqrt{k^2+m_0^2}}\,dk$ ($s > 0$) and the Schur product theorem certify delayed RP of $K_R^{\mathrm{2D}}$ on $\mathbb{Z}^2$.
- **Moment bound:** For $\gamma \in (3, 9)$ and $a = \gamma - 3 \in (0, 6)$, split the sum $M_a^{\mathrm{2D}} = \sum_{x_\perp \ne 0} |x_\perp|^a |K_R^{\mathrm{2D}}(x_\perp)|$ into:
  - $m = \max(|x_\perp|_\infty, |x_3|) \le 3$: $K_0(|x_\perp|/R) \le C\log(2R)$, giving $O(\log(2R) B_R^{(\gamma)})$.
  - $|x_\perp| \le R$, $|x_3| \le |x_\perp|_\infty = r \ge 4$: $\sum_{r=4}^R (8r) r^a C\log(2R/r)(2r+1) B_R^{(\gamma)} r^{-\gamma} \le C(\log 2R)^2 B_R^{(\gamma)}$ (since $a + 2 - \gamma = -1$).
  - $|x_\perp| \le R$, $r < |x_3| \le R$ (and $r \le 3, |x_3| \ge 4$): summing $r$ first gives $\sum_{m=4}^R C m^{a+2}\log(2R) B_R^{(\gamma)} m^{-\gamma} \le C(\log 2R)^2 B_R^{(\gamma)}$.
  - $|x_\perp| \le R$, $|x_3| > R$: $C R^{a+2} \cdot R \cdot R^{-\gamma} B_R^{(\gamma)} = C B_R^{(\gamma)}$.
  - $|x_\perp| > R$: $K_0(|x_\perp|/R) \le C e^{-|x_\perp|/R}$ and $g(m) \le C R^{-\gamma} B_R^{(\gamma)}$ give $C R^{-\gamma} \cdot R \cdot R^{a+2} B_R^{(\gamma)} = C B_R^{(\gamma)}$.
  Hence $M_a^{\mathrm{2D}} \le C_a (\log 2R)^2 B_R^{(\gamma)}$.
- **2D angular estimate and inversion:** Apply Lemma 3.3 with $z = 0$ identically. For $a \in (0, 4)$ ($\gamma \in (3, 7)$, bumping $\gamma = 7$ to $7 + \eta$), Lemma 3.3(1) directly yields $|T(r e(\theta)) - T(r e(\theta'))| \le C r^{a + \nu}$. For $a \in (4, 6)$ ($\gamma \in (7, 9)$), Lemma 3.3(2) gives $b_4(2r) = 16 b_4(r) + O(r^{a+\nu})$ directly (no 3-plane consistency required!); iterating to **smaller** radii $2^{-k} r$ gives $|b_4(r)| \le 16^k |b_4(2^{-k} r)| + C r^{a+\nu}\sum_{j=0}^{k-1} 2^{(4-a-\nu)j} \le C r^{a+\nu}$ since $a > 4$. Spatial Fourier inversion on $\mathbb{T}^2$ (Jacobian $q\,dq$, low gain $(2+a+\nu)(1-M^{-2}) - (2+a)$, high gain $(M^3 - 2 - a)M^{-2}$) yields $|K_R^{\mathrm{2D}}(x_\perp) - K_R^{\mathrm{2D}}(y_\perp)| \le C M_a^{\mathrm{2D}} R^{-2 - a - \delta'}$. Undoing $1/K_0(|x_\perp|/R)$ on $[c_0, C_0]$ (with $|\widetilde{G}_R(x_\perp)| \le C R^{1-\gamma} B_R^{(\gamma)}$ absorbing the $O(R^{-1})$ radius-difference error) proves (5).
- **Lower bound on $\widetilde{G}_R(R e_1)$:** For $R \ge 4$, every $G_{\beta_c}(R, 0, x_3) \ge 0$ by GKS II. By evenness in $x_3$ and the exact telescoping identity (verified in `verify_b3.py`)
  $$
  g_{\perp}(t) - g_\perp(0) = \frac{t}{2}\Delta^2 g_\perp(0) + \sum_{k=1}^{t-1}(t - k)\Delta^2 g_\perp(k) \qquad (g_\perp(t) = G_{\beta_c}(R, 0, t)),
  $$
  together with (19), $|G_{\beta_c}(R, 0, t) - g(R)| \le C (t^2 / R^2) g(\lfloor cR\rfloor)$. On $\mathcal{E}_{\gamma,\tau}$, $g(\lfloor cR\rfloor) \le c^{-\gamma} R^\tau g(R)$, so $G_{\beta_c}(R, 0, t) \ge \frac{1}{2} g(R)$ for all $|t| \le c_1 R^{1 - \tau/2}$ ($c_1$ small fixed). Summing gives $\widetilde{G}_R(R e_1) \ge c R^{1 - \tau/2} g(R)$, yielding relative error $O((\log 2R)^2 R^{-\delta + 3\tau/2})$. $\square$

---

## 5. Proof of Theorem 3 (Unmollified $\gamma = 9$ delayed-RP examples)

### 5.1. 3D kernel $G_*$
Let $L_4 = \partial_x^4 + \partial_y^4 + \partial_z^4$. Direct differentiation (verified identically over `Fraction` polynomials in `verify_b3.py`) gives
$$
L_4(r^{-1}) = 42\,\frac{x^4 + y^4 + z^4 - 3(x^2y^2 + y^2z^2 + z^2x^2)}{r^9}, \qquad
L_4^2(r^{-1}) = 124740\,\frac{Q_8(x, y, z)}{r^{17}},
$$
with $Q_8 = 1 - 18 e_2 + 65 e_2^2 - 52 e_3$ on $r = 1$. Since $e_3 = x^2y^2z^2 \le \frac{1}{3} e_2^2$ on $x^2+y^2+z^2 = 1$ (by AM–GM / Cauchy–Schwarz: $e_2^2 - 3 e_3 = (x^2y^2 - y^2z^2)^2/2 + \dots \ge 0$),
$$
1 + Q_8 \ge 2 - 18 e_2 + \frac{143}{3} e_2^2 = \frac{143}{3}\left(e_2 - \frac{27}{143}\right)^2 + \frac{43}{143} \ge \frac{43}{143} > 0.
$$
(Global Arb bisection over `182,991` boxes in `certify_arb.py` certifies $\min_{S^2}(1 + Q_8) \ge 0.39185126 > 43/143$.)

To prove delayed RP for any axial or face-diagonal mirror $x\cdot v = 0$ (or axial bond mirror $x\cdot v = 1/2$) on $\{x : x\cdot v \ge 1\}$:
1. For the isotropic term $r^{-9}$, use $r^{-9} = \frac{1}{7!}\int_0^\infty m^7 \frac{e^{-mr}}{r}\,dm$ and the 2D Fourier formula for $e^{-mr}/r$ (Section 4.2), expressing $[|x^{(i)} - \vartheta x^{(j)}|^{-9}]$ as a positive superposition of rank-one PSD matrices.
2. For $Q_8(x/|x|)/|x|^9 = \frac{1}{124740} L_4^2(r^{-1})$, write $x - \vartheta y$ in adapted coordinates $(s, u_1, u_2)$ with $s = d_\perp(x) + d_\perp(y) > 0$ and $u = x_\parallel - y_\parallel \in \mathbb{R}^2$:
   $$
   \frac{1}{\sqrt{s^2 + |u|^2}} = \frac{1}{2\pi} \int_{\mathbb{R}^2} e^{i k\cdot u} \frac{e^{-s|k|}}{|k|}\,dk \qquad (s > 0).
   $$
   Differentiating under the integral sign (justified since $s \ge 2$ on $x\cdot v \ge 1$, giving exponential decay $e^{-s|k|}$!):
   - For an axial mirror ($v = e_1$), $L_4 = \partial_s^4 + \partial_{u_1}^4 + \partial_{u_2}^4$ brings down $P_{4,\mathrm{ax}}(k) = |k|^4 + k_1^4 + k_2^4 \in \mathbb{R}$, so $L_4^2$ brings down $P_{4,\mathrm{ax}}(k)^2 \ge 0$!
   - For a face-diagonal mirror ($v = e_1 + e_2$), $\partial_{x_1} = \frac{1}{\sqrt{2}}(\partial_s + \partial_{u_1})$ and $\partial_{x_2} = \frac{1}{\sqrt{2}}(\partial_s - \partial_{u_1})$, so $L_4 = \frac{1}{2}(\partial_s^4 + 6\partial_s^2\partial_{u_1}^2 + \partial_{u_1}^4) + \partial_{u_2}^4$ brings down $P_{4,\mathrm{diag}}(k) = \frac{1}{2}(|k|^4 - 6|k|^2 k_1^2 + k_1^4) + k_2^4 \in \mathbb{R}$, and $L_4^2$ brings down $P_{4,\mathrm{diag}}(k)^2 \ge 0$!
   Because **only even powers** of $\partial_s$ and $\partial_{u_j}$ appear, $P_{4,v}(k)$ is purely real and its square is strictly nonnegative! Notice $x - \vartheta y$ has $s = d_\perp(x) + d_\perp(y) \ge 2$ (site) or $\ge 1$ (axial bond), so no singularity at $0$ is ever hit and **no mollifier is needed**.
3. Strict positive definiteness on $\mathbb{Z}^3$ follows from $0 < G_*(x) \le 2|x|^{-9}$ ($x \ne 0$) and shell counting $|\{x \in \mathbb{Z}^3 : |x|_\infty = m\}| = 24m^2 + 2 \le 26m^2$:
   $$
   \sum_{x \in \mathbb{Z}^3 \setminus \{0\}} G_*(x) \le 52 \sum_{m=1}^\infty m^{-7} \le 52\left(1 + \int_1^\infty t^{-7}\,dt\right) = \frac{182}{3} < 100 = G_*(0).
   $$
4. Evaluating $Q_8(1, 0, 0) = 1$ and $Q_8(3/5, 4/5, 0) = 23693/78125$ gives, for the family $G_c(x) = (c + Q_8(x/|x|))/|x|^9$, the exact ratio $(1 - 23693/78125)/(c + 1) = 54432/(78125(c + 1))$ for every $k \ge 1$ — equal to `27216/78125` at $c = 1$, `6048/78125` at `#8487`'s $c = 8$, and `108864/265625` at $c = 7/10$ (where $\min_{S^2}(0.7 + Q_8) \ge 0.091851261 > 0$ from the certified Arb enclosure). This ratio depends on the arbitrary additive constant $c$ and is not a sharp ratio. Note that `#8487` Proposition 1.2 already establishes the $\gamma = 9$ barrier using the same $Q_8$ (with constant $8$ and a radius-$1/4$ mollifier).

### 5.2. 2D kernel $H_*$
Direct differentiation in `verify_b3.py` certifies $L_{4,\mathrm{2D}}^2(-\log r_\perp) = 20160\,\operatorname{Re}((x+iy)^8)/r_\perp^{16}$. For $r_\perp^{-8}$, we use $r_\perp^{-8} = \frac{1}{2304}\int_0^\infty m^7 K_0(m r_\perp)\,dm$ (since $\int_0^\infty u^7 K_0(u)\,du = 2^6 \Gamma(4)^2 = 2304$; verified in `certify_arb.py`) and the 2D Yukawa identity. For $L_{4,\mathrm{2D}}^2(-\log r_\perp)$, use $-\log\sqrt{s^2+u^2} = \frac{1}{2}\int_{-\infty}^\infty e^{iku}\frac{e^{-s|k|}}{|k|}\,dk + \text{const}$ (differentiated in $s$ or $u$ so the IR constant drops out: $\partial_s(-\log r_\perp) = -\frac{1}{2}\int e^{iku-s|k|}dk$, and $L_{4,\mathrm{2D}}$ brings down $2k^4$ for axial and $-2k^4$ for diagonal, both squaring to $4k^8 \ge 0$!). Strict PD on $\mathbb{Z}^2$ follows from $\sum_{x_\perp \ne 0} 3|x_\perp|^{-8} \le 24\sum_{m=1}^\infty m^{-7} \le 28 < 50 = H_*(0)$. Evaluating at $(5k, 0)$ and $(3k, 4k)$ gives $\operatorname{Re}((3/5 + 4i/5)^8) = 164833/390625$ and exact ratio $(1 - 164833/390625)/3 = 75264/390625$. $\square$

---

## 6. Verification, prior-work comparison, and open gaps

### 6.1. Three-layer machine verification
All results pass three independent verification layers invoked by `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`:
1. **Zero-float pure-integer/`Fraction` verifier (`src/verify_b3.py`):** AST-audited to contain zero `float`/`complex` literals or operations, zero true-division `/` operators, zero `assert` statements, and imports strictly from `{fractions, itertools, json, sys}`. Checks all 5 suites (undelayed Hankel `det = -46`, Lemma 3.1 exact Lagrange identity and Regime 2/3 bounds for $d \in \{2, 4, 6, 8\}$ + Lemma 3.2 for $m \in \{1, 2, 3\}$ + repaired Lemma 3.3 Step 3 geometry/margin/parameter checks, explicit rational parameter families certifying Theorems 1/2A/2B/2C and Remark 3.5, exact polynomial derivations and parametric $c$-dependence of Theorem 3 in 3D and 2D, and exact $2\times 2\times 2$ Ising checks), plus **18/18 adversarial tamper mutations rejected** (`--tamper`, including `T17`–`T18` reproducing and rejecting the pre-revision Step 3 bugs).
2. **Independent `python-flint` Arb ball-arithmetic verifier (`src/certify_arb.py`):** At `dps = 50` (and temporarily `dps = 100`/`300` for $r^{-8}$ and $\delta_1 = e^{-2M}$ checks), globally certifies Lemma 3.1 Regime 2 ($d \in \{2, 4, 6\}$) and Lemma 3.2 ($m \in \{1, 2, 3\}$) by rigorous adaptive interval bisection, encloses $\min_{S^2}(1 + Q_8) > 43/143$ (and hence $\min_{S^2}(0.7 + Q_8) > 0$), proves strict positive definiteness via certified Cholesky of delayed-RP Gram matrices for $G_*$ (up to $18\times 18$) and $H_*$ (up to $16\times 16$) across axial site, axial bond, and face-diagonal site mirrors, and certifies the 2D Yukawa $K_0$, 1D Cauchy (via contour rotation to $\arg k = \pi/4$), $r^{-9}$, $r^{-8}$ (with rigorous $[0, 10^{-3}]$ tail bound), phase $\phi(t)$ coverage down to $v_0 = \delta_2/2$, `cot(t+iY)`/$w$ one-sided ratios, and $\delta_1 = e^{-2M}$ bounds for $M \in \{16, 64, 256\}$.
3. **Exact 256-bit/`BigInt` C++17 lattice enumerator (`src/verify_enum_3x3x2.cpp`):** Compiled with `-Wall -Wextra -Wpedantic -Werror` and `-fopenmp`, exhaustively enumerates all $2^{18} = 262{,}144$ spin states of $3\times 3\times 2$ and all $2^{16} = 65{,}536$ states of $2\times 2\times 4$ at both subcritical ($\tanh\beta = 1/5$) and supercritical ($\tanh\beta = 1/4$) couplings, verifying GKS II, 4-spin switching (6), Gaussian 4- and 6-spin bounds, and exact `BigInt` Bareiss PSD of axial site, face-diagonal site, and axial bond mirror Gram matrices (including full centered energy across the axial bond mirror on $2\times 2\times 4$, explicitly flagged as unchecked on $3\times 3\times 2$ where $L_z = 2$).

### 6.2. Remaining open gaps for full `PC-90688`
This submission is strictly a **partial result**. The following parts of `PC-90688` remain open (noting accepted `#8487` separately claims stronger `c R^{-5}`, `limsup R^4(\log R)^2 g_\varepsilon(R) > 0`, $\gamma < 9$ pointwise 3D control, and $\nu \in \{1, 2\}$ angle/cone bounds using `[DSS23]`):
1. Unconditionally removing the near-record scale restriction $R \in \mathcal{E}_{\gamma,\tau}$ in Theorems 2A/2C without assuming reverse-doubling or existence of a convergent exponent $\kappa$.
2. Raising full 3D pointwise energy control from $\gamma \in (2, 8)$ to $\gamma \in (2, 9)$ (and proving sharper lower bounds on $g_\sigma$ and $g_\varepsilon$ beyond $g_\varepsilon(m) \ge c m^{-6}$, $\limsup m^5 g_\varepsilon(m) > 0$) under our narrower premise set (`[ADCS15]`, `[DCT16]`, `[DCP25]`).
3. Establishing uniform finite-scale $O(R^{-\delta})$ rotational invariance in $\prod_i g_{\alpha_i}(R)^{1/2}$ normalization for general $n \ge 3$ tuples containing at least one $\varepsilon$ (especially even spin count with $\nu \ge 1$ on unrestricted separated compact sets $K \subset (\mathbb{R}^3)^n$).

---

## References
- **[ADCS15]** M. Aizenman, H. Duminil-Copin, and V. Sidoravicius, *Random currents and continuity of Ising model's spontaneous magnetization*, Commun. Math. Phys. **334**, 719–742 (2015), `arXiv:1311.1937`.
- **[DCT16]** H. Duminil-Copin and V. Tassion, *A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model*, Commun. Math. Phys. **343**, 725–745 (2016), `arXiv:1502.03050`.
- **[DCP25]** H. Duminil-Copin and R. Panis, *New lower bounds for the (near) critical Ising and $\varphi^4$ models' two-point functions*, Commun. Math. Phys. **406**, Art. 56 (2025), `arXiv:2404.05700`.
- **[Aiz82]** M. Aizenman, Commun. Math. Phys. **86**, 1–48 (1982). **[FSS76]** J. Fröhlich, B. Simon, and T. Spencer, Commun. Math. Phys. **50**, 79–95 (1976). **[GHS70]** R. B. Griffiths, C. A. Hurst, and S. Sherman, J. Math. Phys. **11**, 790–795 (1970). **[Gri67]** R. B. Griffiths, J. Math. Phys. **8**, 478–489 (1967). **[Leb74]** J. L. Lebowitz, Commun. Math. Phys. **35**, 87–92 (1974). **[MMS77]** A. Messager and S. Miracle-Solé, J. Stat. Phys. **17**, 245–262 (1977). **[New75]** C. M. Newman, Z. Wahrsch. Verw. Gebiete **33**, 75–93 (1975).
- Prior OpenRSI `PC-90688` / `B3` solutions: `#4785` (H.-M. Yu, Grade B, 2026-12-22), `#5985` (J. Damböck, Grade B, 2026-12-24), and `#8487` (`wwwbxy123`, accepted 2026-12-26, AI-checked; summary compared only, repository not opened). See `literature.md` for full comparison.
