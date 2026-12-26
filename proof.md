# Sharp $O(b^{-1/2})$ Neutral Time Spectrum, Exact Casimir Perimeter Bounds, Charge-Conjugation Dichotomy, and Peter–Weyl Positivity for 4D $SU(3)$ Lattice Yang–Mills

**PC-141 · Block `YM-C5` (*4D $SU(3)$ weak-coupling neutral time spectrum*) · Partial result**

---

## 1. Setting, Conventions, and Honest Scope

Work on even four-dimensional periodic hypercubes $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^4$ ($L \ge 4$ even, $V = L^4$) with unit lattice spacing, defining $SU(3)$ link variables $U_e \in SU(3)$ ($U_{-e} = U_e^*$), normalized Haar measure $dU_e$ on each positive edge, and isotropic Wilson probability measure
$$
d\mu_{b,L}(U) = Z_{b,L}^{-1} \exp\!\left(b \sum_p \operatorname{Re}\operatorname{Tr} U_p\right) \prod_e dU_e, \qquad b > 0 \quad (\beta_W = 3b),
$$
counting each elementary square $p$ once. We write $\|A\| = \|A\|_{\mathrm{HS}} = (\operatorname{Tr} A^* A)^{1/2}$ for the Hilbert–Schmidt norm on $M_3(\mathbb{C})$, $\|A\|_{\mathrm{op}}$ for the operator norm, and $\|X\|_2 = (\mathbb{E}\|X\|_{\mathrm{HS}}^2)^{1/2}$.

Let $\mu$ be **any** direct local weak subsequential limit of $\mu_{b,L}$ as $L \to \infty$ at fixed $b \in (0, \infty)$. By compactness, $\mu$ exists and inherits $\mathbb{Z}^4$-translations, hypercubic symmetries, local gauge invariance, finite-set Gibbs (DLR) resampling, site and bond reflection positivity, and charge conjugation $\mathcal{C}$ (entrywise conjugation $U_e \mapsto \overline{U_e}$). Choosing one coordinate as Euclidean time $t$, the site-reflected physical Hilbert space $\mathcal{H}$ carries a positive, self-adjoint, injective contraction transfer operator $T = e^{-H}$ ($\ker T = 0$, $H = -\log T \ge 0$, proved locally via the deleted link form as in `#4684`/`#6476`) commuting with spatial translations $\tau_x$ ($x \in \mathbb{Z}^3$) and with the unitary self-adjoint involution $\mathcal{C}$. Thus $\mathcal{H} = \mathcal{H}_+ \oplus \mathcal{H}_-$ splits orthogonally into $\mathcal{C}$-even ($\mathcal{H}_+$) and $\mathcal{C}$-odd ($\mathcal{H}_-$) sectors. Write $P_0 = 1_{\{1\}}(T) = 1_{\{0\}}(H)$ for the orthogonal projection onto the **entire** stationary subspace, without assuming $\dim \operatorname{ran} P_0 = 1$.

### Honest Scope Disclaimer

This is a **partial result** for **PC-141 block `YM-C5`**. It does **not** prove a strictly positive lower bound on the lattice mass gap $m_{\mathrm{lat}}(b) = \inf\sigma(H|_{\Omega^\perp}) > 0$ at fixed weak coupling $b$, nor does it construct a pure $\mathcal{C}$-invariant periodic limit with simple vacuum, nor does it establish a continuum limit. Block `YM-C5` remains **open**.

---

## 2. Main Theorems and Quantitative Comparison

### Theorem 1 (Sharpened Sector-Resolved $O(b^{-1/2})$ Neutral Time Spectrum and Finer Coarse Grids)

Let $\mu$ be any direct periodic weak limit of 4D defining $SU(3)$ Wilson theory at fixed $b > 0$. Define the explicit constants
$$
\begin{aligned}
A_{\mathrm{gen},+} &= 2^{68}, & A_{\mathrm{dyad},+} &= 2^{67}, & \eta_+ &= \frac{5\,(3/\sqrt{2} - 3\sqrt{2}\cdot\tfrac{67}{200} - \tfrac{1}{100})^2}{24 \cdot 6500^2 \cdot (2 + 5 \cdot 1199)} > 2^{-44}, \\
A_{\mathrm{gen},-} &= 2^{72}, & A_{\mathrm{dyad},-} &= 2^{71}, & \eta_- &= \frac{5\,(1 - 3\cdot\tfrac{11}{50} - \tfrac{1}{100})^2}{24 \cdot 6500^2 \cdot (2 + 5 \cdot 6664)} > 2^{-48},
\end{aligned}
$$
where the exact rational upper-bound expressions certified in `verify.py` use $\sqrt{2}_{\mathrm{hi}} = \lceil 10^{10}\sqrt{2}\rceil / 10^{10}$. (Here $|\mathcal{N}_+| \le 1199$ and $|\mathcal{N}_-| \le 6664$ are Fubini–Study geodesic packing bounds on $\mathbb{CP}^2$.)

1. **General integer scale $R$ (no dyadic rounding loss).** For each charge sector $\sigma \in \{+,-\}$, every coupling $b \ge b_{*,\mathrm{gen},\sigma} := A_{\mathrm{gen},\sigma}^2$ ($2^{136}$ for $\mathcal{H}_+$, $2^{144}$ for $\mathcal{H}_-$), and every integer $R \in [A_{\mathrm{gen},\sigma}, \lfloor\sqrt{b}\rfloor]$, there exists a continuous, bounded, gauge-invariant time-zero slice function $f_\sigma$ of charge parity $\sigma$ such that for every coarse translation lattice $q_x\mathbb{Z} \times q_y\mathbb{Z} \times q_z\mathbb{Z}$ with
   $$
   q_x \ge 8R, \qquad q_y \ge 3R, \qquad q_z \ge 2R
   $$
   (fundamental cell volume $48R^3$) and every finitely supported complex family $(c_z)_{z \in \mathbb{Z}^3}$,
   $$
   \left\|1_{(0,\, A_{\mathrm{gen},\sigma}/R]}(H) \sum_{z \in \mathbb{Z}^3} c_z [\tau_{(q_x z_1, q_y z_2, q_z z_3)} f_\sigma]\right\|^2 \ge \eta_\sigma \sum_{z \in \mathbb{Z}^3} |c_z|^2.
   $$
   Taking $R = \lfloor\sqrt{b}\rfloor$, the positive-energy band $0 < H \le A_{\mathrm{gen},\sigma}/\lfloor\sqrt{b}\rfloor$ has infinite rank in $\mathcal{H}_\sigma$, and the coarse-momentum spectral measure $\nu_\sigma$ of $1_{(0, A_{\mathrm{gen},\sigma}/R]}(H)[f_\sigma]$ on $\mathbb{T}^3$ dominates $\eta_\sigma \cdot \mathrm{Haar}(\mathbb{T}^3)$.
2. **Dyadic scale $R$ (sharper prefactor and $36R^3$ cell volume).** For each $\sigma \in \{+,-\}$, every $b \ge b_{*,\mathrm{dyad},\sigma} := A_{\mathrm{dyad},\sigma}^2$ ($2^{134}$ for $\mathcal{H}_+$, $2^{142}$ for $\mathcal{H}_-$), and every dyadic $R = 2^k \in [A_{\mathrm{dyad},\sigma}, \sqrt{b}]$, the same inequality holds with $A_{\mathrm{dyad},\sigma}$ and
   $$
   q_x \ge 6R, \qquad q_y \ge 3R, \qquad q_z \ge 2R
   $$
   (fundamental cell volume $36R^3$; isotropic $q \ge 6R$), giving infinite rank on $0 < H \le 2 A_{\mathrm{dyad},\sigma} b^{-1/2}$ in $\mathcal{H}_\sigma$.
3. **Explicit temporal correlator lower envelope.** Under either (1) or (2), for every finite superposition $F = \sum_z c_z \tau_{qz} f_\sigma$ and every integer lag $n \ge 0$,
   $$
   \langle [F], T^n (1 - P_0)[F]\rangle \ge \eta_\sigma e^{-n A_\sigma / R} \sum_{z \in \mathbb{Z}^3} |c_z|^2.
   $$

### Theorem 2 (Sharp All-Coupling Plaquette Defect, Exact Casimir Perimeter Lower Bound, and Two-Sided Rectangular Bounds)

For every direct periodic weak limit $\mu$ and all integers $m, n \ge 1$, put $w_b(m,n) = \frac{1}{3}\mathbb{E}_\mu \operatorname{Re}\operatorname{Tr} U_{m\times n}$ and $D(m,n) = 6(1 - w_b(m,n)) = \mathbb{E}_\mu\|I - U_{m\times n}\|^2$.

1. **Gibbs-variational plaquette defect.**
   $$
   D(1,1) = \mathbb{E}_\mu \|I - U_p\|^2 \le \begin{cases} 21/b, & b \ge 1, \\ 19/b, & b \ge 21, \\ 17/b, & b \ge 10^6. \end{cases}
   $$
2. **Exact Cramér–Rao Casimir perimeter lower bound (all $b > 0$).** For every $b > 0$,
   $$
   |w_b(m,n)| \le \left(1 + \frac{4}{9b}\right)^{-|E_{\mathrm{ind}}|/2} \le \exp\!\left(-\frac{2\,|E_{\mathrm{ind}}|}{9b + 2}\right),
   $$
   where $|E_{\mathrm{ind}}| = 2(m+n) - 4$ for $m, n \ge 2$ and $|E_{\mathrm{ind}}| = \max(m,n) \ge \frac{1}{2}(m+n)$ for all $m, n \ge 1$. In particular, for all $b > 0$,
   $$
   -\log |w_b(m,n)| \ge \frac{m+n}{9b+2} \quad (\forall m,n \ge 1), \qquad -\log |w_b(m,n)| \ge \frac{4(m+n)-8}{9b+2} \quad (\forall m,n \ge 2),
   $$
   matching the exact free-field $SU(3)$ fundamental quadratic Casimir $\frac{C_F}{6b} = \frac{2}{9b}$ as $b \to \infty$ with zero loss! (For $b \ge 1$, $9b+2 \le 11b$, giving $\frac{m+n}{11b}$ for all $m,n \ge 1$ and $\frac{2(m+n)}{11b}$ for all $m,n \ge 2$.)
3. **Perimeter-order defect upper bound.**
   $$
   D(m,n) \le \frac{75{,}000\,(m+n)}{b} \quad (\forall m,n \ge 1,\ b \ge 21), \qquad D(m,n) \le \frac{32{,}000\,(m+n)}{b} \quad (\forall m,n \ge 1,\ b \ge 10^6).
   $$
4. **Two-sided logarithmic bound ($b \ge 10^6$).** For all $m, n \ge 1$ and $b \ge 10^6$, $w_b(m,n) > 0$ and
   $$
   \frac{m+n}{9b+2} \le -\log w_b(m,n) \le 7{,}500\,\frac{m+n}{b} + 2.0 \times 10^8\,\frac{mn}{b^2}.
   $$
   As in `#6476` Section 2.5 and `#7222` Theorem 2(4), this excludes any unrenormalized pure-area scaling limit $\log w_b(\lfloor R/\epsilon\rfloor, \lfloor S/\epsilon\rfloor) \to -dRS$ ($0 < d < \infty$) as $b \to \infty, \epsilon \to 0$ in the direct periodic class with explicit constants.

### Theorem 3 (Charge-Conjugation Dichotomy for Translation-Ergodic Components and Furry Selection Rule)

Let $\mu$ be any direct periodic limit of 4D defining $SU(3)$ Wilson theory at fixed $b \in (0, \infty)$ with $\mathbb{Z}^4$-translation ergodic decomposition $\mu = \int \nu\,d\rho(\nu)$. Writing $Q = 1_{\{1\}}(T) = P_0$, $P_\pm = \frac{1}{2}(1 \pm \mathcal{C})$, and $Q_\pm = Q P_\pm = P_\pm Q$ on $\mathcal{H}(\mu)$, and building on `#7939` (tail equality $\mathcal{T} = \mathcal{I}$ mod $\mu$-null sets, full DLR extremality, directional mixing, and $Q\mathcal{H}(\mu) \cong L^2(\mathcal{I}, \mu)$):

1. **Observable criterion for $\mathcal{C}$-invariance a.e.** The following are equivalent:
   - (a) $\mathcal{C}\nu = \nu$ for $\rho$-almost every translation-ergodic component $\nu$;
   - (b) $Q_- = 0$ on $\mathcal{H}(\mu)$ (i.e., $\ker H \cap \mathcal{H}_-(\mu) = \{0\}$);
   - (c) $\lim_{n\to\infty}\langle [F_-], T^n [F_-]\rangle_{\mathcal{H}(\mu)} = 0$ for every bounded $\mathcal{C}$-odd gauge-invariant local future cylinder $F_-$;
   - (d) Every bounded $\mathcal{I}$-measurable function $w$ satisfies $w \circ \mathcal{C} = w$ $\mu$-a.s.
2. **Spontaneous $\mathcal{C}$-breaking dichotomy.** For $\rho$-almost every component $\nu$:
   - If $\mathcal{C}\nu = \nu$, then $\mathcal{H}(\nu) = \mathcal{H}_+(\nu) \oplus \mathcal{H}_-(\nu)$ splits orthogonally into $T$-invariant charge sectors with $\ker H(\nu) \cap \mathcal{H}_+(\nu) = \mathbb{C}\Omega$ and $\ker H(\nu) \cap \mathcal{H}_-(\nu) = \{0\}$.
   - If $\mathcal{C}\nu \ne \nu$, then $\nu \perp \mathcal{C}\nu$, and the $\mathcal{C}$-symmetrized law $\bar\nu = \frac{1}{2}(\nu + \mathcal{C}\nu)$ is a translation-invariant, $\mathcal{C}$-invariant, site/bond reflection-positive Wilson Gibbs law whose physical Hilbert space satisfies $\dim \ker H(\bar\nu) = 2$, $\ker H(\bar\nu) \cap \mathcal{H}_+(\bar\nu) = \mathbb{C}\Omega$, and $\ker H(\bar\nu) \cap \mathcal{H}_-(\bar\nu) = \mathbb{C}\Omega_-$ ($\|\Omega_-\| = 1$, $\mathcal{C}\Omega_- = -\Omega_-$). In particular, Theorem 1 still applies to $\bar\nu$ because $P_0$ subtracts $\Omega_-$ along with $\Omega$.
3. **$\mathcal{C}$-odd Furry vanishing and note on `arXiv:2509.03513v2`.** In any $\mathcal{C}$-invariant state $\mu$, $\langle \prod_{k=1}^n (\mathcal{F}_{p_k})_+ \prod_{\ell=1}^{2r+1} (\mathcal{F}_{p_\ell})_-\rangle_\mu = 0$ for all $n, r \ge 0$ and arbitrary plaquettes, where $(\mathcal{F}_p)_\pm = \operatorname{Tr} U_p \pm \operatorname{Tr} U_p^*$. By contrast, the first equality in Eq. (FT) of Faria da Veiga–O'Carroll (`arXiv:2509.03513v2`, source line 435), which prints $\langle \prod_{k=1}^{2n+1}(\mathcal{F}_{p_k})_+ \prod_{\ell=1}^r(\mathcal{F}_{p_\ell})_-\rangle = 0$ for arbitrary $r$, contains a typographical error: at $n = 0, r = 0$ and any $b \ge 4$, Theorem 2(1) gives $\langle (\mathcal{F}_p)_+\rangle_\mu = 6 w_b(1,1) \ge 6(1 - \frac{21}{24}) = \frac{3}{4} > 0$.

### Theorem 4 (Exact $SU(3)$ Peter–Weyl Strict Positivity and Stieltjes Effective-Mass Enclosures)

1. **Uniform Peter–Weyl lower bound and finite-volume strict positivity.** For every $b > 0$ and every irreducible $SU(3)$ representation $(p, q) \in \mathbb{Z}_{\ge 0}^2$ (highest weight $p\varpi_1 + q\varpi_2$), the Wilson character coefficient $c_{(p,q)}(b) = \int_{SU(3)} \exp(b\operatorname{Re}\operatorname{Tr} U)\overline{\chi_{(p,q)}(U)}\,dU$ satisfies
   $$
   c_{(p,q)}(b) \ge \frac{(b/2)^{p+q}}{p!\,q!} > 0.
   $$
   Consequently, on every finite even periodic box $\Lambda_L$, the bond crossing operator $K_{\mathrm{all}}$ acts diagonally on Peter–Weyl modes with strictly positive eigenvalues $\prod_\ell c_{\lambda_\ell}(b)/d_{\lambda_\ell} > 0$, so the gauge-invariant transfer operator $T_{b,L} = v K_{\mathrm{all}} v$ is compact, self-adjoint, strictly positive ($\ker T_{b,L} = \{0\}$), and positivity improving (hence has a simple, strictly positive, $\mathcal{C}$-even top eigenstate). On a single plaquette, exact character multiplication gives $\mathbb{E}_{1p}[(\operatorname{Re}\operatorname{Tr} U)^2] + \mathbb{E}_{1p}[(\operatorname{Im}\operatorname{Tr} U)^2] = 1 + c_{(1,1)}(b)/c_{(0,0)}(b)$.
2. **Stieltjes moment-ratio monotonicity and sector gap ceiling.** For any nonzero vector $v \in \mathcal{H}_\sigma \cap \operatorname{ran}(1 - P_0)$ in infinite volume ($\ker T = \{0\}$), put $c_n(v) = \langle v, T^n v\rangle > 0$. By Cauchy–Schwarz, $r_n(v) := c_{n+1}(v)/c_n(v) \in (0, 1]$ is monotonically nondecreasing in $n$ and converges to $e^{-\inf\operatorname{supp}\mu_v}$, so the effective mass $m_{\mathrm{eff}}(n) = -\log r_n(v)$ is monotonically nonincreasing. In particular, for the trial superpositions $F_\sigma$ of Theorem 1 (and in any $\mathcal{C}$-invariant component with simple vacuum), the sector gap satisfies $m_\sigma(b) \le A_{\mathrm{gen},\sigma}/\lfloor\sqrt{b}\rfloor$ (so the optimal one-step ratio $\rho_\sigma$ of `#6476` Section 5.4 satisfies $\rho_\sigma \ge \exp(-A_{\mathrm{gen},\sigma}/\lfloor\sqrt{b}\rfloor)$), and for all $n \ge 1$,
   $$
   m_{\mathrm{eff},F_\sigma}(n) \le \frac{A_\sigma}{R} + \frac{1}{n}\log\frac{\|(1 - P_0)[F_\sigma]\|^2}{\eta_\sigma \sum_z |c_z|^2}.
   $$

### Quantitative Comparison vs. Accepted `YM-C5` Submissions

| Metric | `#4684` (Yu) | `#6476` (Titov) | `#7222` (Sun) | **This work** | **Gain vs. `#7222`** |
|---|---|---|---|---|---|
| $C_{\mathrm{plaq}}$ ($b \ge 1$ / $b \ge 21$ / $b \ge 10^6$) | — | unspec. | `55` | **`21` / `19` / `17`** | **`2.62×`–`3.24×`** |
| Perimeter lower bound ($m,n\ge 1$) | — | unspec. | `1/(800b)` ($b\ge 1$) | **`1/(9b+2)` ($\forall b > 0$)** | **`72.7×`–`88.9×`** |
| Perimeter lower bound ($m,n\ge 2$) | — | unspec. | `(2(m+n)-4)/(400b)` | **`(4(m+n)-8)/(9b+2)` ($\forall b > 0$)** | **`72.7×`–`88.9×`** |
| $C_{\mathrm{rect}}$ ($b \ge 21$ / $b \ge 10^6$) | — | unspec. | `350,000` | **`75,000` / `32,000`** | **`4.67×` / `10.94×`** |
| Upper log constants $(C_1, C_2)$ | — | unspec. | `(82,000, 6.2e10)` | **`(7,500, 2.0e8)`** | **`10.9×` / `310×`** |
| $C_D$ / $C_J$ | — | unspec. | `26,640` / `6.13e11` | **`6,276` / `101,962`** | **`4.24×` / `6.01e6×`** |
| $\delta$ | — | unspec. | `1 / 46,983,180` | **`1 / 6,500`** | **`7,228×`** |
| $\mathbb{CP}^2$ net ($M_+$, $M_-$) | — | unspec. | `691,299` | **`1,199` / `6,664`** | **`577×` / `104×`** |
| Spectral weight $(\eta_+, \eta_-)$ | `31/32` joint | unspec. | `> 2^{-78}` | **`> 2^{-44}` / `> 2^{-48}`** | **`> 2^{34}×` / `> 2^{30}×`** |
| Cutoff $A_{\mathrm{gen}}$ ($+$ / $-$) | `2^{125} b^{-1/3}` | unspec. | `2^{116}` | **`2^{68}` / `2^{72}`** | **`2^{48}×` / `2^{44}×`** |
| Cutoff $A_{\mathrm{dyad}}$ ($+$ / $-$) | — | unspec. | `2^{113}` | **`2^{67}` / `2^{71}`** | **`2^{46}×` / `2^{42}×`** |
| Onset $b_{*,\mathrm{gen}}$ ($+$ / $-$) | `2^{375}` | unspec. | `2^{232}` | **`2^{136}` / `2^{144}`** | **`2^{96}×` / `2^{88}×`** |
| Onset $b_{*,\mathrm{dyad}}$ ($+$ / $-$) | — | unspec. | `2^{226}` | **`2^{134}` / `2^{142}`** | **`2^{92}×` / `2^{84}×`** |
| Dyadic / general grid (cell vol) | `16R` | `16R` (`4096R^3`) | `(7,6,3)R` / `(9,6,3)R` (`126`/`162R^3`) | **`(6,3,2)R` / `(8,3,2)R` (`36`/`48R^3`)** | **`3.50×` / `3.38×`** (`114×` vs `#6476`) |
| $\mathcal{C}$-dichotomy & Furry audit | — | — | — | **Theorem 3** (completes `#7939` caveat) | **New** |
| Exact $SU(3)$ Peter–Weyl & Stieltjes | — | — | — | **Theorem 4** | **New** |

---

## 3. Proofs

### 3.1. Proof of Theorem 2(1): Gibbs-Variational Plaquette Defect

On $\Lambda_L$ ($L \ge 4$ even, $V = L^4$), put $Z(b) = \int \exp(-\frac{b}{2}\sum_p \|I - U_p\|^2)\prod_e dU_e$ and $I_G(s) = \int_{SU(3)} \exp(-\frac{s}{2}\|I - U\|^2)\,dU$. For any $\lambda \in (0, 1)$, Jensen's inequality gives
$$
3(1-\lambda)b\,\mathbb{E}_{b,L}\|I - U_p\|^2 \le \frac{\log Z(\lambda b) - \log Z(b)}{V}.
$$
Fix the ordered coordinate spanning tree $T$ ($V - 1$ edges), gauge-fixing $U_e = I$ on $T$ and leaving $3V + 1$ non-tree links.

**Lower bound on $Z(b)$ via single-link Gibbs trial.** Let $q(U) = I_G(6b)^{-(3V+1)} \prod_{e\notin T} \exp(-3b\|I - U_e\|^2)\,dU_e$. By Jensen's inequality,
$$
\log Z(b) \ge (3V+1)\log I_G(6b) + 3b\sum_{e\notin T}\mathbb{E}_q\|I-U_e\|^2 - \frac{b}{2}\sum_p \mathbb{E}_q\|I-U_p\|^2.
$$
By conjugation and inversion invariance of $q$ and Schur's lemma, $\mathbb{E}_q[U_e] = \alpha I_3$ with real $\alpha = \frac{1}{3}\mathbb{E}_q[\operatorname{Re}\operatorname{Tr} U_e]$. Since $\|I - U\|^2 = 6 - 2\operatorname{Re}\operatorname{Tr} U$, averaging over the center $Z_3 = \{1, \omega, \omega^2\}$ ($\omega = e^{2\pi i/3}$) gives $x_k = \operatorname{Re}\operatorname{Tr}(\omega^k U)$ with $\sum_{k=0}^2 x_k = 0$; by Chebyshev's sum inequality, $\frac{1}{3}\sum_{k=0}^2 x_k e^{6b x_k} \ge 0$ pointwise, so $\alpha \in [0, 1]$. For any plaquette $p$ containing $k_p$ distinct non-tree edges, independence yields $\mathbb{E}_q[U_p] = \alpha^{k_p} I_3$, hence $\mathbb{E}_q\|I - U_p\|^2 = 6(1 - \alpha^{k_p}) \le 6k_p(1 - \alpha) = k_p\mathbb{E}_q\|I-U_e\|^2$. Since each edge in $\Lambda_L$ lies in exactly $6$ plaquettes, $\sum_p k_p = 6(3V+1)$, so the $+3b$ and $-\frac{b}{2}$ terms cancel identically, yielding
$$
\frac{1}{V}\log Z(b) \ge \frac{3V+1}{V}\log I_G(6b).
$$

**Upper bound on $Z(\lambda b)$ and Weyl estimates.** As in `#6476` Section 1 and `#7222` Section 3.2, pairing each of the $3V + 1 - 4L^3$ interior non-tree edges with its unique ordered-tree plaquette and integrating in decreasing coordinate sum yields $Z(\lambda b) \le I_G(\lambda b)^{3V+1-4L^3}$. Letting $L \to \infty$ gives
$$
\mathbb{E}_\mu\|I - U_p\|^2 \le \frac{1}{(1-\lambda)b}\log\frac{I_G(\lambda b)}{I_G(6b)}.
$$
In Weyl coordinates $(\theta_1, \theta_2, \theta_3) \in (-\pi, \pi]^3$ ($\theta_1 + \theta_2 + \theta_3 \in \{0, \pm 2\pi\}$), set $u = \theta_1 + \theta_2/2$, $v = \frac{\sqrt{3}}{2}\theta_2$, polar $(u,v) = (t\cos\phi, t\sin\phi)$ so $d\theta_1 d\theta_2 = \frac{2}{\sqrt{3}}\,t\,dt\,d\phi$, $\sum \theta_j^2 = 2t^2$, and $\prod_{j<k}(\theta_j-\theta_k)^2 = 4t^6\cos^2(3\phi)$.
- For $I_G(6b)$: restrict to $t \le r/\sqrt{6b}$ (inside $(-\pi, \pi]^3$ since $|\theta_j| \le \sqrt{2}t$). Using $\|I-U\|^2 \le 2t^2$, $\max_{j<k}|\theta_j-\theta_k|/2 \le t$, and $\sin x / x \ge 1 - x^2/6$, we obtain
  $$
  I_G(6b)\,b^4 \ge \frac{(1 - r^2/(36 b_{\min}))^6}{\sqrt{3}\pi \cdot 6^4}\left(1 - e^{-r^2}\Big(1 + r^2 + \frac{r^4}{2} + \frac{r^6}{6}\Big)\right).
  $$
- For $I_G(\lambda b)$: partition $(-\pi, \pi]^2$ into $\Omega_0 = \{\theta_1 + \theta_2 + \theta_3 = 0\}$ and $\Omega_\pm = \{\theta_1 + \theta_2 + \theta_3 = \pm 2\pi\}$. On $\Omega_\pm$, all angles share the same sign; assuming $0 < \theta_3 \le \theta_2 \le \theta_1 \le \pi$ gives $\theta_3 \le 2\pi/3$ and $\sum\cos\theta_j \le -2\cos^2(\theta_3/2) + 2\cos^2(\theta_3/2) - 1 = -1$, so $\|I-U\|^2 \ge 8$. On $\Omega_0$ with $\max_j|\theta_j| > \theta_0 \in (0, 2\pi/3]$, assume $\theta_1 \in (\theta_0, \pi]$; then $\sum\cos\theta_j \le \cos\theta_1 + 2\cos(\theta_1/2) = 2\cos^2(\theta_1/2) + 2\cos(\theta_1/2) - 1 < 2c_0^2 + 2c_0 - 1$ ($c_0 = \cos(\theta_0/2)$), so $\|I-U\|^2 > 4(1-c_0)(2+c_0) =: d_0(\theta_0) < 8$. Thus the complement of $\Omega_0 \cap \{|\theta_j| \le \theta_0\}$ contributes at most $\exp(-d_0(\theta_0)\lambda b/2)$, whose product with $b^4$ attains its maximum on $[b_{\min}, \infty)$ at $\max(b_{\min}, 8/(d_0(\theta_0)\lambda))$. On $\Omega_0 \cap \{|\theta_j| \le \theta_0\}$, putting $\kappa = \inf_{0<x\le\theta_0/2}\sin x/x$ gives $\|I-U\|^2 \ge 2\kappa^2 t^2$, contributing at most $(\sqrt{3}\pi(\lambda\kappa^2)^4 b^4)^{-1}$.

Exact zero-float `fractions.Fraction` evaluation in Check 1 of `verify.py` certifies:
- $b \ge 1$ ($\lambda = 1/5$, $\theta_0 = 3\pi/5$, $r = 11/5$): $C_{\mathrm{plaq}} = 21$;
- $b \ge 21$ ($\lambda = 13/50$, $\theta_0 = \pi/2$, $r = 5/2$): $C_{\mathrm{plaq}} = 19$;
- $b \ge 10^6$ ($\lambda = 1/4$, $\theta_0 = \pi/50$, $r = 7/2$): $C_{\mathrm{plaq}} = 17$. $\square$

### 3.2. Proof of Theorem 2(2): Exact Cramér–Rao Casimir Perimeter Lower Bound

Select the plaquette-disjoint perimeter edge subset $E_{\mathrm{ind}}$ of the $m \times n$ rectangle: for $m, n \ge 2$, take all $2m$ horizontal edges and the $2n - 4$ non-corner vertical edges ($|E_{\mathrm{ind}}| = 2(m+n) - 4 \ge m + n$); for $\min(m, n) = 1$, take one long side ($|E_{\mathrm{ind}}| = \max(m, n) \ge \frac{1}{2}(m+n)$). Conditioned on all links outside $E_{\mathrm{ind}}$, the links $U_e$ ($e \in E_{\mathrm{ind}}$) are mutually independent with single-link density $d\nu(U) \propto \exp(\Phi(U))\,dU$, $\Phi(U) = b\operatorname{Re}\operatorname{Tr}(U A)$, where $A$ is a sum of $6$ unitaries ($\|A\|_{\mathrm{op}} \le 6$).

Let $M = \mathbb{E}_\nu[U]$ and $m = \|M\|_{\mathrm{op}} \in [0, 1]$, and choose unit singular vectors $v, w_1 \in \mathbb{C}^3$ with $M v = m w_1$. Complete $w_1$ to an orthonormal basis $\{w_1, w_2, w_3\}$ of $\mathbb{C}^3$, and define five real centered observables:
$$
Y_1 = \operatorname{Im}(w_1^* U v), \quad Y_2 = \operatorname{Re}(w_2^* U v), \quad Y_3 = \operatorname{Im}(w_2^* U v), \quad Y_4 = \operatorname{Re}(w_3^* U v), \quad Y_5 = \operatorname{Im}(w_3^* U v).
$$
Since $w_1^* M v = m \in \mathbb{R}_{\ge 0}$ and $w_2^* M v = w_3^* M v = 0$, we have $\mathbb{E}_\nu[Y_k] = 0$ for all $k = 1, \dots, 5$. By unitarity of $U$,
$$
1 - m^2 = \operatorname{Var}_\nu(\operatorname{Re} w_1^* U v) + \sum_{k=1}^5 \mathbb{E}_\nu[Y_k^2] \ge \sum_{k=1}^5 \operatorname{Var}_\nu(Y_k).
$$
For any traceless Hermitian $B$ with $\operatorname{Tr}(B^2) = 1$, write $\partial_B f(U) = \frac{d}{ds}\big|_{s=0} f(e^{isB} U)$. Left-Haar invariance gives $\mathbb{E}_\nu[\partial_B Y_k] = -\operatorname{Cov}_\nu(Y_k, \partial_B \Phi)$ and
$$
\mathbb{E}_\nu[(\partial_B \Phi)^2] = -\mathbb{E}_\nu[\partial_B^2 \Phi] = b\,\mathbb{E}_\nu[\operatorname{Re}\operatorname{Tr}(B^2 U A)] \le b\,\operatorname{Tr}(B^2)\,\|A\|_{\mathrm{op}} \le 6b,
$$
so Cauchy–Schwarz yields $\operatorname{Var}_\nu(Y_k) \ge (\mathbb{E}_\nu[\partial_B Y_k])^2 / (6b)$. Choosing the five normalized traceless Hermitian generators
$$
\begin{aligned}
B^{(1)} &= \sqrt{\tfrac{3}{2}}\big(w_1 w_1^* - \tfrac{1}{3} I\big), &
B^{(2)} &= \tfrac{i}{\sqrt{2}}(w_1 w_2^* - w_2 w_1^*), &
B^{(3)} &= \tfrac{1}{\sqrt{2}}(w_1 w_2^* + w_2 w_1^*), \\
&& B^{(4)} &= \tfrac{i}{\sqrt{2}}(w_1 w_3^* - w_3 w_1^*), &
B^{(5)} &= \tfrac{1}{\sqrt{2}}(w_1 w_3^* + w_3 w_1^*),
\end{aligned}
$$
we compute directly $\mathbb{E}_\nu[\partial_{B^{(1)}} Y_1] = \sqrt{2/3}\,m$ and $\mathbb{E}_\nu[\partial_{B^{(k)}} Y_k] = m/\sqrt{2}$ for $k = 2, 3, 4, 5$. Summing gives
$$
1 - m^2 \ge \left(\frac{2/3}{6} + 4\cdot\frac{1/2}{6}\right)\frac{m^2}{b} = \frac{4 m^2}{9 b} \implies m \le \left(1 + \frac{4}{9b}\right)^{-1/2}.
$$
Using $\log(1 + x) \ge \frac{2x}{2 + x}$ for all $x \ge 0$ (derivative difference $\frac{x^2}{(1+x)(2+x)^2} \ge 0$) gives $m \le \exp(-\frac{2}{9b+2})$ for every $b > 0$. Since $\|M^*\|_{\mathrm{op}} = \|M\|_{\mathrm{op}}$, taking conditional expectations sequentially along the loop word yields $|w_b(m,n)| \le \exp(-2|E_{\mathrm{ind}}|/(9b+2))$ (verified algebraically in Check 2 of `verify.py`). $\square$

### 3.3. Proof of Theorem 2(3)–(4): $C^1$ Contraction $p_{1/2}$, Sharp Fan Sorting, and Two-Scale Bounds

**$C^1$ singular-value contraction $p_{1/2}$ ($b \ge 10^6$).** Define $f_{1/2} \in C^1([0, \infty))$ by $f_{1/2}(t) = \frac{4}{3}t$ on $[0, \frac{1}{2}]$, $1 - \frac{4}{3}(1-t)^2$ on $(\frac{1}{2}, 1)$, and $1$ on $[1, \infty)$, with odd extension $\tilde f(s) = \operatorname{sgn}(s) f_{1/2}(|s|) \in C^1(\mathbb{R})$ satisfying $|\tilde f'(s)| \le 4/3$ everywhere. On $M_3(\mathbb{C})$ with SVD $A = U\Sigma V^*$, set $p_{1/2}(A) = U f_{1/2}(\Sigma) V^*$. It is bi-unitarily equivariant, commutes with adjoint and conjugation (preserving $\mathcal{C}$ parity), fixes $SU(3)$, maps into $\{\|M\|_{\mathrm{op}} \le 1\}$, and satisfies $\|p_{1/2}(A_1) - p_{1/2}(A_2)\|_{\mathrm{HS}} \le \frac{4}{3}\|A_1 - A_2\|_{\mathrm{HS}}$ (applying $|\tilde f(\lambda_i) - \tilde f(\mu_j)| \le \frac{4}{3}|\lambda_i - \mu_j|$ to the Hermitian dilation $\begin{pmatrix} 0 & A \\ A^* & 0\end{pmatrix}$).

Writing $p_{1/2}(A) = A h(A^* A)$ with $h(s) = f_{1/2}(\sqrt{s})/\sqrt{s}$ and $R(t) = h(1+t) - (1 - t/2)$, Check 3 of `verify.py` certifies $-\frac{1}{6}t^2 \le R(t) \le \frac{3}{8}t^2$ for **all** $t \ge -1$ via exact Bernstein subdivision on $u = \sqrt{1+t} \in [0, \frac{1}{2}]$ and $[\frac{1}{2}, 1]$, plus the exact factorization $3u(u+1)^2 - 4(u+2) = (u-1)(3u^2 + 9u + 8) \ge 0$ on $[1, \infty)$. For $A = I_3 + \varepsilon Z$ ($\varepsilon = b^{-1/2}$, $Z = H + K$ with $18$ i.i.d. $\mathcal{N}(0, 1)$ real entries), $\mathbb{E}\|Z\|^2 = 18$, $\mathbb{E}\|H\|^2 = 9$, $\mathbb{E}\|Z\|^4 = 360$, and $\mathbb{E}\|Z\|^6 = 7920$. Expanding $T = 2\varepsilon H + \varepsilon^2 Z^* Z$ gives
$$
0 \le 1 - \alpha_3 = 6\varepsilon^2 - \frac{1}{3}\mathbb{E}\operatorname{Tr} R(T) - \frac{1}{3}\mathbb{E}\operatorname{Re}\operatorname{Tr}(\varepsilon Z R(T)) \le \left(6 + 2 + 20\varepsilon^2 + 81\varepsilon + \frac{1689}{4}\varepsilon^3\right)\varepsilon^2 < \frac{9}{b}
$$
for all $b \ge 10^6$. Hence $C_{\alpha,3} = 9$, $C_{\mathrm{fmean}} = 9\sqrt{3}$, and $C_{\mathrm{gp},3}^{\mathrm{mat}} = 18 \cdot (4/3)^2 = 32$. For the extended regime $b \ge 21$, we retain the rational retraction $p_{\mathrm{rat}}(A) = 2A(I + A^*A)^{-1}$ ($C_\alpha = 21$, $C_{\mathrm{fmean}} = 36$, $C_{\mathrm{gp}}^{\mathrm{mat}} = 72$).

**Sharp half-fan sorting ($c_{\mathrm{sort}} = 25/4$).** In stage $k \in \{1, 2, 4, \dots, s/2\}$ of the dyadic width-$s$ fan (`#6476` Section 2.2), the path word has the form $(x_1, y_k, x_2, z_k, x_3)$ with $x_1 = i \bmod k$, $x_2 = k + (j\bmod k) - (i\bmod k)$, $x_3 = k - (j\bmod k) \le k$, $x_1 + x_2 + x_3 = 2k$, and $y_k, z_k \in \{0, k\}$. Moving $z_k$ right past $x_3$ costs $\le k\sqrt{C_{\mathrm{plaq}}/b}$; moving $y_k$ right past $(x_2 x_3)$ costs $\le \sqrt{2}\,k\sqrt{C_{\mathrm{plaq}}/b}$; merging $(X_{<k}, Y_{<k}, Z_{<k})$ (lengths $2(k-1), \le k-1, \le k-1$) with $(X_k, Y_k, Z_k)$ moves $X_k$ past $Z_{<k}$ and $Y_{<k}$ (each $\le \sqrt{2}\,k$) and $Y_k$ past $Z_{<k}$ ($\le k$). Summing $(2 + 3\sqrt{2})k < \frac{25}{4}k$ over $k = 1, 2, \dots, s/2$ gives half-fan sorting cost $\le \frac{25}{4} s\sqrt{C_{\mathrm{plaq}}/b}$ ($5.6\times$ sharper than `#7222`'s $35$).

**Two-scale recursion with high-$m$ split ($K_{\mathrm{split}} = 2000$).**
- **Stage 1:** $m \ge 4$, $s = 2^{\lfloor\log_2(m/4)\rfloor} \in (m/8, m/4]$, $\sum p_e^2 \le 10 + m/s^2 \le 26$. Sorting both halves plus swapping $X_{\mathrm{mid}}$ past $Z_L', Y_L'$ gives $c_{fU1} = (\frac{25}{8} + 1)\sqrt{C_{\mathrm{plaq}}} + 2C_{\mathrm{fmean}}/\sqrt{b_{\min}}$. Exact rational Young splits in Check 4 yield $D(m, n) \le (7900 m^2 + 1020 n)/b$ ($b \ge 10^6$) and $\le (24000 m^2 + 2410 n)/b$ ($b \ge 21$).
- **Stage 2:** Assume $m \ge n$. For $m > b/2000$, $D(m,n) \le 12 \le 24000 m/b$ trivially. For $m < 144$, $D(m,n) \le 143 C_{\mathrm{plaq}} n/b$. For $144 \le m \le b/2000$, pick $s = 2^{\lfloor\log_2(\sqrt{m}/6)\rfloor} \in (\sqrt{m}/12, \sqrt{m}/6]$ ($\sum p_e^2 \le 154$, $m > 2l_s$). Sliding $X_{\mathrm{mid}}$ across two rectangles of short side $< s$ and bounding the mean bias $2C_{\mathrm{fmean}} m/b \le (2C_{\mathrm{fmean}}/\sqrt{2000})\sqrt{m/b}$ yields, with Young parameter $\lambda_2 = 1/5$, $D(m,n) \le 32{,}000(m+n)/b$ ($b \ge 10^6$) and $\le 75{,}000(m+n)/b$ ($b \ge 21$).
- **Long-loop extension ($b \ge 10^6$):** Put $q = \lfloor b / 25{,}000\rfloor \ge 40$, so $1/q \le 41\cdot 25{,}000/(40b) = 25{,}625/b$. For $m_0, n_0 \le q$, $1 - w_b(m_0, n_0) \le 32{,}000\cdot 2q/(6b) \le 32/75 < 1/2$, so $-\log w_b(m_0, n_0) \le \frac{7}{5}(1 - w_b(m_0, n_0)) < 7500(m_0 + n_0)/b$. Applying the moment-sequence inequality $w_b(m', n) \ge w_b(m, n)^{m'/m}$ twice from $(\min(m,q), \min(n,q))$ yields $7500\frac{m+n}{b} + 2.0 \times 10^8\frac{mn}{b^2}$. $\square$

### 3.4. Proof of Theorem 1: AM–GM Thin Time Slab, Traceless Observables, and $\mathbb{CP}^2$ Packing

Fix $b \ge b_{*,\sigma}$ ($\gg 10^6$, so $C_{\mathrm{plaq}} = 17$, $C_\alpha = 9$, $C_{\mathrm{rect}} = 32{,}000$ apply) and any integer $R \in [A_\sigma, \lfloor\sqrt{b}\rfloor]$. Set $s = 2^{\lceil\log_2 R\rceil} \in [R, 2R)$, $l_s = 2(s-1)$, $r_w = \lceil R/16\rceil$, $\kappa_t = 21{,}000$, and $r_t = \lceil R/\kappa_t\rceil$.

**Geometry ($m = 2$ active layers, $L_x = 3R$, $L_y = R + r_w$).** Set $u_{yz}(q) = (1 - \operatorname{dist}(q, [0, R-1])/r_w)_+$, $u_t(t) = (1 - |t|/r_t)_+$, and $w(y, z, t) = u_{yz}(y) u_{yz}(z) u_t(t)$. Let $S$ be the set of positive $x$-links with $x \in [l_s + 2 + R, l_s + 2 + 3R)$ ($2R$ layers) and $w(y, z, t) > 0$. Note $u_t(0) = 1$, so $w(i, j, 0) = 1$ for all $0 \le i, j < R$. At $t = 0$, take the width-$s$ fan connector $P_{ij}$ from $(0,0,0)$ to $(l_s, i, j)$ followed by $2+i$ positive $x$-steps, and let $W_{ij}$ be the $L_x \times L_y$ rectangle in the $(x, y)$-plane based at $(l_s + 2 + i, i, j)$. Every $W_{ij}$ traverses **exact** $2R$ active links of $S$ on its bottom side and clears all boundary plaquettes of $S$ on its top side ($L_y = R + r_w > R - 1 + r_w$). All rectangles and connectors are pairwise edge-disjoint (checked combinatorially for $R \in \{16, 17, 18, 24, 32\}$ in Check 8). Moreover, the spatial projection $U_0 = \operatorname{supp}(f_0) \cup S_0 \cup \partial_{\mathrm{plaq}} S_0$ sits in $[0, l_s + 4R + 1] \times [-r_w, 2R - 1 + r_w] \times [-r_w, R - 1 + r_w]$, so translates by $q_x\mathbb{Z} \times q_y\mathbb{Z} \times q_z\mathbb{Z}$ are pairwise **vertex-disjoint** whenever $(q_x, q_y, q_z) \ge (6R, 3R, 2R)$ (dyadic) or $(8R, 3R, 2R)$ (general).

**Local tree interpolation ($S_{\mathrm{box}} = 2s$) and AM–GM action bound ($C_J = 101{,}962$).** Work in the 4D ordered tree gauge anchored at $(0, -r_w, -r_w, -r_t)$ with axis order $(x, y, z, t)$ (disjoint from $S$ since $w = 0$ on the tree). For each $x$-layer of $S$, the support $[-r_w, R - 1 + r_w]^2 \times [-r_t, r_t]$ fits inside the 3D dyadic cube $[-r_w, -r_w + 2s]^2 \times [-r_t, -r_t + 2s]$ of side $2s$. Notice that for every traceless Hermitian $3 \times 3$ matrix $H$ with eigenvalues $h_1 + h_2 + h_3 = 0$, Cauchy–Schwarz gives $h_k^2 \le 2(\|H\|^2 - h_k^2)$, so
$$
\|H\|_{\mathrm{op}} \le \sqrt{\tfrac{2}{3}}\,\|H\|_{\mathrm{HS}}.
$$
Using this in the parallel-transport bisection of `#6476` Section 3.2 yields $D_r \le C_D \sqrt{r/b}$ with $C_D = 6{,}276$ (Check 6).

Set $F_v = w(v) B_v$, $a = 2R\sqrt{b}$, and $U_v(h) = \exp(ih F_v / a) U_v$ on $S$. As in `#6476` Section 3.3, for each affected $(x, \mu)$-plaquette ($\mu \in \{y, z, t\}$), $|A_p''(h)| \le b \|L X\|\|L Y\|$ with $\|LY\| \le a^{-1}(|w_v - w_{v'}|\|B_v\| + w_{v'}\|B_v - \operatorname{Ad}_V B_{v'}\|)$ and $\|LX\| \le \|LY\| + 2a^{-1}w_{v'}\|I - U_p\|\|B_{v'}\|_{\mathrm{op}}$. Crucially, the temporal-gradient cost scales as $\sum_t (u_t(t+1) - u_t(t))^2 = 2/r_t = O(\kappa_t/R)$, whereas the non-Abelian commutator and plaquette costs scale as $\sum_t u_t(t)^2 = O(r_t/R) = O(1/\kappa_t)$ (for $R \le \sqrt{b}$). Expanding $\sup_{\|B\|\le 1}$ over an orthonormal basis of $i\mathfrak{su}(3)$ ($\dim = 8$) and applying $(g+c)(g+c+q) \le (1 + 2\varepsilon)g^2 + (\frac{3}{2} + \frac{1}{\varepsilon})c^2 + (\frac{1}{2} + \frac{1}{4\varepsilon})q^2$ with $\varepsilon = 3/5$ and $\kappa_t = 21{,}000$ balances the $O(\kappa_t)$ and $O(C_D^2/\kappa_t)$ terms, slashing $\mathbb{E}J \le C_J = 101{,}962$ (vs. $6.13 \times 10^{11}$ in `#7222`, a $6.01 \times 10^6\times$ reduction!). Conditional Haar invariance on $S$ ($B_v$ uses no $x$-links) gives $\mathbb{E}\|\ell\|^2 = -\sum_{\alpha=1}^8 \mathbb{E}A_{e_\alpha}''(0) \le 8 C_J$.

Let $E_1 = \{J \le 6C_J\}$, $E_2 = \{\|\ell\|^2 \le 48 C_J\}$, and $E_3 = \{\sup_{\|B\|\le\sqrt{6},\,0\le h\le\delta}\|\partial_h Z(h, B) - B\|_{\mathrm{HS}} \le 1/100\}$. By Markov's inequality (once $\mathbb{E}[\sup] \le 1/400$, verified at $k \ge 67$ in Check 7), $\mathbb{P}(E_1 \cap E_2 \cap E_3) \ge 1 - \frac{1}{6} - \frac{1}{6} - \frac{1}{4} = \frac{5}{12}$. Taking $\delta = 1/6500$, on $E_1 \cap E_2$ we have $A(h) - A(0) \ge -12\sqrt{2}\sqrt{C_J}\,\delta - 18 C_J \delta^2$, and Check 6 certifies $\exp(\text{loss}) < 5/2$, so $\exp(A(h) - A(0)) \ge 2/5$.

**Sector-optimized observables $G_+$ and $G_-$ and $\mathbb{CP}^2$ geodesic packing.** Put
$$
Z = \frac{\sqrt{b}}{R^2}\sum_{i,j=0}^{R-1} \mathcal{D}\!\big(P_{ij}(V) W_{ij}(V) P_{ij}(V)^*\big), \qquad G_+(Z) = \frac{\lambda_3(Z) - \lambda_1(Z)}{\sqrt{2}}, \qquad G_-(Z) = \lambda_2(Z),
$$
where $\lambda_1 \le \lambda_2 \le \lambda_3$ are the eigenvalues of $Z$ and $V_e = p_{1/2}(U_e + \xi_e/\sqrt{b})$. Under charge conjugation, $Z \mapsto -\overline{Z}$ negates eigenvalues, so $G_+$ is $\mathcal{C}$-even and $G_-$ is $\mathcal{C}$-odd. Both are bounded at fixed $b, R$ ($\|Z\|_{\mathrm{op}} \le \sqrt{b}$). By Weyl's inequality and Cauchy–Schwarz, $G_+$ is $1$-Lipschitz in HS norm and $G_-$ is $1$-Lipschitz in operator norm, hence $\sqrt{2/3}$-Lipschitz in HS norm (Check 5).

For any lowest unit eigenvector $v$ of $Z(0)$, set $B(v) = I - 3vv^*$ ($\|B(v)\|_{\mathrm{HS}} = \sqrt{6}$, $\|B(v)\|_{\mathrm{op}} = 2$). Shifting $Z(0) \mapsto Z(0) + \delta B(v)$ moves $\lambda_1 \mapsto \lambda_1 - 2\delta$ and $\lambda_2, \lambda_3 \mapsto \lambda_2 + \delta, \lambda_3 + \delta$ (even at ties), giving
$$
G_+(Z(0) + \delta B(v)) - G_+(Z(0)) = \frac{3}{\sqrt{2}}\,\delta, \qquad G_-(Z(0) + \delta B(v)) - G_-(Z(0)) = \delta.
$$
For $v, w \in \mathbb{CP}^2$ at Fubini–Study distance $d_{\mathrm{FS}}(v, w) = \arccos|\langle v, w\rangle|$, $\|B(w) - B(v)\|_{\mathrm{op}} = 3\sin d_{\mathrm{FS}}(v, w)$ and $\|B(w) - B(v)\|_{\mathrm{HS}} = 3\sqrt{2}\sin d_{\mathrm{FS}}(v, w)$. Since $\operatorname{Vol}(B_{\mathrm{FS}}(r))/\operatorname{Vol}(\mathbb{CP}^2) = \sin^4 r$, a maximal $(\arcsin s)$-separated set is a net of size at most
$$
M(s) = \left\lceil \sin^{-4}\!\left(\frac{\arcsin s}{2}\right)\right\rceil = \left\lceil \frac{4(1 + \sqrt{1 - s^2})^2}{s^4}\right\rceil.
$$
Taking $s_+ = 67/200$ yields $M_+ = 1199$ and net-adjusted response gain $\gamma_+ = \frac{3}{\sqrt{2}} - 3\sqrt{2}s_+ - \frac{1}{100} > 0.68$; taking $s_- = 11/50$ yields $M_- = 6664$ and $\gamma_- = 1 - 3s_- - \frac{1}{100} > 0.32$. Partitioning $E$ by the first successful net direction with density ratio $\ge 2/5$ yields, for any exterior-measurable $g$,
$$
\mathbb{E}|G_\sigma - g|^2 \ge d_{0,\sigma} := \frac{5\,\gamma_\sigma^2\,\delta^2}{12(2 + 5 M_\sigma)}.
$$

**Fan multiplicity and Gaussian Poincaré cost.** By the exact bound of `YM-C12` Theorem 2.4 (re-verified in Check 7), $\sum_e n_e^2 \le 5 R^4$ for all integers $R \ge 16$; for dyadic $R \ge 16$, $S_k = R^2/k$ gives the sharper per-stage sum $(3/2 - 3/(8k))R^4/k$, summing over $k = 1, 2, \dots, R/2$ to $< \frac{5}{2} R^4$ plus tail $R^2(R+2) \le \frac{9}{128} R^4$, hence $\sum_e n_e^2 \le 3 R^4$. Because $G_\sigma$ is scalar and $\|Dp_{1/2}\|_{\mathrm{op}} \le 4/3$, the chain rule avoids the $2N^2 = 18$ matrix factor:
$$
\mathbb{E}_U \operatorname{Var}_\xi G_\sigma \le \frac{K_\sigma}{R}, \qquad K_\sigma := L_\sigma^2 \left(\frac{4}{3}\right)^2\left(\frac{33}{4} + 20\,c_{\mathrm{fan}}\,E_{\mathrm{sq}}\right),
$$
with $L_+^2 = 1$, $L_-^2 = 2/3$, $c_{\mathrm{fan}} \in \{3, 5\}$, and $E_{\mathrm{sq}} = 2(6\cdot 9\cdot \frac{33}{4} + 32{,}000\cdot \frac{33}{8})$ (since $\mathrm{perim}(W_{ij}) = 2(3R + R + r_w) \le \frac{33}{4}R$ for $R \ge 16$).

**Spectral projection.** Using the exact equality $\langle [F], (1 - T)[F]\rangle = \frac{1}{2}\mathbb{E}|F_0 - F_1|^2 \le \frac{K_\sigma}{2R}\sum|c_z|^2$ (`#6476` Section 5.2), $1 - e^{-x} \ge x/2$ on $[0, 1]$, and $A_\sigma > 4 K_\sigma / d_{0,\sigma}$, we get both $d_\sigma \ge d_{0,\sigma} - K_\sigma/R > \frac{3}{4} d_{0,\sigma}$ and high-energy weight above $A_\sigma/R$ at most $K_\sigma/A_\sigma < \frac{1}{4} d_{0,\sigma}$. Subtracting yields $\|1_{(0, A_\sigma/R]}(H)[F]\|^2 \ge \frac{1}{2} d_{0,\sigma}\sum |c_z|^2 = \eta_\sigma \sum |c_z|^2$. Check 7 certifies all four cutoffs ($2^{68}, 2^{72}, 2^{67}, 2^{71}$), both $\eta_\sigma$ bounds ($> 2^{-44}, > 2^{-48}$), and response error $\le 1/400$ for all $k \ge 67$. The correlator envelope follows from $T^n = e^{-nH} \ge e^{-nA_\sigma/R} 1_{(0, A_\sigma/R]}(H)$, and Haar dominance follows by testing trigonometric polynomials on $\mathbb{T}^3$. $\square$

### 3.5. Proof of Theorem 3: Charge-Conjugation Dichotomy and Furry Rule

Since $\mathcal{C}$ is an involutive homeomorphism commuting with all $\mathbb{Z}^4$-translations, reflections, and local gauge changes, and preserving the Wilson Gibbs specification, $\mathcal{C}$ induces a unitary self-adjoint involution on $L^2(\mathcal{I}, \mu)$ and on $Q\mathcal{H}(\mu)$ commuting with $Q = 1_{\{1\}}(T)$. By `#7939` Eq. (1), the map $[F] \mapsto \mathbb{E}_\mu(F \mid \mathcal{I})$ identifies $Q\mathcal{H}(\mu)$ isometrically with $L^2(\mathcal{I}, \mu)$, and this map is $\mathcal{C}$-equivariant because $\mathcal{C}$ preserves both $\mu$ and $\mathcal{I}$.

1. **(a) $\iff$ (d):** By Birkhoff's theorem, $\mathbb{E}_\mu(F \mid \mathcal{I})(\omega) = \nu_\omega(F)$ $\mu$-a.s. on a countable dense family of continuous cylinders $F$ separating Borel probability measures; $\mathcal{C}$-equivariance gives $\nu_{\mathcal{C}\omega} = \mathcal{C}\nu_\omega$, so invariance of every bounded $\mathcal{I}$-measurable function under $\mathcal{C}$ holds iff $\mathcal{C}\nu = \nu$ $\rho$-a.e.
   **(d) $\iff$ (b):** Immediate from the $\mathcal{C}$-equivariant isometry $Q\mathcal{H}(\mu) \cong L^2(\mathcal{I}, \mu)$, which restricts to $Q_-\mathcal{H}(\mu) \cong L^2_-(\mathcal{I}, \mu) = \{w \in L^2(\mathcal{I}, \mu) : w \circ \mathcal{C} = -w\}$.
   **(b) $\iff$ (c):** Since $T \ge 0$ is a self-adjoint contraction, $T^n \to Q$ strongly, so $\langle [F_-], T^n [F_-]\rangle \to \|Q[F_-]\|^2 = \|Q_-[F_-]\|^2$; bounded $\mathcal{C}$-odd gauge-invariant local future cylinders are dense in $\mathcal{H}_-(\mu)$.
2. If $\mathcal{C}\nu = \nu$, then $\mathcal{C}$ acts unitarily on $\mathcal{H}(\nu) = \mathcal{H}_+(\nu) \oplus \mathcal{H}_-(\nu)$ commuting with $T$, and `#7939` proves $\ker H(\nu) = \mathbb{C}\Omega$; since $\mathcal{C}\Omega = \Omega$, $\ker H(\nu) \cap \mathcal{H}_-(\nu) = \{0\}$. If $\mathcal{C}\nu \ne \nu$, distinct $\mathbb{Z}^4$-ergodic measures are mutually singular, so pick $A \in \mathcal{I}$ with $\nu(A) = 1$, $(\mathcal{C}\nu)(A) = 0$, put $A' = A \setminus \mathcal{C}A \in \mathcal{I}$, and set $w_- = \mathbf{1}_{A'} - \mathbf{1}_{\mathcal{C}A'} \in L^2(\mathcal{I}, \bar\nu)$ where $\bar\nu = \frac{1}{2}(\nu + \mathcal{C}\nu)$. Then $\bar\nu$ is translation-invariant, $\mathcal{C}$-invariant, Gibbs, and site/bond reflection-positive (convex combination of two RP laws, since $\mathcal{C}$ commutes with $\theta$). By directional mixing of both $\nu$ and $\mathcal{C}\nu$ (`#7939` Eq. (8)) and reflection invariance, for any future gauge-invariant cylinders $F, G$,
   $$
   \langle [F], Q[G]\rangle_{\bar\nu} = \lim_{n\to\infty}\frac{1}{2}\big(\nu(\overline{\theta F}\tau_n G) + (\mathcal{C}\nu)(\overline{\theta F}\tau_n G)\big) = \int \overline{\mathbb{E}_{\bar\nu}(F\mid\mathcal{I})}\,\mathbb{E}_{\bar\nu}(G\mid\mathcal{I})\,d\bar\nu.
   $$
   Since $\mathcal{T} = \mathcal{I}$ mod $\bar\nu$-null sets, approximating $w_-$ in $L^2(\bar\nu)$ by bounded gauge-invariant local cylinders, antisymmetrizing under $\mathcal{C}$, and shifting into the future shows that the image of $\mathcal{C}$-odd future cylinders is dense in $\mathbb{C} w_-$, so $Q_-\mathcal{H}(\bar\nu) = \mathbb{C}\Omega_-$ ($\dim = 1$) and $Q_+\mathcal{H}(\bar\nu) = \mathbb{C}\Omega$ ($\dim = 1$), giving $\dim\ker H(\bar\nu) = 2$.
3. Under $\mathcal{C}$, $(\mathcal{F}_p)_+ \mapsto +(\mathcal{F}_p)_+$ and $(\mathcal{F}_p)_- \mapsto -(\mathcal{F}_p)_-$. Thus any product with $2r + 1$ odd factors negates under $\mathcal{C}$ and has expectation $0$ in every $\mathcal{C}$-invariant state. At $n = 0, r = 0$, $\langle (\mathcal{F}_p)_+\rangle_\mu = 2\mathbb{E}_\mu[\operatorname{Re}\operatorname{Tr} U_p] = 6 w_b(1,1) = 6 - D(1,1) \ge 6 - 21/b \ge 3/4 > 0$ for all $b \ge 4$, documenting the typo in the first identity of Eq. (FT) in `arXiv:2509.03513v2` (source line 435). (Exact projector algebra verified in Check 9 of `verify.py`.) $\square$

### 3.6. Proof of Theorem 4: Peter–Weyl Strict Positivity and Stieltjes Enclosures

1. Expanding $\exp(b\operatorname{Re}\operatorname{Tr} U) = \sum_{j,k\ge 0} \frac{(b/2)^{j+k}}{j!\,k!}\chi_{(1,0)}(U)^j \chi_{(0,1)}(U)^k$, every integral $\int_{SU(3)} \chi_{(1,0)}^j \chi_{(0,1)}^k \overline{\chi_{(p,q)}}\,dU$ is a nonnegative integer (the multiplicity of $V_{(p,q)}$ in $\mathbf{3}^{\otimes j} \otimes \bar{\mathbf{3}}^{\otimes k}$). By highest-weight theory of $\mathfrak{su}(3)$, the weight $p\varpi_1 + q\varpi_2$ is the unique highest weight of $\mathbf{3}^{\otimes p} \otimes \bar{\mathbf{3}}^{\otimes q}$ with multiplicity $1$, so the $(j,k) = (p,q)$ term yields $c_{(p,q)}(b) \ge \frac{(b/2)^{p+q}}{p!\,q!} > 0$ for all $b > 0$. By Peter–Weyl orthogonality, the convolution kernel $K(x, y) = \exp(b\operatorname{Re}\operatorname{Tr}(xy^*))$ satisfies $(Kf)(x) = \sum_\lambda \frac{c_\lambda(b)}{d_\lambda}(P_\lambda f)(x)$, with strictly positive eigenvalues on every mode. Since the spatial half-weight $v > 0$ is bounded above and away from zero on compact $SU(3)^{3L^3}$, $T_{b,L} = v K_{\mathrm{all}} v$ is compact, self-adjoint, strictly positive ($\ker T_{b,L} = \{0\}$), and positivity improving (pointwise strictly positive kernel), so its top eigenvalue is simple with a strictly positive, gauge-invariant, $\mathcal{C}$-even eigenfunction. (Exact Littlewood–Richardson multiplicities and the single-plaquette variance split $\mathbb{E}_{1p}[(\operatorname{Re}\operatorname{Tr} U)^2] + \mathbb{E}_{1p}[(\operatorname{Im}\operatorname{Tr} U)^2] = 1 + c_{(1,1)}(b)/c_{(0,0)}(b)$ are verified in Check 10.)
2. For nonzero $v \in \mathcal{H}_\sigma \cap \operatorname{ran}(1 - P_0)$, injectivity $\ker T = \{0\}$ implies $c_n(v) = \langle v, T^n v\rangle = \int_{(0,1]} \lambda^n\,d\mu_v(\lambda) > 0$. Cauchy–Schwarz gives $c_{n+1}(v)^2 \le c_n(v) c_{n+2}(v)$, so $r_n(v) = c_{n+1}(v)/c_n(v)$ is nondecreasing and bounded above by $e^{-m_v}$ ($m_v = \inf\operatorname{supp}\mu_v$); testing $[e^{-m_v} - \varepsilon, e^{-m_v}]$ shows $\lim_{n\to\infty} r_n(v) = e^{-m_v}$. Hence $m_{\mathrm{eff}}(n) = -\log r_n(v)$ decreases monotonically to $m_v$. For $F_\sigma$ from Theorem 1, $c_n(F_\sigma) \ge \eta_\sigma e^{-n A_\sigma/R}\sum|c_z|^2$, so $n\,m_{\mathrm{eff}}(n) \le \sum_{j=0}^{n-1} m_{\mathrm{eff}}(j) = \log\frac{c_0(F_\sigma)}{c_n(F_\sigma)} \le \frac{n A_\sigma}{R} + \log\frac{c_0(F_\sigma)}{\eta_\sigma\sum|c_z|^2}$; dividing by $n$ gives the stated ceiling. $\square$

---

## 4. Exact Verification, Negative Controls, and References

All rational inequalities, Bernstein positivity certificates, exact $\chi^2_{18}$ moments, Casimir generator traces, Fubini–Study $\mathbb{CP}^2$ packing bounds, finite combinatorial geometry ($R \in \{16, 17, 18, 24, 32\}$), Theorem 3 projector algebra, Theorem 4 Littlewood–Richardson multiplicities and Stieltjes monotonicity, and **16/16 explicit negative controls / tamper checks** are verified in pure Python 3 standard library (`fractions.Fraction`, zero floats, `-O`/`-OO` rejected with exit code `2`) via:

```bash
bash verify.sh
```

Double-run output matches `check_output.txt` byte-for-byte, and `manifest.json` pins SHA-256 digests of every file in the package.

### References

- OpenRSI Physics Commons `YM-C5` specification: `https://openrsi.foundation/openrsi-physics/yang-mills/` (`data/yangmills.json`)
- Accepted `YM-C5` submissions: `#4684` (Yu), `#6476` (Titov), `#7222` (Sun), `#7939` (He)
- Companion `YM-C12` submission: `#8840` (Huang; $p_{1/2}$ contraction and $5R^4$ fan lemma re-derived independently here)
- P. A. Faria da Veiga and M. O'Carroll, *On Charge Conjugation, Correlations, Elitzur's Theorem and the Mass Gap Problem in Lattice $SU(N)$ Yang–Mills Models in $d = 4$ Dimensions*, `arXiv:2509.03513v2` (LaTeX source inspected directly)
- S. Chatterjee, *Yang–Mills for probabilists*, `arXiv:1803.01950` (abstract verified)
- H. Shen, R. Zhu, and X. Zhu, *A stochastic analysis approach to lattice Yang–Mills at strong coupling*, `arXiv:2204.12737` (abstract verified)
- K. Fredenhagen, *On the existence of the real time evolution in Euclidean lattice gauge theories*, Commun. Math. Phys. **101**, 579–587 (1985), `doi:10.1007/BF01210746` (Crossref metadata verified)
