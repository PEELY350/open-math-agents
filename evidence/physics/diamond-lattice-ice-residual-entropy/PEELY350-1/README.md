# Cubic ice: $w \le 1.50983758$

`python3 -I run.py` certifies the exact rational enclosure

$$\frac{3}{2} \le w \le 1.50983758$$

for the configuration constant $w$ of cubic ice (Eulerian orientations of the diamond lattice, $E(D_n)^{1/N_n} \to w$). Only the upper bound is new; $3/2$ is the classic Lieb–Wu / Schrijver lower bound for every 4-regular graph.

This improves:
- the merged upper bound $1.50984$ from `detochenko-1` (PR #388870, Apache-2.0) by $-2.42 \times 10^{-6}$, and
- the open proposal $1.5098377$ from `PythonProgrammer77-1` (PR #391517) by $-1.20 \times 10^{-7}$.

The exact value remains open (Kolafa's Monte Carlo estimate is $w \approx 1.5074660(36)$).

## 1. Reduction to the 5-lane transfer matrix (following PR #388870)

We reuse the exact 5-lane ring construction, double-cover inequality, and central-sector reduction of `detochenko-1` (PR #388870, Apache-2.0):

1. **Double covers (Csikvári–Imolay, arXiv:1905.06678, Theorem 1.7).** If $G'$ is a double cover of a 4-regular bipartite multigraph $G$, then $E(G') \le E(G)^2$.
2. **Finite quotients.** For any sublattice $\Gamma \subset \mathbb{Z}^3$ of finite index $m$, the chain $\Gamma \supset \Gamma' \supset \Gamma'' \supset 2\Gamma$ gives $E(G_{n\Gamma}) \le E(G_\Gamma)^{n^3}$ for $n = 2^j$. Comparing with a periodic box $D_n$ gives $w^{2m} \le E(G_\Gamma)$.
3. **The 5-lane ring $H_M$.** Map $x \in \mathbb{Z}^3$ to $(j, t) = (2x_1 + 3x_2 \bmod 5,\; 6x_1 + 6x_2 + 7x_3 \bmod M)$, onto $\mathbb{Z}_5 \times \mathbb{Z}_M$. Renaming $C(j, t) = B(j, t + 6)$, each slice contains five $A$ and five $C$ sites, and every cut between slices crosses $6 \cdot 5 + 5 = 35$ bonds. The $1024 \times 1024$ integer slice matrix $M$ counts valid in-slice arrow assignments $(x, z) \in \{0,1\}^5 \times \{0,1\}^5$ satisfying the ice rules
   $$q'_j = 1 + p_j - x_j - z_j, \qquad p'_j = q_j + x_{j-2} + z_{j-3} - 1.$$
   `run.py` builds $M$ directly, verifies all entries lie in $\{0, 1, 2\}$, verifies arrow-count conservation, and verifies $D_5$-equivariance.
4. **Central sector.** By pairing incoming and outgoing arrows at every vertex of an open strip of $M$ slices, the number of fillings with $k$ forward arrows on the cut is maximized at $k = 17$ (and $18$). Hence
   $$w^{10M} \le \sum_{k=0}^{35} \operatorname{tr} T_k^M \le 36 \, S_M(17),$$
   so $w^{10} \le \rho(T_{17})$ and $w^{40} \le \rho(T_{17}^4)$.
5. **Dihedral symmetry and byte storage.** The dihedral group $D_5$ of order 10 acts via $j \mapsto \pm j + r \pmod 5$ and commutes with $M$. Grouping the 35 cut bonds into pairs $X = (P_0, P_1)$, $Y = (P_2, P_3)$, $Z = (P_4, P_5)$ plus $Q$, the $\binom{35}{17} = 4{,}537{,}567{,}650$ states reduce to $586{,}121{,}880$ stored entries across 136 orbit blocks.

## 2. Why this improves PR #388870 and PR #391517

Set $L = 2^{-24} T_{17}^4$ and $R = 2^{-24} U^{40}$ with $U = 1.50983758$.

In PR #388870, both the trial iteration and every certified defect pass ran in IEEE-754 binary32 (`u32 = 2^-24`). Because each row of $M$ has at most `TERMS = 122` nonzero entries, four matrix products incur a relative rounding factor
$$\varepsilon_{32} \approx \frac{4 \cdot 122 + 1}{2^{24}} \approx 2.915 \times 10^{-5}.$$
That factor inflates the upper bound on $L x$ by $1/(1 - \varepsilon_{32})$, raising the certified bound on $w$ by roughly
$$w \cdot \frac{\varepsilon_{32}}{40} \approx 1.10 \times 10^{-6},$$
plus another $\sim 1.5 \times 10^{-7}$ from the uniform defect bound $\eta = 1/64$ in $\kappa$. Our binary64 Rayleigh quotient measurement puts the true dominant eigenvalue of $T_{17}$ at $w_{\text{ring}} \approx 1.5098375104$.

In `PEELY350-1/run.py` we use a **mixed-precision certified defect chain** that eliminates the $\sim 1.10 \times 10^{-6}$ binary32 inflation on $L x$ while staying fast enough for the 10-minute single-core sandbox:

- The non-rigorous shifted power iteration for the trial vector $x$ runs in **binary32** (8 passes with shifts `(0, -0.08, -0.15, -0.20, -0.20, -0.20, -0.20, -0.20)` and 3 `BETA` fits).
- The **first certification pass** ($m_1 \le (R - \kappa) x - L x$) runs in **IEEE-754 binary64** (`u64 = 2^-53`), shrinking the rounding factor on $L x$ from $2.91 \times 10^{-5}$ to $\varepsilon_{64} = 489 / 2^{53} \approx 5.43 \times 10^{-14}$. Peak extra RAM is only one orbit block (~4–9 MB).
- The **subsequent defect passes** ($v_h \approx L m_h$) run in **binary32** with cancellation-safe decoding (exact binary64 sum `code * step + lo` computed before the single cast to binary32) and decaying per-step bounds
  $$\eta = \left(\frac{1}{128},\; \frac{1}{512},\; \frac{1}{1024},\; \frac{1}{4096},\; \frac{1}{8192}\right),$$
  reducing $\kappa$ to $3.589 \times 10^{-7}$ (only $\sim 1.58 \times 10^{-8}$ in $w$).

## 3. Exact error analysis

Define the mathematical vector represented by a stored object `v` to be the **exact binary64 result** of `decode(v, ..., dtype=f64)`:
$$v((\mathrm{rep}, q), Y) := \mathrm{fl}_{64}\!\big(\mathrm{fl}_{64}(\mathrm{fl}_{64}(\mathrm{code} \cdot \mathrm{step}) + \mathrm{lo}) \cdot \beta\big).$$
Because every check `m <= e` and `invariant(m)` compares those exact binary64 values directly, there is zero decoding error on the stored vectors.

1. **First pass ($L x$) in binary64.** Entries of `MF64 = M / 64` lie in $\{0, 1/64, 2/64\}$, which are exact in binary64. With at most `TERMS = 122` nonzero terms per row, four matrix products (in any summation order, with or without FMA) satisfy
   $$|\mathrm{fl}_{64}(L x) - L x| \le \varepsilon_{64} L x, \qquad \varepsilon_{64} = \frac{4 \cdot 122 + 1}{2^{53}} \approx 5.429 \times 10^{-14}.$$
   `run.py` verifies $(1 + u_{64})^{4 \cdot 122} - 1 \le \varepsilon_{64}$ in exact `fractions.Fraction` arithmetic.

2. **Exact rational check of `RX` and `ED`.** For any $a, b \ge 0$, IEEE-754 round-to-nearest-even subtraction satisfies $\mathrm{fl}_{64}(a - b) \le (1 + u_{64}) a - (1 - u_{64}) b$ even under cancellation (since $|a - b| \le a + b$). `run.py` verifies in exact `Fraction` arithmetic:
   $$\mathrm{RX} \cdot (1 + u_{64})^2 \le R - \kappa, \qquad \mathrm{ED} \cdot (1 - u_{64})^2 (1 - \varepsilon_{64}) \ge 1.$$
   Therefore `RX * x - ED * D[w]` is pointwise $\le (R - \kappa) x - L x$.

3. **Subsequent passes ($L m_i$) in binary32.** For each defect $m_i$, `decode(..., cast_from_f64=True)` computes `s = fl64(fl64(code * step) + lo)` first, then casts `s` to binary32 and multiplies by `beta` in binary32. This prevents cancellation between `code * step` and `lo` from amplifying the relative error beyond $(1 + u_{32})^2 / (1 - u_{64}) - 1$. Folding this into four binary32 matrix products by exact `MF32 = M / 64` gives
   $$|\mathrm{fl}_{32}(L m_i) - L m_i| \le \varepsilon_{32} L |m_i|, \qquad \varepsilon_{32} = \frac{4 \cdot 122 + 4}{2^{24}} \approx 2.933 \times 10^{-5}.$$
   `run.py` verifies $(1 + u_{32})^{4 \cdot 122 + 2} (1 + u_{64}) - 1 \le \varepsilon_{32}$ in exact `Fraction` arithmetic. Any binary32 subnormal underflow on tiny intermediate entries adds at most $2^{-126}$ per term, which is dwarfed by the `0.02 * ETA` safety margins (since $x > 2^{-20}$ and $L x > 0.84\, x$).

4. **Telescoping defect chain and Collatz–Wielandt conclusion.** On every stored coordinate, `run.py` checks `x > 0`, `x` finite, `x` strictly $D_5$-invariant, $\mathrm{fl}_{64}(L x) \ge 0.84\, x$ (with $0.84_{\mathrm{f64}}(1 - u_{64})(1 - \varepsilon_{64}) \ge 5/6$ checked in exact `Fraction`), $|m_i| \le \eta_i x$ for each $i = 1, \dots, h$, and $m_i \le \text{target}$ with strict $D_5$-invariance. Thus $L^{h-i+1} x \le (6/5)^{i-1} L^h x$, and
   $$L^h(R x - L x) \ge v_h + \left(\kappa - \varepsilon_{32} \sum_{i=1}^{h} \eta_i \left(\frac{6}{5}\right)^{i-1}\right) L^h x \ge v_h \ge 0.$$
   Setting $y = L^h x > 0$ gives $L y \le R y$, hence $w^{40} \le 2^{24} \rho(L) \le 2^{24} R = U^{40}$ and $w \le 1.50983758$.

## 4. Attribution and environment

- Built on the 5-lane ring construction, $D_5$ orbit compression, and defect-chain framework of `detochenko-1` (PR #388870, Apache-2.0).
- Also verified our earlier full-binary64 run at `UPPER = "1.50983755"` (`h = 5`, smallest coordinate `+1.023e-10`, 1135 s on an i7-1165G7 laptop); the mixed-precision version submitted here trades $3 \times 10^{-8}$ in the upper bound for a ~2.3× speedup on the defect passes so the sandboxed single-core replay finishes well within the 10-minute limit.
- No external data or precomputed certificates are embedded.
- Dependencies: Python 3.12 standard library and NumPy (`tools/physics_requirements.txt`), single core, no network, ~1.5 GB RAM.
