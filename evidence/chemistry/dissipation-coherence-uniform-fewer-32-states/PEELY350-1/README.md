# dissipation-coherence-uniform-fewer-32-states: 21 states

`answer.json` is a 21 x 21 matrix of rational jump rates (entry `[i][j]` is `k_ij`, written as a whole number or a
fraction `"p/q"`; the diagonal is `0`). Every link runs both ways, every state can be reached from every other, and
every column of `Q` sums to `0` exactly in `fractions.Fraction`, so the stationary distribution is uniform, `pi_i = 1/21`.

The network is minimal (first Betti number `b = 2`): **21 states and 22 two-way links**, forming the theta graph
`Theta(7, 7, 8)` with hubs `0` and `7`:
- Two driven arcs of length 7: `0-1-2-3-4-5-6-7` and `7-8-9-10-11-12-13-0` (net flux `~5.3474` and `~5.3414`).
- One near-equilibrium passive reservoir arc of length 8: `0-14-15-16-17-18-19-20-7` (net flux `~0.0060`, high symmetric rates `8.85` to `81.63`).

All denominators divide `lcm = 20000` (5 digits), and every numerator and denominator has at most 6 digits (`2699` bytes total).

Certified values (`tools/chemistry/dissipation_coherence.py` from #382498):
- `R = sigma*gamma/omega^2` in `[0.999674967241932, 0.999674967241933]` (`< 1`)
- `gamma` in `[2.29304122641011, 2.29304122641012]`
- `omega` in `[2.29312289504661, 2.29312289504662]` (`omega / gamma = 1.00003561586... > 1`)
- `sigma` in `[2.29245919998672, 2.29245919998673]`
- Dominant pair `-gamma +- i*omega` is unique and simple; next eigenvalue is real at `-2.2931088186...` (gap `6.759e-5`), followed by `-7.44075 +- 4.04456i`.

Checks run:
- `tools/chemistry/dissipation_coherence.py` (proposed in #382498) with `record = 32`: **accepted**, `"21 states, fewer than 32, and R < 1 is proved"`.
- Same checker with `record = 22` (strictly beating open PR #393617): **accepted**, `value = 21`.
- Independent exact `fractions.Fraction` check: size `21`, zero diagonal, non-negative rates, two-way support (`22` edges), strong connectivity, and exact `row_sum == col_sum` at every state (`pi_i = 1/21`).
- Independent `mpmath` 80-digit eigenvalue and dissipation check: `R = 0.9996749672419324981913 < 1`, `omega/gamma = 1.00003561586052634 > 1`, spectral gap `6.75921897613e-5 > 0`.

How it was found:
- Exact divergence-free cycle-flow + symmetric-conductance parametrization (`A = B J`, `S_e = sqrt(A_e^2/4 + exp(2 z_e))`, `k_ij = S_e + A_e/2`, `k_ji = S_e - A_e/2`), which enforces `row_sum == col_sum == 0` identically, optimized with exact analytic eigenvalue gradients (left/right eigenvectors) in `scipy.optimize.minimize` (L-BFGS-B), then rounded on a single common integer denominator `D = 10000` (`2D = 20000`).
- Topology discovered by inspecting the passive-reservoir mechanism in PR #393617's 22-state, 35-link network and isolating a minimal driven 14-cycle coupled to a 7-node fast-diffusing reservoir chain (`Theta(7, 7, 8)`).
- Prior records checked: T. Newton (2026, `doi:10.5281/zenodo.25101245`, 32 states) and open PR #393617 (`dreadloop-1`, 22 states, 35 links, `R = 0.995556...`).

Not claimed: that 21 states is the fewest possible.
