# growth-constant-polyiamonds-honeycomb-site-animals: certified enclosure

Problem: https://lefttosolve.com/physics/p/growth-constant-polyiamonds-honeycomb-site-animals

## Result

We certify the enclosure

$$\frac{57}{20} = 2.85 \le \lambda_T \le \frac{5000}{1399} \approx 3.57398142,$$

improving the best published upper bound $\lambda_T \le 1 + 2z + 3z^2 \approx 3.6107186$ ($2z^3 + z^2 = 1$, Bui 2025, arXiv:2510.06806) and $3.6108$ (Barequet, Rote, and Shalah 2019). The lower endpoint $2.85 = 57/20$ uses the refereed lower bound $\lambda_T \ge 2.8578$ of Bui (2023, arXiv:2304.10077) as permitted by the problem specification for a one-sided upper-bound computation.

## Method and Proof of Soundness

1. **Canonical DFS Encoding of Fixed Polyiamonds.**
   Represent the triangular tiling (honeycomb site-animal lattice) on $\mathbb{Z}^2$ where $(x, y)$ is an up-pointing triangle ($\Delta$) if $x+y$ is even, with neighbors $(x-1,y), (x+1,y), (x,y-1)$, and a down-pointing triangle ($\nabla$) if $x+y$ is odd, with neighbors $(x-1,y), (x+1,y), (x,y+1)$.

   Any fixed polyiamond $P$ of $n$ cells has a unique lexicographically smallest cell $r = (x_r, y_r)$ (minimizing $y$, then $x$). All cells $(x', y') <_{\mathrm{lex}} r$ are necessarily absent from $P$ and belong to the initial `Forbidden` set. Starting with `Visited = {r}`, we perform a deterministic depth-first search (DFS) that inspects the three neighbors of each visited cell $u$ in the fixed order above:
   - If a neighbor $c$ is already in `Visited ∪ Forbidden`, it cannot be taken as a DFS child of $u$.
   - Otherwise, either $c \in P$ (so $c$ is added to `Visited` and its DFS subtree $T(c)$ is explored recursively) or $c \notin P$ (so $c$ is added to `Forbidden`).
   - Crucially, once the recursive call $T(c)$ returns to $u$, $c$ and **all three neighbors of $c$** have been inspected and therefore lie in `Visited ∪ Forbidden` before $u$ inspects any subsequent sibling candidate.

2. **Finite-Horizon Local State Machine ($R = 5$).**
   At any node $u$, we track only the parity $(x_u + y_u) \bmod 2$ and a bitmask of which cells in the graph-distance-$5$ ball $B_5(u) \setminus \{u\}$ are already known to be in `Visited ∪ Forbidden` upon entering $u$ (7,098 reachable states from the two root parities). Dropping exclusions outside $B_5(u)$ or across completed sibling subtrees beyond $B_5(u)$ only enlarges the set of allowed branching choices, so the resulting system of recurrences gives a valid upper bound $A_s(n)$ on the number of DFS subtrees of size $n$ starting from state $s$.

3. **Exact Integer Supersolution Certificate.**
   Let $Y^{(t)}_s(z)$ be the $t$-step truncated generating polynomial of the finite-state recurrence ($Y^{(0)}_s = 0$, $Y^{(t+1)}_s(z) = z \sum_{\mathrm{ch} \in \mathrm{rules}[s]} \prod_{c \in \mathrm{ch}} Y^{(t)}_c(z)$). Every DFS tree of size $n \le t$ is counted in $[z^n] Y^{(t)}_s(z)$.

   At $z_0 = 1399/5000$, `run.py` computes a positive integer vector $N_s$ with denominator $D = 10^{12}$ (giving $y_s = N_s / D > 0$) and verifies **in exact arbitrary-precision integer arithmetic** (zero floating-point operations in the check) that for every reachable state $s$:
   $$1399 \sum_{\mathrm{ch} \in \mathrm{rules}[s]} D^{2 - |\mathrm{ch}|} \prod_{c \in \mathrm{ch}} N_c \le 5000 \cdot D \cdot N_s,$$
   which is equivalent to $z_0 \sum_{\mathrm{ch}} \prod_{c \in \mathrm{ch}} y_c \le y_s$. By induction on $t$, $Y^{(t)}_s(z_0) \le y_s$ for all $t$, hence $A_s(n) z_0^n \le Y^{(n)}_s(z_0) \le y_s$ for all $n \ge 1$. Summing over the two root states gives $T(n) \le (y_{\mathrm{root},0} + y_{\mathrm{root},1}) z_0^{-n}$, proving $\lambda_T = \lim_{n\to\infty} T(n)^{1/n} \le 1/z_0 = 5000/1399$.

## Runtime

Pure Python 3 (`collections`, `fractions`, `json`), no external dependencies; runs in ~5 seconds on 1 core using < 50 MB RAM.
