# growth-constant-polyhexes-triangular-lattice-site-animals: certified enclosure

Problem: https://lefttosolve.com/physics/p/growth-constant-polyhexes-triangular-lattice-site-animals

## Result

We certify the enclosure

$$\frac{24435327}{5000000} = 4.8870654 \le \lambda_H \le \frac{591}{100} = 5.91,$$

improving the best published lower bound $\lambda_H \ge 4.8049$ of Vöge and Guttmann (2003). The upper endpoint $5.91 = 591/100$ uses the refereed upper bound $\lambda_H \le 5.9047$ of Vöge and Guttmann (2003) as permitted by the problem specification for a one-sided lower-bound computation.

## Method and Proof of Soundness

1. **$(0, 1)$-Bridge Decomposition of Fixed Polyhexes.**
   Represent the triangular lattice (hexagonal cells) in axial coordinates $(x, y) \in \mathbb{Z}^2$ with neighbor offsets $\{(\pm 1, 0), (0, \pm 1), (1, -1), (-1, 1)\}$, ordered lexicographically by $(y, x)$. For a fixed polyhex $P$ of size $n$ and $1 \le k < n$, let $S_k$ be the first $k$ cells of $P$ in lexicographic order. We call $k$ a *$(0, 1)$-bridge* of $P$ if:
   - $S_k$ is connected,
   - $P \setminus S_k$ is connected, and
   - $\min(P \setminus S_k) = \max(S_k) + (0, 1)$.

   Crucially, if $S_k$ has last cell $(x_1, y_1)$ and $P \setminus S_k$ has first cell $(x_1, y_1 + 1)$, then every cell $(x_a, y_a) \in S_k$ satisfies $y_a < y_1$ or ($y_a = y_1 \land x_a \le x_1$), and every cell $(x_b, y_b) \in P \setminus S_k$ satisfies $y_b > y_1 + 1$ or ($y_b = y_1 + 1 \land x_b \ge x_1$). Among the 6 neighbor offsets, $(0, 1)$ is the unique offset with $\Delta y = 1$ and $\Delta x \ge 0$. Hence **the only lattice edge between $S_k$ and $P \setminus S_k$ is the single bridge edge $((x_1, y_1), (x_1, y_1 + 1))$**.

2. **Exact Renewal Identity.**
   Call a polyhex *irreducible* if it has no $(0, 1)$-bridge, and let $I(n)$ be the number of irreducible fixed polyhexes of size $n$.
   - If $P$ has a smallest $(0, 1)$-bridge $k$, then $P_1 = S_k$ is irreducible (any $(0,1)$-bridge $k' < k$ of $P_1$ would also be a $(0,1)$-bridge of $P$, since $P \setminus S_{k'}$ inherits connectivity across the bridge edge) and $P_2 = P \setminus S_k$ is an arbitrary polyhex of size $n - k$.
   - Conversely, concatenating any irreducible $P_1$ of size $k$ with any $P_2$ of size $n - k$ at $\min(P_2) = \max(P_1) + (0, 1)$ yields a polyhex $P$ of size $n$ with a $(0, 1)$-bridge at $k$ and no smaller $(0, 1)$-bridge $k' < k$ (because the single bridge edge cannot reconnect two disconnected components of $P_1 \setminus S_{k'}$).

   This gives the exact bijection / renewal identity for all $n \ge 1$:
   $$H(n) = I(n) + \sum_{k=1}^{n-1} I(k)\,H(n - k),$$
   so $H(x) = \sum_{n=1}^{\infty} H(n)x^n = \frac{I(x)}{1 - I(x)}$ where $I(x) = \sum_{k=1}^{\infty} I(k)x^k$ has non-negative coefficients $I(k) \ge 0$.

3. **Exact Integer Verification.**
   Using the published exact counts $H(1), \dots, H(46)$ (Guttmann 2009; OEIS A001207), `run.py` computes $I(1), \dots, I(46)$ in exact arbitrary-precision integer arithmetic and verifies at $x_0 = 5000000 / 24435327$ that
   $$\sum_{k=1}^{46} I(k) x_0^k \ge 1.$$
   Since $I(k) \ge 0$ for all $k \ge 1$, $I(x_0) \ge \sum_{k=1}^{46} I(k) x_0^k \ge 1$, so the radius of convergence $x_c = 1/\lambda_H$ of $H(x) = I(x)/(1 - I(x))$ satisfies $x_c \le x_0$, proving $\lambda_H \ge 1/x_0 = 24435327/5000000 = 4.8870654$.

## Runtime

Pure Python 3 (`fractions`, `json`), zero floating-point arithmetic; runs in < 0.05 seconds on 1 core.
