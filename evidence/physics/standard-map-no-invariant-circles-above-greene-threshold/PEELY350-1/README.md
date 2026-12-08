# standard-map-no-invariant-circles-above-greene-threshold: certified enclosure

Problem: https://lefttosolve.com/physics/p/standard-map-no-invariant-circles-above-greene-threshold

## Result

We certify the enclosure

$$\frac{2429}{2500} = 0.9716 \le K^* \le \frac{489}{500} = 0.978,$$

improving the published uniform upper bound $K^* \le 63/64 = 0.984375$ of MacKay and Percival (1985) across the entire parameter interval $[0.978, 63/64]$. The lower endpoint $0.9716 = 2429/2500$ uses the refereed lower bound of Figueras, Haro, and Luque (2017) as permitted by the problem specification.

## Method and Proof of Soundness

1. **Symmetry-Line Converse KAM Criterion ($\theta_0 = \pi$).**
   Shifting the angular coordinate to $x = \theta - \pi$, the Chirikov–Taylor standard map becomes $x_{n+1} - 2x_n + x_{n-1} = -K\sin x_n$. Every rotational invariant circle (RIC) $\Gamma$ is a Lipschitz graph $p = f(\theta)$ over $\mathbb{T}$ (Birkhoff's theorem); by $2\pi$-periodicity in $p$ and inversion symmetry $(x, p) \mapsto (-x, -p)$, if $T_K$ has any RIC then it has an RIC passing through $(x_0, p_0) = (0, p_0)$ for some $p_0 \in [0, \pi]$.

   Because $x_0 = 0$, the orbit satisfies $x_{-n} = -x_n$ for all $n \ge 1$, so $a_{-n} = a_n$ where $a_n = 2 - K\cos x_n$. By Birkhoff's twist condition, any RIC through $(0, p_0)$ induces a positive two-sided Jacobi sequence $(u_n)_{n \in \mathbb{Z}}$ ($u_n > 0$) satisfying $u_{n+1} + u_{n-1} = a_n u_n$. Symmetrizing $\tilde{u}_n = u_n + u_{-n} > 0$ preserves positivity and the recurrence, with $\tilde{u}_{-1} = \tilde{u}_1$ and hence $\tilde{u}_1 / \tilde{u}_0 = 1 - K/2$. Thus $\tilde{u}_n > 0$ must hold for all $n \ge 1$. Conversely, if $\tilde{u}_n \le 0$ for some $n \ge 1$, no RIC can pass through $(0, p_0)$.

2. **First-Order Taylor + $2 \times 2$ Lohner Enclosure.**
   `run.py` covers the full 2D parameter-momentum rectangle $[0.978, 63/64] \times [0, \pi]$ (with `PI_HI > pi` and `k_lo_f < 0.978`) by adaptive bisection. On each box $(K, p_0) \in [k_a, k_b] \times [p_a, p_b]$, it propagates first-order affine Taylor models in $(\delta K, \delta p_0)$ for both $(x_{n-1}, x_n)$ and $(\tilde{u}_{n-1}, \tilde{u}_n)$, enclosing all quadratic Taylor remainders ($\frac{1}{2}\Delta x^2$ for $\sin$ and $\cos$), cross-terms, and IEEE-754 floating-point rounding errors (with conservative $10^{-12}$ relative and $10^{-14}$ absolute margins) inside orthogonalized $2 \times 2$ Lohner remainder parallelograms. Whenever $\tilde{u}_n \le 0$ is certified over the entire box for some $n \le 110$, the box is excluded.

## Runtime

Pure Python 3 (`math`, `fractions`, `json`), zero external dependencies; runs in ~50 seconds on 1 core.
