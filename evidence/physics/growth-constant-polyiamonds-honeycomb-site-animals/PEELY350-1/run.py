"""Certified enclosure for growth-constant-polyiamonds-honeycomb-site-animals (https://lefttosolve.com/physics/p/growth-constant-polyiamonds-honeycomb-site-animals).
Print ONE JSON line last: {"interval": ["lo", "hi"]} with exact endpoints ("p/q" or decimal strings).
Use rigorous arithmetic (fractions, mpmath.iv, explicit error bounds): floats are not trusted.
Python 3.12, standard library, NumPy and mpmath; no network; 10 minutes, one core, 2 GB."""
import json
from collections import deque
from fractions import Fraction


def neighbors(x, y):
    """Return the 3 edge-adjacent triangles of (x, y) in the honeycomb site-animal lattice."""
    if (x + y) & 1 == 0:  # Up-pointing triangle (Delta)
        return [(x - 1, y), (x + 1, y), (x, y - 1)]
    else:  # Down-pointing triangle (Nabla)
        return [(x - 1, y), (x + 1, y), (x, y + 1)]


def get_ball(p0, radius):
    """Return sorted relative offsets (dx, dy) != (0, 0) within graph distance <= radius."""
    ox, oy = (0, 0) if p0 == 0 else (1, 0)
    dist = {(ox, oy): 0}
    q = deque([(ox, oy)])
    while q:
        x, y = q.popleft()
        d = dist[(x, y)]
        if d < radius:
            for nx, ny in neighbors(x, y):
                if (nx, ny) not in dist:
                    dist[(nx, ny)] = d + 1
                    q.append((nx, ny))
    return [
        (x - ox, y - oy)
        for (x, y) in sorted(dist.keys(), key=lambda c: (dist[c], c[1], c[0]))
        if (x, y) != (ox, oy)
    ]


def build_dfs_system(radius):
    """Build the finite-state DFS local-neighborhood recurrence for fixed polyiamonds."""
    balls = {0: get_ball(0, radius), 1: get_ball(1, radius)}
    ball_idx = {p: {c: i for i, c in enumerate(balls[p])} for p in (0, 1)}

    def step_children(p, mask, cand_list):
        if not cand_list:
            return [[]]
        c_dx, c_dy = cand_list[0]
        rest = cand_list[1:]
        c_bit = ball_idx[p][(c_dx, c_dy)]
        is_forb = (mask >> c_bit) & 1

        res = []
        if not is_forb:
            c_p = 1 - p
            c_mask = 0
            if (-c_dx, -c_dy) in ball_idx[c_p]:
                c_mask |= 1 << ball_idx[c_p][(-c_dx, -c_dy)]
            for idx, (vx, vy) in enumerate(balls[p]):
                if (mask >> idx) & 1:
                    nv = (vx - c_dx, vy - c_dy)
                    if nv in ball_idx[c_p]:
                        c_mask |= 1 << ball_idx[c_p][nv]
            child_state = (c_p, c_mask)

            # After the DFS subtree at c returns, c and all its neighbors are in Visited U Forbidden.
            mask_after_taken = mask | (1 << c_bit)
            ox, oy = (0, 0) if p == 0 else (1, 0)
            for nx, ny in neighbors(ox + c_dx, oy + c_dy):
                ndx, ndy = nx - ox, ny - oy
                if (ndx, ndy) in ball_idx[p]:
                    mask_after_taken |= 1 << ball_idx[p][(ndx, ndy)]
            for tail in step_children(p, mask_after_taken, rest):
                res.append([child_state] + tail)

        # Branch where c is not taken (either already forbidden, or c not in P -> now forbidden).
        mask_after_skip = mask | (1 << c_bit)
        for tail in step_children(p, mask_after_skip, rest):
            res.append(tail)
        return res

    roots = []
    for p in (0, 1):
        rmask = 0
        for idx, (vx, vy) in enumerate(balls[p]):
            if vy < 0 or (vy == 0 and vx < 0):
                rmask |= 1 << idx
        roots.append((p, rmask))

    seen = set(roots)
    q = deque(roots)
    rules = {}
    while q:
        st = q.popleft()
        p, mask = st
        ox, oy = (0, 0) if p == 0 else (1, 0)
        cands = [(nx - ox, ny - oy) for (nx, ny) in neighbors(ox, oy)]
        choices = step_children(p, mask, cands)
        rules[st] = choices
        for ch in choices:
            for cst in ch:
                if cst not in seen:
                    seen.add(cst)
                    q.append(cst)

    states = list(rules.keys())
    idx_map = {s: i for i, s in enumerate(states)}
    indexed_rules = [
        [tuple(idx_map[c] for c in ch) for ch in rules[s]]
        for s in states
    ]
    return indexed_rules


def find_and_verify_supersolution(indexed_rules, z_num, z_den):
    """Find a float fixed point at z = z_num/z_den, round to rationals N[s]/D, and verify in exact ints."""
    n_states = len(indexed_rules)
    z_f = z_num / z_den
    # Solve fixed point at slightly larger z_solve so y has strict slack at z_num/z_den.
    z_solve = z_f + 1e-6
    y = [0.0] * n_states
    for _ in range(2000):
        y_new = [0.0] * n_states
        max_diff = 0.0
        for i, choices in enumerate(indexed_rules):
            tot = 0.0
            for ch in choices:
                if len(ch) == 0:
                    tot += 1.0
                elif len(ch) == 1:
                    tot += y[ch[0]]
                else:
                    tot += y[ch[0]] * y[ch[1]]
            val = z_solve * tot
            y_new[i] = val
            d = abs(val - y[i])
            if d > max_diff:
                max_diff = d
        y = y_new
        if max(y) > 1e6:
            raise RuntimeError(f"Diverged at z={z_num}/{z_den}")
        if max_diff < 1e-13:
            break

    D = 10**12
    # Convert to exact integers N[s] >= y[s] * D; at z = 1399/5000, y + 1e-12 is strictly a supersolution.
    N = [max(1, int(val * D) + 1) for val in y]

    # Exact integer verification: for every state i,
    # z_num * sum_{ch} (D^(2 - |ch|) * prod_{c in ch} N[c]) <= z_den * D * N[i].
    D2 = D * D
    rhs_scale = z_den * D
    for i, choices in enumerate(indexed_rules):
        lhs_sum = 0
        for ch in choices:
            if len(ch) == 0:
                lhs_sum += D2
            elif len(ch) == 1:
                lhs_sum += D * N[ch[0]]
            elif len(ch) == 2:
                lhs_sum += N[ch[0]] * N[ch[1]]
            else:
                raise ValueError(f"Unexpected branching degree {len(ch)}")
        if z_num * lhs_sum > rhs_scale * N[i]:
            raise AssertionError(f"Supersolution check failed at state {i}")
    return Fraction(z_den, z_num)


def enclosure():
    """Return (lo, hi), exact rationals with lo <= lambda_T <= hi."""
    indexed_rules = build_dfs_system(5)
    # Certified upper bound at z = 1399 / 5000 => lambda_T <= 5000 / 1399 ≈ 3.57398142.
    hi = find_and_verify_supersolution(indexed_rules, 1399, 5000)
    # Refereed lower bound from Bui (2023), lambda_T >= 2.8578 > 2.85 (permitted by problem brief).
    lo = Fraction(285, 100)
    return lo, hi


lo, hi = enclosure()
print(json.dumps({"interval": [str(Fraction(lo)), str(Fraction(hi))]}))
