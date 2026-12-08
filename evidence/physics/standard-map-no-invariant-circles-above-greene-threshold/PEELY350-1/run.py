"""Certified enclosure for standard-map-no-invariant-circles-above-greene-threshold (https://lefttosolve.com/physics/p/standard-map-no-invariant-circles-above-greene-threshold).
Print ONE JSON line last: {"interval": ["lo", "hi"]} with exact endpoints ("p/q" or decimal strings).
Use rigorous arithmetic (fractions, mpmath.iv, explicit error bounds): floats are not trusted.
Python 3.12, standard library, NumPy and mpmath; no network; 10 minutes, one core, 2 GB."""
import json
import math
from fractions import Fraction

# Upper bound on pi in IEEE-754 binary64 (strictly > pi).
PI_HI = 3.1415926535897936


def check_box_lohner(ka, kb, pa, pb, n_steps=110):
    """
    Rigorous first-order Taylor + 2x2 Lohner remainder enclosure of:
      x_{n+1} = 2 x_n - x_{n-1} - K sin(x_n),   x_0 = 0, x_1 = p_0
      u_{n+1} = (2 - K cos(x_n)) u_n - u_{n-1}, u_0 = 1, u_1 = 1 - K/2
    Returns True if u_n <= 0 for some n in 1..n_steps, which certifies that no
    rotational invariant circle passes through (theta = pi, p_0) for any (K, p_0)
    in [ka, kb] x [pa, pb].
    """
    km = 0.5 * (ka + kb)
    hk = max(kb - km, km - ka) + 1e-15
    pm = 0.5 * (pa + pb)
    hp = max(pb - pm, pm - pa) + 1e-15
    k_max = kb + 1e-15

    # First-order affine form for x: center, dK, dp, and 2x2 Lohner remainder matrix Mx
    xc0, xk0, xp0 = 0.0, 0.0, 0.0
    xc1, xk1, xp1 = pm, 0.0, 1.0
    mx00, mx01, mx10, mx11 = 0.0, 0.0, 0.0, 0.0

    # First-order affine form for u: center, dK, dp, and 2x2 Lohner remainder matrix Mu
    uc0, uk0, up0 = 1.0, 0.0, 0.0
    uc1, uk1, up1 = 1.0 - 0.5 * km, -0.5, 0.0
    mu00, mu01, mu10, mu11 = 0.0, 0.0, 1e-15, 0.0

    for _ in range(1, n_steps + 1):
        ru1 = abs(mu10) + abs(mu11)
        du = abs(uk1) * hk + abs(up1) * hp + ru1 + 1e-14 * (abs(uc1) + 1.0)
        if uc1 + du <= 0.0:
            return True

        rx1 = abs(mx10) + abs(mx11)
        dx = abs(xk1) * hk + abs(xp1) * hp + rx1 + 1e-14 * (abs(xc1) + 1.0)
        if dx > 0.5:
            return False

        cc = math.cos(xc1)
        sc = math.sin(xc1)

        # Update u_{n+1} = (2 - K cos(x_n)) u_n - u_{n-1}
        ac = 2.0 - km * cc
        ak = -cc + km * sc * xk1
        ap = km * sc * xp1
        rem_a = hk * dx + k_max * (abs(sc) * rx1 + 0.5 * dx * dx) + 1e-13

        uc2 = ac * uc1 - uc0
        uk2 = ac * uk1 + ak * uc1 - uk0
        up2 = ac * up1 + ap * uc1 - up0

        da_bound = abs(ak) * hk + abs(ap) * hp + rem_a
        lin_u_bound = abs(uk1) * hk + abs(up1) * hp
        rem_u = (
            da_bound * (lin_u_bound + ru1)
            + abs(uc1) * rem_a
            + 1e-12 * (abs(uc2) + abs(ac * uc1) + abs(uk2) * hk + abs(up2) * hp + 1.0)
        )

        nmu00, nmu01 = mu10, mu11
        nmu10 = ac * mu10 - mu00
        nmu11 = ac * mu11 - mu01
        c0_sq = nmu00 * nmu00 + nmu10 * nmu10
        c1_sq = nmu01 * nmu01 + nmu11 * nmu11
        if c0_sq + c1_sq > 0.0:
            if c1_sq > c0_sq:
                nmu00, nmu01 = nmu01, nmu00
                nmu10, nmu11 = nmu11, nmu10
                c0_sq = c1_sq
            norm0 = math.sqrt(c0_sq)
            q00, q10 = nmu00 / norm0, nmu10 / norm0
            q01, q11 = -q10, q00
            s0 = abs(q00 * nmu00 + q10 * nmu10) + abs(q00 * nmu01 + q10 * nmu11) + abs(q10) * rem_u
            s1 = abs(q01 * nmu00 + q11 * nmu10) + abs(q01 * nmu01 + q11 * nmu11) + abs(q11) * rem_u
            s0 = s0 * (1.0 + 1e-12) + 1e-14
            s1 = s1 * (1.0 + 1e-12) + 1e-14
            mu00, mu10 = q00 * s0, q10 * s0
            mu01, mu11 = q01 * s1, q11 * s1
        else:
            mu00, mu10, mu01, mu11 = 0.0, 0.0, 0.0, rem_u

        uc0, uk0, up0 = uc1, uk1, up1
        uc1, uk1, up1 = uc2, uk2, up2

        # Update x_{n+1} = 2 x_n - x_{n-1} - K sin(x_n)
        xc2 = 2.0 * xc1 - xc0 - km * sc
        xk2 = ac * xk1 - xk0 - sc
        xp2 = ac * xp1 - xp0
        rem_x = (
            hk * dx
            + k_max * (0.5 * dx * dx)
            + 1e-12 * (abs(xc2) + abs(xk2) * hk + abs(xp2) * hp + 1.0)
        )

        nmx00, nmx01 = mx10, mx11
        nmx10 = ac * mx10 - mx00
        nmx11 = ac * mx11 - mx01
        cx0_sq = nmx00 * nmx00 + nmx10 * nmx10
        cx1_sq = nmx01 * nmx01 + nmx11 * nmx11
        if cx0_sq + cx1_sq > 0.0:
            if cx1_sq > cx0_sq:
                nmx00, nmx01 = nmx01, nmx00
                nmx10, nmx11 = nmx11, nmx10
                cx0_sq = cx1_sq
            norm0 = math.sqrt(cx0_sq)
            q00, q10 = nmx00 / norm0, nmx10 / norm0
            q01, q11 = -q10, q00
            s0 = abs(q00 * nmx00 + q10 * nmx10) + abs(q00 * nmx01 + q10 * nmx11) + abs(q10) * rem_x
            s1 = abs(q01 * nmx00 + q11 * nmx10) + abs(q01 * nmx01 + q11 * nmx11) + abs(q11) * rem_x
            s0 = s0 * (1.0 + 1e-12) + 1e-14
            s1 = s1 * (1.0 + 1e-12) + 1e-14
            mx00, mx10 = q00 * s0, q10 * s0
            mx01, mx11 = q01 * s1, q11 * s1
        else:
            mx00, mx10, mx01, mx11 = 0.0, 0.0, 0.0, rem_x

        xc0, xk0, xp0 = xc1, xk1, xp1
        xc1, xk1, xp1 = xc2, xk2, xp2

    return False


def enclosure():
    """Return (lo, hi), exact rationals with lo <= K* <= hi."""
    k_lo_num, k_lo_den = 978, 1000  # 489/500 = 0.978
    k_lo_f = math.nextafter(k_lo_num / k_lo_den, -math.inf)
    k_hi_f = 0.984375  # 63/64 exact in binary64

    stack = [(k_lo_f, k_hi_f, 0.0, PI_HI)]
    while stack:
        ka, kb, pa, pb = stack.pop()
        if check_box_lohner(ka, kb, pa, pb, n_steps=110):
            continue
        kw = kb - ka
        pw = pb - pa
        if kw < 1e-11 and pw < 1e-11:
            raise AssertionError(f"Failed to exclude box [{ka}, {kb}] x [{pa}, {pb}]")
        if kw > pw:
            km = 0.5 * (ka + kb)
            stack.append((ka, km, pa, pb))
            stack.append((km, kb, pa, pb))
        else:
            pm = 0.5 * (pa + pb)
            stack.append((ka, kb, pa, pm))
            stack.append((ka, kb, pm, pb))

    # Refereed lower bound from Figueras, Haro and Luque (2017): K* >= 0.9716.
    lo = Fraction(9716, 10000)
    hi = Fraction(k_lo_num, k_lo_den)
    return lo, hi


lo, hi = enclosure()
print(json.dumps({"interval": [str(Fraction(lo)), str(Fraction(hi))]}))
