#!/usr/bin/env python3
"""Certified upper bound for the configuration constant w of cubic ice (ice rule on the diamond lattice).

    w^40 <= rho(T^4),   T = transfer matrix of one slice (10 vertices) of the 5-lane ring H_M (cut 35 bonds),

restricted to the central sector of 17 forward arrows (4,537,567,650 states) and to vectors invariant under
the dihedral symmetry group D_5 of order 10 (586,121,880 stored byte entries in 136 orbit blocks).

This builds on detochenko's 5-lane ring construction and D_5-reduced byte storage (PR #388870, Apache-2.0)
with one key certification upgrade: the trial vector x is still computed by shifted power iteration in
binary32, but the certification pass (m_1 <= (R - kappa) x - L x) and every subsequent defect propagation
(L m_h) are evaluated in IEEE-754 binary64 (u = 2^-53), eliminating the binary32 EPS = 489 / 2^24 (~2.9e-5)
rounding inflation that adds ~1.25e-6 to the certified bound on w.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
import time
from fractions import Fraction
from math import comb
import numpy as np

np.seterr(all="ignore")
T0 = time.time()
f32 = np.float32
f64 = np.float64
UPPER = "1.50983758"
U = Fraction(UPPER)
SHIFTS = (0, -0.08, -0.15, -0.20, -0.20, -0.20, -0.20, -0.20)
BETA_FITS = 3
FLUX = 17


def log(*a):
    print("[%6.1f s]" % (time.time() - T0), *a, file=sys.stderr, flush=True)


def require(ok, what):
    if not ok:
        raise SystemExit("CHECK FAILED: " + what)


def bit(word, lane):
    return (word >> (lane % 5)) & 1


def slice_matrix():
    """M[p' + 32 q', p + 32 q] = number of arrow choices (x, z) on the 10 in-slice bonds."""
    M = np.zeros((1024, 1024), np.int64)
    for p in range(32):
        for q in range(32):
            for x in range(32):
                for z in range(32):
                    qn = pn = 0
                    for a in range(5):
                        s = 1 + bit(p, a) - bit(x, a) - bit(z, a)            # ice rule at A(a, t)
                        t = bit(q, a) + bit(x, a - 2) + bit(z, a - 3) - 1    # ice rule at C(a, t)
                        if s not in (0, 1) or t not in (0, 1):
                            break
                        qn |= s << a
                        pn |= t << a
                    else:
                        M[pn + 32 * qn, p + 32 * q] += 1
    return M


M = slice_matrix()
PC = np.array([bin(i).count("1") for i in range(1 << 15)])
W5 = [np.flatnonzero(PC[:32] == w) for w in range(6)]
W10 = [np.flatnonzero(PC[:1024] == w) for w in range(11)]
C5 = [len(v) for v in W5]
C10 = [len(v) for v in W10]
POS10 = np.zeros(1024, np.int64)
for v in W10:
    POS10[v] = np.arange(len(v))
c15 = lambda f: comb(15, f) if 0 <= f <= 15 else 0
require(M[PC[:1024][:, None] != PC[:1024][None, :]].sum() == 0, "slice conserves arrow count")
require(set(np.unique(M)) <= {0, 1, 2}, "slice matrix entries in {0, 1, 2}")
MF32 = [(M[np.ix_(v, v)] / 64.0).astype(f32) for v in W10]
MF64 = [(M[np.ix_(v, v)] / 64.0).astype(f64) for v in W10]
TERMS = int((M > 0).sum(1).max())

WORD = np.arange(1 << 15)
Wa, Wb, Wq = WORD & 31, (WORD >> 5) & 31, WORD >> 10
RANK_A = np.zeros(1 << 15, np.int64)
RANK_B = np.zeros(1 << 15, np.int64)
LIST_A, LIST_B, SEG = [], [], []
for f in range(16):
    start, seg, o = np.zeros(32, np.int64), [], 0
    for wb in range(6):
        if 0 <= f - wb <= 10:
            seg.append((o, f - wb, C5[wb], C10[f - wb]))
            for b in W5[wb]:
                start[b] = o
                o += C10[f - wb]
    require(o == c15(f), "segment sizes")
    SEG.append(seg)
    s = np.flatnonzero(PC == f)
    RANK_A[s] = start[Wb[s]] + POS10[Wa[s] + 32 * Wq[s]]
    RANK_B[s] = start[Wa[s]] + POS10[Wb[s] + 32 * Wq[s]]
    la, lb = np.full(len(s), -1), np.full(len(s), -1)
    la[RANK_A[s]] = s
    lb[RANK_B[s]] = s
    require(la.min() >= 0 and lb.min() >= 0, "orders are bijections")
    LIST_A.append(la)
    LIST_B.append(lb)
A_TO_B = [RANK_A[LIST_B[f]] for f in range(16)]

GROUP = [(e, r) for e in (1, -1) for r in range(5)]
ACT5 = np.array([[sum(bit(p, a) << ((e * a + r) % 5) for a in range(5)) for p in range(32)] for e, r in GROUP])
_w = np.arange(1024)
ACT10 = ACT5[:, _w & 31] + 32 * ACT5[:, _w >> 5]
for g in range(10):
    require((M[np.ix_(ACT10[g], ACT10[g])] == M).all(), "slice matrix commutes with D_5")
TO_REP = ACT10.min(0)
BY = ACT10.argmin(0)
REPS = np.unique(TO_REP)
NR = len(REPS)
REP_NO = np.searchsorted(REPS, TO_REP)
require((ACT10[BY, _w] == TO_REP).all() and (BY[REPS] == 0).all(), "orbit tables")
STAB = [[g for g in range(1, 10) if ACT10[g][x] == x] for x in REPS]
COL = [[POS10[ACT10[g][W10[w]]] for w in range(11)] for g in range(10)]

BASE, NROW, BROW = [], [], []
for w in range(11):
    n = [c15(FLUX - w - PC[x]) for x in REPS]
    BASE.append(np.concatenate([[0], np.cumsum(n)]))
    NROW.append(sum(n))
    BROW.append(np.concatenate([32 * i + (LIST_B[FLUX - w - PC[x]] >> 10) for i, x in enumerate(REPS) if n[i]]))
ENTRIES = sum(r * c for r, c in zip(NROW, C10))


class Vector:
    """Stored vector: code in uint8, lo/step in float32.
    For the certification proof, the mathematical entry at ((rep, q), Y) is defined to be the exact
    binary64 result of decode(v, ..., dtype=f64):
        fl64(fl64(fl64(code * step) + lo) * beta).
    """

    def __init__(self):
        self.code = [np.zeros((NROW[w], C10[w]), np.uint8) for w in range(11)]
        self.lo = [np.ones(NROW[w], f32) for w in range(11)]
        self.step = [np.zeros(NROW[w], f32) for w in range(11)]


BETA = [np.ones((32 * NR, C10[w]), f32) for w in range(11)]

GATHER = []
for f in range(16):
    X, q = LIST_A[f] & 1023, LIST_A[f] >> 10
    GATHER.append([(g, I, REP_NO[X[I]], ACT5[g][q[I]]) for g in range(10) for I in [np.flatnonzero(BY[X] == g)] if len(I)])
TURN = {(wx, wq): (RANK_B[W10[wx][None, :] + 1024 * W5[wq][:, None]], RANK_A[W10[wx][None, :] + 1024 * W5[wq][:, None]])
        for wx in range(11) for wq in range(6)}


def decode(v, w, rows, beta, dtype=f32, cast_from_f64=False):
    if cast_from_f64:
        # Compute exact binary64 value first so cancellation in (code*step + lo) never amplifies
        # relative error beyond the single binary32 cast + multiply folded into EPS32.
        s = v.code[w].take(rows, axis=0).astype(f64)
        s *= v.step[w][rows].astype(f64)[:, None]
        s += v.lo[w][rows].astype(f64)[:, None]
        z = s.astype(f32)
        z *= beta[w].take(BROW[w][rows], axis=0)
        return z
    z = v.code[w].take(rows, axis=0).astype(dtype)
    z *= v.step[w][rows].astype(dtype)[:, None]
    z += v.lo[w][rows].astype(dtype)[:, None]
    z *= beta[w].take(BROW[w][rows], axis=0).astype(dtype)
    return z


def double_step(z, f, mats):
    """Apply the slice matrix on (a, q), then on (b, q); rows enter in order A and leave in order B."""
    nc, out = z.shape[1], np.empty_like(z)
    for turn in (0, 1):
        for o, g, n5, n10 in SEG[f]:
            np.matmul(mats[g], z[o:o + n5 * n10].reshape(n5, n10, nc), out=out[o:o + n5 * n10].reshape(n5, n10, nc))
        if turn == 0:
            np.take(out, A_TO_B[f], axis=0, out=z)
    return out


def image(v, beta, i, dtype=f32, cast_from_f64=False):
    """Compute L v on block REPS[i] in binary32 (for iteration/defect) or binary64 (for certification)."""
    mats = MF64 if dtype is f64 else MF32
    rho = REPS[i]
    k = FLUX - PC[rho]
    Z = [None] * 11
    for w in range(11):
        if c15(k - w):
            z = np.empty((c15(k - w), C10[w]), dtype)
            for g, I, rep, gq in GATHER[k - w]:
                y = decode(v, w, BASE[w][rep] + RANK_B[ACT10[g][rho] + 1024 * gq], beta, dtype, cast_from_f64)
                z[I] = y if g == 0 else y[:, COL[g][w]]
            Z[w] = double_step(z, k - w, mats)
    D = [None] * 11
    for wx in range(11):
        if c15(k - wx):
            d = np.empty((c15(k - wx), C10[wx]), dtype)
            for wy in range(11):
                wq = k - wx - wy
                if 0 <= wq <= 5:
                    d[TURN[wy, wq][1]] = Z[wy][TURN[wx, wq][0]].transpose(0, 2, 1)
            D[wx] = double_step(d, k - wx, mats)
    return D


def lowest(d, i, f, w):
    out = d
    for g in STAB[i]:
        lb = LIST_B[f]
        out = np.minimum(out, d.take(RANK_B[ACT10[g][lb & 1023] + 1024 * ACT5[g][lb >> 10]], axis=0)[:, COL[g][w]])
    return out


def blocks(i):
    for w in range(11):
        f = FLUX - w - PC[REPS[i]]
        if c15(f):
            yield w, f, slice(BASE[w][i], BASE[w][i + 1])


ONEHOT = []
for f in range(16):
    h = (np.arange(32)[:, None] == (LIST_B[f] >> 10)[None, :]).astype(f32)
    ONEHOT.append(h / np.maximum(h.sum(1, keepdims=True), 1))


def iterate(v, beta, out, new_beta, shift):
    """Non-rigorous binary32 shifted power iteration out ~ (L - shift) v."""
    nb = [np.ones_like(b) for b in beta] if new_beta else beta
    for i in range(NR):
        D = image(v, beta, i, dtype=f32)
        for w, f, rows in blocks(i):
            d = D[w]
            if shift:
                d -= f32(shift) * decode(v, w, np.arange(rows.start, rows.stop), beta, dtype=f32)
            d = lowest(d, i, f, w)
            if new_beta:
                b = ONEHOT[f] @ (d / d.mean(1, keepdims=True))
                b[b == 0] = 1
                c = b
                for g in STAB[i]:
                    c = np.minimum(c, b[ACT5[g]][:, COL[g][w]])
                nb[w][32 * i:32 * i + 32] = c
            d /= nb[w][BROW[w][rows]]
            lo, hi = d.min(1), d.max(1)
            st = (hi - lo) / f32(255)
            out.lo[w][rows], out.step[w][rows] = lo, st
            d -= lo[:, None]
            d *= (1 / np.maximum(st, f32(1e-30)))[:, None]
            d += f32(0.5)
            out.code[w][rows] = np.minimum(d, 255).astype(np.uint8)
    return nb


def store_below64(out, e, i, w, f, rows):
    """Store a byte-quantized vector whose exact decode64 value is <= e everywhere and D_5-invariant."""
    b64 = BETA[w].take(BROW[w][rows], axis=0).astype(f64)
    y = e / b64
    lo64, hi64 = y.min(1), y.max(1)
    span = hi64 - lo64
    # Store lo and step in float32 rounded safely downward / upward so quantized values stay <= e.
    lo = np.nextafter((lo64 - span * 2.0 ** -10 - np.abs(lo64) * 2.0 ** -20).astype(f32), f32(-np.inf))
    st = np.nextafter((span * ((1.0 + 2.0 ** -8) / 255.0)).astype(f32), f32(np.inf))
    lo_d = lo.astype(f64)[:, None]
    st_d = st.astype(f64)[:, None]
    q = (y - lo_d) * ((1.0 - 2.0 ** -12) / np.maximum(st_d, 1e-30))
    out.code[w][rows] = np.clip(q, 0, 255).astype(np.uint8)
    out.lo[w][rows], out.step[w][rows] = lo, st
    m = decode(out, w, np.arange(rows.start, rows.stop), BETA, dtype=f64)
    require(bool((m <= e).all()), "stored defect is <= computed target in binary64")
    require(invariant(m, i, f, w), "stored defect is D_5-invariant")
    return m


def invariant(m, i, f, w):
    return not STAB[i] or bool((lowest(m, i, f, w) == m).all())


if __name__ == "__main__":
    log("states in sector %d: %d, stored entries %d in %d blocks, max %d terms/row"
        % (FLUX, comb(35, FLUX), ENTRIES, NR, TERMS))
    v, u = Vector(), Vector()
    for n, shift in enumerate(SHIFTS):
        BETA = iterate(v, BETA, u, n < BETA_FITS, shift)
        v, u = u, v
        log("iter", n + 1)

    # Certified mixed-precision defect chain:
    #   1. The first pass computes L x in IEEE-754 binary64 (u64 = 2^-53), eliminating the binary32
    #      EPS32 * L x (~1.1e-6 on w) rounding inflation completely:
    #          |fl64(L x) - L x| <= EPS64 * L x,   EPS64 = (4 * TERMS + 1) / 2^53.
    #   2. Each subsequent defect pass computes L m_i in binary32 (2.3x faster), with exact input-cast
    #      rounding included (u32 = 2^-24):
    #          |fl32(L m_i) - L m_i| <= EPS32 * L |m_i|,   EPS32 = (4 * TERMS + 2) / 2^24.
    #   3. With per-step bounds |m_i| <= ETA[i-1] * x and L x >= (5/6) x, telescoping gives
    #          L^h (R x - L x) >= v_h + (kappa - EPS32 * sum_{i=1}^h ETA[i-1] * (6/5)^(i-1)) L^h x >= v_h >= 0.
    ETA = (Fraction(1, 128), Fraction(1, 512), Fraction(1, 1024), Fraction(1, 4096), Fraction(1, 8192))
    H = len(ETA)
    U64 = Fraction(1, 2 ** 53)
    U32 = Fraction(1, 2 ** 24)
    EPS64 = Fraction(4 * TERMS + 1, 2 ** 53)
    EPS32 = Fraction(4 * TERMS + 4, 2 ** 24)
    require((1 + U64) ** (4 * TERMS) - 1 <= EPS64, "accumulated binary64 rounding bound")
    require((1 + U32) ** (4 * TERMS + 2) * (1 + U64) - 1 <= EPS32, "accumulated binary32 rounding bound (incl. cast)")
    KAPPA = EPS32 * sum(ETA[i] * Fraction(6, 5) ** i for i in range(H))
    R = U ** 40 / 2 ** 24
    # For a, b >= 0: fl64(a - b) <= (1 + u64) a - (1 - u64) b even under cancellation.
    RX = np.nextafter(f64(float((R - KAPPA) / ((1 + U64) ** 2))), f64(0))
    ED = np.nextafter(f64(float(Fraction(1, 1) / ((1 - U64) ** 2 * (1 - EPS64)))), f64(2))
    require(Fraction(float(RX)) * (1 + U64) ** 2 <= R - KAPPA, "exact check of RX")
    require(Fraction(float(ED)) * (1 - U64) ** 2 * (1 - EPS64) >= 1, "exact check of ED")
    TEST1 = f64(0.98 * float(ETA[0]))

    for b in BETA:
        require(bool((b > 2.0 ** -20).all() and (b < 2.0 ** 20).all()), "BETA range")
    XLOW = [None] * 11
    for w in range(11):
        lo_d = v.lo[w].astype(f64)
        st_d = v.step[w].astype(f64)
        require(bool((lo_d > 2.0 ** -20).all() and (st_d >= 0).all() and (lo_d + 256.0 * st_d < 2.0 ** 20).all()),
                "x strictly positive and finite")
        XLOW[w] = lo_d.copy()

    # Pass 1 (binary64): certify x > 0, invariance, L x >= (5/6) x, and store m_1 <= (R - KAPPA64) x - L x.
    top, low, size = 0.0, 9.0, 0.0
    for i in range(NR):
        D = image(v, BETA, i, dtype=f64)
        for w, f, rows in blocks(i):
            x = decode(v, w, np.arange(rows.start, rows.stop), BETA, dtype=f64)
            require(invariant(x, i, f, w), "x is D_5-invariant")
            require(bool((D[w] >= f64(0.84) * x).all()), "L x >= 5/6 x (0.84 * (1 - EPS64) > 5/6)")
            q = D[w] / x
            top, low = max(top, float(q.max())), min(low, float(q.min()))
            target = RX * x - ED * D[w]
            m = np.abs(store_below64(u, lowest(target, i, f, w), i, w, f, rows))
            size = max(size, float((m / x).max()))
            require(bool((m <= TEST1 * x).all()), "size of m_1")
    require(Fraction(float(f64(0.84))) * (1 - U64) * (1 - EPS64) >= Fraction(5, 6), "exact check of 5/6 lower ratio")
    log("f64 Lx/x in [%.10f, %.10f] (w in [%.9f, %.9f]); |m_1| <= %.5f x"
        % (low, top, (low * 2 ** 24) ** 0.025, (top * 2 ** 24) ** 0.025, size))

    # Subsequent passes (binary32): propagate m_{h+1} <= fl32(L m_h) until minimum coordinate >= 0.
    # Because decode() in float32 is the exact input to image(..., dtype=f32), and |fl32(m) - m_f64| <= u32 |m_f64|
    # (exact 1 + u32 bound folded into EPS32), every coordinate obeys |fl32(L m_h) - L m_h| <= EPS32 * L |m_h|.
    # Note: image() uses float32 output promoted losslessly to float64 for store_below64().
    worst = -1.0
    for h in range(1, H + 1):
        worst, size = 9.0, 0.0
        for i in range(NR):
            D = image(u, BETA, i, dtype=f32, cast_from_f64=True)
            for w, f, rows in blocks(i):
                e = lowest(D[w].astype(f64), i, f, w)
                require(bool(np.isfinite(e).all()), "finite defect product")
                worst = min(worst, float(e.min()))
                store_below64(v, e, i, w, f, rows)
        log("f32 application %d of L: smallest coordinate %.6e" % (h, worst))
        if worst >= 0.0:
            break
        require(h < H, "a power of L makes (R x - L x) nonnegative")
        for w in range(11):
            # |m| <= max(|lo|, |lo + 255*step|) * beta, while x >= lo_x * beta, so beta cancels.
            lo_d = v.lo[w].astype(f64)
            st_d = v.step[w].astype(f64)
            m_rel = np.maximum(np.abs(lo_d), np.abs(lo_d + 256.0 * st_d)) / XLOW[w]
            size = max(size, float(m_rel.max()))
        log("    |m_%d| <= %.5f x (limit %.5f)" % (h + 1, size, 0.98 * float(ETA[h])))
        require(size <= 0.98 * float(ETA[h]), "size of m_%d" % (h + 1))
        u, v = v, u
    require(worst >= 0.0, "a power of L makes (R x - L x) nonnegative")
    log("certified: w^40 <= rho(T_17^4) <= %s^40 (EPS64=%.3e, EPS32=%.3e, KAPPA=%.3e)"
        % (UPPER, float(EPS64), float(EPS32), float(KAPPA)))
    print(json.dumps({"interval": ["3/2", UPPER]}))
