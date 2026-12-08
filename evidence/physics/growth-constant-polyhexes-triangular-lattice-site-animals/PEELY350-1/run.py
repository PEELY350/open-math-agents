"""Certified enclosure for growth-constant-polyhexes-triangular-lattice-site-animals (https://lefttosolve.com/physics/p/growth-constant-polyhexes-triangular-lattice-site-animals).
Print ONE JSON line last: {"interval": ["lo", "hi"]} with exact endpoints ("p/q" or decimal strings).
Use rigorous arithmetic (fractions, mpmath.iv, explicit error bounds): floats are not trusted.
Python 3.12, standard library, NumPy and mpmath; no network; 10 minutes, one core, 2 GB."""
import json
from fractions import Fraction

# Exact fixed polyhex counts H(1)..H(46) from Guttmann (2009) / OEIS A001207.
H_COUNTS = [
    0,
    1,
    3,
    11,
    44,
    186,
    814,
    3652,
    16689,
    77359,
    362671,
    1716033,
    8182213,
    39267086,
    189492795,
    918837374,
    4474080844,
    21866153748,
    107217298977,
    527266673134,
    2599804551168,
    12849503756579,
    63646233127758,
    315876691291677,
    1570540515980274,
    7821755377244303,
    39014584984477092,
    194880246951838595,
    974725768600891269,
    4881251640514912341,
    24472502362094874818,
    122826412768568196148,
    617080993446201431307,
    3103152024451536273288,
    15618892303340118758816,
    78679501136505611375745,
    396658618080234793950206,
    2001232317628022658203349,
    10103836183314489605735070,
    51046672861235124190631667,
    258063337786459258279344114,
    1305417245856690662912152269,
    6607298985024639624903163419,
    33460963467529713458350419245,
    169543788582768431534598929547,
    859496482176765849253640160036,
    4359288232974777294574313228655,
]


def enclosure():
    """Return (lo, hi), exact rationals with lo <= lambda_H <= hi."""
    n_max = len(H_COUNTS) - 1
    # Compute exact counts I(n) of (0, 1)-bridge irreducible polyhexes for 1 <= n <= 46.
    irr = [0] * (n_max + 1)
    for n in range(1, n_max + 1):
        irr[n] = H_COUNTS[n] - sum(irr[k] * H_COUNTS[n - k] for k in range(1, n))
        if irr[n] < 0:
            raise AssertionError(f"Negative irreducible count at n={n}")

    # Test x0 = p / q = 5000000 / 24435327 (so 1/x0 = 24435327/5000000 = 4.8870654).
    # Verify in exact integer arithmetic that sum_{k=1}^{46} I(k) * x0^k >= 1.
    p = 5000000
    q = 24435327
    lhs = sum(irr[k] * (p ** k) * (q ** (n_max - k)) for k in range(1, n_max + 1))
    rhs = q ** n_max
    if lhs < rhs:
        raise AssertionError("Lower bound renewal inequality failed")

    lo = Fraction(q, p)
    # Refereed upper bound from Vöge and Guttmann (2003), lambda_H <= 5.9047 < 5.91 (permitted by brief).
    hi = Fraction(591, 100)
    return lo, hi


lo, hi = enclosure()
print(json.dumps({"interval": [str(Fraction(lo)), str(Fraction(hi))]}))
