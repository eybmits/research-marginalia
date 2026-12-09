"""Finite certificates for Haar targets and random 12-qubit Clifford measurements.

Run with Python 3.9+ (standard library). All verification uses integer arithmetic.
Citation for B: Kretschmer et al., arXiv:2509.07255v2, Lemma 11 (moment 5).
"""

from fractions import Fraction
from math import isqrt, prod

D = 4096
SCALE = 1 << 48


def ceil_div(n, d):
    return -(-n // d)


def fourth_root_upper(x):
    """Integer upper bound for SCALE * x**(1/4), checked by powering."""
    n, d = x.numerator * SCALE**4, x.denominator
    root = isqrt(isqrt(n // d))
    return root + (root**4 * d < n)


def cap_points():
    """Upper bounds on all eigenvalue prefix sums, in units of 1/SCALE."""
    d = D
    assert SCALE % d == 0
    # Round up the fifth root by checking the rational inequality directly.
    B = Fraction(39453, 10**7)
    fifth_moment = prod(Fraction(2**j + 1, d + 2**j) for j in range(4))
    assert B**5 >= fifth_moment
    yield 0, 0
    for k in range(1, d + 1):
        mu = Fraction(k, d)
        m2 = mu * Fraction(k + 1, d + 1)
        m3 = m2 * Fraction(k + 2, d + 2)
        m4_upper = Fraction(k*(k+1)*(k+2)*(k+3) + 6*k**3,
                            d*(d+1)*(d+2)*(d+4))
        central = m4_upper - 4*mu*m3 + 6*mu**2*m2 - 3*mu**4
        assert central >= 0
        ky_fan = k*(SCALE // d) + fourth_root_upper(d*central)
        simple_cap = ceil_div(k * B.numerator * SCALE, B.denominator)
        yield k, min(SCALE, simple_cap, ky_fan)


def majorant_segments():
    """Exact (multiplicity, slope) of the upper concave envelope of grid caps."""
    hull = []
    points = list(cap_points())
    for k, y in points:
        while len(hull) >= 2:
            i, u = hull[-2]
            j, v = hull[-1]
            if (v - u) * (k - j) > (y - v) * (j - i):
                break
            hull.pop()
        hull.append((k, y))
    assert hull[0] == (0, 0) and hull[-1] == (D, SCALE)
    result = []
    for (i, u), (j, v) in zip(hull, hull[1:]):
        assert v >= u
        # Check that every cap lies on or below this chord.
        for k, y in points[i:j + 1]:
            assert (y - u) * (j - i) <= (v - u) * (k - i)
        result.append((j - i, Fraction(v - u, (j - i) * SCALE)))
    assert all(a[1] >= b[1] for a, b in zip(result, result[1:]))
    assert sum(length * slope for length, slope in result) == 1
    return result


def g_upper(x):
    """Upper bound in scale units for -ln(1-x/SCALE)-x/SCALE.

    For x >= 0 sum positive terms through order L. The tail from L+1 is at
    most (x/SCALE)**(L+1)/((L+1)*(1-x/SCALE)).
    """
    if x < 0:
        # g(-u) = u - ln(1+u). For 0 <= u < 1 an even alternating
        # partial sum ends on an upper bound. The integer divisions
        # round positive terms up and the magnitude of the negative term down.
        w = -x
        assert w < SCALE
        return (ceil_div(w**2, 2*SCALE) - w**3 // (3*SCALE**2)
                + ceil_div(w**4, 4*SCALE**3))
    assert x < SCALE
    terms = 600
    power = x
    total = 0
    for order in range(2, terms + 1):
        power = ceil_div(power*x, SCALE)
        total += ceil_div(power, order)
    tail = ceil_div(power*x, (terms+1)*(SCALE-x))
    return total + tail


def certify(segments, score, t, shift=Fraction(0)):
    """Lower bound on bits at rational score and shift, with integer tilt t."""
    log_mgf = 0
    for length, slope in segments:
        arg = t * (slope - shift) * SCALE
        # Moving away from zero increases g on both sides. The spectral
        # majorization step used exact equal-sum slopes before this rounding.
        upper = ceil_div(abs(arg.numerator), arg.denominator)
        log_mgf += length * g_upper(upper if arg >= 0 else -upper)
    nats = t*score - Fraction(log_mgf, SCALE)
    assert nats > 0
    # ln(2) = 2 atanh(1/3). Bound the remainder after eight terms geometrically.
    log2_upper = Fraction(693148, 10**6)
    y = Fraction(1,3)
    partial = sum(2 * y**j / j for j in range(1,16,2))
    assert partial + 2*y**17/(17*(1-y*y)) < log2_upper
    return nats / log2_upper


def main():
    segments = majorant_segments()
    # Printed lower bounds are rounded down and asserted as exact rationals.
    cases = [
        (Fraction(362, 1000), 246, 272, 85545, 106787),
        (Fraction(427, 1000), 248, 274, 108709, 132396),
    ]
    for score, t0, ts, base_millibits, shift_millibits in cases:
        for label, shift, t, expected in [
            ("unshifted", 0, t0, base_millibits),
            ("score shifted", (1 + score) / D, ts, shift_millibits),
        ]:
            bits = certify(segments, score, t, shift)
            assert bits >= Fraction(expected, 1000)
            whole, decimals = divmod((1000 * bits).__floor__(), 1000)
            print(f"score={score}, {label}, t={t}: >= {whole}.{decimals:03d} bits")

        # At the score-dependent shift the log terms combine into log2(P).
        # Verify the fixed-width conclusion again without evaluating any logs.
        s = (1 + score) / D
        assert 1 + ts * (s - segments[0][1]) > 0
        witness = prod((1 + ts * (s - slope)) ** length for length, slope in segments)
        floor_bits = shift_millibits // 1000
        assert 2 ** floor_bits < witness < 2 ** (floor_bits + 1)


if __name__ == "__main__":
    main()
