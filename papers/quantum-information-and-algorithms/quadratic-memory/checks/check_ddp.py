#!/usr/bin/env python3
"""Replay finite checks for the quadratic directional-derivative manuscript.

Run with Python 3.10+ and the standard library. The worked example uses
an exact success threshold of 5/8.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product


def code_counts(length):
    """Dimension-wise counts in the ordered-basis count, starting with dimension one."""
    count = 1
    counts = [count]
    for i in range(1, length // 2):
        numerator = count * ((1 << (length - 2 * i)) - 1)
        count, remainder = divmod(numerator, (1 << i) - 1)
        assert remainder == 0
        counts.append(count)
    return counts


def enumerate_codes(length):
    """Grow actual isotropic subspaces containing 1, identifying equal spans."""
    ones = (1 << length) - 1
    spaces = {frozenset((0, ones))}
    counts = [len(spaces)]
    even = [v for v in range(1 << length) if v.bit_count() % 2 == 0]
    for _ in range(1, length // 2):
        extensions = set()
        for space in spaces:
            for v in even:
                if v not in space and all((v & w).bit_count() % 2 == 0 for w in space):
                    extensions.add(space.union(v ^ w for w in space))
        spaces = extensions
        counts.append(len(spaces))
    return counts


@lru_cache(maxsize=None)
def type_count(k):
    return sum(code_counts(4 * k))


def ceil_log2(value):
    """Round log2 of a positive rational upward using integer comparisons."""
    p, q = value.numerator, value.denominator
    exponent = p.bit_length() - q.bit_length()
    if exponent >= 0:
        above = p > (q << exponent)
    else:
        above = (p << -exponent) > q
    return exponent + int(above)


def classical_bits(n, bias):
    """Optimize the memory bound exactly over all k, then round to integer bits."""
    assert n >= 2 and 0 < bias <= Fraction(1, 2)
    step = (1 << (n - 1)) * (2 * bias) ** 2
    best_ratio, best_k = Fraction(1), None
    # Self-dual codes alone contribute prod_{j=1}^{2k-1} (2^j+1)
    # to T_k. Thus log2 of the ratio is <= k(n - 2k) for bias <= 1/2.
    # All omitted k give nonpositive lower bounds; m >= 0 automatically.
    for k in range(1, (n + 1) // 2):
        ratio = step ** k / type_count(k)
        if ratio > best_ratio:
            best_ratio, best_k = ratio, k
    return best_k, ceil_log2(best_ratio)


def monomials(x, n):
    """Bit mask of linear and square-free quadratic monomial evaluations."""
    mask = x
    for bit, (i, j) in enumerate(combinations(range(n), 2), n):
        mask |= ((x >> i) & (x >> j) & 1) << bit
    return mask


def energies(functionals, max_k):
    """Split an ordered zero-sum 2k-tuple into two equal-XOR k-tuples."""
    sums = Counter({0: 1})
    for _ in range(max_k):
        longer = Counter()
        for previous, multiplicity in sums.items():
            for v in functionals:
                longer[previous ^ v] += multiplicity
        sums = longer
        yield sum(m * m for m in sums.values())


def column_space(rows, width):
    """Canonical representation by the full set of column linear combinations."""
    span = {0}
    for col in range(width):
        vector = sum(((row >> col) & 1) << i for i, row in enumerate(rows))
        if vector not in span:
            span |= {w ^ vector for w in span}
    return frozenset(span)


def energy_checks(n):
    directions = list(range(1, 1 << n, 2))  # first coordinate equals 1
    D = len(directions)
    k_max = 3
    max_energies = [0] * k_max
    quad_tuples = list(product(range(D), repeat=4))
    largest_type = 0
    for endpoints in product(range(1 << n), repeat=D):
        functionals = [
            monomials(x ^ a, n) ^ monomials(x, n) for a, x in zip(directions, endpoints)
        ]
        counts = list(energies(functionals, k_max))
        assert counts[0] == D
        for k, count in enumerate(counts, 1):
            assert count <= type_count(k) * D ** k
            max_energies[k - 1] = max(count, max_energies[k - 1])

        per_type = Counter()
        # Preserve the endpoint orientation chosen separately for each direction.
        pairs = [(1 | (x << 1), 1 | ((x ^ a) << 1)) for a, x in zip(directions, endpoints)]
        for i, j, l, m in quad_tuples:
            if functionals[i] ^ functionals[j] ^ functionals[l] ^ functionals[m]:
                continue
            rows = pairs[i] + pairs[j] + pairs[l] + pairs[m]
            per_type[column_space(rows, n + 1)] += 1
        assert sum(per_type.values()) == counts[1]
        assert max(per_type.values()) <= D ** 2
        largest_type = max(largest_type, max(per_type.values()))
    print(f"n={n}: {(1 << n) ** D} strategies; max N2,N4,N6={max_energies}; "
          f"largest k=2 type count={largest_type} (bound {D ** 2})")


def main():
    for length in (4, 6, 8):
        counts = enumerate_codes(length)
        assert counts == code_counts(length)
        print(f"Length {length}: codes by dimension={counts}, total={sum(counts)}")
    for n in (2, 3):
        energy_checks(n)

    assert (1 << 830) < type_count(18) < (1 << 831)
    reference = classical_bits(98, Fraction(1, 8))
    assert reference == (18, 844)
    print("n=98, bias=1/8: k=18, integer bits=844")

if __name__ == "__main__":
    main()
