"""Remark after Theorem S2: if C shifts the Majorana operators, xi_i -> xi_{i+1} (indices mod 2n), the rotations generate only so(2n).
Z is proportional to xi_0 xi_1, so its orbit is {xi_i xi_{i+1}}.  A product of Majorana operators is a bit mask; two products of even
length anticommute iff they share an odd number of Majorana operators.  The Lie algebra is spanned by the closure of the orbit under
products of anticommuting elements; its dimension must be n(2n-1)."""
for n in range(3, 9):
    N = 2*n; O = [1 << i | 1 << (i+1) % N for i in range(N)]; B = set(O); todo = list(O)
    while todo:
        b = todo.pop()
        for a in O:
            if (a & b).bit_count() & 1 and (a ^ b) not in B: B.add(a ^ b); todo.append(a ^ b)
    print(f"n={n}: dimension {len(B)}, n(2n-1) = {n*(2*n-1)}  {'ok' if len(B) == n*(2*n-1) else 'DIFFERENT'};  full unitary group: {4**n-1}")
