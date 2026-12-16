"""Exact binary ranks of the two center current matrices. Python 3.10+."""


def require(ok):
    if not ok:
        raise ArithmeticError("rank check failed")


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            k = row.bit_length()
            if k not in basis:
                basis[k] = row
                break
            row ^= basis[k]
    return len(basis)


def sample(n):
    h = 4*n
    zero = n+3
    rows = []
    center = 0
    a = 1
    for t in range(2*h + 3*n + 3):
        center |= ((a >> t) & 1) << t
        if t <= n+1:
            rows.append(a << (zero-t))
        a = (a << 2) ^ (a | (a << 1))

    def prop(mixed):
        z = 1 << zero
        result = []
        for _ in range(n+2):
            result.append(z)
            z = z ^ (z >> 1) ^ (0 if mixed else (z << 1))
        return result

    q, p = prop(False), prop(True)

    def fold(row, kernel):
        return sum(((row & x).bit_count() & 1) << j for j, x in enumerate(kernel))

    def current(t, kernel):
        return ((center >> (h+t)) & ((1 << (n+2))-1)) ^ fold(rows[t], kernel)

    c = [current(t, q) for t in range(1, n+2)]
    u = [current(t, p) for t in range(n+1)]
    for mixed, matrix, kernel in [(False, c, q), (True, u, p)]:
        diff = []
        for i in range(n):
            a = rows[i + int(not mixed)]
            particles = ((~a if mixed else a) & (a >> 1))
            v = (matrix[i] >> 1) ^ matrix[i+1]
            v &= (1 << (n+1))-1
            require(v == fold(particles, kernel[:n+1]))
            diff.append(v)
        require(rank(diff) == n)

    # Independently propagate the one-sided kernel through the wrap at h.
    step = 1 << zero
    masks = []
    for s in range(2*h + 2*n):
        if h <= s < h+2*n or 2*h <= s:
            masks.append(step)
        step ^= step >> 1
    require(masks[:2*n] == masks[2*n:])
    delta = []
    for t in range(n):
        x, y = (fold(rows[t], part) ^ ((center >> (t+r)) & ((1 << (2*n))-1))
                for r, part in [(h, masks[:2*n]), (2*h, masks[2*n:])])
        require(x ^ y == (((center >> (h+t)) ^ (center >> (2*h+t))) & ((1 << (2*n))-1)))
        delta.append(x ^ y)
    # Long dyadic duration pairs, with reference column subtracted.
    offsets = [1 << i for i in range(n.bit_length())]
    for i, t in enumerate(offsets):
        d = (c[t-1] >> 1) ^ c[t]
        sample_row = sum((((d >> j) ^ d) & 1) << k for k, j in enumerate(offsets))
        require(sample_row >> i == 1)

    # Fold Q^s at distance H. For k=4 and 5, Q^(kH+s) differs
    # only at these two multiples of H within the support in use.
    power = 1 << h
    edges = []
    for s in range(h):
        if s >= h-n:
            edges.append(((power >> (2*h-zero)) ^ (power << zero))
                         & ((1 << (2*zero+1))-1))
        power ^= (power << 1) ^ (power >> 1)
    for t in range(2, n, 2):
        for b in range(t, n, 2):
            require((rows[t] & edges[1-b]).bit_count() % 2 == (t == b))

    print(n, rank(c), rank(u), rank(delta))


if __name__ == "__main__":
    for i in range(1, 10):
        sample(1 << i)
