"""Check adjacent half counts and the Pascal masks of axes and divisor words."""
from math import prod


def check(condition):
    if not condition:
        raise AssertionError("half-square moment test failed")


def first_moment(points):
    # The parity of binomial(r-1,s) is one exactly for submasks.
    width = 1
    while True:
        table = bytearray(width)
        for r in points:
            table[(r-1) % width] ^= 1
        bit = 1
        while bit < width:
            for i in range(width):
                if i & bit:
                    table[i ^ bit] ^= table[i]
            bit *= 2
        if 1 in table:
            return table.index(1)
        width *= 2
        check(width <= 2*max(points))


def run(factors, k=None):
    m = prod(p**e for p, e in factors.items())
    h = set()
    for x in range(1, m//2+1):
        h.symmetric_difference_update((x*x % m,))
    pairs = {x for x in h if (x+1) % m in h}
    triples = {x for x in pairs if (x-1) % m in h}
    if k is not None:
        check(m == 2**k+1 and len(pairs) == (m-5)//4)
        check(2**(k//2) in triples)
    else:
        check(len(pairs) == (2 if len(factors) == 2 else 0) and not triples)
    rows = []
    for p, e in factors.items():
        step = m//p**e
        shell, top = set(), set()
        strata = [set() for _ in range(e)]
        for x in range(step, m, step):
            if x % p:
                top.add(x)
            u, v = x, 0
            while u % p == 0:
                u //= p
                v += 1
            strata[v].add(x)
            if v % 2 == 0:
                shell.add(x)
        b = (p-1) & -(p-1)
        layers = (e+1)//2
        d = layers & -layers
        i, j = first_moment(top), first_moment(shell)
        check((i, j) == (b-1, (2*d-1)*b-1))
        if e > 1:
            for chosen in range(1, 1 << e):
                levels = [s for s in range(e) if chosen >> s & 1]
                points = set().union(*(strata[s] for s in levels))
                order = next(t for t in range(e)
                             if sum(s & t == t for s in levels) % 2)
                check(first_moment(points) == (order+1)*b-1)
        rows.append((p, i, j))
    print("modulus, pairs, (prime, top, shell)", m, len(pairs), rows)


def split(indices):
    bit = 1 << (max(indices).bit_length()-1)
    return bit, {u for u in indices if u < bit}, {u-bit for u in indices if u >= bit}


def attainable(indices):
    if not indices or indices == {0}:
        return indices
    bit, lower, upper = split(indices)
    return attainable(lower | upper) | {bit+j for j in attainable(lower & upper)}


def first_degree(indices):
    if len(indices) % 2:
        return 0
    bit, lower, upper = split(indices)
    return bit+first_degree(upper) if lower == upper else first_degree(lower ^ upper)


def check_divisors(factors):
    divisors = [1]
    for p, e in factors.items():
        divisors = [d*p**i for i in range(e+1) for d in divisors]
    m = max(divisors)
    b = min((p-1) & -(p-1) for p in factors)
    indices = {d:(d-1)//b for d in divisors}
    seen = set()
    for read in range(1, 1 << (len(divisors)-1)):
        chosen = [d for i,d in enumerate(divisors[:-1]) if read >> i & 1]
        corrected = chosen + ([m] if len(chosen) % 2 else [])
        j = first_degree({indices[d] for d in corrected})
        check(first_degree(set(corrected)) == j*b)
        seen.add(j)
        predicted = j*b-1
        if chosen == [1] and not (m-1) & (m-2):
            check(predicted == m-2)
            continue
        size = 1 << predicted.bit_length()
        check(size <= 1 << 20)
        table = bytearray(size)
        for d in chosen:
            # Odd d permutes each complete low-bit period.
            blocks, tail = divmod(m//d-1, size)
            if blocks & 1:
                for t in range(size):
                    table[t] ^= 1
            for i in range(1, tail+1):
                table[(d*i-1) % size] ^= 1
        bit = 1
        while bit < size:
            for i in range(size):
                if i & bit:
                    table[i ^ bit] ^= table[i]
            bit *= 2
        check(table.index(1) == predicted)
    check(seen == attainable(set(indices.values())) - {0})
    print("modulus, choices, attainable", m, read, sorted(b*j-1 for j in seen))


if __name__ == "__main__":
    run({257:1}, 8)
    run({65537:1}, 16)
    auxiliaries = ({17:1,73:1}, {17:2,41:1}, {17:1,41:1,89:1}, {17:3,73:1})
    for factors in auxiliaries:
        run(factors)
    for factors in ({257:1}, {65537:1}, *auxiliaries, {641:1,6700417:1},
                    {274177:1,67280421310721:1}):
        check_divisors(factors)
