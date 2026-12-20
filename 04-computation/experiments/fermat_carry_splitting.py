"""Collatz projections. Exact raw ranks, physical orbit parity and a folded edge."""
from fermat_phase_corrections import certify, check
from fermat_first_round_rank import cyclic_rank


def bits(indices):
    return sum(1 << i for i in indices)


def xor_product(a, b, m):
    output = 0
    while a:
        output ^= b << ((a & -a).bit_length()-1)
        a &= a-1
    return (output & ((1 << m)-1)) ^ (output >> m)


def branches(n, trace):
    k = 1 << n
    m = (1 << k)+1
    full = (1 << m)-2
    counts = [0]*m
    for r in range(1, m):
        x = (r*r)%m
        counts[x] += 1
        counts[3*pow(4, -1, m)*x % m] += 1
    a = bits(i for i, v in enumerate(counts) if v.bit_count()%2)
    check(a == full)
    b = 1
    while True:
        radius = m//(2*3**b)
        window = bits(range(radius+1, m-radius))
        check(cyclic_rank(window, m)==m-1)
        if 2*3**b>=k+1:
            break
        b += 1
    probes = []
    for s in (1, 2):
        g = 3*pow(2, -s, m)%m
        f = bits(r for r in range(1, m)
                 if ((r-1) ^ (g*r % m-1)).bit_count()%2)
        probes.append(f)
        rank = cyclic_rank(f, m)
        check(rank == f.bit_count() == (m-trace if s==2 else m-2+trace)//2)
        check(rank%(4*k) == 2*k)
        check(xor_product(1 ^ a, f, m) == 0)
        print("index, shift, rank, orbits", n, s, rank, rank//(2*k))
    g1, g2 = probes
    check((g1 ^ g2) == full and xor_product(g1, g2, m) == 0)
    # Hostile controls. Replace the occupied subgroup by one doubling
    # orbit at a time. These are idempotents but need not be tripling-stable.
    if n == 3:
        reps = set(range(1, m))
        while reps:
            r = min(reps)
            orbit = {r*pow(2, i, m)%m for i in range(2*k)}
            reps -= orbit
            test = bits(orbit)
            for f in probes:
                d = xor_product(1 ^ test, f, m)
                check(xor_product(test, d, m)==0)
                check((d.bit_count()//(2*k))%2 ==
                      ((f.bit_count()+(f & test).bit_count())//(2*k))%2)


def folded_edge():
    k, p, q = 32, 641, 6700417
    certify(p)
    certify(q)
    check(p*q == (1 << k)+1 and pow(3, (p-1)//2, p)==p-1)
    L = (1 << k)//(4*k)
    J = 1 + (1 << (k//2))
    z = pow(3, L, p)
    H = {pow(2, i, p) for i in range(2*k)}
    c = next(i for i in range(1, p) if pow(3, i, p) in H)
    check(c==10 and pow(3, c//2, p)*pow(J, -1, p)%p in H)

    def h(y):
        return (q*y-1).bit_count()%2 if y else 0

    def g(y):
        y %= p
        return h(y) ^ h(3*y%p)

    def edge(y):
        return g(z*y) ^ g(J*y)

    for y in range(1, p):
        # The 32 leading fractional bits of y/p.
        check(sum(2*(pow(2, i, p)*y%p) > p for i in range(k))%2 == h(y))
        check(h(2*y%p) != h(y))
        check(sum(g(y*pow(3, i, p)) for i in range(c))%2 == 1)
        word = [edge(y*pow(3, i, p)) for i in range(c)]
        mult = next(s for s in range(c)
                    if sum(v for i, v in enumerate(word) if (s&i)==s)%2)
        check(mult==(c & -c)//2)
    print("F5 fold, G2 and edge",
          ''.join(str(g(3**i)) for i in range(c)),
          ''.join(str(edge(3**i)) for i in range(c)))


if __name__ == "__main__":
    M = 1
    for n in range(1, 11):
        k = 1 << n
        M = M*M - (2 << (k//2))
        if n >= 3:
            check(((1 << k)+1-M)%(8*k) == 4*k)
            if n <= 4:
                branches(n, M)
    folded_edge()
