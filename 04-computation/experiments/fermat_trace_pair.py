"""Two trace-one lanes for the Fermat ternary read. Standard library only."""
from collections import Counter


def check(ok):
    if not ok:
        raise AssertionError


class Field:
    """For the small certificates, enumerate a primitive binary polynomial."""

    def __init__(self, k):
        q = 1 << k
        for f in range(q+1, 2*q, 2):
            logs, powers = [-1]*q, []
            a = 1
            while a and logs[a] < 0:
                logs[a] = len(powers)
                powers.append(a)
                a <<= 1
                if a >= q:
                    a ^= f
            if len(powers) == q-1 and a == 1:
                self.f, self.log, self.exp = f, logs, powers*2
                self.q = q
                return
        raise ValueError(k)

    def mul(self, x, y):
        return self.exp[self.log[x]+self.log[y]] if x and y else 0

    def inv(self, x):
        check(x != 0)
        return self.exp[self.q-1-self.log[x]]

    def square(self, x):
        return self.exp[2*self.log[x]] if x else 0

    def sigma(self, x, j):
        for _ in range(j):
            x = self.square(x)
        return x

    def trace(self, x, j):
        s = 0
        for _ in range(j):
            s ^= x
            x = self.square(x)
        check(s in (0, 1))
        return s


def direct_rank(word, length):
    basis = {}
    for _ in range(length):
        a = word
        while a:
            i = a.bit_length() - 1
            if i not in basis:
                basis[i] = a
                break
            a ^= basis[i]
        word = (word >> 1) | ((word & 1) << (length-1))
    return len(basis)


def cyclic_rank(word, length):
    """length minus multiplicity of X+1, length a power of two."""
    if not word:
        return 0
    if length == 1:
        return 1
    h = length // 2
    a = word & ((1 << h)-1)
    b = word >> h
    if a == b:
        return cyclic_rank(a, h)
    return h + cyclic_rank(a ^ b, h)


def example(n):
    k = 1 << n
    m = k // 2
    q = 1 << k
    Q = 1 << m
    P = q + 1
    N = q // (2*k)
    L = N // 2
    size = q // 4
    field = Field(k)
    mul, inv, sq = field.mul, field.inv, field.square
    tr = lambda x: field.trace(x, m)
    sub = [x for x in range(q) if field.sigma(x, m) == x]
    A = [x for x in sub if tr(x)]
    check(len(A) == Q//2)
    a = next(t for t in A if tr(inv(t)))
    X = a
    Y = sq(inv(a))

    def pair(x):
        c = field.sigma(x, m)
        u = x ^ c
        return (u, mul(mul(x, c), inv(sq(u))))

    def swap(y):
        u,w = y
        return w,sq(u)

    def h(y):
        u,w = y
        return mul(u, inv(1 ^ u ^ mul(sq(u), w)))

    def first(y):
        z = h(y)
        return y[0] ^ z ^ sq(z)

    def phi(y):
        return first(y), first(swap(y))

    def read(y):
        return tr(h(y)) ^ tr(h(swap(y)))

    def twisted(y, b):
        for _ in range(b % k):
            y = swap(y)
        return y

    check([w for w in A if first((X,w)) == first((X,Y))] == [Y])
    all_pairs = {(u,w) for u in A for w in A}
    steps = {y: phi(y) for y in all_pairs}
    check(set(steps.values()) == all_pairs)

    # Y_i = zeta^i+zeta^(-i). A root of Y^2+cY+1 with c=1/x
    # has order P in these positive cases.
    x = next(x for x in range(q) if field.trace(x,k))
    c = inv(x)
    ysum = [0,c]
    for _ in range(P-1):
        ysum.append(mul(ysum[-1], c) ^ ysum[-2])
    check(ysum[-1] == 0 and all(ysum[1:-1]))
    xs = [0] + [inv(y) for y in ysum[1:-1]]
    counts = Counter()
    for i in range(1, P//2+1):
        x = xs[i]
        check(field.trace(x, k) == 1)
        y = pair(x)
        counts[y] += 1
        check(swap(y) == pair(xs[((1+Q)*i)%P]))
        check(phi(y) == pair(xs[(3*i)%P]))
        check((first(y) == y[0]) == (mul(x,field.sigma(x,m)) == 1))
        check((phi(y)[1] == y[1]) == (mul(1^x,field.sigma(1^x,m)) == 1))
        check(field.trace(inv(1^x),k) == tr(h(y)))
        check(sq(x) == xs[2*i])
        check(mul(mul(x,sq(x)),inv(sq(1^x))) == xs[(3*i)%P])
    check(set(counts) == all_pairs and set(counts.values()) == {2})

    if n == 3:
        # Direct Fourier sums. Group equal values at opposite exponents.
        for i in range(1, P//2+1):
            fg = fp = 0
            for r in range(1,P//2+1):
                add = ysum[(3*i*r)%P]
                if 3*r > P:
                    fg ^= add
                if ((r-1) ^ (3*r%P-1)).bit_count() % 2:
                    fp ^= add
            check(fg == mul(xs[i], inv(1 ^ xs[i])))
            check(fp == tr(h(pair(xs[i]))))

    # Direct powering of the pair permutation, independent of zeta.
    jump = steps
    for _ in range(L.bit_length()-1):
        jump = {y: jump[jump[y]] for y in jump}
    t = 3*k//4 + ((-(3**m-1)//(2*k))-1)//2
    check(all(jump[y] == twisted(y,2*t+1) for y in jump))
    seed = (inv(a),a)
    check(twisted(seed,1) == (X,Y))
    check(steps[seed] == (Y,a))
    check(jump[seed][0] == steps[jump[seed]][0] == field.sigma(a,t%m))
    seen = set()
    parity = 0
    for y in all_pairs:
        if y in seen:
            continue
        parity ^= read(y)
        cycle = {twisted(y,r) for r in range(k)}
        check(len(cycle) == k and not seen.intersection(cycle))
        check(all(read(z) == read(y) for z in cycle))
        seen.update(cycle)
    check(parity == 1 and len(seen) == size)
    orbit = []
    for _ in range(size):
        orbit.append(seed)
        seed = steps[seed]
    check(set(orbit) == all_pairs)
    readout = sum(read(y) << j for j,y in enumerate(orbit[:L]))
    check(direct_rank(readout,L) == L)

    # Order the dual chain from degree k downwards. Independent tests
    # form the actual orbit word, then take the rank of its shifts.
    columns = []
    line = {y:tr(mul(a,y[0])) for y in all_pairs}
    for d in range(k,0,-1):
        word = sum(line[y] << j for j,y in enumerate(orbit))
        columns.append(word)
        check(cyclic_rank(word,size) == (0 if d == 1 else 1+(d-2)*L))
        line = {y:line[y] ^ line[swap(y)] for y in all_pairs}
    if n == 3:
        for mask in range(1<<k):
            word = 0
            for i, col in enumerate(reversed(columns)):
                if mask >> i & 1:
                    word ^= col
            d = mask.bit_length()
            check(direct_rank(word,size) == (0 if d <= 1 else 1+(d-2)*L))
    print('n', n, 'primitive polynomial', hex(field.f), 'pairs', size,
          'rank at minimum nonconstant degree', 1+L, 'rank of difference', L,
          'maximum linear rank', 1+(k-2)*L)


if __name__ == '__main__':
    for n in (3,4):
        example(n)
    R = 11167360
    check(pow(3,R,2**32+1) == 1 and R < 2**25)
    print('n 5 common period bound', R, '<', 2**25)
