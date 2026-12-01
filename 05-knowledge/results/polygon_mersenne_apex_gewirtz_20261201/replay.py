"""Independent exact checks for apex words and the PG(2,4) incidence certificate."""
from itertools import combinations, product


def apex_height(word):
    """Odd cycle count in the one-apex tournament, times two plus one."""
    return 1 + 2 * sum(
        1 << max(0, j-i-2)
        for i in range(len(word)) for j in range(i+1, len(word))
        if word[i] == '0' and word[j] == '1'
    )


def dp(word):
    """Unrestricted directed Hamilton paths, independent of the cycle formula."""
    n = len(word) + 1
    adj = [0]*n
    for i in range(n-1):
        adj[i] = ((1 << (n-1))-1) ^ ((1 << (i+1))-1)
        if word[i] == '0':
            adj[-1] |= 1 << i
        else:
            adj[i] |= 1 << (n-1)
    f = [[0]*n for _ in range(1 << n)]
    for i in range(n):
        f[1 << i][i] = 1
    for mask, row in enumerate(f):
        for i, v in enumerate(row):
            if v:
                free = adj[i] & ~mask
                while free:
                    bit = free & -free
                    f[mask | bit][bit.bit_length()-1] += v
                    free ^= bit
    return sum(f[-1])


def mersenne(p):
    a = p//2 - 1
    return '0'*a + ('101' if p % 2 else '11') + '0'*a + '1'


def plus_even(p):
    k = p//2
    return '0'*(k-1) + '1' + '0'*(2*k-1) + '1' + '0'*(k-1) + '1'


def primitive_apex(u):
    return ''.join('0' if b == '1' else '1' for b in bin(u)[2:]) if u else ''


def k(u):
    return (apex_height(primitive_apex(u))-1)//2


for p in range(4, 130):
    word = mersenne(p)
    assert len(word) == p+1 and apex_height(word) == (1 << p)-1
    if p <= 10:
        assert dp(word) == apex_height(word)
    if not p % 2:
        word = plus_even(p)
        assert apex_height(word) == (1 << (2*p-1)) - (1 << (p-1)) + 1
        if p <= 6:
            assert dp(word) == apex_height(word)

for p in range(3, 10):
    t = 1 << (p-1)
    E = 2*t*t-t
    below, above = 0, 10*E
    for u in range(4*t):
        for v in (2*((u+1)//2)+1, 2*((u+1)//2)+2):
            mid = 2*(u*v+k(u)+k(v)+(u+1)//2)+2
            assert mid != E
            if mid < E:
                below = max(below, mid)
            else:
                above = min(above, mid)
    assert (below, above) == (E-t//2, E+5*t//2)
for p in (31, 61):
    t = 1 << (p-1)
    assert apex_height(mersenne(p-1))*apex_height('0'+'1'*p) == 2*t*t-t-1
    print(f'p={p}: lower endpoint {2*t*t-t-1} on {2*p+3} sites')

# GF(4) in the polynomial basis 1,a, with a^2+a+1=0.
def mul(a, b):
    v = (a if b & 1 else 0) ^ ((a << 1) if b & 2 else 0)
    return v ^ 7 if v & 4 else v


def dot(x, y):
    return mul(x[0], y[0]) ^ mul(x[1], y[1]) ^ mul(x[2], y[2])


def norm(v):
    a = next(x for x in v if x)
    return tuple(mul(mul(a, a), x) for x in v)


X = sorted({norm(v) for v in product(range(4), repeat=3) if any(v)})
N = len(X)
assert N == 21
pid = {x: i for i, x in enumerate(X)}
L = [sum(1 << i for i, p in enumerate(X) if dot(l, p) == 0) for l in X]


def mask(coords):
    return sum(1 << pid[norm(x)] for x in coords)


seed = mask([(1,t,mul(t,t)) for t in range(4)] + [(0,0,1),(0,1,0)])
generators = []
for i in range(3):
    for j in range(3):
        if i == j:
            continue
        for a in (1, 2):
            generators.append([pid[norm(tuple(
                x[z] ^ mul(a, x[j]) if z == i else x[z] for z in range(3)
            ))] for x in X])


def act(b, perm):
    return sum(1 << perm[i] for i in range(N) if b >> i & 1)


orbit = [seed]
seen = {seed}
for h in orbit:
    for g in generators:
        q = act(h,g)
        if q not in seen:
            seen.add(q)
            orbit.append(q)
assert len(orbit) == 56
P = [sum(1 << r for r,h in enumerate(orbit) if h >> i & 1) for i in range(N)]
Q = [sum(1 << r for r,h in enumerate(orbit) if not h & line) for line in L]
for typ in (P,Q):
    assert all(a.bit_count() == 16 for a in typ)
    assert all((a & b).bit_count() == 4 for a,b in combinations(typ,2))
for p in range(N):
    for l in range(N):
        assert (P[p] & Q[l]).bit_count() == (0 if L[l] >> p & 1 else 6)
A = [sum(1 << j for j,h in enumerate(orbit) if not h & g) for g in orbit]
for i,j in product(range(56), repeat=2):
    assert (A[i] & A[j]).bit_count() == (10 if i == j else 0 if A[i] >> j & 1 else 2)
print("PG(2,4) exact: 56 hyperovals, 42 pencils, (16,4,0,6), Gewirtz (56,10,0,2)")


def k_fast(u):
    c = a = 0
    for j in range(u.bit_length()-2, -1, -1):
        prev = u >> (j+1) & 1
        if not (u >> j & 1):
            c += a + prev
        a = 2*a + prev
    return c


def inverse(H):
    """All trimmed one-apex words of a prescribed height."""
    if H == 1:
        return ['']
    if H == 3:
        return ['01']
    if H <= 0 or not H & 1:
        return []
    T = H - 1
    out = []
    for n in [T.bit_length(), T.bit_length()+1]:
        l = n//2 + 1
        r = n-l
        for u in range(1 << (l-1), 1 << l):
            ku = k_fast(u)
            v = (T - 2*ku)//u
            if v > 0 and v.bit_length() == r and 2*(ku+k_fast(v)) + u*v + (u&v&1) == T:
                out.append(primitive_apex(u) + bin(v)[2:][::-1])
    return out


small = {}
for n in range(2, 10):
    for bits in product('01', repeat=n-2):
        w = '0' + ''.join(bits) + '1'
        small.setdefault(apex_height(w), set()).add(w)
for h, ws in small.items():
    assert {w for w in inverse(h) if len(w) <= 9} == ws

for H in (2432582681, 5042777503):
    ws = inverse(H)
    assert all(apex_height(w) == H for w in ws)
    assert bool(ws) == (H == 5042777503)
    print(f'one-apex inverse at {H}: {len(ws)} words')

# Exact finite geometry for the rank-8 split-type obstruction.
V = [x for x in product(range(3), repeat=8)
     if next((a for a in x if a), 0) == 1 and sum(bool(a) for a in x) % 3 == 2]
assert len(V) == 1080
rows = [sum(1 << i for i,y in enumerate(V)
            if sum(a*b for a,b in zip(x,y)) % 3 == 0) for x in V]
for i, a in enumerate(rows):
    assert not (a >> i & 1) and a.bit_count() == 351
    for j in range(i):
        assert (a & rows[j]).bit_count() == (126 if a >> j & 1 else 108)
# A^2 = 243 I + 18 A + 108 J. Centered eigenvalues 27 and -9.
assert 1080*9 == 27*(351+9)
print("split rank 8: SRG(1080,351,126,108), Hoffman alpha <= 27")
