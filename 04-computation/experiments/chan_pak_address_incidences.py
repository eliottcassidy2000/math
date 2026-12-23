"""A three-step exact descent and independent tests of the address dictionary."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from functools import lru_cache
from math import gcd, isqrt

# Level, increment, A, z, S, h, k, win mask, reversed ordinary-pair mask.
ROWS = [
    (0, 0, 15, 9, 512, 1, 1, 0, 0),
    (0, 2, 3, 8, 1280, 35, 59, 320, 17180524544),
    (1, 0, 3, 2, 340, 85, 157, 508, 4563406848),
    (1, 2, 17, 5, 480, 3, 13, 96, 17179869184),
    (2, 0, 17, 4, 4080, 425, 3387, 311, 34376517664),
    (2, 2, 5, 1, 1734, 413, 815, 508, 19328931840),
    (3, 0, 15, 0, 4913, 201, 2801, 38, 4571791368),
    (3, 2, 15, 0, 4913, 267, 3727, 263, 4295368704),
]


def check(value, context):
    if not value:
        raise ArithmeticError(context)


def P(x):
    v = 0
    while x:
        x, bit = divmod(x, 2)
        v += bit*(x+x%2)
    return v


def ordinary(mask):
    rows = [0]*9
    p = 0
    for i in range(9):
        for j in range(i+1, 9):
            u, v = (j,i) if (mask >> p & 1) else (i,j)
            rows[u] |= 1 << v
            p += 1
    return rows


def board(n, tags, mask):
    # Sites of C, binary prefix, distinguished vertex last.
    digits = list(map(int, bin(n)[2:])) if n else []
    r = 9+len(digits)
    rows = ordinary(mask)
    for i, d in enumerate(digits, 9):
        rows.append(511 | ((1 << r)-(2 << i)))
        tags |= d << i
    for i in range(r):
        if not (tags >> i & 1):
            rows[i] |= 1 << r
    return rows+[tags]


def steps(rows):
    @lru_cache(None)
    def paths(first, rest):
        if not rest:
            return 1
        v = rows[first] & rest
        count = 0
        while v:
            b = v & -v
            v -= b
            count += paths(b.bit_length()-1, rest-b)
        return count
    return paths


def full(rows, strong=False):
    if strong:
        reach = [r | (1 << i) for i,r in enumerate(rows)]
        for i in range(len(rows)):
            for j,v in enumerate(reach):
                if (v >> i & 1):
                    reach[j] |= reach[i]
        check(all(v == (1 << len(rows))-1 for v in reach), rows)
    f = steps(rows)
    n = len(rows)
    h = sum(f(i,(1 << n)-1-(1 << i)) for i in range(n))
    f.cache_clear()
    return h


def profile(tags, mask):
    a = ordinary(mask)
    starts = steps(a)
    ends = steps([511 ^ (1 << i) ^ v for i,v in enumerate(a)])
    check(any(ends(i,511-(1 << i)) for i in range(9) if not (tags >> i & 1)), tags)
    t = 0
    for s in range(1,512):
        rest = 511 ^ s
        one = sum(ends(i,s-(1 << i)) for i in range(9) if (s & ~tags) >> i & 1)
        two = int(rest == 0) + sum(starts(i,rest-(1 << i)) for i in range(9) if rest >> i & 1)
        t += one*two
    h = full(a)
    return h+t, h, full(board(0,tags,mask))


def descent():
    for i,d,A,z,S,h,k,tags,mask in ROWS:
        check(profile(tags,mask) == (S,h,k), (i,d))
        check(S*A == 15*17**i*(1 << z) and k-h*P(A) == d-13, (i,d))
        check(z <= 4*(3-i), z)
        check(full(board(2*A,tags,mask), True) == 2*A*S+d-13, (i,d))
    for m in (1,2,13,17,64,500):
        result = {}
        for i,d,A,z,S,h,k,tags,mask in ROWS:
            n = A << (m+4*(3-i)-z)
            x = k+S*n-h*P(n)
            check(x == (15*17**i << (m+4*(3-i)))+d-13, x)
            result[i,d] = x
            check(k+S*2*n-h*P(2*n) == 2*x+13-d, ('doubling',i,d))
        for j in (3,2,1):
            check(17*result[j-1,0] == 16*result[j,0]-13, (j,m))
            check(17*result[j-1,2] == 16*result[j,2]-13+2, (j,m))
        if m == 1:
            print('first descent', [result[j,0] for j in (3,2,1,0)])


def incidence_test():
    sizes = []
    for n in [8,16,32,64,128,256]:
        b = list(range(2,2*n+1,2))
        degree = Counter(len({Fraction(P(x)-P(y),x-y) for y in b if x != y}) for x in b)
        f = len(degree)
        check(max(0,5*f-3*(n-1))**2 <= 2*(n-1)**2, n)
        sizes.append((f,len({23+50*x-9*P(x) for x in b})))
    check(sizes == [(3,8),(7,16),(9,32),(14,64),(25,128),(36,254)], sizes)
    print('distinct degrees and counts', sizes)
    # Distinct slopes survive a sufficiently large prime. Compare the
    # products from all lines and from differentiating the height polynomial.
    b = list(range(2, 129, 2))
    prime = 65537
    for x in b:
        mods = {((P(x)-P(y))*pow(x-y,-1,prime))%prime for y in b if x!=y}
        exact = {Fraction(P(x)-P(y),x-y) for y in b if x!=y}
        check(len(mods)==len(exact), x)
    for u in (0, 1, 2, 50*pow(9,-1,prime)):
        roots = [(u*x-P(x))%prime for x in b]
        disc = 1
        for x,y in combinations(b,2):
            disc = disc*((x-y)*u-P(x)+P(y))**2 % prime
        check((disc==0) == (len(set(roots))<len(b)), u)
        for i,V in enumerate(roots):
            val,der = 1,0
            for root in roots:
                val,der = val*(V-root)%prime,(der*(V-root)+val)%prime
            check(val==0 and (der==0)==(roots.count(V)>1), (u,i))
    check(161265007-423 == 13*17*729704, 'projection control')


def inverse(T,h,t,e,c):
    """All positive addresses for a row, with no upper height cutoff."""
    g = gcd(h,t)
    if T <= c or (T-c) % g:
        return
    width = max(1, (isqrt(g*(T-c))//t).bit_length())
    m = 1 << width
    step = h//g
    residue = (T-c)//g * pow(t//g, -1, step) % step
    back = pow(m,-1,step)
    for s in range(e, m, 2):
        rev = int(format(s, '0%db' % width)[::-1],2)
        denom = (h+t)*m-h*rev
        delta = T-c-(h+t)*s+h*P(s)
        a = -((-delta)//denom)
        a += ((residue-s)*back-a) % step
        if a < 0 or a*denom-delta > h*(a+1):
            continue
        x = m*a+s
        if x > 0 and c+(h+t)*x-h*P(x) == T:
            yield x


def test_inverse():
    for row in [(9,41,0,23),(9,41,1,21),(219,5062,0,2749),
                (297,297,0,497),(3,1,0,3),(47,2,1,4)]:
        h,t,e,c = row
        brute = {}
        for x in range(1,257):
            if x % 2 == e:
                y = c+(h+t)*x-h*P(x)
                brute.setdefault(y,set()).add(x)
        for y,expected in brute.items():
            check({x for x in inverse(y,*row) if x<=256} == expected, (row,y))
    for y,row,x in [(161265007,(219,5062,0,2749),30882),
                    (164188615,(159,188,0,285),535682),
                    (183288701,(297,297,0,497),379386)]:
        check(x in inverse(y,*row), y)
    check(not list(inverse(161265007,9,41,0,23)), 'wrong address')


def lookup(path,targets):
    with open(path) as data:
        rows = [tuple(map(int, line.split()[1:])) for line in data if line.startswith('row ')]
    check(len(rows)==22734, 'expected --profiles output')
    for T in targets:
        hits = 0
        for i,row in enumerate(rows):
            for x in inverse(T,*row[:4]):
                hits += 1
                if hits == 1:
                    print(T, 'first row index, address, row', i, x, row, flush=True)
        print(T, 'presentations in the positive-prefix menu', hits, flush=True)


if __name__ == '__main__':
    import sys
    descent()
    incidence_test()
    test_inverse()
    if len(sys.argv)>1:
        lookup(sys.argv[1],list(map(int,sys.argv[2:])))
