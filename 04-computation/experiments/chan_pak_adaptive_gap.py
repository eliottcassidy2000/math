"""Adaptive fixed-gap alphabet, local sieve data and path checks. Requires PARI/GP."""
from collections import Counter, defaultdict
from functools import reduce
from itertools import product
from math import gcd, isqrt, prod
from operator import xor
from random import Random
from subprocess import check_output

from chan_pak_primitive_port_growth import ONE, join, profile
from chan_pak_splice_direct_dp import board, paths
from chan_pak_prescribed_answer import strong
from chan_pak_spliced_independent_apices import covers

EMPTY = (1, 1, 0, 0, 0, 0, 0)
FOUR = [2, 12, 9, 1]
C = [profile(FOUR, i) for i in range(16)]


def concat(seq):
    # An empty block has no initial vertex. Start at the first genuine
    # letter so the selector product retains its initial-path statistic.
    items = iter(seq)
    acc = next(items, EMPTY)
    for item in items:
        acc = join(acc, item)
    return acc


def chain(x, width):
    assert 0 <= x < 1 << width
    return concat(ONE[x >> i & 1] for i in reversed(range(width)))


def letter(n, i, mask):
    return concat([ONE[mask >> j & 1] for j in range(i)]
                  + [C[mask >> i & 15]]
                  + [ONE[mask >> j & 1] for j in range(i+4, n)])


def row(p):
    g, f, x, q, s, t, e = p
    h = g+x-s-e
    return h-2*x, h+g+s+x, 2*x


def verify_boards():
    # Replace just the internal edges of an ordinary chain by the given board.
    tests = 0
    for a in (FOUR, [2, 4, 1], [6, 12, 24, 17, 3]):
        n = len(a)
        for mask in range(1, 1 << n):
            c = row(profile(a, mask))
            w = [2*(mask >> i & 1) for i in range(n)]+[1]
            for t in (1, 2, 3):
                terminal = [2**t-2**(j+1) for j in range(t)]
                r = board(w, terminal)
                for j in range(n):
                    r[j] = (r[j] >> n << n) | a[j]
                assert strong(r)
                # A chain of t sites gives i**t covers in i ordered slots.
                assert paths(r) == sum(v*i**t for i, v in enumerate(c, 1))
                tests += 1
    print("direct path tests", tests)


def alphabets():
    small = {}
    for p, i, j, q, e in [(10, 16, 2, (91, 109), (0, 0)),
                          (108, 15, 29, (96, 78), (22, 36))]:
        small[p] = (letter(6, 0, i), letter(6, 1, j))
        assert i.bit_count() == j.bit_count()
        assert small[p] == tuple((5, 128, p, v, 0, 5 if p == 10 else 0, w)
                                 for v, w in zip(q, e))
    wide = defaultdict(dict)
    for i, x in product(range(10), range(8192)):
        y = letter(13, i, x)
        assert y[:2] == (5, 16384)
        wide[y[2]][y[3]] = y
    hist = Counter(len(t) for t in wide.values())
    hist[0] = 16384-len(wide)
    assert [hist[i] for i in range(11)] == [14,124,784,2394,4272,4572,3028,1050,138,6,2]
    assert prod(i**v for i, v in hist.items() if i)**100 > 2**(213*len(wide))
    print("wide histogram", sorted(hist.items()))
    return small, {p:tuple(d.values()) for p, d in wide.items()}


def prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p)+1))


def local():
    u, v, w = covers()
    terminals = [(809,17560,177435,240), (215,13568,117*2259,720),
                 (809*u,17560*v,177435*w,240*w)]
    forms = [(a+b,b,-2*a+b+2*(c+i*d)) for a,b,c,d in terminals for i in (0,1)]
    for a, b, c in forms:
        assert (2*a+c) % 5 == 0 and a % 5
    assert 809+17560 == 3**2*13*157 and 215+13568 == 7*11*179
    assert all(a%3 == c%3 == 0 and b%3 for a,b,c in forms[:2])
    a, b, _ = forms[-1]
    assert gcd(a,30*18369*13783) == 1
    assert all(gcd(a,c) == 1 for _,_,c in forms[-2:])
    assert all(a*c != d*forms[-2][2] for d,_,c in forms if (d,c) != (a,forms[-2][2]))
    assert all(gcd(d,beta) == 1 for d,beta,_ in forms[:4])
    assert gcd(a,b) == 17**4*53**2
    assert all(gcd(c,17*53) == 1 for _,_,c in forms[-2:])
    rem = a
    for p in (17,53,11579,529129):
        assert prime(p) and rem % p == 0
        while not rem % p:
            rem //= p
    assert rem < 2**380 < 5000**32
    assert all(gcd(pow(5,i,rem)-1, rem) == 1 for i in range(1,5000))
    for p, t, z in [(7,6,1), (11,5,2), (13,4,1), (157,156,2),
                    (179,89,2), (11579,5789,2), (529129,132282,2)]:
        assert prime(p) and pow(5,t,p) == 1
        assert all(pow(5,t//j,p) != 1 for j in range(2,t+1) if t%j == 0 and prime(j))
        assert sum(1 for a,b,c in forms if not a%p and c%p) == z
    print("six coefficient and order tests OK")
    return forms


def bracket():
    ds = [letter(6,i,15) for i in (0,2)]
    assert ds == [(5,128,108,96,0,0,22), (5,128,108,60,2,0,52)]
    for t in range(1,129):
        left = chain(t,t.bit_length())
        for length in (1,3,5):
            for d in ds:
                y = concat((left,d,chain(0,length)))
                x = (128*t+108) << length
                h = x+(d[3]-128)*t+5*(row(left)[0]+2*t)-d[6]
                assert y[0] == 5 and y[4] == 0
                assert row(y) == (h-2*x,h+5+x,2*x)
                assert (d[3]-128-128*2**length) % 5
    print("same contacts, two bracket placements OK")


def prime_pairs():
    u,v,w = covers()
    assert covers(1) == (7*u,7*v,7*w)
    for t, gap, digits in [(690752,176832728,173),
                           (2148148266,1126248358125968,180)]:
        values = []
        statistics = []
        for i in (0,1):
            if t == 690752:
                tail = join(letter(6,2*(1-i),15),chain(0,1))
            else:
                d = letter(6,i,(16,2)[i])
                tail = concat([d,chain(0,2),d,chain(0,3)])
                s = ("000010","010000")[i]
                contacts = bin(t)[2:]+s+"00"+s+"0000"
                assert "11" not in contacts
                ones = [j for j,b in enumerate(contacts,1) if b == "1"]
                statistics.append((len(ones),reduce(xor,ones)))
            exterior = join(chain(t,t.bit_length()),tail)
            c = row(exterior)
            assert c[2] == 2*gap
            p = sum(a*b for a,b in zip(c,(809*u,17560*v,177435*w)))
            upper = sum(a*b for a,b in zip(c,(809*u,17560*v,177675*w)))
            assert upper-p == 480*w*gap
            assert len(str(p)) == digits
            assert check_output(["gp","-fq","-s","128M"], input=f"print(isprime({p}))\n",
                                text=True).strip() == "1"
            print(t, c, "prime", p)
            values.append(p)
        assert len(set(statistics)) <= 1
        assert values[1]-values[0] == (809*u+17560*v)*(
            36*t+30 if t == 690752 else 9306*t+720)


def decode(x, k, r, small, wide, limits):
    y, j = (x-5**(k+r)*(x&1))//2, k+r
    reverse = [(ONE[x&1],)]
    for w, alphabet, remaining, limit in [(7,small,r,limits[0]),(14,wide,0,limits[1])]:
        f = 1 << w
        for _ in range(limit):
            if j == remaining:
                break
            d = y*pow(5,1-j,f) % f
            if d in alphabet:
                j -= 1
                reverse.append(alphabet[d])
            else:
                d = y*pow(5,-j,f) % f
                reverse.append((chain(d,w),))
            assert (y-5**j*d) % f == 0
            y = (y-5**j*d)//f
        if j != remaining:
            return None
    assert y > 0
    return [(chain(y,y.bit_length()),)]+reverse[::-1]


def test_decode(small, wide):
    rng = Random(480)
    accepted = 0
    for i in range(12):
        x = (1<<2400) + rng.getrandbits(2400)
        choices = decode(x, 3, 3, small, wide, (300,4))
        if choices is None:
            continue
        accepted += 1
        base = [v[0] for v in choices]
        for j, variants in enumerate(choices):
            if len(variants) == 2 and variants[0][1] == 128:
                left = concat(base[:j])
                right = concat(base[j+1:])
                delta = right[0]*(left[2]*(variants[1][3]-variants[0][3])
                                  -left[0]*(variants[1][6]-variants[0][6]))
                changed = concat(base[:j]+[variants[1]]+base[j+1:])
                assert row(changed)[0]-row(concat(base))[0] == delta
        endpoints = set()
        for v in product(*choices):
            y = concat(v)
            assert y[0] == 5**6 and y[2] == x and y[4] == (x&1)*y[0]
            c = row(y)
            height = sum(a*b for a,b in zip(c,(809,17560,177435)))
            assert height not in endpoints
            endpoints.add(height)
    assert accepted >= 1
    print("decoded examples", accepted)


if __name__ == "__main__":
    verify_boards()
    local()
    bracket()
    prime_pairs()
    test_decode(*alphabets())
