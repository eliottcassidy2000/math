"""Finite congruence checks for the complete local formula at five."""
from itertools import product


def allowed(d, t):
    if d % (5**(2*t+1)) == 0:
        return True
    v = 0
    while d % 5 == 0:
        v += 1
        d //= 5
    return v < 2*t and v % 2 == 0 and d % 5 in (1, 4)


def entries(m, x, y, mod):
    return [(m+v) % mod for v in (x, -x-y, y, y-x, 0, x-y, -y, x+y, -x)]


def check(t, precision, e_unit):
    mod = 5**precision
    m = (5**t * e_unit)**2
    sq = {i*i % mod for i in range(mod)}
    ds = {d for d in range(mod) if (m+d)%mod in sq and (m-d)%mod in sq}
    assert ds == {d for d in range(mod) if allowed(d, t)}
    if mod > 625:
        return
    primitive = {(x,y) for x,y in product(ds, repeat=2)
                 if (m%5 or x%5 or y%5) and (x+y)%mod in ds and (x-y)%mod in ds}
    if t == 0:
        assert primitive == set(product(range(0,mod,5), repeat=2))
    else:
        units = {i for i in range(mod) if i%5 in (1,4)}
        pairs = set(product(units, {i for i in ds if i%5 == 0}))
        assert primitive == pairs | {(y,x) for x,y in pairs}
        for x,y in primitive:
            small = x if x%5 == 0 else y
            for k in range(1, precision+1):
                n = 5**k
                assert len(set(entries(m,x,y,n))) == (3 if small%n == 0 else 9)


if __name__ == "__main__":
    for t in range(4):
        for precision in range(2*t+1, 2*t+3):
            for e_unit in (1, 2):
                check(t, precision, e_unit)
    for mod in (5, 25, 125, 625):
        print("modulus and distinct entries for the sharp local example:",
              mod, len(set(entries(25,1,125,mod))))
