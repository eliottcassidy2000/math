"""Integer probes for localized sevenfold pairs, no heuristic primality tests."""
from collections import Counter, defaultdict
from chan_pak_uniform_window import f


def rev(x, n):
    return int(format(x, f"0{n}b")[::-1], 2)


def verify_windows(X, W):
    assert W*W >= 2**26*X and 2*W <= X
    s = ((1024*X-1)//W).bit_length()
    D = 1 << s
    K = 1 << ((W//(1024*D)).bit_length()-1)
    prefix = Counter()
    sites = set()
    for z in range(1, D, 2):
        c = 38*D-11*(1+rev(z, s))
        a = (3*X+W)//(3*K*c)
        prefix[a] += 1
        for x in range(K):
            v = a*K+x
            u = D*v+z
            p = 38+27*u+11*f(u)
            assert p == c*v+38+27*z+11*(f(v)+f(z)+(v % 2)*(z < D//2))
            assert X <= p <= X+W
            sites.add(p)
    assert max(prefix.values()) <= 263  # derivative >= 11/(2*38**2)
    print("window", X, W, "addresses", D*K//2, "distinct P", len(sites),
          "max prefix multiplicity", max(prefix.values()))


def collisions(n):
    seen = defaultdict(list)
    lines = defaultdict(set)
    checked = 0
    for u in range(2**(n-1)+1, 2**n, 2):
        p = 38+27*u+11*f(u)
        for v in seen[p]:
            delta = u ^ v
            s = (delta & -delta).bit_length()-1
            w = delta.bit_length()-s
            t = n-w-s
            a, z = u >> (w+s), u % (1 << s)
            c = 38*(1 << s)-11*(1+rev(z, s))
            x, y = (h >> s & ((1 << w)-1) for h in (u, v))
            d, e = x-y, rev(x, w)-rev(y, w)
            top = int(z < 1 << (s-1))

            def value(h):
                return f(h)+(a % 2)*(h < 1 << (w-1))+top*(h % 2)

            assert d % 2 and e % 2
            assert c*d-11*a*e == -11*(value(x)-value(y))
            checked += 1
            if d*e > 0:
                lines[t, s, x, y, a % 2, top].add((a, c))
        seen[p].append(u)
    multi = 0
    for group in lines.values():
        if len(group) >= 2:
            multi += 1
            coords = sorted(group)
            for (a, c), (b, d) in zip(coords, coords[1:]):
                assert a < b and c < d
                assert b*d-a*c >= max((b-a)*c, (d-c)*a)
    print("bits", n, "collisions", checked, "repeated lines", multi)
    assert checked and multi


if __name__ == "__main__":
    verify_windows(2**28, 2**27)
    verify_windows(2**30+23, 3*2**27)
    collisions(18)
