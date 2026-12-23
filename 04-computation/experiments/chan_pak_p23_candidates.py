"""Exact integer decoder for the six-site Chan-Pak block and its mirror."""
from math import isqrt
from chan_pak_uniform_window import lower


def center(m, a):
    return lower(a, m-a)-33*(m-2*a)


def solve(m, left, right, target):
    """Return (a,b,offset) or None for a nonempty interval of smaller addresses."""
    base = center(m, right)-1280*right*(m-right)
    disc = max(0, m*m-((target-1-base)//320))
    x = max(left, min(right, (m-isqrt(disc))//2))
    # Nearest proxy value occurs among the two neighbors of the real root.
    a = min(range(max(left, x-1), min(right, x+1)+1),
            key=lambda t: abs(base+1280*t*(m-t)-(target-1)))
    s, d = center(m, a), m-2*a
    for u, v, h in ((a, m-a, s+33*d), (m-a, a, s-33*d)):
        if target-h in (0, 2):
            return u, v, target-h
    return None


def prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n)+1))


def replay():
    tests = 0
    for m in range(3, 256, 2):
        D = 2
        while (m+1) % D == 0:
            for first in range(0, m//2+1, D):
                left, r = max(1, first), min(first+D-1, m//2)
                last = -1
                for a in range(left, r+1):
                    b, d = m-a, m-2*a
                    assert ((a ^ b)+1) % D == 0
                    if a < r:
                        h = (a+1) & -(a+1)
                        e = ((a//(2*h)) & 1)-(((b-1)//(2*h)) & 1)
                        jump = (1280-29)*(d-1)+87*((d-1)//(2*h))-29*e
                        assert center(m, a+1)-center(m, a) == jump
                    for u, v in ((b, a), (a, b)):
                        y = lower(u, v)
                        assert y > last and solve(m, left, r, y-1) is None
                        last = y+2
                        for s in (0, 2):
                            assert solve(m, left, r, y+s) == (u, v, s)
                            tests += 1
            D *= 2
    for k in (13, 61, 127, 1024):
        m = (1 << k)-1
        for a in (1, 9, m//3, m//2-1, m//2):
            for u in (a, m-a):
                for s in (0, 2):
                    assert solve(m, 1, m//2, lower(u, m-u)+s) == (u, m-u, s)
    assert lower(10, 13)+2 == 7*24907 and prime(24907)
    assert lower(13, 10)+2 == 174151
    assert lower(12, 115) == 1811507 == 7*258787-2
    assert prime(1811507) and prime(258787)
    assert lower(768, 29)+2 == 28761401 and prime(28761401)
    assert lower(440, 357)+2 == 7*28761401
    print(tests, "small exact hits recovered, long and prime cases passed")


if __name__ == "__main__":
    replay()
