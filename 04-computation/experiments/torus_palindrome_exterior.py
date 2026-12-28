"""Exact arithmetic checks of the palindrome crossing. No tiling totals."""
from fractions import Fraction as F
from functools import reduce
from math import gcd, isqrt
from torus_exterior_hits import C, FULL, join, word, port

raw = [join(C, word(8, 15)), join(word(8, 234), FULL)]
wrap = [reduce(join, (word(1, 0), x, word(1, 0))) for x in raw]


def reverse(z, n):
    assert 0 <= z < 1 << n
    return int(format(z, f"0{n}b")[::-1], 2)


def mirror_choices(w, length):
    """Find one low-bit representative per attainable residue."""
    values = {0: 0}
    for j in range(length):
        weight = (1 << (length+j)) + (1 << (length-1-j))
        for r, x in list(values.items()):
            values.setdefault((r+weight) % w, x+(1 << j))
        if len(values) == w//gcd(3, w):
            break
    assert set(values) == set(range(0, w, gcd(3, w)))
    for r, x in values.items():
        assert ((x << length) + reverse(x, length)) % w == r
    return values


def congruences(terms):
    x, y = 0, 1
    for r, q in terms:
        x += (r-x)*pow(y, -1, q) % q * y
        y *= q
    return x


def check(bit):
    # Small-modulus instance of the real and congruence argument.
    # Left coefficients are formal, all right profiles are certified.
    a, c = 23, 26
    d, B = 65**2, 7
    prefix = reduce(join, [word(10, 702), raw[1], wrap[0], word(1, 1)])
    assert prefix[0] == d and prefix[4] == 0
    alpha = prefix[2]*pow(prefix[1], -1, d) % d
    assert gcd(a*alpha+2*c, d) == 1
    low = C
    high = C[:-1]+(42,)
    profiles = [reduce(join, [prefix, raw[bit]]+[low]*(12-i)+[high]*i)
                for i in range(B)]
    g, M, P, Q, *_ = profiles[0]
    assert all(body[:4] == (g, M, P, Q) for body in profiles)
    r1, r2 = 300, 205
    U, L = 1 << r1, 1 << r2
    C0 = F(P*a+2*c*M, g*a)
    x0, y0 = F(49*U, 13), C0*L
    R = y0+L//2
    assert 55*U < 13*R < 56*U
    target = round(13*a*g*R**2)
    target += (congruences([(1, 10), (a+2*c, 7),
                            ((a*alpha+2*c)*49*M*U*L, 13)])-target) % (10*7*13)
    assert abs(target-13*a*g*R**2) < 1000
    vclass = congruences([(target*pow(2*c, -1, a), a), (1, B),
                           (target*pow(a*alpha+2*c, -1, d), d)])
    W = 3*a*B*d//13
    vstart = 49*M*U*L+13*(g+Q)
    assert (vclass-vstart) % 13 == 0
    z0 = (vclass-vstart)//13 * pow(M, -1, W//3) % (W//3)
    width = 36
    step = 1 << width
    choices = mirror_choices(W, width)
    assert len(choices) == W//3
    H = 2**60
    m = int(2*R-x0-y0)-1
    while (m+1) % H or (L*(m+1)-1-z0) % 3 or x0+y0+m+1 < 2*R:
        m += H-((m+1) % H)
    for j in range(512, 1025):
        line = m+3*H*j
        A = x0+y0+line+1
        delta = A*A-4*R*R
        root = (A-isqrt(int(delta)))/2-x0-1
        if H//5 < root % H < 4*H//5:
            break
    else:
        raise AssertionError("no interior crossing")
    start = (root//H)*H
    assert (line+1) % H == 0
    obs = set()

    def endpoint(i):
        u = start+i*step
        v = line-u
        base = L*u+L-1-reverse(v, r2)
        assert (base-z0) % 3 == 0
        key = (z0-base)*pow(L//step, -1, W) % W
        u += choices[key]
        v = line-u
        z = L*u+L-1-reverse(v, r2)
        assert 0 <= u < U and 0 <= v < L and (z-z0) % W == 0
        suffix = word(r1+r2, z)
        vals = [port(profile, suffix) for profile in profiles]
        V = vals[0][1]
        assert 55*M*U*L < V < 56*M*U*L and all(w == V for _, w in vals)
        assert (V-vclass) % (a*B*d) == 0
        b = (target-2*c*V)//a
        assert a*b+2*c*V == target and b % B == V % B == 1
        selected = [h for h, _ in vals if (h-b) % B == 0]
        assert len(selected) == 1
        h = selected[0]
        assert (h-b) % (2*B*d) == 0
        error = (h-b)//(2*B)
        assert a*h+2*c*V == target+2*a*B*error
        assert 7*a*h+14*c*V == 7*target+14*a*B*error
        x = x0+u+1-F(reverse(v, r2), L)+(F(g+Q, M)-1)/L
        y = y0+v+1-F(reverse(u, r1), U)-F(1, U)
        obs.add(x+y)
        assert 13*M*L*x == V
        assert F(join(profiles[0], suffix)[2], M*U*L) == y*g/(M*L)-F(2*c, a)
        assert abs(F(a*h+2*c*V, 13*a*g)-x*y) < 5*(r1+r2)
        return error

    left, right = 0, H//step-1
    lo, hi = endpoint(left), endpoint(right)
    assert lo < 0 < hi
    while right-left > 1:
        mid = (left+right)//2
        value = endpoint(mid)
        if value <= 0:
            left, lo = mid, value
        else:
            right, hi = mid, value
    assert len(obs) == 1 and lo < 0 < hi
    assert (hi-lo)*2*B < 100*step*g*isqrt(int(R)*H*j)
    print("raw bit", bit, "line index", j, "bits of scaled target", target.bit_length())
    print("selected quotients", lo//d, hi//d)


if __name__ == '__main__':
    for w in [65, 189, 1597, 3*65**2, 3*7*23*325]:
        print("odd modulus / attainable classes", w, len(mirror_choices(w, 36)))
    check(0)
    check(1)
