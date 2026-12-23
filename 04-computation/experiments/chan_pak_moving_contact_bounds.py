"""Independent three-gap replay of the central coefficients and binary lifting."""
from collections import Counter
from itertools import product
from random import Random


def check(ok):
    if not ok:
        raise ArithmeticError("moving-mark sanity check failed")


def height(w):
    h = 0
    for edge in (True, False):
        d = {(True, None, False): 1}
        for x in w:
            a, b = divmod(x, 2)
            if not edge:
                a, b = b, a
            nd = Counter()
            for (first, middle, last), z in d.items():
                nd[not a, middle, last] += z
                if a or middle is not None:
                    nd[first, not b, last] += z
                if last or b:
                    nd[first, middle, True] += z
            d = nd
        h += sum(z for (x, y, _), z in d.items() if x and (edge if y is None else y))
    return h


def coef(v, m, h):
    def gain(x):
        y = list(x)
        y[m] += 2
        return height(y)-height(x)
    y = list(v)
    y[m+h] += 2
    return gain(v)-gain(y)


def addr(x):
    return sum(e << i for i, e in enumerate(reversed(x)))


def rev(x):
    return [1-b for b in x[::-1]]


def B(v, i, j):
    t = len(v)//2
    h = j-i
    b = 0
    for k in range(-t, t+1):
        if k < i:
            a = 2**(t+k+h-1)
        elif k == i:
            a = 2**(t+i+h-1)
        elif k < j:
            a = 2**(t+i)*(2*3**(k-i-1)*2**(j-k-1)+(k == j-1))
        elif k == j:
            a = 2**(t+i)
        else:
            a = 2**(t+i+k-j)*(3**(h-1)+1)
        b += (1-v[t+k])*a
    return b


def lifts():
    for t in range(3, 7):
        for v in product(range(2), repeat=2*t+1):
            r = lambda k: 1-v[t+k]
            L = sum((1 << k)*(r(k)+pow(3, -k, 1 << t)*r(-k)) for k in range(1, t))
            T = r(-1)+r(0)+sum((1 << k)*r(k) for k in range(1, t))
            for h in range(2, t):
                e = B(v, 0, h)-B(v, -h, 0)
                check((e+(1 << (t-h))*(3**(h-1)*L+T)) % (1 << t) == 0)
    print("2-adic coefficient formula verified for every central row through radius six")


def paths():
    rng = Random(3157)
    for t in (3, 4, 6, 8, 13, 20):
        for _ in range(10):
            v = [rng.randrange(2) for _ in range(2*t+1)]
            h = rng.randrange(2, t)
            d = {}
            for y, z in product((1, 3, 5, 7), repeat=2):
                w = list(map(int, f'{y:03b}'))+v+rev(list(map(int, f'{z:03b}')))
                d[y, z] = [coef(w, t+3, k) for k in (h, -h)]
            b = B(v, 0, h)-B(v, -h, 0)
            c = B(rev(v), -h, 0)-B(rev(v), 0, h)
            a = (3**(h-1)+1) << (2*t-h+1)
            for (y, z), (k, l) in d.items():
                check(k-l == d[1, 1][0]-d[1, 1][1]+b*(y-1)+c*(z-1))
                for j, g in enumerate((k, l)):
                    b0 = B(v, 0, h) if not j else B(v, -h, 0)
                    c0 = B(rev(v), -h, 0) if not j else B(rev(v), 0, h)
                    def J(y):
                        i,j,k = map(int, f'{y:03b}')
                        return i+(1-i)*j+(1-j)*k+i*(1-j)+2*i*(1-k)+j*(1-k)
                    check(g-d[1,1][j] == a*(y*z-1)+b0*(y-1)+c0*(z-1)
                          +2**(h-1)*(J(y)+J(z)-2*J(1)))
                    check(g-d[y, 1][j]-d[1, z][j]+d[1, 1][j] == a*(y-1)*(z-1))
    print("three-gap checks for mixed and reflected coefficients passed")


def scale():
    rng = Random(4567)
    for n in (120, 140, 200):
        t = 38*n//100
        v = [1]+[rng.randrange(2) for _ in range(2*n-1)]+[0]
        y, z = addr(v[:n]), addr(rev(v[n+1:]))
        selected = [coef(v, n, h) for h in range(t+20, n-19, 2)]
        central = sum(coef(v, n, h) for h in range(-t+1, t) if abs(h) >= 2)
        for i, g in enumerate(selected):
            h = t+20+i*2
            nominal = 2*3**(h-1)*y*z
            check(95*nominal <= (100*g << h) <= 105*nominal)
            check(g > sum(selected[:i])+central)
    check(6**38 < 2**100 and 3**1000 < 6**614)
    check(3**1000 > 2**1583)
    for n in range(6):
        for word in product((0, 2), repeat=n):
            check(height(word+(1, 1, 3, 0))-height(word+(1, 0, 3, 0)) == 2)
    print("outer dominance and rate comparisons passed")


if __name__ == '__main__':
    paths()
    lifts()
    scale()
