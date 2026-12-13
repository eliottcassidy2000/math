"""Exact arithmetic for the ternary exponent orbit on the Petersen dual 3-cover."""
from math import isqrt


class Field:
    """Fp or F53[x]/(x³+36x²−1). Elements encoded in base p."""
    def __init__(self, p, cubic=False):
        self.p = p
        self.cubic = cubic
        self.size = p**(3 if cubic else 1)
        if cubic:
            assert p == 53 and all((x**3+36*x*x-1) % p for x in range(p))

    def digits(self, x):
        p = self.p
        return x % p, (x//p) % p, x//(p*p)

    def pack(self, a, b, c):
        p = self.p
        return a % p + p*(b % p) + p*p*(c % p)

    def add(self, x, y):
        if not self.cubic:
            return (x+y) % self.p
        return self.pack(*(a+b for a, b in zip(self.digits(x), self.digits(y))))

    def sub(self, x, y):
        if not self.cubic:
            return (x-y) % self.p
        return self.pack(*(a-b for a, b in zip(self.digits(x), self.digits(y))))

    def mul(self, x, y):
        if not self.cubic:
            return x*y % self.p
        a, b, c = self.digits(x)
        d, e, f = self.digits(y)
        co = [a*d, a*e+b*d, a*f+b*e+c*d, b*f+c*e, c*f]
        for k in (4, 3):
            co[k-3] += co[k]
            co[k-1] -= 36*co[k]
        return self.pack(*co[:3])

    def power(self, x, n):
        ans = 1
        while n:
            if n % 2:
                ans = self.mul(ans, x)
            x = self.mul(x, x)
            n //= 2
        return ans

    def div(self, x, y):
        assert y
        return self.mul(x, self.power(y, self.size-2))

    def point_add(self, P, Q):
        if P is None or Q is None:
            return P if Q is None else Q
        x, y = P
        u, v = Q
        if x == u and not self.add(y, v):
            return None
        if x == u:
            slope = self.div(self.mul(3, self.mul(x, x)), self.mul(2, y))
        else:
            slope = self.div(self.sub(v, y), self.sub(u, x))
        z = self.sub(self.sub(self.mul(slope, slope), x), u)
        return z, self.sub(self.mul(slope, self.sub(x, z)), y)

    def point_mul(self, n, P):
        ans = None
        while n:
            if n % 2:
                ans = self.point_add(ans, P)
            P = self.point_add(P, P)
            n //= 2
        return ans


def cubic_orbit():
    F = Field(53, cubic=True)
    mul = F.point_mul
    x = 53  # the residue class of the variable x
    x3 = F.power(x, 3)
    y = F.div(F.mul(2, x3), F.add(x3, 2))
    assert F.power(y, 2) == F.add(x3, (-2160) % 53)
    Q = x, y
    P, T = (16, 44), (0, 38)
    assert mul(3, Q) == P and mul(9, P) == T and mul(27, P) is None
    assert mul(10, P) == (33, 49)
    dual_x = F.div(F.sub(x3, 8640 % 53), F.mul(9, F.power(x, 2)))
    dual_y = F.div(F.mul(y, F.add(x3, 17280 % 53)), F.mul(27, x3))
    assert (dual_x, dual_y) == (49, 4)
    frob = tuple(F.power(z, 53) for z in Q)
    frob2 = tuple(F.power(z, 53) for z in frob)
    assert frob == mul(55, Q) and frob2 == F.point_add(Q, T)
    states = [mul(pow(2, e, 81), Q) for e in range(54)]
    assert len(set(states)) == 54
    for e, state in enumerate(states):
        j, r = divmod(e, 18)
        assert state == F.point_add(states[r], mul(((-1)**r*j) % 3, T))
    assert [i for i, pt in enumerate(states) if pt == frob2] == [18]
    assert (2**18+53) % 3**5 == 0 and (2**18+53) % 3**6 != 0
    print('53: order-27 point and all 54 marked states verified in its dual fiber over F53³')


def sieve():
    primes = [n for n in range(7, 1452) if all(n % d for d in range(2, isqrt(n)+1))]
    c27, c121 = [], []
    for p in primes:
        if p % 3 == 2:
            N = p+1
        else:
            squares = {i*i % p for i in range(1, (p+1)//2)}
            rhs = [(x**3-2160) % p for x in range(p)]
            N = p+1+sum(0 if not y else 1 if y in squares else -1 for y in rhs)
        F = Field(p)
        P = (16 % p, 44 % p)
        if p <= 53 and N % 27 == 0 and F.point_mul(N//3, P) is not None:
            c27.append(p)
        if N % 121 == 0:
            c121.append(p)
            if p == 463:
                assert F.point_mul(44, P) is None
    assert c27 == [53] and c121 == [463, 1451]
    F = Field(1451)
    W = F.point_mul(12, (16, 44))
    assert W == (1147, 1165) and F.point_mul(11, W) == (686, 1420)
    assert F.point_mul(121, W) is None
    assert len({pow(2, e, 121) for e in range(110)}) == 110
    state = lambda e: (pow(2, e, 81), pow(2, e, 121))
    assert len({state(e) for e in range(2970)}) == 2970
    for m, e in ((25, 1908), (47, 1638)):
        assert [j for j in range(2970) if state(j) == (28, m)] == [e]
        assert (78557*pow(2, e, 121)+1) % 121 == (96 if m == 25 else 107)
    print('1451: order-121 point, 2970 joint states, and both 11-adic residue classes verified')


if __name__ == '__main__':
    cubic_orbit()
    sieve()
