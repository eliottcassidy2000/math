"""Small exact controls for the extra squaring in the Fermat criterion."""
from math import comb, factorial


def check(ok):
    if not ok:
        raise ArithmeticError("failed doubled-character control")


def v2(n):
    return (n & -n).bit_length()-1


class Ring:
    """Coefficients of degree < e modulo X^e+1 and modulo m."""
    def __init__(self, e, m):
        self.e, self.m = e, m
        self.one = [1]+[0]*(e-1)

    def add(self, x, y, c=1):
        return [(a+c*b) % self.m for a, b in zip(x, y)]

    def shift(self, x, j):
        s, t = divmod(j, self.e)
        if t:
            x = [-a for a in x[-t:]]+x[:-t]
        return [((-1 if s % 2 else 1)*a) % self.m for a in x]

    def mul(self, x, y):
        z = [0]*(2*self.e)
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    z[i+j] += a*b
        return [(z[i]-z[i+self.e]) % self.m for i in range(self.e)]

    def power2(self, x, count):
        for _ in range(count):
            x = self.mul(x, x)
        return x

    def sigma(self, x):
        z = [0]*self.e
        for i, a in enumerate(x):
            s, j = divmod(3*i, self.e)
            z[j] = (-a if s % 2 else a) % self.m
        return z

    def valuation(self, x):
        # lambda-adic order, capped at e*log_2(m), for m a power of 2.
        b = min((v2(a) for a in x if a), default=v2(self.m))
        if b == v2(self.m):
            return b*self.e
        bits = sum(((a >> b) & 1) << i for i, a in enumerate(x))
        # The X=1 Taylor shift gives the multiplicity of 1+X over F_2.
        step = 1
        while step < self.e:
            mask = ((1 << self.e)-1)//((1 << step)+1)
            bits ^= (bits >> step) & mask
            step *= 2
        return b*self.e+v2(bits)

    def factor(self, x, j, level):
        # Multiply by the factor carrying label j at the given level.
        size = 1 << level
        stride = 2*self.e//size
        shift = -stride*pow(j, -1, size)
        if stride == 1:
            sign = 1 if j % 8 in (1, 7) else -1
            d = self.e//4
            return self.add(self.add(x, self.shift(x, shift+d), -sign),
                            self.shift(x, shift-d), -sign)
        return self.add(x, self.shift(x, shift), -pow(2, stride//2, self.m))

    def g_power(self, r):
        z = [((1 << (self.e//2))+1) % self.m]+[0]*(self.e-1)
        for level in range(2, r+1):
            u = self.one
            for j in range(1, 1 << (level-1), 2):
                u = self.factor(u, j, level)
            z = self.mul(z, self.power2(u, level-1))
        return z

    def product(self, r):
        z = self.one
        for j in range(1, 2*self.e, 2):
            for _ in range(2-(3*j)//(2*self.e)):
                z = self.factor(z, j, r)
        return z


def recover(n):
    r, e = n+2, 1 << (n+1)
    ring = Ring(e, 1 << (r+1))
    G = ring.g_power(r)
    w = ring.one
    # A separate search for an M-th root of G up to roots of unity.
    for j in range(1, e):
        if (j & (j-1)) == 0:
            continue
        threshold = j+sum(min(j, i & -i) for i in range(1, 2*e))
        actual = ring.valuation(ring.add(G, ring.power2(w, r), -1))
        check(actual >= threshold)
        if actual == threshold:
            w = ring.add(w, [(-1)**i*comb(j, i) for i in range(j+1)]
                         + [0]*(e-j-1))
    check(ring.power2(w, r) == G)
    left = ring.mul(ring.mul(w, w), w)
    right = ring.mul(ring.sigma(w), ring.product(r))
    correction = [j for j in range(2*e)
                  if ring.valuation(ring.add(left, ring.shift(right, j), -1)) > e]
    check(len(correction) == 1)
    return correction[0]


def exponent(n, correction):
    r, e = n+2, 1 << (n+1)
    ring = Ring(e, 3)
    target = ring.shift(ring.product(r), correction)
    exponents = [j for j in range(2*e)
                 if ring.shift(ring.one, -3*j) == target]
    check(len(exponents) == 1)
    return exponents[0]


def truncated(n):
    # Newton's recursion for M^i i! times each degree-i contribution.
    r, e = n+2, 1 << (n+1)
    ring = Ring(e, 1 << (r+1))
    high = Ring(e, ring.m << (8*r+7))
    w = ring.one
    powers = [high.one]
    coeff = [high.one]
    for i in range(1, 9):
        u = [0]*e
        for j in range(1, 2*e, 2):
            a = -pow(j, -1, 2*e) + e*(j % 8 in (3, 5))
            s, t = divmod(a*i, e)
            u[t] += (-1 if s % 2 else 1)*(2*e-j)
        for _ in range(i):
            u = high.add(high.shift(u, e//4), high.shift(u, -e//4))
        powers.append(u)
        c = [0]*e
        for j in range(1, i+1):
            f = (2*e)**(j-1)*factorial(i-1)//factorial(i-j)
            c = high.add(c, high.mul(powers[j], coeff[i-j]), -f)
        coeff.append(c)
        d = (2*e)**i*factorial(i)
        v = 1 << v2(d)
        check(all(t % v == 0 for t in c))
        odd = pow(d//v, -1, ring.m)
        part = [(t//v*odd) % ring.m for t in c]
        check(16*ring.valuation(part) >= 5*e*i)
        w = ring.add(w, part)
    check(ring.power2(w, r) == ring.g_power(r))
    left = ring.mul(ring.mul(w, w), w)
    right = ring.mul(ring.sigma(w), ring.product(r))
    check(ring.valuation(ring.add(left, right, -1)) > e)


def main():
    for n in range(2, 13):
        k = 1 << n
        e = 2*k
        p = (1 << k)+1
        b = ((1 << (k//4)) - (1 << (3*k//4))) % p
        a = (1-pow(3, k//2, 2*e*e))//e % (2*e)
        t = k-n-2
        x = pow(3, 1 << t, p)
        target = pow(b, a+e, p)
        shift = (3*k//4 + (a-1)//2) % e
        check(target == pow(2, shift, p)*(1 + (1 << (k//2))) % p)
        check((x == target) == (n <= 4))
        check(x != p-target)
        check((pow(x, 2*k, p) == p-1) == (n <= 4))
        if 3 <= n <= 6:
            c = recover(n)
            check(c == 0 and exponent(n, c) == (a+e) % (2*e))
        if n in (7, 8):
            truncated(n)
            check(exponent(n, 0) == (a+e) % (2*e))
        if n <= 6:
            print(n, "time", t, "actual", x, "predicted", target)
    k = 1 << 33
    a = ((1 - pow(3, k//2, 8*k*k))//(2*k)) % (4*k)
    shift = (3*k//4 + (a-1)//2) % (2*k)
    check((a, shift, shift + k//2) == (22403564995, 464364257, 4759331553))
    print("F33 predicted exponents only", shift, shift + k//2)
    print("orbit n=2..12, dyadic root n=3..6, truncation n=7,8 passed")


if __name__ == "__main__":
    main()
