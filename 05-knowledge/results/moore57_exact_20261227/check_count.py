"""Exact exposure budgets and entropy on a fixed labelled four-star chart."""
from fractions import Fraction as F
from math import comb, factorial
from check_stars import upper


def lg_up(v):
    # Keep an upper bound on the normalized mantissa at scale 2^300.
    # log(v) <= (a+log(m/scale))/2^i in base 2, after i passes.
    a = v.bit_length()-1
    scale = 1 << 300
    m = v << (300-a)
    for _ in range(32):
        a *= 2
        m = -(-m*m//scale)
        if m >= 2*scale:
            a += 1
            m = (m+1)//2
    assert scale <= m <= 2*scale
    return F(a+1, 1 << 32)


L = [0] + [lg_up(factorial(j))/j for j in range(1, 57)]
L[1] = F(0)
assert all(L[j+1]-L[j] >= L[j+2]-L[j+1] > 0 for j in range(1, 55))


def per_row(f):
    j = int(f)+1
    return L[j] + (1+f-j)*(L[j+1]-L[j])


def envelope(k):
    vals = {(t, j): upper(42+j, k, t, 4-j) for t in range(24) for j in range(5)}
    c = vals[0, 0]
    b = max(F(vals[0, j]-c, j) for j in range(1, 5))
    a = max(F(v-c-b*j, t) for (t, j), v in vals.items() if t)
    assert a >= 0 and b >= 0 and all(c+a*t+b*j >= v for (t, j), v in vals.items())
    return F(1484, comb(53, k))*(2094*c+1326*a+832*b)


def show(z):
    v = -((-10**6*z)//1)
    return f"{v//10**6}.{v%10**6:06d}"


def budgets():
    queries, entropy, optimized = F(0), F(0), F(0)
    print("15 stars, mean bound", envelope(11))
    print("15 stars, success at least", 1-envelope(11)/18780)
    assert envelope(11) < 12627 and 1-envelope(11)/18780 > F(32, 100)
    print("p | mean false options per slot | table requests | bits (rounded up)")
    for p in range(4, 28):
        n = 56-p
        f = min(F(n-1), envelope(p-4)/(56*comb(n+1, 2)))
        # Uniform per source bound before using the random marked prefix.
        arcs = p*(p-1)
        singles = arcs*max(0, n-p+2)
        pairs = arcs*(arcs-2*p+3)//2
        removed = max(F(2*(i*singles-pairs), i*(i+1)) for i in range(1, p+1))
        local = F(n-1)-removed/n
        if p == 4:
            assert n*local == 2094
        f = min(f, local)
        cost = bits = F(0)
        for k in range(1, n+1):
            z = f*F(comb(k-1, p), comb(n-1, p))
            cost += min(1, 28*z)
            bits += 56*per_row(z)
        uniform = sum(min(1, 28*local*F(comb(k-1, p), comb(n-1, p)))
                      for k in range(1, n+1))
        optimized += min(int(uniform), cost)
        queries += cost
        entropy += bits
        print(p, show(f), show(cost), show(bits), sep=" | ")
    print("Expected requests <=", show(queries))
    print("Log2 completions <=", show(entropy))
    print("Averaged best orders per source <=", show(optimized))
    assert optimized < 273 and queries < 275 and entropy < 14122


if __name__ == "__main__":
    budgets()
