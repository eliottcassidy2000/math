"""Finite carry law and separated-shift checks. No external packages."""
from collections import Counter
from itertools import product


def check(ok):
    if not ok:
        raise ArithmeticError("carry law check failed")


def sign(x):
    return 1-2*(x.bit_count() & 1)


def sliding(n):
    k = 1 << n
    q = 1 << k
    p = q + 1
    t = q // (8*k)
    x = 1
    f = []
    direct = []
    for _ in range(q):
        f.append(sign(x-1))
        w = sum(p < 3*((x << j) % p) < 2*p for j in range(k))
        direct.append(1-2*(w & 1))
        x = 3*x % p
    check(x == 1 and pow(3, q//2, p) == q)
    accum = [1]
    for v in direct*2:
        accum.append(accum[-1]*v)
    biases = Counter()
    for d in range(1, 8*k, 2):
        h = t*d
        c = [accum[i+h]*accum[i] for i in range(q)]
        check(all(v == f[i]*f[(i+h) % q] for i, v in enumerate(c)))
        counts = Counter(zip(c, c[h:]+c[:h], c[2*h % q:]+c[:2*h % q]))
        s = sum(c)
        for a, b, e in product((-1, 1), repeat=3):
            check(8*counts[a, b, e] == q+s*(a+b+e-a*b*e))
        check(all(c[i]*c[(i+h) % q]*c[(i+2*h) % q]*c[(i+3*h) % q] == -1
                  for i in range(q)))
        biases[s] += 1
    print(n, "strides by signed sum", sorted(biases.items()))


def blocks():
    count = 0
    for r in range(2, 6):
        base = 1 << r
        single = sum(sign(x)*sign((x+1) % base) for x in range(base))
        check(abs(3*single+base) <= 6)
        q = base**2
        p = q+1
        for length in (2, 4):
            for steps in product((0, 1, 2, 3), repeat=length):
                a = steps.count(0)-steps.count(1)
                b = steps.count(2)-steps.count(3)
                d = a+b*base
                if length < base and (steps.count(0)+steps.count(1) in (1, length-1)):
                    check(d % p != 0)
                exact = local = 0
                for x in range(q):
                    z = (x+1+d) % p
                    exact += sign(x)*sign(z-1) if z else 0
                    local += sign(x)*sign((x+a) % base)*sign((x//base+b) % base)
                check(abs(exact-local)*base <= 2*length*q)
                count += 1
    print("block tuple checks", count)


def hostile():
    k = 32
    q = 1 << k
    p = q+1
    mul = pow(3, q//(8*k), p)
    # The four consecutive signs multiply to f(r)f(y^4 r).
    z = pow(mul, 4, p)
    witness = next(r for r in range(1, 100) if sign(r-1) == sign(r*z % p-1))
    print("F5 product +1 at", witness)


if __name__ == "__main__":
    blocks()
    sliding(3)
    sliding(4)
    hostile()
