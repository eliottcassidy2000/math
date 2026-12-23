"""Exact subtraction witnesses. Uses integer arithmetic and no third-party code."""

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd


def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def bits(n):
    return format(n, 'b')


def bar(w):
    return ''.join('01'[x == '0'] for x in w[::-1])


def count(w):
    h, p = 1, 0
    for x in w:
        if x == '0':
            h += p + (p & 1)
        p = 2 * p + int(x)
    return h


def by_pairs(w):
    return 1 + sum((1 << (j-i-1)) + (j == i+1)
                   for j, b in enumerate(w) if b == '0'
                   for i in range(j) if w[i] == '1')


def by_paths(w):
    # Split the spine into two increasing lists, before and after the apex.
    total = 0
    for sides in product((0, 1), repeat=len(w)):
        a = [x for x, s in zip(w, sides) if s == 0]
        b = [x for x, s in zip(w, sides) if s == 1]
        total += (not a or a[-1] == '0') and (not b or b[0] == '1')
    return total


def pollock(a):
    return 45 * a * (3*a+1) // 2 - 1


def outside(a):
    return 192*a + 74, 320*a + 115


@lru_cache(None)
def masks(a):
    A, B = outside(a)
    for t in range(7, A.bit_length() + 4):
        X = 1 << t
        for h, left, right, r, l, D, q in (
                (13, '+-0+-++', '+00000+', 87, 65, 64, 2),
                (1, '+-+', '+0+', 3, 5, 16, 0),
                (5, '+0-++', '++00+', 21, 19, 32, 1)):
            if t-q < len(left):
                continue
            s = left + '0'*(t-q-len(left)) + right[::-1]
            check(s.count("+") + s.count("-") <= 8)
            w, z = (''.join('1' if b == sign else '0' for b in s)
                    for sign in '+-')
            u, v = int(w[::-1], 2)-int(z[::-1], 2), int(w, 2)-int(z, 2)
            check(v == 3*h*(X >> q)+l and u == 5*h*(X >> q)+r)
            check(5*v-3*u == D and gcd(u, v) == 1 and v % 2 == u % 2 == 1)
            check(u.bit_length() == len(w) == v.bit_length()+1)
            if B*v < (A+1)*u and A*u < (B+1)*v:
                return w, z, v, u
    raise ArithmeticError("no mask")


def check_intervals():
    # Each strict gap is affine in X. Check its sign and slope.
    def interval(X, h, q, l, D):
        y = Fraction(3*h*(X >> q)+l, D)
        return 22*y, 30*y-1
    for X in (512, 1024):
        row = [interval(X, *line) for line in
               [(13, 2, 65, 64), (1, 0, 5, 16), (5, 1, 19, 32)]]
        row.append(interval(2*X, 13, 2, 65, 64))
        gaps = [s-t for (l, r), (x, y) in zip(row, row[1:])
                for s, t in [(x, l), (r, x), (y, r)]]
        check(min(gaps) > 0)
        if X == 512:
            check(row[0][0] < outside(10)[0])
            old = gaps
        else:
            check(all(s > t for s, t in zip(gaps, old)))


@lru_cache(None)
def base(a, F):
    w, z, v, u = masks(a)
    C = F - count(w) + count(z)
    check(C % 2 == 0)
    U = 2 * ((-C//2 * pow(u, -1, v)) % v)
    V = (C+u*U)//v
    inc = 2*max(0, 1-V//(2*u))
    U, V = U+v*inc, V+u*inc
    check(v*V-u*U == C and (U | V) % 2 == 0 and V > 0)
    return U, V


def free_space(a, F, n):
    A, B = outside(a)
    w, z, v, u = masks(a)
    U, V = base(a, F)
    for m in range(n, n + 4*(A.bit_length()+abs(F).bit_length()+10)):
        lo = max(((A << m)-U+v-1)//v, ((B << m)-V+u-1)//u, 0)
        hi = min((((A+1) << m)-1-U)//v, (((B+1) << m)-1-V)//u)
        t = ((lo+(1 << n)-1) >> n) << n
        if t+(1 << n)-1 <= hi:
            return m, t
    raise ArithmeticError("no space")


def witness(a, F, m, t, independent=False):
    A, B = outside(a)
    w, z, v, u = masks(a)
    U, V = base(a, F)
    U, V = U+v*t, V+u*t
    check((U | V) % 2 == 0 and U >> m == A and V >> m == B)
    b, c = (bits(U)+j+bar(bits(V)) for j in (w, z))
    H, K = count(b), count(c)
    if independent:
        check(H == by_pairs(b) and K == by_pairs(c))
    check(H-K == F and K % 2 == 1)
    return U, V, H, K


def main():
    for n in range(8):
        for word in product('01', repeat=n):
            w = ''.join(word)
            check(by_paths(w) == count(w) == by_pairs(w))
    check_intervals()
    a = 3
    for k in range(120):
        F = pollock(a)
        check(F % 2 == 0 and pollock(3*a+1) == 9*F+270*a+98)
        for gap in (F, 0, -2, 2, -2**19):
            m, t = free_space(a, gap, 1)
            U, V, H, K = witness(a, gap, m, t, k < 6)
            if gap == F and k < 5:
                print(a, m, masks(a)[:2], U, V, H, K)
            if gap == F:
                check(9*H+270*a+98-pollock(3*a+1) == 9*K)
        a = 3*a+1
    print("120 rungs, five shifts each, 255 direct path checks")
    # One parity obstruction and one broken limb.
    for gap, change in [(675, 0), (674, 2)]:
        try:
            m, t = free_space(3, gap, 1)
            U, V, H, K = witness(3, gap, m, t)
        except ArithmeticError:
            check(gap == 675)
        else:
            check(gap == 674)
            w, z, v, u = masks(3)
            h, k = (count(bits(U)+j+bar(bits(V+change))) for j in (w, z))
            check(h-k == gap+2*v)


if __name__ == '__main__':
    main()
