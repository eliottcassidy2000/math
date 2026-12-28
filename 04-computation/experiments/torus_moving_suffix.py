"""Arithmetic tests for the moving singleton suffix. No tiling totals."""
from fractions import Fraction as F
from itertools import product


def rev(z, d):
    return sum(((z >> i) & 1) << (d - i - 1) for i in range(d))


def reading(s, z):
    # Complement after reducing to s bits, then reverse.
    return rev(~z, s)


def forced(V, f, s):
    return (V - 49*f*(1 << s) - 13) // (13*f)


def test_floor():
    number = 0
    for f, s in product(range(1, 28), range(7)):
        S = 1 << s
        for z, carry in product(range(S), range(1, f+1)):
            V = 49*f*S + 13*(f*z + carry)
            assert forced(V, f, s) == z
            assert (V - 49*f*S) // (13*f) == z + (carry == f)
            assert 49*f*S < V <= 62*f*S
            number += 1
    print("admissible carry readings", number)
    # The wrong right-end convention puts the last mask out of range.
    assert forced(62*12*16, 12, 4) == 15
    assert (62*12*16 - 49*12*16) // (13*12) == 16


def test_steps():
    groups = [0]*3
    B, s = 32, 12
    for q, q0, A, odd in product(range(7), range(7), (1, 3, 5, 9), (1, 7)):
        f = A << q
        delta = 13*odd << q0
        h = max(0, q0-q)
        H = A << max(0, q-q0)
        assert H << q0 == f << h
        base = 49*f*(1 << s) - 13*231*f + 13
        for j in range(min(4, H)):
            raw = [forced(base+delta*(j+i*H), f, s) for i in range(B)]
            digits = [z >> h for z in raw]
            assert len({z % (1 << h) for z in raw}) == 1
            assert all(a+odd == b for a,b in zip(digits, digits[1:]))
            for z, u in zip(raw, digits):
                assert reading(s, z) == (reading(h, z) << (s-h)) + reading(s-h, u)
            cells = sorted(B*reading(s-h, u) >> (s-h) for u in digits)
            assert cells == list(range(B))
            groups[1+(q > q0)-(q < q0)] += 1
    print("full dyadic blocks for q below, equal, above q0", *groups)
    # Using only the dyadic part of H need not suffice.
    v = 49*3*(1 << s)+13
    assert [forced(v+13*i, 3, s) for i in range(4)] == [0, 0, 0, 1]
    # Without removing the fixed low bits, a full cycle misses half the cells.
    assert len({B*reading(s, 2*i) >> s for i in range(B)}) == B//2


def test_intervals():
    total = 0
    for B, g, x, eta in product((8, 32, 128), (1, 3, 23, 65),
                                (F(0), F(1, 7), F(3, 8)), (F(0), F(1, 37), F(1, 4))):
        def close(i):
            v = F(g*reading(9, 19+9*i), 512) - x
            return abs(v-round(v)) <= eta
        hits = sum(map(close, range(B)))
        assert hits <= 2*eta*B + 2*(g+1)
        total += 1
    print("interval tests including wrap and equality", total)


def test_budgets():
    # Hundredths of epsilon for the first result, of log U for the second.
    def costs(X, R, N, B, T, E):
        return (3*X+T+E, 4*X+R+B-N, 3*X-B, 3*X+B-N)
    assert 999424 > 2**19 and 976 > 2**9
    assert (F(14, 19)+F(4, 9))/32 < F(4, 100)
    for t in range(8, 501, 2):
        f = (4 << t) + 2*(3**t - 1)
        assert f & -f == (t & -t) << 3
    direct = costs(18, 4, 178, 72, -96, 25)
    nested = costs(10, 10, 300, 100, -195, 100)
    assert direct == (-17, -30, -18, -52)
    assert max(nested) <= -65
    print("exponents in hundredths, address", *direct)
    print("exponents in hundredths, nested", *nested)


if __name__ == "__main__":
    test_floor()
    test_steps()
    test_intervals()
    test_budgets()
