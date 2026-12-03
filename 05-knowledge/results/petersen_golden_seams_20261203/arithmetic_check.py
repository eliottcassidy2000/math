"""Exact replay of the lattice index, Pythagorean pairs and signed word clocks."""

from math import gcd, isqrt, lcm


def matrix_product(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h


def mirror_matrix(n):
    return n - 1, -n, 1, -1


def determinant(A):
    a, b, c, d = A
    return a*d - b*c


def check_indices():
    for node in range(5, 41):
        step = mirror_matrix(node)
        power = (1, 0, 0, 1)
        q_prev, q = 0, 1
        for _ in range(1, 17):
            power = matrix_product(power, step)
            h, i, j, l = power
            target = 2 + h + l
            assert j == q
            for a in range(-2, 3):
                for b in range(-2, 3):
                    # The source cyclic basis is e, M_target e.
                    x, y = h*a + i*b, j*a + l*b
                    S = (a, x - (target-1)*a, b, y - (target-1)*b)
                    assert matrix_product(S, mirror_matrix(target)) == matrix_product(power, S)
                    form = a*a - node*a*b + node*b*b
                    assert determinant(S) == q * form
                    if (a, b) == (1, 0):
                        assert determinant(S) == q
            q_prev, q = q, (node-2)*q - q_prev


def triangle(x):
    g = 2 if x % 2 else 1
    return 2*x//g, (x*x-1)//g, (x*x+1)//g


def check_pell():
    pairs = set()
    q, t = 1, 3
    while q <= 100_000:
        pairs.add((q, t))
        a, b, h = triangle(q)
        A, B, H = triangle(t)
        assert gcd(a, b) == gcd(A, B) == 1
        assert a*a+b*b == h*h and A*A+B*B == H*H
        assert H == 5*h and B-5*b == (4 if q % 2 else 8)
        q, t = (t+3*q)//2, (3*t+5*q)//2
    found = set()
    for q in range(1, 100_001):
        t = isqrt(5*q*q+4)
        if t*t == 5*q*q+4:
            found.add((q, t))
    assert pairs == found


def golden_product(x, y, modulus=None):
    a, b = x
    c, d = y
    A, B = a*c+b*d, a*d+b*c+b*d
    if modulus:
        return A % modulus, B % modulus
    return A, B


def golden_power(k, modulus=None):
    value, base = (1, 0), (1, 1)
    while k:
        if k % 2:
            value = golden_product(value, base, modulus)
        base = golden_product(base, base, modulus)
        k //= 2
    return value


def v2(n):
    assert n
    return (n & -n).bit_length()-1


def check_golden_sublevels():
    for j in range(1, 13):
        a, c = golden_power(j)
        node = 2 + 2*a + c
        M = mirror_matrix(node)
        power = (1, 0, 0, 1)
        for k in range(1, 13):
            power = matrix_product(power, M)
            trace, index = power[0]+power[3], power[2]
            a2, c2 = golden_power(j*k)
            assert (c*index, trace) == (c2, 2*a2+c2)
            assert triangle(trace)[2] == 5*triangle(c*index)[2]

    for node in range(5, 41):
        divisor = node*(node-4)
        for c in range(1, 41):
            matches = {}
            power = (1, 0, 0, 1)
            for _ in range(1, 9):
                power = matrix_product(power, mirror_matrix(node))
                t, q = power[0]+power[3], power[2]
                if t % 2 == (c*q) % 2:
                    h1, h2 = triangle(t)[2], triangle(c*q)[2]
                    if h1 % h2 == 0:
                        m = h1//h2
                        matches[m] = matches.get(m, 0) + 1
            for m, levels in matches.items():
                if levels >= 2:
                    assert m == 5 and divisor == 5*c*c


def check_valuation():
    for k in range(1, 513):
        a, b = golden_power(k)
        # b is F_(2k), since 2(a+b phi)=(2a+b)+b sqrt(5).
        expected = 2 + v2(k) if k % 3 == 0 else 0
        assert v2(gcd(a-1, b)) == expected
        if k % 3 == 0:
            assert ((a-1) >> expected) % 2 == 1 and (b >> expected) % 2 == 0
            assert v2(b) == expected+1
        else:
            assert b % 2


def lifted_word_outcome(k, powers):
    # Modulo 2^(E+1) at the start suffices to retain parity after every division.
    modulus = 2**(sum(powers)+1)
    a, b = golden_power(k, modulus)
    a, b = 17*a % modulus, 17*b % modulus
    for exponent in powers:
        a, b = (3*a-1) % modulus, 3*b % modulus
        divisor = 2**exponent
        if a % divisor or b % divisor:
            return "nonintegral"
        a, b = a//divisor, b//divisor
        modulus //= divisor
    return "odd" if (a % 2, b % 2) == (1, 0) else "different residue"


def check_signed_word():
    x = 17
    sites, powers = [], []
    while x not in sites:
        sites.append(x)
        odd_numerator = 3*x-1
        e = v2(odd_numerator)
        powers.append(e)
        x = odd_numerator >> e
    assert x == 17 and sites == [17, 25, 37, 55, 41, 61, 91]
    assert powers == [1, 1, 1, 2, 1, 1, 4]
    D, E = 0, 0
    for e in powers:
        D = 3*D + 2**E
        E += e
    assert (D, E) == (2363, 11)
    for k in range(1, 6145):
        if k % 3072 == 0:
            expected = "odd"
            assert all(lifted_word_outcome(k, powers[:i]) == "odd"
                       for i in range(1, len(powers)+1))
        elif k % 1536 == 0:
            expected = "different residue"
        else:
            expected = "nonintegral"
        assert lifted_word_outcome(k, powers) == expected


def check_fermat_order():
    modulus = 65537
    certificate = {7282: (1, 0), 3641: (65536, 0), 662: (63882, 14745),
                   22: (32719, 31759)}
    assert all(golden_power(k, modulus) == value for k, value in certificate.items())
    assert 7282 == 2*11*331 and lcm(3072, 7282) == 11_185_152


def check_scalar_twins():
    for modulus, period, expected in [(4096, 3072, [0]), (65537, 7282, [0, 3639]),
                                      (73, 74, [0, 35])]:
        a, b = 1, 0
        hits = []
        for k in range(period):
            if (a+2*b) % modulus == 1:
                hits.append(k)
            a, b = (a+b) % modulus, (a+2*b) % modulus
        assert (a, b) == (1, 0) and hits == expected

    assert golden_power(37, 73) == (72, 0) and lcm(11_185_152, 74) == 413_850_624

    for r in (1, 2, 3):
        period = 3641 * 3 * 2**(11*r-1)
        dyadic = 2**(11*r+1)
        modulus = 65537 * dyadic
        a, b = golden_power(period, modulus)
        f = (a+2*b) % modulus
        for start in (-17*f, 17*(f-2)):
            assert (start+17) % 65537 == 0
            # Exact finite residue transport verifies the full word even
            # when the actual integer Fibonacci start has millions of digits.
            odd_site = start % dyadic
            local_modulus = dyadic
            for e in [1, 1, 1, 2, 1, 1, 4] * r:
                next_numerator = (3*odd_site+1) % local_modulus
                assert v2(next_numerator) == e
                odd_site = next_numerator >> e
                local_modulus >>= e


if __name__ == "__main__":
    check_indices()
    check_pell()
    check_golden_sublevels()
    check_valuation()
    check_signed_word()
    check_fermat_order()
    check_scalar_twins()
    print("Verified lattice index formula, Pell pairs, dyadic phase and Fermat order 7282.")
