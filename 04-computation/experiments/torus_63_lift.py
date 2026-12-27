"""Finite seeds, return coefficients, and exact tests for torus-63-lift.md."""
from itertools import permutations


def check(ok):
    if not ok:
        raise AssertionError


def energy(n):
    s = 0
    while n:
        q = n >> 1
        if n & 1:
            s += q + (q & 1)
        n = q
    return s


def lower(x, b=0):
    return 2701+7758*b+(3073+8802*b)*x-(333+954*b)*(energy(x)+(x & 1))


def coefficient(word):
    data = dict(A=(28, 78), B=(30, 82), J=(81152, 219922))
    b, q = 0, 1
    for letter in word:
        a, r = data[letter]
        b += q*a
        q *= r
    return b, q


def blocks():
    words = sorted(set(map(''.join, permutations('ABBJJ'))))
    digits = [coefficient(w)[0] for w in words]
    Q = 25366448111847648
    check(all(coefficient(w)[1] == Q for w in words))
    check(Q % 7 == 1 and Q % 3 == 0)
    check(len(words) == len(set(digits)) == 30)
    check(all(Q < 3*b and b < Q and b % 14 == 0 for b in digits))
    check({(b//7) % 7 for b in digits} == set(range(7)))
    check(coefficient('BBJAJBBJJA')[0] % 9 == 0)
    print('Block extrema and Q', min(digits), max(digits), Q)
    print('Ternary choices', [sum(b//2 % 3 == a for b in digits) for a in range(3)])


def seeds(m):
    residues = set()
    count = 0
    for u in range(0, 1 << m, 2):
        x = (262 << m)+u
        if x % 7 == 0 or x % 27 == 0 or int(format(u, f'0{m}b')[::-1], 2) % 7 != 3:
            continue
        k = 9 if x % 3 else 27 if x % 9 else 81
        modulus = 49*k
        residues.update(range(lower(x) % modulus, 49*81, modulus))
        count += 1
    print('Width, accepted starts, covered, missing', m, count, len(residues), 3969-len(residues))
    check(len(residues) == (3967 if m == 20 else 3969))


def audit():
    for x in range(4096):
        z = energy(x)+(x & 1)
        check(0 <= z <= x)
        check(x+z == energy(2*x+1))
        for b in (0, 14, 882):
            check(lower(x, b) % 9 == (1+4*x) % 9)
            check(lower(x, b) % 7 == (6-4*z) % 7)
            if x % 2 == 0:
                check(lower(64*x, b)-lower(x, b) == 63*x*(3073+8802*b))
    for c, a, d in ((2703, 3073, 2740), (7758, 8802, 7848)):
        check(100*(c+4*263*a) < 499*262*d)
        check(800*262*d > 708*(c+263*a))
    for r in range(9):
        a, b = (r+1) % 3-1, ((r-((r+1) % 3-1))//3) % 3
        for k, x, y in ((2, -a, a-b), (4, a, b+a), (7, a, b-a)):
            check((k*r-x-3*y) % 9 == 0)
    print('Binary and shear tests passed')


if __name__ == '__main__':
    blocks()
    audit()
    for width in (20, 21):
        seeds(width)
