"""Finite controls for the character phase and the Collatz fold from 27."""

from math import prod

from fermat_multiplicative_degree import DIVISORS, certify


def require(condition):
    if not condition:
        raise AssertionError()


def quotient(a, m):
    return (pow(a, m // 2, 2*m*m) - 1) // (2*m)


def phase7(m, c):
    """W_m(c) in F_7[z]/(z^(m/2)+1)."""
    k = m // 2
    u = [1] + [0]*(k-1)
    for j in range(1, m, 2):
        d = -pow(j, -1, m) % m
        sign = c if d < k else -c
        d %= k
        for _ in range(6 - 7*j//m):
            shift = ([-v for v in u[k-d:]] + u[:k-d]) if d else u
            u = [(v-sign*w) % 7 for v, w in zip(u, shift)]
    terms = [(i, v) for i, v in enumerate(u) if v]
    require(len(terms) == 1 and terms[0][1] in (1, 6))
    i, v = terms[0]
    return -(i + k*(v == 6))*pow(7, -1, m) % m


def components(n):
    P = (1 << (1 << n)) + 1
    given = DIVISORS.get(n, [])
    primes = given + [P // prod(given)]
    require(len(set(primes)) == len(primes) and prod(primes) == P)
    for p in primes:
        certify(p)
    return primes


def character(n, t, e):
    m = 2 << n
    primes = components(n)
    chars = [{pow(2, j, p): j for j in range(m)} for p in primes]
    require(all(len(table) == m for table in chars))
    for a, target in [(2, 0), (3, -t), (7, e)]:
        result = sum(table[pow(a, (p-1)//m, p)]
                     for p, table in zip(primes, chars))
        require((result - target) % m == 0)


def mark(j, k):
    j %= 2*k
    if not j % 2:
        return (j % 4 == 2)
    x = pow(j, -1, 2*k)
    return 1 ^ bool(x & (k//2)) ^ bool(x & k)


def prime_fold(n, t, e, location):
    k = 1 << n
    m, Q = 2*k, 1 << k
    P = Q+1
    g = 3*pow(2, -1, P) % P
    a, b = [0]*m, [0]*m
    squares = {y*y % P for y in range(1, 1 + Q//2)}
    x = 27
    zeros = []
    for i in range(Q):
        a[i % m] ^= x in squares
        b[i % m] ^= (27*x % P) in squares
        if not x:
            zeros.append(i)
        x = ((x+1)*g - 1) % P
    require(len(zeros) == 1 and zeros[0] % m == location)
    for i in range(m):
        prediction = mark(k+e-t*i, k)
        require((a[i], b[i]) == (prediction ^ (i == location), prediction))
    print('prime fold', n, 'zero', zeros[0], 'mod', m, location)


def composite_fold(location):
    """A at F_5 over the complete odd orbit of Q-shifts at i=I_5."""
    p, q = components(5)
    P = p*q
    R = 11167360
    Q = P-1
    g = 3*pow(2, -1, P) % P
    require(pow(g, R, P) == 1)
    m, d = 64, R//128
    length = R // m
    y = 28*pow(g, location, P) % P
    stride = pow(g, m, P)
    word = []
    zeros = 0
    for _ in range(length):
        x = y-1
        zeros += x == 0
        if not (x % p and x % q):
            word.append(0)
        else:
            word.append((pow(x, (p-1)//2, p) == 1) ^
                        (pow(x, (q-1)//2, q) == 1))
        y = y*stride % P
    steps = Q//m
    window = steps % (2*length)
    bit = sum((word*2)[:window]) % 2
    folded = []
    for j, term in enumerate(word):
        folded.append(bit)
        bit ^= term ^ word[(j+steps) % length]
    bank = [folded[(steps*j) % length] for j in range(d)]
    require(sum(bank) % 2 == 0)
    print('F5', 'full zeros', zeros, 'odd shift count', d,
          'disagreements', d-sum(bank), 'first', bank.index(0))


def main():
    previous = {}
    for n in range(3, 12):
        k, m = 1 << n, 2 << n
        t = (pow(3, k//2, m*m)-1)//m
        e = phase7(m, 2)
        other = phase7(m, 4)
        require((e+other+2*quotient(7, m)) % m == 0)
        if previous:
            require((e % k, other % k) == previous)
        previous = other, e
        location = e*pow(t, -1, m) % m
        print('n', n, 'T', t, 'E', e, 'I', location)
        if n <= 9:
            character(n, t, e)
        if n <= 4:
            prime_fold(n, t, e, location)
        if n == 5:
            composite_fold(location)
    require(previous[1] % 2048 == 1975)
    require(location % 2048 == 1283)
    require(previous[0] * pow(quotient(3, 2048), -1, 2048) % 2048 == 417)


if __name__ == '__main__':
    main()
