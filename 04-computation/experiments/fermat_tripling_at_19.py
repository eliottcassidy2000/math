"""Exact 8192-phase at 19 on each of six widths. Run with python3 -B."""



def reduced(q, m, c):
    # Multiply in F_q[Z]/(Z^m-1), then reduce by Z^(m/2)+1.
    # Each byte stores one coefficient. A multiple of q in every byte
    # prevents borrows on a negative step. The bound prevents carries.
    step = (-c + q//2) % q - q//2
    bias = q * max(0, -step)
    assert bias + (q-1)*(1+max(0, step)) < 256
    mask = (1 << (8*m)) - 1
    offset = (mask//255)*bias
    table = bytes(i % q for i in range(256))
    v = 1
    for j in range(1, m, 2):
        b = 8*pow(j, -1, m)
        for _ in range(q-1-q*j//m):
            w = (v >> b) | ((v << (8*m-b)) & mask)
            u = v + offset + step*w
            v = int.from_bytes(u.to_bytes(m, 'little').translate(table), 'little')
    a = v.to_bytes(m, 'little')
    (i,) = (i for i in range(m//2) if a[i] != a[i+m//2])
    sign = (a[i] - a[i+m//2]) % q
    assert sign in {1, q-1}
    e = i + (m//2 if sign == q-1 else 0)
    return (-e * pow(q, -1, m)) % m


def row(r):
    m = 1 << r
    a = reduced(3, m, 1)
    assert a % 2
    ans = []
    for i in range(6):
        n = r + (i-r) % 6
        b = reduced(19, m, pow(2, 1 << (n+1-r), 19))
        ans.append((3 + b*pow(a, -1, m)) % m)
    return ans


if __name__ == '__main__':
    result = row(13)
    print('j(513) mod 8192, n mod 6 in order 0..5', result)
    expected = [1280, 6551, 7033, 4096, 7017, 6535]
    assert result == expected
    for r in range(2, 13):
        assert row(r) == [x % (1 << r) for x in expected]
    for n, p, base, r in [(15, 1214251009, 7, 5), (26, 76861124116481, 3, 2),
                          (28, 1766730974551267606529, 3, 2)]:
        # Every prime divisor of p supports the full 2-part of p-1.
        t = (p-1) & (1-p)
        assert t*t > p and pow(base, (p-1)//2, p) == p-1
        assert pow(2, 1 << n, p) == p-1 and t >= 1 << (n+1+r)
        v = 513 * pow(3, -expected[n % 6], p) % p
        assert pow(v, (p-1) >> r, p) == p-1
        print('local first loss', n, p, r)
    # Both factors of F6 have v_2(p-1) = 8.
    a = 274177
    b = ((1 << 64) + 1)//a
    assert a*b == (1 << 64) + 1
    from math import isqrt
    for p in [a, b]:
        assert not any(p%i == 0 for i in range(2,isqrt(p)+1))
        assert (p-1) & (1-p) == 256
        assert pow(513, (p-1)//2, p) == 1
    print('F6 accepts 513 at every depth')
