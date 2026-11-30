"""Check the paired-product decoding theorem on explicit wedge coordinates."""

from collections import Counter
from math import comb, gcd, isqrt


def check(ok):
    if not ok:
        raise AssertionError("paired-product check failed")


def prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n) + 1))


def read(q, a, b):
    alpha = (q + 1) // 2
    return a * b % q, (alpha - a) * (alpha - b) % q


def fibres(q):
    m = q // 2
    return Counter(read(q, a, b) for a in range(1, m + 1)
                   for b in range(a, m + 1))


def hcount(n, arcs):
    rows = [(1 << n) - (1 << (v + 1)) for v in range(n)]
    for i, j in arcs:
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i
    dp = [[0] * n for _ in range(1 << n)]
    for v in range(n):
        dp[1 << v][v] = 1
    for mask in range(1, 1 << n):
        for v, count in enumerate(dp[mask]):
            if count:
                available = rows[v] & ~mask
                while available:
                    bit = available & -available
                    dp[mask | bit][bit.bit_length() - 1] += count
                    available -= bit
    return sum(dp[-1])


def order_of_four(n):
    x, k = 4 % n, 1
    while x != 1:
        x = 4 * x % n
        k += 1
    return k


def main():
    for q in range(3, 252, 2):
        m = q // 2
        groups = fibres(q)
        pairs = sum(comb(count, 2) for count in groups.values())
        predicted = sum(m - d - e for d in range(1, m) for e in range(d, m-d)
                        if (d * e) % q == 0)
        check(pairs == predicted)
        check((pairs == 0) == (prime(q) or q in (9, 15, 21)))
        center = Counter((s, t*t % q) for s in (m, m+1)
                         for t in range(s % 2, min(s-2, 2*m-s)+1, 2))
        check(max(groups.values()) == max(center.values()))
        central = [read(q,a,m+1-a) for a in range(1,(m+1)//2+1)]
        check((len(set(central)) == len(central)) == (prime(q) or q in (9,15,21,25,33)))
        phase = {(read(q,a,b),(1+pow(2,b-a+1,24)) % 24)
                 for a in range(1,m+1) for b in range(a,m+1)}
        check((len(phase) == m*(m+1)//2) == (prime(q) or q in (9,15,21,25)))
        for a in range(1, m + 1):
            x = a if a % 2 else a + q
            for sign in (-1, 1):
                numerator = 3*x + sign
                power = numerator & -numerator
                y = numerator // power
                for b in range(a, m + 1):
                    p, r = read(q, a, b)
                    s = (m+1 + 2*(p-r)) % q
                    recovered = sign * (power * (y*b % q) - 3*p) % q
                    check((s-recovered, recovered) == (a,b))
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        q, m = p*p, p*p // 2
        groups = fibres(q)
        loss = m*(m+1)//2-len(groups)
        blue_tile_count = (m+1)//2
        blue_readings = sum(x == y for x,y in groups)
        check(loss == (p-3)*(p*p-3*p-2)//8)
        check(blue_tile_count-blue_readings == (p+1)//4-1)
        check(max(groups.values()) == (p+3)//4)
        for n in (3, 5, 7, 9, 11, 17, 31):
            seen = set()
            repeats = False
            for a in range(1, m+1):
                for b in range(a, m+1, p):
                    key = (a+b,(1+pow(2,b-a+1,n)) % n)
                    if key in seen:
                        repeats = True
                        break
                    seen.add(key)
                if repeats:
                    break
            order = order_of_four(n)
            check((not repeats) == (order // gcd(order,p) >= (p+3)//4))
    for q, a, b, expected in ((25,1,11,2049),(25,6,6,3),
                               (27,1,13,8193),(27,4,10,129)):
        h = hcount(q//2+2,[(a-1,b+1)])
        check(h == expected == 1+2**(b-a+1))
        print(q, (a,b), read(q,a,b), h, h % 24, h % 11)
    for q, a, d, e in ((25,1,5,5),(27,1,3,9)):
        arcs = [(a-1,a+d+e+1),(a+d-1,a+e+1)]
        length, inner = d+e+2, e-d+2
        expected = 1 + 2**(length-1) + 2**(inner-1) + 2**(2*d-1)*(3**(inner-1)-1)
        check(hcount(q//2+2,arcs) == expected)
        print(q, "both nested arcs", expected)
    print("All odd q through 251 and prime squares through 31 squared passed.")


if __name__ == "__main__":
    main()
