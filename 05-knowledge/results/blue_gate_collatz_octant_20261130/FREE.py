"""Small-prime portion of the free-sign gate classification."""
from math import isqrt

from WALK import walk_count


def run(limit=10**6):
    least = list(range(limit))
    for d in range(2, isqrt(limit-1) + 1):
        if least[d] == d:
            for n in range(d*d, limit, d):
                if least[n] == n:
                    least[n] = d
    survivors, nonprimitive, worst = [], 0, (0, 0)
    for p in range(7, limit, 2):
        if least[p] != p:
            continue
        t = (p + (1 if p % 3 == 2 else -1)) // 3
        order, n = p-1, p-1
        while n > 1:
            factor = least[n]
            while n % factor == 0:
                n //= factor
            while order % factor == 0 and pow(2, order // factor, p) == 1:
                order //= factor
        if order == p-1:
            continue
        nonprimitive += 1
        bad = 0
        for y in range(1, t+1):
            inverse = pow(y, -1, p)
            if all(pow((3*y-shift)*inverse % p, order, p) != 1 for shift in (2, 4)):
                bad += 1
                if bad == 2:
                    worst = max(worst, (y, p))
                    break
        if bad <= 1:
            survivors.append((p, bad, walk_count(p, None)))
    if limit == 10**6:
        expected = [(7, 0, 3), (17, 0, 2)]
        if survivors != expected or nonprimitive != 49156 or worst != (71, 333791):
            raise RuntimeError((survivors, nonprimitive, worst))
    print('nonprimitive primes with 5 < p <', limit, ':', nonprimitive)
    print('largest second failure position and attaining prime:', worst)
    print('survivors (prime, blocked ascents, all-sign path count):', survivors)


if __name__ == '__main__':
    run()
