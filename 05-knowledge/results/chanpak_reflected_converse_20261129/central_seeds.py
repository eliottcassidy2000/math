"""Exact target inverse for centrally reflected, gain-preserving pairs on a transitive spine."""
from argparse import ArgumentParser
from functools import lru_cache
from pathlib import Path
import sys

PRIOR = Path(__file__).resolve().parent.parent / 'pfaffian_pentagon_boundary_20261129'
sys.path.insert(0, str(PRIOR))
from reflected_ports import flip_heights


def bits(mask, n):
    return tuple((mask >> j) & 1 for j in range(n))


def carry_pair(k, *, nearest_swap):
    a = (1,) + (0,) * k + (0,) + (1,) * k + (0,)
    b = list((0,) + (1,) * k + (0,) + (0,) * k + (1,))
    if not nearest_swap:
        b[k], b[k+2] = a[k], a[k+2]
    return a, tuple(b)


def carry_check():
    for k in range(1, 16):
        a, b = carry_pair(k, nearest_swap=True)
        lo, hi = sorted(flip_heights(a, b))
        mid = 6*9**k + 9*4**k - 8*3**k + 4
        assert (lo, hi) == (mid - 1, mid + 1)
        if k < 2:
            continue
        a, b = carry_pair(k, nearest_swap=False)
        lo, hi = sorted(flip_heights(a, b))
        three_mid = (30 - 3*(2**(k-1)) - 48*3**k
                     + 57*2**(2*k-1) - 10*6**k + 18*9**k)
        assert 3*(lo+1) == three_mid and hi == lo+2
        if k >= 10:
            v2_k = (k & -k).bit_length() - 1
            assert ((lo + 1) & -(lo + 1)).bit_length()-1 == 4+v2_k


def spectrum(cap):
    """One ordered mask pair per attainable midpoint at most cap. Bit zero is first."""
    if cap <= 2:
        return {}
    max_span = (cap-2).bit_length()
    result = {}
    for n in range(2, 2*max_span+1):
        domain = (1 << n) - 1

        @lru_cache(maxsize=65536)
        def cost(a):
            # Binary prefix and suffix need no per-edge site scan.
            rev = int(f'{a:0{n}b}'[::-1], 2)
            return tuple(1 + (rev >> (n-j+1)) + ((domain ^ a) >> (j+2))
                         for j in range(n))

        def legal(a, known):
            ones = a & known
            zeros = (~a) & known
            if not ones or not zeros:
                return True
            return zeros.bit_length() - (ones & -ones).bit_length() <= max_span

        def test(a, b):
            if a >= b:
                return
            changed = a ^ b
            half_gain = 0
            ws = cost(a)
            while changed:
                bit = changed & -changed
                half_gain += ws[bit.bit_length()-1] * (1 if a & bit else -1)
                changed ^= bit
            if abs(half_gain) != 1:
                return
            before, after = flip_heights(bits(a, n), bits(b, n))
            assert after - before == 2*half_gain
            mid = (before+after)//2
            if mid <= cap and mid not in result:
                result[mid] = (n, a, b) if before < after else (n, b, a)

        def extend(j, a, b, known):
            if not legal(a, known) or not legal(b, known):
                return
            k = n-1-j
            if j > k:
                test(a, b)
                return
            left, right = 1 << j, 1 << k
            layer = known | left | right
            if j == k:
                extend(j+1, a, b, layer)
                extend(j+1, a|left, b|left, layer)
                return
            for x, y in ((0, 0), (left|right, left|right), (left, left),
                         (right, right), (left, right), (right, left)):
                if j or (x, y) != (right, right):
                    extend(j+1, a|x, b|y, layer)
        extend(0, 0, 0, 0)
    return result


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--cap', type=int, default=8300)
    args = parser.parse_args()
    carry_check()
    profiles = spectrum(args.cap)
    print('midpoints:', len(profiles), sorted(profiles))
    for t in (28, 496, 8128):
        if t > args.cap:
            continue
        if t in profiles:
            print(t, 'crossed by', profiles[t])
        else:
            below = max((p for p in profiles if p<t), default=None)
            above = min((p for p in profiles if p>t), default=None)
            print(t, 'absent; bracket and witnesses:', below, profiles.get(below),
                  above, profiles.get(above))
    if args.cap == 8300:
        assert len(profiles) == 63
        assert all(k not in profiles for k in (28,496,8128))
