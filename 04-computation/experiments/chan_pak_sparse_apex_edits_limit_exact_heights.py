"""Check the two binary sums for every signed difference up to a finite width."""
from collections import Counter
from itertools import product

from chan_pak_prescribed_subtraction_at_fixed_ends import check, count


def coefficient(side, i):
    return sum(s*((1 << (abs(j-i)-1)) + (abs(j-i) == 1))
               for j, s in enumerate(side) if s)


def inspect(d):
    n = len(d)
    lo = sum(s << j for j, s in enumerate(d))
    hi = sum(s << (n-j-1) for j, s in enumerate(d))
    check(hi != 0 and lo != 0)
    free = [i for i, s in enumerate(d) if not s]
    # All A, B are multiplied by 2**n.
    right = [i for i in free if abs(hi << i) >= abs(lo << (n-1-i))]
    left = [i for i in free if i not in right]
    for side, z, slope in ((right, d, hi), ([n-1-i for i in left], d[::-1], lo)):
        if not side:
            continue
        unit = abs(slope << min(side))
        error = sum(abs((coefficient(z, i) << n) - (slope << i)) for i in side)
        check(error <= 16*unit)
    x = ['1' if s == 1 else '0' for s in d]
    y = ['1' if s == -1 else '0' for s in d]
    start = count(x) - count(y)
    coeff = [coefficient(d, i) for i in free]
    hist = Counter()
    for digits in product((0, 1), repeat=len(free)):
        for i, bit in zip(free, digits):
            x[i] = y[i] = str(bit)
        gap = count(x) - count(y)
        check(start-gap == sum(v*b for v, b in zip(coeff, digits)))
        hist[gap] += 1
    mx = max(hist.values())
    check(mx <= 33 << min(len(left), len(right)))
    return mx, len(free)


def carry_tests():
    def extend(p, q, c, e, width):
        states = Counter({(c, e): 1})
        for _ in range(width):
            new = Counter()
            for (x, y), count0 in states.items():
                for i in (0, 1):
                    j = i ^ (x & 1)
                    z = 2*y-p*i+q*j
                    if -q < z < p:
                        new[(x+p*j-q*i)//2, z] += count0
            states = new
        return states

    def rev(x, m):
        return int(format(x, '0%db' % m)[::-1], 2)

    def bound(p, q, m):
        h = abs(p-q)
        length = (h & -h).bit_length()
        b, r = divmod(m, length)
        return (1 << r)*(3 << (length-2))**b

    for p, q in product(range(1, 16, 2), repeat=2):
        if p == q:
            check(extend(p, q, 0, 0, 8)[0, 0] == 256)
            continue
        width = ((p-q) & -(p-q)).bit_length()
        for c, e in product(range(1-q, p), repeat=2):
            check(sum(extend(p, q, c, e, width).values()) <= bound(p, q, width))
    for a, b in [(41, 37), (125, 103), (209, 139), (181, 173),
                 (349, 207), (229, 185), (5, 3), (5, 7)]:
        for p, q in ((a, b), (b, a)):
            for m in range(1, 11):
                total = 0
                for x in range(1 << m):
                    y, remainder = divmod(q*x, p)
                    if not remainder and y < 1 << m:
                        total += q*rev(y, m) == p*rev(x, m)
                check(extend(p, q, 0, 0, m)[0, 0] == total <= bound(p, q, m))
    print("opposite carry bounds and direct multiplication passed")


def main():
    carry_tests()
    # The zero vector is deliberately outside the theorem.
    for n in range(1, 10):
        cases = 0
        ratios = []
        for d in product((-1, 0, 1), repeat=n):
            if not any(d):
                continue
            mx, f = inspect(d)
            ratios.append(mx / (1 << (f//2)))
            cases += 1 << f
        check(cases == 4**n-2**n)
        print('width', n, 'ordered pairs', cases, 'max ratio', max(ratios))
    # A long near-cancellation has both signed absolute values equal to three.
    d = [1]+[-1]*80+[1]
    check(sum(s << i for i, s in enumerate(d)) == 3)
    check(inspect(d) == (1, 0))
    # The single-change family has at least 2**(h-1)-2 strong pairs for gap two.
    for h in range(2, 9):
        tested = 0
        for a in range(1 << (h-1), (1 << h)-2):
            b = ''.join('1' if v == '0' else '0' for v in format(a+2, 'b')[::-1])
            w = format(a, 'b')
            check(count(w+'1'+b) - count(w+'0'+b) == 2)
            tested += 1
        check(tested == (1 << (h-1))-2)
    # Verify 1/2+H_2(47/500)+47/1000 < 997/1000 without rounding.
    check(500**500 < (1 << 225)*47**47*453**453)
    print("entropy cutoff and lower bound controls passed")


if __name__ == '__main__':
    main()
