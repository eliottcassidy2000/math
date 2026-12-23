"""Exact small checks for the simultaneous Fibonacci-word count sieve."""
from math import isqrt
from chan_pak_berggren_children import FORMS, cost, ROWS


def heights(u, v):
    return [h + a*u + b*v for h, a, b in FORMS]


def trial(h):
    assert h > 1 and h % 2
    return next((p for p in range(3, isqrt(h)+1, 2) if h % p == 0), h)


def main():
    for p, r, t in [(3, 1, 1), (5, 0, 1), (7, 0, 2),
                    (11, 0, 2), (23, 0, 0), (101, 1, 0)]:
        assert all(h % p for h in heights(r, t))
    for p in [13, 17, 19, 29, 31, 37, 41, 43, 47]:
        sizes = set()
        for r in range(p):
            forbidden = {-(h+a*r)*pow(b, -1, p) % p for h, a, b in FORMS}
            assert forbidden == {t for t in range(p) if any(h % p == 0 for h in heights(r, t))}
            sizes.add(len(forbidden))
            for t in range(p):
                if len(forbidden) == 12:
                    break
                forbidden.add(t)
            assert len(forbidden) == 12
        assert min(sizes) < 12
    for u in range(2**15):
        w = 0
        address = 0
        for i in bin(u)[2:]:
            w -= int(i)*((address+1)//2)
            address = 2*address+int(i)
        assert cost(u) == u-u%2+2*w
    for length in range(1, 9):
        for d in range(1, 16):
            for x in range(2**length):
                r = int(format(x, '0%db' % length)[::-1], 2)
                v = (d << (length+1)) + x
                assert cost(v) == cost(d)+d*((2 << length)-1-2*r)+cost(x)+d%2
                for k in (2, 5, 9):
                    assert cost(v << k) == ((1 << k)-1)*v+cost(v)+v%2
    for u, expected, indices in [(2688812320, 2640229696, [4, 8, 9, 10, 11]),
                                 (313043104, 306828280, [0, 4, 5, 6, 8, 10, 11])]:
        v = cost(u)
        assert v == expected and u % 4 == v % 4 == 0 and '11' not in bin(u)
        values = heights(u, v)
        a, p, b, twin = values[len(ROWS):]
        assert 9*p-11*a == 2*u+2 and twin == b+2
        assert [i for i, h in enumerate(values) if trial(h) == h] == indices
        print(u, [values[i] for i in indices], "septuples", 7*a, 7*p)


def extensions():
    from chan_pak_binary_collapse_of_triangle_blocks import rc, split
    for r, j, c in [(3, 0, 425), (6, 0, 833), (6, 1, 827)]:
        p, q = bin(3*r)[2:], bin(5*r)[2:]
        top = p+'0101'+str(1-j)
        end = str(j+(r&1))+rc(q+'1001')
        rho = (1 << len(end))-1-int(end[::-1], 2)
        assert top[0] == '1' and end.endswith('00')
        points = [(3, 1, 1), (5, 0, 1), (7, 0, 2), (11, 0, 2),
                  (13, 0, 2), (23, 0, 0), (101, 1, 0)]
        if j:
            points[2:5] = [(7, 2, 1), (11, 0, 4), (13, 0, 7)]
        for prime, a, f in points:
            values = heights(a, f)+[1+f, c+9*f, c+2+9*f]
            assert all(v % prime for v in values)
        for x in ['','10','01001','1010101','001000010010101000010100']:
            mid = str(1-j)+'0'+x+'00'+str(j+(r&1))
            bits = p+'0101'+mid+rc(q+'1001')
            assert bits == top+'0'+x+'00'+end
            u = int(bits, 2)
            w = int(top+'0'+x+'00', 2)
            f = cost(u)
            assert f == cost(w)+rho*w+cost(int(end, 2))
            left = list(p)+['01','01']+list(mid+rc(q+'1001'))
            right = list(q)+['10','01']+list(rc(p+'0101'+mid))
            assert split(left) == c+9*f and split(right) == c+9*f+2
            if r == 3 and len(x) == 24:
                assert (u, f) == (20551574790496, 20028176559736)
                a = heights(u, f)[8]
                primes = [1+f, c+9*f, c+2+9*f, a]
                assert all(trial(h) == h for h in primes)
                print("Common parent, replacement twins, paired prime", primes, "septuple", 7*a)


if __name__ == "__main__":
    main()
    extensions()
