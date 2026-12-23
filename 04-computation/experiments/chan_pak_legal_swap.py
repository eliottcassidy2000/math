"""Legal Nim-preserving core swaps for fixed third-slot gaps."""
from functools import reduce
from itertools import product
from operator import xor

from chan_pak_five_terminal_motion import SEEDS
from chan_pak_quintic_gaps import CODES
from chan_pak_prescribed_answer import read_code, strong
from chan_pak_independent_movers import slots
from chan_pak_two_apex_23_61 import transfer


def area(u, v):
    x = y = total = 0
    for i, (a, b) in enumerate(zip(u, v)):
        total += int(a)*(y-(int(v[i-1]) if i else 0))
        total -= int(b)*(x-(int(u[i-1]) if i else 0))
        x, y = 2*x+int(a), 2*y+int(b)
    return total


def nim(s, offset=0):
    return reduce(xor, (offset+i for i, a in enumerate(s, 1) if a == '1'), 0)


def main():
    cases = [
        (SEEDS[0], '10000010', 124, 3560, 1454, -2),
        (((2245, 36164, 302271), '111100111101001111101111111110110101',
          '110010001110111111011111101101110111'), '1010', 140, 224, 1794, -10),
        (((809, 17560, 177435), *CODES), '1010000', 174, 808, 540, 50),
    ]
    for ((g, k, z), lo, hi), u, r, period, t, step in cases:
        for i, code in enumerate((lo, hi)):
            terminal = read_code(9, code)
            assert strong(terminal) and slots(terminal) == (g, k, z+240*i)
        v = u[::-1]
        d = int(u, 2)-int(v, 2)
        delta = area(u, v)
        assert pow(2, period, g) == 1 and period % 8 == 0
        assert (k << r) % g == t and not t % 2
        assert g*delta+d*t == step
        assert nim(u, r+5) == nim(v, r+5)
        f = bin((k << r)//g)[2:]
        assert len(f) == r+5 and f[-1] == '0'
        free = []
        for i in range(6, 5+r//2):
            if f[i-1:i+2] == '010' and (not free or i-free[-1] >= 8):
                free.append(i)
        assert free
        xs = set()
        for bits in product((0, 1), repeat=len(free)):
            moves = dict(zip(free, bits))
            left, tail = list(f), ['0']*r
            for j in range(5, len(f)):
                if moves.get(j, (j-5) % 2 == 0):
                    tail[j-5], left[j] = f[j], '0'
            pre = ''.join(left)
            end = ''.join(tail[::-1])
            assert int(pre, 2)+int(end[::-1], 2) == int(f, 2)
            a, b = pre+u+end, pre+v+end
            assert a[0] == b[0] == '1' and '11' not in a and '11' not in b
            assert nim(a) == nim(b) and a.count('1') == b.count('1')
            rows = [transfer([2*int(i)+int(j) for i, j in zip(s, q)])[1:]
                    for s, q in [(a, b), (b, a)]]
            assert tuple(y-x for x, y in zip(*rows)) == (
                delta-d*int(f, 2), d << r, 0)
            x = rows[0][2]//2
            assert x > 0 and x not in xs
            xs.add(x)
            counts = [[g*A+k*B+(z+240*j)*C for j in (0, 1)] for A, B, C in rows]
            assert counts[1][0]-counts[0][0] == step
            assert all(high-low == 480*x for low, high in counts)
        print('g, width, step, free sites, distinct gaps', g, len(a), step, free, len(xs))


if __name__ == '__main__':
    main()
