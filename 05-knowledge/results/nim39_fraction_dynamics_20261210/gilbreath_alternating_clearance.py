"""Finite local witnesses for the four-step bound and exterior parity estimate."""
from itertools import product


def fold(row):
    return [abs(a-b) for a,b in zip(row,row[1:])]


def blocks():
    # Four alternating extensions from column 2 always end in column 0.
    good = paid = switched = free = 0
    for a in product(range(4),repeat=9):
        if a[2] != 1:
            continue
        rows = [a]
        for _ in range(4):
            rows.append(fold(rows[-1]))
        for directions in ('LRLR','RLRL'):
            x = 2
            for i,c in enumerate(directions):
                if rows[i][x + (1 if c == 'R' else -1)] != 0:
                    break
                x -= c == 'L'
            else:
                assert x == 0 and rows[-1][0] == 1
                good += 1
                for d,h in enumerate(rows[-1]):
                    if h < 2 or not (a[d] % 2 or a[d+1] % 2):
                        continue
                    z = d
                    for row in rows[-2::-1]:
                        assert row[z] != row[z+1]
                        z += row[z] < row[z+1]
                    if a[z] > h:
                        paid += 1
                        assert z-2 <= d+2
                    else:
                        free += 1
                        assert all(t % h == 0 for t in a[d:d+5])
                        w = d + (a[d] == 0)
                        assert 0 < w-2 <= d-1 and a[w] >= h
                        switched += (w != z)
    assert paid and free and switched
    print('alternating routes, paid, free, changed cell', good, paid, free, switched)


def outside():
    count = 0
    for width in range(1,11):
        p = 1 << (width-1).bit_length()
        for phase in range(3):
            for a in product(range(2), repeat=width-1):
                row = list(a)
                sums = [0]*width
                for t in range(3*p):
                    v = [int((t-phase) % 3 != 0)] + row
                    sums = [x+y for x,y in zip(sums,v)]
                    row = fold(v)
                assert all(p <= x <= 2*p for x in sums)
                assert row == list(a)
                count += width
    print('exterior column checks', count)


if __name__ == '__main__':
    blocks()
    outside()
