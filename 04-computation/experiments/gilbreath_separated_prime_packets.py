"""Finite controls for separated prime packets. Python 3.10+, standard library."""
from itertools import permutations, product
from math import comb, isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("packet control failed")


def prime(x):
    return x >= 2 and all(x % d for d in range(2, isqrt(x)+1))


def triangle(labels):
    vals = list(labels)
    cells, signs = {}, {}
    for d in range(1, len(labels)):
        nxt = []
        for i, (x, y) in enumerate(zip(vals, vals[1:])):
            cells[i, i+d] = abs(x-y)
            signs[i, i+d] = (x < y) - (x > y)
            nxt.append(abs(x-y))
        vals = nxt
    return cells, signs


def bad_right(labels):
    # Read only the newest diagonal at each extension.
    seen, edge, bad = set(), [], set()
    for j, v in enumerate(labels):
        new = [v]
        for b in edge:
            new.append(abs(new[-1]-b))
        if any(t == 0 or t in seen for t in new[1:]):
            bad.add(j)
        seen.update(new[1:])
        edge = new
    return bad


def exceptions():
    tested = 0
    for n in range(2, 6):
        for a in permutations(range(8), n):
            bad, rev = bad_right(a), bad_right(a[::-1])
            cells, _ = triangle(a)
            good = [v for (i,j), v in cells.items()
                    if j not in bad and n-1-i not in rev]
            check(0 not in good and len(set(good)) == len(good))
            tested += 1
    check(not bad_right((0, 2, 3)) and bad_right((3, 2, 0)) == {2})
    print("exception rule", tested, "hostile one-sided omission detected")


def matrices(n, signs):
    # After halving, changing a label by -2v gives coefficient -1 on v.
    row = [[-int(i == j) for j in range(n)] for i in range(n)]
    coeff = {}
    for d in range(1, n):
        row = [[signs[i, i+d]*(b-a) for a, b in zip(x, y)]
               for i, (x, y) in enumerate(zip(row, row[1:]))]
        for i, v in enumerate(row):
            check(abs(v[i]) == abs(v[i+d]) == 1)
            check(all((v[i+j] - comb(d, j)) % 2 == 0 for j in range(d+1)))
            coeff[i, i+d] = v
    return coeff


def ordered(labels, r):
    count = trials = 0
    for n in range(2, len(labels)+1):
        for a in permutations(labels, n):
            count += 1
            cells, signs = triangle(a)
            check(all(v and v % (30*r) == 0 for v in cells.values()))
            check(len(set(cells.values())) == len(cells))
            check(not bad_right(a))
            coeff = matrices(n, signs)
            hits = [0]*n
            for bits in product((0, 1), repeat=n):
                trials += 1
                moved = [q-2*v for q, v in zip(a, bits)]
                values, actual = triangle(moved)
                check(signs == actual)
                for ij, v in coeff.items():
                    check(values[ij] == cells[ij] + 2*sum(u*w for u,w in zip(v,bits)))
                for d in range(1, n):
                    if all(values[i, i+d] % 6 == 2 for i in range(n-d)):
                        hits[d] += 1
                        check(sum(bits) >= n//(d+1))
                        check(any(x % 5 == 0 for x in moved))
            check(all(hits[d] <= 2**d for d in range(1, n)))
    print("ordered lists", count, "binary flip tests", trials)


def main():
    exceptions()
    actual = (1000043508007, 1000043508127, 1000043508307)
    check(tuple(i for i in range(actual[0], actual[-1]+1) if prime(i)) == actual)
    check(all(i % 30 == 7 for i in actual))
    ordered(actual, 2)
    bank = (1009, 1013, 1019, 1049, 1181, 1873)
    check(all(prime(v) and v > len(bank) for v in bank))
    ordered(tuple(30*100000 + 7 + 30*16*v for v in bank), 16)


if __name__ == "__main__":
    main()
