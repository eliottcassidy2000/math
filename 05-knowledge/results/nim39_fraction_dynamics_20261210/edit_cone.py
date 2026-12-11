"""Exact inverse-tree maximum and small unrestricted boundary checks for EDIT-MASS."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations

from edit_mass import prefix


def inverse_maximum(n):
    powers = [3**i for i in range(n+1)]
    inverses = [pow(2**n, -1, modulus) for modulus in powers]
    nodes = [Counter() for _ in powers]

    def words(i, weight, offset):
        if i == n:
            residue = offset * inverses[weight] % powers[weight]
            nodes[weight][residue] += 1
            return
        words(i+1, weight, offset)
        words(i+1, weight+1, 3*offset + (1 << i))

    words(0, 0, 0)
    best, witness = 0, 0
    for k, level in enumerate(nodes):
        for residue, count in level.items():
            # All previously processed node values already count their ancestors.
            for j in range(k-1, -1, -1):
                ancestor = residue % powers[j]
                if ancestor in nodes[j]:
                    count += nodes[j][ancestor]
                    break
            level[residue] = count
            if count > best:
                best, witness = count, residue
    return best, witness


@cache
def predecessor_count(n, z):
    if n == 0:
        return 1
    count = predecessor_count(n-1, 2*z)
    if z % 3 == 2:
        count += predecessor_count(n-1, (2*z-1)//3)
    return count


def check_shell(r):
    groups = defaultdict(list)
    for a in range(1 << r):
        w, t = prefix(a, r)
        groups[w.bit_count(),t].append(a)
    for group in groups.values():
        for x,y in combinations(group,2):
            # Groups were accumulated in increasing ordinary address order.
            k = (x^y).bit_length()
            half = 1 << (k-1)
            h = r-k+1
            assert x//half + 1 == y//half
            assert (x//half) % 2 == 0
            lower = prefix((x % half)-half, k-1)[1]
            upper = prefix(y % half, k-1)[1]
            assert -(1 << h) <= lower < 0 <= upper < 3**h


if __name__ == '__main__':
    for n in range(1, 8):
        assert inverse_maximum(n)[0] == max(predecessor_count(n,z) for z in range(3**n))
    best, witness = inverse_maximum(19)
    assert best == 628 == predecessor_count(19,witness)
    for r in range(3, 12):
        check_shell(r)
    print(f'19-step maximum {best}, attained at {witness}; every pair of endpoints checked through width 11.')
