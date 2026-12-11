"""Direct finite checks of the derivative Gram identity and its Collatz sibling."""
from collections import Counter


def energy(values):
    n = len(values)
    full = odd = 0
    for d in range(n):
        row = Counter(values[x] ^ values[x^d] for x in range(n))
        norm = sum(c*c for c in row.values())
        full += norm
        if d & 1:
            odd += norm
    return full, odd


def check(values):
    a, b = ([v >> 1 for v in values[bit::2]] for bit in (0,1))
    count, odd = energy(values)
    # Parent and child raw normalizing denominators have ratio four.
    assert 2*(energy(a)[0]+energy(b)[0]) == 2*count - 3*odd


def tree_maps(h):
    if h == 0:
        return [[0]]
    prior = tree_maps(h-1)
    return [[(2*(a if i%2 == 0 else b)[i//2]) + ((i%2)^swap)
             for i in range(1<<h)]
            for swap in (0,1) for a in prior for b in prior]


def parity(x,h):
    word = 0
    for i in range(h):
        if x & 1:
            word |= 1 << i
            x = 3*x+1
        x //= 2
    return word


if __name__ == '__main__':
    for h in (1,2,3):
        for values in tree_maps(h):
            check(values)
    for h in range(1,9):
        values = [parity(x,h) for x in range(1<<h)]
        assert [v>>1 for v in values[1::2]] == [parity(3*x+2,h-1) for x in range(1<<(h-1))]
        check(values)
    print('All binary-tree permutations through width three and native sections through width eight passed.')
