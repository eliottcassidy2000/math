"""Check color-directed ancestry, physical carries and low-digit cylinders."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt


@lru_cache(None)
def fib(i):
    return i if i < 2 else fib(i - 2) + fib(i - 1)


@lru_cache(None)
def children(tile, depth):
    """A shared grammar node is (tile, depth). At depth zero it is a unit cell."""
    if not depth:
        return ()
    if depth == 1:
        colors = {'U': 'CA', 'V': 'B'}[tile]
    else:
        colors = {'U': 'UV', 'V': 'U'}[tile]
    return tuple((color, depth - 1) for color in colors)


def cursors(node, siblings=()):
    """Visit cells in order, passing only complete blocks on their left ancestry."""
    prior = siblings
    kids = children(*node)
    if not kids:
        yield node[0], prior
    for child in kids:
        yield from cursors(child, prior)
        prior += (child,)


def block_index(node):
    tile, depth = node
    if not depth:
        assert tile == 'C'
        return 2
    assert tile == 'U'
    return depth + 2


def zeck(n):
    i = 2
    while fib(i + 1) <= n:
        i += 1
    result = []
    while n:
        if fib(i) <= n:
            result.append(i)
            n -= fib(i)
        i -= 1
    return tuple(result)


def prefix_phase(n):
    """floor(n/phi) in exact integers."""
    return (isqrt(5*n*n) - n) // 2


def tail_address(b, s, m):
    return b + fib(s + 1)*m + fib(s)*prefix_phase(m + 1)


def run():
    depth = 18
    size = fib(depth + 2)  # 6765 cells in the root
    counts = Counter()
    words = []
    supports = []
    total_consumed = 0
    for n, (color, siblings) in enumerate(cursors(('U', depth))):
        support = tuple(map(block_index, siblings))
        assert support == zeck(n)
        supports.append(set(support))
        words.append(color)
        if n + 1 == size:
            break
        old = list(support)
        expected = {'C': None, 'A': 2, 'B': 3}[color]
        consumed = 0
        while old and old[-1] == expected:
            old.pop()
            consumed += 1
            expected += 2
        assert bool(consumed) == (color != 'C')
        last = 2 if color == 'C' else expected - 1
        assert tuple(old + [last]) == zeck(n + 1)
        counts[color, consumed] += 1
        total_consumed += consumed
        assert total_consumed == n + 1 - len(zeck(n + 1))
    assert ''.join(words[:17]) == 'CABCACABCABCACABC'

    for k in range(1, 11):
        low = tuple(range(2,k + 2))
        observed = {}
        for n, support in enumerate(supports):
            pattern = tuple(int(i in support) for i in low)
            observed.setdefault(pattern, []).append(n)
        for w in product((0,1), repeat=k):
            if any(x and y for x,y in zip(w,w[1:])):
                assert w not in observed
                continue
            b = sum(fib(i)*x for i,x in zip(low,w))
            s = k + w[-1]
            terms = observed[w]
            assert terms == [tail_address(b,s,m) for m in range(len(terms))]
            assert tail_address(b,s,len(terms)) >= size
        assert sum(w[-1] for w in observed) == fib(k)
        # Number of legal low paths realizing all designated marks through the last mark.
        for mask in range(1, 1 << k):
            marks = [i for j,i in enumerate(low) if mask & (1 << j)]
            if marks[-1] != low[-1]:
                continue
            expected = fib(marks[0] - 1)
            for left,right in zip(marks,marks[1:]):
                expected *= fib(right - left - 1)
            assert sum(all(w[i-2] for i in marks) for w in observed) == expected

    for r in range(1,8):
        for color, start in (('A',2),('B',3)):
            width = start + 2*r - 2
            b = sum(fib(i) for i in range(start,width+1,2))
            m = 0
            while tail_address(b,width,m) < size - 1:
                m += 1
            assert m == sum(v for (c,j),v in counts.items() if c == color and j >= r)
    print('Verified',size,'cursor positions,',size-1,'updates and all legal cylinders through ten digits.')
    print('First 17 letters:', ''.join(words[:17]))
    print('Total consumed blocks:',total_consumed)


if __name__ == '__main__':
    run()
