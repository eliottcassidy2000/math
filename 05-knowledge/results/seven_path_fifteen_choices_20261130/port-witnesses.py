"""Literal small tournaments witnessing the three-cycle and one-cycle results."""
from collections import Counter
from itertools import combinations, permutations


def rows(n, back):
    result = [0]*n
    for i, j in combinations(range(n), 2):
        if (i, j) in back:
            i, j = j, i
        result[i] |= 1 << j
    return result


def measured(g):
    n = len(g)
    paths = [w for w in permutations(range(n))
             if all(g[i] & (1 << j) for i,j in zip(w,w[1:]))]
    cycles = {w for w in paths if w[0] == 0 and g[w[-1]] & 1}
    return len(paths), cycles


def with_ports(m, back, low, high):
    r = rows(m, back) + [0]*(low+high)
    for j in range(m, len(r)):
        for i in range(j):
            if i < m:
                earlier_wins = (i != 0) if j < m+low else (i == 1)
            else:
                earlier_wins = (i < m+low) == (j < m+low)
            winner, loser = (i,j) if earlier_wins else (j,i)
            r[winner] |= 1 << loser
    return r


def check_prime_rigid(g):
    for size in (2,3,4):
        for block in combinations(range(5), size):
            assert any(len({(g[v] >> w) & 1 for w in block}) > 1
                       for v in range(5) if v not in block)
    assert sorted(row.bit_count() for row in g) == [1,1,2,3,3]


if __name__ == '__main__':
    simple = rows(7, {(0,4),(2,6),(4,6)})
    h, cycles = measured(simple)
    assert h == 55 and len(cycles) == 3
    population, closing = Counter(), Counter()
    for word in permutations(range(7)):
        steps = list(zip(word, word[1:]))
        if all(simple[i] & (1 << j) for i,j in steps):
            descents = tuple(sorted((i+1,j+1) for i,j in steps if i > j))
            population[descents] += 1
            closing[descents] += int(bool(simple[word[-1]] & (1 << word[0])))
    assert sorted((population[key],closing[key]) for key in population) == [(1,0),(2,1),(6,2),(8,3),(14,5),(24,10)]
    print('Sparse board, 1-based cycle words:',
          [''.join(str(i+1) for i in w) for w in sorted(cycles)])

    for m, original, reversal, profiles, num_cycles in [
        (4, set(), (0,2), [(15,11,5,4),(15,9,6,4)], 1),
        (5, {(1,3)}, (0,4), [(55,41,25,18),(67,36,30,16)], 3)
    ]:
        for u, v in [(1,1),(2,1),(1,2),(2,2)]:
            old_cycles = None
            for back, (h,a,b,c) in zip((original, original | {reversal}), profiles):
                total, cycles = measured(with_ports(m,back,u,v))
                x, y = (1<<u)-2, (1<<v)-2
                assert total == h+a*x+b*y+c*x*y
                assert len(cycles) == num_cycles
                if old_cycles is not None:
                    assert cycles == old_cycles
                old_cycles = cycles
    check_prime_rigid([6,28,8,1,13])
    check_prime_rigid([10,28,25,16,1])
    print('Both two-port polynomials, shared cycles and rigidity certificates passed')
