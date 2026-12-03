"""Five-site four-arc switches, a detecting vertex, and Gaussian clock charts."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations

EDGES = tuple(combinations(range(5), 2))
FULL = (1 << len(EDGES)) - 1
PERMS = tuple(permutations(range(5)))


def carousel(positions):
    return sum((0 < (positions[j] - positions[i]) % 5 <= 2) << k
               for k, (i, j) in enumerate(EDGES))


def parity(positions):
    return sum(positions[i] > positions[j] for i, j in EDGES) % 2


def switches():
    states = sorted({carousel(s) for s in PERMS})
    sheet = sorted({carousel(s) for s in PERMS if parity(s) == 0})
    axes = sorted({min(t, FULL ^ t) for t in sheet})
    assert axes == [76, 217, 313, 341, 355, 410]
    oriented = axes + [FULL ^ t for t in axes]
    J = {carousel(s): carousel([2*v % 5 for v in s]) for s in PERMS}
    generators = []
    for k in range(5):
        incident = sum(1 << i for i, edge in enumerate(EDGES) if k in edge)
        def neighbor(t):
            answer, = [u for u in states if (t ^ u).bit_count() == 4
                       and (t ^ u) & incident == 0]
            return answer
        generators.append(tuple(oriented.index(neighbor(t)) for t in oriented))
        for t in states:
            assert J[J[t]] == (FULL ^ t)
            assert J[neighbor(t)] == (FULL ^ neighbor(J[t]))
            assert len({t, J[t], J[J[t]], J[J[J[t]]]}) == 4
    masks = [tuple(p[i] % 6 for i in range(6)) for p in generators]
    assert all({p[i] for p in masks} == set(range(6)) - {i} for i in range(6))

    def word(s):
        p = tuple(range(12))
        for char in s:
            p = tuple(generators[int(char)][v] for v in p)
        return p
    for w, pair in [('0102324', (2, 5)), ('0102343', (1, 4)), ('0102423', (0, 3)),
                    ('0121304', (0, 1)), ('0121343', (3, 5))]:
        p = word(w)
        assert tuple(i for i in range(6) if p[i] % 6 != i) == pair
        assert p[pair[0]] % 6 == pair[1] and p[pair[1]] % 6 == pair[0]
    p = word('0120310213')
    assert all(p[i] % 6 == i for i in range(6))
    assert [i for i in range(6) if p[i] >= 6] == [0, 5]
    print('Axes', axes, 'matchings', masks, 'W(D6) projection and kernel certified')
    return states


def rows(t):
    out = [0] * 5
    for k, (i, j) in enumerate(EDGES):
        if t >> k & 1:
            out[i] |= 1 << j
        else:
            out[j] |= 1 << i
    return out


def rank(values):
    basis = {}
    for v in values:
        while v and v.bit_length() in basis:
            v ^= basis[v.bit_length()]
        if v:
            basis[v.bit_length()] = v
    return len(basis)


def cut(out, s):
    other = ((1 << len(out)) - 1) ^ s
    return (rank(r & other for i, r in enumerate(out) if s >> i & 1)
            + rank(r & s for i, r in enumerate(out) if other >> i & 1))


def best_panel(values, pop, known_upper):
    pairs = tuple(combinations(pop, 2))
    full = (1 << len(pairs)) - 1
    distinct, cols = set(), []
    for j in range(len(values[0])):
        d = sum(1 << i for i, (a,b) in enumerate(pairs) if values[a][j] != values[b][j])
        if d and d not in distinct:
            distinct.add(d)
            cols.append((j+1, d))
    for k in range(known_upper+1):
        for selection in combinations(cols,k):
            covered = 0
            for _,d in selection:
                covered |= d
            if covered == full:
                return tuple(j for j,_ in selection)
    raise ValueError('no separating panel within bound')


def adaptive_depth(values):
    @cache
    def depth(pop):
        if len(pop) == 1:
            return 0
        answer = len(pop)
        for col in range(len(values[0])):
            bins = {}
            for row in pop:
                bins.setdefault(values[row][col], []).append(row)
            if len(bins) > 1:
                answer = min(answer, 1 + max(depth(tuple(b)) for b in bins.values()))
        return answer
    return depth(tuple(range(len(values))))


def marked_cuts(states):
    for t in states:
        for s in range(1,31):
            assert cut(rows(t), s) == 2*min(s.bit_count(),5-s.bit_count())
    for k in range(3):  # Other sizes follow by simultaneous converse and relabelling.
        wins = 2**k-1
        values = []
        for t in states:
            board = [r | (int(not (wins >> i & 1)) << 5) for i,r in enumerate(rows(t))] + [wins]
            values.append(tuple(cut(board, s) for s in range(1,32)))
        if k == 0:
            assert Counter(Counter(values).values()) == {2:12}
        else:
            panel = best_panel(values, tuple(range(24)), 5)
            assert len(panel) == 5 and adaptive_depth(values) == 4
            for t in states:
                pop = tuple(i for i,u in enumerate(states) if u == t or (u^t).bit_count() == 4)
                assert len(best_panel(values, pop, 2)) == 2
            print('Probe wins', k, 'fixed panel', panel, 'adaptive depth 4; local panel 2')


PROFILES = ((0,1,2,3,4), (1,1,2,3,3), (1,2,2,2,3), (2,2,2,2,2))


def clocks(q, root):
    counts = Counter()
    for a in range(1,q):
        orbit = (a, -a % q, root*a % q, -root*a % q)
        if a != min(orbit):
            continue
        vertices = (0,) + orbit
        out = [sum(1 << j for j,y in enumerate(vertices) if 0 < (y-x) % q <= q//2)
               for x in vertices]
        profile = tuple(sorted(v.bit_count() for v in out))
        counts[profile] += 1
        if q == 17:
            h = sum(all(out[i] >> j & 1 for i,j in zip(w, w[1:])) for w in PERMS)
            c = sum((out[i] >> j & 1) == (out[j] >> k & 1) == (out[k] >> i & 1)
                    for i,j,k in combinations(range(5),3))
            assert h == (1,9,11,15)[PROFILES.index(profile)]
            assert c == (0,3,4,5)[PROFILES.index(profile)]
    result = [counts[p] for p in PROFILES]
    assert result[0] == result[1] == result[2] and sum(result) == (q-1)//4
    return result


if __name__ == '__main__':
    marked_cuts(switches())
    for m in list(range(2,34,2)) + [64,256]:
        ans = clocks(m*m+1,m)
        assert ans[:3] == [m*m//16]*3
        if m in (2,4,16,256):
            print('clock',m*m+1,'profile counts',ans)

    assert clocks(233,89) == [15,15,15,13]
    print('clock',233,'profile counts',[15,15,15,13])

    exceptional = []
    for q in range(5,97,4):
        for root in range(1,q//2+1):
            if root*root % q == q-1:
                count = clocks(q,root)
                small = sum(min(root*a % q, -root*a % q) <= q//4 for a in range(1,q//4+1))
                assert small == 2*count[0]
                if min(count) == 0:
                    exceptional.append((q,root,count))
    assert exceptional == [(5,2,[0,0,0,1]),(13,5,[1,1,1,0])]
    print('small-modulus failures',exceptional)
