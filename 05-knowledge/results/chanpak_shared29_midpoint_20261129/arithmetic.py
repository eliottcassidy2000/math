"""The small torsion/flag dictionary and exact square-sum geodesics.

Uses only the October complete size-three through size-five tournament atlases.
The torsion data are transcribed from PPVW section 8.3 and Dujella's Q table.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
import json
import sys
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1]
ATLAS = RESULTS / 'merged_metagraph_black_quotient_bridges_20261020'
# (invariant factors, height exponent, displayed individual rank lower bound)
DATA = {
    '1': ((), Fraction(5, 6), 32),
    'C2': ((2,), Fraction(1, 2), 22), 'C3': ((3,), Fraction(1, 3), 15),
    'C4': ((4,), Fraction(1, 4), 13), 'D2': ((2, 2), Fraction(1, 3), 15),
    'C5': ((5,), Fraction(1, 6), 10), 'C6': ((6,), Fraction(1, 6), 10),
    'D4': ((2, 4), Fraction(1, 6), 10), 'C7': ((7,), Fraction(1, 12), 6),
    'C8': ((8,), Fraction(1, 12), 6), 'D6': ((2, 6), Fraction(1, 12), 6),
    'C9': ((9,), Fraction(1, 18), 4), 'C10': ((10,), Fraction(1, 18), 4),
    'C12': ((12,), Fraction(1, 24), 4), 'D8': ((2, 8), Fraction(1, 24), 3),
}


def cap(t):
    return 1 + int(24 * DATA[t][1])


def two_rank(t):
    return sum(v % 2 == 0 for v in DATA[t][0])


def atlas(n):
    return json.loads((ATLAS / f'census_n{n}.json').read_text())


def reflect(t, perm):
    return sum((t >> i & 1) << j for i, j in enumerate(perm))


def flags():
    cells = {}
    for n in (3, 4):
        d = atlas(n)
        full = (1 << d['m']) - 1
        top = d['tiles'].index([n, 1])
        for t in range(full + 1):
            dual = t ^ full
            mirror = reflect(t, d['reflection_permutation'])
            closed = t >> top & 1
            row = d['classes'][d['class_by_mask'][t]]
            other = d['classes'][d['class_by_mask'][dual]]
            if t == mirror:
                tri = row['c3'] + other['c3']
                assert row['H'] + other['H'] == 2 + 2*tri
                matches = [s for s in DATA if cap(s) == (3 if closed else 5)
                           and 1 << two_rank(s) == tri]
            else:
                open_end = other if closed else row
                eps = int(0 in open_end['scores'])
                matches = [s for s in DATA if cap(s) == 2
                           and DATA[s][1].denominator == (24 if closed else 18)
                           and two_rank(s) - closed == eps]
            assert len(matches) == 1
            cells[n,t] = matches[0]
    assert len(set(cells.values())) == len(cells) == 10
    for (n,t),name in cells.items():
        d = atlas(n)
        dual = cells[n, t ^ ((1 << d['m']) - 1)]
        mirror = cells[n, reflect(t, d['reflection_permutation'])]
        print(n, t, name, 'complement', dual, 'reflection', mirror)


def triad():
    # The only subgroup-comparable pair among these is C2 < D2.
    d = atlas(5)
    blue = {(u,v) for u,v,_ in d['blue_edges'] if u != v}
    mixed = {r['node']:r for r in d['nodes'] if r['type'] == 'MX'}
    names = ('C2','C3','D2')
    solutions = []
    for u,r in mixed.items():
        for v,s in mixed.items():
            for w,k in mixed.items():
                ids = (u,v,w)
                if len(set(ids)) < 3 or [r['mass'],s['mass'],k['mass']] != list(map(cap,names)):
                    continue
                if all((tuple(sorted((ids[i],ids[j]))) in blue) == ((i,j) == (0,2))
                       for i,j in combinations(range(3),2)):
                    solutions.append(ids)
    assert solutions == [(6,1,5)]
    inv = dict(zip(solutions[0],names))
    full = (1 << d['m']) - 1
    top = d['tiles'].index([5,1])
    arrows = Counter()
    for t,source in enumerate(d['pi']):
        target = d['pi'][full ^ t]
        rr = reflect(t,d['reflection_permutation'])
        if t >> top & 1 or t > rr or source not in inv or target not in inv:
            continue
        arrows[inv[source], inv[target], 'blue' if t == rr else 'black'] += 1
    assert arrows == {('C3','D2','black'):1,('C3','C2','black'):1,
                      ('D2','C2','blue'):1,('C2','C2','black'):1}
    print('residual triangle',arrows)



def cards():
    sys.path.insert(0, str(ATLAS))
    from census import schema, tournament

    def canonical(rows, vertices):
        return min(sum(((rows[i] >> j) & 1) << k
                       for k, (i,j) in enumerate(combinations(order,2)))
                   for order in permutations(vertices))

    five = atlas(5)
    record = {}
    for node in five['nodes']:
        for class_id in node['classes']:
            c = five['classes'][class_id]
            rows = tournament(c['representative'], 5, schema(5)[0])
            record[canonical(rows, range(5))] = (node['node'], c['H'])
    for t in (1,32,43,50,58):
        rows = tournament(t, 6, schema(6)[0])
        deck = [record[canonical(rows, [u for u in range(6) if u != v])] for v in range(6)]
        coefficients = []
        for k in range(7):
            coeff = sum(all(rows[x] >> y & 1 for x,y in zip(path,path[1:]))
                        for path in permutations(range(6),k))
            coefficients.append(coeff)
        print('six-site mask',t,'five-site (owner,H) cards',deck,'path polynomial',coefficients)
        if t in (43,50,58):
            assert coefficients == [1,6,15,32,51,50 if t == 50 else 54,29]


def geodesic(p, radius=1):
    assert p >= 3 and p % 2
    a = 1 << ((p-1)//2)
    E = a*a*(2*a*a-1)
    M = 2*a*a*(a-1)**2
    assert radius % 2 and 0 < radius < M
    path = [E-radius,M+radius,M-radius,E+radius]
    sums = [x+y for x,y in zip(path,path[1:])]
    assert len(set(path)) == 4 and all(0 < x <= E+radius for x in path)
    assert sums == [(2*a*a-a)**2,(2*a*a-2*a)**2,(2*a*a-a)**2]
    return path


if __name__ == '__main__':
    flags()
    triad()
    cards()
    for p in (3,5,13,31,61,127):
        print('geodesic',p,geodesic(p))
        geodesic(p,3)
