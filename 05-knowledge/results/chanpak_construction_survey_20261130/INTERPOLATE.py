"""Compare aligned seven-site contexts by the exact two-port arc derivative."""

from collections import Counter, deque
from itertools import combinations

from CYCLES import joint, row_edit


EDITS = [(1,2), (3,2), (3,5), (4,1), (4,2), (4,5), (6,0), (6,1), (6,2), (6,5),
         (0,3), (4,3), (5,0)]
CYCLE = (5,1,3,6,4,0,2)
EXPECTED = {(1,1): 2, (1,2): 2, (2,1): -2}


def base():
    rows = [{1,2}, {3,4}, {1,3,4}, {0,4}, {0}, set(), set()]
    for y, contacts in enumerate(({1,3,4}, {4}),5):
        for x in range(5):
            if x in contacts:
                rows[y].add(x)
            else:
                rows[x].add(y)
    rows[5].add(6)
    for a,b in EDITS:
        assert a in rows[b]
    return rows


def read(rows, edge=None, cyclic=False):
    old = [row & set(range(5)) for row in rows[:5]]
    forward = 6 in rows[5]
    ports = (5,6) if forward else (6,5)
    contacts = tuple(sum(1 << x for x in rows[p] if x < 5) for p in ports)
    result = joint(old, contacts, edge, cyclic)
    if forward:
        return result
    return {(t,s): v for (s,t),v in result.items()}


def context(mask):
    rows = base()
    for bit,(a,b) in enumerate(EDITS):
        if mask >> bit & 1:
            rows = row_edit(rows,b,a)
    return rows


def component(start, allowed):
    distance = {start: 0}
    queue = deque([start])
    while queue:
        x = queue.popleft()
        for i in range(len(EDITS)):
            y = x ^ (1 << i)
            if y in allowed and y not in distance:
                distance[y] = distance[x] + 1
                queue.append(y)
    return distance


def survey(edit_count):
    unit, cycles, common = set(), set(), {}
    for mask in range(1 << edit_count):
        plus = context(mask)
        minus = row_edit(plus,0,1)
        assert all(CYCLE[(i+1)%7] in plus[x] and CYCLE[(i+1)%7] in minus[x]
                   for i,x in enumerate(CYCLE))
        add = read(plus, (0,1))
        sub = read(minus, (1,0))
        delta = {k:add.get(k,0)-sub.get(k,0) for k in add.keys() | sub.keys()
                 if add.get(k,0) != sub.get(k,0)}
        if delta == EXPECTED:
            unit.add(mask)
        if read(plus, cyclic=True) == read(minus, cyclic=True) == {(1,1):1}:
            cycles.add(mask)
        if mask in unit and mask in cycles:
            common[mask] = read(minus)
    polynomials = Counter(tuple(sorted(poly.items())) for poly in common.values())
    unseen = set(common)
    components = []
    while unseen:
        start = min(unseen)
        members = component(start, unseen)
        unseen -= members.keys()
        components.append(sorted(members))
    print('gain, cycles, both, distinct polynomials:',len(unit),len(cycles),len(common),len(polynomials))
    for name, group in [('gain', unit), ('cycles', cycles), ('both', common)]:
        reach = component(0,group)
        print(name, 'reachable from first, distance to second:',len(reach),reach.get(1023))
    print('components', components)
    for poly,multiplicity in sorted(polynomials.items()):
        masks = [x for x,p in common.items() if tuple(sorted(p.items()))==poly]
        print('lower-side polynomial', poly, 'count',multiplicity,'masks',masks)
    return common, components


def three_port(rows, site, edge=None, cyclic=False):
    """Joint path-cover coefficients of A, D and the chosen third module."""
    from itertools import permutations
    vertices = (5,6,site)
    possible = [p for p in permutations(vertices)
                if all(b in rows[a] for a,b in combinations(p,2))]
    assert len(possible) == 1
    ordered = possible[0]
    options = [seq for k in range(4) for seq in combinations(ordered,k)]
    fixed = [x for x in range(5) if x != site and (edge is None or x not in edge)]
    blocks = [(x,) for x in fixed] + ([edge] if edge else [])
    if cyclic:
        orders = ((blocks[0],)+p for p in permutations(blocks[1:]))
    else:
        orders = permutations(blocks)
    result = Counter()
    for p in orders:
        gaps = [(a[-1],b[0]) for a,b in zip(p,p[1:])]
        if cyclic:
            gaps.append((p[-1][-1],p[0][0]))
        else:
            gaps.extend(((None,p[0][0]),(p[-1][-1],None)))
        poly = {(0,0,0):1}
        for a,b in gaps:
            nxt = Counter()
            for seq in options:
                path = (() if a is None else (a,))+seq+(() if b is None else (b,))
                if not all(y in rows[x] for x,y in zip(path,path[1:])):
                    continue
                for key,val in poly.items():
                    nxt[tuple(x+(v in seq) for x,v in zip(key,vertices))] += val
            poly = nxt
        result.update({k:v for k,v in poly.items() if min(k)>0})
    return result


def trade():
    for mask in (1014,1015,1022,1023):
        plus = context(mask)
        minus = row_edit(plus,0,1)
        gain = Counter(read(plus,(0,1)))
        gain.subtract(read(minus,(1,0)))
        print('wedge', mask, 'gain', {k:v for k,v in sorted(gain.items()) if v},
              'before', sorted(read(minus).items()))
        assert read(minus,cyclic=True)==read(plus,cyclic=True)=={(1,1):1}
    for site in (2,3,4):
        for mask in (1014,1023):
            plus = context(mask)
            minus = row_edit(plus,0,1)
            gain = three_port(plus,site,(0,1))
            gain.subtract(three_port(minus,site,(1,0)))
            print('three ports',site,mask,'gain',{k:v for k,v in sorted(gain.items()) if v})
            if site == 3:
                print('before', sorted(three_port(minus,site).items()))
                assert three_port(plus,site,cyclic=True)==three_port(minus,site,cyclic=True)=={(1,1,1):1}


def target_scan():
    """All 8192 exterior orientations, specializing both receiver widths to 59."""
    from math import comb
    width = 59
    target = (1 << 60) * ((1 << 61)-1)
    weights = [sum((-1)**(k-i)*comb(k,i)*i**width for i in range(k+1)) for k in range(8)]
    def evaluate(poly):
        return sum(value*weights[i]*weights[j] for (i,j),value in poly.items())
    units = []
    cycle_placements = []
    endpoints = {-1: [], 1: []}
    spectra_by_mask = {}
    for mask in range(1 << len(EDITS)):
        plus = context(mask)
        minus = row_edit(plus,0,1)
        delta = evaluate(read(plus,(0,1)))-evaluate(read(minus,(1,0)))
        same = read(plus,cyclic=True) == read(minus,cyclic=True) == {(1,1):1}
        before = read(minus)
        low = evaluate(before)
        for orientation, height in [('before',low), ('after',low+delta)]:
            if height-target in endpoints:
                endpoints[height-target].append((mask,orientation))
        if abs(delta) != 2 and not same:
            continue
        midpoint = low + delta//2
        record = (abs(midpoint-target),mask,midpoint-target,delta//2,same)
        if abs(delta) == 2:
            units.append(record)
            gain_poly = Counter(read(plus,(0,1)))
            gain_poly.subtract(read(minus,(1,0)))
            gain_function = diagonal(gain_poly)
            assert gain_function == {1:delta}
            center_function = diagonal(before)
            center_function[1] = center_function.get(1,0) + delta//2
            spectra_by_mask[mask] = tuple(sorted(((k,v) for k,v in center_function.items() if v), reverse=True))
        if same:
            cycle_placements.append(record)
    print('width 59',len(units),'unit-gain contexts of which',sum(r[-1] for r in units),
          'preserve the cycle; midpoint count',len({r[2] for r in units}))
    print('unit nearest',sorted(units)[:12])
    print('cycle nearest',sorted(cycle_placements)[:8])
    print('all physical endpoint hits', endpoints)
    print('cycle-preserving contexts', sorted(cycle_placements))
    print('distinct midpoint power sums', sorted(set(spectra_by_mask.values())))
    print('all unit mask groups by signed target error and signed gain')
    bins = {}
    for _,mask,error,gain,same in units:
        bins.setdefault((error,gain,same),[]).append(mask)
    for k,v in sorted(bins.items()):
        print(k,v)
    return units, cycle_placements


def diagonal(poly):
    from math import comb
    total = Counter()
    for (i,j), value in poly.items():
        for f in range(1,i+1):
            for g in range(1,j+1):
                total[f*g] += value*(-1)**(i+j-f-g)*comb(i,f)*comb(j,g)
    return {k:v for k,v in total.items() if v}


if __name__ == '__main__':
    for size in (10,13):
        common,_ = survey(size)
        assert sorted(common) == [0,1014,1023]
    trade()
    target_scan()
