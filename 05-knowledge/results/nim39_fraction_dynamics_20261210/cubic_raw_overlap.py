"""Exact carry-sequence certificate and interlaced all-tail templates."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, product


PATTERNS = [e for e in product((0,1), repeat=4) if sum(e) % 2 == 0]


def transitions(c):
    if sum(c) % 2:
        return Counter()
    return Counter(tuple(sorted((3*x + y)//2 for x,y in zip(e,c))) for e in PATTERNS)


def reachable(initial):
    edges = {}
    stack = [initial]
    while stack:
        state = stack.pop()
        if state in edges:
            continue
        edges[state] = transitions(state)
        stack.extend(edges[state])
    return edges


def certificate():
    groups = [[(0,0,0,0),(2,2,2,2),(0,0,2,2)],
              [(0,0,1,1),(1,1,2,2),(0,1,1,2)], [(1,1,1,1)]]
    for states,row in zip(groups, ((1,6,1),(2,2,0),(8,0,0))):
        for c in states:
            e = transitions(c)
            assert tuple(sum(e[v] for v in g) for g in groups) == row
            assert all(sum(d)%2 or any(d in g for g in groups) for d in e)
    edges = reachable((8,)*4)
    assert len(edges) == 31
    mass = Counter({(8,)*4:1})
    sequence = []
    for _ in range(42):
        sequence.append(sum(mass.values()))
        new = Counter()
        for c, n in mass.items():
            for d, mult in edges[c].items():
                new[d] += mult*n
        mass = new
    den = [1]
    for factor in ([1,-2],[1,-2],[1,0,-1],[1,-3,-18,16]):
        out = [0]*(len(den)+len(factor)-1)
        for i,a in enumerate(den):
            for j,b in enumerate(factor):
                out[i+j] += a*b
        den = out
    num = [1,1,5,-69,82,68,-3928,-7680,5376,15360,-21504]
    for k in range(42):
        coeff = sum(a*sequence[k-i] for i,a in enumerate(den) if i <= k)
        assert coeff == (num[k] if k < len(num) else 0)
    print('31-state exact recurrence passed; initial counts', sequence[:10])


def prefix(r,x,s=9,z=2):
    v, f, g = x-z, 0, 0
    for j in range(r):
        e = v % 2
        f |= e << j
        g += e
        v = (3*v + s)//2 if e else v//2
    carry, low = divmod(3*x+8,1 << r)
    return g,v,carry,f,low


def crosses(short, other):
    top = 1 << short.bit_length()
    return other >= top and other % top not in (0,short)


def templates(r):
    rows = [prefix(r,x) for x in range(1<<r)]
    states = defaultdict(list)
    for x, row in enumerate(rows):
        states[row[:3]].append(x)
    masks = defaultdict(list)
    for xs in states.values():
        for x,y in combinations(xs,2):
            masks[x^y, rows[x][3]^rows[y][3], rows[x][4]^rows[y][4]].append(x)
    count = 0
    for (d,s,t), xs in masks.items():
        for x,y in combinations(xs,2):
            if (crosses(d,x^y) and crosses(s,rows[x][3]^rows[y][3])
                    and crosses(t,rows[x][4]^rows[y][4])):
                count += 1
    print('r',r,'templates',count,'liminf coefficient',24*count / 4**r)
    return count


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('widths', type=int, nargs='*', default=[6,8,10,12])
    args = parser.parse_args()
    certificate()
    assert [prefix(6,x) for x in (20,24,55,59)] == [
        (3,18,1,42,4),(3,18,1,38,16),(2,9,2,9,45),(2,9,2,5,57)]
    for s,z,u,b,words in ((9,2,27,14,(4,8,23,27)), (27,14,9,2,(8,15,18,21))):
        rows = [prefix(6,x,s,z) for x in words]
        assert rows[0][:2] == rows[1][:2] and rows[2][:2] == rows[3][:2]
        for a,c,d,e in (words, tuple(v[3] for v in rows)):
            assert a^c == d^e and crosses(a^c,a^d)
        other = [(u*(x-z)*pow(s,-1,64)+b)%64 for x in words]
        assert other[0]^other[1]^other[2]^other[3]
    for r in args.widths:
        if not 4 <= r <= 16:
            parser.error('choose a template width from 4 to 16')
        templates(r)
