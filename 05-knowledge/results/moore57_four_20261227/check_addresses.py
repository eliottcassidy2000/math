"""Test all five-value spectra up to sign on four branches, modulo 71."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path


def center(n):
    return (n+35)%71-35


def normalize(S):
    return min(tuple(sorted(abs(center(x*pow(y,-1,71))) for x in S)) for y in S)


def rank5(rows, S):
    basis = {}
    for r in rows:
        v = [r.count(x)-r.count(-x) for x in S]
        for j in range(5):
            if not v[j]:
                continue
            if j not in basis:
                basis[j] = v
                if len(basis) == 5:
                    return True
                break
            u = basis[j]
            v = [u[j]*x-v[j]*y for x,y in zip(v,u)]
    return False


def tables(S):
    T = [0,*S,*(-x for x in S)]
    triples = {x:[] for x in T}
    rows = []
    for r in combinations_with_replacement(T,3):
        d = center(-sum(r))
        if d in triples:
            triples[d].append(r)
            rows.append((*r,d))
    return T, triples, rows


def certificates():
    data = {}
    for line in Path(__file__).with_name('separators.txt').read_text().splitlines():
        if line.startswith("S "):
            tag = tuple(map(int,line.split()[1:]))
            assert tag not in data
            data[tag] = []
        else:
            data[tag].append(tuple(map(int,line.split())))
    return data


def coexist(T, triples, witnesses):
    possible = {s:set(T)-{s} for s in T}
    for w in witnesses:
        assert len(w)==len(T)
        f = dict(zip(T,w))
        lo,hi = {},{}
        for x in T:
            values = [sum(f[a] for a in r) for r in triples[x]]
            lo[x],hi[x] = min(values),max(values)
        for x in T:
            for y in T:
                if 53*(lo[x]-hi[y])>9*(max(w)-min(w)):
                    for a,b in [(x,y),(-x,-y)]:
                        possible[a].discard(b)
                        possible[b].discard(a)
    return possible


def maximal(P, chosen, available, excluded):
    if not (available or excluded):
        yield tuple(sorted(chosen))
        return
    pivot = max(available|excluded, key=lambda s:len(available & P[s]))
    for s in sorted(available-P[pivot]):
        yield from maximal(P,chosen|{s},available & P[s],excluded & P[s])
        available.remove(s)
        excluded.add(s)


def test():
    data = certificates()
    stats = Counter()
    for sub in combinations(range(2,36),4):
        S = (1,)+sub
        if S != normalize(S):
            continue
        stats['spectra'] += 1
        T,triples,rows = tables(S)
        if not rank5(rows,S):
            continue
        stats['full rank'] += 1
        P = coexist(T,triples,data.pop(S))
        cliques = sorted(t for t in maximal(P,set(),set(T),set()) if len(t)>=2)
        for choice in combinations_with_replacement(cliques,4):
            if {abs(v) for t in choice for v in t if v} != set(S):
                continue
            stats['candidate quadruples'] += 1
            legal = [r for r in product(*choice) if sum(r)%71==0]
            if not rank5(legal,S):
                continue
            stats['rank five after restrictions'] += 1
            if all(len(set(col))>=2 for col in zip(*legal)):
                raise AssertionError((S,choice))
    assert not data
    print('canonical spectra',stats['spectra'],'full rank',stats['full rank'])
    print('covering quadruples',stats['candidate quadruples'],
          'rank five after restrictions',stats['rank five after restrictions'])
    print('surviving quadruples with four nonconstant branches: 0')


if __name__=='__main__':
    test()
