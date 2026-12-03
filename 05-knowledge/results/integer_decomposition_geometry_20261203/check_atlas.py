"""Independent finite controls for cells, prime arities, optimality and movement."""
from collections import deque
from math import comb
from xml.etree import ElementTree

from atlas import (SOLIDS, all_decompositions, atlas, coins, factor_pairs, polygon,
                   simplex, solid, svg, zeckendorf)


def partitions(n, maximum=None):
    if not n:
        yield ()
        return
    for first in range(min(n,maximum or n),0,-1):
        for tail in partitions(n-first,first):
            yield (first,*tail)


def moves(part):
    for last in range(len(part)):
        if last+1 < len(part) and part[last] == part[last+1]:
            continue
        reduced = list(part)
        reduced[last] -= 1
        if reduced[-1] == 0:
            reduced.pop()
        for dest in range(len(reduced)+1):
            if dest and dest<len(reduced) and reduced[dest] == reduced[dest-1]:
                continue
            new = list(reduced)
            if dest == len(new):
                new.append(1)
            else:
                new[dest] += 1
            yield tuple(new)


def geometry_controls():
    for n in range(11):
        layer = list(partitions(n))
        for start in layer:
            dist,q = {start:0},deque([start])
            while q:
                node = q.popleft()
                for nbr in moves(node):
                    if nbr not in dist:
                        dist[nbr] = dist[node]+1
                        q.append(nbr)
            assert len(dist) == len(layer)
            for target in layer:
                assert dist[target] == n-sum(min(x,y) for x,y in zip(target,start))


def families_control():
    fib = [1,2,3,5,8,13,21]
    for n in range(22):
        all_parts = list(partitions(n))
        catalog = {"polygonal":set(coins(n,lambda k: polygon(k,5))),
                   "simplex":set(coins(n,lambda k: simplex(k,4)))}
        for label,params in SOLIDS.items():
            catalog[label.lower()] = set(coins(n,lambda k: solid(k,*params)))
        prime = {k for k in range(2,n+1) if all(k%d for d in range(2,k))}
        for family, values in list(catalog.items())+[("two-primes",prime),("three-primes",prime)]:
            eligible = [row for row in all_parts if all(x in values for x in row)]
            if family.endswith("primes"):
                arity = 2 if family=="two-primes" else 3
                eligible = [row for row in eligible if len(row)==arity]
            generated = list(map(tuple,all_decompositions(n,family,5,4)))
            assert len(eligible)==len(generated) and set(eligible)==set(generated)
            for slots in (0,2,4):
                by_height = all_decompositions(n,family,5,4,slots)
                assert set(map(tuple,by_height)) == {t for t in eligible if len(t)==slots}
        rows,_ = atlas(n,5,4)
        for family,values in catalog.items():
            name={"polygonal":"5-gonal","simplex":"4-simplex"}.get(family,family.capitalize())
            allowed=[row for row in all_parts if all(x in values for x in row)]
            assert len(rows[name]) == min(map(len,allowed))
        legal = [row for row in all_parts if all(v in fib for v in row)
                 and all(fib.index(a)-fib.index(b)>=2 for a,b in zip(row,row[1:]))]
        assert legal == [tuple(zeckendorf(n))]
        assert set(factor_pairs(n)) == {(max(a,b),min(a,b)) for a in range(1,n+1)
                                        for b in range(1,n+1) if a*b==n}
    for n in (0,1,2,24,29):
        rows,_=atlas(n,10**20,10**20,True)
        assert rows[f'{10**20}-gonal']==rows[f'{10**20}-simplex']==[1]*n
        assert all(sum(parts)==n for parts in rows.values() if parts is not None)
        ElementTree.fromstring(svg(n,rows))
    for k in range(1,10):
        for d in range(1,10):
            assert simplex(k,d) == sum(comb(k,j)*comb(d-1,j-1) for j in range(1,min(k,d)+1))


if __name__ == '__main__':
    geometry_controls()
    families_control()
    print('Cell-transfer distances exhaustive through 10; complete family fibres and minima through 21; parameter tails verified.')
