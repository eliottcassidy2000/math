"""Check the two source-colored states and the first order for all four directed moves."""
from itertools import combinations
from pathlib import Path
from runpy import run_path

P, C = 18232, 56883
CHORDS = [(i,j) for i,j in combinations(range(8),2) if i+1<j]
INDEX = {e:k for k,e in enumerate(CHORDS)}
CORNER = 1 << INDEX[0,7]
ALL = (1 << len(CHORDS))-1
NATIVE = {(P,P):[1428697], (P,C):[1686931],
          (C,P):[1074957,1205017], (C,C):[220435,1619100]}


def reflect(mask):
    return sum(((mask >> i) & 1) << INDEX[7-v,7-u] for i,(u,v) in enumerate(CHORDS))


def ordinary_owner(mask):
    """Find every presentation on a directed Hamiltonian spine of this ordinary class."""
    rows = [0]*8
    for u,v in combinations(range(8),2):
        if v>u+1 and (mask >> INDEX[u,v]) & 1:
            u,v = v,u
        rows[u] |= 1 << v

    def words(path, available):
        if not available:
            yield sum((1 ^ ((rows[path[u]] >> path[v]) & 1)) << i
                      for i,(u,v) in enumerate(CHORDS))
            return
        options = available if not path else available & rows[path[-1]]
        while options:
            bit = options & -options
            options -= bit
            yield from words(path+(bit.bit_length()-1,),available^bit)

    paths = list(words((),255))
    assert len(paths)==len(set(paths))
    return set(paths)


def direct():
    owners = {node:ordinary_owner(node) for node in (P,C)}
    assert not (owners[P] & owners[C])
    for node,tiles in owners.items():
        assert {reflect(w) for w in tiles}==tiles
        assert len(tiles)==(653 if node==P else 641)
        assert sum(reflect(w)==w for w in tiles)==37
    for (a,b),witnesses in NATIVE.items():
        eligible = sorted(w for w in owners[a] if not w & CORNER and w^ALL in owners[b]
                          and (reflect(w)==w)==(a==P))
        assert eligible==witnesses
        assert reflect(eligible[0])==eligible[-1]
    print("All four direction- and source-colored moves have literal multiplicities 1,1,2,2.")


def first_order():
    source = Path(__file__).resolve().parents[1]/'metagraph_directed_triads_20261129'/'small_census.py'
    census = run_path(str(source))['census']
    for n in range(3,9):
        _,(blue,black),_ = census(n)
        options = sorted((p,c) for p,c in blue if p!=c and blue[p,p] and black[c,p] and black[c,c])
        assert options == ([] if n<8 else [(18232,56883),(25912,56883),(25912,59001)])
        print(n, "ordered pairs of distinct usable states:",len(options))


if __name__ == '__main__':
    direct()
    first_order()
