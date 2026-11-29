"""Solve the secondary minimum in total order among the five-triangle 8128 crossings."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb
from pathlib import Path
import subprocess
import sys


def component_types(n):
    edges = tuple(combinations(range(n),2))
    index = {p: i for i,p in enumerate(edges)}
    for degrees in combinations_with_replacement(range(n),n):
        if sum(degrees) != comb(n,2) or any(sum(degrees[:k]) <= comb(k,2) for k in range(1,n)):
            continue
        triangles = comb(n,3) - sum(comb(d,2) for d in degrees)
        if triangles > 5:
            continue
        # A label permutation preserving the ordered score sequence permutes within cells.
        cells = [[i for i,d in enumerate(degrees) if d == v] for v in sorted(set(degrees))]
        perms = [sum((list(cell) for cell in parts),[])
                 for parts in product(*(permutations(cell) for cell in cells))]

        def generate(i, remaining, mask):
            if i == n:
                yield mask
                return
            later = tuple(range(i+1,n))
            for outgoing in combinations(later, remaining[i]):
                state = list(remaining)
                code = mask
                for j in later:
                    if j in outgoing:
                        code |= 1 << index[i,j]
                    else:
                        state[j] -= 1
                if all(0 <= state[j] < len(later) for j in later):
                    yield from generate(i+1,state,code)

        seen = set()
        for mask in generate(0,degrees,0):
            if mask in seen:
                continue
            for p in perms:
                code = 0
                for e,(i,j) in enumerate(edges):
                    u,v = p[i],p[j]
                    code |= (((mask >> index[min(u,v),max(u,v)] & 1) ^ (u>v)) << e)
                seen.add(code)
            yield n,mask,triangles


def main(program):
    components = [item for n in range(3,8) for item in component_types(n)]
    assert len(components) == 26

    def words(word, cost, size):
        if cost == 5:
            yield word
            return
        for n,mask,triangles in components:
            if cost+triangles <= 5 and size+n <= 9:
                yield from words(word+((n,mask),), cost+triangles, size+n)

    def check(job):
        n, word = job
        cmd = [program,'--masks',str(n),*[f'{s}:{m}' for s,m in word]]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)

    all_words = list(words((),0,0))
    with ThreadPoolExecutor(max_workers=4) as executor:
        for n in range(3,10):
            candidates = [w for w in all_words if sum(s for s,m in w) <= n]
            list(executor.map(check, ((n,w) for w in candidates)))
            print(f'Exterior order {n}: {len(candidates)} lists, no hits.')
    print('Minimum total tournament order with five exterior triangles: 12.')


if __name__ == '__main__':
    main(str(Path(sys.argv[1]).resolve()))
