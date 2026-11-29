"""Check the complete strong-component catalog, then run every bounded 8128 search."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, permutations
from pathlib import Path
import subprocess
import sys


def strong_components():
    cost = {}
    converse = {}
    canonical = {}
    for n in range(3, 7):
        edges = tuple(combinations(range(n), 2))
        index = {edge: j for j, edge in enumerate(edges)}
        whole = (1 << len(edges)) - 1
        for mask in range(whole + 1):
            if (n, mask) in canonical:
                continue
            degrees = [0] * n
            for j, (u, v) in enumerate(edges):
                degrees[u if mask >> j & 1 else v] += 1
            degrees.sort()
            if any(sum(degrees[:k]) <= k*(k-1)//2 for k in range(1, n)):
                continue
            triangles = n*(n-1)*(n-2)//6 - sum(d*(d-1)//2 for d in degrees)
            if triangles > 4:
                continue
            orbit = set()
            for p in permutations(range(n)):
                r = 0
                for j, (u, v) in enumerate(edges):
                    a, b = p[u], p[v]
                    k = index[min(a,b), max(a,b)]
                    r |= (((mask>>k & 1) ^ (a>b)) << j)
                orbit.add(r)
            key = (n, min(orbit))
            for r in orbit:
                canonical[n, r] = key
            converse[key] = (n, whole ^ mask)
            cost[key] = triangles
    return cost, {k: canonical[v] for k, v in converse.items()}, canonical


def check_catalog(program):
    output = subprocess.check_output([program, '--catalog'], text=True)
    cost, opposite, canonical = strong_components()

    def normal(word):
        return min(word, tuple(opposite[k] for k in reversed(word)))

    def extend(word, budget):
        if word:
            yield normal(word)
        for key, c in cost.items():
            if c <= budget:
                yield from extend(word+(key,), budget-c)

    expected = set(extend((), 4))
    listed = set()
    jobs = []
    for line in output.splitlines():
        name, bound, *masks = line.split()
        word = tuple(canonical[tuple(map(int,s.split(':')))] for s in masks)
        key = normal(word)
        assert key not in listed
        listed.add(key)
        largest = sorted([1,1,1]+[n for n,_ in word], reverse=True)[:3]
        assert int(bound) == 24+sum(largest)
        jobs.append((name, int(bound)))
    assert listed == expected and len(jobs) == 19
    return jobs


if __name__ == '__main__':
    program = str(Path(sys.argv[1]).resolve())
    jobs = check_catalog(program)
    print(subprocess.check_output([program, '--positive'], text=True).strip(), flush=True)

    def check(job):
        name, bound = job
        output = subprocess.check_output([program, name], text=True)
        assert output.splitlines()[-1] == f'{name}: no hit at exterior order {bound}'
        return f'{name}: excluded through {bound}'

    with ThreadPoolExecutor(max_workers=int(sys.argv[2]) if len(sys.argv)>2 else 4) as executor:
        for result in executor.map(check, jobs):
            print(result, flush=True)
    print('All nineteen cases excluded.')
