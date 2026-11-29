"""Lifting physical apex flips to single-path replacements between simple square-sum circuits."""
from collections import defaultdict
from itertools import combinations
from math import isqrt
from pathlib import Path

BITS = (1, 2, 4, 8, 16)


def circuits(n):
    neighbors = [[] for _ in range(n)]
    edges = []
    for u, v in combinations(range(n), 2):
        root = isqrt(u+v+2)
        if root*root != u+v+2:
            continue
        bit = 1 << len(edges)
        signature = (1 << (root-2)) & 31
        neighbors[u].append((v, bit, signature))
        neighbors[v].append((u, bit, signature))
        edges.append((u+1, v+1))
    ledger = {}
    for start in range(n):
        def visit(u, vertices, used, mask, first):
            for v, bit, value in neighbors[u]:
                if v == start and u > first and used.bit_count() > 1:
                    ledger[used|bit] = vertices, mask^value
                if v > start and not vertices >> v & 1:
                    visit(v, vertices | (1 << v), used|bit, mask^value, first)
        for v, bit, value in neighbors[start]:
            if v > start:
                visit(v, (1 << start) | (1 << v), bit, value, v)
    return ledger, edges


def is_reroute(first, second, ledger):
    delta = first ^ second
    if delta not in ledger:
        return False
    vertices = ledger[first][0] & ledger[delta][0]
    # A nonempty shared path, and no other shared vertices: the union is a theta.
    shared = first & delta
    return bool(shared) and vertices.bit_count() == shared.bit_count()+1


def choices(ledger):
    domains = [set() for _ in range(32)]
    for e, (_, mask) in ledger.items():
        domains[mask].add(e)
    adjacent = defaultdict(set)
    for mask, domain in enumerate(domains):
        for bit in BITS:
            if mask & bit:
                continue
            for a in domain:
                for detour in domains[bit]:
                    b = a ^ detour
                    if b in ledger and is_reroute(a,b,ledger):
                        adjacent[a,bit].add(b)
                        adjacent[b,bit].add(a)
    return domains, adjacent


def prune(domains, adjacent):
    domains = [s.copy() for s in domains]
    while True:
        remove = [(m,e) for m,row in enumerate(domains) for e in row
                  if any(not (adjacent[e,bit] & domains[m^bit]) for bit in BITS)]
        if not remove:
            return domains
        for m,e in remove:
            domains[m].remove(e)


def section(domains, adjacent):
    domains = prune(domains, adjacent)
    if not all(domains):
        return None
    open_rows = [(len(row), m) for m,row in enumerate(domains) if len(row)>1]
    if not open_rows:
        return [next(iter(row)) for row in domains]
    _, m = min(open_rows)
    for e in sorted(domains[m]):
        restricted = domains.copy()
        restricted[m] = {e}
        solution = section(restricted, adjacent)
        if solution is not None:
            return solution
    return None


def main():
    for n, expected in ((29,0),(30,0),(31,0),(32,246)):
        ledger, _ = circuits(n)
        domains, adjacent = choices(ledger)
        covered = sum(any(adjacent[e,bit] for e in row) for m,row in enumerate(domains)
                      for bit in BITS if not (m & bit))
        core = prune(domains,adjacent)
        core_size = sum(map(len,core))
        assert covered == 80 and core_size == expected
        if n == 32:
            necklace, = [e for e in ledger if e.bit_count()==32]
            assert ledger[necklace][1] == 0 and necklace not in core[0]
            assert [len(adjacent[necklace,bit]) for bit in BITS] == [0,2,0,0,0]
            assert section(core,adjacent) is None
        print(n, 'simple circuits',len(ledger),'single-bit edges',covered,'online core',core_size,
              'memoryless section',False)
    ledger, edges = circuits(33)
    file = Path(__file__).with_name('circuit_section33.txt')
    fixed = [int(s) for s in file.read_text().split()]
    assert len(fixed) == 32 and all(ledger[v][1]==m for m,v in enumerate(fixed))
    assert all(is_reroute(fixed[m],fixed[m^bit],ledger) for m in range(32) for bit in BITS)
    print('33: all 80 single-bit replacements on one fixed section of 32 circuits')
    # Fixing a physical edge throughout the play is stricter than fixing a representative.
    domains, adjacent = choices(ledger)
    for i in range(len(edges)):
        edge = 1 << i
        pinned = [{e for e in row if e & edge} for row in domains]
        assert not any(prune(pinned, adjacent))
    new_edge = 1 << edges.index((31, 33))
    without = [{e for e in row if not e & new_edge} for row in domains]
    after = prune(without, adjacent)
    assert sum(map(len, after)) == 376 and section(after, adjacent) is None
    print('33: no persistent common edge; every fixed section both uses and omits the root-8 edge')


if __name__=='__main__':
    main()
