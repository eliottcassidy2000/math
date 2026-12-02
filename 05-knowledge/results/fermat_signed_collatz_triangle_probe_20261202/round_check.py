"""Exact small path-forest cases for reconstructing half-circle tournaments."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "chanpak_absolute_entropy_27_31_33"))
from geometry_check import cut_entropy


def edge(x, y):
    return (1 << x) | (1 << y)


def degrees(edges, n):
    return tuple(sum(bool(e & (1 << i)) for e in edges) for i in range(n))


def penalty(marked, inside, full):
    has_one = any(e & inside == e for e in marked)
    outside = full ^ inside
    has_zero = any(e & outside == e for e in marked)
    return int(has_one) + int(has_zero) + int(has_one and has_zero)


def crosses(edges, inside):
    return sum(0 < e & inside < e for e in edges)


def component_sizes(prefix=(), budget=3):
    if prefix and sum(x-1 for x in prefix) % 2:
        yield prefix
    for size in range(prefix[-1] if prefix else 2, 2*budget+2):
        yield from component_sizes(prefix+(size,), budget-size//2)


def paths(vertices):
    # Fix the two parity classes on each known component; their joint sign is free.
    classes = [set(vertices[::2]), set(vertices[1::2])]
    for seq in permutations(vertices):
        if seq[0] > seq[-1] or set(seq[::2]) not in classes:
            continue
        yield tuple(edge(u,v) for u,v in zip(seq,seq[1:]))


def completions(marked, n):
    # All free ends can have at most one additional neighbor.
    ends = [i for i,d in enumerate(degrees(marked,n)) if d == 1]

    def match(available, extra):
        if not available:
            yield tuple(sorted(marked + extra))
            return
        first, *rest = available
        yield from match(rest,extra)
        for j in rest:
            e = edge(first,j)
            if e not in marked:
                yield from match([i for i in rest if i != j], extra+(e,))
    for graph in match(ends,()):
        # A cycle component can only be the entire original n>=6 board.
        unseen = set(range(n))
        while unseen:
            queue = [unseen.pop()]
            count = 0
            twice_edges = 0
            while queue:
                i = queue.pop()
                count += 1
                for e in graph:
                    if e >> i & 1:
                        twice_edges += 1
                        j = (e ^ (1 << i)).bit_length()-1
                        if j in unseen:
                            unseen.remove(j)
                            queue.append(j)
            if twice_edges == 2*count and (count != n or n < 6):
                break
        else:
            yield graph


def sparse_certificate():
    result = {}
    for sizes in component_sizes():
        offset = 0
        pools = []
        for size in sizes:
            pools.append(list(paths(tuple(range(offset,offset+size)))))
            offset += size
        full = (1 << offset)-1
        seen = {}
        for pieces in product(*pools):
            marked = tuple(sorted(e for part in pieces for e in part))
            for graph in completions(marked,offset):
                signature = (degrees(graph,offset),
                             bytes(crosses(graph,s)+penalty(marked,s,full)
                                   for s in range(full+1)))
                old = seen.setdefault(signature,(graph,marked))
                assert old == (graph,marked), (sizes,old,graph,marked)
        result[sizes] = len(seen)
    return result


def cyclic_rows(n, marked):
    signs = [0]
    for i in range(n-1):
        signs.append(signs[-1] ^ ((marked >> i) & 1))
    return tuple(sum(1 << j for j in range(n) if i != j and
                     (int(i<j) ^ signs[i] ^ signs[j])) for i in range(n))


def decode(table):
    """Recover one of the two converse labeled boards from all 2^n indexed cut entries."""
    n = len(table).bit_length()-1
    if len(table) != 1 << n or n < 6:
        raise ValueError("expected a complete labeled table on at least six sites")
    full = (1 << n)-1
    sites = list(range(n))
    pairs = list(combinations(sites,2))
    odd = [mask for mask,e in enumerate(table) if e % 2]
    groups = defaultdict(list)
    if odd:
        for i in sites:
            key = bytes(((mask^odd[0]) >> i) & 1 for mask in odd)
            groups[key].append(i)
    sets = list(groups.values())
    tau = sum(len(g)//2 for g in sets) if odd else (n+1)//2
    if tau >= 4:
        unmarked = {edge(i,j) for i,j in pairs if table[edge(i,j)] == 2}
        incidences = Counter()
        for triple in combinations(sites,3):
            mask = sum(1 << i for i in triple)
            sub = [edge(i,j) for i,j in combinations(triple,2)]
            if 3-table[mask]//2-sum(e in unmarked for e in sub) == 1:
                incidences.update(sub)
        if not odd:
            marked = {e for e,k in incidences.items() if k == 2}
        else:
            marked = set()
            for g in sets:
                for i,j in combinations(g,2):
                    e = edge(i,j)
                    if len(g)==2 or (incidences[e] and ((odd[0] & e).bit_count()==1)):
                        marked.add(e)
        circle = unmarked | marked
    else:
        active = {i for g in sets if len(g)>1 for i in g}
        known = {edge(i,j) for i,j in pairs if (i not in active or j not in active) and
                 table[edge(i,j)]-table[1<<i]-table[1<<j]+table[0] == -2}
        labels, pools = [], []
        for g in sets:
            if len(g)<2:
                continue
            parts = [[i for i in g if (odd[0]>>i)&1 == b] for b in (0,1)]
            parts.sort(key=len,reverse=True)
            local = len(labels)
            for k,i in enumerate(parts[0]):
                labels.append(i)
                if k<len(parts[1]):
                    labels.append(parts[1][k])
            pools.append(list(paths(tuple(range(local,len(labels))))))
        count = len(labels)
        active_full = (1<<count)-1
        lifts = [sum(1<<v for j,v in enumerate(labels) if mask>>j&1) for mask in range(1<<count)]
        expected = tuple(table[mask]+1-crosses(known,mask) for mask in lifts)
        target_degrees = tuple(2-degrees(known,n)[i] for i in labels)
        found = []
        for parts in product(*pools):
            D = tuple(sorted(e for part in parts for e in part))
            for graph in completions(D,count):
                if degrees(graph,count) != target_degrees:
                    continue
                if all(crosses(graph,s)+penalty(D,s,active_full)==expected[s] for s in range(active_full+1)):
                    found.append((known | {lifts[e] for e in graph},{lifts[e] for e in D}))
        if len(found)!=1:
            raise ValueError("table has no unique compatible path configuration")
        circle,marked = found[0]

    neighbors = [[j for j in sites if i!=j and edge(i,j) in circle] for i in sites]
    if any(len(row)!=2 for row in neighbors):
        raise ValueError("expected a cycle")
    order = [0,neighbors[0][0]]
    while len(order)<n:
        nxt, = (j for j in neighbors[order[-1]] if j != order[-2])
        if nxt in order:
            raise ValueError("disconnected cycle")
        order.append(nxt)
    marks = sum(1<<i for i in sites if edge(order[i],order[(i+1)%n]) in marked)
    ordered_rows = cyclic_rows(n,marks)
    rows = [0]*n
    for i,row in enumerate(ordered_rows):
        rows[order[i]] = sum(1<<label for j,label in enumerate(order) if row>>j&1)
    if any(cut_entropy(rows,s)!=table[s] for s in range(full+1)):
        raise ValueError("no compatible locally transitive tournament")
    return tuple(rows)


def verify_rank_formula():
    checked = 0
    for n in range(3,9):
        pairs = tuple(edge(i,(i+1)%n) for i in range(n))
        full = (1 << n)-1
        for marked in range(1,1 << n):
            if marked.bit_count()%2 == 0:
                continue
            rows = cyclic_rows(n,marked)
            D = [e for i,e in enumerate(pairs) if marked >> i & 1]
            for s in range(1,1 << (n-1)):
                expected = crosses(pairs,s)-1+penalty(D,s,full)
                assert expected == cut_entropy(rows,s),(n,marked,s,expected)
                checked += 1
            if n >= 6:
                table = [cut_entropy(rows,s) for s in range(full+1)]
                opposite = tuple(full ^ (1<<i) ^ row for i,row in enumerate(rows))
                assert decode(table) in (rows,opposite)
    return checked


if __name__ == "__main__":
    print("proper marked path classes at vertex cover <=3:", sparse_certificate())
    print("raw-cut rank formula controls:",verify_rank_formula())
