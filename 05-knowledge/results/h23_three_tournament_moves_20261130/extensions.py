"""All-order flip neighbors of tournaments with 3, 5 or 23 Hamiltonian paths."""
from functools import lru_cache
from itertools import combinations, permutations


def check(condition, description):
    if not condition:
        raise ValueError(description)


def arc(n, mask, u, v):
    if u > v:
        return not arc(n, mask, v, u)
    index = u*(2*n-u-1)//2 + v-u-1
    return bool(mask & (1 << index))


@lru_cache(None)
def paths(n, mask, vertices):
    return tuple(order for order in permutations(vertices)
                 if all(arc(n, mask, u, v) for u, v in zip(order, order[1:])))


def classes(n):
    pairs = list(combinations(range(n), 2))
    seen = set()
    for mask in range(1 << len(pairs)):
        if mask in seen:
            continue
        yield mask
        for perm in permutations(range(n)):
            seen.add(sum(1 << j for j, (u, v) in enumerate(pairs)
                         if arc(n, mask, perm[u], perm[v])))
    check(len(seen) == 1 << len(pairs), "labelled coverage")


def profiles(n, mask):
    vertices = tuple(range(n))
    internal = {len(paths(n, mask ^ (1 << j), vertices)) for j in range(n*(n-1)//2)}
    deletions = {len(paths(n, mask, tuple(w for w in vertices if w != v))) for v in vertices}
    # keys give the position of the strong component relative to a reversed condensation arc.
    weighted = {kind: [0, 0] for kind in ["interior"] +
                [(direction, i) for direction in ("first", "last") for i in vertices]}
    for size in range(n+1):
        for subset in combinations(vertices, size):
            rest = tuple(v for v in vertices if v not in subset)
            multiplicity = len(paths(n, mask, rest))
            for p in paths(n, mask, subset):
                weighted["interior"][(len(p) + 2) % 2] += multiplicity
                if p:
                    weighted["first", p[0]][(len(p)+1) % 2] += multiplicity
                    weighted["last", p[-1]][(len(p)+1) % 2] += multiplicity
    h = len(paths(n, mask, vertices))
    small = internal | {h} | {h+2*odd for even, odd in weighted.values()}
    scale = {h} | {even+odd for even, odd in weighted.values()}
    return small, scale, deletions | {h}


def exact_count(n, mask, vertices):
    # Independent endpoint subset recursion for hostile and finite joined-board controls.
    @lru_cache(None)
    def finish(v, remaining):
        if not remaining:
            return 1
        return sum(finish(w, remaining ^ (1 << w)) for w in range(n)
                   if remaining & (1 << w) and arc(n, mask, v, w))
    return sum(finish(v, vertices ^ (1 << v)) for v in range(n) if vertices & (1 << v))


def isstrong(n, mask):
    for subset in range(1, (1 << n)-1):
        if all(arc(n, mask, i, j) for i in range(n) if subset & (1 << i)
               for j in range(n) if not subset & (1 << j)):
            return False
    return True


def main():
    heights = (3, 5, 23)
    small = {h:set() for h in heights}
    scales = {h:set() for h in heights}
    deleted = {h:set() for h in heights}
    cores = {h:[] for h in heights}
    for n in range(3, 7):
        vertices = tuple(range(n))
        for mask in classes(n):
            h = len(paths(n, mask, vertices))
            if h not in heights or not isstrong(n, mask):
                continue
            cores[h].append((n, mask))
            s, c, d = profiles(n, mask)
            small[h].update(s)
            scales[h].update(c)
            deleted[h].update(d)
    for h in heights:
        print(h, "cores", cores[h])
        print("finite", sorted(small[h]), "scales", sorted(scales[h]),
              "deletions", sorted(deleted[h]))
        values = small[h] | {h + c*2**k for c in scales[h] for k in range(1, 8)}
        print("within 90..140",sorted(v for v in values if 90 <= v <= 140))
        print("flags", {v:v in values for v in (3,5,23,105,109,121,123,125,127)})
    check(len(cores[3]) == len(cores[5]) == 1, "low strong fibers")
    check(len(cores[23]) >= 1 and {n for n, _ in cores[23]} == {6}, "23 strong orders")
    for h in (3,5):
        check(121 not in small[h] and
              all((121-h) % c or (121-h)//c < 2 or
                  (((121-h)//c) & (((121-h)//c)-1)) for c in scales[h]),
              "121 separated by a single flip")
    expected_23 = {95, 97, 99, 103, 109, 115, 119, 123, 129, 131, 139}
    nearby = small[23] | {23+c*2**k for c in scales[23] for k in range(1, 8)}
    check({s for s in nearby if 90 <= s <= 140} == expected_23, "all-order interval")
    check(deleted[23] == {1, 3, 5, 9, 11, 13, 23}, "all-order deletion spectrum")
    classify_109(cores[23], scales[23])
    one_vertex_targets(cores[23])
    for h in heights:
        small_join_control(h, cores[h], small[h], scales[h], deleted[h])


def padded_mask(n, mask, left, right):
    pairs = combinations(range(n+left+right), 2)
    return sum(1 << j for j, (u,v) in enumerate(pairs)
               if not (left <= u < v < left+n) or arc(n, mask, u-left, v-left))


def classify_109(cores, scales):
    # 86 is outside the positive-gap cases. Only endpoints in or immediately beside the core remain.
    check(all(23+c*2**k != 109 for c in scales for k in range(1, 7)), "positive gaps")
    hits = set()
    for n, mask in cores:
        for left, right in ((0,0), (1,0), (0,1), (1,1)):
            m = n+left+right
            board = padded_mask(n, mask, left, right)
            full = (1 << m)-1
            pairs = tuple(combinations(range(m), 2))
            for j,(u,v) in enumerate(pairs):
                if min(u,left) or max(v,left+n-1) != m-1:
                    continue  # inactive singleton padding
                child = board ^ (1 << j)
                if exact_count(m, child, full) != 109:
                    continue
                hits.add((mask, left, right, u, v))
                check(m == 7 and isstrong(m, child), "active 109 core")
                neighbors = {exact_count(m, child^(1 << i), full) for i in range(len(pairs))}
                check(105 not in neighbors and 123 in neighbors, "109 exits by flip")
                check(max(exact_count(m, child, full^(1 << i)) for i in range(m)) < 105,
                      "109 exits by deletion")
    check(hits == {(28,0,1,5,6), (24,1,0,0,2)}, ("active 109 flips", hits))


def one_vertex_targets(cores):
    targets = {105, 109, 121, 123, 125, 127, 131}
    evidence = {t:{} for t in targets}
    for extra in range(4):
        for left in range(extra+1):
            for core_n, core in cores:
                n = core_n+extra
                board = padded_mask(core_n, core, left, extra-left)
                full = (1 << n)-1
                outgoing = [sum(1 << j for j in range(n) if j != i and arc(n, board, i, j))
                            for i in range(n)]
                # Enumerate every nonempty directed simple path once from its initial vertex.
                path_list = []
                def visit(first, last, used):
                    path_list.append((first, last, used))
                    choices = outgoing[last] & (full ^ used)
                    while choices:
                        bit = choices & -choices
                        choices -= bit
                        visit(first, bit.bit_length()-1, used | bit)
                for i in range(n):
                    visit(i, i, 1 << i)
                h = [0]*(full+1)
                h[0] = 1
                begins = [[0]*n for _ in h]
                ends = [[0]*n for _ in h]
                for first, last, used in path_list:
                    h[used] += 1
                    begins[used][first] += 1
                    ends[used][last] += 1
                # Independent count by splitting a Hamilton path immediately before/after the new vertex.
                bridge = [[0]*n for _ in range(n)]
                for prefix in range(1, full):
                    for u, count in enumerate(ends[prefix]):
                        if count:
                            for v, other in enumerate(begins[full ^ prefix]):
                                bridge[u][v] += count*other
                check(h[full] == 23, "23-padded base")
                w = [[0]*n for _ in range(n)]
                for i, j, used in path_list:
                    if used.bit_count() % 2 == 0:
                        w[i][j] += h[full ^ used]
                for out in range(full+1):
                    height = 23+2*sum(w[i][j] for i in range(n) if out & (1 << i)
                                      for j in range(n) if not out & (1 << j))
                    before = [i for i in range(n) if not out & (1 << i)]
                    after = [i for i in range(n) if out & (1 << i)]
                    split = (sum(ends[full][i] for i in before) +
                             sum(begins[full][j] for j in after) +
                             sum(bridge[i][j] for i in before for j in after))
                    check(height == split, "odd-cycle and path-split formulas")
                    if height not in targets:
                        continue
                    first_at_order = evidence[height].setdefault(extra, (core, left, out))
                    if first_at_order == (core, left, out):
                        pairs = list(combinations(range(n+1),2))
                        child = sum(1 << bit for bit,(u,v) in enumerate(pairs)
                                    if (not out & (1 << u) if v == n else arc(n, board, u, v)))
                        check(exact_count(n+1, child, (1 << (n+1))-1) == height,
                              "literal target extension")
    # The converse of core 24 is the named seed of the packet.
    base = ((1 << 15)-1) ^ 24
    for n, out, expected_count in ((6,61,37), (7,45,127)):
        child = sum(1 << i for i,(u,v) in enumerate(combinations(range(n+1),2))
                    if (not out & (1 << u) if v == n else arc(n, base, u, v)))
        check(exact_count(n+1, child, (1 << (n+1))-1) == expected_count, "two-add 127 route")
        base = child
    expected = {105:0, 109:0, 121:0, 123:0, 125:1, 127:None, 131:0}
    check({t:min(results, default=None) for t, results in evidence.items()} == expected,
          "minimum padding for one-add targets")
    print("One-add witnesses, by number of padding singletons:", sorted(evidence.items()))


def small_join_control(h, cores, finite, scale, deleted):
    for n, mask in cores:
        # Include actual boundary positions, zero and positive singleton gaps, exterior arcs.
        for left, right in ((0,1), (1,0), (1,1), (2,1), (1,2), (0,3)):
            total = n+left+right
            pairs = tuple(combinations(range(total), 2))
            edges = padded_mask(n, mask, left, right)
            full = (1 << total)-1
            check(exact_count(total, edges, full) == h, "join count")
            for v in range(total):
                check(exact_count(total, edges, full^(1 << v)) in deleted, "delete control")
            outputs = finite | {h+c*2**k for c in scale for k in range(1, total)}
            for j in range(len(pairs)):
                check(exact_count(total, edges^(1 << j), full) in outputs, "literal flip control")


if __name__ == "__main__":
    main()
