"""Complete tournament move graph on the Hamiltonian height band [23,51]."""
from collections import Counter, defaultdict, deque
from functools import lru_cache
from itertools import combinations, permutations, product
import subprocess


def require(condition, message):
    if not condition:
        raise ValueError(message)


def induced(rows, vertices):
    return tuple(sum(1 << j for j, w in enumerate(vertices) if (rows[v] >> w) & 1)
                 for v in vertices)


def deletions(rows):
    return [induced(rows, [w for w in range(len(rows)) if w != v]) for v in range(len(rows))]


def flip(rows, i, j):
    new = list(rows)
    new[i] ^= 1 << j
    new[j] ^= 1 << i
    return tuple(new)


@lru_cache(None)
def canonical(rows):
    """Sort by outdegree, minimizing over every within-degree relabelling."""
    degree_groups = defaultdict(list)
    for v, row in enumerate(rows):
        degree_groups[row.bit_count()].append(v)
    groups = [permutations(degree_groups[k]) for k in sorted(degree_groups)]
    return min(induced(rows, sum(grouping, ())) for grouping in product(*groups))


@lru_cache(None)
def skeleton(rows):
    reachable = [r | (1 << i) for i, r in enumerate(rows)]
    for v in range(len(rows)):
        for i in range(len(rows)):
            if reachable[i] & (1 << v):
                reachable[i] |= reachable[v]
    # Components in a tournament have distinct numbers of reachable vertices.
    classes = defaultdict(list)
    for v, mask in enumerate(reachable):
        classes[mask].append(v)
    order = sorted(classes, key=int.bit_count, reverse=True)
    return tuple(canonical(induced(rows, classes[mask])) for mask in order if len(classes[mask]) > 1)


@lru_cache(None)
def height(rows):
    @lru_cache(None)
    def from_vertex(last, remaining):
        if not remaining:
            return 1
        continuations = remaining & rows[last]
        total = 0
        while continuations:
            bit = continuations & -continuations
            continuations -= bit
            total += from_vertex(bit.bit_length() - 1, remaining ^ bit)
        return total
    all_vertices = (1 << len(rows)) - 1
    return sum(from_vertex(i, all_vertices ^ (1 << i)) for i in range(len(rows)))


def strong_cores():
    cores = {}
    critical = Counter()
    ambient = []
    for n in range(3, 9):
        words = subprocess.check_output(['gentourng', '-qc', str(n)], text=True).splitlines()
        ambient.append(len(words))
        for word in words:
            rows = [0] * n
            for b, (i, j) in zip(word, combinations(range(n), 2)):
                if b == '1':
                    rows[i] |= 1 << j
                else:
                    rows[j] |= 1 << i
            rows = tuple(rows)
            h = height(rows)
            if n <= 7 and h >= 23 and max(map(height, deletions(rows))) < 23:
                critical[n, h] += 1
            if h <= 51:
                code = canonical(rows)
                require(code not in cores, 'duplicate isomorphism class')
                cores[code] = h
    require(ambient == [1, 1, 6, 35, 353, 6008], 'ambient strong class census')
    require(Counter(map(len, cores)) == {3: 1, 4: 1, 5: 6, 6: 35, 7: 46, 8: 10},
            'strong cores through height 51')
    require(sum(critical.values()) == 42 and max(h for n, h in critical) == 45,
            'all deletion-critical strong cores of orders through seven')
    return cores


def move_graph(cores):
    states = {}
    def extend(state, h):
        if h >= 23:
            states[state] = h
        for core, factor in cores.items():
            if h * factor <= 51:
                extend(state + (core,), h * factor)
    extend((), 1)

    mutations = {}
    for core in cores:
        small = {skeleton(t) for t in deletions(core)}
        small.update(skeleton(flip(core, i, j)) for i, j in combinations(range(len(core)), 2))
        mutations[core] = small

    graph = {s: set() for s in states}
    for start in graph:
        for i, core in enumerate(start):
            for replacement in mutations[core]:
                end = start[:i] + replacement + start[i+1:]
                if end != start and end in graph:
                    graph[start].add(end)
                    graph[end].add(start)
    return states, graph


def component(root, states, graph, cap):
    parent = {root: None}
    queue = deque([root])
    while queue:
        state = queue.popleft()
        for child in sorted(graph[state]):
            if states[child] <= cap and child not in parent:
                parent[child] = state
                queue.append(child)
    return parent


def verify_without_insertions(states, seed):
    """Every reverse-search edge comes from an actual deletion or flip and singleton stripping."""
    predecessors = {s: set() for s in states}
    for s in states:
        n = sum(map(len, s))
        rows = []
        for core in s:
            offset = len(rows)
            later = (1 << n) - (1 << (offset + len(core)))
            rows.extend((r << offset) | later for r in core)
        children = deletions(rows)
        children.extend(flip(rows, i, j) for i, j in combinations(range(n), 2))
        for t in children:
            end = skeleton(t)
            if end in states:
                predecessors[end].add(s)
    require(len(component(seed, states, predecessors, 51)) == len(states) == 114,
            'all states can reach the named seed using deletions and flips alone')


def run():
    cores = strong_cores()
    states, graph = move_graph(cores)
    seed = skeleton((14, 60, 56, 48, 33, 1))
    require(states[seed] == 23, 'named seed')
    verify_without_insertions(states, seed)
    triangle = next(c for c in cores if len(c) == 3)
    four = next(c for c in cores if len(c) == 4)
    three_triangles = (triangle,) * 3
    two_fours = (four,) * 2
    require(states[three_triangles] == 27 and states[two_fours] == 25, 'product controls')

    for cap, expected in [(47, [4, 21, 65]), (49, [4, 94]), (51, [114])]:
        unseen = {s for s in states if states[s] <= cap}
        sizes = []
        while unseen:
            reached = component(min(unseen), states, graph, cap)
            unseen.difference_update(reached)
            sizes.append(len(reached))
        require(sorted(sizes) == expected, 'band component sizes')
        reached = component(seed, states, graph, cap)
        require((two_fours in reached) == (cap >= 49), 'height-25 barrier')
        require((three_triangles in reached) == (cap >= 51), 'height-27 barrier')
        print(f'[23,{cap}]: component sizes {sorted(sizes)}')
    trapped = component(three_triangles, states, graph, 49)
    require({tuple(map(len, s)) for s in trapped} ==
            {(3, 3, 3), (4, 3, 3), (3, 4, 3), (3, 3, 4)}, 'four trapped states')
    before_37 = component(seed, states, graph, 35)
    at_37 = component(seed, states, graph, 37)
    boards35 = [s for s, h in states.items() if h == 35]
    require(len(boards35) == 2 and all(s not in before_37 and s in at_37 for s in boards35),
            'each 35-board has least allowable return peak 37')
    for s in boards35:
        require({states[t] for t in graph[s] if states[t] <= 37} == {27, 29, 33},
                'first nonneutral departure from 35 under the sharp ceiling')
    targets23 = {s for s, h in states.items() if h == 23}
    require(targets23 <= before_37.keys(), 'all target seeds below 37 connected')
    increasing = set(targets23)
    queue = deque(targets23)
    while queue:
        start = queue.popleft()
        for end in graph[start]:
            if states[end] >= states[start] and end not in increasing:
                increasing.add(end)
                queue.append(end)
    require(set(states.values()) - {states[s] for s in increasing} == {35},
            'only 35 has no weakly decreasing witness among attained heights 23 through 51')
    def projected(a, b):
        return any(states[t] == b for s, h in states.items() if h == a for t in graph[s])
    require(projected(35, 27) and projected(27, 23), 'projected two-step route')
    print('35 needs peak 37. Both projected arrows 35 to 27 and 27 to 23 exist.')
    path, s = [], three_triangles
    while s is not None:
        path.append(states[s])
        s = reached[s]
    print('One route from three triangles to the six-vertex seed, omitting neutral padding:', path)


if __name__ == '__main__':
    run()
