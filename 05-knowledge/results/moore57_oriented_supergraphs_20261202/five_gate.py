"""Exhaust the 15-site gate supports and check the physical detours in 52-head charts."""
from collections import Counter
from itertools import combinations

from routing_check import cycles, hoffman_singleton


def leaf(j, t):
    return 3*j+1+t


def supports():
    base = [(3*i, leaf(i,t)) for i in range(5) for t in range(2)]
    base += [(leaf(i,t), leaf(i+1,t)) for i in range(4) for t in range(2)]
    pairs = [(i,j) for i in range(5) for j in range(i+2,5)]
    mandatory = {(0,2), (2,4)}
    options = [(), ((0,0),), ((0,1),), ((1,0),), ((1,1),),
               ((0,0),(1,1)), ((0,1),(1,0))]
    neighbors = [0]*15
    def toggle(u,v):
        neighbors[u] ^= 1 << v
        neighbors[v] ^= 1 << u
    for u,v in base:
        toggle(u,v)

    def visit(i, extra):
        if i == len(pairs):
            yield base + extra
            return
        a,b = pairs[i]
        for matching in options:
            if (a,b) in mandatory and (0,1) not in matching:
                continue
            added = []
            for s,t in matching:
                u,v = leaf(a,s), leaf(b,t)
                if neighbors[u] & neighbors[v]:
                    break
                if any(neighbors[u] & neighbors[w] for w in range(15) if neighbors[v] >> w & 1):
                    break
                toggle(u,v)
                added.append((u,v))
            else:
                yield from visit(i+1, extra+added)
            for u,v in reversed(added):
                toggle(u,v)
    yield from visit(0,[])


def heights(edges):
    neighbors = [[] for _ in range(15)]
    for i, (u,v) in enumerate(edges):
        neighbors[u].append((v,i,0))
        neighbors[v].append((u,i,1))
    counts = Counter()
    all_edges = (1 << len(edges))-1
    def visit(u, seen, required, direction):
        if seen == (1 << 15)-1:
            if u % 3:
                return
            free = all_edges ^ required
            extra = free
            while True:
                counts[direction | extra] += 1
                if not extra:
                    break
                extra = (extra-1) & free
            return
        for v,i,b in neighbors[u]:
            if not seen >> v & 1:
                visit(v, seen | (1 << v), required | (1 << i), direction | (b << i))
    for u in range(15):
        visit(u,1 << u,0,0)
    return set(counts.values())


def small_geometry(valid):
    graph = hoffman_singleton()
    cases = 0
    for root in range(50):
        heads = sorted(graph[root])
        fibres = [set(graph[h])-{root} for h in heads]
        def link(x,j):
            dst, = graph[x] & fibres[j]
            return dst
        for x in fibres[0]:
            u = [x,link(x,1)]
            u.append(link(u[1],2))
            v = [0,0,link(x,2)]
            v[1] = link(v[2],1)
            v[0] = link(v[1],0)
            for j in range(3,7):
                u3,v3 = link(u[2],j), link(v[2],j)
                w, = graph[u[2]] & graph[v3]
                k = next(k for k in range(7) if w in fibres[k])
                if k in (0,1,2,j) or w in graph[v[0]]:
                    continue
                vertices = []
                for b,a,c in zip([0,1,2,j,k],u+[u3,link(u3,k)],v+[v3,w]):
                    vertices.extend((heads[b],a,c))
                actual = frozenset((s,t) for s,t in combinations(range(15),2)
                                   if vertices[t] in graph[vertices[s]])
                assert actual in valid
                cases += 1
    assert cases
    return cases


def synthetic_residual(c):
    """Physical 3,250-vertex verification, with a normalized monodromy of c cycles."""
    d,m,active = 57,56,52
    root = d+d*m
    blank,bypass = 0,1
    def site(i,s):
        return d+i*m+s
    sigma = list(range(m))
    length = m-c+1
    sigma[:length] = sigma[1:length]+[0]
    w = list(range(m))
    steps = []
    def state():
        return [sigma[x] for x in w]
    def switch(x):
        assert x != blank
        steps.append((w[blank],w[x]))
        w[blank],w[x] = w[x],w[blank]
    for component in cycles(sigma):
        if blank not in component:
            switch(component[0])
    two = c % 2 != active % 2
    while len(steps) < active-1-int(two):
        switch(1)
        switch(1)
    if two:
        switch(next(x for x in range(m) if x not in (blank,state().index(blank))))
    switch(state().index(blank))
    assert len(steps) == active and state()[blank] == blank

    allowed = set()
    def edge(x,y):
        allowed.add(tuple(sorted((x,y))))
    for i in range(d):
        edge(root,i)
        for s in range(m):
            edge(i,site(i,s))
            edge(site(i,s),site((i+1)%d,sigma[s] if i==active-1 else s))
    # Direct bypass from the source whose detour would use the bypass slot.
    edge(site(active-1,sigma.index(bypass)),site(0,bypass))
    nxt = {}
    detours = 0
    for i,(u,v) in enumerate(steps):
        nxt[site(i,v)] = i
        nxt[i] = site(i,u)
        for s in range(m):
            if s == v:
                continue
            if i+1 < active:
                nxt[site(i,s)] = site(i+1,s)
            elif sigma[s] == bypass:
                nxt[site(i,s)] = site(0,bypass)
            else:
                t = sigma[s]
                assert t != blank
                route = [site(i,s)]+[site(k,t) for k in range(active,d)]+[site(0,t)]
                nxt.update(zip(route,route[1:]))
                detours += 1
    assert detours == 54
    if two:
        i,j = active-2,active-1
        a,b = site(i,steps[i][1]),nxt[j]
        nxt[a] = b
        del nxt[j]
        start = i
    else:
        start = 0
        del nxt[next(x for x in nxt if nxt[x]==start)]
    nxt[root] = start
    path = [root]
    while path[-1] in nxt:
        x,y = path[-1],nxt[path[-1]]
        assert tuple(sorted((x,y))) in allowed and len(path)<=root
        path.append(y)
    omitted = set(range(active,d)) | {site(i,s) for i in range(active,d) for s in (blank,bypass)}
    assert len(path) == len(set(path)) == 3250-15
    assert set(path).isdisjoint(omitted)


if __name__ == "__main__":
    all_supports = list(supports())
    assert Counter(map(len, all_supports)) == {20: 1, 21: 8, 22: 10, 23: 1}
    spectra = [heights(e) for e in all_supports]
    assert len(all_supports) == 20 and set.intersection(*spectra) == set(range(1,6))
    valid = {frozenset(tuple(sorted(e)) for e in g) for g in all_supports}
    print("20 induced supports; common positive head-ending totals 1 through 5")
    print("Hoffman–Singleton qualifying geometric selections:", small_geometry(valid))
    for c in range(1,43):
        synthetic_residual(c)
    print("42 degree-57 synthetic seams: 54 five-fibre detours, one direct route, one ghost")
