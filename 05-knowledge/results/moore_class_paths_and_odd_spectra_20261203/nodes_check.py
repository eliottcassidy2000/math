"""Score-bound certificates and the marked endpoint census for Petersen tilings."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial, isqrt
from random import Random


def score_data(graph, order):
    n = len(graph)
    degree = graph[0].bit_count()
    earlier = 0
    previous = 0
    scores = []
    for k, vertex in enumerate(order):
        current = (earlier & graph[vertex]).bit_count()
        scores.append(n-k-degree+previous+current)
        earlier |= 1 << vertex
        previous = current
    scores.append(degree)
    maxima = [i for i,s in enumerate(scores) if s == n-degree]
    minima = [n-i for i,s in reversed(list(enumerate(scores))) if s == degree]
    for extremal in (maxima, minima):
        assert extremal[0] == 0 and len(extremal) <= 3
        if len(extremal) == 3:
            assert extremal[1] in (1, extremal[-1]-1)
    assert min(scores) == degree and max(scores) == n-degree
    return scores


def moment(degree):
    d = degree
    return Q(d**5-d**4-d**3+d*d+6, 3*(d-2)**2*(d*d+2))


def bound(d, automorphisms, lam, exponent):
    n = d*d+1
    gaussian_factor = Q(10**12+1, 10**12)
    # sqrt(22/(7*lambda)) rounded upward on a grid of mesh 1e-8.
    z = Q(22,7)/lam * 10**16
    upper_root = Q(isqrt(z.numerator//z.denominator)+1,10**8)
    affine_mean = Q(38,100) * gaussian_factor*upper_root + Q(73,100)
    u = lam * moment(d)
    assert 0 < u < 1
    exp_upper = sum(u**i/factorial(i) for i in range(16)) + u**16/factorial(16)/(1-u/17)
    # A small rational enclosure also avoids giant denominator powers.
    c = affine_mean * exp_upper
    c = Q((c.numerator*10**6)//c.denominator+1, 10**6)
    assert factorial(n) * c.denominator**(n+1) > automorphisms*10**exponent*c.numerator**(n+1)
    print("degree, mean square rank error, capacity base upper, lower decimal exponent:",
          d, moment(d), c, exponent)


def lifting(graph, path):
    n = len(graph)
    ranks = list(range(n+1))
    out = [sum(1 << j for j in ranks[i+1:]) for i in ranks]
    for i,j in combinations(range(n),2):
        if graph[path[i]] >> path[j] & 1:
            out[i] ^= 1 << (j+1)
            out[j+1] |= 1 << i
    return out


def canonical(out):
    """Equitable outdegree refinement is discrete on each Petersen board."""
    groups = defaultdict(list)
    for i,row in enumerate(out):
        groups[row.bit_count()].append(i)
    partition = [groups[s] for s in sorted(groups)]
    while max(map(len,partition)) > 1:
        masks = [sum(1 << i for i in group) for group in partition]
        nxt = []
        for group in partition:
            refined = defaultdict(list)
            for i in group:
                signature = tuple((out[i]&mask).bit_count() for mask in masks)
                refined[signature].append(i)
            nxt.extend(refined[key] for key in sorted(refined))
        assert len(nxt) > len(partition)
        partition = nxt
    order = [p[0] for p in partition]
    mask = sum(((out[i] >> j) & 1) << k for k,(i,j) in enumerate(combinations(order,2)))
    return mask, tuple(order.index(i) for i in range(len(out)))


def orbit_representatives(vertices, autos):
    def generate(prefix, available, stabilizer):
        if not available:
            yield prefix
            return
        unvisited = set(available)
        while unvisited:
            v = min(unvisited)
            unvisited -= {g[v] for g in stabilizer}
            yield from generate(prefix+[v], available-{v}, [g for g in stabilizer if g[v] == v])
    return generate([], set(range(vertices)), autos)


def compatible_distance(a,b,arrows):
    """Maximum induced agreement on the shared directed path arcs."""
    rank_b = {arc:i for i,arc in enumerate(zip(b,b[1:]))}
    shared = [arc for arc in zip(a,a[1:]) if arc in rank_b]
    conflicts = []
    for (i,e),(j,f) in combinations(enumerate(shared),2):
        if rank_b[e] > rank_b[f] and ((f[1],e[0]) in arrows) != ((e[1],f[0]) in arrows):
            conflicts.append((i,j))
    def cover_budget(edges, left):
        if not edges:
            return True
        if not left:
            return False
        return any(cover_budget([p for p in edges if v not in p],left-1) for v in edges[0])
    cover=next(k for k in range(len(shared)+1) if cover_budget(conflicts,k))
    return len(a)-1-len(shared)+cover


def petersen():
    labels = list(combinations(range(5),2))
    graph = [sum(1 << j for j,y in enumerate(labels) if not set(x)&set(y)) for x in labels]
    autos = [[labels.index(tuple(sorted((p[i],p[j])))) for i,j in labels] for p in permutations(range(5))]
    endset = {}
    fibres = defaultdict(Counter)
    paths = defaultdict(list)
    score_profiles = Counter()
    residual = 0
    for path in orbit_representatives(10, autos):
        scores = score_data(graph,path)
        residual += sum((20-j-3*s)**2 for j,s in enumerate(scores))
        out = lifting(graph,path)
        assert scores == [row.bit_count() for row in out]
        key,view = canonical(out)
        paths[key].append(view)
        fibres[key][view[0],view[-1]] += 1
        endset[key] = scores.count(7)*scores.count(3)
        score_profiles[scores.count(7),scores.count(3)] += 1
    assert len(fibres) == 22060 and sum(score_profiles.values()) == 30240
    # Fitted position = 20-3*score at degree 3.
    assert Q(residual,30240*11) == moment(3)
    def table(key):
        counts = fibres[key]
        starts = sorted({i for i,j in counts})
        ends = sorted({j for i,j in counts})
        return [[counts[i,j] for j in ends] for i in starts]
    for h in (7,12):
        print("Petersen complete compatible fibres of size",h,
              sorted(table(k) for k,v in fibres.items() if sum(v.values()) == h))
    print("Petersen marked boards by (max score multiplicity,min score multiplicity):", sorted(score_profiles.items()))
    print("Nodes realizing every extremal pair:", sum(len(v)==endset[k] for k,v in fibres.items()))
    largest = max(max(v.values()) for v in fibres.values())
    assert largest == 6 and sum(len(v)==endset[k] for k,v in fibres.items()) == 6036
    print("Largest number in one endpoint pair:", largest)
    patterns = Counter()
    for key, group in paths.items():
        if len(group) < 2:
            patterns[1,1] += 1
            continue
        arrows = {(a,b) if key>>k&1 else (b,a) for k,(a,b) in enumerate(combinations(range(11),2))}
        components = [{i} for i in range(len(group))]
        distances=Counter()
        for (i,a),(j,b) in combinations(enumerate(group),2):
            d=compatible_distance(a,b,arrows)
            distances[d]+=1
            if d<=3:
                left = next(x for x in components if i in x)
                right = next(x for x in components if j in x)
                if left is not right:
                    left.update(right)
                    components.remove(right)
        patterns[len(group),len(components)]+=1
        if len(group) in (7,12):
            print("Views, component sizes, pair distances:",len(group),
                  sorted(map(len,components)), sorted(distances.items()))
    components_histogram = Counter()
    for (_, count), frequency in patterns.items():
        components_histogram[count] += frequency
    assert components_histogram == {1:21862, 2:190, 3:6, 4:2}
    print("Component count histogram:", sorted(components_histogram.items()))


def hs_controls():
    vertices = [(side,i,x) for side in range(2) for i in range(5) for x in range(5)]
    def adj(u,v):
        a,i,x=u
        b,j,y=v
        if a==b:
            return i==j and (x-y)%5 in ((1,4) if a==0 else (2,3))
        if a==1:
            i,j,x,y=j,i,y,x
        return (y-x-i*j)%5 == 0
    graph = [sum(1 << j for j,y in enumerate(vertices) if adj(x,y)) for x in vertices]
    rng=Random(57)
    order=list(range(50))
    hist=Counter()
    for _ in range(2000):
        rng.shuffle(order)
        s=score_data(graph,order)
        hist[s.count(43),s.count(7)]+=1
    print("Hoffman-Singleton 2000 seeded orders, extremal multiplicities:", sorted(hist.items()))


def main():
    fact = 1
    for k in range(1,3252):
        fact *= k
        assert 100**k * fact <= (38*k+73)**k
    bound(7,252000,Q(1,9),27)
    bound(57,375,Q(1,48),7032)
    petersen()
    hs_controls()


if __name__ == '__main__':
    main()
