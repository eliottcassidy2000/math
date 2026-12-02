"""Integer crossing estimates, path cover, bundle ports and marked flow controls."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb

N, D = 3250, 57
M = N*D//2
T = comb(N, 2)-M


def harary_hill(n):
    return (n//2)*((n-1)//2)*((n-2)//2)*((n-3)//2)//4


def scaled_capacity(v, a, b):
    """b times the concave route capacity F_v(a/b)."""
    q, rem = divmod(2*a, v*b)
    return (2*D-1)*a - v*q*(q-1)*b - 2*q*rem


def disk_toll(d):
    h = d//2
    return comb(d,4) + d*d*comb(h,2) + d*h*h


def lower_bound():
    toll = N*disk_toll(D)
    H = harary_hill(N)

    def slack(c):
        a = scaled_capacity(N-2, 2*c, M)
        boxes_twice = a + scaled_capacity(N-1, a-2*c, T)
        return 115*(boxes_twice+2*(toll-H))-16*c

    a = 145386713
    assert disk_toll(D) == 1667820
    assert (slack(a-1),slack(a)) == (-1093472,1440422)
    # The slopes used here exceed the small endpoint correction throughout.
    assert 4*(a-1) < 2*M*(N-2)
    avg = scaled_capacity(N-2,2*a,M)-2*a
    assert 2*avg < 4*T*(N-1)
    print("lower", a, "local toll per site", disk_toll(D))


def port_controls():
    # A and B are the strands passing through opposite ends of one host edge.
    # Compare the desired positions relative to each terminal across that end,
    # expressing both ends in the same physical lane order.
    for h in range(1,29):
        lane = ([('A',-1,i) for i in range(h)] + [('B',-1,i) for i in range(h)] +
                [('D',0,0)] + [('B',1,i) for i in range(h)] + [('A',1,i) for i in range(h)])
        pos = {v:i for i,v in enumerate(lane)}
        conflicts = 0
        for a in lane:
            if a[0] == 'D':
                continue
            for b in lane:
                if a[0] == b[0]:
                    continue
                conflicts += (pos[a] < pos[b]) != (a[1] == -1)
        assert conflicts == 2*h*h


def balanced_parts(vertices, maximum=11):
    if not vertices:
        return []
    blocks = (len(vertices)+maximum-1)//maximum
    length, longer = divmod(len(vertices), blocks)
    result = []
    for size in [length]*(blocks-longer)+[length+1]*longer:
        result.append(vertices[:size])
        vertices = vertices[size:]
    return result


def block_schedule():
    # Encode a lane as [row identifiers], its marked head as -1.
    def cost(blocks):
        return len(blocks), sum(len(block)**2 for block in blocks)

    counts = Counter({2:1})  # The root and head zero.
    for t in range(1,57):
        path = list(range(57))
        candidates = [
            balanced_parts(path[:t])+balanced_parts([-1]+path[t:]),
            balanced_parts(path[:t+1]+[-1])+balanced_parts(path[t+1:]),
        ]
        chosen = min(candidates,key=cost)
        assert sorted(v for block in chosen for v in block) == [-1]+path
        for block in chosen:
            for a,b in zip(block,block[1:]):
                assert (min(a,b) == -1 and max(a,b) == t) or (a >= 0 and b == a+1)
        counts.update(map(len, chosen))
    assert sum(k*v for k,v in counts.items()) == N and sum(counts.values()) == 337
    return counts


@cache
def lee_bound(a,b):
    """Largest set of rectangular sites of pairwise Manhattan distance >=3."""
    if a < b:
        return lee_bound(b,a)
    masks = [v for v in range(1 << b) if not (v & ((v << 1) | (v << 2)))]
    adjacent = {s:[t for t in masks if not (t & (s | (s << 1) | (s >> 1)))] for s in masks}
    state = {(0,0):0}
    for _ in range(a):
        following = {}
        for (r,s), val in state.items():
            for t in adjacent[s]:
                if t & r:
                    continue
                key = s,t
                following[key] = max(following.get(key, -1), val+t.bit_count())
        state = following
    return max(state.values())


def balanced_pairs(size, total):
    lower, more = divmod(total,size)
    return (size-more)*comb(lower,2) + more*comb(lower+1,2)


def upper_bound():
    counts = block_schedule()
    k = sum(counts.values())
    prob = Fraction(harary_hill(k), 3*comb(k,4))
    shared_prob = Fraction(k-1,4*k)
    E = M - (N-k)
    disjoint = comb(E,2)
    block_pairs = 0
    charge = Fraction(0)
    weights = dict(zip(range(2,12), [Fraction(1,2), Fraction(1,2), Fraction(3,2),
                         Fraction(13,6), 3, Fraction(111,26), Fraction(11,2),
                         Fraction(120,17), Fraction(17,2), Fraction(266,25)]))
    for a in counts:
        for b in counts:
            for e in range(1,lee_bound(a,b)+1):
                double = comb(e,2) - balanced_pairs(a,e) - balanced_pairs(b,e)
                assert 2*double <= e*(weights[a]+weights[b])
    for size,mult in counts.items():
        remaining = [56]+[55]*(size-2)+[56]
        disjoint -= mult*sum(comb(v,2) for v in remaining)
        block_pairs += mult*sum(a*b for a,b in combinations(remaining,2))
        charge += mult*weights[size]*sum(remaining)
    both = charge//2
    assert (E,disjoint,block_pairs,both) == (89712,4019213296,43659942,754573)
    assert prob*(E-1-112)/2 > 9*57
    bound = prob*disjoint+(shared_prob-prob)*block_pairs+(Fraction(1,2)-2*shared_prob+prob)*both
    answer = bound.numerator//bound.denominator
    assert answer == 504968021
    print("upper",answer,"path sizes",sorted(counts.items()))


def marked_grid():
    z = ((-2,0,2),(1,-1,0),(1,1,-2))
    assert not any(map(sum,z)) and not any(map(sum,zip(*z)))
    base = sum(a*a for row in z for a in row)
    excess = sum(z[i][i]**2 for i in range(3))
    assert (9*excess,9*base,9*(base+excess)) == (81,144,225)
    # Adversarially chosen affine pair matchings, with three parallel copies.
    edges = [(i,(i+1)%5) for i in range(5)] + [(5+i,5+(i+2)%5) for i in range(5)]
    edges += [(i,i+5) for i in range(5)]
    occupied = [set() for _ in range(10)]
    for i,j in 3*edges:
        for x in range(56):
            y = (17*x+i+3*j) % 56
            if x not in occupied[i] and y not in occupied[j]:
                occupied[i].add(x)
                occupied[j].add(y)
                break
        else:
            raise AssertionError("no unused slots")
    assert all(len(slots)==9 for slots in occupied)


if __name__ == "__main__":
    port_controls()
    lower_bound()
    upper_bound()
    marked_grid()
