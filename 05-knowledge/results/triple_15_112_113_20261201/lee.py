"""Exact checks for the Lee graphs, their odd walks, cuts, and factorization."""
from collections import Counter, deque
from itertools import accumulate, combinations, product
from math import comb


def graph(radius):
    length = 2 * radius + 1
    order = (length*length + 1) // 2
    return [{(x + d) % order for d in (1, -1, length, -length)} for x in range(order)]


def check_family(radius):
    adjacency = graph(radius)
    length = 2 * radius + 1
    order = len(adjacency)
    assert all(len(neighbors) == 4 for neighbors in adjacency)
    distances = {0: 0}
    todo = deque([0])
    while todo:
        x = todo.popleft()
        for y in adjacency[x]:
            if y not in distances:
                distances[y] = distances[x] + 1
                todo.append(y)
    assert Counter(distances.values()) == {0: 1, **{j: 4*j for j in range(1, radius+1)}}
    for a in range(-radius, radius+1):
        for b in range(-(radius-abs(a)), radius-abs(a)+1):
            assert distances[(a + length*b) % order] == abs(a)+abs(b)

    # Independent adjacency-walk recurrence counts both orientations at the root.
    walks = [1] + [0]*(order-1)
    for steps in range(1, length+1):
        walks = [sum(walks[y] for y in neighbors) for neighbors in adjacency]
        if steps % 2 and steps < length:
            assert walks[0] == 0
    assert walks[0] == 4 * comb(length, radius)
    odd_cycles, remainder = divmod(order * walks[0], 2 * length)
    assert remainder == 0

    edges = [(x,y) for x, neighbors in enumerate(adjacency) for y in neighbors if x < y]
    parity_cost = sum(x%2 == y%2 for x,y in edges)
    lower_bound = (len(edges) + length - 1)//length
    assert lower_bound == parity_cost == length+1
    if radius <= 2:
        actual = min(sum(((mask >> x) ^ (mask >> y)) & 1 == 0 for x,y in edges)
                     for mask in range(1 << (order-1)))
        assert actual == parity_cost
    return order, odd_cycles, parity_cost


def check_factors():
    order = 113
    units = set(range(1, order))
    rotations = {1, 15, 98, 112}
    cosets = {frozenset((a*d) % order for d in rotations) for a in units}
    squares = {a*a % order for a in units}
    assert len(cosets) == 28 and sum(c <= squares for c in cosets) == 14
    expected = set(combinations(range(order), 2))
    covered = set()
    for coset in cosets:
        edges = {tuple(sorted((x, (x+d) % order))) for x in range(order) for d in coset}
        assert len(edges) == 226 and not edges & covered
        covered |= edges
    assert covered == expected


def lee_vectors(dimension, radius):
    for j in range(min(dimension, radius) + 1):
        for support in combinations(range(dimension), j):
            for partials in combinations(range(1, radius+1), j):
                for signs in product((-1,1), repeat=j):
                    values = [0]*dimension
                    previous = 0
                    for i, current, sign in zip(support, partials, signs):
                        values[i] = sign*(current-previous)
                        previous = current
                    yield tuple(values)


def transpose_ball(vector, radius):
    support = [i+1 for i, value in enumerate(vector) if value]
    partials = list(accumulate(abs(v) for v in vector if v))
    out = [0]*radius
    previous = 0
    for i, target in zip(support, partials):
        sign = 1 if vector[i-1] > 0 else -1
        out[target-1] = sign*(i-previous)
        previous = i
    return tuple(out)


def check_two_balls():
    # F_13[t]/(t^2-2), represented by coefficient pairs.
    circle = {(a,b) for a,b in product(range(13), repeat=2) if (a*a-2*b*b)%13 == 1}
    directions = sorted(v for v in circle if v < tuple(-x%13 for x in v))
    sums = {((a+c)%13,(b+d)%13) for a,b in circle for c,d in circle}
    assert (len(directions),len(circle),len(sums)) == (7,14,99) and not circle & sums
    finite_ball = set()
    residues = set()
    for v in lee_vectors(7,2):
        image = tuple(sum(v[i]*directions[i][axis] for i in range(7)) % 13 for axis in range(2))
        a,b = transpose_ball(v,2)
        assert transpose_ball((a,b),7) == v
        finite_ball.add(image)
        residues.add((a+15*b)%113)
    assert finite_ball == circle | sums and residues == set(range(113))
    print('The signed radius/dimension swap maps the 113-point finite-unit-distance ball bijectively '
          'onto the 113 Gaussian states.')


if __name__ == '__main__':
    for radius in range(1, 16):
        order, cycles, cost = check_family(radius)
        if radius in (1, 2, 3, 7):
            print(f'r={radius}: order={order}, odd girth={2*radius+1}, '
                  f'shortest unoriented odd cycles={cycles}, deletion cost={cost}')
    check_factors()
    print('All 28 four-regular factors partition K113; 14 make up the Paley graph.')
    check_two_balls()
