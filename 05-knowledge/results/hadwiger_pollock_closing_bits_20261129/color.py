"""Exact Euclidean switch, color transfer, and common Hamilton path controls."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, isqrt


def check(actual, expected, context):
    if actual != expected:
        raise ValueError(f"{context}: {actual!r} != {expected!r}")


def diamond_edges(u, v, j, k):
    return {tuple(sorted(pair)) for pair in ((u, j), (u, k), (v, j), (v, k), (j, k))}


def wire_edges(active):
    edges = diamond_edges(0, 2, 4, 5) | diamond_edges(2, 3, 6, 7)
    if active:
        edges.add((1, 3))
    return edges


def exact_placement(active):
    # x=a+b*sqrt(3D); y=c*sqrt(D)+d*sqrt(3). The original pins are 0 and 1/5.
    if active:
        width, divisor, radical = F(6, 5), 5, 66
    else:
        width, divisor, radical = F(11, 5), 10, 179
    pins = [(F(0), F(0)), (F(1, 5), F(0)),
            (width/2, F(1, divisor)), (width, F(0))]
    points = [(x, 0, c, 0) for x, c in pins]
    for start, end in ((0, 2), (2, 3)):
        x, c = pins[start]
        y, d = pins[end]
        for sign in (1, -1):
            points.append(((x+y)/2, -sign*(d-c)/6, (c+d)/2, sign*(y-x)/6))
    check(len(set(points)), 8, "distinct biquadratic coordinates")
    contacts = set()
    for i, j in combinations(range(8), 2):
        a, b, c, d = [x-y for x, y in zip(points[i], points[j])]
        # Squared distance is rational + mixed*sqrt(3D), with 3D nonsquare.
        rational = a*a + 3*radical*b*b + radical*c*c + 3*d*d
        mixed = 2*(a*b + c*d)
        if (rational, mixed) == (1, 0):
            contacts.add((i, j))
    check(contacts, wire_edges(active), "all 28 distances")
    return contacts


def wire_table(edges, q):
    # Hold the two labelled terminal colors fixed and count private extensions.
    table = [[0]*q for _ in range(q)]
    for coloring in product(range(q), repeat=8):
        if all(coloring[i] != coloring[j] for i, j in edges):
            table[coloring[0]][coloring[1]] += 1
    return table


def lower_root(x):
    """Exact lower end of a square-root enclosure of width 10^-12."""
    scale = 10**12
    return F(isqrt(x.numerator*scale**2 // x.denominator), scale)


def hinge_approx(u, v, delta, t, sign):
    direction = ((1-t*t)/(1+t*t), 2*t/(1+t*t))
    w = tuple(q+delta*d for q, d in zip(v, direction))
    dx, dy = (q-p for p, q in zip(u, w))
    norm = dx*dx + dy*dy
    check(0 < norm < 9, True, "transverse tips, coordinate gap below three")
    height = sign * lower_root((3-norm/4)/norm)
    h = ((u[0]+w[0])/2 - dy*height, (u[1]+w[1])/2 + dx*height)
    joints = []
    scale = lower_root(F(1, 12))
    for a, b in ((u, h), (h, w)):
        x, y = a
        dx, dy = b[0]-x, b[1]-y
        check(max(abs(dx), abs(dy)) < 2, True, "approximate leg coordinate bound")
        for s in (1, -1):
            joints.append((x+dx/2-s*dy*scale, y+dy/2+s*dx*scale))
    return [h, w, *joints]


def faithful_four_terminal_bank():
    pins = [(F(-7, 101), F(4, 103)), (F(8, 101), F(-3, 103)),
            (F(10, 101), F(5, 103)), (F(-3, 101), F(-6, 103))]
    # Each choice gives a rational unit direction and a fixed side of its hinge.
    settings = [(5, -11), (19, 7), (-23, 31), (37, -41), (-13, 43), (29, 61)]
    alternatives = []
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        labels = [i, j] + list(range(4+6*k, 10+6*k))
        pair = []
        for active, numerator in enumerate(settings[k]):
            coords = hinge_approx(pins[i], pins[j], 2-active, F(numerator, 17),
                                  (-1)**(active+k))
            edges = {tuple(sorted((labels[a], labels[b])))
                     for a, b in wire_edges(bool(active))}
            pair.append((coords, edges))
        alternatives.append(pair)
    tested = set()
    margin = F(1, 10**6)
    for word in product((0, 1), repeat=6):
        points = list(pins)
        edges = set()
        for k, bit in enumerate(word):
            coords, contacts = alternatives[k][bit]
            points.extend(coords)
            edges.update(contacts)
        for i, j in combinations(range(40), 2):
            # The same labelled points with the same active copies have the same distance.
            key = (i, j, None if i < 4 else word[(i-4)//6],
                         None if j < 4 else word[(j-4)//6])
            if key in tested:
                continue
            tested.add(key)
            x, y = points[i]
            a, b = points[j]
            square = (x-a)**2 + (y-b)**2
            check(margin < square < 100, True, "distinct certified points")
            if (i, j) not in edges:
                check(abs(square-1) > margin, True, f"unexpected possible unit edge {key}")
    return len(tested)


def relay_path_checks(n):
    pairs = list(combinations(range(n), 2))
    total_vertices = 3*n - 2
    controls = 0
    for mask in range(1 << len(pairs)):
        edges = {edge for k, edge in enumerate(pairs) if mask >> k & 1}
        def arc(i, j):
            if i < n and j < n:
                contact = tuple(sorted((i, j))) in edges
                return (i > j) == contact
            def group(v):
                return int(v >= n) + int(v >= 2*n - 1)
            a, b = group(i), group(j)
            return (b-a) % 3 == 1 if a != b else i < j
        closed = set()
        for perm in permutations(range(n)):
            if perm[0] >= perm[-1]:
                continue
            path = []
            for k, v in enumerate(perm[:-1]):
                path.extend((v, n+k, 2*n-1+k))
            path.append(perm[-1])
            check(set(path), set(range(total_vertices)), "spanning")
            check(all(arc(i, j) for i, j in zip(path, path[1:])), True, "directed path")
            if arc(path[-1], path[0]):
                closed.add((perm[0], perm[-1]))
            controls += 1
        check(closed, edges, "decoded contacts")
    return controls


def main():
    tables = {}
    for active in (False, True):
        edges = exact_placement(active)
        for q in (3, 4):
            table = wire_table(edges, q)
            if q == 3:
                expected = [[4*int(not active or a != b) for b in range(q)]
                            for a in range(q)]
                check(table, expected, "three-color transfer")
            else:
                expected = [[112-16*int(a == b) if active else 144 for b in range(q)]
                            for a in range(q)]
                check(table, expected, "four-color transfer")
            tables[q, active] = table
    pairs = list(combinations(range(4), 2))
    for mask in range(1 << len(pairs)):
        expected = actual = 0
        for colors in product(range(3), repeat=4):
            weight = 1
            proper = True
            for k, (i, j) in enumerate(pairs):
                active = bool(mask >> k & 1)
                proper &= not active or colors[i] != colors[j]
                weight *= tables[3, active][colors[i]][colors[j]]
            expected += proper
            actual += weight
        check(actual, 4**comb(4, 2)*expected, "global contraction")
    count = sum(relay_path_checks(n) for n in range(2, 6))
    tested = faithful_four_terminal_bank()
    print("Two eight-point placements, 28 exact squared distances each.")
    print(f"64 faithful 40-point placements, {tested} distinct pair/setting distance tests.")
    print(f"{count} Hamiltonian paths checked for all labelled graphs of orders 2 through 5.")


if __name__ == "__main__":
    main()
