"""Cross-check ordered reconstruction, walk aggregation and E7 destination lists."""
from itertools import combinations, permutations
from ordered import reconstruct, to_cells, profiles
from fano import full_stars, projections, recover
from check_decode import hs, table


def scaled():
    g = hs()
    count = 0
    for root in range(50):
        orig = table(g, root)
        for a, b in combinations(range(7), 2):
            # Give the two old endpoints names 0,2. All input slots stay labeled.
            v = [x for x in range(7) if x not in (a, b)]
            names = [a, v[0], b] + v[1:]
            def arc(i, j):
                if i < j:
                    return orig[i, j]
                return [orig[j, i].index(k) for k in range(6)]
            t = {(i, j): arc(names[i], names[j]) for i, j in combinations(range(7), 2)}
            w, _ = to_cells(t, 6)
            out = reconstruct(w, 6)
            assert to_cells(out, 6)[0] == w
            e, q = profiles(w, 6)
            assert sum(e.values()) == 60 and sum(q.values()) == 120
            selected = {3, 4, 5}
            f, h = projections(out, selected, 7)
            known = full_stars(f, h, selected, 7)
            assert recover(7, known).tables == out
            count += 1
    print("scaled tables to ordered cells to stars to complete tables", count)


def hostile(n):
    # Circle factorization. For a fixed u the other matching edges have
    # precisely the required labels in both projections, but create triangles.
    pairs = tuple(permutations(range(n), 2))
    def factor(u):
        i, j = u
        return min(u) if max(u) == n-1 else (i+j)*pow(2, -1, n-1) % (n-1)
    classes = [set() for _ in range(n-1)]
    for u in pairs:
        classes[factor(u)].add(u)
    w = {u: classes[factor(u)] - {u, u[::-1]} for u in pairs}
    try:
        reconstruct(w, n)
    except ValueError as err:
        assert str(err) == "triangle or quadrilateral"
        print(n, "labels, valid lists, rejected for", err)
    else:
        raise AssertionError("factorization unexpectedly accepted")


if __name__ == "__main__":
    for n in [6, 56]:
        hostile(n)
    scaled()
