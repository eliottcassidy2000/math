"""Independent controls of the new witness extraction and line filter."""
from itertools import combinations
from diagnose import Q, H, bits, graph, groups, star, anchor_lines, probe_union
from check_stars import model
from check_decoder import incidence, hs, table


def small():
    # r=2 missing routes per branch, so 2*(r-1)+1=3 masks suffice.
    g = hs()
    cases = 0
    for root in range(50):
        full = table(g, root)
        for keep in combinations(range(7), 5):
            data = {(i, j): full[keep[i], keep[j]] for i, j in combinations(range(5), 2)}
            lmat, m = graph(data, 5, 6)
            for x, row in enumerate(m):
                for z in bits(row):
                    if z > x:
                        assert probe_union(x, z, lmat, m, groups(5, 6), 6, 3) == row & m[z]
                        cases += 1
    print("Hoffman-Singleton three-mask unions on missing edges", cases)


def local():
    for kind in ("plain", "max", "twist", "drop"):
        gs, adj = model(kind)
        if kind == "drop":
            adj[4].remove(0)
            adj[0].remove(4)
        m = [sum(1 << i for i in row) for row in adj] + [(1 << 208) - 1]
        found = []
        for gr in gs:
            ans = star(208, sum(1 << i for i in gr), m, lambda x, z: m[x] & m[z])
            if ans:
                assert len(set(ans)) == 5
                assert len(set(ans) & gr) in (3, 4)
                assert all(y not in adj[z] for y, z in combinations(ans, 2))
                found.append(len(set(ans) & gr))
        print("local", kind, "4+1 groups", found.count(4), "3+2 groups", found.count(3))
        assert bool(found) == (kind in ("twist", "drop"))
        if kind == "twist":
            assert 3 in found
        if kind == "drop":
            assert 4 in found


def anchors():
    cols, m = incidence()
    for a, b in ((0, 1), (5, 31), (51, 52)):
        out = list(anchor_lines(m, groups(H, Q), a, b))
        assert len(out) == 224 and set(out) == set(cols)
        print("incidence only, anchors", a, b, "lines recovered", len(out))


if __name__ == "__main__":
    local()
    anchors()
    small()
