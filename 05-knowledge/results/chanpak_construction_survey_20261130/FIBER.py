"""Pointed strong fibre census and the minimum number of Paley exterior edits."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import json
import sys

RESULTS = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RESULTS / "chanpak_55_105_golden_20261110" / "targets"))
from check import BANK, components, decode, induced, require
sys.path.insert(0, str(RESULTS / "crossed_paley_fibre_lift_20261130"))
from replay import double, flip, guard, hp, sub, tr


def census():
    targets = {35: (29,), 101: (87,), 103: (87,), 105: (87,), 107: (87,),
               305: (259,), 307: (259,), 309: (259,), 311: (259,), 313: (259,)}
    classes = defaultdict(Counter)
    slopes = defaultdict(Counter)
    matches = defaultdict(list)
    third = Counter()
    for order, bank in json.loads(BANK.read_text())["orders"].items():
        n = int(order)
        for code, h, *_ in bank:
            if h not in targets:
                continue
            rows = decode(n, int(code))
            classes[h][n] += 1
            for v in range(n):
                two_visits = guard(rows, v)
                if two_visits or h == 309:
                    doubled = hp(double(rows, v))
                    require((doubled - h) % 2 == 0, "integral slot coefficient")
                    slope = (doubled - h) // 2
                    if not two_visits:
                        if slope == 259:
                            triple = hp(sub(rows, v, tr(3)))
                            require((triple - 1863) % 6 == 0, "third coefficient")
                            third[(triple - 1863) // 6] += 1
                        continue
                    slopes[h][slope] += 1
                    if slope in targets[h]:
                        matches[h].append((n, int(code), v))
    for h in sorted(targets):
        print(h, "strong classes", dict(classes[h]), "guarded positions",
              sum(slopes[h].values()), "matches", matches[h])
    require(matches[105] == [(8, 663682, 7), (8, 142878721, 1)], "Paley cores")
    require(matches[101] == [(8, 20482, 7), (8, 71567361, 1)], "repair cores")
    require(all(not matches[h] for h in (35, 103, 107, 307, 309, 311, 313)), "absent cores")
    require(matches[305] == [(9, 100729862, 8), (9, 19061016577, 1)],
            "optimal approximation cores")
    require(sum(classes[309].values()) == 123 and sum(slopes[309].values()) == 404,
            "carousel counts")
    require(third == {52: 6, 64: 4, 66: 2}, "third-slot fibre")
    best = decode(9, 2687500801)
    require(best[5].bit_count() == 6 and hp(double(best, 5)) == 827
            and hp(sub(best, 5, tr(3))) == 2175, "pointwise-optimal three-slot host")
    print("first two widths exact; third coefficients by rooted position", sorted(third.items()))
    return matches


def padded(rows, left, right):
    n = len(rows)
    end = n + left + right
    return (tuple((1 << end) - (1 << (i + 1)) for i in range(left)) +
            tuple((x << left) | (((1 << right) - 1) << (n + left)) for x in rows) +
            tuple((1 << end) - (1 << (i + 1)) for i in range(n + left, end)))


def signature(rows, v):
    return rows[v].bit_count(), tuple(sorted(x.bit_count() for x in rows))


def rooted_iso(A, v, B, w):
    if signature(A, v) != signature(B, w):
        return False
    n = len(A)
    pools = [[j for j in range(n) if (i == v) == (j == w)
              and A[i].bit_count() == B[j].bit_count()] for i in range(n)]

    def extend(p):
        i = len(p)
        if i == n:
            return True
        return any(j not in p and
                   all(((A[i] >> k) ^ (B[j] >> ell)) & 1 == 0 for k, ell in enumerate(p))
                   and extend(p + [j]) for j in pools[i])
    return extend([])


def minimum_edit(matches):
    origins = [(decode(n, c), v) for n, c, v in matches[105]]
    targets = [(decode(n, c), v) for n, c, v in matches[101]]
    for bank in (origins, targets):
        (A, v), (B, w) = bank
        opposite = tuple(((1 << len(A)) - 1) ^ (1 << i) ^ x for i, x in enumerate(A))
        require(rooted_iso(opposite, v, B, w), "converse cores")
    checked = 0
    for k in range(8):
        signatures = {signature(padded(B, i, k - i), w + i)
                      for B, w in targets for i in range(k + 1)}
        for A, root in origins:
            for left in range(k + 1):
                rows = padded(A, left, k - left)
                v = root + left
                arcs = list(combinations(range(len(rows)), 2))
                for i, edge in enumerate(arcs):
                    first = flip(rows, *edge)
                    for second in [None] + arcs[:i]:
                        end = first if second is None else flip(first, *second)
                        checked += 1
                        if signature(end, v) not in signatures:
                            continue
                        parts = components(end)
                        core = next(part for part in parts if v in part)
                        if len(core) != 8 or any(len(part) > 1 and part != core for part in parts):
                            continue
                        trial = induced(end, core)
                        require(not any(rooted_iso(trial, core.index(v), B, w) for B, w in targets),
                                "smaller edit distance")
    require(checked == 228732, "edit search universe")
    A, v = origins[0]
    for edge in ((0, 4), (1, 3), (3, 5)):
        A = flip(A, *edge)
    require(any(rooted_iso(A, v, B, w) for B, w in targets), "three-edit witness")
    print("minimum rooted edit distance 3;", checked, "one-/two-edit trials")


if __name__ == "__main__":
    minimum_edit(census())
