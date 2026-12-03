"""Rebuild the three 91-site repairs and exhaust every single flip at the old marks."""

from itertools import combinations, permutations
from math import comb
from pathlib import Path
import sys

FERMAT = Path(__file__).resolve().parent.parent / "five_site_fermat_lifts_20261203"
sys.path.insert(0, str(FERMAT))
from synchronized_check import fixture, flips, join
from lift_check import dual, rooted_profile, hamilton_count

SHORT_CORE = [(10, 15), (11, 13)]
SHORT_SUFFIX = [(45, 44), (84, 83), (90, 88)]
NEW_MARKS = (27, 44, 83, 90, 0)
OLD_MARKS = (60, 69, 76, 88, 8)
EIGHTEEN_CORE = [(6, 1), (3, 2), (8, 14), (8, 15), (9, 12), (14, 10)]
HALF = 229380


def check(predicate, reason):
    if not predicate:
        raise ValueError(reason)


def reverse(board, edges):
    for u, v in edges:
        check(board[u] >> v & 1 and not (board[v] >> u & 1), (u, v))
        board = flips(board, [(u, v)])
    return board


def row_indices(board, marks):
    return tuple(1 + board[v].bit_count() for v in marks)


def score(rows):
    return sum(comb(r + 1, 3) for r in rows)


def path_prefixes(board, root):
    counts = []
    for k in range(4):
        counts.append(sum(all(board[u] >> v & 1 for u, v in zip((root,) + p, p))
                          for p in permutations([v for v in range(8) if v != root], k)))
    return tuple(counts)


def rooted_pentagons(core):
    counts = [0] * len(core)
    for sites in combinations(range(len(core)), 5):
        for tail in permutations(sites[1:]):
            cycle = sites[:1] + tail
            if all(core[u] >> v & 1 for u, v in zip(cycle, cycle[1:] + cycle[:1])):
                for v in sites:
                    counts[v] += 1
    return counts


def suffix_schedule(board, target):
    # Fill the final order from low to high rank, keeping all unmarked sites stable.
    ranked = sorted(range(16, 91), key=lambda v: board[v].bit_count())
    desired = [None] * 75
    for v, rank in zip(OLD_MARKS[:4], target):
        desired[rank-1] = v
    free = iter(v for v in ranked if v not in OLD_MARKS[:4])
    desired = [next(free) if v is None else v for v in desired]
    schedule = []
    for j, v in enumerate(desired):
        k = ranked.index(v)
        while k > j:
            schedule.append((ranked[k], ranked[k-1]))
            ranked[k-1], ranked[k] = ranked[k], ranked[k-1]
            k -= 1
    return schedule


def factors(board):
    mask = (1 << 16)-1
    check(all(row >> 16 == (1 << 75)-1 for row in board[:16]), "ordinal cross arcs")
    check(all(row & mask == 0 for row in board[16:]), "ordinal reverse arcs")
    check(sorted(row.bit_count() for row in board[16:]) == list(range(75)), "transitive suffix")
    return [row & mask for row in board[:16]]


def endpoint(board, marks, expected_rows, target):
    core = factors(board)
    check(row_indices(board, marks) == expected_rows, "individual marked indices")
    check(min(expected_rows) >= 2 and 2*score(expected_rows)+1 == target, "five positive rows")
    check(hamilton_count(core) == target, "ordinary count by subset dynamic program")
    return core


def relabel(board, i, j):
    p = list(range(len(board)))
    p[i], p[j] = j, i
    return [sum(((board[p[u]] >> p[v]) & 1) << v for v in range(len(p)))
            for u in range(len(p))]


def changes(source, target):
    return [(u, v) if source[u] >> v & 1 else (v, u)
            for u, v in combinations(range(len(source)), 2) if (source[u]^target[u]) >> v & 1]


def path_tables(core):
    """Both endpoint tables for every induced subtournament, plus the join responses."""
    n = len(core)
    full = (1 << n) - 1
    start = [[0] * n for _ in range(full+1)]
    end = [[0] * n for _ in range(full+1)]
    h = [1] + [0] * full
    for mask in range(1, full+1):
        sites = mask
        while sites:
            last = sites & -sites
            v = last.bit_length()-1
            sites ^= last
            rest = mask ^ last
            if not rest:
                start[mask][v] = end[mask][v] = 1
            else:
                out = rest & core[v]
                inc = rest & ~core[v]
                while out:
                    bit = out & -out
                    start[mask][v] += start[rest][bit.bit_length()-1]
                    out ^= bit
                while inc:
                    bit = inc & -inc
                    end[mask][v] += end[rest][bit.bit_length()-1]
                    inc ^= bit
            h[mask] += start[mask][v]
    responses = [sum(start[m][v]*h[full^m] for m in range(full+1)) for v in range(n)]
    return start, end, h[full], responses


def reverse_delta(u, v, start, end):
    n = len(start[0])
    free = ((1 << n)-1) ^ (1 << u) ^ (1 << v)
    mask = free
    delta = 0
    while True:
        other = free ^ mask
        delta += end[mask | (1 << v)][v] * start[other | (1 << u)][u]
        delta -= end[mask | (1 << u)][u] * start[other | (1 << v)][v]
        if not mask:
            return delta
        mask = (mask-1) & free


def all_neighbors(board, marks):
    core = factors(board)
    start, end, h, R = path_tables(core)
    check(h == 458761, h)
    minimum = min(R[v] - end[-1][v] for v in range(16))
    check(minimum == 506148, minimum)
    lawful = [[], [], []]
    for a, b in combinations(range(91), 2):
        u, v = (a, b) if board[a] >> b & 1 else (b, a)
        du, dv = board[u].bit_count(), board[v].bit_count()
        twice_score_delta = (int(v in marks) * (dv+1)*(dv+2)
                             - int(u in marks) * du*(du+1))
        if v < 16:
            case = 0
            delta = reverse_delta(u, v, start, end)
        elif u < 16:
            case = 1
            greater = 74-dv
            delta = R[u] * (1 << greater) - (end[-1][u] if greater == 0 else 0)
        else:
            case = 2
            gap = du-dv
            delta = 0 if gap == 1 else h * (1 << (gap-1))
        if delta == twice_score_delta:
            lawful[case].append((u,v))
            check(delta == 0 and u not in marks and v not in marks, "neutral unmarked")
            check((board[u]^board[v]) & ~((1<<u)|(1<<v)) == 0, "unmarked twins")
    required = {(u,v) for u in range(16,91) for v in range(16,91)
                if u not in marks and v not in marks and
                board[u].bit_count() == board[v].bit_count()+1}
    check(lawful[0] == [(2,0)] and not lawful[1] and set(lawful[2]) == required,
          "classification of all lawful single flips")
    check(list(map(len,lawful)) == [1,0,66], "lawful counts")
    print("All 4095 single reversals: 1 core, 0 cross, 66 suffix lawful; all swap unmarked twins.")


def main():
    _, lower, lower_marks, lower_edges, *_ = fixture(0)
    large_lower = reverse(lower, lower_edges)
    check(row_indices(large_lower, lower_marks) == (11,21,26,33,51), "lower marks")
    check(hamilton_count(reverse(fixture(0)[0], lower_edges[:1])) == 65539, "lower core")
    _, host, marks, old_flips, *_ = fixture(1)
    check(tuple(marks) == OLD_MARKS, "archive labels")
    source = reverse(host, old_flips)
    old = endpoint(source, OLD_MARKS, (45,53,62,74,79), 458761)
    check(score(row_indices(source, NEW_MARKS)) == HALF, "short source score")
    short = endpoint(reverse(source, SHORT_CORE+SHORT_SUFFIX), NEW_MARKS,
                     (12,30,69,74,85), 458773)
    check(row_indices(source, NEW_MARKS) == (12,29,68,75,85), "short source")
    check(458773 == 7*65539, "sevenfold target")
    L = (2,32,3,23,39,141,63,95)
    d0 = (30,140,104,208,70,27,163,53)
    d1 = (30,140,232,240,70,19,163,49)
    check(reverse(join(L,dual(d0)),[(6,9)]) == old, "old decomposition")
    check(reverse(join(L,dual(d1)),[(6,9)]) == short, "new decomposition")
    check(rooted_profile(L,6) == (53,467,1), "left profile")
    check([rooted_profile(d,1) for d in (d0,d1)] == [(657,908,96),(657,908,84)], "right profiles")
    check([path_prefixes(d,1) for d in (d0,d1)] == [(1,3,10,29),(1,3,11,29)], "short paths")
    hostile = reverse(d0, [(4,2)])
    check(path_prefixes(hostile,1) == (1,3,11,29), "same pentagon transfer")
    check(rooted_profile(hostile,1) == (581,786,76) and 53*581+467*786-76 == 397779,
          "same short paths, different full count")
    old_p, new_p = map(rooted_pentagons,(old,short))
    check([new_p[v]-old_p[v] for v in range(8)] == [1,1,1,1,1,1,6,0], "pentagon transfer")
    for arc, h in zip(SHORT_CORE, (470647,453841)):
        check(hamilton_count(reverse(old,[arc])) == h, "single-core hostile control")

    suffix18 = suffix_schedule(source, (45,54,69,70))
    check(len(suffix18) == 12, "adjacent flank swaps")
    c18 = endpoint(reverse(source,EIGHTEEN_CORE+suffix18), OLD_MARKS, (45,54,69,70,77),458773)
    pent18 = rooted_pentagons(c18)
    check(all(abs(x-y)!=1 for x,y in zip(pent18,old_p)) and pent18[8]-old_p[8]==-35,
          "eighteen-flip pentagon boundary")

    c27 = relabel(short,1,8)
    e27 = changes(old,c27)
    suffix27 = suffix_schedule(source,(41,46,62,71))
    check(len(e27) == 13 and len(suffix27) == 14, "fixed-mark unit witness length")
    final = endpoint(reverse(source,e27+suffix27), OLD_MARKS, (41,46,62,71,85),458773)
    check(final == c27 and old_p[8] == old_p[1] == 56 and rooted_pentagons(final)[8] == 57,
          "same old mark gains one directed pentagon")
    print("5/18/27 flip repairs passed; 27-flip marked vertex 8 goes from 56 to 57.")
    print("18-flip suffix:", suffix18)
    print("27-flip core:", e27, "suffix:", suffix27)
    all_neighbors(source, OLD_MARKS)


if __name__ == "__main__":
    main()
