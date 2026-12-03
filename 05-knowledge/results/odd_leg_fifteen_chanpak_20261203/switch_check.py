"""Count full directed spanning paths by removing one vertex and cutting the path there."""

from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
import sys

RESULTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RESULTS / "chanpak_absolute_entropy_27_31_33"))
from tail_targets import Kernel, path_counts, profiles, switched


def converse(rows):
    return tuple(((1 << len(rows)) - 1) ^ row ^ (1 << i) for i, row in enumerate(rows))


def endpoint_choices(total, good, empty):
    return ((0, 1),) if empty else ((1, good), (2, total - good))


def count_at_apex(rows, apex, blocks):
    """Each block beats the later blocks. Read prefix terminals and suffix starts independently."""
    assert sorted([apex] + [v for block in blocks for v in block]) == list(range(len(rows)))
    later = 0
    for block in reversed(blocks):
        assert all(rows[i] & later == later for i in block)
        later |= sum(1 << i for i in block)
    states = Counter({(0, 0): 1})  # statuses 0 empty, 1 compatible, 2 incompatible
    for block in blocks:
        induced = tuple(sum(((rows[i] >> j) & 1) << k for k, j in enumerate(block)) for i in block)
        totals, ends = path_counts(induced)
        _, starts = path_counts(converse(induced))
        full = len(totals) - 1
        local = Counter()
        for prefix in range(full + 1):
            suffix = full ^ prefix
            terminals = sum(ends[prefix][k] for k, i in enumerate(block) if rows[i] >> apex & 1)
            initials = sum(starts[suffix][k] for k, i in enumerate(block) if rows[apex] >> i & 1)
            for a, weight_a in endpoint_choices(totals[prefix], terminals, not prefix):
                for b, weight_b in endpoint_choices(totals[suffix], initials, not suffix):
                    local[a, b] += weight_a * weight_b
        combined = Counter()
        for (a, b), weight in states.items():
            for (c, d), multiplicity in local.items():
                combined[c or a, b or d] += weight * multiplicity
        states = combined
    return sum(count for (a, b), count in states.items() if a != 2 and b != 2)


def toggle(rows, edges):
    edited = list(rows)
    for i, j in edges:
        edited[i] ^= 1 << j
        edited[j] ^= 1 << i
    return tuple(edited)


def cyclic_triangles(rows):
    return comb(len(rows), 3) - sum(comb(r.bit_count(), 2) for r in rows)


def cut_board(body, to_apex, word):
    bits = tuple(map(int, bin(word)[2:])) if word else ()
    width, n = len(bits), len(body)
    apex = width + n
    rows = []
    for i, bit in enumerate(bits):
        successors = (1 << apex) - (1 << (i + 1))
        rows.append(successors | ((1 - bit) << apex))
    rows.extend((row << width) | ((to_apex >> j & 1) << apex) for j, row in enumerate(body))
    rows.append(sum(bit << i for i, bit in enumerate(bits)) | ((((1 << n) - 1) ^ to_apex) << width))
    blocks = [(i,) for i in range(width)] + [tuple(range(width, apex))]
    return tuple(rows), apex, blocks


def reflected_indices(t):
    b = (t*t - 1) // 2
    return (6*t-1, 6*b-1, 6*b+7), (6*t+1, 6*b+1, 6*b+5)


def totals(indices):
    tetra = sum(comb(j+1, 3) for j in indices)
    return tetra, 4*tetra + sum(indices)


def marked_board():
    body = (1984,1921,1987,1927,1999,1951,1834,1600,1152,256,512)
    upper = (38,60,56,17,33,8)
    lower = (38,60,40,17,37,8)
    k = Kernel(upper, lower, 5, 25, 28, 10, 2)
    word = 1031
    up, low = switched(body, word, k)
    apex = len(upper) + len(body) - 1
    blocks = [tuple(range(len(upper))), tuple(range(len(upper), apex))]
    blocks.extend((i,) for i in range(apex+1, len(low)))
    assert toggle(low, [(2, 4)]) == up
    # The two factors in the switch are actual starting-path counts.
    assert profiles(body)[-1][5] == 1
    candidates = []
    for mask in range(1, 1 << len(upper)):
        if mask & 20 == 20:
            continue
        labels = [i for i in range(len(upper)) if mask >> i & 1]
        sub = tuple(sum(((upper[i] >> j) & 1) << k for k, j in enumerate(labels)) for i in labels)
        _, starts = path_counts(converse(sub))
        candidates.extend((mask, v) for v, s in zip(labels, starts[-1]) if s == 2)
    assert candidates
    low_count, up_count = [count_at_apex(rows, apex, blocks) for rows in (low, up)]
    assert (low_count, up_count) == (410576159, 410576161)
    assert sorted(row.bit_count() for row in low) == sorted(row.bit_count() for row in up)
    def triangle_labels(rows):
        return {triple for triple in combinations(range(len(rows)), 3)
                if all(sum((rows[i] >> j) & 1 for j in triple) == 1 for i in triple)}
    before, after = triangle_labels(low), triangle_labels(up)
    assert before - after == {(2,3,4)} and after - before == {(0,2,4)}
    print("Marked", len(low), "vertices, path counts", low_count, up_count,
          "triangles", cyclic_triangles(low), "left mask and mark", candidates[0])
    return low, up


def synchronized(leg, low, up, counts):
    initial, final = reflected_indices(leg)
    n = len(low)
    final_order = max(initial + final)
    assert n < min(initial + final)
    # The transitive chain beats the entire core, so rank = outdegree + 1.
    chain = tuple((1 << i) - 1 for i in range(n, final_order))
    first = low + chain
    last = up + chain
    mark_edges = []
    for j, k in zip(initial, final):
        direction = 1 if k > j else -1
        mark_edges.extend((j-1, j-1+i*direction) for i in (1, 2))
    last = toggle(last, mark_edges)
    core_edits = sum((a ^ b).bit_count() for a, b in zip(low, up)) // 2
    assert sum((a ^ b).bit_count() for a, b in zip(first, last)) == 2*(6 + core_edits)
    assert (cyclic_triangles(first), cyclic_triangles(last)) == (cyclic_triangles(low), cyclic_triangles(up))
    for expected, rows, count in zip((initial, final), (first, last), counts):
        actual = tuple(rows[j-1].bit_count()+1 for j in initial)
        assert actual == expected
        f, o = totals(actual)
        assert f == totals(initial)[0] and o == count
        # Exact H is the certified core count times one for the transitive chain.
        assert sorted((row >> n).bit_count() for row in rows[n:]) == list(range(final_order-n))
        assert all(row & ((1 << n) - 1) == (1 << n) - 1 for row in rows[n:])
    print("Synchronized", len(first), "vertices,", 6+core_edits, "flips,", initial, "to", final)


if __name__ == "__main__":
    for leg, body, q, edge, word in (
        (9, (102,92,120,81,33,74,16), 30, (0,5), 30322),
        (13, (254,236,152,112,226,196,132,8), 48, (2,3), 382653),
        (15, (126,108,88,112,34,68,16), 53, (3,4), 1321716),
    ):
        rows, apex, blocks = cut_board(body, q, word)
        width = apex - len(body)
        high = toggle(rows, [(i+width, j+width) for i,j in [edge]])
        result = tuple(count_at_apex(board, apex, blocks) for board in (rows, high))
        expected = tuple(totals(indices)[1] for indices in reflected_indices(leg))
        assert result == expected
        print("Cut", leg, len(rows), result, "directed triangles", cyclic_triangles(rows), cyclic_triangles(high))
    synchronized(15, *marked_board(), (410576159,410576161))
