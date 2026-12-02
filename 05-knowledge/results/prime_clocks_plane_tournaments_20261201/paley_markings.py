"""Tournament markings of Paley incidence, including the projective actions at 7 and 11."""

from itertools import combinations, permutations
from math import gcd


def bijections(rows, marking):
    p = len(rows)
    full = (1 << p) - 1
    answer = []
    current = [0] * p

    def complete(candidates, remaining):
        if not remaining:
            answer.append(tuple(current))
            return
        i = min(remaining, key=lambda j: candidates[j].bit_count())
        rest = remaining - {i}
        options = candidates[i]
        while options:
            choice = options & -options
            options ^= choice
            image = choice.bit_length() - 1
            next_options = candidates.copy()
            for j in rest:
                if marking:
                    # Exactly one of A[i,m(j)] and A[j,m(i)] must be one.
                    allowed = full ^ rows[i] if rows[j] & choice else rows[i]
                else:
                    # A relabeling of the original tournament preserves every arc.
                    allowed = rows[image] if rows[i] >> j & 1 else full ^ rows[image]
                next_options[j] &= allowed & ~choice
                if not next_options[j]:
                    break
            else:
                current[i] = image
                complete(next_options, rest)

    initial = [full ^ row for row in rows] if marking else [full] * p
    complete(initial, set(range(p)))
    return answer


def projective_action(rows, markings):
    p = len(rows)
    identity = tuple(range(p))
    mark = min(set(markings) - {identity})
    ordered = []
    for _ in range(p):
        ordered.append(mark)
        mark = tuple((mark[(i-1) % p] + 1) % p for i in range(p))
    ordered.append(identity)  # Last position denotes infinity.
    assert set(ordered) == set(markings) and len(set(ordered)) == p+1
    row_parts = [set() for _ in range(p)]
    col_parts = [set() for _ in range(p)]
    for i, j in combinations(range(p+1), 2):
        shared = [(k, v) for k, v in enumerate(ordered[i]) if v == ordered[j][k]]
        assert len(shared) == 1
        k, v = shared[0]
        row_parts[k].add((i, j))
        col_parts[v].add((i, j))
    assert all(len(row & col) == (0 if rows[i] >> j & 1 else 1)
               for i, row in enumerate(row_parts) for j, col in enumerate(col_parts))
    row_parts, col_parts = [{frozenset(part) for part in partitions}
                            for partitions in (row_parts, col_parts)]
    shift = tuple((x+1) % p for x in range(p)) + (p,)
    inversion = (p,) + tuple(-pow(x, -1, p) % p for x in range(1, p)) + (0,)
    for action in (shift, inversion):
        for partition in (row_parts, col_parts):
            image = {frozenset(tuple(sorted((action[i], action[j]))) for i, j in part)
                     for part in partition}
            assert image == partition

    group = {tuple(range(p+1))}
    frontier = list(group)
    while frontier:
        g = frontier.pop()
        for h in (shift, inversion):
            gh = tuple(g[j] for j in h)
            if gh not in group:
                group.add(gh)
                frontier.append(gh)
    diagonal_order = len(bijections(rows, marking=False))
    assert len(group) == p*(p*p-1)//2 == len(markings)*diagonal_order
    print(f"  projective action {len(group)}, marked stabilizer {diagonal_order}")



def marking_count_control(n=5):
    # Count the same (tournament, marking) pairs by tournament and by cycle type.
    pairs = list(combinations(range(n), 2))
    total = 0
    for mask in range(1 << len(pairs)):
        rows = [0] * n
        for k, (i, j) in enumerate(pairs):
            source, target = (i, j) if mask >> k & 1 else (j, i)
            rows[source] |= 1 << target
        total += len(bijections(rows, marking=True))
    by_permutation = 0
    for perm in permutations(range(n)):
        unseen, lengths = set(range(n)), []
        while unseen:
            x, length = next(iter(unseen)), 0
            while x in unseen:
                unseen.remove(x)
                x, length = perm[x], length+1
            lengths.append(length)
        if all(d % 2 for d in lengths):
            by_permutation += 1 << sum(gcd(a,b) for a,b in combinations(lengths, 2))
    assert total == by_permutation
    print(f"order {n} marking count, both enumerations: {total}")


def main():
    marking_count_control()
    for p in (7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83, 103):
        squares = {x*x % p for x in range(1, p)}
        rows = [sum(1 << ((i+d) % p) for d in squares) for i in range(p)]
        markings = bijections(rows, marking=True)
        assert len(markings) == (p+1 if p in (7, 11) else 1)
        print(f"p={p}, markings={len(markings)}")
        if p in (7, 11):
            projective_action(rows, markings)


if __name__ == "__main__":
    main()
