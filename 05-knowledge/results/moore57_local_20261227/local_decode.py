"""Add the midpoint singleton rule and finish with the radius-two decoder."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"moore57_exact_20261227"))
from decode import Result, bits, recover


def complete(d, tables, extra=(), log=None):
    """Use the zero-based format of decode.recover. Optional log receives round stats."""
    n = d-1
    if d < 2:
        raise ValueError("degree must be at least two")
    count = d*n
    masks = [((1 << n)-1) << (j*n) for j in range(d)]
    N = [0]*count
    filled = [1 << (x//n) for x in range(count)]
    supplied = list(extra)
    rounds = added = 0

    def impossible():
        return Result("impossible", None, rounds, added, 0)

    def install(x, y):
        if not (0 <= x < count and 0 <= y < count):
            return False
        i, j = x//n, y//n
        if (filled[x] >> j) & 1 or (filled[y] >> i) & 1:
            return False
        N[x] |= 1 << y
        N[y] |= 1 << x
        filled[x] |= 1 << j
        filled[y] |= 1 << i
        return True

    for (i, j), pm in tables.items():
        if not 0 <= i < j < d or sorted(pm) != list(range(n)):
            raise ValueError("invalid table")
        for a, b in enumerate(pm):
            if not install(n*i+a, n*j+b):
                raise ValueError("inconsistent table")
    for x, y in supplied:
        if not install(x, y):
            raise ValueError("invalid extra edge")

    all_groups = (1 << d)-1
    while True:
        # Only leaf paths matter for positions not yet occupied at either end.
        near, free, settled = [], [0]*d, 0
        adj = [list(bits(row)) for row in N]
        for x in range(count):
            mask = N[x] | (1 << x)
            for y in adj[x]:
                if (N[y] & mask) != 1 << x:
                    return impossible()
                mask |= N[y]
            near.append(mask)
            if filled[x] == all_groups:
                settled |= 1 << x
            for i in bits(all_groups ^ filled[x]):
                free[i] |= 1 << x
        single, contact = set(), set()
        for x in range(count):
            if filled[x] == all_groups:
                continue
            forbidden = near[x]
            for y in adj[x]:
                forbidden |= near[y]
            options = free[x//n] & ~forbidden
            for j in bits(all_groups ^ filled[x]):
                z = options & masks[j]
                if not z:
                    return impossible()
                if not z & (z-1):
                    y = z.bit_length()-1
                    single.add((min(x, y), max(x, y)))
            # For each settled leaf in a different branch still lacking its
            # unique short route from x, its neighborhood is already known.
            need = settled & ~(near[x] | masks[x//n])
            for t in bits(need):
                z = options & N[t]
                if not z:
                    return impossible()
                if not z & (z-1):
                    y = z.bit_length()-1
                    contact.add((min(x, y), max(x, y)))
        batch = single | contact
        if not batch:
            break
        if log is not None:
            log.append((len(single), len(contact-single)))
        for x, y in sorted(batch):
            if not install(x, y):
                return impossible()
            supplied.append((x, y))
        added += len(batch)
        rounds += 1
    result = recover(d, tables, supplied)
    result.by_singleton += added
    result.rounds += rounds
    return result
