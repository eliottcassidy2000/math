"""Count ordinary paths with an increasing interval homogeneous except at a single reader."""
from functools import cache
from itertools import permutations


@cache
def fillings(bits, slots, first_out, last_in):
    """Assign increasing labels to nonempty sorted slots with two optional boundary tests."""
    if slots == 0:
        return int(not bits)
    # The slot following the reader must start with a 1. The slot preceding it must end in a 0.
    # When both slots exist they are distinct. By permutation symmetry we may use these indices.
    first_slot = 0 if first_out else -1
    last_slot = int(first_out) if last_in else -1
    states = {(0, True): 1}
    for contact in bits:
        next_states = {}
        for (seen, ok), ways in states.items():
            for slot in range(slots):
                bit = 1 << slot
                if slot == first_slot and not seen & bit and not contact:
                    continue
                last_ok = not contact if slot == last_slot else ok
                state = seen | bit, last_ok
                next_states[state] = next_states.get(state, 0) + ways
        states = next_states
    return states.get(((1 << slots) - 1, True), 0)


def count(rows, interior, reader):
    interior = tuple(interior)
    outside = tuple(i for i in range(len(rows)) if i not in interior)
    assert all(rows[i] >> j & 1 for pos, i in enumerate(interior) for j in interior[pos+1:])
    assert reader in outside and interior
    for i in outside:
        if i != reader:
            assert len({rows[i] >> v & 1 for v in interior}) == 1
    bits = tuple(rows[reader] >> v & 1 for v in interior)
    first = interior[0]
    total = 0
    for order in permutations(outside):
        required = optional = 0
        for j in range(len(order) + 1):
            u = order[j-1] if j else None
            v = order[j] if j < len(order) else None
            can_fill = (u is None or u == reader or rows[u] >> first & 1) and (
                v is None or v == reader or rows[first] >> v & 1)
            can_skip = u is None or v is None or rows[u] >> v & 1
            if not (can_fill or can_skip):
                break
            if not can_skip:
                required |= 1 << j
            elif can_fill:
                optional |= 1 << j
        else:
            before = order.index(reader)
            choice = optional
            while True:
                used = required | choice
                total += fillings(bits, used.bit_count(), bool(used >> (before+1) & 1), bool(used >> before & 1))
                if not choice:
                    break
                choice = (choice-1) & optional
    return total

if __name__ == '__main__':
    from rooted_cube import PERFECT, binary_select, gate, starts

    for n in (2, 3, 4):
        for mask in (0, 7, 23, 55):
            graph = gate(n, mask, binary=True)
            assert count(graph, range(1, n), n+5) == sum(starts(graph))
    for length in (2, 3):
        x = 1 << (length-1)
        for contact in (0, 1, 3):
            totals = [sum(starts(gate(length, contact | (s << length), binary=True))) for s in range(8)]
            pair_differences = [totals[a | b] - totals[a] - totals[b] + totals[0]
                                for a, b in ((1, 2), (1, 4), (2, 4))]
            assert pair_differences == [-7*x-4, -6*x-2, -5*x-4]
    width, mask = binary_select(PERFECT-1)
    values = [count(gate(width, mask | (s << width), binary=True), range(1, width), width+5)
              for s in range(8)]
    mixed = values[:]
    for i in range(3):
        for s in range(8):
            if s >> i & 1:
                mixed[s] -= mixed[s ^ (1 << i)]
    assert len(set(values)) == 8
    assert mixed[-1] == 0 and all(d < 0 for d in mixed[1:-1])
    for s, (value, difference) in enumerate(zip(values, mixed)):
        print(s, value, difference)
