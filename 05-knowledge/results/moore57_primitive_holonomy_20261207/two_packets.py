def two_packets(G, involution):
    """G contains all permutations as 56-tuples or 56-byte strings."""
    identity = bytes(range(56))
    G = {bytes(g) for g in G}
    involution = bytes(involution)
    assert identity in G and involution in G
    assert all(x != y and involution[y] == x for x, y in enumerate(involution))
    pairs = [(x, y) for x, y in enumerate(involution) if x < y]

    def packet(g):
        value = 0
        for i, (x, y) in enumerate(pairs):
            value |= (1 << (56*i + g[x])) | (1 << (56*i + g[y]))
        return value

    def set_bits(value):
        while value:
            low = value & -value
            yield low.bit_length() - 1
            value ^= low

    base = packet(identity)
    uncovered = ((1 << (56*len(pairs))) - 1) ^ base
    all_packets = {packet(g) for g in G}
    assert len(all_packets) == len(G) // 2
    candidates = sorted((p for p in all_packets if not p & base), reverse=True)
    cells = [tuple(set_bits(p)) for p in candidates]
    supports = [0] * (56*len(pairs))
    for j, column in enumerate(cells):
        for i in column:
            supports[i] |= 1 << j
    all_candidates = (1 << len(candidates)) - 1
    neighbors = []
    for column in cells:
        overlap = 0
        for i in column:
            overlap |= supports[i]
        neighbors.append(all_candidates ^ overlap)

    def too_few_colors(allowed, need):
        for _ in range(need - 1):
            available = allowed
            while available:
                low = available & -available
                j = low.bit_length() - 1
                allowed ^= low
                available = (available ^ low) & ~neighbors[j]
            if not allowed:
                return True
        return False

    calls = 0
    def search(allowed, remaining, need):
        nonlocal calls
        calls += 1
        if not remaining:
            return True
        if need < 27 and too_few_colors(allowed, need):
            return False
        choices = min((allowed & supports[i] for i in set_bits(remaining)),
                      key=int.bit_count)
        return any(search(allowed & neighbors[j], remaining ^ candidates[j], need - 1)
                   for j in set_bits(choices))

    exists = search(all_candidates, uncovered, 27)
    return len(candidates), exists, calls

# Involution representatives in the labeling of replay.py, zero-based.
INV4 = [36,49,51,4,3,32,43,10,18,30,7,44,29,35,50,31,24,34,8,33,25,40,41,55,16,20,48,54,52,12,9,15,5,19,17,13,0,42,45,53,21,22,37,6,11,38,47,46,26,1,14,2,28,39,27,23]
INV5 = [7,10,9,15,14,19,22,0,28,2,1,29,32,37,4,3,20,40,42,5,16,24,6,45,21,48,51,52,8,11,34,49,12,41,30,55,39,13,54,36,17,33,18,47,46,23,44,43,25,31,53,26,27,50,38,35]
# Run after loading GEN, group, perm from the linked replay.py:
# print(two_packets(group(list(map(perm, GEN[3]))), INV4))
# print(two_packets(group(list(map(perm, GEN[4]))), INV5))

if __name__ == "__main__":
    from replay import GEN, group, perm
    for i, involution, expected in [(4, INV4, 5076), (5, INV5, 10152)]:
        G = group(list(map(perm, GEN[i-1])))
        n, exists, calls = two_packets(G, involution)
        assert n == expected and not exists
        print(i, len(G)//2, n, exists, calls, flush=True)
