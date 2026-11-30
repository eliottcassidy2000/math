"""Three physical gain-two switches at a prescribed rooted count and full cycle count."""
from functools import cache
from itertools import combinations

TAIL = (2, 12, 9, 1)
TAIL_WEIGHTS = (2, 2, 2, 3)
PERFECT = (1 << 60) * ((1 << 61) - 1)


def spine(length):
    rows = [sum(1 << j for j in range(length) if j == i-1 or j > i+1) | (15 << length)
            for i in range(length)]
    rows.extend(bits << length for bits in TAIL)
    if length:
        rows[length-1] ^= 1 << (length+3)
        rows[length+3] |= 1 << (length-1)
    return rows


def binary_spine(length, tail=TAIL, entrance=3):
    tail_mask = ((1 << len(tail))-1) << length
    rows = [sum(1 << j for j in range(i+1, length)) | tail_mask for i in range(length)]
    rows.extend(bits << length for bits in tail)
    rows[0] ^= 1 << (length+entrance)
    rows[length+entrance] |= 1
    return rows


def binary_weights(length):
    return (5, *(9 << j for j in reversed(range(length-1))), *TAIL_WEIGHTS)


def binary_select(bottom):
    for small, use_first, use_three in ((0, 0, 0), (3, 0, 1), (5, 1, 0), (8, 1, 1)):
        if bottom < small or (bottom-small) % 9:
            continue
        q = (bottom-small)//9
        length = max(2, q.bit_length()+1)
        mask = use_first | (use_three << (length+3))
        for i in range(1, length):
            if q >> (length-1-i) & 1:
                mask |= 1 << i
        return length, mask
    return None


def starts(rows):
    @cache
    def count(word, first):
        if word == 1 << first:
            return 1
        todo = rows[first] & word
        total = 0
        while todo:
            bit = todo & -todo
            total += count(word ^ (1 << first), bit.bit_length()-1)
            todo ^= bit
        return total
    return tuple(count((1 << len(rows))-1, first) for first in range(len(rows)))


def weights(length):
    terms = [5, 13, 23]
    while len(terms) < length:
        terms.append(sum(terms[-3:]))
    return (9+sum(terms[:length-2]), *reversed(terms[:length-1]), *TAIL_WEIGHTS)


def select(h):
    terms = [5, 13, 23]
    while terms[-1] <= h:
        terms.append(sum(terms[-3:]))
    for length in range(2, len(terms)+3):
        table = weights(length)
        for first in (0, 1):
            for three in (0, 1):
                remainder = h - first*table[0] - 3*three
                if remainder < 0:
                    continue
                mask = first | (three << (length+3))
                for j in range(1, length):
                    if table[j] <= remainder:
                        mask |= 1 << j
                        remainder -= table[j]
                if remainder == 0:
                    return length, mask
    return None


def gate(length, mask, binary=False):
    rows = binary_spine(length) if binary else spine(length)
    return gate_rows(rows, mask)


def gate_rows(rows, mask):
    root = len(rows)
    reader = root + 1
    return tuple(row | (1 << root) | (0 if mask >> j & 1 else 1 << reader)
                 for j, row in enumerate(rows)) + (1 << reader, mask)


# First seven tails cover all 630 residue classes. The last three supply small bottoms.
COVER_TAILS = (
    ((154, 252, 249, 240, 224, 65, 129, 32), 0),
    ((70, 124, 120, 113, 33, 65, 16), 0),
    ((150, 252, 248, 241, 224, 193, 1, 64), 2),
    ((230, 252, 248, 177, 225, 64, 136, 32), 1),
    ((22, 12, 24, 17, 2), 0),
    ((2, 12, 9, 1), 3),
    ((22, 12, 24, 17, 2), 3),
    ((46, 60, 56, 48, 1, 16), 2),
    ((54, 44, 56, 49, 2, 16), 3),
    ((22, 28, 24, 1, 8), 2),
)
def bottom_offsets(tail, entrance):
    n = len(tail)
    rows = tuple(q | ((1 << n) if i == entrance else 0) for i, q in enumerate(tail))
    rows += (((1 << n)-1) ^ (1 << entrance),)
    tail_starts = list(starts(rows)[:n])
    modulus = sum(tail_starts)
    for _ in range(3):
        tail_starts.remove(2)
    offsets = {0}
    for w in [sum(starts(tail)), *tail_starts]:
        offsets |= {b+w for b in offsets}
    return modulus, offsets


def universal_cube(bottom):
    """Return (root index, eight tuples of outgoing row masks), in binary corner order."""
    if bottom < 1:
        raise ValueError("positive bottom required")
    if bottom in (1, 2):
        word, switches = {
            1: ("1101111111111111111100111111", (4, 15, 23)),
            2: ("1110111111111110111100111111", (1, 4, 23)),
        }[bottom]
        corners = []
        for mask in range(8):
            changed = {switches[i] for i in range(3) if mask >> i & 1}
            rows = [0]*8
            for j, (u, v) in enumerate(combinations(range(8), 2)):
                if (word[j] == "1") != (j in changed):
                    rows[u] |= 1 << v
                else:
                    rows[v] |= 1 << u
            corners.append(tuple(rows))
        return 7, corners
    if bottom == 7:
        base = binary_spine(1)
        return len(base), [gate_rows(base, 17 | (mask << 1)) for mask in range(8)]

    for tail, entrance in COVER_TAILS:
        count = starts(binary_spine(1, tail, entrance))[1:]
        modulus = sum(count)
        reserved = [j for j, weight in enumerate(count) if weight == 2][:3]
        # Offset bit zero denotes the weight H(tail), and bit j+1 denotes tail site j.
        offsets = {0: 0}
        for j, weight in enumerate((sum(starts(tail)), *count)):
            if j-1 not in reserved:
                offsets.update({x+weight: mask | (1 << j) for x, mask in offsets.items()})
        for offset, small_mask in offsets.items():
            if offset > bottom or (bottom-offset) % modulus:
                continue
            q = (bottom-offset)//modulus
            length = max(2, q.bit_length()+1)
            lower = (small_mask & 1) | ((small_mask >> 1) << length)
            for i in range(1, length):
                if q >> (length-1-i) & 1:
                    lower |= 1 << i
            base = binary_spine(length, tail, entrance)
            corners = []
            for mask in range(8):
                switch_mask = sum(1 << (length+j) for i, j in enumerate(reserved) if mask >> i & 1)
                corners.append(gate_rows(base, lower | switch_mask))
            return len(base), corners
    raise AssertionError("verified residue cover failed")


def verify_universal_cover():
    for tail, a in COVER_TAILS:
        assert 0 <= a < len(tail)
        assert all(row < 1 << len(tail) and not row >> i & 1 for i, row in enumerate(tail))
        assert all(((tail[i] >> j) ^ (tail[j] >> i)) & 1 for i, j in combinations(range(len(tail)), 2))
    data = [bottom_offsets(tail, a) for tail, a in COVER_TAILS]
    assert all(630 % m == 0 for m, _ in data[:7])
    assert all(any(any((r-b) % m == 0 for b in offsets) for m, offsets in data[:7]) for r in range(630))
    limit = max(max(offsets) for m, offsets in data[:7])
    assert limit == 178
    seven_missing = {h for h in range(1, limit)
                     if not any(any(b <= h and (h-b) % m == 0 for b in offsets) for m, offsets in data[:7])}
    assert seven_missing == {1, 2, 4, 7, 11, 25}
    small_missing = {h for h in range(1, limit)
                     if not any(any(b <= h and (h-b) % m == 0 for b in offsets) for m, offsets in data)}
    assert small_missing == {1, 2, 7}
    assert starts(binary_spine(1)) == (4, 2, 2, 2, 3)
    for h in range(1, 9):
        root, corners = universal_cube(h)
        for mask, rows in enumerate(corners):
            assert rows[root].bit_count() == 1 and starts(rows)[root] == h+2*mask.bit_count()
    print("all 630 residues covered; positive exceptional bottoms certified; all h >= 1")


if __name__ == "__main__":
    verify_universal_cover()
    assert all(starts(binary_spine(i)) == binary_weights(i) for i in range(2, 9))
    for p in (3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521):
        target = (1 << (p-1)) * ((1 << p)-1) - 1
        length, mask = binary_select(target)
        table = binary_weights(length)
        for b in range(8):
            selected = mask | (b << length)
            count = sum(weight for j, weight in enumerate(table) if selected >> j & 1)
            assert count == target + 2*b.bit_count()
            if p == 3:
                assert starts(gate(length, selected, binary=True))[-2] == count
        if p == 61:
            assert length == 119
            readers = [gate(length, mask | (b << length), binary=True) for b in range(8)]
            for b in range(8):
                for j in range(3):
                    differences = [(u, v) for u, v in combinations(range(125), 2)
                                   if (readers[b][u] ^ readers[b ^ (1 << j)][u]) >> v & 1]
                    assert differences == [(length+j, 124)]
            print("binary all-exponent family, p=61, order", length+6, "mask", hex(mask))
    assert all(starts(spine(i)) == weights(i) for i in range(2, 8))
    assert sum(starts(spine(0))) == 5 and sum(starts(spine(1))) == 13
    for p, expected in ((3, 3), (5, 8), (7, 13), (13, 26), (17, 36), (19, 40),
                        (31, 67), (61, 136), (89, 199), (107, 240)):
        target = (1 << (p-1)) * ((1 << p)-1) - 1
        length, mask = select(target)
        assert length == expected
        table = weights(length)
        outputs = []
        for b in range(8):
            selected = mask | (b << length)
            count = sum(weight for j, weight in enumerate(table) if selected >> j & 1)
            assert count == target+2*b.bit_count()
            if p == 3:
                assert starts(gate(length, selected))[-2] == count
            outputs.append(count)
        if p == 61:
            readers = [gate(length, mask | (b << length)) for b in range(8)]
            for b in range(8):
                for j in range(3):
                    other = b ^ (1 << j)
                    differences = [(u, v) for u, v in combinations(range(142), 2)
                                   if (readers[b][u] ^ readers[other][u]) >> v & 1]
                    assert differences == [(length+j, 141)]
            print("exponent", p, "length", length, "mask", hex(mask), "eight counts", outputs)
        else:
            print("exponent", p, "number of vertices", length+6)
