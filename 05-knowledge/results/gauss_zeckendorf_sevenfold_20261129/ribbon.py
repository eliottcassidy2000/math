"""Exact marked-spacer, slot-substitution, and prime controls. Stdlib only."""
from functools import cache
from itertools import combinations, product
from math import comb, isqrt

FLANKS = ((3, 0, 1, 0), (3, 0, 0, 1, 0, 0),
          (1, 0, 0, 0, 2, 0, 0), (5, 0, 0, 1, 0))
PROFILES = ((89, 106), (291, 361), (291, 371), (623, 722))


def check(actual, expected, label):
    if actual != expected:
        raise ValueError(f"{label}: {actual!r} != {expected!r}")


def weighted_run(widths, touches_active_port=False):
    """Coloured odd-cycle multiplicity of a nonempty active seam interval."""
    total = sum(widths)
    if total or touches_active_port:
        return 1 << total
    return 2 if len(widths) % 2 == 0 else 0


def marked_flank(widths):
    """Enumerate all seam flags twice, marking the external central seam."""
    readings = []
    for active_port in (False, True):
        reading = 0
        for flags in product((False, True), repeat=len(widths)):
            weight = 1
            start = 0
            for stop in range(len(widths) + 1):
                if stop < len(widths) and flags[stop]:
                    continue
                if start < stop:
                    touches = stop == len(widths) and active_port
                    weight *= weighted_run(widths[start:stop], touches)
                start = stop + 1
            reading += weight
        readings.append(reading)
    return tuple(readings)


def interval_count(widths):
    """Sum packs by their last occupied anchor, without marking the port."""
    ways = [1]  # ways[j] refers to the first j anchors
    for right in range(len(widths) + 1):
        total = ways[right]
        for left in range(right):
            total += weighted_run(widths[left:right]) * ways[left]
        ways.append(total)
    return ways[-1]


def transitive(order):
    return tuple(sum(1 << j for j in range(i + 1, order)) for i in range(order))


def literal_ribbon(widths):
    anchors = [0]
    for width in widths:
        anchors.append(anchors[-1] + width + 1)
    rows = list(transitive(anchors[-1] + 1))
    for a, b in zip(anchors, anchors[1:]):
        rows[a] ^= 1 << b
        rows[b] ^= 1 << a
    return rows, anchors


def substituted_ribbon(left, right, module):
    widths = left + (len(module),) + right[::-1]
    rows, anchors = literal_ribbon(widths)
    begin = anchors[len(left)] + 1
    internal = ((1 << len(module)) - 1) << begin
    for i, row in enumerate(module):
        rows[begin + i] = (rows[begin + i] & ~internal) | (row << begin)
    return tuple(rows)


def path_counter(rows):
    """Independent subset DP using only literal directed arcs."""
    @cache
    def starting(mask, i):
        rest = mask ^ (1 << i)
        if not rest:
            return 1
        choices = rest & rows[i]
        count = 0
        while choices:
            bit = choices & -choices
            count += starting(rest, bit.bit_length() - 1)
            choices ^= bit
        return count

    def count(mask):
        if not mask:
            return 1
        return sum(starting(mask, i) for i in range(len(rows)) if mask >> i & 1)

    return count


def h_and_q2(rows):
    count = path_counter(rows)
    full = (1 << len(rows)) - 1
    return count(full), sum(count(s) * count(full ^ s) for s in range(full + 1))


def all_tournaments(order):
    for mask in range(1 << comb(order, 2)):
        rows = list(transitive(order))
        for k, (i, j) in enumerate(combinations(range(order), 2)):
            if mask >> k & 1:
                rows[i] ^= 1 << j
                rows[j] ^= 1 << i
        yield tuple(rows)


def check_small_modules():
    flank_pairs = (((), ()), ((0,), (1,)), ((1, 0), (0, 1)),
                   ((0, 0), (2,)), ((1, 0), (0, 0, 1)))
    cases = 0
    for left, right in flank_pairs:
        a, b = marked_flank(left)
        c, d = marked_flank(right)
        for order in range(1, 5):
            for module in all_tournaments(order):
                h, q = h_and_q2(module)
                rows = substituted_ribbon(left, right, module)
                check(path_counter(rows)((1 << len(rows)) - 1),
                      a*c*h + b*d*q, f"literal mixed host {left,right,module}")
                cases += 1
    return cases


def onto(m, k):
    """k! S(m,k): ordered covers of a transitive m-module by k nonempty paths."""
    return sum((-1)**(k-j) * comb(k, j) * j**m for j in range(k + 1))


def slot_coefficients(left, right):
    """Identify all possible nonempty-slot coefficients from transitive probes."""
    # A path with k runs of the module needs at least k-1 outside vertices.
    outside = 2 + sum(1 + x for x in left + right)
    coeffs = []
    for m in range(1, outside + 2):
        count = interval_count(left + (m,) + right[::-1])
        previous = sum(c * onto(m, k) for k, c in enumerate(coeffs, 1))
        coeff, rest = divmod(count - previous, onto(m, m))
        check(rest, 0, f"interpolation at transitive order {m}")
        coeffs.append(coeff)
    return coeffs


def is_prime_by_trial(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    return all(n % d for d in range(3, isqrt(n) + 1, 2))


def main():
    check(tuple(map(marked_flank, FLANKS)), PROFILES, "four physical flanks")
    for w, (inactive, _) in zip(FLANKS, PROFILES):
        rows, _ = literal_ribbon(w)
        check(path_counter(rows)((1 << len(rows)) - 1), inactive,
              f"literal flank {w}")
    a, b = PROFILES[0]
    c, d = PROFILES[1]
    A, B = a*c, b*d
    check((A, B), (25899, 38266), "smaller pencil")
    e, f = PROFILES[2]
    g, h = PROFILES[3]
    check((e*g, f*h), (7*A, 7*B), "sevenfold pencil")

    for scale, (left, right) in ((1, FLANKS[:2]), (7, FLANKS[2:])):
        coefficients = slot_coefficients(left, right)
        check(coefficients, [scale * (A + 2*B), scale * B] + [0]*(len(coefficients)-2),
              f"all quotient-word coefficients, scale {scale}")
    cases = check_small_modules()
    print(f"profiles {PROFILES}; {cases} literal substitutions with all modules of orders 1 through 4")
    print(f"nonempty-slot coefficients ({A + 2*B}, {B}) and ({7*(A + 2*B)}, {7*B}); all higher slots vanish")
    farey_tournament = (2, 12, 9, 1)  # arcs 01, 12, 13, 20, 23, 30
    h, q = h_and_q2(farey_tournament)
    check((h, q), (5, 32), "four-vertex marked Farey tournament")
    mixed_prime = A*h + B*q
    check((mixed_prime, 7*mixed_prime), (1354007, 9478049), "nontransitive pair")
    check(is_prime_by_trial(mixed_prime), True, "primality of nontransitive output")
    print(f"four-vertex Farey module: ({mixed_prime}, {7*mixed_prime}); prime checked through {isqrt(mixed_prime)}")
    disk_rows, _ = literal_ribbon((2, 10))
    disk_h, disk_q = h_and_q2(disk_rows)
    check((disk_h, disk_q), (5125, 2073188), "two-gap disk module from literal arcs")
    disk_p = A * disk_h + B * disk_q
    check((disk_p, 7 * disk_p), (79465344383, 556257410681), "disk prime pair")
    check(is_prime_by_trial(disk_p), True, "disk-module prime")
    print(f"two-gap disk module (2, 10): ({disk_p}, {7 * disk_p})")
    for m, p in ((9, 19618091), (21, 80249644331)):
        check(A + B*(1 << m), p, f"smaller prime at {m}")
        check(is_prime_by_trial(p), True, f"primality of {p}")
        for scale, (left, right) in ((1, FLANKS[:2]), (7, FLANKS[2:])):
            check(interval_count(left + (m,) + right[::-1]), scale*p,
                  f"whole ribbon at {m}, scale {scale}")
        print(f"width {m}: ({p}, {7*p}); prime checked by trial division through {isqrt(p)}")


if __name__ == "__main__":
    main()
