"""Check exact anchor-flip identities directly on finite tournaments."""

from functools import cache


def ribbon(spacers, flipped=None):
    anchors = [0]
    for t in spacers:
        anchors.append(anchors[-1] + t + 1)
    n = anchors[-1] + 1
    predecessors = [(1 << v) - 1 for v in range(n)]
    for seam, (u, v) in enumerate(zip(anchors, anchors[1:])):
        if seam != flipped:
            predecessors[v] ^= 1 << u
            predecessors[u] |= 1 << v
    return predecessors


def hamilton_count(predecessors):
    @cache
    def ending(mask, v):
        remaining = mask ^ (1 << v)
        if not remaining:
            return 1
        choices = predecessors[v] & remaining
        total = 0
        while choices:
            bit = choices & -choices
            total += ending(remaining, bit.bit_length() - 1)
            choices ^= bit
        return total

    n = len(predecessors)
    return sum(ending((1 << n) - 1, v) for v in range(n))


@cache
def H(spacers):
    return hamilton_count(ribbon(spacers))


def gain_formula(spacers, seam):
    total = 0
    for a in range(seam + 1):
        for b in range(seam, len(spacers)):
            s = sum(spacers[a:b + 1])
            w = (1 << (s - 1)) if s else int((b - a + 1) % 2 == 0)
            total += w * H(spacers[:max(0, a - 1)]) * H(spacers[b + 2:])
    return 2 * total


def check():
    exact_cases = set()
    comparisons = 0
    for n in range(2, 9):
        for mask in range(1 << (n - 2)):
            anchors = [0] + [v for v in range(1, n - 1) if mask & (1 << (v - 1))]
            anchors.append(n - 1)
            spacers = tuple(v - u - 1 for u, v in zip(anchors, anchors[1:]))
            for seam in range(len(spacers)):
                before = H(spacers)
                after = hamilton_count(ribbon(spacers, flipped=seam))
                assert after == H(spacers[:seam]) * H(spacers[seam + 1:])
                assert before - after == gain_formula(spacers, seam)
                if before - after == 2:
                    reflected = spacers[::-1], len(spacers) - 1 - seam
                    case = min((spacers, seam), reflected)
                    exact_cases.add((case, before, after))
                comparisons += 1
    assert exact_cases == {(((1,), 0), 3, 1), (((0, 1), 0), 5, 3),
                           (((0, 0), 0), 3, 1), (((0, 0, 0), 0), 5, 3)}
    print(f"{comparisons} labelled seam flips on 2 through 8 vertices agree with both formulas.")
    print("Gain-two cases, up to reversal:", sorted(exact_cases))


if __name__ == "__main__":
    check()
