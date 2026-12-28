"""Missing-edge witnesses for a 53-branch exterior. See PROBE.md and ANCHORS.md."""
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "moore57_lines_20261228"))
from decoder import H, Q, bits, groups, graph, finish


def first(mask):
    return (mask & -mask).bit_length() - 1


def probe_union(x, z, lmat, missing, branches, q=Q, count=7):
    """The +2 coordinates of the paired exchange readings, using binary masks."""
    a, c = x // q, z // q
    assert (missing[x] >> z) & 1
    answer = 0
    for b, group in enumerate(branches):
        if b in (a, c):
            continue
        i = first(lmat[z] & group)
        j = first(lmat[x] & group)
        u = first(lmat[i] & branches[a])
        v = first(lmat[j] & branches[c])
        assert min(i, j, u, v) >= 0 and i != j
        answer |= missing[x] & missing[z] & ~(missing[u] | missing[v])
        count -= 1
        if not count:
            return answer
    raise ValueError("too few auxiliary branches")


def star(x, group, missing, common):
    """Given one tip group, find a 4+1 or 3+2 witness, or return None."""
    tips = tuple(bits(group & missing[x]))
    assert len(tips) == 4
    masks = [common(x, z) for z in tips]
    lost = missing[x] & ~(group | masks[0] | masks[1] | masks[2] | masks[3])
    if lost:
        return tips + (first(lost),)
    for i, mask in enumerate(masks):
        for j, other in enumerate(masks):
            if i != j:
                mask &= ~other
        while mask:
            y = first(mask)
            mask ^= 1 << y
            rest = mask & ~missing[y]
            if rest:
                return tips[:i] + tips[i+1:] + (y, first(rest))
    return None


def anchor_lines(missing, branches, a=0, b=1):
    """Singleton filter from ANCHORS.md. The caller still checks the partition."""
    for x in bits(branches[a]):
        for y in bits(missing[x] & branches[b]):
            w = (missing[x] & missing[y]) | (1 << x) | (1 << y)
            keep = w
            for branch in branches:
                part = branch & w
                if part.bit_count() == 1:
                    keep &= missing[first(part)] | part
            yield keep


def diagnose(tables, paired=True):
    """Raise ValueError on bad format or decoder.Rejected on girth failure.

    For a valid exterior return ('edge', x, z, 58 common points),
    ('star', x, five tips), or ('complete', all 1596 tables).
    """
    lmat, missing = graph(tables)
    branches = groups(H, Q)
    for x, row in enumerate(missing):
        for z in bits(row >> (x + 1)):
            z += x + 1
            contacts = row & missing[z]
            if contacts.bit_count() > 57:
                return "edge", x, z, tuple(bits(contacts))[:58]

    def common(x, z):
        if paired:
            return probe_union(x, z, lmat, missing, branches)
        return missing[x] & missing[z]

    for x in range(7 * Q):
        for j, group in enumerate(branches):
            if x // Q != j:
                tips = star(x, group, missing, common)
                if tips:
                    assert all(missing[x] >> z & 1 for z in tips)
                    assert all(not (missing[y] >> z & 1) for y, z in combinations(tips, 2))
                    return "star", x, tips
    lines = list(anchor_lines(missing, branches))
    return "complete", finish(tables, lmat, missing, lines)
