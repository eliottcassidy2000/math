"""Count which Petersen placements can extend the given tournament wedge-sharply."""
from collections import Counter
from petersen_support import WITNESS, SHARP, labels, wedges


def score(rows):
    good = Counter()
    conflicts = Counter()
    for label in labels():
        closed, balanced = wedges(rows, label)
        # A balanced cubic vertex gives two directed wedges; a source or sink gives zero.
        bad = 2 * balanced - closed
        conflicts[bad] += 1
        if bad == 0:
            good[closed] += 1
    return conflicts, good


if __name__ == '__main__':
    for name, rows, total in [('original', WITNESS, 33), ('sharp', SHARP, 35)]:
        conflicts, good = score(rows)
        assert sum(conflicts.values()) == 30240 and conflicts[0] == total
        print(name, 'eligible supports by cyclic wedge score', sorted(good.items()))
