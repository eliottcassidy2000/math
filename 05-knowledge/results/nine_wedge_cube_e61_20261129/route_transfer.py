"""Read --edges and --chains census streams; compare ordered and commuting corrections."""
import sys
from collections import Counter
from itertools import combinations

from port_stars import ending_paths

PAIRS = list(combinations(range(9), 2))
WORD = '111111111111101110111111111111111101'
ARCS = [(1, 5), (2, 4), (7, 8)]


def readout(mask):
    rows = [0] * 9
    switched = {arc for i, arc in enumerate(ARCS) if mask >> i & 1}
    for digit, pair in zip(WORD, PAIRS):
        i, j = pair
        if (digit == '0') ^ (pair in switched):
            i, j = j, i
        rows[i] |= 1 << j
    return sum(ending_paths(rows)[-1])


def summarize(edge_file, chain_file):
    starts = set()
    chains = Counter()
    matching = Counter()
    with open(edge_file) as stream:
        for line in stream:
            if line.startswith("U 9 "):
                starts.add(int(line.split()[2]))
    with open(chain_file) as stream:
        for line in stream:
            if not line.startswith("P "):
                continue
            _, count, _, *slots = line.split()
            h = int(count)
            assert h >= 15 and (h - 15) % 6 == 0
            chains[h] += 1
            if len({v for slot in slots for v in PAIRS[int(slot)]}) == 6:
                matching[h] += 1
    separate = [h for h in starts if h >= 15 and (h-15) % 6 == 0 and {h+2, h+4} <= starts]
    assert (len(separate), len(chains), len(matching)) == (443, 47, 9)
    assert (sum(chains.values()), sum(matching.values())) == (224, 22)
    assert (chains[27], matching[27]) == (24, 0)
    print('bands with separate edges, ordered chains, and matching chains:', 443, 47, 9)
    print('matching starts:', sorted(matching))


if __name__ == '__main__':
    actual = [readout(i) for i in range(8)]
    assert actual == [111, 113, 111, 115, 133, 119, 133, 117]
    print('physical cube in subset order:', actual)
    if len(sys.argv) == 3:
        summarize(*sys.argv[1:])
