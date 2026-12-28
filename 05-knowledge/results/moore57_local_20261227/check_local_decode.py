"""Exercise the contact decoder, without any enumeration of tournaments."""
from collections import Counter
from itertools import combinations
from local_decode import complete
from check_decode import hs, table

assert complete(2, {}).status == "complete"
star = {(0, 1): [0, 1], (0, 2): [0, 1]}
assert complete(3, star).tables == star | {(1, 2): [1, 0]}
assert complete(3, star | {(1, 2): [0, 1]}).status == "impossible"
print("Pentagon, Petersen, triangle rejection passed")

graph = hs()
stats = Counter()
for root in range(50):
    full = table(graph, root)
    for i, j in combinations(range(7), 2):
        base = {key: p for key, p in full.items() if i in key or j in key}
        for key in full.keys()-base.keys():
            rounds = []
            answer = complete(7, base | {key: full[key]}, log=rounds)
            assert answer.tables == full
            stats[tuple(rounds)] += 1
assert sum(stats.values()) == 10500
print("Two stars and one table, rounds of (slot, extra midpoint) counts")
for schedule, count in sorted(stats.items()):
    print(count, schedule)

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"moore57_six_20261227"))
import check_six
import check_symmetric
for tag, chart in [("A56", check_six.chart(check_six.example())),
                   ("S56", check_symmetric.build())]:
    inp = {(i, j): [x-8 for x in pm] for (i, j), pm in chart.items() if i < j}
    state = complete(57, inp)
    print(tag, "four stars", state.status, state.excess, "surplus options")
    assert state.status == "stalled"
