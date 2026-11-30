"""All-order certificate for the one-insertion, one-old-flip obstruction at 35."""
from collections import Counter
from itertools import combinations
from seed_moves import PREVIOUS, height, require
from return23 import deletions, flip, skeleton, strong_cores


def main():
    cores = strong_cores()  # All nonsingleton strong cores through height 51.
    states = {}

    def extend(state, h):
        states[state] = h
        for core, factor in cores.items():
            if h * factor <= 47:
                extend(state + (core,), h * factor)

    extend((), 1)
    flip35 = {s for s in states if states[s] == 35}
    delete47 = {s for s in states if states[s] == 47}
    for s, h in states.items():
        for i, core in enumerate(s):
            if h == 47:
                for sub in deletions(core):
                    delete47.add(s[:i] + skeleton(sub) + s[i+1:])
            for a, b in combinations(range(len(core)), 2):
                t = s[:i] + skeleton(flip(core, a, b)) + s[i+1:]
                if t in states:
                    if h == 35:
                        flip35.add(t)
                    if states[t] == 35:
                        flip35.add(s)
    left = Counter(states[s] for s in flip35)
    right = Counter(states[s] for s in delete47)
    require(set(left) & set(right) == {17} and not (flip35 & delete47), "no common shape")
    for side, deck in [(flip35, [3,3,5,5,9,9]), (delete47, [1,1,9,9,9,9])]:
        common = [s for s in side if states[s] == 17]
        require(len(common) == 1 and len(common[0]) == 1, "unique height-17 core")
        core = common[0][0]
        require(sorted(map(height, deletions(core))) == deck, "six-vertex deletion deck")
        require(sorted(r.bit_count() for r in core) == [1,1,2,3,4,4], "same degree sequence")
    print("After flipping at 35:", sorted(left))
    print("After deleting at 47:", sorted(right))
    print("Different height-17 deletion decks exclude the only numerical match.")


if __name__ == "__main__":
    main()
