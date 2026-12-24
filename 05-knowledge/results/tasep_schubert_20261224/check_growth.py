"""Finite transfer for the error term in COUNT.md. Run python3 -B check_growth.py."""
from functools import lru_cache
from itertools import product
from classify import seeds
from diamond import contains, valid


def reduce_list(words):
    keep = []
    for v in sorted(set(words), key=lambda x: (len(x), x)):
        if not any(contains(v, t) for t in keep):
            keep.append(v)
    return tuple(keep)


def advance(pattern, letter):
    return pattern[1:] if pattern.startswith(letter) else pattern


@lru_cache(None)
def transitions(state, goal):
    """A transition completing a forbidden word is omitted."""
    out = {}
    for c in "012":
        new = reduce_list(advance(p, c) for p in state)
        if "" not in new:
            out[c] = (new, advance(goal, c))
    return out


@lru_cache(None)
def best(state, goal):
    out = transitions(state, goal)
    loops = sum(next_pair == (state, goal) for next_pair in out.values())
    assert loops < 3
    options = [0] if not goal else []
    weight = len(goal)+sum(map(len, state))
    for new, target in out.values():
        if (new, target) != (state, goal):
            assert len(target)+sum(map(len, new)) < weight
            options.append(best(new, target))
    return max(options, default=-10000)+int(loops == 2)


def check():
    forbidden = seeds()
    assert len(set(forbidden)) == 182
    assert all(valid(w) and contains(w, "0022") for w in forbidden)
    start = reduce_list(w[1:] for w in forbidden)
    for goal, expected in [("", 3), ("022", 2)]:
        best.cache_clear()
        depth = best(start, goal)
        print("remaining request", goal or "(none)", "states", best.cache_info().currsize,
              "maximum binary-loop visits on an accepting path", depth)
        assert depth == expected

    # Direct finite controls of the family, bypassing classify.py's shortcuts.
    from diamond import coefficients
    for n in range(4, 10):
        count = 0
        for s in product("012", repeat=n-1):
            word = "0"+"".join(s)
            if valid(word) and not contains(word, "0022"):
                count += 1
                assert max(c for _, c in coefficients(word)) == 1
        print("n", n, "valid 0022 avoiders", count, "all multiplicity-free")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O for the assertions")
    check()

