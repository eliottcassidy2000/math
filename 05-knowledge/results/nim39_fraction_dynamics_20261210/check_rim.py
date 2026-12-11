"""Exhaustive normal-play and move-lifting checks on labelled rim circles."""

from functools import cache, reduce
from math import comb
from operator import xor


def mex(values):
    result = 0
    while result in values:
        result += 1
    return result


def canonical(piles):
    return min(piles[i:] + piles[:i] for i in range(len(piles)))


def project(runs):
    marks = [i for i, length in enumerate(runs) if length % 3 == 0]
    if not marks:
        return ()
    gaps = tuple((marks[(i + 1) % len(marks)] - start - 1) % len(runs)
                 for i, start in enumerate(marks))
    return canonical(gaps)


def pile_options(piles):
    values = set()
    for i, left in enumerate(piles):
        j = (i + 1) % len(piles)
        if i == j:
            return {(new,) for new in range(left)}
        for x in range(left + 1):
            for y in range(piles[j] + 1):
                if x == left and y == piles[j]:
                    continue
                option = list(piles)
                option[i], option[j] = x, y
                values.add(canonical(tuple(option)))
    return values


def check_size(n):
    zeroes = {}
    runs = {}
    for word in range((1 << n) - 1):
        z = [i for i in range(n) if not (word >> i) & 1]
        lengths = tuple((z[(i + 1) % len(z)] - a - 1) % n
                        for i, a in enumerate(z))
        if all(length % 3 != 1 for length in lengths):
            zeroes[word], runs[word] = z, lengths

    @cache
    def can_erase(word, target):
        if word == target:
            return True
        diff = word ^ target
        while diff:
            bit = diff & -diff
            diff ^= bit
            step = word ^ bit
            if step in runs and can_erase(step, target):
                return True
        return False

    def down_options(word, contiguous):
        options = set()
        for z, length in zip(zeroes[word], runs[word]):
            edges = [1 << ((z + i + 1) % n) for i in range(length)]
            if contiguous:
                for start in range(length):
                    target = word
                    for bit in edges[start:]:
                        target ^= bit
                        if target in runs and can_erase(word, target):
                            options.add(target)
            else:
                run = sum(edges)
                erased = run
                while erased:
                    target = word ^ erased
                    if target in runs and can_erase(word, target):
                        options.add(target)
                    erased = (erased - 1) & run
        return options

    def arc_options(word):
        boundaries = zeroes[word]
        options = set()
        for i in range(len(boundaries)):
            target = word
            for offset in range(len(boundaries) - 1):
                target |= 1 << boundaries[(i + offset) % len(boundaries)]
                # A legal monotone path can be tested in reverse.
                if target in runs and can_erase(target, word):
                    options.add(target)
        return options

    def interval_value(r):
        d = (r + 2) // 3
        if r % 3:
            return (d - 1) % 2
        return d if d < 2 else 2 + d % 2

    down, fast, up = {}, {}, {}
    ascending = sorted(runs, key=int.bit_count)
    for word in ascending:
        lengths = runs[word]
        down[word] = mex({down[v] for v in down_options(word, True)})
        assert down[word] == reduce(xor, map(interval_value, lengths), 0)
        fast[word] = mex({fast[v] for v in down_options(word, False)})
        assert fast[word] == reduce(xor, (r - 2 * ((r + 2) // 3) for r in lengths), 0)

    for word in reversed(ascending):
        piles = project(runs[word])
        options = arc_options(word)
        up[word] = mex({up[v] for v in options})
        if not piles:
            assert up[word] == len(zeroes[word]) - 1
            continue
        projected = {project(runs[v]) for v in options}
        assert projected == pile_options(piles)
        if len(piles) <= 2:
            assert up[word] == sum(piles)
        elif len(piles) == 3:
            assert (up[word] == 0) == (len(set(piles)) == 1)
        elif len(piles) == 4:
            assert (up[word] == 0) == (piles[:2] == piles[2:])
    return len(runs)


def check_four_surplus():
    for d in range(1, 6):
        n = 3 * d + 4
        count = losing = 0
        for word in range((1 << n) - 1):
            z = [i for i in range(n) if not (word >> i) & 1]
            runs = tuple((z[(i + 1) % len(z)] - a - 1) % n
                         for i, a in enumerate(z))
            if any(r % 3 == 1 for r in runs):
                continue
            piles = project(runs)
            if len(piles) == 4:
                count += 1
                losing += (piles[:2] == piles[2:])
        assert 4 * count == n * comb(d + 3, 3) * 2 ** d
        assert 4 * losing == n * (d + 1) * 2 ** d
    print(f"circumference {n}, d={d}: {losing} losing of {count} physical words")


if __name__ == "__main__":
    count = sum(check_size(n) for n in range(1, 15))
    print(f"Verified all {count} labelled retained words at lengths 1..14: "
          "interval and single-run mex, arc realizability, and surplus 0..4 outcomes.")
    check_four_surplus()
