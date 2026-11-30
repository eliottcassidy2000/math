"""Direct run-word counts for both cofactor identities on small labelled cuts."""
from itertools import combinations, permutations
from math import comb, factorial


def check(lower_size, upper_size):
    size = lower_size + upper_size
    lower = tuple(range(lower_size))
    upper = tuple(range(lower_size, size))
    pairs = list(combinations(range(size), 2))

    # Interleave the marked visits between exterior vertices. Fix every edge
    # incident to the mark and record the exterior edge requirements as masks.
    need = []
    visits = min(lower_size, upper_size) + (lower_size != upper_size)
    for word in permutations(range(size)):
        for slots in combinations(range(size+1), visits):
            mask = value = 0
            for i in slots:
                if (i > 0 and word[i-1] in lower) or (i < size and word[i] in upper):
                    break
            else:
                for i, (x, y) in enumerate(zip(word, word[1:]), 1):
                    if i not in slots:
                        bit = 1 << pairs.index((min(x,y), max(x,y)))
                        mask |= bit
                        if x < y:
                            value |= bit
                need.append((mask, value))

    for bits in range(1 << len(pairs)):
        def arc(x, y):
            return bool(bits >> pairs.index((min(x,y), max(x,y))) & 1) == (x < y)

        def perm(rows, cols):
            return sum(all(arc(x,y) for x,y in zip(rows, order))
                       for order in permutations(cols))

        if lower_size == upper_size:
            p = perm(lower, upper)
            edges = sum(arc(x,y) for x in lower for y in upper)
            expected = (lower_size*(lower_size+2)-edges)*p
            for x in lower:
                for y in upper:
                    a = sum(arc(x,z) for z in lower if z!=x)
                    b = sum(arc(z,y) for z in upper if z!=y)
                    expected += (1+a)*(1+b)*perm(tuple(z for z in lower if z!=x),
                                                tuple(z for z in upper if z!=y))
        else:
            expected = 0
            for x,y in combinations(lower,2):
                remaining = tuple(z for z in lower if z not in (x,y))
                dx = sum(arc(x,z) for z in lower if z!=x)
                dy = sum(arc(y,z) for z in lower if z!=y)
                common = sum(arc(x,z) and arc(y,z) for z in remaining)
                expected += perm(remaining,upper)*(dx+dy+dx*dy-common)
        direct = sum((bits & mask) == value for mask,value in need)
        assert factorial(visits-1)*expected == direct, (lower_size, upper_size, bits)
    print(f"{lower_size} by {upper_size}: {1 << comb(size,2)} labelled cuts")


if __name__ == "__main__":
    check(2,2)
    check(3,1)
