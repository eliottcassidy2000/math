"""Direct run-word counts for both cofactor identities on small labelled cuts."""
from itertools import combinations, permutations
from math import comb, factorial, gcd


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


def check_final_balanced():
    target = 20561
    for word in ("K??EFr{~Fw^_", "K??Ffrw}Fw^_"):
        matrix = [[0]*6 for _ in range(6)]
        bit = 0
        for j in range(1,12):
            for i in range(j):
                entry = (ord(word[1+bit//6])-63) >> (5-bit%6) & 1
                if entry:
                    assert i < 6 <= j
                    matrix[i][j-6] = 1
                bit += 1

        def permanent(rows, columns):
            return sum(all(matrix[i][j] for i,j in zip(rows,p))
                       for p in permutations(columns))

        vertices = range(6)
        full = permanent(vertices, vertices)
        cofactors = [
            permanent([i for i in vertices if i!=x], [j for j in vertices if j!=y])
            for x in vertices for y in vertices
        ]
        edges = sum(map(sum,matrix))
        divisor = gcd(*cofactors, (48-edges)*full)
        assert (full, edges, divisor, target % divisor) == (192,31,6,5)
        print(word, full, edges, divisor, target % divisor)


if __name__ == "__main__":
    check(2,2)
    check(3,1)
    check_final_balanced()
