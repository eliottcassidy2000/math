"""All twenty affine Frobenius maps as four binary ports in two five-site tiles."""

from collections import Counter, defaultdict
from itertools import permutations, product


def need(truth, why):
    if not truth:
        raise ValueError(why)


N = 4
I = tuple(1 << j for j in range(N))
J = tuple(reversed(I))
BASIS = (3, 12, 23, 17)  # even subsets of {0,1,2,3,4}, in paired order


def xor_all(values):
    out = 0
    for x in values:
        out ^= x
    return out


def apply(m, x):
    return xor_all(col for i, col in enumerate(m) if x & (1 << i))


def multiply(m, n):
    return tuple(apply(m, col) for col in n)


def tr(m):
    return tuple(sum(((col >> i) & 1) << j for j, col in enumerate(m))
                 for i in range(N))


def star(m):
    return multiply(J, multiply(tr(m), J))


COORDINATE = {apply(BASIS, x): x for x in range(16)}


def matrix(a, b):
    def permute(v):
        return sum(1 << ((a*j+b) % 5) for j in range(5) if v & (1 << j))
    return tuple(COORDINATE[permute(v)] for v in BASIS)


def read(m):
    fixed = sum(apply(m, x) == x for x in range(16))
    return {16: 4, 1: -1, 4: 0, 2: 0}[fixed]


FIVE_PAIRS = tuple((i, j) for i in range(5) for j in range(i+1, 5))
FIVE_PERMS = tuple(permutations(range(5)))


def tile(m):
    rows = [0]*5
    for i, j in FIVE_PAIRS:
        forward = j == i+1 or m[j-1] & (1 << i)
        v, w = (i, j) if forward else (j, i)
        rows[v] |= 1 << w
    return tuple(rows)


def converse(rows):
    return tuple(31 ^ (1 << i) ^ row for i, row in enumerate(rows))


def tile_class(rows):
    return min(tuple((rows[p[i]] >> p[j]) & 1 for i, j in FIVE_PAIRS)
               for p in FIVE_PERMS)


def marks(m):
    return (tile_class(tile(m)), tile_class(tile(tr(m))),
            tuple(col >> j & 1 for j, col in enumerate(m)))


def verify_coarse_marks(matrices):
    arcs = [(i,j) for i,j in FIVE_PAIRS if j > i+1]
    def upper(m):
        return sum(((m[j-1] >> i) & 1) << k for k,(i,j) in enumerate(arcs))
    classes = {}
    for mask in range(64):
        m = tuple(sum(((mask >> k) & 1) << i for k,(i,j) in enumerate(arcs) if j-1 == c)
                  for c in range(4))
        classes[mask] = tile_class(tile(m))
    def code(m):
        diagonal = tuple(m[i] >> i & 1 for i in range(4))
        return classes[upper(m)], classes[upper(tr(m))], diagonal

    histogram = Counter()
    for basis in permutations(range(1,16),4):
        inverse = star(basis)
        if multiply(inverse, basis) != I:
            continue
        seen = {code(multiply(inverse, multiply(m, basis))) for m in matrices.values()}
        histogram[len(seen)] += 1
    need(histogram == {15:40, 16:60, 17:80, 18:100, 19:440}, histogram)
    equal = [(g,h) for g in matrices for h in matrices
             if g<h and code(matrices[g]) == code(matrices[h])]
    need(equal == [((2,2),(3,4))], equal)
    need(len({(code(m), m[1] & 1) for m in matrices.values()}) == 20, 'one arc')
    print("Symplectic bases by count of distinguishable natural marks:", dict(sorted(histogram.items())))


def main():
    matrices = {(a, b): matrix(a, b) for a in range(1,5) for b in range(5)}
    need(len(COORDINATE) == 16 and len(set(matrices.values())) == 20, 'faithfulness')
    need(all((u & v).bit_count() % 2 == int(i+j == 3)
             for i,u in enumerate(BASIS) for j,v in enumerate(BASIS)), 'symplectic basis')
    for (a,b), m in matrices.items():
        need(multiply(m, star(m)) == I, 'adjoint is inverse')
        count = sum((a*j+b) % 5 == j for j in range(5))
        need(read(m) == count-1, 'fixed address trace')
        for (c,d), n in matrices.items():
            need(multiply(m,n) == matrices[a*c % 5,(a*d+b) % 5], 'affine product')
    half_classes = defaultdict(list)
    for k, m in matrices.items():
        half_classes[marks(m)].append(k)
    print("Affine elements by multiplicity of the unlabelled pair with ordered diagonal:",
          dict(sorted(Counter(map(len,half_classes.values())).items())))
    verify_coarse_marks(matrices)
    refl = [matrices[4,b] for b in range(5)]
    for r in refl:
        need(r == star(r), 'reflection')
        for t in (tile(r),tile(tr(r))):
            need(tile_class(t) == tile_class(converse(t)), 'self-converse half')
    for i,j in product(range(5), repeat=2):
        need(multiply(refl[i],refl[j]) == matrices[1,(i-j) % 5], 'reflection seams')
    by_pair = defaultdict(set)
    for i,j in product(range(5), repeat=2):
        by_pair[(marks(refl[i]), marks(refl[j]))].add(read(multiply(refl[i],refl[j])))
    print("Distinct coarse marks on five reflectors:", len(set(map(marks,refl))))
    print("Pairs of coarse marks admitting both prime weights:",sum(len(values)==2 for values in by_pair.values()))
    def height(rows):
        return sum(all(rows[p[i]] & (1 << p[i+1]) for i in range(4)) for p in FIVE_PERMS)
    heights = [(height(tile(m)), height(tile(tr(m)))) for m in refl]
    need(heights == [(15,11),(11,13),(13,11),(1,11),(13,9)], 'Hamiltonian marks')
    print("Path counts on the reflector tile pairs:", heights)
    need(read(I) == 4 and read(matrices[1,1]) == -1, 'literal controls')


if __name__ == '__main__':
    main()
