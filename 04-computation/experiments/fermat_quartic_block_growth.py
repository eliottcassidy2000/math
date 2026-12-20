"""Leading-type comparisons in actual quartic carries, plus selection controls."""
from itertools import combinations, product
from math import comb, prod

from fermat_adjacent_marks import DIVISORS, certify, word_at
from fermat_zero_product_compression import signed


def require(ok):
    if not ok:
        raise ArithmeticError("quartic control")


def quartic(y, s, k):
    P = (1 << k)+1
    word = signed(y, k)
    require(y*y % P and (y*y*(y*y-s)) % P == 0)
    require(len(set(a for a, sign in word)) == len(word))
    active, exits = {}, {}
    for degree, coefficient in [(4, 1), (2, -s)]:
        for indices in product(range(len(word)), repeat=degree):
            e = sum(word[i][0] for i in indices)
            sign = prod(word[i][1] for i in indices)*(1 if coefficient > 0 else -1)
            for _ in range(abs(coefficient)):
                label = tuple(sorted(indices))
                x, a, h = e, sign, 0
                while True:
                    b = (x+h) % k
                    if b not in active:
                        active[b] = x, a, h, label
                        break
                    z, c, l, other = active.pop(b)
                    wrap = (x+h-z-l)//k
                    if label != other:
                        for start, target in [(label, other), (other, label)]:
                            if len(set(start)) == 4:
                                exits.setdefault(start, target)
                    if a != (-1)**(wrap % 2)*c:
                        break
                    if l < h:
                        x, a, h, label = z, c, l, other
                    h += 1
    require(not active and len(exits) == comb(len(word), 4))
    for S, target in exits.items():
        E, Q = set(S), list(target)
        for v in S:
            if v in Q:
                E.remove(v)
                Q.remove(v)
        require(E and not E.intersection(Q) and len(Q) <= len(E))
    return len(exits)


def selection_checks():
    # For d <= 4 exhaust every multiplicity pattern on d target labels
    # (including permutations), and every assignment to disjoint lists or H.
    tests = 0
    for d in range(2, 5):
        for r in range(1, d+1):
            for length in range(r+1):
                for target in product(range(d), repeat=length):
                    for owner in product(range(-2, r), repeat=d):
                        # -2 promoted, -1 uncommon for every source.
                        Q = [v for v in target if owner[v] != -2]
                        i = min(range(r), key=lambda j: sum(owner[v] == j for v in Q))
                        heavy = [v for v in Q if owner[v] == i]
                        require(len(heavy) <= 1)
                        if heavy:
                            Q.remove(heavy[0])
                        elif Q and len(set(Q)) == len(Q):
                            Q.pop()
                        require(all(owner[v] != i for v in Q))
                        require(r-1+len(set(Q)) <= 2*d-2)
                        tests += 1
    print("selection tests", tests)


if __name__ == "__main__":
    for n in (5, 6):
        k = 1 << n
        P = (1 << k)+1
        ps = DIVISORS[n]+[P//prod(DIVISORS[n])]
        for p in ps:
            certify(p)
        require(prod(ps) == P and len(set(ps)) == len(ps))
        for s in (1, 27):
            marks = sorted(word_at(s, [(p, 1) for p in ps], k)-{1})
            print(n, s, [quartic(y, s, k) for y in marks])
    selection_checks()
