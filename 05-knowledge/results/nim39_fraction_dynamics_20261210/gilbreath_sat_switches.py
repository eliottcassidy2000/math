"""Literal switch compiler and the small-cap algorithm. Python 3.10+, no packages."""
from itertools import product
from random import Random

# Positive integers are constant drivers. -m consumes the next variable.
PIN = (2, 1, 2, 1)
GUARD = (-2, 3, 1)
EDGE6 = (5, 6, -4, 5, 1, 6, 2, -4, 2, 3, 4)
POS8 = (5, -7, 2, 6, 1, 8, -7, -5, 3, 3, 4)
# Lexicographic forbidden pair 00, 01, 10, 11.
PAIR8 = (
    (5, -7, 2, -7, 2, 6, 4, 3),
    (5, -7, 2, 6, -7, 2, 4, 2, 3, 4),
    (3, 5, -7, 8, -7, 5, 3, 4),
    (3, 5, -7, 5, 6, -7, 2, 4, 2, 3, 4),
)
# Positive literals before negative literals. Entry j has j negative literals.
TRIPLE9 = (
    POS8,
    (5, -7, 2, 6, 9, -7, 5, 9, 1, -2, 3, 4),
    (5, 6, -4, 6, -8, 9, 7, 2, 9, 1, -2, 3, 4),
    (5, 6, -4, 5, 7, -8, 9, 7, 2, 9, 1, -2, 3, 4),
)
IMP9 = (3, 5, -7, 5, 9, 1, -2, 3, 4)  # forbidden 01


def bind(word, *variables):
    it = iter(variables)
    out = [d if d > 0 else (-d, next(it)) for d in word]
    assert next(it, None) is None
    return out


def compile_cnf(clauses, cap=8, guards=True):
    """Nonzero signed integers, three positions per clause, all variables used."""
    assert cap in (8, 9)
    wire = {}
    words = []
    index = 0
    for clause in clauses:
        assert len(clause) == 3 and 0 not in clause
        ids = []
        for l in sorted(clause, key=lambda x: x < 0):
            ids.append(index)
            wire.setdefault(abs(l), []).append((index, int(l < 0)))
            index += 1
        op = POS8 if cap == 8 else TRIPLE9[sum(x < 0 for x in clause)]
        words += bind(op, *ids)
    for copies in wire.values():
        for (a, s), (b, t) in zip(copies, copies[1:]+copies[:1]):
            if cap == 8:
                words += bind(PAIR8[2*(1-s)+t], a, b)
            else:
                words += bind(IMP9, b, a)
    tape = list(PIN)
    if cap == 8 and guards:
        for i in range(index):
            tape += bind(GUARD, i)
    return tape+words, index


def physical(tape, z, h=1, omit=0, ceiling=None):
    """Return all heights and drivers, or None for an illegal tape."""
    label = 7
    drivers, heights = [], [h]
    if label % 3 == omit:
        return None
    for op in tape:
        if isinstance(op, tuple):
            m, i = op
            a = z[i]
            if abs(a) > 2:
                return None
            steps = (m, m-1+a, m+1-a, m)
        else:
            steps = (op,)
        for d in steps:
            label += 2*d
            if d <= 0 or label % 3 == omit or ceiling and d > ceiling:
                return None
            h = abs(h-d)
            drivers.append(d)
            heights.append(h)
    return heights, drivers, label % 3


def switch(x, m, b):
    for d in (m, m-1+2*b, m+1-2*b, m):
        x = abs(x-d)
    return x


def solve_binary(n, bad):
    """2-CNF model and the variable masks of all unfixed SCC pairs."""
    reach = [1 << k for k in range(2*n)]
    for a, b in bad:  # a and b may not both hold, a=b forbids a
        reach[a] |= 1 << (b ^ 1)
        reach[b] |= 1 << (a ^ 1)
    for k in range(2*n):
        for i in range(2*n):
            if reach[i] >> k & 1:
                reach[i] |= reach[k]
    groups, model = {}, 0
    for i in range(n):
        a, b = 2*i, 2*i+1
        no0 = (reach[a] >> b) & 1
        no1 = (reach[b] >> a) & 1
        if no0 and no1:
            return None
        if not no0 and not no1:
            key = min(reach[a], reach[b])
            groups[key] = groups.get(key, 0) | (1 << i)
        if model >> a & 3 == 0:
            model |= reach[b if no0 else a]
    x = sum(((model >> (2*i+1)) & 1) << i for i in range(n))
    assert all(not ((model >> a & 1) and (model >> b & 1)) for a, b in bad)
    return x, list(groups.values())


def quadratic_possible(n, bad, value):
    trial = solve_binary(n, bad)
    if trial is None:
        return False
    x, groups = trial
    if value(x):
        return True
    for g in groups:
        toggled = [(a ^ (g >> (a//2) & 1), b ^ (g >> (b//2) & 1)) for a, b in bad]
        family = solve_binary(n, bad+toggled)
        if family is None:
            continue
        y, mutable = family
        if value(y) != value(y ^ g):
            return True
        for h in mutable:
            if value(y ^ h) != value(y ^ h ^ g):
                return True
    return False


def quadratic_count(n, bad, value):
    """Under unary restrictions only. Use a quadratic character sum."""
    assert all(a == b for a, b in bad)
    trial = solve_binary(n, bad)
    if trial is None:
        return 0
    x, free = trial
    size = 1 << len(free)
    factor = 1
    while True:
        c = value(x)
        u = [value(x ^ a) ^ c for a in free]
        def cross(i, j):
            return value(x ^ free[i] ^ free[j]) ^ c ^ u[i] ^ u[j]
        pivot = next(((i, j) for i in range(len(free)) for j in range(i) if cross(i, j)), None)
        if pivot is None:
            bias = 0 if any(u) else (-1)**c * factor * (1 << len(free))
            return (size-bias)//2
        i, j = pivot
        # Sum over s,t in st+sL+tM+C. Restriction s=M,t=L gives C+LM.
        directions = [free[k] ^ (cross(j, k)*free[i]) ^ (cross(i, k)*free[j])
                      for k in range(len(free)) if k not in pivot]
        x ^= (u[j]*free[i]) ^ (u[i]*free[j])
        free = directions
        factor *= 2


def binary_chain(tape, cap):
    """Each layer is indexed by its one or two distinct switch variables."""
    assert cap <= 7
    last, outputs, parity, stays = None, {0: (1, 1)}, 1, []
    for op in list(tape)+[None]:
        if isinstance(op, int):
            assert 1 <= op <= cap
            stays.append(op)
            parity ^= op & 1
            continue
        if op is not None:
            m, var = op
            assert 2 <= m < cap and m % 3
            new = {}
            for b in (0, 1):
                image = sorted({switch(x, m, b) for x in range(parity, cap+1, 2)})
                assert len(image) <= 2
                new[b] = (image[0], image[-1])
        else:
            var, new = None, {0: (0, 1)}
        scope = sorted({last, var}-{None})
        table = {}
        for vals in product((0, 1), repeat=len(scope)):
            setting = dict(zip(scope, vals))
            a, b = setting.get(last, 0), setting.get(var, 0)
            pair = []
            for x in outputs[a]:
                for d in stays:
                    x = abs(x-d)
                y = int(x == 1) if op is None else switch(x, m, b)
                pair.append(new[b].index(y))
            table[vals] = tuple(pair)
        yield scope, table
        last, outputs, stays = var, new, []


def unary(i, bit):
    a = 2*i+bit
    return (a, a)


def solve(tape, n, cap, count=False):
    """Free bits or tied copies, with the legal wheel phase already checked."""
    assert cap <= (5 if count else 7)
    suffix_bad, suffix_terms = [], []
    total = 0
    for scope, table in reversed(list(binary_chain(tape, cap))):
        active = set()
        for vals, (a, b) in table.items():
            if a != b:
                active.add(vals)
                continue
            bad = suffix_bad+[unary(i, 1-z) for i, z in zip(scope, vals)]
            def value(x):
                q = a
                for ids, lookup in suffix_terms:
                    q ^= lookup[tuple((x >> i) & 1 for i in ids)][0]
                return q
            if count:
                total += quadratic_count(n, bad, value)
            elif quadratic_possible(n, bad, value):
                return True
        if not active:
            break
        if count:
            projections = [{v[k] for v in active} for k in range(len(scope))]
            assert set(product(*projections)) == active
            for i, allowed in zip(scope, projections):
                suffix_bad.extend(unary(i, z) for z in {0, 1}-allowed)
        else:
            for vals in table.keys()-active:
                lits = [2*i+z for i, z in zip(scope, vals)]
                suffix_bad.append((lits[0], lits[-1]))
        suffix_terms.append((scope, table))
    return total if count else False


def local_tests():
    blocks = [(EDGE6, 6, 2, 0), (POS8, 8, 3, 0), (IMP9, 9, 2, 1)]
    blocks += [(op, 8, 2, j) for j, op in enumerate(PAIR8)]
    blocks += [(op, 9, 3, 2**j-1) for j, op in enumerate(TRIPLE9)]
    for op, cap, k, forbidden in blocks:
        tape = bind(op, *range(k))
        erased = None
        for b in product((0, 1), repeat=k):
            val = sum(z << (k-1-i) for i, z in enumerate(b))
            for h in (1, 3):
                H, D, phase = physical(tape, [2*z for z in b], h)
                assert phase == 1 and max(H+D) <= cap
                assert H[-1] == (1 if h == 1 and val != forbidden else 3)
                key = (sorted(D), [d % 2 for d in D], [abs(x-y) for x,y in zip(D,D[1:])])
                if erased is not None:
                    assert key == erased
                erased = key
    for z, o in product(range(-2, 3), range(3)):
        for op, cap in [(GUARD, None), (IMP9, None), (PAIR8[0], 8)]:
            tape = list(PIN)+bind(op, *([0]*sum(x < 0 for x in op)))
            test = physical(tape, [z], omit=o, ceiling=cap)
            assert bool(test) == (o == 0 and z in (0, 2))
            if test and op == GUARD:
                assert test[0][-1] == test[-1] == 1
    print("local truth tables", len(blocks), "and 45 guard cases")


def compiler_tests():
    pool = [tuple((2*b-1)*(i+1) for i,b in enumerate(signs))
            for signs in product((0, 1), repeat=3)]
    trials = 0
    for size in (1, 2):
        for C in product(pool, repeat=size):
            for cap, guards in ((8, True), (8, False), (9, False)):
                tape, n = compile_cnf(C, cap, guards)
                hits = 0
                for word in product((0, 2), repeat=n):
                    H, D, p = physical(tape, word)
                    assert max(H+D) <= cap and p == 1 and H[-1] in (1, 3)
                    hits += H[-1] == 1
                    trials += 1
                solutions = sum(all(any(x[abs(l)-1] == (l > 0) for l in clause) for clause in C)
                                for x in product((0, 1), repeat=3))
                assert hits == solutions
    print("compiled assignments", trials)


def small_cap_tests():
    rng = Random(39)
    trials = 0
    for cap in range(3, 8):
        for _ in range(300):
            n = rng.randrange(1, 8)
            tape = []
            p = 1
            for _ in range(rng.randrange(1, 40)):
                stays = [d for d in range(1, cap+1) if (p-d) % 3]
                choices = [(m, rng.randrange(n)) for m in range(2, cap) if (p+m) % 3 == 0]
                op = rng.choice(stays+choices*4)
                tape.append(op)
                p = (3-p) if isinstance(op, tuple) else (p-op) % 3
            expected = sum(physical(tape, z)[0][-1] == 1 for z in product((0, 2), repeat=n))
            assert solve(tape, n, cap) == bool(expected)
            if cap <= 5:
                assert solve(tape, n, cap, True) == expected
            trials += 1
    print("seeded small-cap words checked against all assignments", trials)


def quadratic_tests():
    rng = Random(61)
    for i in range(1000):
        n = rng.randrange(1, 9)
        bad = []
        for _ in range(rng.randrange(n+1)):
            a = rng.randrange(2*n)
            bad.append((a, a if i % 2 else rng.randrange(2*n)))
        terms = [rng.randrange(2**n) for _ in range(n)]
        constant = rng.randrange(2)

        def q(x):
            return constant ^ (sum((x & mask).bit_count() for j, mask in enumerate(terms)
                                   if x >> j & 1) & 1)

        def allowed(x):
            return all((x >> (a//2)) & 1 != a % 2 or (x >> (b//2)) & 1 != b % 2
                       for a, b in bad)

        expected = sum(q(x) for x in range(2**n) if allowed(x))
        assert quadratic_possible(n, bad, q) == bool(expected)
        if i % 2:
            assert quadratic_count(n, bad, q) == expected
    print("quadratic tests", 1000)


if __name__ == "__main__":
    local_tests()
    compiler_tests()
    small_cap_tests()
    quadratic_tests()
