"""Check the ternary return system, Fricke directions, and actual root signs."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations, product
from math import isqrt, prod
import subprocess

RETURNS = ((11, 17, 13, 5, 7), (11, 17, 13, 19, 7), (11, 17, 13, 19, 29))
STATES = ((1, 1), (0, 1), (1, 0))


def require(ok, what):
    if not ok:
        raise ValueError(what)


def symbol(a, p):
    r = pow(a % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def mask(word):
    counts = Counter(p for letter in word for p in RETURNS[letter])
    return prod(p for p, count in counts.items() if count % 2)


def cusps(d):
    v = 0
    while d % 19 == 0:
        d //= 19
        v += 1
    # Restore the original 3-symbol: 19 = 1 modulo 3.
    return (int(symbol(d, 3) < 0), int(symbol(d, 19) < 0), v % 2)


def root_ratio(d):
    # For the chosen semistable curve both bad places are nonsplit.
    return (-1)**sum(symbol(d, p) < 0 for p in (3, 19))


def mobius(n):
    sign = 1
    p = 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            sign *= -1
            if n % p == 0:
                return 0
        p += 1
    return -sign if n > 1 else sign


def cycle_counts():
    for letter, route in enumerate(RETURNS):
        total_halvings = 0
        branch_sign = 1
        for u, v in zip(route, route[1:] + route[:1]):
            steps = [(e, (3*u+e) // v) for e in (-1, 1) if (3*u+e) % v == 0]
            steps = [(e, power) for e, power in steps if power & (power-1) == 0]
            require(len(steps) == 1, (u, v))
            e, power = steps[0]
            total_halvings += power.bit_length() - 1
            branch_sign *= e
        a, b, ramified = cusps(prod(route))
        require((a, b) == STATES[letter] and ramified == a ^ b, "return state")
        require(total_halvings == 8 and branch_sign == (-1)**a, "branch sign and cusp")
    for m in range(1, 9):
        endpoints = Counter()
        primitive_neg = 0
        for word in product(range(3), repeat=m):
            d = mask(word)
            a, b, v = cusps(d)
            require(a ^ b == v, "ramification parity")
            t = m % 2
            reconstructed = (t ^ a ^ b, t ^ a, t ^ b)
            require(reconstructed == tuple(word.count(i) % 2 for i in range(3)),
                    "length parity recovers all three letter parities")
            face = tuple(int(d % p == 0) for p in (3, 5, 7))
            require(face == (0, reconstructed[0], b), "level-105 prime divisibility face")
            neg = root_ratio(d) == -1
            require(neg == ((a, b) == (1, 0)), "actual root class")
            endpoints[a, b] += 1
            if neg and all(word < word[i:] + word[:i] for i in range(1, m)):
                primitive_neg += 1
        for a, b in product(range(2), repeat=2):
            numerator = 3**m + (3 if a == b == 0 else -1)*(-1)**m
            require(4*endpoints[a, b] == numerator, "literal based words")
        moebius_count = sum(mobius(h)*(3**(m//h) - (-1)**(m//h))
                            for h in range(1, m+1, 2) if m % h == 0)
        require(4*m*primitive_neg == moebius_count, "primitive necklaces")
    ds = sorted(mask(word) for k in range(4) for word in combinations(range(3), k))
    require(len(set(ds)) == 8, "distinct twist parameters")
    require(mask((0, 1)) == 95 and mask((2,)) == 1339481, "same cusp across lengths")
    require({d for d in ds if d % 19} == {1, 85085, 203, 5*11*13*17*29},
            "positive unramified twists")
    print("Three first returns; all eight twist parameters; individual necklaces through eight returns.")
    return ds


def raw_cover():
    core = sorted({p for route in RETURNS for p in route})
    sites = [(p, g) for p in core for g in range(4)]
    graph = [[] for site in sites]
    for i, (p, g) in enumerate(sites):
        a, b, _ = cusps(p)
        for sign in (-1, 1):
            value = 3*p + sign
            q = value // (value & -value)
            if q in core:
                graph[i].append(sites.index((q, g ^ (2*a + b))))
    require(not any(i in graph[j] for i, row in enumerate(graph) for j in row),
            "lift has no pair of opposite directed arcs")
    # Traces of literal adjacency powers determine det(I-uA) by Newton's identities.
    n = len(sites)
    paths = [[int(i == j) for j in range(n)] for i in range(n)]
    traces = []
    coeff = [1]
    for k in range(1, n+1):
        paths = [[sum(paths[j][end] for j in graph[i]) for end in range(n)] for i in range(n)]
        traces.append(sum(paths[i][i] for i in range(n)))
        total = -sum(coeff[k-j]*traces[j-1] for j in range(1, k+1))
        require(total % k == 0, "Newton divisibility")
        coeff.append(total // k)
    expected = [1]
    for two, five in ((-1,-3), (-1,1), (1,1), (1,1)):
        new = [0]*(len(expected)+7)
        for j, c in enumerate(expected):
            for shift, d in ((0,1), (2,two), (5,five), (7,1)):
                new[j+shift] += c*d
        expected = new
    require(coeff == expected and traces[3] == 8, "raw lift determinant and two four-cycles")
    print("All 28 coefficients after the constant term checked for the lift before reduction.")


def reflected_tournament(a, b):
    # Fixed path 0 -> 1 -> 2 -> 3, fixed closing arc 3 -> 0.
    edges = {(0, 1), (1, 2), (2, 3), (3, 0)}
    edges.add((2, 0) if a else (0, 2))
    edges.add((3, 1) if b else (1, 3))
    return edges


def fricke_and_tiling():
    for a, b in product(range(2), repeat=2):
        edges = reflected_tournament(a, b)
        rotated = {((x+1) % 4, (y+1) % 4) for x, y in edges}
        require(rotated == reflected_tournament(1-b, a), "four-tile orbit")
        paths = [s for s in permutations(range(4)) if all(e in edges for e in zip(s, s[1:]))]
        require(len(paths) == 5, "Hamiltonian counts on the cusp square")
    for p in range(5, 500):
        if p == 19 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        s = symbol(-1, p)
        a, b = int(symbol(p, 3) < 0), int(symbol(p, 19) < 0)
        tau = (-1)**(a+b)
        require(tau == symbol(57, p), "quadratic reciprocity")
        # Neither 0 nor infinity can be a fixed direction.
        for sign in (-1, 1):
            fixed = sum((57*z*z-sign) % p == 0 for z in range(1, p))
            require(fixed == 1 + symbol(sign*57, p), "projective fixed lines")
        edges = reflected_tournament(a, b)
        mirror = {(3-y, 3-x) for x, y in edges}
        require(mirror == reflected_tournament(b, a), "framed converse")
        require((edges == mirror) == (tau == 1), "positive twist tiling")
        delta = int(s < 0)
        require((edges == reflected_tournament(b ^ delta, a ^ delta)) == (s*tau == 1),
                "signed prime twist tiling")
    print("Literal tournament reflections and projective fixed directions through prime 499.")


def pari_controls(ds):
    # elltwist takes the fundamental discriminant. Negative p* is checked too.
    params = set(ds)
    for p in (5, 7, 11, 13, 17, 23, 29, 31, 37, 41, 43):
        params.update((p, symbol(-1, p)*p))
    params = sorted(params)
    code = ["E=ellinit([0,-1,1,-2,2]);"]
    for d in params:
        disc = d if d % 4 == 1 else 4*d
        curve = "E" if d == 1 else f"elltwist(E,{disc})"
        code.append(f"print(ellrootno(E)*ellrootno({curve}));")
    result = subprocess.run(["gp", "-q", "-f"], input="\n".join(code)+"\n",
                            capture_output=True, text=True, check=True)
    require(not result.stderr.strip(), result.stderr)
    actual = list(map(int, result.stdout.splitlines()))
    expected = [root_ratio(d) if d > 0 else symbol(-57, -d) for d in params]
    require(actual == expected, (params, actual, expected))
    print(f"PARI verified the root-sign ratios of all {len(params)} selected parameters.")

    # Same prime rails, same branching test, distinct central values and rational ranks.
    code = ["E=ellinit([0,-1,1,-2,2]);[M,x]=msfromell(E,1);"]
    branches = [(109, (41, 163)), (1021, (383, 1531))]
    for p, (plus, minus) in branches:
        require(p % 912 == 109 and (3*p + 1, 3*p - 1) == (8*plus, 2*minus),
                "same residue and halving exponents")
        for target in (p, plus, minus):
            require(all(target % k for k in range(2, isqrt(target)+1)), "prime output")
        code.append(f"T=elltwist(E,{p});r=ellrank(T);"
                    f"v=sum(a=1,{p}-1,kronecker(a,{p})*mseval(M,x,[oo,a/{p}]));"
                    'print(ellrootno(T)," ",r[1]," ",r[2]," ",v);')
    check = subprocess.run(["gp", "-q", "-f"], input=chr(10).join(code)+chr(10),
                           capture_output=True, text=True, check=True)
    require(not check.stderr.strip(), check.stderr)
    require(check.stdout.splitlines() == ["1 2 2 0", "1 0 0 4"],
            ("descent and plus modular symbols", check.stdout))
    print("Twists 109 and 1021: same local square, rational ranks 2 and 0, central symbols 0 and 4.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pari", action="store_true")
    args = parser.parse_args()
    ds = cycle_counts()
    raw_cover()
    fricke_and_tiling()
    if args.pari:
        pari_controls(ds)
