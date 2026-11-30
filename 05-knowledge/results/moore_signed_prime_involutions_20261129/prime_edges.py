"""Exact prime-gated signed odd Collatz graphs. No external packages."""
from argparse import ArgumentParser
from collections import Counter
from itertools import permutations
from math import isqrt

C = (5, 7, 11, 13, 17, 19, 29)
LIMIT = 10_000_000


def check(value, expected, label):
    if value != expected:
        raise ValueError(f"{label}: {value!r} != {expected!r}")


def step(x, sign):
    value = 3*x + sign
    return value // (value & -value)


def sieve(limit):
    flags = bytearray(b'\x01') * (limit + 1)
    flags[:2] = bytes(2)
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((limit-p*p)//p + 1)
    return flags


def core_checks(prime):
    graph = {x: tuple(y for sign in (-1, 1)
                      if prime(y := step(x, sign))) for x in C + (43,)}
    check(graph, {5:(7,), 7:(5, 11), 11:(17,), 13:(19, 5),
                  17:(13,), 19:(7, 29), 29:(43, 11), 43:()}, "exact component and exit")
    cycles = Counter()
    for length in range(1, len(C)+1):
        for word in permutations(C, length):
            if word[0] == min(word) and all(word[(j+1) % length] in graph[x]
                                            for j, x in enumerate(word)):
                cycles[length] += 1
    check(cycles, Counter({2:1, 5:3}), "all simple cycles")

    def rooted_walk(x, remaining, path, counts):
        if not remaining:
            if x == path[0] and path[-2] != path[1]:
                counts.add(tuple(path[:-1]))
            return
        for y in graph[x]:
            if y in C and (len(path) < 2 or y != path[-2]):
                rooted_walk(y, remaining - 1, path+[y], counts)

    minus_edges = {(x, step(x, -1)) for x in C}
    pentagons = set()
    rooted_walk(11, 5, [11], pentagons)
    marked = Counter(sum(edge in minus_edges for edge in zip(w, w[1:] + w[:1]))
                     for w in pentagons)
    check(marked, Counter({1:2, 2:1}), "marked first-return code")
    for length in range(1, 16):
        words = set()
        for x in C:
            rooted_walk(x, length, [x], words)
        expected = 5 * 3**(length//5) if length % 5 == 0 else 0
        check(len(words), expected, "cyclically nonbacktracking trace at "+str(length))
        signed = sum((-1)**sum(edge in minus_edges for edge in zip(w, w[1:] + w[:1]))
                     for w in words)
        predicted = 5 * (-1)**(length//5) if length % 5 == 0 else 0
        check(signed, predicted, "character trace at "+str(length))


def check_farey_bound():
    m = LIMIT
    a, b, c, d = 1054, 665, 16295, 10281
    check(b*c-a*d, 1, "Farey determinant")
    check(b+d, 10946, "first possible denominator")
    check((2**a)*m**b < (3*m-1)**b, True, "lower endpoint")
    check((3*m+1)**d < (2**c)*m**d, True, "upper endpoint")
    middle = 2**(a+c)*m**(b+d)
    check((3*m-1)**(b+d) < middle < (3*m+1)**(b+d), True, "boundary mediant")


def run():
    flags = sieve(LIMIT)
    # Beyond the initial sieve, exact trial division makes the audit independent
    # of any bound on intermediate vertices. Most composites exit immediately.
    small = [p for p in range(2, isqrt(LIMIT)+1) if flags[p]]

    def prime(x):
        if x < len(flags):
            return bool(flags[x])
        root = isqrt(x)
        for p in small:
            if p > root:
                return True
            if x % p == 0:
                return False
        return all(x % d for d in range(small[-1]+2, root+1, 2))

    check([k for k in range(1, 11) if prime(4*k+1)], [1,3,4,7,9,10], "plus")
    check([k for k in range(1, 12) if prime(4*k-1)], [1,2,3,5,6,8,11], "minus")
    for k in range(1, 1001):
        for s in (-1,1):
            q = 4*k+s
            z = 3*k+s
            check(step(q,s), z//(z & -z), "contracting sign")
            check(step(q,-s), 6*k+s, "expanding sign")
            check(step(-q,-s), -step(q,s), "reflection of signed valuation")
    core_checks(prime)
    check_farey_bound()

    # Delete the explicitly checked recurrent component. A vertex of positive
    # rank has strictly lower ranked successors, so every remaining path stops.
    rank = {x:0 for x in C}
    active = set()
    def certify(root):
        stack = [(root, False)]
        while stack:
            x, done = stack.pop()
            if x in rank:
                continue
            children = [y for s in (-1, 1) if prime(y := step(x,s))]
            if done:
                rank[x] = 1 + max((rank[y] for y in children), default=0)
                active.remove(x)
            else:
                if x in active:
                    raise ValueError(f"unexpected directed cycle through {x}")
                active.add(x)
                stack.append((x, True))
                stack.extend((y, False) for y in children if y not in rank)

    nroots = 0
    for p in range(3, LIMIT+1, 2):
        if flags[p]:
            certify(p)
            nroots += 1
    check((nroots, len(rank), max(rank), max(rank.values())),
          (664578, 706315, 168588989, 26), "forward closure and exit ranks")
    print(f"{nroots} initial odd primes; {len(rank)} in their entire forward closure; "
          f"largest {max(rank)}; maximum outside rank {max(rank.values())}.")
    print("Only the specified seven-vertex recurrent component occurs in this closure.")
    print("Every closed prime-to-prime walk of length <=10945 is in that component.")


def independent():
    """A different prime oracle, exhaustive reachability, and sink peeling."""
    # This declared universe covers every child inspected in the replay. The
    # verifier rejects rather than discards an edge if a child lies outside it.
    ceiling = 2**28
    odd_prime = bytearray(b'\x01') * (ceiling//2)
    odd_prime[0] = 0
    for p in range(3, isqrt(ceiling)+1, 2):
        if odd_prime[p//2]:
            start = p*p//2
            odd_prime[start::p] = bytes((len(odd_prime)-1-start)//p+1)

    reached = [p for p in range(3, LIMIT+1, 2) if odd_prime[p//2]]
    seen = set(reached)
    for x in reached:
        for s in (-1, 1):
            y = 3*x + s
            while y % 2 == 0:
                y //= 2
            if y >= ceiling:
                raise ValueError("independent sieve would omit an edge")
            if odd_prime[y//2] and y not in seen:
                seen.add(y)
                reached.append(y)
    check((len(seen), max(seen)), (706315,168588989), "independent forward closure")
    remaining = seen.difference(C)
    rounds = 0
    while remaining:
        survivors = {x for x in remaining
                     if any(step(x, s) in remaining for s in (-1, 1))}
        if len(survivors) == len(remaining):
            raise ValueError("unexpected recurrent state after peeling")
        rounds += 1
        remaining = survivors
    check(rounds, 26, "all remaining vertices peeled")
    print("Independent odd-only sieve and 26 rounds of sink removal agree.")


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--independent', action='store_true', help='second finite replay (larger sieve)')
    args = parser.parse_args()
    run()
    if args.independent:
        independent()
