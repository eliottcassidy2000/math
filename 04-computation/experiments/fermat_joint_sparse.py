"""Full cyclic weights, joint minima and all partitions of chosen shortest pairs."""
from collections import deque


def check(value):
    if not value:
        raise ArithmeticError("failed joint weight control")


def shortest(k, p):
    words = [None] * p
    words[0] = ()
    steps = [sign << j for j in range(k) for sign in (-1, 1)]
    queue = deque([0])
    while queue:
        x = queue.popleft()
        for d in steps:
            y = (x + d) % p
            if words[y] is None:
                words[y] = words[x] + (d,)
                queue.append(y)
    # Independent rotation formula for every residue.
    for x, word in enumerate(words):
        check(sum(word) % p == x)
        check(len(word) == sum(p < 3 * ((x << j) % p) < 2*p
                              for j in range(k)))
    return words


def partitions(s):
    if s == 0:
        yield ()
        return
    bit = 1 << (s - 1)
    for part in partitions(s - 1):
        yield part + (bit,)
        for i, block in enumerate(part):
            yield part[:i] + (block | bit,) + part[i+1:]


def audit(words, p, a):
    s, r = min((len(words[x]) + len(words[a*x % p]), x)
               for x in range(1, p))
    terms = ([(v, 0) for v in words[a*r % p]] +
             [(0, v) for v in words[r]])
    c = a*a % p
    xy = [(sum(v for i, (v, _) in enumerate(terms) if mask >> i & 1) % p,
           sum(w for i, (_, w) in enumerate(terms) if mask >> i & 1) % p)
          for mask in range(1 << s)]
    check(xy[-1] == (a*r % p, r))
    check(all((x*x - c*y*y) % p for x, y in xy[1:-1]))
    # Two copies have an isotropic proper subword, namely the first copy.
    x, y = map(sum, zip(*(terms + terms)[:s]))
    check((x*x - c*y*y) % p == 0 and y % p)
    bad = count = 0
    for part in partitions(s):
        if len(part) == 1:
            continue
        count += 1
        slopes = {}
        for block in part:
            x, y = xy[block]
            t = x*pow(y, -1, p) % p if y else None
            slopes.setdefault(t, []).append(block)
        kept = []
        while slopes:
            t, group = slopes.popitem()
            other = 0 if t is None else None if t == 0 else c*pow(t, -1, p) % p
            opposite = slopes.pop(other, [])
            bad += len(group) * len(opposite)
            kept.extend(max(group, opposite, key=len))
        check(len(kept)*2 >= len(part))
        for i, u in enumerate(kept):
            x, y = xy[u]
            for v in kept[:i]:
                z, t = xy[v]
                check((x*z - c*y*t) % p)
    return s, count, bad


def main():
    for n in (3, 4):
        k = 1 << n
        p = (1 << k) + 1
        words = shortest(k, p)
        y = pow(3, (p-1)//(8*k), p)
        cases = [audit(words, p, pow(y, i, p)) for i in (1, 2, 4)]
        check([s for s, _, _ in cases[1:]] == [3, 2])
        extras = [audit(words, p, y*a*pow(b, -1, p) % p)
                  for a, b in [(3, 1), (1, 3), (5, 7)]]
        check(audit(words, p, 2*pow(y, -1, p) % p)[0] == cases[0][0])
        print(n, "(minimum, partitions, forbidden pairs)", cases, extras)


if __name__ == "__main__":
    main()
