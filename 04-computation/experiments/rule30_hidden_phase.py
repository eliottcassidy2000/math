"""A finite-graph certificate for the hidden phase beside Rule 30 alternation."""
from collections import defaultdict

def check(ok):
    if not ok: raise AssertionError()

def step(x, driver, n):
    y = 0
    for j in range(n):
        left = driver if j == 0 else ((x >> (j-1)) & 1)
        center = (x >> j) & 1
        right = (x >> (j+1)) & 1
        y |= (left ^ (center | right)) << j
    return y

def advance(x, width, driver):
    ans = set()
    for ext in range(4):
        z = x | (ext << width)
        y = step(z, driver, width+1)
        w = step(y, 1-driver, width)
        check((y & 1) == (driver ^ bool(x & 3)))
        ans.add(w)
    return ans

def components(edges):
    reverse = defaultdict(list)
    for x, ys in edges.items():
        for y in ys:
            reverse[y].append(x)
    seen = set()
    order = []
    for x in edges:
        if x in seen: continue
        stack = [(x, False)]
        while stack:
            u, done = stack.pop()
            if done:
                order.append(u)
            elif u not in seen:
                seen.add(u)
                stack.append((u, True))
                stack.extend((v, False) for v in edges[u] if v not in seen)
    seen.clear()
    for x in reversed(order):
        if x in seen: continue
        comp = set()
        stack = [x]
        while stack:
            u = stack.pop()
            if u not in seen:
                seen.add(u)
                comp.add(u)
                stack.extend(reverse[u])
        yield comp

def discrepancy(pair):
    x, y = pair
    return bool(x & 3) != bool(y & 3)

def refine(parent, k, caches, totals, driver):
    check(k <= (20 if driver else 3))
    cache = caches[k]
    high = 1 << (k-1)
    V = {(x + i, y + j) for x, y in parent for i in (0, high) for j in (0, high)}
    for x, y in V:
        for z in (x, y):
            if z not in cache:
                cache[z] = advance(z, k, driver)
    E = {v: {(a,b) for a in cache[v[0]] for b in cache[v[1]] if (a,b) in V} for v in V}
    budget = {}

    # The condensation is traversed sinks first.
    for C in reversed(list(components(E))):
        cyclic = len(C) > 1 or any(u in E[u] for u in C)
        active = any(map(discrepancy, C))
        if active and cyclic:
            totals[k][0] += 1
            totals[k][1] += len(C)
            weight = refine(C, k+1, caches, totals, driver)
        else:
            weight = int(active)
        suffix = max((budget[v] for u in C for v in E[u] if v not in C), default=0)
        for u in C: budget[u] = suffix + weight
    return max(budget.values())

def physical(seed, driver, length):
    # A second implementation for hostile finite seeds. Bit 0 is site 1.
    row = seed
    first = second = 0
    for _ in range(length):
        first = (first << 1) | (row & 1)
        row = ((row << 1) | driver) ^ (row | (row >> 1))
        second = (second << 1) | (row & 1)
        row = ((row << 1) | (1-driver)) ^ (row | (row >> 1))
    return first, second


def main():
    check(physical(65527, 1, 8) == (170, 68))
    check(physical(65501, 1, 8) == (170, 17))
    check(physical(62, 0, 3) == (0, 5))
    check(physical(60, 0, 3) == (0, 2))
    for driver, last, expected in ((1, 20, 142), (0, 3, 3)):
        totals = defaultdict(lambda: [0, 0])
        bound = refine({(0, 0), (1, 1)}, 2, defaultdict(dict), totals, driver)
        print("driver, width, cyclic marked components, vertices")
        for k in range(2, last+1):
            print(driver, k, *totals[k])
        check(bound == expected)
        print("Bound", bound)


if __name__ == "__main__":
    main()
