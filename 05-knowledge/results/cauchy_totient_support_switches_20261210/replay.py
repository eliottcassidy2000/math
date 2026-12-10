"""Replay Cauchy's Carmichael checkpoint. Python 3 standard library only."""
from collections import Counter
from functools import cache
from itertools import product
from math import isqrt, prod

def prime(n):
    return n > 1 and all(n % k for k in range(2, isqrt(n) + 1))

def factor(n):
    ans = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            ans[p] = ans.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        ans[n] = 1
    return ans

def phi(n):
    for p in factor(n):
        n = n // p * (p - 1)
    return n

def divisors(n):
    return sorted(prod(p**e for p, e in zip(factor(n), E))
                  for E in product(*(range(e + 1) for e in factor(n).values())))

@cache
def inverse(m, cap):
    """Choose the entire power of the largest remaining prime."""
    out = {1} if m == 1 else set()
    for d in divisors(m):
        p = d + 1
        if p >= cap or not prime(p):
            continue
        v = d
        power = p
        while m % v == 0:
            out.update(power * x for x in inverse(m // v, p))
            v *= p
            power *= p
    return out

def spectrum(m):
    """Factor the odd-valuation constraint graph, then convolve its spectra."""
    b = factor(m)
    t = b.pop(2, 0)
    cols = {d + 1: factor(d) for d in divisors(m) if d % 2 == 0 and prime(d + 1)}
    row = {q: {p for p, col in cols.items() if p == q or q in col} for q in b}
    if any(not S for S in row.values()):
        return Counter()
    unused = set(cols)
    result = Counter({0: 1})
    while unused:
        box = {min(unused)}
        while True:
            nxt = box | set().union(*(S for S in row.values() if S & box))
            if nxt == box:
                break
            box = nxt
        unused -= box
        local = Counter()
        for bits in product((0, 1), repeat=len(box)):
            chosen = {p for p, a in zip(sorted(box), bits) if a}
            w = sum(cols[p][2] for p in chosen)
            if w > t:
                continue
            for q, S in row.items():
                if not S & box:
                    continue
                v = sum(cols[p].get(q, 0) for p in chosen)
                if v > b[q] or (q not in chosen and v != b[q]):
                    break
            else:
                local[w] += 1
        new = Counter()
        for w, a in result.items():
            for z, c in local.items():
                if w + z <= t:
                    new[w + z] += a * c
        result = new
    return result

for m in range(1, 481):
    t = factor(m).get(2, 0)
    F = spectrum(m)
    lhs = sum(c for w,c in F.items() if w < t) + 2 * F[t]
    rhs = inverse(m, m + 2)
    assert lhs == len(rhs) and all(phi(n) == m for n in rhs), (m, F, rhs)
print("Exact component count matches independent inverse enumeration for every 1 <= m <= 480.")

def phi_on(n, primes):
    v, answer = n, n
    for p in primes:
        if v % p == 0:
            answer = answer // p * (p-1)
            while v % p == 0:
                v //= p
    assert v == 1
    return answer

Q = [1013, 1033, 1031, 1051, 1103, 1123, 1091, 1129, 1061, 1039, 1049]
P = [2*Q[0]+1] + [2*q*r+1 for q,r in zip(Q,Q[1:])] + [2*Q[-1]+1]
assert len(set(Q+P)) == 23 and all(map(prime,Q+P))
V = [factor(p - 1) for p in P]
t0 = sum(factor(q-1).get(2, 0) for q in Q)
B = prod(q * ((q-1) >> factor(q-1).get(2, 0)) for q in Q)
t = t0 + (len(P)+1)//2
A = 2**t * B
weights = Counter()
lifts = set()
for mask in range(1<<len(P)):
    chosen = [i for i in range(len(P)) if mask >> i & 1]
    budgets = [sum(V[i].get(q, 0) for i in chosen) for q in Q]
    assert (not any(x > 1 for x in budgets)) == (not (mask & (mask << 1)))
    if any(x > 1 for x in budgets):
        continue
    w = len(chosen)
    weights[w] += 1
    odd = prod(q**(2-b) for q,b in zip(Q,budgets))*prod(P[i] for i in chosen)
    s = t - t0 - w
    for n in ((odd,2*odd) if s == 0 else (2**(s+1)*odd,)):
        assert n not in lifts and phi_on(n, [2] + Q + P)==A
        lifts.add(n)
assert len(lifts)==384
assert sum(v*2**w for w,v in weights.items()) == 5461
print(f"P12: t0={t0}, a={A}, weights={dict(sorted(weights.items()))}, 384 lifts, I(P12;2)=5461.")
