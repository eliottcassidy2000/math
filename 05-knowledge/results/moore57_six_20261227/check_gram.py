"""Check the quadratic inequalities for all surviving nine-pair choices."""
from itertools import product
from pathlib import Path
from check_six import banks, X, pi, U, rows


def rotate(m):
    return tuple(sorted(tuple(sorted(X.index(pi[X[i]]) for i in p)) for p in m))


assert [banks.index(rotate(m)) for m in banks] == [3, 7, 2, 6, 1, 5, 0, 4]
Q = [U(z) for z in rows]
pairs = banks[0]
V = [[(x-y) % 7 for x, y in zip(Q[i], Q[j])] for i, j in pairs]
pool = {}
for w in product((-1, 0, 1), repeat=9):
    q = tuple(sum(x*y for x, y in zip(w, c)) % 7 for c in zip(*V))
    pool.setdefault(q, []).append(w)
weights = [list(map(int, s.split())) for s in
           Path(__file__).with_name("gram.txt").read_text().splitlines()]
assert len(weights[0]) == 53 and len(weights) == 65
assert all(len(x) == 9 for x in weights[1:])
A, B, C, D, F = weights[0], weights[1:54], weights[54:63], weights[63], weights[64]
tested = 0
for t, q in enumerate(Q):
    for w in pool[q]:
        if any((i == t and w[k] < 0) or (j == t and w[k] > 0)
               for k, (i, j) in enumerate(pairs)):
            continue
        zero = [0]*9
        choices = [zero]
        for k, (i, j) in enumerate(pairs):
            if t in (i, j):
                d = zero.copy()
                d[k] = -1 if t == i else 1
                choices.append(d)
        for d in choices:
            v = A[t] + sum(b*x for b, x in zip(B[t], w))
            v += sum(D[k]*abs(d[k]) for k in range(9))
            v += sum(C[k][l]*(w[k]+d[k])*w[l] for k in range(9) for l in range(9))
            assert v <= 0
            tested += 1
for k, (i, j) in enumerate(pairs):
    for r in range(5):
        m = 7*r
        lhs = 56*F[k] + m*(B[j][k]-B[i][k]) - 2*m*(56-m)*C[k][k] - 2*m*D[k]
        assert lhs <= 56*10000*r
assert sum(A) + sum(F) == 271205
print(tested, "local signed choices and 45 switch-size inequalities verified")
print("sum of coset counts at least 271205/10000, hence 28")
print("changed quadruple locations at least", 14*28)
