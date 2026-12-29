"""Classify integer crossings with the line and the diagonal disk."""
from fractions import Fraction as Q
from itertools import accumulate, product
from math import isqrt

N = 5000
active = [d for d in range(1, N+1) if d % 12 in (3, 5, 9)]
assert len(active) == 1250
lower = sum((Q(1, d) for d in active), Q()) - Q(len(active), N)
assert Q(173, 100)**2 < 3
upper = 2*Q(22, 7)/Q(173, 100)*Q(51**2, N)
assert upper < Q(19, 10) < lower

raw, section = [0]*(N+1), [0]*(N+1)
for d in active:
    for j in range(d, N+1, d):
        raw[j] += 1
# 2*(x^2+xy+y^2) >= (3/2) max(x^2,y^2)
B = isqrt(2*N//3)
for x, y in product(range(-B, B+1), repeat=2):
    n = 2*(x*x+x*y+y*y)
    if 0 < n <= N:
        section[n] += 1
R = list(accumulate(raw))
S = list(accumulate(section))
assert all(t % 6 == 0 for t in S)
I = range(1, N+1)
a = max(n for n in I if R[n] <= n)
b = max(n for n in I if R[n] <= S[n])
assert a == R[a] == 80 and S[a] == 6*25
assert b == a*(S[a]//6) == 2000 and S[b] == R[b] == 3642
trunc = [R[n] - n//3 for n in range(N+1)]
assert max(n for n in I if trunc[n] == n) == 283
assert max(n for n in I if trunc[n] <= n) == 284
assert trunc[284:286] == [283, 287]
print("Omitting 3: last equality 283, last weak inequality 284.")
print("R(n) = n:", *(n for n in I if R[n] == n))
print("R(n) = diagonal:", *(n for n in I if R[n] == S[n]))
print("Last weak inequalities:", a, b)
print("n R(n) diagonal(n) sectors(n)")
for n in (a, a+1, b-1, b, b+1):
    print(n, R[n], S[n], S[n]//6)
print("Tail: diagonal(n) / n < 19/10 < R(n) / n for n >= 5000.")
