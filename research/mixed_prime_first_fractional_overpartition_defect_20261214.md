# The first fractional cycle-trade cost is 11H/2

The [one-retained-direction overpartition theorem](https://github.com/eliottcassidy2000/math/blob/9c38a4531f38e025335ef02cdaf79b1b3edd2518/research/mixed_prime_collision_overpartition_bijection_20261214.md) gives integral normalized costs. Two retained directions can break integrality. For any sheet bank containing 2 and 3 but not 5, the first fractional normalized degree is 11/2, with oriented count two. Through normalized degree 6 the integral counts still agree with overpartitions: 1,2,4,8,14,24,40.

## The first genuinely mixed footprint

Use a prime-free block b=1 and retain the 2- and 3-exponents as rows and columns. The normalized weights (divide actual site mass by P) are

    -1  -2   3
    -1   4  -3
     2  -2   0

and its negative. All other sheet directions alternate as usual. The rows and columns sum to zero, and the weights in the higher exponent lanes respect their prime divisibilities. The absolute weights sum to 18; the sitewise maximum of the two prefix budgets sums to 22. The normalized raw degree is 18/4=9/2, and its exact padding costs another 1. So this is a physical collision at 11/2, not just a balanced line projection.

## Finite exhaustion through degree six

Use the [bounded-core quotient and exact prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). For b=1 the exponents need only be 0..3 on the 2-axis and 0..2 on the 3-axis. Only one other prime-free block may occur (b=5 if 5 is absent). It contributes the ordinary cost-five unit discrepancy and cannot mix with any nonzero block at fractional cost below six. The mixed footprint itself still extends when 5 is present, with the 5-axis binary; the lower-bound exhaustion here does not cover that case.

For banks containing 2 and 3 but not 5, the finite replay below gives the complete census. A row with outgoing prefixes u,v has weights (u,v−u,−v) and 3-axis cost 2(|u|+|v|), which bounds both prefixes. The last row is determined by zero columns. The two-chain divisibilities at rows 2 and 3 are 2 and 4.
    
~~~python
from collections import Counter
from itertools import product
R = [(u, v-u, -v) for u in range(-12,13)
     for v in range(-12,13) if v%3==0 and abs(u)+abs(v)<=12]
C = Counter()
for A,B,D in product(R, repeat=3):
    if any(x%2 for x in D): continue
    E = tuple(-a-b-d for a,b,d in zip(A,B,D))
    if any(x%4 for x in E) or E[2]%3: continue
    cols = [0,0,0]
    cost = 0
    for row in (A,B,D,E):
        s=0
        for j,w in enumerate(row):
            cost += max(abs(s)+abs(s+w), abs(cols[j])+abs(cols[j]+w))
            s += w
            cols[j] += w
    if cost<=24: C[cost] += 1
total = C.copy()
for j,n in C.items():
    if j+20<=24: total[j+20] += 2*n
assert total == {0:1,4:2,8:4,12:8,16:14,20:24,22:2,24:40}
~~~

This shows the overpartition coincidence is exact through five for these banks but fails at the very next half-step. The obstruction uses two overlapping prefix directions, so replacing the sitewise maximum by two independent one-axis clocks would miss it.
