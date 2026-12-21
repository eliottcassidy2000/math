# The exact best repeated block policy for canonical Collatz fibers

The [two-shore composition proof](https://github.com/eliottcassidy2000/math/blob/3c06acb680750ebdf1bdc2e7985cacb3f36c0b43/research/riemann-collatz-inverse-minimum-density-root-limit.md) proves that the canonical inverse-fiber density has a root limit. There is a better choice of block than selecting the least start and breaking ties by affine carry: select the least exponent budget **with a one-digit credit for leaving on shore 2**. This is the exact optimum among all policies that choose each length-b inverse block from the current residue modulo 3^(b+1). It gives a constructive lower bound for the unrestricted root limit, not its exact value.

For any such policy, let T have entries summing 2^(-A) over endpoint residues, indexed by endpoint shore and the chosen start shore. This is the table used in the composition proof, so physical concatenation multiplies the tables. Put v=(1,2)^T. At endpoint residue r, choose a valid word maximizing 2^(-A)*v_t, with t the chosen start shore. The two-shore halving bijection gives a factor two between these optimized sums on the two shores. Thus the maximizing table satisfies T*v=lambda_b*v, where lambda_b is its first-row optimized sum. For **any** other policy B at the same depth, B*v≤lambda_b*v entrywise, just by comparing the choices at each residue. Even a product of different depth-b policies has growth at most lambda_b^k by positivity. Repeating the maximizing policy attains that rate. This proves exact policy optimality, not just an example with a larger eigenvalue.

Define the integer cost F_b(r)=min over valid words of A−1[t=2]. The same dynamic program as the [unweighted census](https://github.com/eliottcassidy2000/math/blob/ade8323a60b44f45fe78ef0b7009ff0a0c658abd/research/hadamard-collatz-fixed-depth-canonical-fiber-density.md) works with F_0(1)=0, F_0(2)=−1. Greedy gives an unweighted cost ≤4b. Any word with A>4b has adjusted cost ≥4b and can tie but cannot improve the baseline. Therefore that same ceiling suffices for finding the optimum. At every terminal residue r on shore 1, add 2^(-F_b(r)) to lambda_b.

Exact values:

| block depth b | lambda_b | root lower bound |
|---:|---:|---:|
| 1 | 13/16 | 0.8125 |
| 8 | 174623/524288 | 0.87159843 |
| 10 | 9296811/33554432 | 0.87954570 |
| 12 | 125218427/536870912 | 0.88576095 |
| 13 | 461223033/2147483648 | 0.88841101 |
| 14 | 1702395515/8589934592 | 0.89082164 |

The bonus is not a physically free halving. It is the exact weight of the preserved intermediate ternary address for continuation. The proof leaves unrestricted long-depth optimization open: the block policy may not inspect more ternary digits than its declared block permits.

Replay (Python integers):

```python
from fractions import Fraction
prev = [None,0,-1]
for b in range(1,15):
    M = 3**(b+1)
    powers = [pow(2,a,M) for a in range(4*b+1)]
    curr = [None]*M
    hist = [0]*(4*b+2)
    for r in range(1,M):
        if r%3 == 0:
            continue
        best = 4*b
        for a in range(1,3*b+2):
            if a+b-2 >= best:
                break
            u = r*powers[a] % M
            if u%3 == 1:
                child = prev[(u-1)//3]
                if child is not None:
                    best = min(best,a+child)
        curr[r] = best
        if r%3 == 1:
            hist[best+1] += 1
    lam = Fraction(sum(c * 2**(4*b-i+1) for i,c in enumerate(hist) if c),
                   2**(4*b))
    if b in (1,8,10,12,13,14):
        print(b,lam)
    prev = curr
```
