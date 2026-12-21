# Seven-switch Gilbreath trade: 279 shared large guards after the 13-wheel

This refines [Shannon's shared-guard method](https://github.com/eliottcassidy2000/math/blob/f83cf1b3a9060bb4fef23476e10f449ba81567ce/research/shannon-gilbreath-unscaled-simultaneous-dickson-shared-guards.md) for the [undilated 78/132 palette](https://github.com/eliottcassidy2000/math/blob/ae611ec8cabd3b4cb504d83174c8e4f00fe2e143/research/hadamard-gilbreath-undilated-switch-bank-dickson.md). Simultaneous primality still requires Dickson. All guard counts here are within a specified small-wheel-plus-large-guard model, not a global minimum over additional reusable small primes.

## The guard optimization separates exactly

For each block i, let A_i be its wanted offsets and B_i its even holes. Fix the small primes allowed to cover holes, a set P. Each p in P picks one residue r_(i,p) in window i which avoids all wanted offsets. Minimize the number of residual holes over these choices, obtaining u_i. Then the smallest number of guards greater than the span is max_i u_i. Necessity: in any single window each large guard covers at most one residual hole. Sufficiency: choose an optimal small phase independently per window, number the residual holes within each, and share one large guard for each number. The CRT combines phases across primes independently at each window. Other primes included to certify admissibility can contribute extra actual compositeness but are not counted as covering primes in this prescribed model. The active wide window determines the budget, not the sum.

## Exact shared wheel for all 128 words

Each window retains 0, both entries from each of seven successive gap pairs (sum 210), and the final tail 78. The span is 1548 and there are 16 wanted positions among 775 even offsets. With the wheel of allowed hole-covering primes p=3,5,7,11,13, the exact residual optimum is 279 in *every* window. Moreover the same missed residues (2,1,5,9,9) achieve it simultaneously, even though the optimization allows a different phase in every window. At nested prefixes of the wheel the residual optima are 501,397,338,305,279, compared to the 759 raw holes. The 13-wheel therefore saves 480 shared large guards before any extra covering primes are counted. Further small levels may improve it.

Here is a complete replay; indices of set bits are half-offsets.
```python
from itertools import product
P = (3,5,7,11,13)
D = 1548
J = range(D//2+1)
M = {(p,r):sum(1<<j for j in J if 2*j%p!=r) for p in P for r in range(p)}
for w in range(128):
    A = {0,D}
    for i in range(7):
        A.update((210*i+(132 if (w>>i)&1 else 78), 210*(i+1)))
    assert len(A)==16
    choices=[[r for r in range(p) if all(a%p!=r for a in A)] for p in P]
    assert all(r in c for r,c in zip((2,1,5,9,9),choices))
    v=[]
    for h in range(1,6):
        best=775
        for rr in product(*choices[:h]):
            z=(1<<775)-1
            for p,r in zip(P,rr):
                z &= M[p,r]
            best=min(best,z.bit_count()-16)
        v.append(best)
    assert v==[501,397,338,305,279]
assert (M[3,2]&M[5,1]&M[7,5]&M[11,9]&M[13,9]).bit_count()==295
```

For a Dickson realization, additional small primes can merely be aligned to missed classes as in the original proof. The CRT cover outside the surviving offsets is unconditional; actual simultaneous primality of the 128 unscaled blocks is conditional. Nothing here tests the leading Gilbreath wall.
