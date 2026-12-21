# A rooted Gilbreath test with residues and two caps

Extends the [exact-driver last-hole formula](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/research/hardy-gilbreath-mod64-tensor-collision-and-last-wall-hole.md#last-hole-in-the-true-rooted-replacement-aperture) in a different direction: the new half-gap **and** the drivers can be unknown beyond a residue and cap. A positive result is valid even when the driver lifts are correlated; a negative result can be an artifact of relaxing those correlations.

## Exact arithmetic staircase for independent lifts

Start from the allowed values of h. For each driver, replace the current set A by {|x-b|: x in A, b allowed}. Store A as a union of disjoint runs with step M, grouped by residue modulo M. If one input run has endpoints l,u and a driver run has endpoints a,b, their difference fills the step-M run from l-b to u-a. This is exact because the difference of two integer index intervals is an integer interval. Split at zero, reflect the negative piece, then merge touching runs within each residue. Induction proves exactness for the independent-lift box. This is an integer analogue of keeping the situated sign regions before the fold; the branches at a zero crossing can migrate to opposite residues, and merging before this split is not justified.

In the case M=2, only one run is ever needed. The next interval has endpoints
```
min = max((l-a) mod 2, a-u, l-b),
max = max(|l-b|, |u-a|).
```
The first formula follows by taking the smallest absolute value in a step-2 signed interval. Nothing requires the true drivers to vary independently for a resulting upper bound, because every true correlated assignment belongs to the box.

## Collapse after the binary seam

Once the remaining drivers are known binary, only their total number w of ones is needed; their positions no longer matter. Zeros act as the identity. Iterating x -> |x-1| gives x-w when x>w and (w-x) mod 2 otherwise. Thus the **exact acceptance test in the box** is max A <= w+1, where A is the set entering the binary suffix. In particular, if the entire uncertain prefix including h is capped by B, its output is at most B regardless of precision: |x-y| <= max(x,y) for nonnegative x,y. It suffices that the suffix have B-1 ones. This uses just two coarse bounds, not a full exact-driver aperture. It asks for the number of ones on the right diagonal serving the new half-gap, not the number of ones in a horizontal reset row.

## Finite prime test

Use the first 1,024 half-gaps from prime 3 through 8,171. Index h by j=0,...,1023, let row zero be those half-gaps, let row r+1 be pairwise absolute differences, and take driver r at column j-1-r. Success is terminal value 0 or 1, which gives the next leading 1 by taking the difference from the already verified left wall. Check the actual leading wall separately at all early positions that remain uncertified.

Using at each depth its true finite panel maximum as cap gives:

| M | Only residues: certified / last unresolved | h exact: certified / last unresolved |
|---:|---:|---:|
| 2 | 987 / 42 | 991 / 33 |
| 4 | 995 / 29 | 996 / 29 |
| 8 | 998 / 27 | 1000 / 27 |
| 16 | 1007 / 27 | 1014 / 27 |

At the last M=16 unresolved position, j=27, the genuine endpoint gap is 109 to 113 and the attainable box values are {1,3}, even with h fixed. This is not a false leading value on the actual primes. The more striking cap tradeoff: use only B=17 until depth 34, binary thereafter, and give **only parity** of all drivers and h. This certifies 959 positions, including every j>=71; giving four bits instead certifies the very same number and last unresolved position. Here the binary suffix, not the extra precision, pays for the coarser prefix. The cap-17 and depth-34 assumptions are facts about this finite panel only. The test does not derive those assumptions from a sieve, establish a global renewal, or prove Gilbreath.

Independent reproduction using scalar sets instead of merged runs:

```python
from math import isqrt
P = []
for p in range(3, 8172, 2):
    if all(p % q for q in range(3, isqrt(p) + 1, 2)):
        P.append(p)
assert len(P) == 1025
R = [[(b-a)//2 for a,b in zip(P,P[1:])]]
while len(R[-1]) > 1:
    Q = R[-1]
    R.append([abs(b-a) for a,b in zip(Q,Q[1:])])
U = [max(Q) for Q in R]
assert U[0] == 17 and next(r for r,u in enumerate(U) if u <= 1) == 34
def audit(M, exact, coarse):
    failures = []
    for j,h in enumerate(R[0]):
        S = {h} if exact else set(range(h % M, 18, M))
        for r in range(j):
            a = R[r][j-1-r] % M
            bound = (17 if r < 34 else 1) if coarse else U[r]
            S = {abs(x-b) for x in S for b in range(a, bound+1, M)}
        if max(S) > 1:
            failures.append((j, sorted(S)))
    return 1024-len(failures), failures[-1]
for M in [2,4,8,16]:
    print(M, audit(M, False, False), audit(M, True, False))
    assert audit(M, False, True)[0] == 959
```
