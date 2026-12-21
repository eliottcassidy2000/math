# Nine sites, two hidden pairs: the optimal fixed separation is 28/111

This extends the [eight-site fixed bank](https://github.com/eliottcassidy2000/math/blob/c23bb0152b431675ad20bcc620e8cd3a2c18832a/research/two-hidden-pairs-eight-sites-optimal-fixed-fault-distance.md) and [Euler’s Fourier and puncturing result](https://github.com/eliottcassidy2000/math/blob/d20c2fd4c201714b8269d73e6e5a16c69bcc346a/research/two-hidden-pairs-fourier-rigidity-and-62-cut-bank.md). Queries ask whether a set is a union of parts. With nine named sites and exactly two unknown disjoint pairs, every fixed bank of length m has minimum distance at most floor(28m/111). A 444-cut multiset attains distance 112: take three copies of each size-two cut, one of each size-three cut, and two of each size-four cut. These are representatives modulo complement. The analytic result gives the relative optimum; the finite rank replay below proves that the only exact attainers are uniform repetitions of this bank.

## Analytic certificate

The following rows are separation probabilities for a uniform cut of the indicated size, multiplied by 126. Fix the first matching {01,23}. For the three types in the dual, the second matching is {02,13}, {01,24}, or {01,45}, respectively.

| Smaller side | Partner swap | Shared edge, other edges touch | Shared edge, other edges disjoint |
|---:|---:|---:|---:|
| 1 | 0 | 28 | 56 |
| 2 | 14 | 35 | 42 |
| 3 | 30 | 33 | 30 |
| 4 | 40 | 30 | 28 |

For an all-analytic calculation, the numerator at size k is the coefficient of x^k in twice the difference between (1+x²)²(1+x)^5 and the product of (1+x^c) over all component sizes of the union of the two matchings, including isolated vertices. The denominator is binom(9,k). The union consists of alternating paths and cycles plus shared edges and isolated vertices. For completeness, all other profiles and their unscaled separation counts at sizes (2,3,4) are:
- (5,1,1,1,1): (12,32,50)
- (4,2,1,1,1): (16,32,44)
- (3,3,1,1,1): (18,34,40)
- (3,2,2,1,1): (18,30,42)
- (2,2,2,2,1): (16,32,40)

These exhaust the possibilities: with one shared edge the other two either touch or do not; with no shared edges the four union edges either form one alternating 4-cycle or split into paths according to a partition of four (some separate paths may have equal lengths). Each non-dual row has strictly larger weighted separation than 28/111.

For the upper bound, mix the three columns with probabilities (8,22,7)/37 and uniformly relabel the compared matchings. Sizes 2,3,4 all give separation probability exactly 28/111; size 1 gives a strictly smaller value, and the trivial cut gives zero. Thus some comparison separates no more than this fraction of any bank. For attainment, choose cut-size probabilities (9,7,21)/37 on sizes (2,3,4) and uniform cuts inside each size. The three binding types all separate with probability 28/111; checking the other five rows directly gives strict inequalities. Clearing the per-cut weights yields the stated multiset of 444 cuts.

At equality the dual excludes singleton and trivial cuts. Uniform averaging over labels preserves the cut-size proportions of any bank. The three positive-weight comparison types must all bind, so solving the three equations with total mass one gives exactly (9,7,21)/37. This is size-proportion rigidity, not yet full rigidity within each size.

## Full rigidity (exact finite rank certificate)

Write one column for each of the 246 size-two, size-three, and size-four cuts. For every comparison in the three-type dual support, write the row of separation bits. This matrix has rank 246 modulo 101, hence over the rationals. Every comparison in the support must bind individually at equality (the dual gives positive weight to every labeling), so this leaves just one real weight vector for any total mass. That vector is necessarily the symmetric vector already constructed. Its per-cut probabilities are 3/444, 1/444, and 2/444 respectively. Since the size-three cuts occur with multiplicity m/444, exactly the uniform repetitions of the 444-test bank attain the sharp relative distance; 444 is the shortest exact attainer. Here is a replay independent of optimization libraries.

```python
from itertools import combinations
E = [(1<<i)|(1<<j) for i,j in combinations(range(9),2)]
M = [(a,b) for a,b in combinations(E,2) if not a&b]
Q = [q for q in range(1,512) if 2<=q.bit_count()<=4]
R = [[int(any((e&q).bit_count()==1 for e in P)) for q in Q] for P in M]
basis={}
for i,j in combinations(range(len(M)),2):
    a,b=M[i]; c,d=M[j]
    if not ({a,b}&{c,d}) and (a|b)!=(c|d):
        continue
    r=[x^y for x,y in zip(R[i],R[j])]
    for k,v in enumerate(r):
        if not v:
            continue
        if k not in basis:
            basis[k]=r
            break
        s=basis[k]
        r[:]=[(s[k]*x-v*y)%101 for x,y in zip(r,s)]
    if len(basis)==246:
        break
assert len(basis)==246
```
