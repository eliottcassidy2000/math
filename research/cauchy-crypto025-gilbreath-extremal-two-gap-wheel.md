# Two-value rigidity and mod-three trichotomy for extremal Gilbreath cones

2026-12-23 Cauchy; ordered cycle 66/223, 000025 manifest only; independent pure mathematics.

Let M≥2. Let d_0,...,d_t be positive half-gaps ≤M, and repeatedly apply adjacent absolute differences until one entry remains. The maximal possible entry at depth t≥1 is A=M−1. We classify the input for equality, then impose the prime wheel.

**Equality lemma.** The apex is A iff every initial half-gap is 1 or M and the XOR of the high bits at indices i with (i & t)=i is 1. Proof: every intermediate row has entries in [0,A]. Start at the apex A and pull back. Whenever a child row is all 0/A and contains an A, one parent adjacent pair is exactly {0,A}; each neighboring child 0 forces equality, and each A forces the opposite extreme. Connectivity makes the whole parent row binary with at least one A. At the initial positive row use extremes 1 and M instead. Forward evolution is XOR after scaling by A, and the usual binomial expansion mod2 has exactly the indicated indices (Lucas). This is a necessary condition on *all* input positions, not just the supported Pascal indices.

## Prime-three trichotomy (unconditional for consecutive prime windows starting above 3)

Use increments 2 or 2M between successive primes, which must avoid 0 mod3. Scale by 2 modulo3.
- M≡1 mod3: both steps are +1; two successive gaps visit all three residues. No extremal apex at any t≥1.
- M≡2 mod3: the two steps have opposite signs. Any legal word must alternate, since two identical adjacent steps visit all three residues. At depth t≥2 the XOR of an alternating binary word on the binomial mask is zero: on even t every index in the mask is even, of even cardinality; on odd t≥3 precisely half the indices are odd and their count is even. Thus **no extremal apex at depth≥2**, uniformly in M≡2 mod3.
- M≡0 mod3: the high step is zero and the low step +1. There can be at most one low step. An extremal apex occurs iff there is exactly one low step, at index i with (i & t)=i. In particular if t is a power of two, the low gap must occur at an endpoint. If p is the first odd prime not dividing M and every prime in the window exceeds p, either side of the low gap contains at most p−1 prime positions, hence t+2≤2(p−1). At a power-of-two depth, one side has t+1 positions, hence t≤p−2.

The last inequalities are actual unconditional bounds at their specified start thresholds, not claims that arbitrary large gaps cannot occur. This recovers a nontrivial height drop M−1 to ≤M−2 on the two nonzero residue rails, and makes the third rail a single marked contact.

## Exact all-prime-admissible version

Let L(M) be the largest number of positions in a finite all-prime-admissible set with consecutive gaps in {2,2M}. Let T(M) be the greatest positive depth admitting the maximal apex (none if no such depth). Exact:
| M | L(M) | T(M) | one longest offset set |
|---:|---:|---:|---|
| 2 | 6 | 1 | 0, 4, 6, 10, 12, 16 |
| 3 | 8 | 3 | 0, 6, 12, 18, 20, 26, 32, 38 |
| 4 | 2 | none | 0, 2 |
| 5 | 8 | 1 | 0, 10, 12, 22, 24, 34, 36, 46 |
| 6 | 4 | 2 | 0, 12, 14, 26 |
| 7 | 2 | none | 0, 2 |

For M≡1, L=2 trivially. For M≡2 there are only two alternating words at each length L. Let p be any odd prime not dividing M+1. Along each parity subsequence the step is 2(M+1), invertible mod p. For an alternating shape starting with gap a∈{2,2M}, scale by the inverse of 2(M+1); the positions are two circular intervals [0,ceil(L/2)−1] and [c,c+floor(L/2)−1], c=a/[2(M+1)] mod p. The admissibility test is exactly whether their union misses a residue. For odd p|M+1 there are at most two residues, and p=2 is automatic. In particular L≤2(p−1) for the least odd p not dividing M+1. This is a closed finite decision rule valid at arbitrary M, with no wheel-density approximation.

For M≡0 there are just the all-high word and words with one low gap. For each odd p∤M, normalize by 2M: the first high interval has length i+1, second length L−i−1, starting at i+M^{-1}; miss a residue exactly when their union does not cover the circle. For p|M (odd), at most two residues arise. The least odd p∤M gives bound L≤2(p−1), so the full computation is finite. These intervals are exact named positions, not merely two independent marginal counts. The all-high word is never extremal at positive depth.

## Tiny exhaustive replay

```python
from math import isqrt
def primes(n): return [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
def adm(s):
    return all(len({x%p for x in s})<p for p in primes(len(s)))
def census(M):
    if M%3==1: return 2,None
    R=M if M%3==0 else M+1
    p=3
    while R%p==0 or any(p%d==0 for d in range(2,isqrt(p)+1)): p+=2
    Lmax=0; tmax=None
    for L in range(2,2*(p-1)+1):
        n=L-1;t=n-1
        if M%3==0:
            words=[[1]*n]+[[1]*i+[0]+[1]*(n-i-1) for i in range(n)]
        else:
            words=[[(i+j)%2 for i in range(n)] for j in range(2)]
        for w in words:
            s=[0]
            for x in w: s.append(s[-1]+(2*M if x else 2))
            if not adm(s): continue
            Lmax=max(Lmax,L)
            if t and sum(w[i] for i in range(n) if i&t==i)%2:
                tmax=max(tmax or 0,t)
    return Lmax,tmax
assert [census(M) for M in range(2,8)]==[(6,1),(8,3),(2,None),(8,1),(4,2),(2,None)]
```

Independent DAG wheel-component search produced the same L(M); replacing component size by longest path with step 2 or 2M gives the exact upper bound even before prime deletion. For the stated M=2..7, the initial wheel longest-path bounds themselves were 6,8,2,8,4,2, and all six attained admissibility. Dickson's conjecture, with a separate composite guard on each skipped offset as in [cycle 024](https://github.com/eliottcassidy2000/math/commit/f455b6ea588c3bcb3e649e50c64844b70b462ac2), conditionally realizes each extremal admissible witness as exact consecutive primes. Not a proof of Dickson or Gilbreath.

## Archive and cross-agent bridges

- [March Collatz mod-three curvature reset](https://github.com/eliottcassidy2000/math/commit/78c6574c3ebef14b66fc7a925d1a17be9b1e1db9): distinguish an increment zero mod3, a fixed nonzero step, and a reversible step. The prime wheel forbids two equal nonzero increments rather than resetting the orbit itself.
- [July Ramanujan–Fourier interval-core good sets](https://github.com/eliottcassidy2000/math/commit/629a14512b9d22c5a74201431df2a640935dbf5e): the present two interval masks on cyclic residue positions admit an exact overlap computation without arbitrary Fourier error; nonzero Fourier coefficients of length-k intervals are geometric sums. This is the finite two-interval analogue of the older arc-union analysis.
- [Erdős #600 opposite-difference parity](https://github.com/eliottcassidy2000/math/commit/2c572bc1b7df8100830c42855f89c719a1ad79ea): opposite increment pairs carry equal cyclic-book counts but parity forces an extra page. Here opposite increments force alternating words and paired Pascal contributions cancel the extreme. Same opposite-difference pairing, different parity consequence.
- Shannon's cap12/14 high-four marked horizons 27 and 50 use overlapping three-gap states; the equality lemma gives a general mechanism for eliminating all but two input heights at the actual ceiling, even when a coarser marginal cap does not see this restriction. The next harder case is an apex A−1, where slack can enter multiple zero branches. It needs a named defect budget, rather than treating all cells below the ceiling as equivalent.

