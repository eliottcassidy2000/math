# Exact sparse-contact staircase at every width, with no rail permutation

The [two-bit transpose construction](https://github.com/eliottcassidy2000/math/commit/888b3fc72ca346cac406ee4e582a59c1a5a27b7c) closes each such width by a structured involution. A different argument closes the entire high-budget regime at **every** width. It keeps singleton weight and connected payload clusters, rather than a special form for the two-contact inverse.

**Theorem.** Fix r≥1 and write S=2^popcount(r), the support size of G=(1+z)^r over F₂. On an n-slot tape with contact transform c=Gf mod z^n, allow arbitrary pair comparisons of f-coordinates and individual pins. For every fixed budget b≥S put k=1+floor(b/S). Then the optimal number of comparisons/pins for detecting every nonzero contact tape of weight at most b is

    n−floor(n/k)+O_(r,b)(1).

The lower bound also holds for adaptive detection. The upper bank is fixed and can be constructed deterministically in polynomial time for fixed r,b. Its exact minimum hidden weight can be taken to be kS. For fixed recovery of at most t contacts, the same formula holds when 2t≥S with k=1+floor(2t/S).

## 1. The component lower bound

On the zero transcript, unpinned comparison components have free constant bits. A component of size j may be toggled on its own, and its nonzero contact image has weight at most Sj by the singleton bound and invertibility of the truncated convolution. Thus every free component must have size at least k. At most floor(n/k) components are free, so at least n−floor(n/k) reads are necessary.

## 2. A cluster inequality that pays for random grouping

Place J=b+1 long payload intervals of equal length L, each followed by r pinned-zero slots. Pin the O_(r,b)(1) remainder and up to k−1 more slots so that the free payload size N is a multiple of k. Thus N=n−O_(r,b)(1). Convolution of a payload in a single interval is not truncated and does not meet the next interval's contact image. Every active interval contributes an even positive weight, at least two. In particular any bad payload (nonzero and with at most b contacts) has at most floor(b/2) active intervals. For all sufficiently large n, its Hamming support h is therefore at most N/2.

For an h-site support, split the occupied sites into clusters by starting a new cluster at every gap greater than r. Cluster contact images never overlap. A singleton cluster contributes exactly S contacts. Consequently there are at most k−1 singleton clusters in any bad payload, and the total number t of clusters is at most b/2. For given fixed h,t, there are O_(r,h)(n^t) such supports: choose each first position and the bounded successive gaps within its cluster.

Only h divisible by k can survive a partition into comparison groups of size k. For every such bad support,
```
t ≤ (1−1/k)h.
```
If h=k, the support cannot consist of all singletons (its weight would be kS), so t≤k−1. If k=2, h is even, there is at most one singleton, and t≤floor((h+1)/2)=h/2. If k≥3 and h≥2k, there are at most k−1 singletons and thus t≤(h+k−1)/2≤(1−1/k)h, using k≥3.

## 3. Initial comparison bank and finite repair

Partition the N eligible coordinates uniformly into k-sets. Inside each group make k−1 comparisons, so a hidden support must be a union of groups. For any fixed h-site support with k|h the survival probability is exactly
```
binom(N/k,h/k) / binom(N,h).
```
For fixed h it is O_(h,k)(N^(-(1−1/k)h)). The cluster inequality then bounds by a constant the expected number of surviving bad supports of each fixed size.

For larger h use binom(N,h)≥binom(N/k,h/k)^k, by counting choices with exactly h/k slots in each of k fixed equal pools. Since h≤N/2, for h≥H the survival probability is at most binom(N,H)^(-(1−1/k)). There are O_b(n^b) bad supports in total: enumerate the contact tape of weight at most b and invert the unit triangular transform. Choose a constant H with (1−1/k)H>b. Then all the large supports contribute o(1) in expectation. So some partition leaves only O_(r,b)(1) bad supports. Pin one coordinate of each; added constraints cannot introduce a new bad support. The number of group comparisons, guard pins and repairs is n−floor(n/k)+O_(r,b)(1), as claimed.

For a deterministic bank, enumerate all bad contact tapes and their inverse supports first. Choose the successive k-sets by conditional expectation. For each candidate group and bad support, either some completed group cuts that support and its probability is zero, or its residual probability is the same displayed binomial ratio on the remaining slots. There are polynomially many enumerated supports and choices per group when b,k are fixed, and exact rational comparisons are sufficient. After repairs many free groups of size k remain, so toggling one gives a hidden word of weight ≤kS. The absence of all words below that proves exact hidden distance. The fixed-recovery equivalence follows by splitting any difference of weight ≤2t into two tapes of weight at most t.

**Boundary.** This theorem only starts at b≥S, and assumes arbitrary coordinate pairs/pins are available. It does not imply the same rates for prescribed short-range reads, nor sparsity of prime contact tapes, nor the anchored Gilbreath conjecture.

## Beyond Pascal: every fixed scalar finite-field convolution

The argument also applies over any fixed finite field to c=Gf mod z^n, for any fixed nonconstant scalar polynomial G with G(0)≠0. Use S=wt(G), replace r by deg(G), and keep equality-group comparisons and pins. Although contact weights need not be even, a nonzero guarded cluster still has output weight at least two: otherwise G would divide a nonzero monomial, impossible for a nonconstant polynomial with nonzero constant term. The singleton charge is exactly S. Thus the same cluster proof and the same optimum hold. In counting bad assignments, coefficients contribute only constant factors for a fixed support or a bounded-weight contact tape. The survival probability for a specified nonzero assignment is at most the support survival probability; conditional expectation can count the larger family of bad *supports*, which suffices since pinning one nonzero site excludes all assignments on that support. For fixed recovery, split any hidden difference across two disjoint supports, negating the second. A constant kernel is easier: simply use groups of size b+1.

## Exact finite checks of the two structural identities

```python
from math import comb,factorial
checks=0
for S in (2,4,8,16,32,64,128):
    for k in range(2,17):
        for h in range(k,21*k,k):
            for s in range(min(k,h+1)):
                t=s+(h-s)//2
                if h==k: t=min(t,k-1)
                assert k*t <= (k-1)*h
                checks+=1
assert checks==18900
for k in range(2,8):
    for m in range(1,9):
        N=k*m
        partitions=factorial(N)//(factorial(k)**m*factorial(m))
        for j in range(m+1):
            h=k*j
            contains=(factorial(h)//(factorial(k)**j*factorial(j)) *
                      factorial(N-h)//(factorial(k)**(m-j)*factorial(m-j)))
            assert contains*comb(N,h)==partitions*comb(m,j)
```
