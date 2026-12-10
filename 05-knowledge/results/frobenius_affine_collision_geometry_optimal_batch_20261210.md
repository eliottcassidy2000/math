# Affine collision geometry for linked Frobenius probes

[Gauss's radix design](gauss_frobenius_character_radix_and_robust_batch_20261210.md) knows the number of shifts where a pair collides. In the high-radix regime the entire set of collision locations gives an exact extremal design.

Fix a subgroup H of order h in F_p*. A query at t reports the H-coset of t−λ, with zero distinct. Let D={1/(1−k): k∈H, k≠1}. For two distinct candidates λ,μ the set of agreeing locations is exactly
```
μ + (λ−μ)D .
```
Solve (t−λ)/(t−μ)=k, remembering that neither zero can agree. Thus for all p candidates and a set T of n distinct probes,
```
d_min(T) = n − max_{b≠0,a} |T ∩ (a+bD)|.
```
For a restricted candidate set discard the affine copies whose endpoints μ=a, λ=a+b are not both candidates. This is a precise collision geometry, not a union bound.

If h≥3, any two distinct probe locations belong to an affine copy of D, so no batch for all p candidates can correct e errors and f erasures in fewer than 2e+f+3 reads. Repeated locations cannot improve the lower bound: a single location repeated at least twice can also be matched by a pair. The underlying Hamming condition is d_min≥2e+f+1, since erasing f disagreement coordinates and splitting the remainder between two possible messages realizes the ambiguity whenever the distance is smaller.

Define the set of forbidden ratios R(D)={(z−x)/(y−x): x,y,z∈D all different}. A set T meets every affine copy of D in at most two points exactly when none of its ordered triples has ratio in R(D). Build it greedily; after j choices at most j+binom(j,2)|R(D)| shifts are excluded. The order of each old pair is arbitrary because R(D) is invariant under t↦1−t. Thus n=2e+f+3 is optimal whenever
```
p > (n−1) + binom(n−1,2) |R(D)|.
```
A universal bound is |R(D)|≤(h−1)(h−2)(h−3)/2 for h≥3: the involution x↦1−x on D pairs distinct ordered triples with the same ratio. Even without this inequality, h+2e+f distinct probes always suffice, provided that many are available, since no pair collides more than h−1 times. When h=1 or 2 the exact optimum for distinct probes on all p candidates is respectively 2e+f+1 or 2e+f+2, as long as that many shifts exist.

Example: p=101, h=5 (radix 20). D={27,29,73,75}, and R(D)={22,23,24,78,79,80}. The consecutive shifts 0,...,6 avoid all forbidden triples and have minimum distance 5, so seven nonadaptive probes correct two errors. The pair containing any two locations shows optimality for all 101 calibration residues. For genuine normalized cross-ratios the upper bound remains valid, but removing 0,1 can change the lower bound.

There is also a list guarantee beyond half the distance. If every pair agrees in at most two coordinates, a received word matching each of L candidates in at least s coordinates has
```
L ≤ n(s−2)/(s²−2n),              s>sqrt(2n).
```
Select exactly s correct positions per candidate, use Cauchy–Schwarz for the position multiplicities, and count pairwise intersection at most 2. This is a finite arithmetic-query code, not a statement about random error rates in primes.
