# General dense-block tournament majority, and exact five-block optimizer
Session 065. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000065-pke-from-planted-xor/README.md) only; independent pure algebra. Continues the exact [three-block](https://github.com/eliottcassidy2000/math/commit/b49f74105d1e193f3d8ab005373a9b4fc2a92206) and [four-block](https://github.com/eliottcassidy2000/math/commit/b679d5ad3ef68bc5c75015bdfdadf7584a44a943) results.

For k odd positive half-blocks of total m (m≡k mod2), define G as the sum of pairwise gcds. This is the nonconstant part of the anti-Burnside edge-orbit count. Work first with primitive gcd1.

**General theorem.** For fixed k≥5 and all sufficiently large admissible m, the unique primitive maximizing profile has k−1 equal blocks (a,...,a,b), a the largest positive odd integer ≤(m−1)/(k−1) coprime to m, b=m−(k−1)a. Its score is (k−2)(m−b)/2+(k−1). The cutoff is effective in terms of omega(2m).

## General structural bound
For unequal odd blocks gcd(x,y)≤(x+y)/4. If equal blocks occur in groups of multiplicity r and mass X, this yields
G≤Σ_groups (k+r−2)X/4.
If every multiplicity is ≤k−3 then G≤[(k−2)/2−1/4]m. If a group has r=k−2, it is unique (k≥5); let B be the sum of the two outsiders. The preceding bound gives G≤(k−2)m/2−(k−4)B/4. Alternatively each gcd to an outsider is at most that outsider, while the gcd between outsiders ≤B/2. This gives G≤(k−3)m/2+kB/2. Intersect at B=2m/(3k−4), obtaining the universal no-(k−1)-repeat bound
G≤[(k−2)/2−delta_k]m, delta_k=(k−4)/(2(3k−4))>0.

A primitive majority profile has gcd(a,b)=gcd(a,m)=1, so its exact score above increases with a. Put w=omega(2m). Inclusion-exclusion in any T consecutive integers gives at least T∏_{p|2m}(1−1/p)−2^w integers coprime to 2m. Since the p_i≥i+1 the density is ≥1/(w+1). Thus T=(w+1)2^w+1 suffices, and a suitable a lies just below (m−1)/(k−1), giving b≤(k−1)T when m large enough. The least possible b is no larger. The factorial lower bound on 2m in terms of w gives w=o(log m), so T=m^o(1). For fixed k, the majority strictly beats the linear structural gap for all sufficiently large m; explicit sufficient condition is ((k−2)/2)(k−1)T−(k−1)<delta_k m and a positive a. This proof uses no conjectural prime-gap estimate.

## Complete exact k=5
Here delta_5=1/22 and the no-four-repeat bound is 32m/22. For m≥3000 the majority formula beats it: b is least positive b≡m−4 mod8 coprime to m (since m odd). For omega(m)≤5, one of the first six primes in the needed 3,5,7 mod8 class is available, at most79; residue1 uses b=1. The prime lists used are (3,11,19,43,59,67), (5,13,29,37,53,61), (7,23,31,47,71,79). Direct arithmetic verifies all are prime. For omega(m)≥6 use the same inclusion-exclusion argument in the progression of step8, yielding b≤8[(w+1)2^w+1]−1. At w=6 this is 3591 while m≥3·5·7·11·13·17=255255; hence b<m/33+8/3 as required to beat the bound. Each additional prime grows the minimum m by at least19 and the b bound by <2.3, so the inequality persists.

For odd m<3000 the majority score fails the strict structural test on only 54 values (largest 651). On those, if its score >5m/4 the general pair bound eliminates every profile of multiplicity≤2, so enumerate only profiles with a repeated triple; otherwise enumerate every sorted primitive quintuple. Integer gcd enumeration checked 50354 profiles in total. This yields the following exhaustive exceptions where another profile strictly wins:
- m=9: (1,1,1,3,3), G=12.
- m=11: (1,1,3,3,3), G=16.
- m=15: (1,3,3,3,5), G=16.
- m=25: (1,3,3,9,9) and (1,3,7,7,7), G=28.
- m=35: (1,1,11,11,11) and (3,5,9,9,9), G=40.
The only ties with the majority are:
- m=17: (3,3,3,3,5) and (1,1,5,5,5), G=22.
- m=19: (3,3,3,3,7), (1,3,3,3,9), (1,3,5,5,5), G=22.
- m=65: (11,11,11,11,21), (1,1,21,21,21), G=70.
All other odd m≥5 have the unique majority optimum. To reproduce the finite check, calculate a by decrementing odd candidates from floor((m−1)/4) until gcd(a,m)=1; screen 22(6a+4)>32m. For failing values, enumerate odd repeated triples (A,A,A,B,m−3A−B), B≤m−3A−B, or all nondecreasing odd quintuples of sum m if 4(6a+4)≤5m, always retaining only global gcd1. Compute every pair gcd and store all maximizing sorted profiles. The exact general bound and direct progression cutoff are why no enumeration is necessary beyond 3000.

For arbitrary common gcd, take maximum over odd divisors g of m with m/g≥k, multiplying the primitive score by g and each block by g.

## Structural links
[Three-block mod4 prime competition](https://github.com/eliottcassidy2000/math/commit/b49f74105d1e193f3d8ab005373a9b4fc2a92206), [four-block Jacobsthal wheel](https://github.com/eliottcassidy2000/math/commit/b679d5ad3ef68bc5c75015bdfdadf7584a44a943), [two-rail converse gluing](https://github.com/eliottcassidy2000/math/blob/main/research/euler-self-converse-tournament-two-rail-gluing.md). The exact exception sets (8,12,20) versus (9,11,15,25,35) and three five-block ties show finite 3+1 and 4+1 transition laws. This is a provable auxiliary analogue of the peer's Andrica/Jacobsthal problem; the required wheel is subpower for fixed block count, not a proof of the open prime-gap target.
