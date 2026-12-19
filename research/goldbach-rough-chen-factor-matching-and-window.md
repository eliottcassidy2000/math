# A hypothetical binary Goldbach exception forces many disjoint rough triples

**Scope.** This is a consequence of the supplied [Li–Shen 1+2 tail argument](https://arxiv.org/html/2612.02559v2#S2.SS3), with its stated Dirichlet-GRH input, not a proof of binary Goldbach. The single-factor upper bound and the matching transfer below are unconditional. The useful strength of the transfer is that it retains the sieve's initial roughness, rather than taking only the weaker published global existence statement.

For sufficiently large even N, put
```
z = ceil(N^(1/11)),
S(N) = product_(odd primes l|N) (l−1)/(l−2).
```
Assuming the rough Chen mass below, there is an absolute c>0 with the following dichotomy. Either N is binary Goldbach or there are at least a constant times N/log²N distinct representations N=p+qr with q<r, all primes, N-p>N/50, and
```
q >= Z := z exp(c log N / S(N)).
```
There are moreover ≫ Z/S(N) of those representations with **no prime reused in any role**, including the marked first summand. In particular the conclusion remains genuinely noncentral even when the singular factor is large: S(N)≪log log N.

## Input, with its marks kept

The tail calculation in §2.3 gives weighted mass N/(100 log N), with test weight log(p) Φ(p/N), by a switching balance. In [the switching proof](https://github.com/Visio-Vanitas/buchstab-switching/blob/9ec62da6f397948f98a60e16ab9a62d982e5eaa2/k2/BuchstabSwitchingK2/Sieve/WeightedSmoothedSwitching.lean), the bound is first on the good members of the *sieved* shifted primes (the sets A and Agood in the pointwise proof), before the final inclusion in the larger set of all good representations. The same inequality retaining that earlier set therefore gives the mass with p coprime to N and with the complement having no prime factor below z. This is the source transfer used here, not an independent replay of the analytic estimates or the Lean build. The kernel is at most 4.7 and is zero for p/N≥49/50. As in §2.3, subtract at most sqrt(N) square complements. What remains is ≫ N/log²N marked summands with squarefree z-rough complement m>N/50 and Ω(m)≤2. If none is prime, every such complement is a distinct semiprime.

## Sieve capacity of one named prime factor

For a fixed prime factor d of m coprime to N, the other factor lies in the interval [1,X], X=N/d, and both linear forms
```
v, N−dv
```
must be prime. For odd l the forbidden root count is two except at l|dN, where it is one; at 2 it is one because N is even and d is odd. The singular series is 2 C_2 S(N) (d−1)/(d−2), where C_2 is the usual positive twin-prime product. The standard dimension-two upper sieve for two linear forms (see [Ford's sieve notes, prime k-tuples application](https://ford126.web.illinois.edu/sieve2023.pdf#page=79)) gives O(S(N)X/log²X) uniformly here. In the interval application all squarefree divisor errors are at most the number of forbidden residue classes, bounded by 2^ω(l); the dimension-two product upper bound is uniform because exceptional primes only reduce the local sieve dimension. Small prime outputs omitted by the upper sieve are at most twice its power cutoff, negligible versus X/log²X. For d between z and N/z we have log X ≫ log N. Thus
```
number of witnesses using factor d  ≪  S(N) N / (d log² N).
```
No distribution-in-progressions hypothesis is used for the two-form upper bound.

## Remove a whole factor window, then match

All witnesses with smaller factor in [z,Z) number at most a constant times S(N) N/log²N times the sum of 1/d over primes in that band. Mertens' prime reciprocal estimate bounds the sum by
```
log(log Z/log z)+O(1/log z) <= 11c/S(N)+O(1/log N).
```
Also S(N)≪log log N by the standard maximal order bound for N/φ(N): the ratio of S(N) to that product is at most an absolute convergent prime product. Choose c small, so Z<N^(1/10) and the removed witnesses account for less than half of the supplied mass in counting units. This leaves the asserted ≫ N/log²N witnesses.

Represent them by 3-uniform hyperedges {p,q,r}, retaining the labels. The first summands are all distinct, and p cannot equal q or r since p is coprime to N. Each vertex has degree at most one in its first-prime role, plus O(S(N)N/(Z log²N)) in its factor roles by the same named-prime upper sieve. The greedy matching removes at most three times this maximum degree per chosen edge. Dividing the surviving edge count gives ≫ Z/S(N) pairwise disjoint triples. Treating labelled edges as a multihypergraph would give the same argument.

A next sufficient estimate is an upper bound o(N/log²N) on the remaining semiprime pool at each N, or a signed improvement separating its parity from the prime pool. The matching result shows that eliminating any bounded number of repeat factors cannot be that step. It does not show that the residual pool is small.
