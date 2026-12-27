# Uniform-in-fugacity planted-star approximation for every fixed-uniformity Kneser Gibbs law

2026-12-27. Exact star certificates and the loss of real-rootedness are different from the asymptotic statistical question. For every fixed k>=2 there is a uniform O_k(1/n) total-variation approximation to the entire weighted intersecting-family law, valid even when fugacity depends arbitrarily on n. This identifies the dilute transition that a pure binomial approximation misses.

## 1. The correct comparison law

Let F range over intersecting families of distinct k-subsets of [n] (independent sets of KG(n,k)), and give F weight x^|F|, x>=0. The empty family counts once. Put
```
 m=binom(n-1,k-1),    m2=binom(n-2,k-2),    lambda=m x.
 D=1+binom(n,k)x+n[(1+x)^m-1-mx].
```
Define an ideal probability measure with total mass D as follows:
- Empty weight 1.
- Every singleton family weight x (once, not k times).
- For each named center v, every size-at-least-two subfamily of its full star has weight x^|F|. This chooses a center and then a Binomial(m,x/(1+x)) subset of the star conditioned on size>=2, and forgets the center at the end.

Thus the measure counts a nontrivial star family with multiple possible centers according to its number of centers. It need not agree exactly with the true family law. The theorem is
```
 || actual Gibbs family law - ideal pushed-forward law ||_TV <= C_k/n
```
for all sufficiently large n and **all x>=0**, with no asymptotic assumption about x. The exact partition function is D[1+O_k(1/n)] uniformly. In particular the full family, not merely its size, is approximated. At any fixed x>0 the error is exponentially small in n^(k-1).

## 2. A small certificate for the nonstar mass

Call an intersecting family nonstar if it has a nonempty size and empty total intersection. It has a witness of r distinct members, 3<=r<=k+1, with empty intersection: choose one member A, and for each a in A choose a family member B_a not containing a. Remove duplicates. All witness sets intersect pairwise. No additional use of EKR, Hilton–Milner, or a classification of maximal families is needed.

The union of r witness k-sets has size at most r(k-1). Indeed for each element occurring in c>=2 of these sets, it accounts for binom(c,2) pair intersections, and c<=r-1 by their empty intersection. Hence
```
 binom(r,2) <= sum_shared binom(c,2)
             <= (r-1)/2 sum_shared(c-1).
```
So the union has at least r duplicate incidences. The number of possible r-witnesses is O_k(n^(r(k-1))), since r is bounded in terms of k alone and the witness is encoded on at most r(k-1) labels.

Given such a witness, every compatible family member must intersect A and every B_a. In particular it contains some a in A and some b in B_a (distinct, because a not in B_a). Thus at most k^2 m2 candidate members are available, whether or not they are all mutually compatible. We may sum all subsets of that candidate bank (overcounting), including the witness with its mandatory weight x^r. Summing over the bounded witness sizes proves
```
 U = total nonstar mass
 <= C_k sum_{r=3}^{k+1} lambda^r (1+x)^(k^2 m2).
```
This keeps the weight of the actual small certificate. Counting arbitrary maximal families or using only the maximal nonstar size would lose the dilute range of fugacities.

## 3. Overcounted centers and uniform relative error

A family of size>=2 with c>=2 centers is overcounted by c-1, which is at most binom(c,2). A pair of centers has m2 member sets in its common star. Its total family mass for size>=2 is at most binom(m2,2)x^2(1+x)^m2 (choose any mandatory pair and then all remaining members). Therefore the positive overcount V in D satisfies
```
 V <= binom(n,2) binom(m2,2) x^2 (1+x)^m2
   <= C_k lambda^2 (1+x)^m2,
```
using m2/m=(k-1)/(n-1). In the k=2 case m2=1 and this overcount is exactly zero.

For x>0 the comparison denominator satisfies
```
 D >= n binom(floor(m/2),2) x^2 (1+x)^(ceil(m/2))
   >= c_k n lambda^2 (1+x)^(m/2).
```
The first lower bound chooses exactly two star members from its first half, and any subset of its second half. For sufficiently large n, k^2 m2<=m/6. Combining both errors yields
```
 (U+V)/D <= C_k/n * (1+lambda^(k-1)) (1+lambda/m)^(-m/3).
```
The last factor is uniformly bounded in lambda>=0 once m is sufficiently large depending on k: for any fixed nonnegative exponent a<=k-1, the maximum of lambda^a(1+lambda/m)^(-m/3) occurs at lambda=a/(1/3-a/m), bounded independent of m, or at zero for a=0. Thus the error is O_k(1/n), uniformly in x. At x=0 both measures are deterministically empty. At fixed x>0 the same expression is exponentially small up to a polynomial factor, since m grows like n^(k-1).

The unnormalized measures agree on empty/singletons, and the L1 discrepancy is exactly U+V (nonstar omissions plus multiple-center overcounts). Their masses differ by at most U+V. Normalizing bounds total variation by (U+V)/D. This proves the claimed all-fugacity comparison.

## 4. Three fugacity regimes

Let R=|F|.

**Lambda tends to a fixed ell in (0,infinity).** As n grows the center law is asymptotically uniform and the size law has the explicit limiting probabilities
```
 Pr(R=1) = (ell/k)/(e^ell-1-ell+ell/k),
 Pr(R=r) = ell^r/[r!(e^ell-1-ell+ell/k)], r>=2.
```
The probability of R=0 tends to zero. This follows from binom(n,k)=nm/k and the Binomial(m,x/(1+x)) law converging to Poisson(ell). It is not a plain Poisson or the Poisson conditioned positive: singleton families are counted with their actual multiplicity rather than k planted centers. This is the missing near-empty comparison.

**Lambda tends to infinity.** The size-at-least-two branch dominates D and the binomial's conditioning is asymptotically irrelevant. The full ideal law becomes a uniformly planted star with independent member inclusion. The actual law is close in TV by the theorem. No upper restriction on fugacity is required; the binomial may approach saturation.

**Lambda tends to zero.** Divide by 1+n lambda/k. The size>=2 ideal mass n[(1+x)^m-1-mx]=O(n lambda^2) is negligible relative to that denominator. Thus if n lambda tends to a finite a>=0, R tends to Bernoulli(a/(k+a)); if n lambda tends to infinity, R tends to 1. The approximation is uniform even if the graphs themselves allow very large independent sets.

## 5. Exact conditioning is a separate statement

Conditioning on an actually specified star-forcing collection makes the remaining members of that star independent Bernoulli choices, even with nonuniform member weights. Merely saying that the common center is *unique* does not force independent choice. For instance for KG(n,2) and fixed unique center v the generating polynomial is (1+x)^(n-1)-1-(n-1)x; at n=5 divide by x^2 to get x^2+4x+6, which is not real-rooted. The planted comparison law above explicitly tracks the singleton and multiple-center corrections rather than replacing actual conditioning by a formal factorization.

## 6. Checks and archived bridges

Independently computed full independence polynomials by subset delete-neighborhood recursion for KG(n,2), n=5..8, and KG(n,3), n=6..8. At x=1 their actual and ideal partition functions are
```
n k   actual       ideal
5 2        76          66
6 2       192         172
7 2       456         421
8 2      1045         989
6 3     59049        6099
7 3   1278686      229300
8 3  32095507    16777097
```
These small boards show the approximation is asymptotic with k-dependent constants, not a small-order exact formula. In k=2 the difference is exactly binom(n,3) at x=1 (the nonstar triangles). The theorem itself uses the witness argument, not a finite census.

- [Exact pair-Kneser roots and Petersen boundary](https://github.com/eliottcassidy2000/each-problem/commit/587da1fcfc1a1dd05c6d4bad2fc389709d3a46f4): gives the precise loss of real-rootedness at n=6 and the fixed-fugacity pair-star approximation. The present proof extends the approximate statistical law to all fixed k and fugacity ranges, not the exact root law.
- [Signed two-shore matching charge](https://github.com/eliottcassidy2000/math/commit/ae02c98250b35e9521378be9ce082cf8b2dfb18e): exact Bernoulli factorization for a different named charge. Approximate product law here does not imply real zeros of the Kneser polynomial.
- [Guarded marked interval supports](https://github.com/eliottcassidy2000/math/commit/621f2286dd7053217685c27fa1bce9820189fa11): a small named witness pins a real compatibility restriction. Here a bounded nonstar witness plus its own fugacity weight controls the entire exceptional family mass.

The nonstar bound and center-overcount bound answer distinct questions. No claim on the roots of higher Kneser independence polynomials or open extremal intersection problems is made.
