# Erdős #25: order the omitted products, then price the finer residue face

**Restricted density theorem.** The unrestricted [Erdős #25](https://www.erdosproblems.com/25), also [open in Conjectures.io](https://conjectures.io/problems/erdos25-erdos-25), is not resolved. This generalizes the [prime-deletion charge](https://github.com/eliottcassidy2000/math/blob/24077adfd237b2f5d0f90ee2d8ffdf3d495821ee/research/erdos25_prime_deletion_blocks_lifted_faces_20261213.md) from one omitted prime to composite omitted divisors, arbitrary depth of nested omissions, and a grouped price. It follows the [fractional one-sided gcd receipt](https://github.com/eliottcassidy2000/math/blob/0f80b4d2bc7a0303b473a8183d5d6d41e272e94f/05-knowledge/results/erdos25_fractional_one_sided_gcd_charging_erdos_20261213.md), but does not require a uniformly bounded number of coarse labels.

## Carrier and price

Fix a core C. Bodies D_j are positive integers pairwise coprime and coprime to C. In body j, a type is an omitted divisor a|D_j, and its rules have moduli C (D_j/a) r with fresh, pairwise distinct prime tags r outside all bodies and the core. Each rule forbids an arbitrary residue from activation T_i≥m_i. (Pairwise coprime tags >1 would work as well, by injecting each into its least prime factor.) Use no assumption on the tag residues.

For different omitted divisors a>b of the same body D, put h=gcd(a,b), d=b/h, and c=a/h. The coarse common class is mod g=D/(a d), and the neighbor rule's **whole retained body** is g c =D/b. Let L(a,b) be the maximum, over the paying rule of type a, of the number of distinct residues modulo g c used by compatible type-b neighbors in that rule's own g-face. Compatibility can be tested on the body alone for this upper bound; ignoring the core can only enlarge L. This counts actual lifts in a fiber, not residue values modulo c when g and c overlap.

A sufficient uniform price is
```
B = sup_(body D, type a) Σ_d min(1, Σ_(b<a : b/gcd(a,b)=d) L(a,b) gcd(a,b)/a) < ∞ .
```
All sums concern types actually present. Under this hypothesis the delayed survivor set has both natural and logarithmic density, equal to its unactivated Haar survivor mass. In particular a uniform bound on the ungrouped sum suffices.

## Why paying by omitted size works

Take an arbitrary finite prefix. Form a fixed conditioning modulus P from the core, every entire body touched by the prefix, and the tag primes actually used in the prefix. Work only in a prefix-accepted residue class modulo P. On untouched bodies the retained body moduli are unchanged. In touched bodies they disappear completely, leaving independent tag factors. Different groups now interact with gcd 1. For each actual late hit in this class assign one rule, and write c_i for its normalized load (P/H_X times harmonic weight, or P/X times ordinary count after trimming). Let α=Σ_i c_i and let β be Haar mass of the tail union in the class. If q_i is the conditional modulus and C_i its conditional cylinder, set Z=Σ_i c_i q_i 1_(C_i). Then EZ=α, Z is supported on β, and CRT gives the off-diagonal contribution 2c_i c_j gcd(q_i,q_j) for each unordered compatible pair.

The capacity of any one residue class modulo Pd with assigned hits at least d is K_X/d, where K_X=1+P/H_X for harmonic weights. This follows by bounding the first weight by 1/d and the remaining progression by its harmonic integral. For natural density remove rules with physical modulus greater than X/ρ; retained relevant d≤X/ρ give K_X=1+P/ρ. Activation bounds a removed rule's contribution by ρ+1 hits. Fresh tags inject the count of physical moduli up to X into the primes up to X, so choose ρ→∞ slowly with (ρ+1)π(X)/X→0, making the normalized removed contribution vanish. This is the same activation guard as in the prime-deletion argument.

Coprime pairs contribute at most α², and the diagonal and same-type pairs each contribute at most K_X α: for the latter every compatible neighbor shares the one retained body face of the payer. For a fixed untouched payer a and fixed type b<a, all corresponding assigned hits lie in at most L(a,b) classes modulo g c, by the definition of the lift count. Activation makes such hits at least g c. Thus g times their load is ≤K_X L(a,b)/c. For fixed d=b/gcd(a,b), all b have the same coarse g=D/(a d) and the same marked g-face. Pooling their loads and applying the coarse capacity as a second bound gives exactly the minimum in the price. Charge each pair only to the larger omitted divisor. Hence
```
E Z² ≤ α²+(2+2B)K_X α.
```
With α≤K_X, Cauchy gives α≤(3+2B)K_X β. In natural density α≤1+P/X≤K_X for large X. Average over prefix-accepted classes, take X→∞ with P fixed, then grow the prefix. The average β tends to zero by continuity from below of Haar mass of the unactivated union. Finite prefixes are eventually periodic in either counting convention, which gives the opposite side. Thus the limiting survivor densities exist with the claimed value.

## Two classes beyond one-prime deletion

**Bounded number of divisors of the omission.** If each a has at most K divisors and all L(a,b)≤S, then B≤S(K−1). For any proper h|a, each b with gcd(a,b)=h and b<a has a distinct positive integer d=b/h<c=a/h. There are fewer than c such integers. The whole h-class therefore costs at most S. Sum over at most K−1 proper divisors. In particular deleting up to t distinct prime coordinates is allowed, with bound S(2^t−1) for a uniform joint lift cap S. If only each individual deleted prime coordinate has a bound S, then L(a,b)≤S^|A| for A the primes in a absent from b. Summing by proper h=a/∏_(p in A)p gives the alternative bound (1+S)^t−1. This includes composite families for which no linear ordering of the deleted prime *coordinates* makes their deletion sets nested.

**Divisibility chains with no bound on the number of deleted primes.** If the omitted types in a body form a chain under divisibility, then for each older b<a one has h=b and d=1. Every such overlap uses the same coarse face, so all their cost is ≤1 by the pooled bound, without any lift-count hypothesis. In particular arbitrary translated residues on nested composite deletions work even when τ(a) is unbounded. Without pooling, with L≤S the same chain could still be priced by the geometric sum Σ_(b<a) b/a<1; pooling removes even the lift hypothesis.

**Separation from the coarse-label bound.** For any fixed t≥2, take groups with arbitrarily many disjoint primes in the body and reserve t−1 fixed primes within each body to include in every omission. Vary the one remaining omitted prime among the others. All-zero body/tag residues obey L≤1. One representative of each type yields a clique with distinct incident gcd labels; its coarse fractional budget grows linearly with the number of types. Use disjoint divergent-reciprocal prime-tag pools for all types, possible by reserving body primes with summable reciprocals. Removing any family of summable reciprocal mass leaves at least one representative of each type. This only separates hypotheses; all-zero rules by themselves do not show that unrestricted translated densities follow.

The key new book-keeping is the quotient d=b/gcd(a,b): it both counts lower omissions at each normalization and labels the actual shared face on which independent costs can be pooled. No uniform bound on this weighted price for arbitrary Erdős #25 systems is established.
