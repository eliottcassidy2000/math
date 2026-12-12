# Arbitrary-order programmable sieve interactions unseen by the Gilbreath array

2026-12-12. Extends [Hadamard's two-far-point quadratic programming](https://github.com/eliottcassidy2000/math/commit/7566b064233bc777a6cba383fd45f21c469c8d77). All assertions are about relative Hardy–Littlewood singular-series weights, not counts of actual consecutive prime tuples.

Fix a jointly admissible invisible bank: a nonempty common set C and k pairs of optional distinct positions, one selected from each pair by b in {0,1}^k. Suppose the equal future difference rows persist under any common right extension. Append r common far points (1<=r<=k), and compare log singular series before and after. One can arrange that:

1. The relative log weight is **exactly Boolean degree at most r** (constants ignored).
2. For each degree s=2,...,r there is a fixed ρ_s>0 such that arbitrary simultaneous coefficients c_A, |c_A|<=ρ_s for |A|=s, with arbitrary linear coefficients, are approximated as closely as desired by this relative log weight. All branches still have identical future difference rows and remain jointly admissible.

In particular a genuine degree-r interaction can be programmed; fewer far points cannot produce it in this high-prime model where all the small-prime factors are neutralized. Thus the pairwise sieve data need not explain the weight of a whole invisible configuration.

## One prime, arbitrary sign and arity

Let m be the fixed branch size, and take P0 beyond the original bank diameter and the total number of available positions. At every p<=P0 match all new points to one common site and leave the occupancy unchanged. These primes contribute no dependence on b. At any larger prime the original sites remain distinct. A given new residue can match at most one optional position, so the local relative log weight depends on at most r bits, however those primes are chosen. Uniform convergence of the singular-series tail for a fixed configuration then preserves the exact degree cutoff.

To program A with |A|=s, match s of the new residues to one alternative in each pair from A, and take the remaining new residues at a common site. The relevant local term, up to constants, is L(h)=log(p−m−s+h), with h the number of selected matches. If all matches select bit 1 the top coefficient is

    Δ^s log(a) = (−1)^(s−1) integral_0^infty e^(−au)(1−e^(−u))^s du/u,
    a=p−m−s.

This has magnitude asymptotic to (s−1)!/p^s. Matching the opposite alternative on one bit changes its sign. For q<=s the lower-degree coefficients introduced by such a choice are O_{k,r}(p^(−q)): finite differences at a bounded translate of a have the displayed integral estimate with q instead of s, and switching a bit only replaces coefficients by bounded sums of such differences. No bits outside A are affected.

## Independent use of degree tiers

Assign each subset A its own infinite stream of primes by periodically partitioning primes by their indices. In a fixed s-stream, s>=2, after a sufficiently large cutoff each positive magnitude a_p of its top coefficient is at most the sum of all later a_p in that stream (by prime asymptotics and the magnitude Θ(p^(−s))). Thus its signed subset sums fill at least the interval of radius equal to that tail sum. The elementary greedy proof: at each descending term, the possible remaining intervals for taking or not taking the term overlap because the tail is at least as large as that term; the leftover error tends to zero. Any point of the interval can consequently be approximated by a finite set of primes.

Choose the cutoffs from low degrees to high degrees. After fixing the available top-coefficient ranges for degree q>=2, place **each subsequent higher tier far enough out** that the total possible incidental degree-q coefficients from it, even using all its primes, is less than a small fixed fraction of every already chosen q-range. This is possible since sum p^(−q) converges. Make the fractions sum to <=1/4. Take each target radius ρ_q at most one half of the smallest actual range in its tier. Now program from the highest degree downward. Incidental higher-tier coefficients consume at most a quarter of a lower tier's capacity, so its prescribed residual is always in range. Linear terms have no finite capacity constraint: their stream supplies signed terms asymptotic to 1/p, with divergent total and terms tending to zero, so the remaining linear coefficients are corrected last. Terms in the same tier do not change one another's top coefficient because each prescribed prime reads only its own A.

Finally prescribe a neutral residue at all unused primes through a large X. Choose all r far points in distinct successive CRT intervals of width product_(p<=X)p beyond the bank. Their size is exp(O_r(X)). Above X any nonconstant factor must involve a prime dividing a nonzero difference between a new point and an optional site. The log of each such difference is O_r(X), and sum_(p>X dividing that difference) 1/p ≤ log|difference|/(X log X). With finitely many differences the uncontrolled log error is uniformly O_{bank,r}(1/log X). This proves approximation without any assertion of exact arbitrary real coefficients. Identical difference tails follow by the assumed common-extension property. 
