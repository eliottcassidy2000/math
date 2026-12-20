# Two-fold switch cubes have subexponential full-union wheel cost

The [64-switch wheel records](https://github.com/eliottcassidy2000/math/blob/b48e246df8bc0efadf16941d389ef9835a1fbc73/research/heraclitus-gilbreath-64-switch-individual-mask-0946.md) optimize dense fixed templates. A different choice, allowing arbitrary exterior spacers, makes the wheel exponent tend to zero. For \(R\) switches invisible after two folds, there is a full-union admissible integer gap template with span
\[
 \exp(O(R/\log R)).
\]
All \(2^R\) choices give the same second fold. This holds for local prime admissibility; occurrence of all masks on actual consecutive primes is conditional on Dickson. The bound does not purport to optimize the subexponential rate.

## Keep each local guard and randomize the exterior

Use the local guarded swap of [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/10c58f0d1244223846992e6506bc2d7fe767fcb9/abstract-concepts/erdos935-fourth-binary-phase-gap-guarded-gilbreath.md). Take the fixed prototype with gap tape \((6,4,1,3,4,6)\), swapping the two central gaps; its full union of marked point offsets is
\[
 A=\{0,6,10,11,13,14,18,24\}.
\]
Its two choices differ at precisely one point, and the two guards make the second fold agree for any identical exterior. Thus any set of pairwise nonoverlapping translated copies with positive separating gaps supports independent switches, by flipping them one at a time. Sharing guards is optional. Positive common dilation preserves all these facts.

For large \(K\), choose prime \(P\) with \(K^3<P<2K^3\). There exist \(K\) starts \(a_i\in[0,P-25]\) at mutual distance greater than 24 such that for **every** unit \(u\bmod P\), the union \(u\bigcup_i(a_i+A)\bmod P\) has a missing interval of \(\ell=\lfloor P\log K/(16K)\rfloor\) consecutive residues.

To see this, first take independent Poisson numbers of starts at each of the \(P\) sites, with mean \(K/P\) each, and later condition on total \(K\). For fixed \(u\), partition the circle into disjoint test intervals of length \(\ell\), dropping a shorter remainder. The preimage start set of a test interval \(I\) is \(u^{-1}(I-uA)\), with at most \(8\ell\) sites. Two preimage sets intersect only when a translate of one interval by one of at most \(8^2\) differences meets the other interval. Each translate meets at most three test intervals, including across the circle seam. Thus the dependency graph has absolute bounded degree and admits \(\gg P/\ell\) pairwise disjoint start sets. Their vacancy events are independent under Poisson sampling. Each has probability at least \(\exp(-8K\ell/P)\ge K^{-1/2}\), so the probability of no vacancy is at most \(\exp(-c\sqrt K/\log K)\). Union bound over at most \(P\) choices of \(u\), then condition on total \(K\) (an event of probability \(\asymp K^{-1/2}\)). Failure still has probability \(o(1)\). Under this conditioning, the starts are iid uniform; a union bound gives probability \(O(K^2/P+K/P)=o(1)\) of an overlapping pair or a start too close to the right endpoint. Hence a valid fixed period exists. No prime distribution hypothesis is used to choose its contents.

## Convert holes to a uniform prime cutoff

Repeat the period \(n\) times. For a prime \(p>P\), division by \(P\) on the residue wheel sends each site type \(a\in[0,P)\) to the start of an interval of \(n\) consecutive residues. Its start is the integer
\[
 r_a=\frac{p[ua]_P+a}{P},\qquad u=-p^{-1}\pmod P.
\]
These starts have the ideal cyclic order of the cells \([ua]_P\); the actual gap across a missing cell interval is at least \(p\ell/P-1\). Thus coverage by the full union requires \(n\ge p\ell/P-1\). This is a direct uniform inequality, so we do not need a fixed-period prime number theorem or an asymptotic cutoff error that grows with \(P\).

Given \(R\), choose \(K=\lfloor R^{1/4}\rfloor\) and \(n=\lceil R/K\rceil\); keep any \(R\) of the switches and fix surplus switches to one choice. Put \(Y=\max(P,P(n+1)/\ell)\), which is \(O(R/\log R)\). Multiply all offsets by the product of primes at most \(Y\) (including 2). For a prime at most \(Y\) the scaled marks occupy a single residue; for every larger prime the hole already exists and nonzero scaling preserves it. The span is at most \(nP\exp(O(Y))=\exp(O(R/\log R))\) by the Chebyshev bound. All masks are subsets of this admissible full union. If one additionally assumes Dickson, for any fixed mask, unwanted offsets can be assigned separate sufficiently large helper primes by CRT and the chosen shifts remain admissible, yielding actual consecutive-prime windows for that mask. This last transfer is conditional; the subexponential wheel bound is unconditional.
