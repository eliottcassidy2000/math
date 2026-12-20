# All-prime subbank extraction can lose \(R\log\log R/(\log R)^2\) names

The [near-entropy extraction theorem](https://github.com/eliottcassidy2000/math/commit/0a4899312d187f629bdb3f55d4ffad8feff097a8) retains \(1-o(1)\) of admissible mask entropy for banks of bounded site count. Some loss is intrinsic in that abstract model. There are binary banks of \(R\) names with two singleton choices each, in which **every** mask is globally admissible but any full-union globally admissible subbank loses
\[
 \Omega\!\left(\frac{R\log\log R}{(\log R)^2}\right)
\]
names. The site locations here use CRT and are not asserted to be strict Gilbreath guards or to lie in a short span.

Let \(x=\lfloor R\log\log R/(100\log R)\rfloor\) and designate all \(N\) primes in \([x,2x]\), so \(N\asymp R\log\log R/(\log R)^2\) by the prime number theorem. Give each prime a distinct controlling name. At its prime \(p\), prescribe that controller's two singleton options to have residues 0 and 1, respectively. Assign each other name one of the \(p-2\) ordinary residues \(2,\ldots,p-1\), using that same residue for its two options. Use a uniformly random ordering of the \(R-1\) remaining names in a partition with fiber sizes differing by at most one, independently at each designated prime. Each ordinary residue is assigned to at least \(d_p=\lfloor(R-1)/(p-2)\rfloor\) names. At every other prime up to \(2R\), prescribe residue zero for every option. CRT supplies all chosen sites simultaneously; make them distinct and positive by adding separate multiples of the common modulus. Thus primes above \(2R\) cannot be covered even by the complete union. At a designated prime every mask misses 0 or 1, so all \(2^R\) masks are admissible.

Suppose a deletion set of at most \(k=\lfloor N/2\rfloor\) names permits the full remaining union to pass all wheels. At least \(N-k\) controlling names remain at their own primes, so each such prime must lose an entire ordinary fiber. For a fixed deletion set, the probability at any one such prime is at most
\[
 p\left(\frac{k}{R-1}\right)^{d_p}.
\]
This follows from the hypergeometric probability that a given ordinary fiber is wholly deleted, and a union bound over its residue. For large \(R\), \(\log((R-1)/k)\ge\log\log R\), while \(d_p\ge 20\log R/\log\log R\) by the choice of \(x\). Thus the probability at one designated prime is at most \(R^{-10}\). Independence across primes bounds the probability for the fixed deletion set by \(R^{-10(N-k)}\). There are at most \((k+1)R^k\) deletion sets of size at most \(k\), so the chance that any works tends to zero. Some deterministic instance requires more than \(k\) deletions.

This leaves a logarithmic gap to the general upper loss. It identifies why optimizing the small-prime witness alone cannot yield exact retention: an unused residue of each individual mask can depend on a distinct physical switch, while alternative common holes are hidden in replicated ordinary fibers.
