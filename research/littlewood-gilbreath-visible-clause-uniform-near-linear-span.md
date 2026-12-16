# Near-linear span for every eligible prime-wheel clause

For either of the visible clause arities p−2 and p−1, with p an odd prime and two marked endpoint sites, a minimal obstruction at p can be realized with span
`O_ε(p (log p)^(4+ε))`
for every fixed ε>0. The statement is uniform over p. It sharpens the [Linnik construction](https://github.com/eliottcassidy2000/math/blob/8e2af9f0e66301037d699e811fbcaeadf548cabc/research/gilbreath-prime-clause-span-between-sieve-and-linnik.md) and the [uniform cubic wheel bound](https://github.com/eliottcassidy2000/math/blob/d9e57e3fde65fc755a1f53cd9eb17ebd6583af42/research/gilbreath-endpoint-insertion-obstruction-diameter-bounds.md). The earlier lower bound Ω(p log p) remains. This is a statement about admissible offset sets, not about realizing their proper subsets as actual prime blocks.

## Make short candidate banks before choosing the large-wheel holes

Choose z=ceil(C(log p)²), with C a sufficiently large constant depending on ε, and Y=ceil(z^(2+η)), with 0<η<min(1,ε/2). For sufficiently large p we have z<p. For each residue a mod p, each of three designated disjoint intervals of Y consecutive indices n provides the progression a+pn. These can be chosen as the first, second and third Y-index blocks of positive indices; starts a lie in [0,p−1] so physical blocks are ordered.

First remove 0 modulo each prime ℓ≤z. For any one progression there are `≳_η Y/log z` survivors uniformly in a and the interval: for squarefree d supported on primes ≤z, exactly one class of n is forbidden by divisibility by d, so the sieve remainder is O(1). The [linear lower sieve, Iwaniec](https://matwbn.icm.edu.pl/ksiazki/aa/aa19/aa1911.pdf) at level z^(2+η/2) has fixed parameter >2, positive lower sieve function, and total remainder O(z^(2+η/2)), negligible here. Mertens gives the product factor comparable to 1/log z. Cut the Y-index interval into pieces of length at most z and keep the most populated piece. Its bank has at least `c_η z/log z` sites. These sites have index diameter <z. In particular for every ℓ with z<ℓ<p, their physical offsets have distinct residues modulo ℓ: their differences are p times a nonzero index difference shorter than ℓ, and ℓ≠p.

Keep one bank for each residue a in the middle interval, or for the p−1 nonzero residues there plus two banks for residue zero in the first and third intervals. In either case at most p+1 banks are required.

## Pick one common hole at each remaining small prime

Independently for each prime ℓ with z<ℓ<p, choose a uniform forbidden residue. Within one fixed bank, this deletes at most one site; think of ℓ as throwing a ball into a site bin, with leftover probability sent to a dump bin. Each site is hit by that prime with probability exactly 1/ℓ. The occupancy counts of this independent non-identically distributed balls-and-bins model are [negatively associated, Dubhashi–Ranjan, Theorem 13](https://www.brics.dk/RS/96/25/index.html). Thus the probability that all m sites of this bank are hit is at most the product of their individual hit probabilities:
`[1 − ∏_(z<ℓ<p)(1−1/ℓ)]^m ≤ exp(−c m log z/log p) ≤ exp(−c_η' z/log p)`.
The product ratio is again Mertens. With C sufficiently large the failure probability is less than 1/(p+1) for each bank. A union bound now proves that one **shared** choice of forbidden classes leaves a survivor in every bank. It does not suppose independence between banks; the same prime hole is used everywhere. Small p can be absorbed in the implied constant.

For arity p−2, take the p survivors, one per class modulo p, and designate the extreme two as endpoints. For arity p−1, take the two residue-zero survivors as endpoints and one survivor for every nonzero class as optional. At p the full set covers every residue and removing any optional site opens its class. At smaller primes the chosen forbidden class stays empty, and at larger primes there are fewer than ℓ sites. Translation to a zero left endpoint preserves all these conditions. The complete span is at most 3pY=O_ε(p(log p)^(4+ε)).

## Deterministic choice without prime-tuple search

The probabilistic step can be derandomized by conditional expectations, in time polynomial in p for fixed ε. Given the already chosen holes, let r be the number of survivors in one bank. Its probability of being entirely deleted by the remaining primes is exactly
`Σ_(j=0)^r (−1)^j binom(r,j) ∏_(remaining ℓ)(1−j/ℓ)`.
This is inclusion–exclusion over which current sites never receive a hit. It depends only on r because the residual bank sites are still pairwise distinct modulo every remaining prime. When selecting the next hole, try all its residues and keep one that does not increase the sum of these failure probabilities over banks; their mean is the current sum. All quantities have polynomial bit length in p and the final sum stays below one, so no bank fails. The time bound is in p (the output already has p or p+1 sites), not in log p.

The construction proves neither a prime-tuple conjecture nor a SAT reduction to consecutive primes. Its main saving is the sharing of one random hole per modulus across all banks; forcing every representative individually to be prime discards that freedom.
