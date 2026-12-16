# A high Pell layer either unfolds or supplies many distinct reflection centers

The [high-layer argument](https://github.com/eliottcassidy2000/math/blob/92dad2b78b171b6ae84fe1f528a388326f864068/research/collatz-pell-arbitrarily-many-unshifted-injective-prime-power-readers.md) fixes a dyadic exponent mark to find an individually unfolded raw read. The [disjoint-bank construction](https://github.com/eliottcassidy2000/math/blob/6e65d3e99613113bf590a69dee7cd762f26bf770/research/collatz-pell-dyadic-cyclotomic-disjoint-lie-correcting-banks.md) recovers the branch without fixing that mark. Here is a same-layer diversity refinement with **no supplied dyadic phase or branch**.

Let U=5+2√6, V=7+2√6. Fix an odd target prime q and let g be a sufficiently large power of two, N=gq. Put W=U^g, m=(q−1)/2 and S=W^(−m)(W^q+1)/(W+1). For every prime power P=p^v exactly dividing S, U has exact order 2N modulo P and U^N=−1, after the usual finitely many exclusions. The raw B residue is an affine unit multiple of X² where X is the real coordinate of (6+√6)U^e. Thus it is a well-defined read of e modulo N.

Choose K≥2 and set
```
H = V^K U^(N/K)/(2 sqrt(6)).
```
Then the following dichotomy holds on the full exponent board Z/N:

* Either there is a single raw prime-power read that determines the entire exponent mod N, or
* The layer has at least ceil(log S / log H) prime-power readers with pairwise different reflection centers. In particular this number grows at least on the order of √N for K=ceil(√N).

A selected bank of b distinct-center readers from the second case has Hamming distance at least b−1. Thus **one sufficiently high entirely folded layer supplies a (2t+s+2)-read bank** correcting t lies and s erasures on the entire exponent coordinate. Unlike a bank that takes the majority of separately decoded two-read blocks, this uses only one redundancy beyond the raw lower bound. If the layer instead has an unfolded reader, that one reader already determines the full address without faults; the dichotomy alone does not promise several readers in that case.

## Proof

A collision of raw squares at two different e mod N first forces both Pell coordinates to be units mod p. Indeed, if one coordinate vanishes, both states have that coordinate zero mod p (using equality of squares and the fixed norm 30) and agree up to common sign mod p. The exact order 2N modulo p would make their exponents equal modulo N, a contradiction. For unit coordinates, equality of their squares modulo p^v permits only signs, as p is odd. The only options other than direct or common-sign equality are conjugation and signed conjugation. Both require U^(e+e') to equal ±5/V modulo P. Because U^N=−1, there is at most one reflection constant C modulo N for each P. If there is no such C, its raw read is globally injective.

Suppose all factors have a center. For each shared C, apply the pigeonhole principle to 0,C,...,KC mod N to get 1≤k≤K and a representative r of kC with |r|≤N/K. Every prime power in that center group divides the √6 coefficient of V^k U^r. This coefficient is nonzero. If it vanished, (V/5)^k U^r would be a rational number of norm one, hence ±1, so a power of V/5 would be an algebraic integral unit. That would make V/5 an algebraic integer, impossible because its trace is 14/5. The absolute coefficient is strictly less than H (bound the larger positive embedding; the conjugate is also positive). The product of the coprime prime powers in one center group therefore is <H. Multiplying proves the number-of-centers bound. For K=ceil(√N), log H is O(√N) and log S≥(N/3)log U−log 2. Distinct centers mean a fixed differing pair of exponents can agree in at most one selected read, proving the fault bound.

The same proof with S replaced by any product of truncated prime powers gives the corresponding center count at reduced precision. One can also count just dyadic centers modulo g: at most q full centers lie over any dyadic center, so either an unfolded reader exists or at least ceil(log S/(q log H)) distinct dyadic centers occur. All these conclusions restrict to actual paired-square seeds without further hypothesis or additional measurement; a decoder must only report the exponent coordinate that is realized, not assume that every e mod N is admissible. In particular it can read the dyadic branch on any marked family where the branch is identified by e mod 8 and 8 divides g.

Archive analogies: transporting an alternating incidence-path clause keeps a constraint despite changing its witness; marked stochastic Euclid distinguishes the actual phase from its telescoped time; signed Sierpiński guards show why distinct prime labels and distinct observed states are separately necessary.

## Unconditional pooling across a finite set of layers

Fix the target q and any number l of dyadic exponent bits to recover along with it, without supplying either the bits or the branch. For t errors and s erasures, pick 2t+s+1 sufficiently high consecutive layers, each with 2^l dividing g and ceil(log S/log H)≥2t+s+2. If any selected layer is entirely folded, use its 2t+s+2 distinct-center readers. Otherwise there is an injective reader of the full exponent modulo N in every layer. Take one from each (their primes are distinct), decode each report independently modulo 2^l q, and use majority. Hence **2t+s+2 unshifted raw prime-power reads always suffice**, only one more than the general nontrivial-target lower bound, now recovering the dyadic mark and branch as well as the q phase. The budgets have no restriction on the preserved accuracy of the individual raw reports beyond the declared whole-report faults. This argument does not establish that 2t+s+1 ever fails when the choice of all layers is unrestricted, nor that all selected prime powers can be replaced by their underlying primes.
