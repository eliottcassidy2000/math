# Negative-start separation and exact first-wrong valuation shells

This continues the [order-clock discussion](https://github.com/eliottcassidy2000/each-problem/commit/d546c94e06216fa07dff756f5a5b3811dc3be5df) and the [disjoint Gaussian band](https://github.com/eliottcassidy2000/math/commit/b235a206bef2bb7becbb2e0a527cd9b58a453143). Source: [Plasma word_values, L1–204](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L1-L204).

## A constant, not logarithmic, sign boundary on the negative rail

Let the input be negative rational b=−A/B, reduced, and retain the definitions W~Bin(n,1/2), G(j)=|b|3^j/2^n, H={j:G(j)≥1}, L=ord_B(3) if 3 is coprime to B. A word in H is called good when its offset U is smaller than G/2, and its value is then <−G/2. An output of any lower-weight word is ≥−G/3, so cannot collide with it. Same-weight values are distinct. In particular all good high words are pairwise distinct; global collisions are possible only against a bad higher-weight word, each of which can hit at most one good high word.

Plasma's count-conditioned bound E[sqrt(U) ; W=j]≤C/√n implies that the total mass of bad high words is O(n^(-1/2)) because G grows by a factor 3 between adjacent weights. Among low weights, Plasma's final-zero argument gives P(W∉H, word(b)≤0)=O(n^(-1/2)): each j with G(j)<1 requires d=min(floor(n/2),ceil(−log₂ G(j))−1) final zeros, giving O(2^(−d)/√n) at this count. Sum the geometric series.

Consequently uniformly in b<0:

    P(W∈H and K_n>1) = O(n^(-1/2)),
    ρ_n(b) ≥ P(W∈H) + max_I P(W∈I) − O(n^(-1/2)),

where I ranges over consecutive low strips of length at most L. No buffer around G=1 is necessary: the selected low values are positive and all good high outputs negative. For B=3^a B′, we can instead include every low lane j<a and one strip of length ord_(B′)(3) in low lanes j≥a (order 1 for B′=1), since a collision between different counts requires their minimum to be ≥a. Normal approximation has uniform O(n^(-1/2)) error here, including integer cutoffs after the standard one-atom rounding. No upper bound for the remaining low multiplicities is asserted.

## The first-wrong-bit shell is exact for every odd denominator

Now take any rational input b with odd reduced denominator (positive or negative) and define its canonical parity bits ε_k by v2-integrality: ε_k is the residue mod 2 of the current canonical site x_k, with x_(k+1)=f_(ε_k)(x_k), f_e(x)=(3^e x+e)/2. Let c_k=f_(1−ε_k)(x_k), the wrong branch.

Every length-n word agreeing with the canonical bits through positions 0,…,k−1 and then disagreeing at k gives valuation exactly k−n at its output. The wrong branch gives v2=−1 at time k+1; once negative, each later step decreases v2 by exactly one, since v2(3x+1)=v2(x)<0. The single canonical word has nonnegative final valuation. Thus outputs of different shells never coincide, and

    ρ_n(b) = 2^(−n) + Σ_(k=0)^(n−1) 2^(−k−1) ρ_(n−k−1)(c_k).

The same weights give the mixture of the word-sampled multiplicity distributions, with the canonical word having multiplicity one. This extends the source's integral-prefix rigidity to an exact counting decomposition at odd rational denominators; every c_k has reduced denominator exactly twice an odd number, so it moves the residual problem to the even-denominator case rather than solving it. At an originally even denominator all words instead have valuation v2(b)−n and this separation is absent.

Replay: 213,598 words in 1,881 exact rational starts/length cases verified the valuation formula and disjointness, including positive and negative inputs, odd denominators through 15, and lengths through 9.

## Archive comparison

* [Cold Gilbreath sign-return grammar](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/all-wheel-cold-sign-return-grammar.md): a sign word with physical constraints should not be modeled as free. Here the low wrongly signed words pay an explicit final-zero cost rather than an assumed independent sign charge.
* [Finite Collatz common quotients are sign-blind](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-full-finite-quotient-diagram-is-sign-blind.md): abstract quotient equality cannot certify sign. Here the real sign separates in a situation where a residue-order gate alone cannot.
* [Binary moving sums and stride-lane inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-moving-sums-stride-inverse-and-sign-language.md): integer lanes separate candidate fibers before enumeration. Here v2 indexes literal disjoint shells, rather than a formal product of independent suffix measures.
