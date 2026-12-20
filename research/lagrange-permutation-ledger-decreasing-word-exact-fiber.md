# The decreasing killed-minimum word has exactly 2^(n−1) n^(n−3) ledgers

[Hadamard's local bias](https://github.com/eliottcassidy2000/math/blob/803f4eda7f559ab9799c02db3efa80f38068fa36/research/gilbreath-ledger-minimum-mark-word-local-bias.md) identifies the decreasing killed-minimum word as a largest fiber, and the increasing word as a smallest fiber of size (n−1)!. The largest fiber has a closed count, and its last cut is exactly the cut of a uniform Cayley tree **conditional on one named edge**.

Let D_n count ordered labeled tree ledgers whose larger block minimum at each merge is killed in decreasing order n,n−1,…,2. Then
```
D_n = 2^(n−1) n^(n−3),          n≥2;
D_1 = 1.
```
The first values are 1,4,32,400,6912,153664 for n=2,…,7. Under uniformly sampled ordered ledgers the probability of the decreasing word is exactly 2^(n−1)/n!. This is not sampling repair spanning trees uniformly.

## The last split turns into a named edge

Just before the last merge there are two blocks with minima 1 and 2. If their sizes are a and b=n−a, choose a−1 of the remaining n−2 labels to accompany 1. Each block's natural induced history is decreasing, and their time orders interleave in exactly one way because the combined killed labels must decrease. The final physical bridge has ab choices. Thus
```
D_n = Σ_(a=1)^(n−1) binom(n−2,a−1) a b D_a D_b.
```
Insert the claimed formula inductively, with 1^(-1) interpreted as 1. The product a b D_a D_b becomes 2^(n−2) a^(a−2) b^(b−2). The remaining sum counts ordinary labeled trees containing edge 12: remove that edge to reveal precisely this partition and two arbitrary labeled trees. By symmetry this is 2n^(n−3), because a uniform Cayley tree uses n−1 of the binom(n,2) possible edges. This proves the formula. The recurrence was verified independently by a named-block-size enumeration through n=15.

More generally, for a prescribed word with final killed mark ℓ, sum over splits into two blocks with minima 1 and ℓ and use the two induced subwords instead of their decreasing counts. Their interleaving is still uniquely dictated by the word. This is an exact subset recurrence for complete named word fibers without enumerating ordered trees.

## The small last block remains Borel

Because the common factor 2^(n−2) is independent of a, conditional on the decreasing word the last block containing 1 has exact size law
```
Pr(A=a) = binom(n−2,a−1) a^(a−2) (n−a)^(n−a−2) / (2 n^(n−3)).
```
This is the distribution obtained by cutting edge 12 in a uniform Cayley tree conditioned to contain it. For each fixed a, the displayed probability tends to half of e^(−a)a^(a−1)/a!, and reflection gives the other half. These Borel probabilities sum to one (the rooted-tree generating function satisfies T=ze^T and T(1/e)=1). Hence the smaller last block converges to Borel(1), even under the rare maximal-fiber word conditioning. This complements the [unconditioned Borel cut clock](https://github.com/eliottcassidy2000/math/blob/30ba34dd80df5a6c7a24f31bffc665d54abbcd70/research/gauss-permutation-extreme-ledger-borel-cut-clock.md): the exact finite representation is a named edge rather than an arbitrary late merge history. No prime-realization claim follows.
