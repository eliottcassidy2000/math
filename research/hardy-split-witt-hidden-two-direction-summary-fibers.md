# Exact hidden multiplicity behind affine direction summaries

On a fixed linear extended-Hamming shore of Q_n, n=2^m, fix an affine coordinate-label menu of dimension r and **two distinct allowed directions** in that menu. The coset-summary register keeps the parity and internal XOR syndrome of each coordinate coset of the menu direction span. The [Walsh obstruction](https://github.com/eliottcassidy2000/math/blob/d844968f9ec3b5e5ad02af5c9e10538d8e2a41fd/research/riemann-witt-affine-direction-menus-walsh-obstruction-to-latin.md) shows that above four labels the summary can lose information. In this two-direction sector the loss is exactly countable.

Let t=2^(m−r) be the number of label cosets, and set
```
u = 2^(n/2−tr),       v = 2^(tr−m).
```
There are uv=2^(n/2−m) freely switchable components. Each named summary fiber meets u components equally, and the summary fibers fall into v groups with identical lists of components. The component lists for different groups are disjoint. Consequently:
- There are 2^(uv) legal two-direction registers, of which exactly 2^v are functions of the summaries alone.
- If the fraction of switches shall be exactly k/u in **every** summary fiber, there are binom(u,k)^v registers with that same pooled readout, for every integer 0≤k≤u.

In Q16 with an eight-direction affine menu, u=v=4. A fixed two-direction sub-menu gives **65,536** legal registers, but only **16** depend on the summaries alone. There are **1,296** distinct registers with exactly half of every actual summary fiber routed in each direction. Thus even retaining a two-color histogram separately at each named summary does not recover the physical partner.

## Proof

Let H be the even, zero-syndrome linear code, so dim H=n−m−1. Write d for the nonzero XOR of the chosen direction labels. Their switch graph on H has components exactly the cosets of J, the subspace consisting of even-sized unions of coordinate pairs {x,x+d}. This follows from the [two-direction component law](https://github.com/eliottcassidy2000/math/blob/b93ba5b61ac22d7ec48f0c430a4091d484e09bb5/research/hardy-split-witt-two-direction-switching-components.md): each pair of coordinates other than the chosen pair forms a weight-four generator by adding the chosen pair, and these generate all even unions. Thus dim J=n/2−1.

The kernel K of the summary map on H is the direct sum of the even zero-syndrome kernels on the t coordinate cosets, each dimension 2^r−r−1. It is already contained in H. Since d lies in the label span, a pair {x,x+d} lies within a single coset. Its parity is zero and its internal XOR is d. Hence on J the condition of lying in K is precisely that each coset has an even number of selected pairs: dim(J∩K)=n/2−t. The cosets of K are the actual summary fibers. Their lists of J-cosets coincide exactly within the same coset of K+J, and each list has |K/(J∩K)|=u entries intersecting in |J∩K| points each. There are |H/(K+J)|=v lists. Every switch assignment is an arbitrary choice on H/J; the partition of its variables into disjoint lists gives both formulas.

The exponent n/2−tr=t(2^(r−1)−r) vanishes for r=1,2 and is positive for every r≥3, agreeing with the qualitative threshold by a direct count. This result does not count all registers that use more than two directions, or give arithmetic gluing.
