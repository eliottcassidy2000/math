# Rank-six noisy compression: parity supports and the field-bank limit

This continues [the eleven-read compression theorem](./weil-tower-eleven-noisy-probe-low-rank-compression.md) beyond span nine. It does not decide the unrestricted seven-versus-eight clean budget, or eleven versus twelve noisy.

Let Q≤F₂¹¹ be the joint probe span in response coordinates: each linear dependency among the eleven probes is a parity check defining Q. Let S⊂Q be the set of nonzero words obtained by every nonzero scalar center read at every nonseam address, together with the seam response. The two-erasure condition is that S avoids weights 1 and 2. A dimension-(dim Q−7) subspace D≤Q disjoint from S yields seven actual probes, by taking any identification Q/D≅F₂⁷ and extending each quotient coordinate to a linear functional on the eleven positions. Conversely any compression of this bank by linear combinations to seven probes gives a kernel of at least that dimension disjoint from S. This states the exact compression search in the actual displacement model.

## Two support tests

If dim Q=11, any coordinate triple spans a three-dimensional D in which only the triple indicator has weight at least three. Thus unless seven clean probes already exist, **all 165 weight-three words** must lie in S. A single unattained triple is a compression certificate.

If dim Q=10, partition the positions into z check-zero positions and 11−z check-one positions using the unique nonzero parity check. A triple of check-zero positions spans a three-space, with just its full triple as a potentially attained word. On four check-one positions, the even-weight subspace is a three-space, with just its full quadruple as a potentially attained word. Thus unless seven clean probes already exist, S contains every one of those triples and quadruples. The number of compulsory words is
```
binom(z,3) + binom(11-z,4)
= 330,210,126,71,39,25,25,36,56,84,120   for z=0,...,10.
```
For mixed supports on four positions with at least one check-one position, the parity kernel is also a three-space. It suffices to show that none of its weight-three or weight-four words are attained. The tests are one-way: passing all support tests does not establish incompressibility.

## The eight-probe field construction cannot be hardened in eleven reads inside its own span

Take the rank-six clean eight-probe construction with V a six-space in F₁₂₈, seven field multiplication probes on a basis and an independent pure seam. Normalize z to 1. A scalar λ=Tr(c·), c≠0, at (v,e) gives the baseline linear functional on probe controls represented by (cv,e Tr(c)). At e=0, every nonzero field coefficient u occurs, using c=u/v. At e=1, any given nonzero u occurs with seam bit 1 as soon as Tr(u/v)=1 for at least one v∈V minus zero. The [F₁₂₈ inverse-span census](./erdos-automorphism-tower-uniform-displacement-probe-budget.md) gives full inverse span for every six-space V, so such a v always exists. The pure seam contributes (0,1).

Thus **all 255 nonzero words of the eight-dimensional baseline** are required, not just some subset. Any robust bank formed inside its span must map these into a binary linear code of dimension eight and distance at least three. Eleven coordinates are impossible: radius-one packing requires 256·12≤2048. Twelve suffice by the [shortened Hamming encoding](./nemenyi-automorphism-tower-uniform-probes-with-erasures.md). This is a lower bound on all probe combinations within that particular eight-dimensional span, not only on a chosen systematic encoder. New probe directions are necessary for any eleven-read construction.
