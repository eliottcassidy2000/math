# Any number of chain axes need only one partial Boolean fibre

[Euler's nested-fibre compression](https://github.com/eliottcassidy2000/math/blob/6b41cb8c423d029afb90ec2425264874a64cb29f/research/euler-ferrers-overflow-nested-binary-fibres.md) packs the layers for two Boolean axes and one chain using a short concave list of prices. General Boolean prices are not discretely concave. Nevertheless **every bounded chain box has an exact optimum with at most one partial Boolean fibre**, for any number of Boolean axes. The needed replacement for concavity is a two-layer inequality with the exact 2-to-1 boundary weight.

Let b be the number of Boolean axes chosen for compression, C=2^b their full fibre size, and A the product of the remaining chain axes. Let w(x)=2^(-supp(x)) on A, and F(n)=sum_(0≤i<n) 2^(-popcount(i)). We use normalized costs so the final read count is multiplied by 2^r, where r is the ambient number of axes. If j=Cq+s with 0≤s<C, the exact cost is
```
min [ F(C) sum_(x in D) w(x) + F(s) w(y) ],
```
over q-cell downsets D in A and one addable cell y outside D when s>0. For s=0 the last term and y are omitted. Thus all expensive intra-fibre information is reduced to a single marked corner of a chain downset. For one chain this gives the full closed formula with arbitrary b: if j≤C the cost is F(j); otherwise it is F(C)+(q−1)F(C)/2+F(s)/2. This extends the one-chain result beyond the range of ordinary concavity.

## Pair packing without concavity

Set G(n)=sum_(0≤i<n) 2^(popcount(i)). The binary rank-tail inequality in the [visible-dependency note](https://github.com/eliottcassidy2000/math/blob/2fe814b878a68e07f3068950daf508fd462d6e76/research/euler-bsd-ferrers-visible-dual-first-four-thresholds.md) says that the support distribution through u+v dominates the union of the first u masks and the first v masks raised one rank, for u≥v. Applying decreasing or increasing exponential weights, respectively, yields
```
F(u+v) ≤ F(u)+F(v)/2,
G(u+v) ≥ G(u)+2G(v).
```
Hence the analogous *unweighted* subadditivity of F and superadditivity of G hold without ordering u,v. Complementing the b bits gives F(C)−F(C−t)=G(t)/C.

For 0≤v≤u≤C, the pair (u,v) can therefore be packed to (u+v,0) if u+v≤C, or to (C,u+v−C) if u+v≥C, without increasing cost even when the earlier fibre has twice the later weight. The first case is the displayed F inequality. In the second case write A'=C−v≥C−u=B'. Then the loss of F-value from the donor is [G(A'+B')−G(A')]/C≥2G(B')/C, at least twice the receiving increment. For equal weights this operation is also nonincreasing (or apply the unweighted inequality). More generally, for **any two incomparable partial cells**, we can pack the cheaper cell first, even if it is smaller: use unweighted subadditivity when their sum is at most C, and unweighted superadditivity of G after complementation when it is bigger. The cost saved on the dearer donor is no less than the added normalized cost at the cheaper recipient.

## One marked corner

After nested Boolean compression, the fibre sizes n_x are order reversing on A. Pack all the fibres along any one chain axis until each line is left-packed: at each move pair the first nonfull fibre with the last positive later fibre and pack them. The order on the line is preserved. More importantly, the newly packed size array is monotone with respect to the former line total; since those totals are ordered across parallel lines, packing the whole axis preserves every other chain order. The first position of such a line has at most twice the weight of the others, and all later positions have equal weights, so the pair inequalities show the axis step does not increase cost.

Cycle through the chosen axes. Any step changing a line strictly lowers sum_x |x| n_x (mass moves to earlier positions), so after finitely many changes every axis is packed. Each partial cell is now maximal among all positive cells: a greater positive cell would force a positive cell also at the next position of some axis line through the partial cell. All its proper predecessors are full, for the same reason. Thus partial cells are incomparable and independently adjustable between zero and full while retaining all order requirements. Pack any two of them, with the lower-weight one as recipient, until at most one partial remains. This gives exactly the displayed reduction. Conversely each candidate (D,y) in the reduction is a legitimate downset by using nested initial segments, proving equality. This does not assume independently optimal chain downsets of sizes q and q+1 are nested; their actual common corner remains marked.

## Connections

* [First overflow](https://github.com/eliottcassidy2000/math/blob/ab722fb086f69ecdf9d8e04b78f7e1f4cee59745/research/ferrers-rule90-first-overflow-and-quarter-cost-gap.md): the binary price stops globally, but the same support weights still price a single partial fibre exactly after packing.
* [Prime-height Ferrers row law](https://github.com/eliottcassidy2000/math/blob/0a43dcaa0632809efb4fe3b97f8c204d1c8c0ed7/research/bsd-finite-degree-critical-prime-band-discrete-row-law.md): count the short side as marked rows rather than integrating it away. Here the residual data are a chain corner, not an independent fractional amount on every row.
* [Rule 90 biased support](https://github.com/eliottcassidy2000/math/blob/daf05ec907492f988d484cd4cd8a519e5bbfdf42/research/gilbreath-rule90-biased-high-bit-finite-window.md): the two copies of a mask are related by bit complement, not assumed independent. The precise F/G reciprocity at a full fibre is what makes the packing compatible with the 2-to-1 boundary.

This is an exact finite Ferrers compression. It proves no prime-gap realization or nonlinear cellular-automaton claim.
