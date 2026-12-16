# A pair of simple sign lines forces a two-type 24-by-24 residual block

Continue [Euler's one-sign-line quantization](https://github.com/eliottcassidy2000/math/blob/2c9ffe9f2d2606487b7496cf20d8ca6f34d246f7/research/moore57-norm120-four-plus24-sign-mode-norm-quantization.md) on the conditional 4+24 norm-120 chart. There is an additional restriction when the two **small** components both carry a simple sign eigenline at the same adjacency eigenvalue λ=±1. The two lines must be compared through the actual residual incidence Y, rather than treated as separate eigenvalue tests.

With the notation of [the four triangle factors](https://github.com/eliottcassidy2000/math/blob/7dcd02fdac3c948b39f7d5877699be0cfbcff66a/research/moore57-double32-four-plus24-four-triangle-factors.md), let τ and τ' be the centered sign vectors on the two small components. The row and column degrees of Y are four. The eigen-intertwiner and simplicity give Yτ'=cτ and Yᵗτ=cτ'; equality of the two coefficients follows from the common squared norm 24. Here c is even, and the squared incidence budget (7−λ)·24 rules out |c|=4. Reverse one sign convention if necessary so c≥0.

Consequently there are exactly two *possible local sign-block patterns* (not a claim either is realized in the packet):
* **c=0:** after splitting both small shores into their plus and minus classes of size 12, all four rectangular blocks of Y are 2-regular. The 32-side magnitude-three count is 14 for λ=+1 and 20 for λ=−1.
* **c=2:** the two same-sign blocks are 3-regular and the two cross-sign blocks are perfect matchings. The magnitude-three count is 2 for λ=+1 and 8 for λ=−1.

In particular the apparent intermediate counts 8 for λ=+1 and 2 or 14 for λ=−1 cannot occur once both small simple sign lines are present. The calculation is exact: the rectangular transport takes squared norm 24(7−λ−c²)=32+8l. This also pins an actual block decomposition for testing the cubic intertwiner, not merely an allowable eigenvalue.

## What the two cases require of each marked word

For one simple source sign line, let V be its 24-by-32 incidence and w=Vᵗτ. Put Vw=dτ. At a source word x, count among its four marked triples (one in each fiber):
- M(x): triples all of its own sign;
- P(x): mixed triples in which x has the majority sign;
- S(x): mixed triples in which x is the singleton sign.

The contribution to (Vw)_x/τ_x is 3,1,−1 in those three situations, respectively. Hence pointwise
```
M+P+S = 4,     M−S = d/2−2.
```
This is a named-word constraint, holding simultaneously at **every** word. In the c=2, λ=+1 case d=2, so every word must be the singleton sign at least once. In the c=0, λ=−1 case d=8, every word lies in at least two monochromatic triples. The two other cases give d=4 and d=6 respectively. This can be imposed on the four actual triple partitions before fitting the 32-block.

One further exact check uses the coupling X of the 32-components. Write w_A=Uτ', w_B=Vᵗτ for the two transported vectors. On the span of τ and w_A or τ' and w_B, the whole incidence gives
```
W τ' = cτ + w_A,
W w_B = (7−λ−c²)τ − c w_A.
```
This follows from WWᵗτ=(7−λ)τ. In particular **Xw_B=−c w_A**, with the transpose relation on the other side. For c=0 this is an explicit integral vector in the centered kernel of the large cross block. Each C_A row picks four C_B letters whose attached triples are disjoint (a repeated word would give an incidence four-cycle). It therefore sees exactly six source plus words and six minus words among their twelve contacts. For c=2 those twelve contacts have 3, 5, 7, or 9 plus words, determined by the corresponding entry of w_A. This separates the test before a full permutation search.

**Archive transfers.** The [dyadic dual endpoint bank](https://github.com/eliottcassidy2000/math/commit/70bfdcac6eff440096524c647d9875a3b2d08307) uses two independent channels for one parity; here the residual and rectangular blocks must spend the same total norm. [The Hoffman–Singleton nonaffine matching](https://github.com/eliottcassidy2000/math/commit/c5c50783baa38504f3a229d6d2f8ec9e17fab5c3) compares actual incidence operators rather than their common degree, as the two possible sign quotients live on the same 4-regular residual graph. [The dyadic quartic group tower](https://github.com/eliottcassidy2000/math/commit/099c8a620c239593226b6bcc2139f07cda1927be) illustrates why trivial or matching low-order data do not determine an actual cross action; here Xw_B records a map between the two marked transported lines and not merely their individual norms.
