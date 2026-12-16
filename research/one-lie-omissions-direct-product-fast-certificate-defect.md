# Whole-omission certificates have an additive defect under direct product

The [exact once-only feedback criterion](https://github.com/eliottcassidy2000/math/blob/a2da987f324b7b9d96c6cb3e64f0b6354784db31/research/one-lie-once-only-syndrome-quotient-basis-criterion.md) asks if whole omitted cosets of a common plane span its quotient. This criterion has a product law: **two proper factors that each admit the faster reader lose the fast certificate in their direct product**. Unlike the plain span of omitted points, the certificate deficit adds. A full-space dummy factor, by contrast, preserves the exact deficit.

## Certificate defect

Let $A$ contain zero in $V=\mathbf F_2^n$, and set $d(A)=\max\{\dim K:K\le V,\ K\subseteq A\}$. For $L\le V$ with $L\subseteq A$ put
$$
U_A(L)=\{x\in V:x+L\subseteq A\}.
$$
In particular $L\subseteq U_A(L)$, so the wholly omitted $L$-cosets span $V/L$ precisely when $U_A(L)$ spans $V$. Define
$$
\tau(A)=\min\{d(A)-\dim L: L\subseteq A,\ \operatorname{span}U_A(L)=V\},
$$
with $\tau(A)=\infty$ if the set of such $L$ is empty (equivalently $A$ does not span $V$). If $A$ is proper, $L$ of dimension $d(A)$ cannot work. Any whole omitted coset outside $L$, together with $L$, would form an omitted subspace one dimension larger. Thus every proper finite-defect factor has $\tau\ge1$; $A=V$ has defect zero. For the one-lie once-only model with $d\ge1$ and $r=n-d\ge2$, the exact costs from the cited criterion are $r+2$ at $\tau=1$ and $r+3$ otherwise.

For arbitrary finite-dimensional factors containing zero,
$$
d(A_1\times A_2)=d(A_1)+d(A_2),
\qquad
\tau(A_1\times A_2)=\tau(A_1)+\tau(A_2).
$$
In fact, take *any* subspace $L\subseteq A_1\times A_2$, not necessarily a product. Its projections $L_i$ are subspaces in $A_i$. Since the condition of being omitted is coordinatewise, there is an exact equality
$$
U_{A_1\times A_2}(L)=U_{A_1}(L_1)\times U_{A_2}(L_2).
$$
For the forward implication, every point in the projected coset comes from a point of the whole coset. For the converse, every point of the whole coset has its two coordinates in those projected cosets. The span of this product is the product of the spans, since both sets contain zero. Further, $\dim L\le\dim L_1+\dim L_2$. Thus a certificate upstairs gives certificates downstairs with no less total dimension. This proves the lower bound on the sum of defects, including the infinite case. Conversely a product of optimizing subspaces attains the sum. The same projection inequality and product witness prove the formula for $d$.

This argument also gives the full dimension profile: for a prescribed dimension of the span of $U_A(L)$, one may optimize in each factor separately and add the span dimensions; any non-product $L$ has the same span as its product of projections, whose dimension is at least as large.

## Exact read consequence and sharp family

If both factors are proper, the product has $\tau\ge2$. It uses $r_1+r_2+3$ once-only queries whenever the stated range of the criterion holds. This is just one more than the hypothetical fast bound for the product, even though both factors can individually have $\tau=1$. Here $A_1\times A_2$ means a pair is omitted iff **both** coordinates are omitted; it is not the disjunction of the two omission conditions.

Example: each factor is $\mathbf F_2^2$, with zero and the two coordinate vectors omitted from the nonzero rival class. Each has $d=1$ and $\tau=1$; the product spans $\mathbf F_2^4$ and has $d=2$, but $\tau=2$. It takes five once-only reads in the cited range. For examples where both factors are themselves in the cited range, use $A_i=\{0,e_1,e_2,e_3\}\subset\mathbf F_2^3$. Each factor takes four reads; the product has $d=2,r=4,\tau=2$, and takes seven rather than the fast six.

This yields an unlimited supply of slow cases that span the entire space. The [adaptive pivot atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) gives a nearby distinction between the rank of a read and the set of positions it happens to touch. Here the difference is between spanning with individual omitted points and spanning with a common whole-coset certificate. This is about linear parity queries; it does not manufacture new queries for a physical multiplication table.
