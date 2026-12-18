# A fully covered first-rung improvement needs a mesoscopic mixed core

Use two even shores of size s and the first-rung odd–odd cut demand 2s−1. Assume full cross coverage and X=s+t cross reads with t<s. Let D count omitted internal edges, H count reads between two cross vertices of degree at least two, and M be the [minimum-cross saving](https://github.com/eliottcassidy2000/math/commit/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e). Let a,b count the high (cross degree ≥2) vertices on the two shores, naming A so all its cross leaves have internal omission degree zero. Put k=s−t and W=3t−s.

The two simultaneous bounds are
```
2D ≤ W − ceil(H/2) + min(2(W−H),t),
2D ≤ a(a−1) + t + s − b,             a+b=k+H.
```
In particular, to beat s²−M with t<s, the actual cross core must satisfy
```
a(a−1) ≥ 2M−k+b+2,
H ≤ 4(t−s/2−M−1).
```
The first inequality forces roughly sqrt(s) high vertices on the omission-free-leaf shore for all potentially improving t<s; the second keeps the high-high core at O(sqrt(s)) reads there. Merely increasing the degree of a fixed handful of cross hubs cannot beat the incumbent. These statements refine the [published fully covered interval](https://github.com/eliottcassidy2000/math/blob/3f783a23e49ba757e20ebcb384ae1794682ec1f4/research/gilbreath-first-cross-rung-covered-shores-sharp-to-half.md) by restricting the surviving core; they do not exclude it.

## Proof

For cross degree c and internal omission degree u, each mixed pair a',b' satisfies u(a')+u(b')≤c(a')+c(b')−1−2·1_(a'b' queried). Degree-one vertices exist on both shores since t<s, and none are joined across. Consequently they have u≤1 and those with u=1 can live only on B.

Write d=c−2 on high vertices and L_A,L_B for the sums of d on the two shores. The identity L_A+L_B+H=W follows by summing the cross degrees on high vertices. Also each cross leaf accounts for one distinct cross edge, all other cross edges being high-high: H=X−(2s−a−b).

For each high vertex with leaves, group it with its own leaves. Its group has omission-degree sum ≤d unless some leaf has u=1, in which case the sum is ≤2d+1. Such active groups lie on A and there are at most min(L_A,t−L_A) of them since A has t−L_A high vertices. A leafless high vertex has u≤d+1 by comparing with an opposite leaf. Crucially, call it exceptional only if u=d+1. Two exceptional vertices **cannot be joined by a cross edge**: their omission-degree sum would be d_1+d_2+2 but their mixed-pair bound would be d_1+d_2+1. Each exceptional vertex therefore uses at least two distinct high-high edges, with no edge counted twice in this charge. There are at most floor(H/2) of them. Summing the group bounds gives
```
2D ≤ L_A+L_B+floor(H/2)+L_A+min(L_A,t−L_A)
   ≤ W−ceil(H/2)+min(2(W−H),t).
```
For the second bound, A has no omission incident with a leaf, hence its total omission degree is ≤a(a−1). Each B high vertex satisfies u≤c−1 by comparing with an opposite leaf that is a nonneighbor, or with its leaf neighbor for an even stronger bound. Sum over B high vertices to get ≤t; its s−b leaves give ≤s−b more. Finally a strict improvement requires 2D≥2t+2M+2. Substitute this in both inequalities.

The extra charge is a packing constraint on actual incidences rather than aggregate degrees, like the disjoint-ownership check in the [Young boundary forest](https://github.com/eliottcassidy2000/math/commit/98da45421351b783109ad728956f36ca15505d62). It does not concern prime-gap height.
