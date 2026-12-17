# Equality in the marked Pascal uncertainty bound for truncated collars

**PROVED**, for the marked binary contact model, not for prime occurrence or the unsigned Gilbreath wall. This gives the equality structure missing from [Littlewood's downset uncertainty bound](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md). Read it beside the atlas [address versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md): the marked apex gives a transform constraint; parity still does not carry the unsigned heights.

Let I be a nonempty downset of subsets of a finite coordinate set, and let the polynomial coefficients a_S (S∈I) satisfy a_empty=1 over any field. Read the zeta transform on the same I. Let C,V be the input and output weights, apex included. Then CV=|I| **if and only if** there is a set J of active coordinates such that

    I = (I restricted to J) × (I restricted to J^c),
    a_S = (-1)^|S| when S⊆J, and a_S=0 otherwise.

Active coordinates are the ones occurring in some member of I; inactive coordinates can simply be dropped. The product has the natural identification by disjoint union.

## Why equality forces a product

Use the two induction inequalities in the cited proof for each chosen coordinate i. Denote the weights of the two coefficient slices by A,B, and the output weights by U,V1, with A>0 and U>0 because the lower apex is 1.

- If the constant coefficient on the upper slice does not cancel, the addition step uses (A+B)U≥AU plus the separate upper bound by the upper-slice cardinality. Equality forces B=0, since U>0.
- If it cancels, the proof bounds the upper-slice cardinality by B times the output weight of the upper coefficient slice, which is at most B(U+V1). Adding AU leaves the nonnegative slack A V1. Equality therefore forces V1=0. Triangular invertibility of zeta on the upper downset gives a_(S∪{i})=-a_S whenever S∪{i} belongs to I.

Choose J to be the union of the nonzero coefficient supports. For every i∈J the first case is impossible because B>0. Peeling coordinates from S⊆J now gives the displayed (-1)^|S| coefficient rule, and all others vanish by the definition of J. At an output subset T the sum is (1−1)^|T∩J|, so the output support is exactly the restriction to J^c. The natural map from I into the product of its two restrictions always exists and is injective. Equality of their cardinalities forces it onto, proving necessity. Conversely the displayed product and coefficients give equality directly.

## Exact widths and equality witnesses

For the binary initial segment I=[0,n−1], write n=2^s m with m odd. A coordinate i is free (both choices always available) iff 2^(i+1) divides n. To see the converse, look at the final partially occupied block of length 2^(i+1); if nonempty it has an allowed lower member whose upper partner is missing. Thus the s low coordinates form the free cube.

If n is not a power of two, let t be the highest active bit. The slice with t absent is a full cube. In any factorization with t in one factor, the other factor must consequently be a full cube, so every coordinate in it is free. The whole nonfree block must stay in one factor. Therefore **the only attainable product-equality support pairs** are

    (2^j, n/2^j) and (n/2^j, 2^j), for 0≤j≤s.

The same formula covers power-of-two widths, where every bit is free, and n=1. It also lists the actual witnesses: factor off any j free bits, or use the complement as J. If m>1 there are 2^(s+1) distinct equality polynomials; if m=1 there are 2^s because taking complements duplicates the list of J's. A collar of width 120 (s=3) has closest product-equality pair (8,15), which gives deficit 21 after removing the two marked apex entries. Width 119 has no nontrivial product-equality pair at all: only (1,119) or its reverse. This is a loss of the exact product wall; it is **not** a claim that every near-equality pair at width 119 is impossible, nor that an equality witness is realized by prime gaps.

## Exact deficit on the entire 113–128 collar band

The apex-one deficit is exactly **21 for widths 113–120**, and **22 for widths 121–128**. The witness fixes the three low coordinates in the coefficient product, giving C=8 and V=ceil(n/8). In particular width 119 reaches its minimum without attaining product equality.

For the lower bound split on bit 6: the lower downset is the full six-cube and the upper one has t=n−64 points. If C+V≤22 for n≥113, then CV≥n restricts C to 9 through 13. If C+V≤23 for n≥121, it restricts C again to 9 through 14, since 15·8=120. The lower output always has U≥8 by the full-cube budget (A≤C≤14); indeed A≥8 because otherwise U≥16, exceeding V.

In the no-cancellation case the upper output has weight at least ceil(t/C), since its constant is nonzero and at most C coefficients contribute. Thus V≥8+ceil(t/C). This exceeds 22−C throughout 9≤C≤13 when t≥49, and exceeds 23−C throughout 9≤C≤14 when t≥57. In the cancellation case the upper input with nonzero constant has at most B=C−A≤C−8 coefficients, and its transformed output has weight at most V. Its uncertainty bound gives t≤(C−8)V. For the first range (C−8)(22−C)≤45<49 and for the second (C−8)(23−C)≤54<57. Thus both putative lower budgets fail. This uses the actual punctured contact deficit C+V−2, not a continuous square-root relaxation.

**Replay:** exhaustive binary apex-one vectors at all widths 1–17 (131,071 cases) return the equality counts above. To reproduce, run the ordinary in-place subset zeta: for each single bit b, XOR register i from register i without b whenever i has b. Enumerate odd bitmasks as input vectors.
