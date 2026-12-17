# Cartesian rigidity and the one-hole Pascal collar

The [marked-apex support bound](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md) gives C V ≥ |I| on any nonempty Boolean downset I, where C is coefficient support and V is subset-zeta output support, with constant coefficient one. Here are all equality cases and an exact near-dyadic consequence. The mark and truncation play different roles in the [seam dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md): the apex mark is the coordinate ∅, not the top Boolean index erased below.

## Equality detects a Cartesian factor

Over any field, C V = |I| holds precisely for coefficient vectors of the form

    a_T = (−1)^|T| if T ⊆ S, and 0 otherwise, for all T ∈ I,

where I factors across the cut S | Sᶜ: every union of a member of I∩2^S and a member of I∩2^(Sᶜ) belongs to I. Equivalently, the marked polynomial is the restriction of a product of coordinate factors (1−x_i), and the shape has no missing combinations across that cut. Coordinates absent from I do not affect the assertion.

To prove necessity, use the split in the product-bound proof. The lower and upper slices of I have sizes h,t, the coefficient belts have weights A,B, and their two outputs u,v have weights U,V₁. In particular A U≥h and U≥1. A coordinate with empty upper slice can be dropped. Otherwise let w be the upper-slice zeta transform of the upper coefficients, so v = u|upper + w. If the polynomial giving v has nonzero constant, then (A+B)V₁≥t. Equality in the total bound forces B=0 by A U≥h and U>0. This also forces A U=h. By induction the lower coefficients are the restriction of a coordinate product, and the split coordinate is not used in that product. If the polynomial giving v has zero constant, the upper coefficient vector has constant −1 and B wt(w)≥t. Since wt(w)≤U+V₁, equality forces A(U+V₁)=h and hence V₁=0 and AU=h. Invertibility of the zeta transform on the upper downset gives upper coefficients equal to the negative of the restricted lower coefficients. Induction now gives the same product multiplied by (1−x_i) for the split coordinate i. This proves the claimed coefficient form.

For such a product the transform is one exactly on indices disjoint from S and zero elsewhere: a downset contains every subset needed in the zeta sum. Thus C and V are exactly the two slice sizes in the statement. Every member of I splits uniquely into a pair from those slices, so their product counts precisely the available pairs plus any pairs with missing unions. Equality is exactly absence of missing unions. This also proves sufficiency.

A binary replay enumerated all nonempty downsets and all apex-one coefficient vectors in dimensions 1–4: 159,960 pairs, 558 equality cases, no mismatch with the cut criterion. One can reproduce the check with the ordinary in-place Boolean zeta transform: in each coordinate i, XOR a[T without i] into a[T] for each T containing i. For each downset enumerate submasks of its index mask containing the empty-set bit; compare product equality with the coordinate-product masks from the factoring cuts.

## Cutting just the top index does not buy a smaller deficit

For width n=2^r−1, r≥2, the exact apex-one contact deficit is still

    2^floor(r/2) + 2^ceil(r/2) − 2.

Extend the coefficient vector by zero at the missing top. Its coefficient weight is unchanged and its full-cube output weight exceeds the truncated one by at most one. If the full-cube sum of weights exceeds its minimum, erasing the top output cannot carry the sum below that minimum. If it equals its minimum, the [full-cube staircase](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md) forces C=2^j and V=2^(r−j), with j balanced: a strictly larger C within any staircase interval would give a strictly larger sum than its left endpoint. Hence C V=2^r, and equality has the coordinate-product form. Here 0<j<r, so its full-Boolean-top output is zero. Thus deleting that output buys nothing. Conversely a balanced coordinate product uses neither top coefficient nor top output, so it attains the bound after truncation. At widths 127 and 128 the same first 22 shells exclude the apex-one branch; at 63 and 64 the first 14 do. This is a local contact-code restriction, not a statement about prime occurrences or the infinite leading-one wall.
