# Every first carry gate is a mechanical necklace, and interior gates are visible

The first [double](https://github.com/eliottcassidy2000/math/blob/6b3303709facefe36b53f2201c074f514e15e8a2/research/project11-hyperbola-first-double-carry-quadratic.md) and [triple](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ecd086f61a44174feb57dfc52b8ec75e877ca46a/research/euler-project11-hyperbola-first-triple-carry.md) gates come from equally spaced marks. This holds in every order. Moreover **for every 3≤k≤g−2 the first k-carry bit is detected by every nonzero hyperbola parameter**, even after adding any lower-carry terms at that degree. The outer gate k=g−1 has exactly the binary-line exception. No nonlinear retraction or integral descent is asserted.

## Exact entrance at all carry orders

Put q=2^g and 1≤k≤g−1. Let u be the length-g upper mechanical word

    u_i=ceil((i+1)k/g)−ceil(ik/g),  0≤i<g,
    E=Σ_i u_i 2^(g−1−i).

Then degree **2E** is the first cap at which a line-even invariant orbit has k shared bits. Exactly one k-carry orbit enters, with both exponent masks equal to this necklace. No extra exclusive bits or higher-carry orbit can occur at the same cap.

Here is a short proof of the minimax statement, which does not assume a spacing theorem. Given any cyclic binary word with k marks, start just after a minimum of its cumulative discrepancy (number of marks minus elapsed length times k/g). Its prefix counts are then at least ceil(nk/g) for every n. At the first prefix where it differs from u, it has bit 1 and u has bit 0. Thus the largest cyclic rotation of any word is lexicographically at least u. Conversely each cyclic factor of the mechanical word has mark count at most ceil(nk/g), by subtracting two ceilings, so each rotation is lexicographically at most u. Equality forces one rotation to be u. Binary value is lex order, and with both masks equal the total degree is twice that value. Adding any further bit raises the degree at the rotation where its k-subset maximizes, proving the assertion about extras. This replaces the individual two-gap and three-gap optimizations by a single marked-necklace argument.

## Which completions detect the new bit?

Use the empty-exclusive block, with its orbit polynomial P(Z)=Σ_(C in rotations of the mechanical mask) Z^(Σ_(i in C)2^i). If the cubic or higher bit could be made blind by lower-carry corrections at parameter z, then after taking k−1 additional differences in independent directions x₁,…,x_(k−1), the corrected read would vanish. Those differences kill the corrections. An ordered (k−1)-tuple A of distinct bit positions gives the coefficient

    Σ_(b: A∪{b} is a rotated mask) z^(2^b)

on the reduced monomial with those positions in the k−1 variables. This follows by expanding the full k-direction polarization: one surviving term for each assignment of the k distinct directions to the k bits. Thus a named (k−1)-subset with a unique completion proves visibility for every z≠0. This is the higher-dimensional version of the [triple-carry completion test](https://github.com/eliottcassidy2000/math/blob/01e35bc8cd250639bd0078faaf8e5d49588daea3/research/project11-hyperbola-first-triple-carry-visibility.md).

If gcd(k,g)=d>1, the mechanical word has period g/d. The intersection of any two rotations is a union of d-element periodic fibers and hence has size divisible by d. Two distinct rotations cannot overlap in k−1 positions, so every deletion has a unique completion.

If gcd(k,g)=1, relabel positions by multiplication by k modulo g. The marked positions become a cyclic interval of length k: the upper-ceiling increments are exactly the residues 0 and g−k+1,…,g−1. Rotation becomes translation of this interval. For 2≤k≤g−2 the only nonidentical translates that overlap it in k−1 positions shift by plus or minus one in this relabeling. Indeed a shift by h loses min(h,g−h,k,g−k) positions for 1≤h<g. The two overlaps omit different endpoint marks. If k≥3, deleting an interior mark therefore leaves a subset contained in no other translate. This yields visibility on the entire interior range.

## The outer gate and the binary-line correction

At k=g−1, the masks consist of all but one position. Each (g−2)-subset has two completions and the corresponding coefficient is z^(2^a)+z^(2^b) for its two omitted positions. All those coefficients vanish exactly on F₂. For z=1 there is a genuine correction: in the shared variables U_i=Z^(2^i),

    Σ_(j=0)^(g−1) e_j(U) = ∏_i(1+U_i)+∏_i U_i

is fixed under simultaneous complement U_i↦U_i+1. The top included term is e_(g−1); the rest have fewer carries, so this produces a blind version of the first outer-gate bit. For any parameter span not contained in F₂, one completion pair detects it, independently of those corrections. At g=4 this agrees with the separate cubic exception, although the correction need not be written in the same basis.

The result names a minimal-degree carrier and proves its read cost changes sharply only near the outer boundary; it does not classify arbitrary multi-carry orbits at later caps.
