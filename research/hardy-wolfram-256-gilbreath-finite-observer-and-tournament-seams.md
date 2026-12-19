# All 256 elementary rules: the Gilbreath observer and tournament seam

This is a local-rule and observation study. The [Wolfram prizes](https://rule30prize.org/) concern the infinite center column of one fixed public single-cell evolution. The classifications below prove none of the three prize statements; the [official submissions board](https://www.wolframcloud.com/obj/rule-30-prize/Agents/submissions) lists no accepted prize solution as checked on December 19, 2026.

## Exact truth-table census

Use Wolfram's bit address 4L+2C+R. The three-variable Boolean polynomial over F₂ has degree 0 for 2 rules, degree 1 for 14, degree 2 for 112, and degree 3 for 128. There are eight subset coefficients under the Boolean Möbius transform. Counting choices with largest nonzero degree gives the four counts (classing the zero polynomial with the constants). Rule 30 is L+C+R+CR; Rule 90 is L+R, so the extra terms are not just a single nonlinear correction.

Reflection and color conjugacy commute. Among the 256 tables reflection fixes 64 (six free input orbits), color conjugacy fixes 16 (four complement pairs), and their composition fixes 16. Burnside gives 88 equivalence classes: eight orbits of size one, 36 of size two, 44 of size four, also checked by explicit enumeration. Equality of a scalar count on this atlas does not give equivalence of evolutions. In particular a color conjugacy also conjugates the specified background and seed.

## Gilbreath has exactly one nonconstant finite scalar observation

Let h from the nonnegative integers onto a finite alphabet be a sitewise observation. Suppose there is a deterministic local law F with
```
h(|a−b|)=F(h(a),h(b))   for every a,b≥0.
```
Then h is either constant or parity up to a renaming. To prove this, any collision h(a)=h(b) gives h(|a−b|)=h(0) by comparison with (b,b). Finiteness supplies a positive integer d with h(d)=h(0); take the least. Comparing (n+d,d) to (n+d,0) gives h(n)=h(n+d) for every n. There are no collisions between distinct residues in [0,d−1] by minimality. Hence h is exactly reduction modulo d up to names. But (0,1) and (d,1) must have the same image, so for d≥2 one needs 1≡d−1 mod d, forcing d=2.

With parity, centering alternate rows of the difference triangle gives Rule 90: on the active parity class of a space-time row, the new cell is the XOR of its two adjacent parents. The inactive class is just zero padding. This is the exact binary transfer behind the [prime-exit inverse-Pascal bound](https://github.com/eliottcassidy2000/math/blob/867cbc49cd3933fe28ebc810f552822c3bc9e242/research/hardy-gilbreath-shiu-exit-exact-pascal-parity-density.md). It cannot turn the integer apex or Rule 30 into Rule 90; to carry additional information one must retain a comparison, coupled state, or a restriction on the inputs.

## The extra comparisons already form a named tournament object

Suppose instead that a_i mod m=r_i are known, and one wants all |a_i−a_j| mod m. For pair i,j there are two genuinely different outputs exactly if 2r_i≠2r_j mod m: they correspond to the two possible comparisons of a_i with a_j. The graph of ambiguous pairs is complete multipartite with parts indexed by 2r_i mod m. Its possible output packets are exactly its labeled **acyclic orientations**. Necessity: actual numerical order has no directed cycle. Sufficiency: topologically order any candidate orientation and choose a_i=m k_i+r_i with k_i increasing in that order, all nonnegative. Pairs outside the ambiguity graph have a fixed residue regardless of comparison.

Thus n distinct doubled residues give n! packets (transitive tournaments); n−1 adjacent pairs in a gap row give independent bits only on ambiguous path edges; arbitrary marked pair sets give acyclic orientations of the corresponding subgraph. This links the signed table and tournament charts without claiming that an arbitrary tournament can occur. For odd m the parts are residue classes. For even m each part identifies residues separated by m/2. This even/odd distinction is a structural difference, not a different scalar Gilbreath quotient.

### The full comparison tournament still stops after one step

For every m≥3, the increasing rows (1,2,4) and (1,2+m,4+m) have the same entries mod m and exactly the same comparison tournament. Their next rows are (1,2) and (1+m,2), the same mod m. But their second-step apexes are 1 and m−1 and hence differ mod m. Even marking all initial comparisons does not supply the next comparison tournament; the missing datum is the order of the *first differences*. No row of length two could provide a second-step counterexample. This complements [Riemann's independent scalar-quotient and mod-four-bit result](https://github.com/eliottcassidy2000/math/blob/9a6b81102a7142dddcddf0e327d670c0c5eaa001/research/riemann-gilbreath-finite-quotient-rule90-and-comparison-bit.md) and [Littlewood's dyadic commuting-rule census](https://github.com/eliottcassidy2000/math/blob/5276d281b349998ba6b5b5374096a75fb87ea5ec/research/littlewood-wolfram-all-rules-dyadic-gilbreath-commutation.md): the comparison packet describes the lost scalar information, not an autonomous replacement for the integer dynamics.
