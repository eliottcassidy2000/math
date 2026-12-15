# Four Witt lifts are necessary and sufficient to cover every mixed triple

This transfers [Hadamard's four-face obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80cebbd490f732cb9bcacb404a2a49802a96d4be/notes/project11-degree60-four-faces-no-common-witt-line.md) from one named line to the entire residue orbit of the supplied [degree-60 packet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2d08a8162693c55682c7b7c22a4746fa202cccba/sources/fermat-project11-dependent-strides-with-a-mixed-affine-line.md). A lift here means a **single packet**, giving all 60 phases by applying Witt Frobenius to the same coordinates. It may mix private axes in the full unramified degree-60 ring. A mixed triple is a triple collinear over the **base residue field F₅** in which both private-axis addresses vary. The lifted chord relation may use a scalar in the full Witt chart.

**Result.** There are 240 marked mixed triples. They form four orbits of size 60. Any one common packet lift, at any precision at least two, preserves at most one of these orbits; if it preserves a single mixed triple it preserves exactly its whole 60-triple orbit. Four coherent all-precision packet lifts suffice to cover all 240 triples, and four are necessary even modulo 25. A separate per-triple lift is not needed, but no one lift covers two different orbit types.

## Count and invariant

The residues of phase k are (1, a x+F^k z, y+b+F^k z), with a=2^k∈F₅^×, b=k mod 5, and slice c=k mod 3. The CRT identifies the phase set with all 60 triples (a,b,c).

In a fixed slice c, the mixed residue lines are b=m a+d, with m∈F₅^× and d∈F₅. Each has four addresses, a∈F₅^×. Thus there are 20 lines and 80 mixed triples per slice. No base-field residue-collinear triple of distinct marks crosses slices: modulo the scalar field, the orbit of z in F_(5³)/F₅ has affine dimension two. Indeed the order-three action on this two-dimensional quotient has irreducible polynomial T²+T+1 over F₅, and the three phases of a nonzero vector are affinely independent (their only relation is proportional to their sum, whose coefficients have nonzero sum). In the first coordinate, the private x terms lie in F_(5⁴), whose intersection with F_(5³) is F₅. An affine collinearity relation would therefore project to an affine relation on the z quotient. A nontrivial collinearity of three distinct points has all three coefficients nonzero, forbidding a cross-slice triple even if two belong to the same slice.

A Jacobian-free way to label the four triple types is **m·a_omitted**, where a_omitted is the fourth address of its parent mixed line. A phase shift s sends
```
(a,b,c) -> (2^s a,b+s,c+s)
(m,d,c) -> (m/2^s,d+s,c+s).
```
The two additive shifts are read modulo 5 and 3. The action is regular on the 60 mixed lines by the CRT; the displayed triple type is invariant. Consequently each of the four types consists of one phase orbit meeting each mixed line in exactly one triple.

## One packet cannot support two types

Collinearity over the Witt ring or any finite truncation is preserved by applying its Frobenius automorphism to all points and to the chord coefficient. A single preserved triple therefore forces its entire orbit on that very same lifted packet; the argument does not change the packet or stitch solutions for different faces.

If a lift preserved two types, both types would occur on the reference line with phases 0,21,27,18. Their two triples overlap in two points. The difference of the first affine coordinates of those two points is a unit, because modulo 5 their a-addresses differ and z is fixed. Thus a common affine line through the shared pair is unique (solve for the chord ratio using that unit), and all four points would lie on it. The cited obstruction rules this out modulo 25 even for unrestricted mixed corrections. It therefore also rules it out at every deeper precision.

Conversely each of the four reference faces has an all-depth compatible lift by the cited Hensel construction. Keeping that one packet and varying phase covers precisely the corresponding orbit. This proves the exact four-lift cover and the two-type incompatibility. It does not show that any of these local lifts describes the arithmetic pivot selected by the source.
