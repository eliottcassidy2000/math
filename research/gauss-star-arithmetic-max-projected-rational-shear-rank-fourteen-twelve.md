# Sharp projected Galois-descent rank in the actual arithmetic star: 14 untwisted, 12 independent twists

Follow [Heraclitus's line and plane census](https://github.com/eliottcassidy2000/math/blob/360753aaae3e61a38f7c6477bde314bdfee67b44/research/heraclitus-erdos-star-arithmetic-all-projected-lines-planes-quadratic-walsh-census.md), [the marked arithmetic 12-Lagrangian classification](https://github.com/eliottcassidy2000/math/blob/a13f7e4e615f281129844ef27f62d72522c502ba/research/gauss-erdos-star-arithmetic-mod4-invariant-lagrangian-exact-twist-count.md) and [all-rung rational completion](https://github.com/eliottcassidy2000/math/blob/1733e9401a644a4fd84906d5e3e3d0072d4fa3ff/research/shannon-polarized-rational-kernel-canonical-completion-all-rungs.md). Same x-normalization, full-rank original six squareclasses, either no twists or four independent new phase twists.

**Exact result.** Let W be an admissible second-kernel projected subspace in the integral flag R=(4K)^perp, meaning ordinary Weil pairing and every actual displacement bilinear form vanish on W×W. Its maximum dimension is
- **14** untwisted,
- **12** independent phase twists.

The maximum if W is required to contain the entire top socle S=4K is only 11 or 9 respectively. Thus the independent twist veto of full rational second torsion still retains a large exact achievable projection rank, even beyond the rank≤2 lower-count family. By the canonical completion theorem these projections can be included in actual marked rational chains. No claim about all-chain counts, intermediate Jacobian status, or altered/dependent squareclass specializations.

## Proof: cut on the actual intersection with S, not on every candidate subspace

R has dimension25, radical S of dimension9 and symplectic quotient dimension16. If W is ordinary isotropic and a=dim(W∩S), then dim W<=a+8. For a subspace S0⊂S as a required intersection, compute the common left annihilator
    An(S0)={x∈R: B_j(s,x)=0 for every s∈S0, every named j}.
Any admissible W containing S0 is contained there. This is a purely necessary condition, so no false exclusions arise even before testing the cyclotomic quadratic. Enumerate S0 by its orthogonal relation matrix V⊂F2^9 of dimension 9-a; this uses a label-coordinate dot pairing only to name the subspace, not the Weil pairing on S (which is zero).

For both panels, at codim 0,1,2 the exhaustive maximum ordinary-isotropic dimension in An(S0) is:
|codim|#subspaces|untwisted|twisted|
|---|---:|---:|---:|
|0|1|11|9|
|1|511|13|10|
|2|43435|15|14|

Consequently rank16 or17 is impossible in the untwisted panel. For rank15, we need a>=7. The only codim 2 An(S0) that could attain rank15 is unique (relation basis 22,35 in the chosen S coordinates). It has dimension15, but its named shear restriction has 40 nonzero pair entries, so taking the whole space is impossible. All other An have smaller dimension or ordinary-isotropic rank. Hence upper14. Lower14 is literal: any one of the three full-rational-second-torsion first Lagrangians with dim(H∩S)=6 has H∩R of dimension14, and all shears vanish there. Basis witness below.

For independent twists rank>=15 is ruled out at once by codim 0,1,2. Rank14 requires a>=6. At codim 3, exactly 127 out of [9 3]_2=788035 relation spaces give annihilator dimension >=14, all with the SAME 14-dimensional annihilator as the unique codim2 candidate. On this space a named alternating form has rank4, so its isotropic dimension is at most12. Hence rank14 is impossible.

Rank13 requires a>=5. At codim4 enumerate all [9 4]_2=3309747 relation spaces. Early reject joint constraint rank>=13 (An dimension<=12), as justified by the above containment. Survivor census: rank10:35, rank11:2632, rank12:3; all other 3307077 rejected. These give 39 distinct annihilator bases. On each, the maximum rank r of an individual alternating shear is a valid dimension bound dim An−r/2. (The dimension bound holds for any bilinear form. For the seven surviving candidates the selected rank-four form is explicitly alternating, as checked on its diagonal and transpose.) Only seven spaces still permit dimension13; the bound is exactly13 in each. Enumerate all maximal isotropic subspaces for one maximal-rank shear by adjoining its radical and every Lagrangian of the remaining nondegenerate quotient. Exactly 210 checked candidates across the seven spaces; none passes all forms. Thus upper12.

A lower12 witness lies in the 14-dimensional shared annihilator described above and was checked against ALL bilinear forms, including the cyclotomic sign and the Weil pairing. This is not an independence approximation or random search lower bound. Further enumeration of maximal candidates from the codim4 case gave 226 rank12 witnesses (not claimed complete rank12 census).

## Literal witnesses
Use the ordered monic-odd branch bases of Heraclitus, packed into the low-to-high binary coordinates of each block (decimal masks). The entire input block matrices, actual S from the ten named pair classes, and nullspace R are embedded in the companion replay.
Untwisted rank14:
    124780545,7340036,117440528,117441344,7340672,13270777856,11281629184,124785664,71313408,1198784512,15104212992,231735296,53526528,71368704.
Twisted rank12:
    7247757313,11274289156,13153337360,117441344,7340672,14237729792,15104288768,12573642752,124895232,8553496576,13153338176,11274289792.
Both sets are linearly independent, contained in R and mutually null for all named forms in their respective panel. Replaying only the witness tests is cheap.

## Three archive mechanisms
- [Marked hypergraph overlap and Frobenius leg price](https://github.com/eliottcassidy2000/math/commit/51fc614b025566270b326ea791aa457fe6cd8154) prioritizes the actual intersection rather than independent marginal dimensions.
- [Tripled K5 orthogonal complement in the Petersen cut lattice](https://github.com/eliottcassidy2000/math/commit/cf139df8fa4392b4071adcf20b4daab8206012b2) suggests compressing by the marked orthogonal complement before a large subspace enumeration.
- [Tiling classes are not all equivalent](https://github.com/eliottcassidy2000/math/commit/a7c049ed4c1701c68950ad9bfab58387bfb88cf) reminds us that identical widths do not lift the same way; the 39 actual annihilator bases are checked individually rather than pooled.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/6d7155819cc1257fefdf6e7e308afad6b759d107/research/code/gauss-star-arithmetic-max-projected-shear-rank.js): embedded named block input, integral S/R flags, all cut enumerations, and literal witnesses.
