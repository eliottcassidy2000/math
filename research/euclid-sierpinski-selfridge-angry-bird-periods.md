# Sierpiński cover parity, and the trivalent return clock

The names are not an identification: this note distinguishes a positive prime cover, a binary cellular automaton, and a signed characteristic-zero dimension series. It starts from the [Lucas-mask atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-matching-refresh-and-lucas-parity.md) and the archive's [marked Riesel residue clock](./euclid-riesel-mondrian-split-torus-knot-elliptic-tournament.md).

## The actual Selfridge board

For 78557·2^n+1, the [Selfridge cover, formally checked by Cowles–Gamboa](https://www.cs.uwyo.edu/~ruben/static/pdf/sierpinski.pdf) gives the triples (prime, exact order of 2, covered exponent class):
```
(3,2,0) (5,4,1) (7,3,1) (13,12,11) (19,18,15) (37,36,27) (73,9,3).
```
The classes cover all 36 residues; the multiplicity is 1 at 23 and 2 at 13. Let M in F2[x]/(x^36−1) be their sum, i.e. the **parity** of multiplicity at each residue. Its 13 zeros are all covered; they are not gaps. This concerns the proof for 78557, not its minimality.

Ordinary cyclic Rule 90 A=x+x^(-1) applied to M has exact transient **2**, then exact period **28**. The staggered Pascal update B=1+x has exact transient **4**, then exact period **252**. Under the pooling map x^3=1, M becomes x. The two respective clocks now have transient 1 and periods 1 and 3. In particular the familiar three-step Pascal clock is real on the quotient, but cannot recover the full cover.

Proof: x^36−1=(x^9−1)^4. The augmentation is 49 modulo 2, so the x+1-primary part initially has valuation zero. A and B vanish to orders two and one there. At a primitive ninth root the projection of M modulo x^9−1 is 1+(x²+x⁵+x⁸)+(1+x+...+x⁸): the residue mod 36 contributes the first term, the mod-12 class contributes the second, and mod 4 the third. All other contributions cancel. Its value is 1 at a primitive ninth root. Hence that block is a unit even at multiplicity four. A has order seven there at multiplicity one (the eighth power fixes x+x^(-1), and its value is not 1). B has order 63: reducing powers 9 and 21 of 1+x modulo x⁶+x³+1 gives nonidentity, and its value is in F64*. The derivatives of A^7−1 and B^63−1 are nonzero at those roots, so the characteristic-two fourth-power step is necessary and sufficient in the thickened block. The remaining primitive-cube block has orders dividing the resulting bounds. Pooling modulo x³−1 gives the asserted smaller clocks directly.

## The Angry Bird dimension series has a uniform 2-adic clock

[Snyder and Claude's paper](https://hexagonmath.org/pdf/2612.03566v1), §§4–7, constructs a weighted path state sum, checks finite skein relations, and identifies path endomorphism algebras. Its stated series H(t)=1/[1−t² C(t+t²)] is our input, not an independently verified category construction.

Write z=t+t² and D=z C(z). Then D−D²=z and
```
H(t) = (1+tD)/(1+t³).
```
Indeed, with Z=1+t−tD, the quadratic gives Z(1+tD)=(1+t)^2(1−t+t²) and H=(1+t)/Z. Reducing mod 2 gives D=t, so H has coefficient pattern (1,0,1) repeated from the start. The Catalan binary series is sparse before the substitution; the substitution recombines it into a rational three-phase readout.

Over the integers D=t+2V, where V=t²+2tV+2V². Iterating produces rooted unary/binary trees: j internal nodes contribute a factor 2^j and degree at most 2+2j. Modulo 2^k, for k≥2, D therefore truncates at degree 2k−2. If h_n=[t^n]H, then
```
h_n ≡ −h_(n−3) (mod 2^k) for n≥max(3,2k).
```
Thus the minimal eventual period is **3 modulo 2**, and **6 modulo every higher power of 2**. Indeed the mod-2 tail requires a multiple of 3, and at higher precision period 3 would make every odd tail entry equal its own negative, impossible modulo 4. Independently replayed all 16 precisions through coefficient 100 using integer Catalan convolution; initial coefficients are 1,0,1,1,4,11,39,140,533,2089. The period match at precision one and after exponent pooling is not a proof that the unpooled structures are equivalent.

## Two finite tests of what local operations forget

- In the level-n Sierpiński gasket (start with K3 and join three copies at corners at each step), the binary cycle space has dimension (3^(n+1)−1)/2. At n≥1 there are exactly 4·3^(n−1) literal three-cycles: the four in each embedded smallest positive-level gasket, and none straddles top-level copies for n≥2, since within-copy corner distances are at least two. Those three-cycles are bounded triangular faces, hence independent. Toggling triangles on even edge sets leaves exactly (3^(n−1)−1)/2 independent coarse-hole coordinates. Add the boundary of each larger bounded hole to get reachability. This separates the gasket from a tree of triangles, where simple cycles are confined to individual triangle blocks.
- [Andiles's Grassmannian preprint, §§11,16–17](https://hexagonmath.org/pdf/2612.04183v2) explicitly retains tangent data and lifts a chartwise comparison to families, including nonreduced bases, rather than relying only on closed-point tests. An exact finite analogue, not a Floer transfer: repeat a length-d word in length n=hd by multiplying by 1+x^d+...+x^((h−1)d). Its order at x=1 over F2 is 2^nu2(n)−2^nu2(d) before the original word's order is added. Rule 90 raises that order by two. At n=8,d=4, the word 1+x⁴ has zero augmentation, survives one step, and dies on the second. Reducing to the point first discards live data.

## Reading ledger: what was checked and what was not

The paper links and headline numbers in the Slack list are not a one-to-one ordered list. Treat these as manuscripts or author proof outlines, not independently established resolutions.

| Source | Method read | Boundary |
|---|---|---|
| [Hexagon 02866v1 PDF](https://hexagonmath.org/pdf/2612.02866v1) | Marked meridian-pair restrictions, finite étale descent and Lefschetz, with a dimension-by-dimension ascent from 10 to 13. | Theorem 1 claims a monodromy exception to a proposed Bimonster/C2 dichotomy; it is not a graph automorphism tower. |
| [Helson zeta functions §4, §§14–16](https://hexagonmath.org/pdf/2612.04686v1) | Simultaneous radial interpolation with one phase parameter per selected prime; a triangular inverse separates small dilations; compactly supported laws encode which prime-sum pair correlations vanish. | Constructed completely additive phases, not the joint law of actual consecutive prime gaps. Author's deposit reports no human verification. |
| [Grassmannian families](https://hexagonmath.org/pdf/2612.04183v2) | Distinguish Fourier-root idempotents via different branes; tangent classes enter the Clifford quotient before lifting and gluing a common kernel. | Nonreduced-base claim over C at q=1; no formal verification indicated. |
| [Angry Bird](https://hexagonmath.org/pdf/2612.03566v1) | Local twelfth-root weights on a tree-like path model, finite relation checks, then fullness on path algebras. | Only the stated dimension series and consequences above were independently used. |
| [Graph isomorphism, author proof outline](https://github.com/xuda-ye-math/Graph-Linear/tree/main/Pseudo-Proofs) | Degree-parity anchors, independently exposed batches, and component accounting; canonical output plus exact fallback. | Expected time relies on independent sampled edges; matching one coarse edge statistic is not a substitute for independence, and a structured gasket does not satisfy this hypothesis. |
| [Factoring polynomials in Z[X], author source](https://github.com/xuda-ye-math/Polynomial-Integer-Factor/blob/main/Paper/sections/01-introduction.tex) | Two Las Vegas recombination schemes; one uniform-precision projection or two with selected unequal precision, to group local polynomial factors. | This is about polynomial factors, not factoring the integer content. The analogy is holding marked local data until a recombination is certified. |

[The AIRR primary index](https://airr.science/subjects/mathematics-c90e097e/) identifies these as working papers, with the following scopes in its descriptions:

- **05P6… Bourin:** Weyl bounds for positive and negative parts, Horn multiplicative estimates, and a Ky Fan/weak-majorization step. Keep log majorization and additive weak majorization separate.
- **7EWF… cross-polytope:** upper bound 40 via weighted signed pair/triple counts. The reported Lean component verifies the lower configuration and scalar checks, not the full geometric reduction.
- **2QJJ… tetrahedra:** weighted disk tests and joint counting yield the stated upper density; the reported formal component does not cover all the geometry.
- **4699… contact process:** finite matrix products and a boundary gap condition yield the threshold from a cubic. This is survival for a specific probabilistic process, not a comparison bound for prime gaps.
- **79FHZ… polyominoes:** frontier-component state partition and a finite integer supersolution; the reported arithmetic check is separate from the geometric encoding and convergence.
- **74GXC… Robbins:** a three-valued summary of rejected offers and certified integrations give a lower bound on expected rank; probability derivation and integral certification are separate.

Not verified from their supplied records: Hexagon 05516v1 and 04400v1; AIRR 6MTXX…, 0WQ…, 76EK…, 70E2…. No inferred matching to the four remaining headline claims. [Hardin–Sloane](https://doi.org/10.1007/BF02711518) independently documents the older 24-point construction, not the reported new lower bound. Do not substitute same-numbered records from unrelated repositories.
