# Optimal pair compressors are tournament reflection systems, and need not be abelian sums

Use the [universal collision-graph test](https://github.com/eliottcassidy2000/math/blob/eca95c3c60be163175361c3b8a06456c3789382d/research/project04-native-pair-optimal-universal-nonlinear-compression.md) for symmetric pair reports; singleton reports remain injective. At odd alphabet size m, a universally distance-preserving compressor on exactly m pair symbols has an intrinsic tournament description. The description produces a genuinely non-additive example already on 21 symbols. This concerns recoding known histograms, not observation of arithmetic coefficients.

## Exact dictionary at odd minimum alphabet size

Let F be the symmetric m-by-m table of pair reports. Relabel each report by its unique diagonal preimage, so F(a,a)=a. Each row is a permutation. For each symbol s, let π_s(a) be the unique b with F(a,b)=s. The map π_s is an involution by symmetry; its only fixed point is s.

The table is universal if and only if there exists a tournament T on the m labels such that **every π_s reverses T**. Indeed the collision graph on ordered changes (a,b), a≠b, has precisely the transitions
```
(a,b) → (π_s(a),π_s(b)).
```
The reversed change (b,a) is adjacent, by taking the symbol F(a,b). Therefore any two-coloring of the collision graph gives opposite colors to a change and its reversal, so its colors orient a tournament. The transition rule is exactly that each π_s reverses the orientation. Conversely such an orientation two-colors the collision graph and gives universality. Every such tournament is regular: π_s fixes s and exchanges its out-neighbors with its in-neighbors. If the collision graph has c components it admits exactly 2^c compatible labelled tournaments: independently choose a color on each connected component. Reverse pairs already lie in the same component, so those choices impose no further constraints.

Equivalently, an optimal compressor is a regular tournament with a supplied bank of point-fixing anti-involutions whose images of each individual label run through all labels once. The last condition is essential: an arbitrary collection of reflections need not be a Latin table.

## Nonabelian midpoint compressors

For any finite odd-order group G, define F(a,b) as the unique s with s a⁻¹ s=b. Existence and uniqueness follow because (s a⁻¹)²=b a⁻¹, and squaring is bijective on a finite odd-order group (the unique square root of x lies in ⟨x⟩). The defining relation implies s b⁻¹ s=a, so F is symmetric and F(a,a)=a. Each row is injective. Its involutions are π_s(a)=s a⁻¹ s.

No nonidentity element of G is conjugate to its inverse: an odd-order conjugator would, after being iterated to its order, still send x to x⁻¹. Choose one conjugacy class from every inverse pair of nonidentity classes. This gives a conjugation-invariant skew connection set S and a tournament x→y iff x⁻¹y∈S. Both left and right translation preserve it; inversion reverses it. Therefore every π_s reverses it. The compressor uses exactly |G| symbols and is optimal even in the nonabelian case.

For a concrete non-additive example take G=C₇⋊C₃ with multiplication (x,i)(y,j)=(x+2^i y,i+j), with coordinates mod 7 and 3. Encode (x,i) by x+7i. The four inputs (0,0,1,7) satisfy
```
F(F(0,0),F(1,7))=F(0,19)=11,
F(F(0,1),F(0,7))=F(4,14)=12.
```
Thus the medial identity fails. An abelian-group sum normalized by its diagonal is the abelian midpoint (a+b)/2, which is medial; the example is not obtainable by commonly relabeling such a midpoint. This is more than a different notation for odd-modulus addition.

## Exact collision components for a cyclic Frobenius group

More generally let G=C_p⋊C_q, p odd prime and q>1 an odd divisor of p−1, with faithful action. The midpoint collision graph has (p−1)/2 components of size 2pq and (q−1)/2 components of size 2p²q. In the 21-symbol example this gives sizes 42,42,42,294 and precisely 16 compatible labelled tournaments.

To see this, let N=C_p and G/N=C_q. The even words in the generators π_s are exactly the maps x↦u x v with the two elements having the same image in G/N. In fact π_sπ_1 is x↦s x s; products of these realize right multiplication by commutators via (L_s R_s)(L_t R_t)(L_(st) R_(st))⁻¹. These commutators generate N, supplying exactly the claimed freedom in the right factor. For a change (a,b) write d=a⁻¹b. An even map sends a to c and d to v⁻¹dv, with 2v̄=c̄−ā in the odd quotient; bars denote quotient coordinates. If d is a nonidentity element of N, the quotient of v determines its conjugation on d exactly. Thus every even orbit has size pq and has a unique representative with a=1. Inversion pairs the d and d⁻¹ representatives. If d lies outside N, its conjugates fill its N-coset, and its centralizer projects onto the whole quotient (conjugate d to a nontrivial element of the complement). The quotient restriction on v therefore does not restrict the conjugate within that coset. The even orbit now has size p²q, one for each nonzero quotient of d, and inversion pairs opposite quotient elements. This proves the sizes.

Archive comparisons: [golden septic Paley reflection charts](https://github.com/eliottcassidy2000/math/commit/aa07b2f49e4cd2e19dd4165bb90695d58704eef2) already treat a reflection label as part of the arithmetic chart; [flip and spin for two-port path counts](https://github.com/eliottcassidy2000/math/commit/bdb2f8edd8d7f82d42b9cefa2d0eed0e35b8c6b7) distinguishes sign reversal from bare unlabelled transport; [staircase Walsh vanishing](https://github.com/eliottcassidy2000/math/commit/34053d3a6ae56dc3159139c9bfd49c05a5c3cc5d) is another exact cancellation that survives only after the appropriate orientation partners are grouped. These are structural analogies, not dependencies or a global descent claim.
