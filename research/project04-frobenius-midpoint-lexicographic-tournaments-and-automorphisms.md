# Frobenius midpoint compressors: visible tournaments are lexicographic, the marked table is not

The [derived-subgroup orbit theorem](https://github.com/eliottcassidy2000/math/blob/a8663134d11c35d52cef22150f3814ca21875147/research/project04-midpoint-compressor-derived-subgroup-orbits.md) describes the compatible tournaments using the relative label a^(-1/2)b a^(-1/2). In a fixed-point-free semidirect product there is a particularly simple explanation: a half-action change of coordinates straightens **every** compatible tournament to a lexicographic product of two abelian Cayley tournaments, while the compressor retains nonabelian structure in the interaction between the layers.

## The common change of coordinates

Let G=A⋊B with A,B nontrivial finite abelian groups of odd order. Suppose the action φ_t on A has no nonzero fixed point for t≠1 in B. Then the commutator subgroup is A, since φ_t−1 is invertible for any nontrivial t. In A itself conjugation by A is trivial. In a nonidentity quotient coset At it is transitive, because its variation is exactly the image of 1−φ_t.

For an element (x,t) use the coordinates
```
(X,t)=(φ_(t^(-1/2))(x),t).
```
This is one global relabeling, independent of which inversion-skew classes were chosen for the tournament. If a=(x,t) and b=(y,t) lie in the same layer, write a^(-1/2)=(u,t^(-1/2)). In its product with b on both sides, the terms not involving y cancel because the same product with a is the identity. Thus the relative normalized label is φ_(t^(-1/2))(y−x)=Y−X in A. If the layers are different, the relative label's quotient is t⁻¹s (s the layer of b); no further information matters because the full coset is one A-conjugacy class. Consequently every compatible tournament becomes
```
Cay(B,S_B) ◦ Cay(A,S_A),
```
where this lexicographic product substitutes one copy of the A tournament at each B vertex. The two skew sets S_A,S_B are chosen independently. In particular the visible tournament can be an abelian Cayley tournament after relabeling even though the actual midpoint compressor is not an abelian midpoint under any relabeling. Confusing these two notions of equivalence would erase the marked report.

## The marked midpoint table and its automorphism group

Now specialize to A=F_p additively for an odd prime p, B=C_q with q>1 odd dividing p−1, and let λ of order q act by multiplication. Use i,j∈Z/q for the layers and X,Y for the straightened coordinates. Solving s a⁻¹ s=b gives the normalized midpoint
```
F((X,i),(Y,j)) =
 ((X+Y)/(λ^((j−i)/4)+λ^(-(j−i)/4)), (i+j)/2).
```
Exponents with denominator are interpreted in Z/q. To derive the formula, in the old coordinates set k=(i+j)/2. The first coordinate z of s obeys (1+λ^(k−i))z=y+λ^(k−i)x. Substitute x=λ^(i/2)X, y=λ^(j/2)Y and multiply z by λ^(−k/2). The denominator is never zero because λ has odd order. The table is an ordinary arithmetic midpoint inside each layer, with a layer-dependent signed scaling across different layers.

The exact marked automorphisms, after normalizing diagonal report labels, are
```
(X,i) → (a X + U λ^(i/2) + V λ^(-i/2), c i+s),
a∈F_p^×, U,V∈F_p, c∈{1,−1}, s∈Z/q.
```
Thus |Aut(F)|=2q(p−1)p². Here is the rigidity argument. The earlier [collision orbit sizes](https://github.com/eliottcassidy2000/math/blob/ef319f9cd231885be46eb758e229ccc6a8a58e00/research/project04-optimal-pair-compressors-tournament-reflections-and-nonabelian-midpoints.md) distinguish within-layer changes (component size 2pq) from cross-layer changes (size 2p²q), so every table automorphism permutes the layers. Preserving the quotient midpoint makes the layer permutation affine i↦ci+s, since an origin-fixing midpoint map preserves doubling and then addition. Inside each layer the same argument makes the map affine a_i X+b_i. For different layers compare the X,Y coefficients in the displayed table formula; both are nonzero, so a_i=a_j, and all slopes are one common a. The layer scaling must then be preserved. For j−i=1 this requires λ^(c/4)+λ^(−c/4)=λ^(1/4)+λ^(−1/4); the quadratic with these two roots gives c=±1 modulo q.

It remains to solve the translation equation. At symmetric layers k−u,k+u it reads
```
b_(k−u)+b_(k+u)=(λ^(u/2)+λ^(−u/2))b_k.
```
At u=1 the two distinct recurrence roots are λ^(1/2),λ^(−1/2), so the displayed formula for b_i is forced. Those roots are q-periodic and their powers satisfy the equation for every u, proving sufficiency. In the order-21 case the resulting 1,764 maps were also checked against every pair in the normalized table.

## Order 21: sixteen labelled tournaments, two graph types

For p=7,q=3, there are eight choices of S_A and two of S_B, hence sixteen compatible labelled tournaments. Only four are ordinary left Cayley in the **original** nonabelian coordinates: the A signs must be invariant under multiplication by λ=2, selecting either the quadratic-residue triple {1,2,4} or its inverse. Nevertheless all sixteen are abelian Cayley after the single coordinate change above.

On seven labels the multiplier action has two orbits on skew sets: the two Paley choices, and the other six represented by {1,2,3}. These two tournaments are not isomorphic: every Paley pair has one common outneighbor, whereas the pair (0,1) for {1,2,3} has two. The three layers are intrinsic in the 21-vertex product, since a same-layer pair has at least seven common outneighbors from the common outside layer, while a cross-layer pair has exactly three. Hence the sixteen split into precisely two graph isomorphism types, of multiplicities four and twelve.

Their graph automorphism orders are respectively 3·21³ and 3·7³: the layer quotient is the directed 3-cycle and the three internal automorphism groups act independently. To see the internal orders directly, the outneighbors and inneighbors of 0 in the {1,2,3} tournament are each transitive, so a stabilizer of 0 is trivial. In the Paley tournament the outneighbors of 0 form a directed triangle, whose stabilizer action is faithful because the inneighbors have three distinct adjacency signatures to it; multiplication by {1,2,4} gives all its rotations. Compare both graph orders with the marked table's 1,764: these are genuinely different symmetry questions.

Archive comparisons: [Moore tournament lexicographic decoders](https://github.com/eliottcassidy2000/math/commit/892951c8ee90ff9a5a2bb8a165fdf26b2e7816da) distinguish product coordinates from the structure carried upstairs; [Petersen guarded-bank automorphism counts](https://github.com/eliottcassidy2000/math/commit/490b1b93bbff99150a9182d6d5927dd81d43153d) distinguish a labelled register from its orbit quotient; [untraced Hamiltonian chords](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0) provide a separate case where projections can forget a named comparison. These are structural analogies, not dependencies or global arithmetic claims.
